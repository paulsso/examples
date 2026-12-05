# Course spec: advanced-quantum-mechanics

## The course
- **Directory:** `advanced-quantum-mechanics`
- **Title:** Advanced Quantum Mechanics: Concepts and Exercises (THEORY.md: "Advanced Quantum Mechanics: Concepts and Exercises — Theory Companion")
- **Summary:** A second course in quantum mechanics built around worked problems: density operators, symmetries and time reversal, addition of angular momenta, time-dependent perturbation theory, Berry phases, 3D scattering, WKB, path integrals, atomic structure, open systems, quantum information and the Dirac equation, with Python notebooks and every quoted number checked.
- **Language and tooling:** Python 3.10+, NumPy, SciPy (theory); matplotlib + Jupyter (notebooks). Notebook course: shared module `aqm.py`, notebooks `notebooks/chNN-<slug>.ipynb`.
- **Platform the numbers come from:** x86-64 Linux, Python 3.11, NumPy 2.4, SciPy 1.17 (CODATA 2022 constants via scipy.constants: α⁻¹ = 137.035999177).
- **Reader:** A third-year undergraduate or first-year graduate student who has completed a first course (the quantum-mechanics course in this repository): wave mechanics, Dirac notation, spin, angular momentum, hydrogen and basic perturbation theory. Comfortable with linear algebra and complex analysis.
- **Site track:** Quantum physics; short = "Advanced quantum mechanics", lang = "Python · Jupyter"
- **Sibling courses to cross-reference:** quantum-mechanics (the prerequisite: link the exact chapters you build on), quantum-field-theory (the sequel: Chapter 12 here leads into its Dirac-field chapter), computational-physics (Lindblad-like damping, integrators)
- **The thread through the course:** Every chapter is a concept plus a set of exercises worked in full: the module computes the objects (operators, propagators, phases, cross sections) and the theory program checks each exercise answer, so the exercises are part of the tested text.
- **Course-specific rules:** EXERCISES: this course is 'concepts and exercises'. Each chapter has 6–8 exercises (not 3–5), each with a full worked solution in the <details> block (not just a hint), and every numeric answer checked under the chapter's 'exercise answers' line. The Theory part can be correspondingly tighter.

## Chapters

### Chapter 1 — Density Operators and the Structure of Quantum Theory
- Anchor: `#chapter-1--density-operators-and-the-structure-of-quantum-theory`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Pure vs mixed states, ρ ≥ 0 and Tr ρ = 1, purity Tr ρ², von Neumann entropy, the partial trace and reduced states (singlet → ½·I, entropy ln 2), the Bloch ball, purification, Schmidt decomposition, Gleason's theorem stated; POVMs and Naimark dilation (a trine POVM on a qubit). Where it fails: a mixture is not a superposition; different ensembles give the same ρ.

### Chapter 2 — Symmetries, Conservation Laws and Time Reversal
- Anchor: `#chapter-2--symmetries-conservation-laws-and-time-reversal`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Wigner's theorem, generators (translations ↔ momentum, rotations ↔ angular momentum), Noether in QM ([H, G] = 0), parity and selection rules, time reversal as an antiunitary operator Θ = −iσ_y K for spin ½, Θ² = −1 and Kramers degeneracy (check numerically: random Θ-symmetric spin-½ Hamiltonians have doubly degenerate spectra; spin-1 ones need not). Where it fails: antiunitary operators are not linear; treating Θ as a matrix gives wrong eigenvalue statements.

### Chapter 3 — Adding Angular Momenta: Clebsch–Gordan and Wigner–Eckart
- Anchor: `#chapter-3--adding-angular-momenta-clebschgordan-and-wignereckart`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Coupled vs uncoupled bases, Clebsch–Gordan coefficients (compute by diagonalizing J² in the product basis and fix the Condon–Shortley phase; check orthogonality and selected values against closed forms, e.g. ⟨1 1; 1 −1|0 0⟩ = 1/√3), 3j symbols, tensor operators and the Wigner–Eckart theorem (ratios of matrix elements of a vector operator are CG ratios), the Landé g-factor g_J = 1 + [J(J+1) + S(S+1) − L(L+1)]/[2J(J+1)] (2P₃/₂: 4/3). Where it fails: phase conventions differ between books; CG tables disagree by signs.

### Chapter 4 — Time-Dependent Perturbation Theory and Fermi's Golden Rule
- Anchor: `#chapter-4--time-dependent-perturbation-theory-and-fermis-golden-rule`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Interaction picture, Dyson series, first-order transition amplitudes, harmonic perturbations and the sinc² line, Fermi's golden rule (check numerically: a level coupled to a discretized continuum decays exponentially at 2π|V|²ρ/ħ), sudden and adiabatic limits (tritium beta decay: overlap of hydrogen-like 1s with Z = 1 and Z = 2 is 0.702 in probability: (16√2/27)² = 0.7023), spontaneous emission rate of 2p→1s: A = 6.27×10⁸ s⁻¹, lifetime 1.60 ns. Where it fails: first order breaks down once P ~ 1; the golden rule needs a continuum and intermediate times.

### Chapter 5 — Adiabatic Evolution and Geometric Phases
- Anchor: `#chapter-5--adiabatic-evolution-and-geometric-phases`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): The adiabatic theorem, Landau–Zener P = exp(−2πV²/(ħ|α|)) (check by integrating the time-dependent Schrödinger equation), Berry connection and phase, spin ½ in a field rotating on a cone: γ = −Ω/2 with Ω the solid angle (check by a discrete Wilson loop / Bargmann invariant), Aharonov–Bohm phase eΦ/ħ, gauge invariance of the Berry phase. Where it fails: the dynamical phase dominates numerically; extracting γ needs the gauge-invariant product of overlaps.

### Chapter 6 — Scattering Theory in Three Dimensions
- Anchor: `#chapter-6--scattering-theory-in-three-dimensions`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Scattering amplitude and differential cross section, Lippmann–Schwinger, the first Born approximation (Yukawa → Rutherford as μ → 0, dσ/dΩ = (Z₁Z₂e²/(4E))²/sin⁴(θ/2)), partial waves and phase shifts, the optical theorem (check σ_tot = (4π/k) Im f(0) numerically), hard-sphere low-energy limit σ → 4πa² (four times the geometric πa²) and high-energy 2πa², s-wave resonance and scattering length. Where it fails: Born fails for strong potentials at low energy; the classical-limit cross section of a hard sphere is not πa².

### Chapter 7 — The WKB Approximation and Semiclassical Physics
- Anchor: `#chapter-7--the-wkb-approximation-and-semiclassical-physics`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): WKB wave functions, validity |dλ/dx| ≪ 1, connection formulas, Bohr–Sommerfeld quantization with the Maslov ½ (exact for the oscillator; quartic oscillator x⁴ energies vs exact diagonalization, relative error falling with n), tunneling through a barrier and Gamow's alpha decay (Geiger–Nuttall law: log half-life vs Z/√E), double-well tunneling splitting. Where it fails: at turning points and for low n; the ½ matters.

### Chapter 8 — Path Integrals in Quantum Mechanics
- Anchor: `#chapter-8--path-integrals-in-quantum-mechanics`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Feynman's derivation by time slicing, the free-particle propagator, the oscillator propagator (Mehler kernel) and its check against the time-sliced product of short-time kernels, imaginary time and the Euclidean path integral, ground-state energy from Z(β) = Tr e^{−βH} (oscillator: E₀ = ½ from the transfer matrix of the discretized Euclidean action, error O(Δτ²)), stationary phase and the classical limit. Link forward to quantum-field-dynamics Chapter 1. Where it fails: the continuum path integral is not a Lebesgue measure; discretization (midpoint vs endpoint) matters with magnetic fields.

### Chapter 9 — Atomic Structure: Fine Structure, Zeeman and Hyperfine Effects
- Anchor: `#chapter-9--atomic-structure-fine-structure-zeeman-and-hyperfine-effects`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Spin–orbit coupling, relativistic kinetic correction and Darwin term combining to the fine-structure formula E_nj = −(13.6 eV/n²)[1 + (α²/n²)(n/(j+½) − ¾)]; the 2p₃/₂–2p₁/₂ splitting ≈ 10.9 GHz (0.365 cm⁻¹; check the formula); anomalous Zeeman effect with Landé g, Paschen–Back regime; Stark effect; hyperfine splitting of 1s hydrogen and the 21 cm line 1420.4 MHz (compute from g_p = 5.5857 and α); the Lamb shift as the first sign of QED (link quantum-field-theory). Where it fails: the 2s₁/₂ and 2p₁/₂ are degenerate in Dirac theory but not in nature.

### Chapter 10 — Open Quantum Systems and Decoherence
- Anchor: `#chapter-10--open-quantum-systems-and-decoherence`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): System plus environment, Kraus operators and complete positivity, the Lindblad master equation, amplitude damping (T₁) and pure dephasing (T₂, with T₂ ≤ 2T₁), optical Bloch equations and the steady state of a driven two-level atom, decoherence of a cat state (off-diagonals decay at a rate ∝ separation²), the quantum Zeno effect (survival → 1 with N measurements: cos^{2N}(π/(2N)) → 1). Check: Lindblad evolution keeps ρ positive and trace 1. Where it fails: a 'Hermitian non-Lindblad' equation can make ρ non-positive.

### Chapter 11 — Quantum Information: Qubits, Gates and Algorithms
- Anchor: `#chapter-11--quantum-information-qubits-gates-and-algorithms`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Qubits and gates (H, S, T, CNOT; universality), the no-cloning theorem (linearity proof), teleportation (fidelity 1 for every input, checked on random states), superdense coding, Deutsch–Jozsa, Grover's search (optimal iterations ⌊π/4·√N⌋, success probability sin²((2k+1)θ), N = 1024 → 25 iterations, p ≈ 0.9995), the quantum Fourier transform as a unitary matrix (check unitarity and that it equals the DFT). Where it fails: running Grover too long lowers the success probability.

### Chapter 12 — Relativistic Quantum Mechanics: Klein–Gordon and Dirac
- Anchor: `#chapter-12--relativistic-quantum-mechanics-kleingordon-and-dirac`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Klein–Gordon equation and its negative-probability problem, the Dirac equation, the Clifford algebra {γ^μ, γ^ν} = 2g^{μν} (check numerically in the Dirac representation), free solutions and spin, the non-relativistic limit giving g = 2, Dirac hydrogen energies E = mc²[1 + (Zα/(n − δ))²]^{−1/2} with δ = j + ½ − √((j+½)² − Z²α²) reproducing the fine-structure formula, the Klein paradox, Zitterbewegung frequency 2mc²/ħ. Link forward to quantum-field-theory's Dirac-field chapter. Where it fails: single-particle interpretation breaks down (Klein paradox) — the motivation for fields.

