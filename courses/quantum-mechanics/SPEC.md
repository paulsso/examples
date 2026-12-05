# Course spec: quantum-mechanics

## The course
- **Directory:** `quantum-mechanics`
- **Title:** An Introduction to Quantum Mechanics (THEORY.md: "An Introduction to Quantum Mechanics — Theory Companion")
- **Summary:** A first course in quantum mechanics, from Planck's radiation law to Bell's theorem: the wave function and the Schrödinger equation, wells, the oscillator, tunneling, spin, angular momentum, hydrogen, approximation methods and entanglement, each chapter with an illustrative Python notebook and every quoted number checked by a program.
- **Language and tooling:** Python 3.10+, NumPy, SciPy (theory); matplotlib + Jupyter (notebooks). Notebook course: shared module `qm.py`, notebooks `notebooks/chNN-<slug>.ipynb`.
- **Platform the numbers come from:** x86-64 Linux, Python 3.11, NumPy 2.4, SciPy 1.17 (CODATA 2022 constants via scipy.constants: α⁻¹ = 137.035999177).
- **Reader:** A second-year undergraduate in physics or engineering: calculus, ordinary differential equations, linear algebra (eigenvalues, complex vectors), introductory mechanics and electromagnetism, and basic Python. No prior quantum mechanics.
- **Site track:** Quantum physics; short = "Quantum mechanics", lang = "Python · Jupyter"
- **Sibling courses to cross-reference:** computational-physics (its split-operator / Crank–Nicolson tunneling chapter and its eigenvalue methods), python-audio (FFT, Gabor uncertainty Δt·Δf ≥ 1/(4π): the same inequality as Δx·Δp ≥ ħ/2), advanced-quantum-mechanics (the sequel)
- **The thread through the course:** Each chapter turns one physical question into a linear-algebra problem on a grid or a small matrix, solves it numerically in the module, and checks the number against the closed form: the same finite-difference Hamiltonian serves the box, the oscillator, tunneling, hydrogen's radial equation and helium.

## Chapters

### Chapter 1 — Why Quantum: Planck, Photons and de Broglie Waves
- Anchor: `#chapter-1--why-quantum-planck-photons-and-de-broglie-waves`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Blackbody radiation: Rayleigh–Jeans' ultraviolet catastrophe vs Planck's law; derive Wien's displacement constant (root of x = 5(1 − e^{−x}), x = 4.965…, b = hc/(x k_B) = 2.898 mm·K) and Stefan–Boltzmann σ from ∫x³/(eˣ−1) = π⁴/15 (check numerically vs scipy.constants). Photoelectric effect (work function, stopping voltage). de Broglie λ = h/p: an electron at 100 eV has 0.1226 nm (the lattice-spacing scale of Davisson–Germer). Double slit: fringe spacing λL/d. Where intuition fails: equipartition gives infinite energy; the classical spectrum diverges as ν².

### Chapter 2 — The Wave Function and the Schrödinger Equation
- Anchor: `#chapter-2--the-wave-function-and-the-schrödinger-equation`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Born rule, normalization, the time-dependent Schrödinger equation, probability current j and the continuity equation, stationary states and separation of variables. Free Gaussian packet: σ(t) = σ₀√(1 + (ħt/(2mσ₀²))²); check by FFT propagation (exact for the free particle) that the width matches and the norm is conserved to round-off; group velocity ħk₀/m. Where it fails: the phase of ψ is not observable but phase differences are; a real initial packet has ⟨p⟩ = 0.

### Chapter 3 — Observables, Operators and Uncertainty
- Anchor: `#chapter-3--observables-operators-and-uncertainty`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Hermitian operators, expectation values, eigenvalues as measurement outcomes, commutators, [x, p] = iħ, momentum space as the Fourier transform, Robertson's inequality and its proof via Cauchy–Schwarz. Gaussian saturates Δx·Δp = ħ/2; the infinite-well ground state gives Δx·Δp = ħ√(π²/12 − 1/2) = 0.568ħ (check numerically on a grid). Link to python-audio's Gabor limit. Where it fails: the 'disturbance' reading of uncertainty; Δ is a spread over an ensemble, not a measurement error.

### Chapter 4 — Square Wells and Bound States
- Anchor: `#chapter-4--square-wells-and-bound-states`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Infinite well E_n = n²π²ħ²/(2mL²); finite well: even/odd transcendental equations in z = a√(2mE)/ħ, z₀ = a√(2mV₀)/ħ; number of bound states ⌈2z₀/π⌉ (at least one in 1D for any depth); compare root-finding energies with eigenvalues of the finite-difference Hamiltonian (second-order convergence: error ∝ h², check the ratio when h halves ≈ 4). Delta-function well: single bound state E = −mα²/(2ħ²). Where it fails: a naive grid with too small a box pushes evanescent tails into the wall and raises the energies.

### Chapter 5 — The Harmonic Oscillator
- Anchor: `#chapter-5--the-harmonic-oscillator`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Ladder operators, [a, a†] = 1, E_n = ħω(n + ½), Hermite functions; matrix representation of x and p in the number basis; truncation error (the top level of a truncated a†a is wrong — show [a, a†] fails in the last diagonal element). Coherent states: Poisson number distribution, minimum uncertainty, ⟨x⟩(t) oscillates classically. Finite differences reproduce n + ½ to O(h²). Where it fails: truncating the Fock space breaks the commutator.

### Chapter 6 — Scattering in One Dimension: Steps, Barriers and Tunneling
- Anchor: `#chapter-6--scattering-in-one-dimension-steps-barriers-and-tunneling`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Potential step: R and T with the velocity factor in T = (k₂/k₁)|t|²; rectangular barrier T(E) closed form for E < V₀ and E > V₀ with transmission resonances at k₂a = nπ; transfer matrices for piecewise-constant potentials (check R + T = 1 to 1e-12 and agreement with the closed form); the WKB estimate T ≈ exp(−2∫κ dx) and how far it is off for a thin barrier. Link to computational-physics' wave-packet tunneling. Where it fails: forgetting the flux factor gives T > 1.

### Chapter 7 — Dirac Notation and Two-Level Systems
- Anchor: `#chapter-7--dirac-notation-and-two-level-systems`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Kets, bras, inner products, completeness, change of basis, Hermitian and unitary matrices, the spectral theorem, U(t) = e^{−iHt/ħ} (check unitarity and that it equals the eigen-decomposition result); the two-level system with detuning Δ and Rabi frequency Ω: P(t) = Ω²/(Ω² + Δ²) · sin²(√(Ω² + Δ²) t/2), checked against numerical evolution; level repulsion/avoided crossing with gap 2|V|. Where it fails: eigenvectors are defined only up to a phase; comparing eigenvectors across solvers needs a gauge fix.

### Chapter 8 — Spin One-Half
- Anchor: `#chapter-8--spin-one-half`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Stern–Gerlach, Pauli matrices and their algebra (σᵢσⱼ = δᵢⱼ + iεᵢⱼₖσₖ, check numerically), spin states on the Bloch sphere, probabilities cos²(θ/2), sequential Stern–Gerlach (z then x then z gives ½·½), Larmor precession at ω = γB; electron γ/2π ≈ 28.0 GHz/T, proton 42.58 MHz/T; a 2π rotation gives −1 (spinor sign). Where it fails: a spinor is not a vector — rotating by 360° flips its sign.

### Chapter 9 — Angular Momentum in Three Dimensions
- Anchor: `#chapter-9--angular-momentum-in-three-dimensions`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Commutation relations [L_i, L_j] = iħε_ijk L_k, ladder operators, spectrum l(l+1)ħ², mħ; matrices for general l (check the algebra and Casimir numerically for l = 1, 3/2, 2); separation of the 3D Schrödinger equation in spherical coordinates, spherical harmonics and their orthonormality (check by quadrature; note scipy.special.sph_harm_y argument order), the centrifugal term l(l+1)ħ²/(2mr²). Where it fails: you cannot know L_x and L_z together; the 'vector model' cone picture.

### Chapter 10 — The Hydrogen Atom
- Anchor: `#chapter-10--the-hydrogen-atom`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Radial equation with u = rR, energies −13.6057 eV·Z²/n² (Rydberg), n² degeneracy, Bohr radius, ⟨r⟩ = (3n² − l(l+1))a₀/2 (1s: 1.5 a₀), radial nodes n − l − 1; reduced-mass correction (m_e/(1 + m_e/m_p)); Lyman α 121.57 nm, Balmer Hα 656.47 nm in vacuum (656.28 nm in air — say which); numerical radial solver on a non-uniform or log grid reproduces −1/(2n²) hartree. Where it fails: a uniform grid starting at r = 0 handles l = 0 poorly near the cusp; accuracy depends on the grid.

### Chapter 11 — Approximation Methods: Perturbation Theory and the Variational Principle
- Anchor: `#chapter-11--approximation-methods-perturbation-theory-and-the-variational-principle`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Non-degenerate perturbation theory to second order; anharmonic oscillator H = p²/2 + x²/2 + λx⁴: E₀ ≈ ½ + 3λ/4 − 21λ²/8 vs exact diagonalization (the series is asymptotic: show where it breaks down); degenerate perturbation theory (linear Stark effect in n = 2: ±3eEa₀); variational principle with a Gaussian trial for the quartic oscillator; helium with Z_eff = 27/16: E = −(27/16)² hartree = −77.49 eV vs measured −79.00 eV (and first-order perturbation −74.8 eV). Where it fails: perturbation series diverge; variational energies are upper bounds but wave functions can be poor.

### Chapter 12 — Identical Particles, Entanglement and Bell's Theorem
- Anchor: `#chapter-12--identical-particles-entanglement-and-bells-theorem`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Exchange symmetry, bosons and fermions, Slater determinants, Pauli exclusion, the exchange 'force' (⟨(x₁ − x₂)²⟩ for symmetric vs antisymmetric vs distinguishable states in a box); tensor products, entanglement, Schmidt decomposition, the singlet; the density matrix and the partial trace; EPR and Bell: CHSH with the singlet reaches 2√2 = 2.828 at the optimal angles, local hidden variables are bounded by 2 (check by enumerating all deterministic strategies). Where it fails: entanglement does not allow signaling — the reduced state of one side is unchanged by the other's measurement choice.

