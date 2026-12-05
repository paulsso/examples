# Proofreader C — quantum-mechanics book

## Summary

All 13 files read in full (order 06–12, 00, 01–05); all 12 example programs run and exit 0; theory scorecard 339/339. 21 entries (C-1 … C-21).

Counts by category (primary category of each entry):
- 1 physics/maths: 3 (C-5, C-12, C-17)
- 2 numbers: 4 (C-4, C-11, C-15, C-19)
- 3 cross-references: 9 (C-1, C-2, C-3, C-8, C-9, C-10, C-14, C-16, C-18) — 7 of these are bare unlinked "Section N.k"/"Sub chapter N.k"/"Chapter N" lists (≈120 occurrences in Ch 3, 4, 6, 7, 8, 12 and the Intro body)
- 4 consistency: 2 (C-7, C-13)
- 5 citations: 1 (C-6, format only)
- 6 language/Markdown: 2 (C-20, C-21)

By severity: error 5 (C-4, C-11, C-15, C-17, C-20); imprecise 16; typo 0.

Five most serious:
1. C-15 (Ch 2, §2.3.2): "τ is about 17 seconds times σ₀² in mm" — it is 17 *milliseconds* (factor 1000; Example 2.18 itself gives 17.28 ns at 1 μm).
2. C-11 (Intro roadmap, Ch 1): ties Davisson–Germer's 50.9° to the 100 eV wavelength 0.1226 nm; the 50.9° is for 54 eV (0.1669 nm). A 100 eV beam would give 34.8°.
3. C-4 (Ch 10, Ex. 10.9): garbled answer "121.568/9, without the reduced mass 13.500 nm"; 121.568/9 = 13.508 nm; the infinite-mass value is 121.502/9 = 13.500 nm.
4. C-17 (Ch 4, Ex. 4.12): repeats THEORY's wrong causal link "a weak 3D attraction need not bind, which is why the deuteron has no excited states" (listed in course-errors.md); the reason is z₀ ≪ 3π/2.
5. C-20 (Ch 8, §8.3.2 table): `|` inside backticks in a table splits the cells — the table renders broken.

Also notable: C-10 (Ch 12 cites §3.4.3 for "quantum particles have no trajectories", which §3.4.3 never says), C-12 (Intro: WKB prefactor "tends to 4" only at E = V₀/2), C-13 (Intro dependency table omits Ch 12 → 9, 11 and Ch 11 → 6, contradicting Ch 12's own opening), C-7 (Ch 11 says the book "does not treat" fine structure; §10.3.2 computes it).

proof-known.md items: Ch 8 unlinked refs — confirmed and extended to Ch 3, 4, 6, 7, 12 and Intro (C-1/2/3/8/14/16/18). Rayleigh/Jeans — Ch 1 and Intro fine. Intro roadmap — now fully linked. Ch 5 "smaller on every state" — phrase gone; remaining wording correct. Ch 2 "Example 1.21" — matches. Ch 10 Example 10.20 garbage eigenvalues — agree it is platform-dependent output. course-errors.md corrections are used correctly everywhere I checked (Bertrand/oscillator, inversion symmetry for Stark, "or leaves it unchanged", HF one-orbital product, same-spin Pauli, symmetrization postulate, second-moment-only, real-packet current, FFT Δp sign, grid errors of both signs, −2.77e-5 sign, 4,000/8,000 intervals, |V| in the gap) except C-17 (deuteron).


Reading order: 06, 07, 08, 09, 10, 11, 12, 00, 01, 02, 03, 04, 05.
All example programs ch01–ch12 run and exit 0 (outputs saved in C-work/outNN.txt).

## 06-tunneling.md

### C-1  [3 cross-ref] [severity: imprecise] [confidence: high]
File: 06-tunneling.md, lines ~164, 224, 303, 389, 431 (twice), 435, 491, 517; also unlinked "Chapter 4" (~25), "Chapters 4 and 5" (~172), "Chapter 3" (~323)
Text: "Section 6.3.1 computes the quantum version." / "Section 6.1.2 showed that the probabilities…" / "(Section 6.1.2)" / "Section 6.1.2 showed that a mixture is needed" / "(Section 6.2.2)" / "the two-prism effect of Section 6.1.2" / "(Section 6.4.1)" / "(Section 6.3.2)" / "the derivation of Section 6.3.1"
Problem: Bare unlinked "Section N.k.m" references to this book (same issue proof-known lists for Ch 8). Convention requires `[§6.1.2](#612-the-continuity-equation-and-r--t--1)` etc.
Fix: Replace each "Section 6.x.y" with a linked "[§6.x.y](#…)" to the corresponding in-chapter anchor; link "Chapter 4" → [Chapter 4](04-square-wells.md), "Chapters 4 and 5" → [Chapters 4](04-square-wells.md) and [5](05-harmonic-oscillator.md), "uncertainty principle of Chapter 3" → [Chapter 3](03-uncertainty.md) (or [§3.3.2](03-uncertainty.md#332-robertsons-inequality)).
Verified: grep for "Section [0-9]" in the file; headings 6.1.2, 6.2.2, 6.3.1, 6.3.2, 6.4.1 exist.

Note on ch06 otherwise: I re-derived the barrier `t` (C, D, the bracket products, 1/T), the step amplitudes, the evanescent current `2κ Im(ab*)`, the density/current cross terms of Example 6.4, the sech² WKB integral (numerically: ∫√(1−ε(1+u²))/(1+u²)du = π(1−√ε) for ε = 0.1, 0.3, 0.6), the Gamow G = 2πη limit, the exact/WKB ratio exp(πα/(4√(2V₀))), Fabry–Pérot peak/valley formulas, the asymmetric peak 4T₁T₂/(T₁+T₂)², and spot-checked ~40 prose numbers (Ry·a₀² = 3.81 eV Å², e^{2κ}=8.79, 2.354712e-2/1.419393e-4 = 166, Ex. 6.10's 1.83e-95, Ex. 6.17's 7.1e24 and 1.5, Ex. 6.18's 0.7026, Ex. 6.13's T(0.1) = 0.935469, U/Po lifetimes, Γ estimate, etc.). All correct. All in-book link anchors in every file resolve (C-work/anchors.py). Sister-book refs (computational-physics §11.2, §11.3 inverted pendulum, §12.4 packet transmission) checked against that book: correct.

## 07-two-level-systems.md

### C-2  [3 cross-ref] [severity: imprecise] [confidence: high]
File: 07-two-level-systems.md, lines ~13 (×2), 81, 89, 105, 250 (×3), 366, 413, 455 (×2), 467, 497, 637 (×3), 649, 682, 792, 878
Text: "Section 7.1.1 defines kets…", "Section 7.1.2 introduces…", "the projector of Section 7.2.2", "(Section 7.1.2 shows why)", "Section 7.4.3 returns to this distinction", "Section 7.2.1 proves…", "Sub chapter 7.3", "the n̂·σ of Section 7.4.1", "Section 7.3.1 shows…", "in the sense of Section 7.2.2", "Section 7.4.1 drives…", "(Section 7.3.2)", "as the Born rule did in Section 7.1.1", etc. (22 occurrences)
Problem: Bare unlinked in-chapter references; the convention requires Markdown links.
Fix: Replace each with "[§7.k.m](#7km-…)" (and "Sub chapter 7.3" with "[§7.3](#73-time-evolution-and-unitary-operators)").
Verified: C-work/unlinked.py; all targeted headings exist.

Note on ch07 otherwise: re-derived the rotating-frame equations (including signs of Δ and the e^{±2iωt} terms), the RWA Hamiltonian after the ħΔ/2 shift, Rabi's formula via e^{iθB}, Bloch–Siegert consistency ((Ω/4ω)² ↔ detuning Ω²/(4ω)), mixing-angle eigenvectors and cos²(θ/2) weight, Exercise 7.6 (Sσ_yS† = −σ_y), 7.7, 7.11 (√NOT), 7.13 (e^{−0.6}), 7.15 (1110.5, 1.771e5), 7.16 (phase lag (EΔt)³/12), 7.23 (0.017984), Example 7.24's 1.069844 = 2 sin(1.25)×0.5637, det H = −11.2577 from the eigenvalues. All correct. Sister-book refs (computational-physics §2.4.1 Jacobi, §12.1.2, §12.2.1, Chapter 4 normal modes) correct. Citations fine.

## 08-spin.md

### C-3  [3 cross-ref] [severity: imprecise] [confidence: high]
File: 08-spin.md, lines ~31, 49, 71, 83, 129, 266, 298, 320, 399, 419, 480, 499, 603, 607, 689, 763, 791, 795, 865 (19 occurrences)
Text: "(Sub chapter 8.4 explains both)", "(Section 8.4.1)", "(Section 8.2.1)", "Section 8.3.1", "for the reason Sub chapter 8.4 shows", "Sub chapter 8.3 watches…", "Section 8.4.2 shows…", "(Section 8.3.2)", "The atoms leaving the oven of Section 8.1.1", "by Section 8.2.1", "By Section 8.2.2 this is…", "Section 8.4.1 showed this…"
Problem: Bare unlinked in-chapter references (the known Ch 8 issue; full list here). Each target is correct in content (checked: e.g. 8.2.1 does hold S² and the a₀ ± |a| eigenvalues; 8.4.1 does read Rabi's formula off the sphere).
Fix: Link each, e.g. "[§8.4](#84-spin-in-a-magnetic-field)", "[§8.2.1](#821-products-commutators-and-anticommutators)".
Verified: C-work/unlinked.py; read each target section.

Note on ch08 otherwise: checked Example 8.1 (a = 5.18e4 m/s², 0.127 mm), binomial noise 0.0013, ΔS_z = 0.48, Pauli products/quaternions, Example 8.9 (|a| = 1.91248), Ex. 8.9 (1 ± √3), Example 8.10 matrix, R_x R_y products and axes, 8.25's +z→+x / +z→−y, Ehrenfest derivation and precession sense (γ<0 → counterclockwise, consistent with Example 8.22), Rabi via cone (sin²α), Example 8.21 (tanh = 0.002242), Ex. 8.21 (1.0217e-5; 6.7e22 protons/cm³), Ex. 8.16 (23% two-sided at 1.2σ), N-filter chain (incl. N = 1000 → 0.997536), neutron BL = 15.07 mT cm, γ_e/γ_p = 658.2, Ex. 8.26/8.27. All correct. Citations correct.

## 09-angular-momentum.md

No errors found. Checked: [L_x, L_y] term by term; [L², L_z]; Example 9.1/9.4 polynomial actions (L₊z = −(x+iy), L₋(x+iy) = −2z, √2 with C–S phase); J∓J± identity and the norm table of Example 9.5 (j = 3/2 and 5/4, all fractions); Ex. 9.6 eigenvector (1/2, 1/√2, 1/2); Ex. 9.7; U J_z U† = J_x sign convention; Example 9.10 second lowering −e^{−3iφ/2}/sin^{3/2}θ by hand; Ex. 9.10/9.11/9.13 (x/r, y/r via Y_1^{±1}); quadrature thresholds (n_θ = 5 with 2n−1 ≥ 8, N_φ = 9; Ex. 9.15 11 × 21, 121 harmonics); Example 9.17 u″ by hand; Bessel zeros and running totals of Example 9.19 (and the Na-cluster numbers 8, 20, 40, 58, 92); V_eff minimum, curvature 4, ω_r = 2ω; secant slope (l+1) − 0.015/ln 2; Ex. 9.21 (π²/8); Ex. 9.25 Richardson values (−5h²/32); spin-coherent ΔL_z = √(l/2) sin β; Robertson table; toy top l = 1.19e31, 2.9e-16 rad; Ex. 9.30, 9.32. Callbacks into Ch 5 (Gauss–Hermite in §5.2.3, Ehrenfest in §5.3.2, −h²(2n²+2n+1)/32 in §5.4.1) and computational-physics §11.1 (4.9348) verified. No unlinked references. The course-errors items for Ch 9 (fd_hamiltonian wording; 5 × 9 minimum grid; −2.77e-05 sign) are handled correctly in the text. The deuteron sentence in Ex. 9.21 does not repeat THEORY's wrong causal claim.

## 10-hydrogen.md

### C-4  [2 numbers / 6 language] [severity: error] [confidence: high]
File: 10-hydrogen.md, Exercise 10.9 answer (line ~270)
Text: "and the `2 → 1` line is at `121.568/9`, without the reduced mass `13.500 nm`, in the extreme ultraviolet."
Problem: The sentence is garbled, and the expression contradicts the number: 121.568 nm is hydrogen's Lyman α *with* the proton reduced mass (Example 10.15), and 121.568/9 = 13.5076 nm, not 13.500. The infinite-mass Lyman α is 4/(3R∞) = 121.502 nm, and 121.502/9 = 13.500 nm, which is what the exercise asks for ("for an infinitely heavy nucleus").
Fix: "and the `2 → 1` line is at `4/(3R∞Z²) = 121.502 nm/9 = 13.500 nm` (Lyman α without the reduced mass, divided by `Z² = 9`), in the extreme ultraviolet."
Verified: scipy R∞: 4/(3R∞) = 121.5023 nm, /9 = 13.5003 nm; 121.568/9 = 13.5076 nm.

### C-5  [1 physics] [severity: imprecise] [confidence: medium]
File: 10-hydrogen.md, §10.1.2 "From Three Dimensions to a Half-Line" (line ~104)
Text: "angular momentum costs kinetic energy, the more so the closer the electron comes to the axis."
Problem: The centrifugal term l(l+1)/(2r²) grows as the electron approaches the *origin* (the nucleus), r → 0; r is the distance from the centre, not from an axis.
Fix: "…the more so the closer the electron comes to the nucleus."
Verified: the term depends on r = |r| only.

Note on ch10 otherwise: re-derived the classical collapse time a₀³/(4r_e²c) (1.556e-11 s), V_eff minimum and depth, the recursion and 3s/3p polynomials and nodes ((9 ∓ 3√3)/2), Exercise 10.6 local energy, R_nl examples, Ex. 10.10 (13e⁻⁴), 10.11, 10.12 (closed forms 1 − (21/8)e⁻¹, 1 − (65/24)e⁻¹), 1/r² perturbation (γ, 0.557080 rad, 2p closed form −0.129323, eccentricity 0.36 and A = (−0.36, 0)), Li model line 677 vs 670.8 nm (within 1%), Ex. 10.15 (6.5e-6), reduced masses, Ex. 10.16–10.18 (30.3797 nm, 243.005 nm, muonic 185.84/284.7 fm/1.896 keV), fine structure (α²/32, α²/8, 10.949 GHz) and all five Hα component shifts of Ex. 10.19, Ex. 10.20/10.21, log-grid counts (3107, 1942, dx), χ-equation, the wall-shift Wronskian sign and 2Z³r_min/n³, the cusp error formula (∫(u″)² = 5 and 1/16, +h²/8, −h²/384), Ex. 10.27 (C = −7.16e-3, 63,000 points), Ex. 10.28, Ex. 10.30 ((8n−3)/n⁴ → 1/(8n⁴)), Kato log-derivatives incl. the r_min/r² = 0.01 offset. All correct. Callbacks to §5.1.2 (power series mentioned), §5.2.2 (equal sharing), §5.4.2 (Richardson) verified. Example 10.20's bisection "garbage" values are the platform-dependent output already listed in proof-known.md; I agree with that item. Citations correct. No unlinked references.

## 11-approximation-methods.md

### C-6  [5 citations / format] [severity: imprecise] [confidence: high]
File: 11-approximation-methods.md, Further reading (lines ~945–948)
Text: `- C. M. Bender and T. T. Wu, "Anharmonic oscillator", *Phys. Rev.* 184, 1231–1260, 1969.` (and the Bender–Wu 1973, Dyson 1952, Clementi–Roetti 1974 entries)
Problem: These four entries use a different format ("quoted title", *abbreviated journal* volume, pages, year) from site/BOOKS.md's required "Initials Surname, *Title*, Publisher/Venue, Year." and from every other chapter (e.g. Ch 10: "T. Kato, *On the eigenfunctions …*, Communications on Pure and Applied Mathematics, 1957."). The PDF merges all lists into one bibliography, so the mixture will show. The bibliographic content itself is correct (checked: Phys. Rev. 184, 1231 (1969); Phys. Rev. D 7, 1620 (1973); Phys. Rev. 85, 631 (1952); At. Data Nucl. Data Tables 14, 177 (1974)).
Fix: e.g. "- C. M. Bender and T. T. Wu, *Anharmonic oscillator*, Physical Review, 1969." / "- C. M. Bender and T. T. Wu, *Anharmonic oscillator. II. A study of perturbation theory in large order*, Physical Review D, 1973." / "- F. J. Dyson, *Divergence of perturbation theory in quantum electrodynamics*, Physical Review, 1952." / "- E. Clementi and C. Roetti, *Roothaan–Hartree–Fock atomic wavefunctions*, Atomic Data and Nuclear Data Tables, 1974."
Verified: compared with BOOKS.md and the Further reading of all 13 files (only Ch 11 uses quoted titles; Ch 1 has one quote, see its entry if any).

### C-7  [4 consistency] [severity: imprecise] [confidence: medium]
File: 11-approximation-methods.md, Exercise 11.14 (line ~634)
Text: "relativistic fine structure, which this book does not treat, separates the `2p` levels by about `4.5 × 10⁻⁵ eV`."
Problem: Ch 10 §10.3.2 ("Beyond the Bohr Levels", Example 10.17) does treat fine structure at the level of the Dirac formula and computes exactly this splitting, E(2p3/2) − E(2p1/2) = α²/32 hartree = 4.5283e-5 eV. "Does not treat" contradicts that and misses a natural callback.
Fix: "relativistic fine structure, whose size [§10.3.2](10-hydrogen.md#1032-lines-in-vacuum-and-in-air) computed (Example 10.17), separates the `2p` levels by `4.53 × 10⁻⁵ eV`."
Verified: read 10-hydrogen.md lines ~591–608.

Note on ch11 otherwise: re-derived the order-k hierarchy and E⁽ᵏ⁾ = ⟨n⁰|V|n⁽ᵏ⁻¹⁾⟩, Ex. 11.1 (Catalan series), Ex. 11.2 (⟨x²⟩ box), Ex. 11.3 (0.0762 eV, −2.88e-6 eV), the box matrix element and E⁽²⁾ closed form (−0.0021945), Ex. 11.5 bound 0.0022070, the (a+a†)⁴|0⟩ ladder and E⁽²⁾ = −21/8, ⟨4|x⁴|4⟩ = 30.75, Ex. 11.8 root 0.60208, Example 11.11 binomial ratios, optimal truncation numbers (½ of 0.0208, ×20 improvement), Example 11.13/11.14 (−0.1 ± √0.34; good states 0.870/0.493), square-box s = 256/(81π⁴) and nodal lines, the n = 2 Stark radial integral −3√3, ±0.1588 meV, 7.6 D, α = 9/2 (Dalgarno–Lewis shape, 2p share 66%, 1s shift −2.32e-7 meV), Ex. 11.14 field 1.43e5 V/m, Gaussian trial (a³ = 3/4, (3/4)^{4/3}), the "nine times" comparison, Eckart numbers, tail ratios, Ex. 11.15/11.16/11.17, helium ladder (all eV conversions, 2.66 eV, 0.38 eV, Koopmans 24.98 eV, E_corr −1.144 eV), Ex. 11.20/11.21. All correct. Course-errors items for Ch 11 (inversion symmetry for no linear Stark; "or leaves it unchanged"; HF = best product of one shared orbital; 4,000/8,000 *intervals*) are all handled correctly. No unlinked references.

## 12-entanglement-and-bell.md

### C-8  [3 cross-ref] [severity: imprecise] [confidence: high]
File: 12-entanglement-and-bell.md, lines ~5 ("Sub chapters 12.1 and 12.2", "Sub chapters 12.3 and 12.4"), 87, 111, 348, 449, 476, 550, 650, 677, 699
Text: "That is why, in Sub chapter 12.2, …", "the triplet and the singlet of Section 12.2.2", "(formalized in Sub chapter 12.3)", "The two-particle wave function of Sub chapter 12.1", "introduced in Section 12.3.2", "of Section 12.3.3", "Section 12.4.3 rests on that fact.", "the Bell test of Sub chapter 12.4", "the rotational invariance of Section 12.3.2"
Problem: Bare unlinked in-chapter references.
Fix: Link each: "[§12.2](#122-the-exchange-force)", "[§12.2.2](#1222-overlap-spin-and-hunds-rule)", "[§12.3](#123-entanglement)", "[§12.1](#121-identical-particles)", "[§12.3.2](#1232-the-schmidt-decomposition)", "[§12.3.3](#1233-density-matrices-and-the-partial-trace)", "[§12.4.3](#1243-no-signaling)", "[§12.4](#124-epr-bell-and-no-signaling)".
Verified: C-work/unlinked.py plus manual read of line 5; anchors to be confirmed by the site build (my slugger resolved all existing links).

### C-9  [3 cross-ref] [severity: imprecise] [confidence: medium]
File: 12-entanglement-and-bell.md, §12.1.1 "Bosons and Fermions" (line ~48)
Text: "`P₁₂` is Hermitian and unitary, both an observable and a symmetry in the sense of [§7.2.1](07-two-level-systems.md#721-hermitian-operators)."
Problem: §7.2.1 covers Hermitian operators (observables) only; unitary operators are introduced in §7.3.1. The link supports only half the claim.
Fix: "…both an observable ([§7.2.1](07-two-level-systems.md#721-hermitian-operators)) and a unitary symmetry ([§7.3.1](07-two-level-systems.md#731-unitary-operators-and-the-propagator))."
Verified: read 07 §7.2.1 and §7.3.1.

### C-10  [3 cross-ref] [severity: imprecise] [confidence: medium]
File: 12-entanglement-and-bell.md, §12.1 intro (line ~13)
Text: "Quantum particles have no trajectories ([§3.4.3](03-uncertainty.md#343-what-the-uncertainty-principle-says))"
Problem: §3.4.3 discusses ensemble spreads, Heisenberg's microscope and Gabor's limit; there is no statement there (or anywhere in 03-uncertainty.md, grep "trajector") that quantum particles have no trajectories. The callback claims the section said something it does not. (Confirmed after reading all of Ch 3.)
Fix: Either drop the link ("Quantum particles have no trajectories, since position and momentum are never both sharp ([§3.3.2](03-uncertainty.md#332-robertsons-inequality))") or point to wherever Ch 2/3 actually makes the point.
Verified: read all of 03-uncertainty.md, and grep.

Note on ch12 otherwise: verified Example 12.1 values, Leibniz expansion signs in Ex. 12.4, filling sums (19, 55; Ex. 12.6 0.3760 eV, 7.145, 20.682 eV), the exchange-term algebra, ⟨x²⟩_n and ⟨1|x|2⟩ derivations (Ex. 12.8), ∫ψ₁²ψ₂² = 1, Ex. 12.7 (0.110377; distributions differ — course-error handled), Ex. 12.9 (4/(3π), ½ ± 2I²), ⟨n|x|m⟩ table, Ex. 12.10 (17/(32π²)), Dirac identity/S² values, the contact-limit expansion (∫((ψ₁ψ₂)′)² = 5π², 1 − (5π²/2)w²), Schmidt/entropy numbers (H₂(¾) = 0.811278), U c Uᵀ = det(U)c, ρ_A = cc†, singlet correlations, local-model lune fraction θ/π, CHSH algebra, mismatch triangle form S = 2ΣM − 2, game ½ + S/8, Tsirelson 𝓑² identity, 2√(1 + sin²2t) (Horodecki), Ex. 12.22/12.24, no-signaling algebra, Example 12.26 σ = 0.0035. All correct. Course-errors items (same-spin qualification, symmetrization postulate vs [H,P₁₂] = 0, "only the second moment coincides") are all handled correctly. The excerpt in §12.4.3 shows `branch / p`, the module's known NaN-for-p = 0 bug (course-errors); the text makes no claim it would contradict. Citations correct.

## 00-introduction.md

### C-11  [2 numbers / 3 comparison] [severity: error] [confidence: high]
File: 00-introduction.md, roadmap, Chapter 1 paragraph (lines ~265–267)
Text: "de Broglie's matter waves give a 100 eV electron the wavelength 0.1226 nm, which is why Davisson and Germer saw electrons diffract from nickel at 50.9°, against the 50° they measured."
Problem: The 50.9° belongs to Davisson and Germer's 54 eV electrons, λ = 0.1669 nm (Ch 1 Example 1.19: sin θ = λ/d, d = 0.215 nm). A 100 eV electron (λ = 0.1226 nm) would give sin θ = 0.570, θ = 34.8°. "which is why" ties the angle to the wrong energy.
Fix: "de Broglie's matter waves give a 100 eV electron the wavelength 0.1226 nm and a 54 eV electron 0.1669 nm, which is why Davisson and Germer saw 54 eV electrons diffract from nickel at 50.9°, against the 50° they measured."
Verified: 01-planck-and-photons.md lines 688–698 (Example 1.19); arcsin(0.1226/0.215) = 34.8°.

### C-12  [1 physics] [severity: imprecise] [confidence: high]
File: 00-introduction.md, roadmap, Chapter 6 paragraph (lines ~333–334)
Text: "The WKB estimate `e^{−2∫κ dx}` gets the exponent right but misses a prefactor that tends to 4 for a thick rectangular barrier."
Problem: The missing thick-barrier prefactor is 16E(V₀ − E)/V₀² (Ch 6 §6.4.2 and its table), which equals 4 only at E = V₀/2 (its maximum) — the case of Example 6.21. In general it is anywhere between 0 and 4.
Fix: "…misses the prefactor `16E(V₀ − E)/V₀²` of a thick rectangular barrier (4 at `E = V₀/2`)."
Verified: 06-tunneling.md lines 706, 719, 748.

### C-13  [4 consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Dependencies between chapters" table (lines ~421–434) and the following paragraph
Text: "| 6 Scattering, tunneling | 2, 4 | (none) |", "| 11 Approximation methods | 5, 7, 9, 10 | (none) |", "| 12 Identical particles, Bell | 7, 8, (3), (4) | (none) |"; "Chapter 6 is a branch that nothing later needs"
Problem: Ch 12's own opening says it draws on "`s(s + 1)` from Chapter 9 and perturbation theory from Chapter 11", and §12.2.2 uses first-order perturbation theory (linked §11.1.1) and §9.1.2. Ch 11 §11.4.2 uses the WKB tail of §6.4.2 (linked) and points to Ch 6 for tunnelling rates. The table omits these.
Fix: Row 12 Uses: "7, 8, (3), (4), (9), (11)"; row 11 Uses: "5, 7, 9, 10, (6)", Used by: "(12)"; row 9 Used by: "10, 11, (12)"; row 6 Used by: "(11)"; and soften "Chapter 6 is a branch that nothing later needs" to "Chapter 6 is a branch that later chapters touch only lightly".
Verified: 12-entanglement-and-bell.md line 9 and §12.2.2; 11-approximation-methods.md lines 785, 802.

### C-14  [3 cross-ref] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, body text outside the roadmap (82 occurrences): lines 94, 95, 100–102, 111–119, 125, 188–193, 199–242, 436–463, 481, 490, 495–508, 563–564, 583–586, 655, 690–726, 738–751, 775, 800, 826, 840
Text: e.g. "Chapter 10 derives both, and Chapter 11 gets within a few percent…", "bound states in wells (Chapter 4), tunnelling through barriers (Chapter 6)…", "The transfer-matrix method of Chapter 6…"
Problem: The Introduction's own "References" paragraph (line ~835) says references inside the book are links, and the book convention requires Markdown links; only the roadmap headings are linked. (Line 508 "§2.3–2.4 and §12.2" and line 840 are sister-book refs and fine; 655 is a quoted output format, fine.)
Fix: Link at least the first mention of each chapter in each section/paragraph, e.g. "[Chapter 10](10-hydrogen.md)"; or, if the editor decides the Introduction is exempt, say so in the References paragraph.
Verified: C-work/unlinked.py.

Note on intro otherwise: checked (eˣ−1)/x values, the 2.6908 crossover (X³/3 = π⁴/15), Wien x and b, 543.8 nm, 0.1226 nm, Gaussian doubling times (29.9 fs; ~1.04 million years), Δx Δp = 0.568ħ (+13.6%), ⌈16/π⌉ = 6, [a, a†] trace, Ch 7–12 roadmap numbers, Δx Δp formula for the n-th box state, CHECK_CLOSE semantics (book_check.py), summary-line format, theory scorecard 339/339 (ran it), environment versions (Python 3.11.15, NumPy 2.4.6, SciPy 1.17.1), sister-book §2.3–2.4/§12.2, air factor 2.76e-4. All correct. The roadmap is now fully linked (proof-known item resolved). No "Rayleigh 1900" attribution in the Intro (proof-known item OK).

## 01-planck-and-photons.md

No errors found. Checked: mode counting and g(ν); Example 1.1 shell agreement (2.9e-5) and R ≈ 1700; phase-space area 2πE/ω; Example 1.2 SE; Example 1.3 RJ energies and aT⁴; Ex. 1.2 (1.065e17 modes, 0.44 J/m³, ×72,000); Example 1.4/1.5 (one in 22,000; 249 nm); X = (π⁴/5)^{1/3} = 2.6908 and 0.3254 share; Ex. 1.5 Bernoulli series and 1.39e-7 residual; Ex. 1.6 root 0.18769 → 10.66 GHz; Lambert-W substitution; b/T table, 2.47 eV peak photon; σ formula, solar flux and luminosity; Ex. 1.7/1.9 (883 nm, 17.0 μm, 5.60); Example 1.10 (3653 s); stopping voltages/thresholds; Millikan fit (413 nm cut leaves 5 points); Ex. 1.10/1.12; photon table; "x from 69 to 120"; photon counts/spacings; Compton (1.57%, 5 ppm of visible); Ex. 1.13–1.15; de Broglie table; relativistic factors (4.6%, 40%); Ex. 1.16–1.18 (0.1798 nm, 101.1, 20.75 vs 20.44 keV); Davisson–Germer (50.9°, 32.54 eV), Ex. 1.19/1.20 (45.0°, 7.43 keV); He and C60 wavelengths; phase/group velocity and the water-wave comparison; Ex. 1.21 (0.5482c, 1.8241c); two-slit numbers (Examples 1.22–1.24, sinc² heights); Ex. 1.23 (w = d → single slit of width 2d); ½ + 1/π; Example 1.27 (5.3553 pm, 0.4127c, 124 km); thermal wavelengths (4.30 nm, 0.0190 nm); Ex. 1.26 (37), Ex. 1.27 (1.06e-5). Rayleigh 1900 / Jeans 1905 attribution as in course-errors. Citations correct. No unlinked references.

## 02-schrodinger-equation.md

### C-15  [2 numbers] [severity: error] [confidence: high]
File: 02-schrodinger-equation.md, §2.3.2 "The Spreading Time" (line ~647)
Text: "For an electron `ħ/m ≈ 1.16 × 10⁻⁴ m²/s`, so `τ` is about 17 seconds times the square of `σ₀` in millimetres."
Problem: τ = 2mσ₀²/ħ = 2 × (10⁻³ m)²/(1.158 × 10⁻⁴ m²/s) = 0.0173 s for σ₀ = 1 mm, i.e. 17 *milliseconds*, not 17 seconds (factor 1000). Example 2.18 itself gives τ = 17.276 ns at σ₀ = 1 μm, which scales (×10⁶) to 17.3 ms at 1 mm.
Fix: "…so `τ` is about 17 milliseconds times the square of `σ₀` in millimetres."
Verified: hand computation; consistent with Example 2.18's 17.2760 ns at 1 μm.

Note on ch02 otherwise: checked Examples 2.1–2.3 (erf values; 2 ln 10 = 4.6), Ex. 2.1 (1.0622519), Ex. 2.2, Example 2.5 and Ex. 2.5 (4/(3π), α = 0.941), ⟨p⟩ = ħk₀ derivation, Ex. 2.7–2.9 (neutron 0.1809 nm, 2187 m/s), dark/bright fringe logic, heat-equation norm and its completed square (Ex. 2.12), lattice E₁ (1 − cos πh)/h², parabola coefficients 8√15/(nπ)³ and ⟨H⟩ = 5 with 1/n⁴ tail, Bohr-frequency sign convention (Ex. 2.13 and α(t) = α(0) − ωt consistent), Ex. 2.15 (4π²), closed form/σ(t)/Example 2.16, Ex. 2.17 (e⁻¹⁸ tail), spreading times (0.1728 fs, 2.267 μs, 1.31e6 mass ratio), chirp slope t/(4σ₀⁴ + t²), real-packet current 0.0417 (course-errors item handled), Ex. 2.19–2.21, continuity derivation, Ex. 2.23, wrap-around fraction 0.1590, characteristic-function shortfall 0.189%, lattice lag (0.67% + 0.125%), Ex. 2.25 (0.0355), Ex. 2.26 (64.34, −58.68). The "Example 1.21" callback matches Ch 1 (proof-known item OK). Sister refs (computational-physics §11.2, §11.2.1, §12.3.1) exist. Citations correct. No unlinked references.

## 03-uncertainty.md

### C-16  [3 cross-ref] [severity: imprecise] [confidence: high]
File: 03-uncertainty.md, lines ~25, 37, 39 (×2), 130, 255, 294, 324, 744
Text: "the operator on the right of the Schrödinger equation of Chapter 2", "Section 3.1.2 shows that ⟨A⟩ is the average…", "(Operators acting on the Gaussian of Chapter 2). Take the Gaussian packet of Chapter 2…", "This is why Chapter 2's real packets spread in place", "so by Chapter 1 it describes…", "the Hamiltonian of Chapter 2 is H = T + V", "the \"zero-point\" energy of Chapters 4 and 5", "evolves the Chapter 2 packet"
Problem: Bare unlinked references to this book (the example *title* on line 39 can stay plain, but the running text should link).
Fix: e.g. "[§2.2.1](02-schrodinger-equation.md#221-from-plane-waves-to-a-wave-equation)", "[§3.1.2](#312-the-measurement-postulate)", "[§2.3](02-schrodinger-equation.md#23-the-free-gaussian-wave-packet)", "[§2.3.2](02-schrodinger-equation.md#232-spreading-chirp-and-the-classical-limit)", "[§1.3.1](01-planck-and-photons.md#131-the-de-broglie-hypothesis)", "[Chapters 4](04-square-wells.md) and [5](05-harmonic-oscillator.md)".
Verified: C-work/unlinked.py.

Note on ch03 otherwise: checked ⟨D⟩ = i⟨P⟩/ħ; |c_n|² = 960/(n⁶π⁶) and Ex. 3.5 (Σ = 1); trapezoid offset 5 − 5h²; ⟨H²⟩ tail 30 − 120/(π²N); Example 3.6 heavy-tail claims (≈30 % of variance from n ≥ 9, ≈3 ppm probability; SE 0.007); Ex. 3.6; boundary term of Example 3.8; Example 3.11 (10⁻¹⁶⁸⁸); origin phase (103); box momentum density derivation (Ex. 3.14), 4/π³, p⁻⁴ tail and ⟨p⁴⟩ slope 4π; [X, T_fd] = iP exactly; ⟨cos kh⟩ = 0.999375 and 0.978842; ||[X, P]||_F = √396/2 = 9.9499; Robertson chain and equality condition; sech state π/6; Ex. 3.21 (ħ/√2); chirp covariance t/4; box products incl. n = 2 (1.67029); FD ⟨p²⟩ = 4 sin²(πh/2)/h²; coherent aliasing Σ(p + 2πm/h)⁻² = (h/2)²/sin²(ph/2), π⁴/16, (π²/3)(4 ln 2 − 1) = 5.8316, 0.295h·0.568 = 0.168h; Ex. 3.25/3.26; Heisenberg microscope (= h = 4π·ħ/2); Gabor numbers; Ex. 3.31/3.33. All correct. The course-errors item on the sign of the FFT Δp error is handled correctly (book says positive, coherent aliasing). Citations correct.

## 04-square-wells.md

### C-17  [1 physics / course-errors] [severity: error] [confidence: high]
File: 04-square-wells.md, Exercise 4.12 answer (line ~403)
Text: "A weak three-dimensional attraction need not bind, which is why the barely bound deuteron has no excited states."
Problem: This repeats the causal claim that course-errors.md flags as wrong in THEORY.md (Ch 4 answer 4). That a weak 3D attraction need not bind (threshold z₀ > π/2) does not explain why the deuteron has no excited state; the reason is that a second s state needs z₀ > 3π/2, and the deuteron's well is only just over the first threshold. (Ch 9's Exercise 9.21 and Ch 4's own line ~363 word it acceptably; this answer does not.)
Fix: "A weak three-dimensional attraction need not bind. The deuteron's well is only just above the first threshold `z₀ = π/2`, far below the `z₀ = 3π/2` that a second s state would need, which is why it has no excited states."
Verified: course-errors.md (Intro item 2); the odd-branch threshold argument of the same answer gives the second s state at z₀ = 3π/2.

### C-18  [3 cross-ref] [severity: imprecise] [confidence: high]
File: 04-square-wells.md, lines ~7 (×4), 60, 208, 264, 275, 447, 613, 648, 669, 745, 762, 764, 767, 824, 934
Text: "Sub chapter 4.1 solves…", "(Sub chapter 4.4 explains the matrix)", "(Section 4.2.3)", "an effect Section 4.4.3 measures", "the grid calculations of Sub chapter 4.4", "it previews Sub chapter 4.4", "(Section 4.4.3)", "Compare the step of the finite well in Section 4.4.2", "for a reason Section 4.4.2 explains", "(Section 4.4.2)", "which Section 4.4.3 computes", "as the walls of Sub chapter 4.1 quantize…"
Problem: Bare unlinked in-chapter references (18 occurrences). (Lines 68 and 719, "the computational-physics book proves in its §11.2.1", are sister-book refs and correct.)
Fix: Link each, e.g. "[§4.4](#44-finite-differences-for-bound-states)", "[§4.2.3](#423-root-finding-and-the-spectrum)", "[§4.4.2](#442-convergence-and-the-edge-of-a-step)", "[§4.4.3](#443-the-box-around-the-well)", "[§4.1](#41-the-infinite-square-well)".
Verified: C-work/unlinked.py plus manual check of lines 68/719.

Note on ch04 otherwise: checked E ≥ ħ²/(2mL²) floor; Example 4.3 (3.8258, 1.2899 = (0.5679/0.5)²); Ex. 4.3 period 4/(3π); ħ²/m = 0.0762 eV nm²; Examples 4.4/4.5 (274.8, 538.5, 4396 nm; 6.61 nm); Ex. 4.4/4.5; matching conditions and log derivatives; Example 4.6 (κ, 1/κ, quarter wave); Ex. 4.9 (0.0346); Example 4.9 (9.7536 eV, levels); phase-form root equations of Example 4.12; effective-width estimate and its derivation, Example 4.13 percentages, Ex. 4.14 (−126.9072, 1.7e-4); delta well (jump, κ = mα/ħ², a = π²/4 threshold, (2/3)α³a); Example 4.16 deficit scaling; Ex. 4.16–4.18; lattice delta well (r² + 2αhr − 1 = 0, E(h), α⁴h²/8, −α⁶h²/16; Ex. 4.19 r = 0.9704499); Example 4.19/Ex. 4.21 (π⁴h²/24, π⁶h⁴/720); kinetic and edge error formulas of Example 4.20 (incl. (h²/3)V₀κψ(a)² via Euler–Maclaurin; +0.94e-3 remainder = wall shift); Richardson table; naive-step 54.6× and −(dE₀/da)h/2; Ex. 4.24 (5.762e-3, 2.653e-4); E = 0 crossing d = 0.850, L = 3.70; wall-shift Wronskian derivation and sign; Ex. 4.26 (d = 8.19, L = 18.4, 1.4 per decade); Example 4.26 factors 4.4–5.7. All correct. The course-errors item that grid errors have both signs is handled correctly (Example 4.20, Ex. 4.22). Citations correct.

## 05-harmonic-oscillator.md

### C-19  [2 numbers] [severity: imprecise] [confidence: medium]
File: 05-harmonic-oscillator.md, after Example 5.17 (line ~606)
Text: "A macroscopic oscillation, with `|α|²` of order `10²⁷` (Example 5.2), fluctuates by parts in `10¹³`"
Problem: Δn/⟨n⟩ = 1/|α| = 1/√(2.98 × 10²⁷) = 1.8 × 10⁻¹⁴ (or 3 × 10⁻¹⁴ for exactly 10²⁷), i.e. a few parts in 10¹⁴, not parts in 10¹³.
Fix: "…fluctuates by a few parts in `10¹⁴`".
Verified: hand computation with Example 5.2's n = 2.98e27.

Note on ch05 otherwise: checked the Lennard-Jones curvature 72ε/r_m² and V‴ = −1512ε/r_m³; Example 5.2 (x₀ = 15.896 nm, 48 μK, 1.296e-16 m, 2.98e27); Ex. 5.1/5.2; factorization and [a, a†]; Ex. 5.4; H_n(0) formula; recurrence; classical 1/3; Ex. 5.8 (0.11161); x, p matrix elements and signs; ⟨x⁴⟩ = 3(2n²+2n+1)/4; Ex. 5.10, 5.12 (13.75; N ≥ n + k/2 + 1); truncation diag(1,…,1,−(N−1)) and (N−1)/2; D_N recurrence and Γ(9/2); coherent-state algebra, Ex. 5.14/5.15; ⟨x⟩(t) general arg α (course-errors item handled); Ehrenfest; (|0⟩+|1⟩)/√2 widths; squeezed-state moment equations, 1.081658, −6.11 dB; Ex. 5.17–5.19 (2.380039; 0.998437 → −2.828393; 0.416667); Example 5.23/5.24 and Ex. 5.21; Ritz/FD comparison; Richardson ×1597; Example 5.27 turning points; Ex. 5.22–5.24 (221/336, h = 0.0123, h = 0.04, −1/6, n ≈ 64). The proof-known "smaller on every state" phrase does not occur any more; the remaining statements ("smaller than p²/2 for every p", "the grid's operator is smaller") are about the kinetic operator / the oscillator and are correct. Sister refs (computational-physics §11.1.2 oscillator ladder with the same −h²(2n²+2n+1)/32, §11.3 Numerov) verified. Citations correct. No unlinked references (line 64 "every Chapter 5 function of qm.py" is a module grouping, fine).

## Additional items found by automated scans (all files)

### C-20  [6 language / Markdown] [severity: error] [confidence: high]
File: 08-spin.md, table "50/50 mixture … superposition" (lines ~615–622)
Text: header `| | 50/50 mixture of `|+z⟩` and `|−z⟩` | superposition `(|+z⟩ + |−z⟩)/√2` |` and row `| each atom is | up or down, we don't know which | in one definite state, `|+x⟩` |`
Problem: A `|` inside backticks in a table cell splits the cell in GitHub-flavoured Markdown (the known pitfall in course-errors.md). The header row has 8 unescaped pipes against 4 in the separator row, so the table renders broken.
Fix: Escape the ket bars inside the table: `` `\|+z⟩` ``, `` `\|−z⟩` ``, `` `(\|+z⟩ + \|−z⟩)/√2` ``, `` `\|+x⟩` `` (GFM accepts `\|` inside code spans in tables), or write the kets without code spans.
Verified: pipe-count scan of every table row in all 13 files (C-work script); this is the only table affected.

### C-21  [6 language] [severity: imprecise] [confidence: low]
File: 11-approximation-methods.md, Exercise 11.17 (line ~751)
Text: "for any trial family `φ_s(x) = s^{−1/2}φ(x/s)` and `H = p²/2 + |x|ᵖ`, the optimal `s` satisfies `2⟨T⟩ = p⟨V⟩`"
Problem: `p` is used both for the momentum and for the power of the potential in the same formula, which is confusing for a first-time reader.
Fix: Use another letter for the exponent, e.g. `H = p²/2 + |x|^q` and `2⟨T⟩ = q⟨V⟩`, `−2T₁/s³ + qV₁s^{q−1} = 0`, "For `q = 4`".
Verified: reading.

Automated scans found no doubled words, no `$…$` LaTeX, and no other broken tables; the code span split across lines 650–651 of the Introduction is valid CommonMark.

