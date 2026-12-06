# Proofreader B notes: advanced-quantum-mechanics

## Summary (proofreader B, read back to front: 12 → 01, then 00)

All 13 files read in full; THEORY.md, DOCUMENTATION.md (skimmed), aqm.py (relevant functions) and site/BOOKS.md consulted; all 12 chapter programs run (exit 0). 39 findings.

| Category | error | imprecise | typo | total |
|---|---|---|---|---|
| 1 physics / mathematics | 2 (B-27, B-29) | 7 (B-2, B-8, B-17, B-18, B-19, B-34, B-35) | – | 9 |
| 2 numbers | 3 (B-12, B-30, B-33) | 4 (B-1, B-11, B-20, B-22) | – | 7 |
| 3 cross-references | 7 book-rule link violations (B-6, B-10, B-23, B-25, B-28, B-31, B-38) | 3 (B-3, B-4, B-16) | 1 (B-14, sister-book form) | 11 |
| 4 consistency | – | 7 (B-7, B-13, B-15, B-24, B-26, B-36, B-37) | – | 7 |
| 5 citations | – | – | – | 0 |
| 6 language | – | – | 5 (B-5, B-9, B-21, B-32, B-39) | 5 |
| **total** | **12** | **21** | **6** | **39** |

Five most serious:
1. **B-33** (Intro, Ch 7 roadmap): "tracks six measured half-lives … to within 1.2 decades" is THEORY.md's number from the confirmed `alpha_decay_log10_half_life` bug; Chapter 7 itself (correct formula) finds Po-210 off by −1.61 decades and the other five within 0.47.
2. **B-27** (Ch 2, Exercise 2.1): both displayed polarization identities have the wrong sign of the Im term (‖φ + iψ‖² = … − 2 Im⟨φ|ψ⟩ with the book's inner-product convention); the two errors cancel, so the conclusion survives but the working is false.
3. **B-12** (Ch 9, Exercise 9.14): "Even a strong laboratory field moves the ground state by less than a part in 10¹⁰ of its binding energy" is false for the exercise's own 10⁸ V/m case (1.7 × 10⁻⁷).
4. **B-29** (Ch 1, after Example 1.2): an ensemble of three pure qubit states with weights has eight real parameters, not "five".
5. **B-34 / B-35** (Intro): two THEORY.md claims that course-errors.md corrected are restated uncorrected in the Introduction although the chapters have the corrected versions: "T₂ ≤ 2T₁ for any qubit obeying a Lindblad equation", and the 21 cm 56 ppm remainder listed as "recoil, QED and the proton's finite size" without the +80 ppm Breit term. (Close runners-up: B-30, "π/8 is a quarter of the way" — it is half; B-19, Ch 7 repeats THEORY's "from a = 3 on" for the textbook double-well formula.)

Exercise coverage: all 88 THEORY.md exercises (7 per chapter for Ch 1–8, 8 for Ch 9–12) appear with full, correct answers; the mapping is recorded at the end of each chapter's section below. Every proof-known.md item checked: roadmap links done; σ₋ convention stated correctly (Intro, Ch 10); Sakurai–Napolitano normalization stated correctly for the edition cited (medium confidence, B-26 note); 88/88 exercises present; Ch 2 → Chapter 1/12 links still missing (B-28); Ch 10's six Chapter 1 links still missing (B-10); Ch 4 → Chapter 6 link still missing (B-23). Every course-errors.md correction is used correctly in the chapters (Ch 1 cross terms, Ch 2 y/z/x order and Stone, Ch 3 Edmonds and 4–10 allowed elements, Ch 4 B = Nδ and residue, Ch 5 mod 2π, Ch 6 fixed target / screening / threshold law, Ch 7 correct Gamow formula, Ch 9 √3 regime and Breit, Ch 10 T₂ argument, Ch 11 0.0625408, Ch 12 n_fock = 20 artefact); the exceptions are the Introduction (B-33–B-37) and Ch 7's "from a = 3 on" (B-19).


## 12-dirac.md


### B-1  [numbers] [severity: imprecise] [confidence: high]
File: 12-dirac.md, §12.1.1, after Example 12.2 (line ~67)
Text: "At `p = 0.1m`, a 2.5 keV electron, two terms are good to six digits"
Problem: exact 0.00498756 vs two-term 0.00498750 differ by 6e-8, a relative 1.2e-5: five significant digits (six decimal places).
Fix: "two terms are good to five significant digits"
Verified: from the quoted output, (0.00498756 − 0.00498750)/0.00498756 = 1.2e-5.

### B-2  [physics] [severity: imprecise] [confidence: high]
File: 12-dirac.md, §12.2.3, Exercise 12.13 answer (line ~503)
Text: "Example 12.13 concerns spin perpendicular to the momentum."
Problem: In Example 12.13 `p = (0.3, −0.4, 1.2)` and the spin is along `z`, which is mostly *along* the momentum, not perpendicular to it. What makes `[H, Σ_z]` nonzero is the momentum component `p_⊥` perpendicular to the spin axis.
Fix: "Example 12.13 concerns spin along a fixed axis that is not the direction of motion; the commutator is proportional to the momentum component `p_⊥` perpendicular to that axis."
Verified: `[H, Σ_z] = 2i(p_yα_x − p_xα_y)` (line ~453), which depends only on `p_x, p_y`; for the example `p̂·ẑ = 1.2/1.3 = 0.92`.

### B-3  [cross-reference / consistency] [severity: imprecise] [confidence: high]
File: 12-dirac.md, §12.3.1 intro (line ~513)
Text: "The Pauli equation of the quantum mechanics book (its Chapter 8) contains a spin term `−g(q/2m)S·B` with `g = 2` taken from experiment."
Problem: The quantum mechanics book's Chapter 8 (§8.4.1) writes `H = −μ·B = −γS·B`, `γ = gμ_B/ħ`, with the *measured* `g = −2.0023` for the electron (sign of the charge absorbed into `g`); it never writes a "Pauli equation" with `−g(q/2m)S·B` and `g = 2`. This chapter's convention (`q` explicit, `g = +2`) differs in sign from the prerequisite book's, which a reader will trip over.
Fix: "The quantum mechanics book (its §8.4.1) wrote the spin Hamiltonian as `−μ·B` with `μ = γS` and took the electron's `g ≈ −2.0023` from experiment (its sign there carries the electron's negative charge). Written with the charge `q` explicit, the same term is `−g(q/2m)S·B` with `g ≈ 2`. Here `g = 2` comes out."
Verified: read quantum-mechanics/book/08-spin.md lines 760–776; grep finds no "Pauli equation" or "g = 2" in that chapter.

### B-4  [cross-reference] [severity: imprecise] [confidence: high]
File: 12-dirac.md, §12.4.1 intro (line ~734)
Text: "The quantum mechanics book (its §6.2.1) found partial reflection above a potential step and total reflection below it."
Problem: The QM book's §6.2.1 is "Above the Step"; total reflection below the step is §6.2.2 ("Below the Step: Total Reflection and Penetration").
Fix: "(its §6.2.1 and §6.2.2)" or "(its §6.2)".
Verified: quantum-mechanics/book/06-tunneling.md headings.

### B-5  [language] [severity: typo] [confidence: high]
File: 12-dirac.md
- line ~763: trailing space after "At `V₀ = 2` the reflection is total." (harmless).
No other language problems found in Chapter 12.

Chapter 12 checks that passed (for the record): every displayed algebraic step in §12.1–12.4 re-derived (KG current and Coulomb mapping, Exercise 12.6/12.17 expansions, γ⁵² sign count, Dirac→Weyl unitary, [H,Σ_z], [H,L_z], Pauli reduction and [π_x,π_y], Landau E², Klein step matching and R,T, Zitterbewegung closed forms and the p = m/√2 maximum); numbers recomputed: Ex 12.2 (s = 0.040812, 10.32 keV), Ex 12.5 (Z = 68: 0.250757), Ex 12.15, Ex 12.16 (9.7%), Ex 12.19 (34.215 / 29.650 keV), Ex 12.21 (r = 4.342481, R = 0.391428), Example 12.24 (V₀ = 0.99, 4), Ex 12.24 (0.84%, three-loop 1.48e-8), Ex 12.25. THEORY Ch 12 exercises 1–8 all present with full answers (Examples 12.9, 12.3+12.6, 12.13, 12.17, 12.20–12.21, 12.22, 12.26–12.27, 12.29). All links/anchors in the book resolve (script B-work/links.py).

## 11-quantum-information.md

### B-6  [cross-reference] [severity: error (book rule)] [confidence: high]
File: 11-quantum-information.md, six places
Text / Problem: bare, unlinked in-book section references, which the reference convention forbids:
- line ~29: "the Hadamard gate `H` of §11.1.2" → `[§11.1.2](#1112-the-standard-gates)`
- line ~112: "Bernstein–Vazirani (§11.4.1)" → `([§11.4.1](#1141-deutschjozsa))`
- line ~178: "the Bell state `|Φ⁺⟩` of §11.2.2" → `[§11.2.2](#1122-bell-states-and-the-ebit)`
- line ~303: "phase kickback (§11.4.1)" → `([§11.4.1](#1141-deutschjozsa))`
- line ~375: "as teleportation does in §11.3.1" → `[§11.3.1](#1131-teleportation)`
- line ~448: "superdense coding (§11.3.2)" → `([§11.3.2](#1132-superdense-coding))`
Fix: link each as shown (check the generated anchor of "11.4.1 Deutsch–Jozsa"; the en dash is dropped by the slugger).
Verified: grep plus my link script (B-work/links.py); headings exist with those numbers.

### B-7  [consistency] [severity: imprecise] [confidence: medium]
File: 11-quantum-information.md, Examples 11.18, 11.23, 11.26, 11.29, 11.30 (lines ~537, 705, 803, 897, 915); 01-density-operators.md, Examples 1.6, 1.16, 1.18, 1.20, 1.24, 1.27 ("This is THEORY.md's n-th exercise"); 12-dirac.md (10× "the theory text's n-th exercise / worked example (x) of the theory text"); see also B-24 for Ch 4
Text: "THEORY.md's worked example …", "The THEORY.md exercise: …", "THEORY.md's Exercise 8 applies …"
Problem: The book replaces THEORY.md in the PDF (site/BOOKS.md), so a reader of the book has no "THEORY.md". Four chapters name it in three different ways (Ch 1 and 11 "THEORY.md", Ch 12 "the theory text", Ch 4 "the course's theory companion"); the other eight never do. The Introduction (line ~137) introduces the term "theory companion", so that is the natural single form. A bare file name in a textbook's running text reads oddly in the PDF.
Fix: Either drop these phrases, or use one form everywhere, e.g. "the theory companion's Exercise 8" (the term the Introduction already defines).
Verified: grep "THEORY.md\|theory text" over book/*.md (counts: ch01 6, ch11 5, ch12 10, others 0).

### B-8  [mathematics] [severity: imprecise] [confidence: high]
File: 11-quantum-information.md, §11.1.3 "Solovay–Kitaev…" (line ~262) and after Example 11.10 (line ~275)
Text: "If the angles `kθ` are spread evenly, the best of the first `K` powers lies about `2π/K` from a target" … "the `2π/K` law of an evenly sprinkled circle"
Problem: `K` evenly spread points have spacing `2π/K`, so the nearest one is at most `π/K` (on average `π/2K`) from a target. The table agrees with `π/K`, not `2π/K`: K = 1000 → 2.57e-3 (π/K = 3.1e-3, 2π/K = 6.3e-3); K = 10000 → 2.41e-4 (3.1e-4 vs 6.3e-4).
Fix: "lies within about `π/K` of a target (the points are `2π/K` apart)"; and "the `1/K` law of an evenly sprinkled circle".
Verified: arithmetic against the quoted Example 11.10 output.

### B-9  [language] [severity: typo] [confidence: medium]
File: 11-quantum-information.md
- line ~913: "the periodic state comes from `x → aˣ mod n`, and its period yields the factors of `n`" — `n` is the number of qubits throughout the chapter; use another letter for the number to be factored, e.g. "`x → aˣ mod L` … the factors of `L`".

Chapter 11 checks that passed: all hand derivations (Example 11.5 phases, Euler product, cos θ = (2√2−1)/4 and 4x²+4x−7 = 0, Exercise 11.6 product, teleportation Bell-basis coefficients, Exercise 11.11 transpose trick, D₂ = ½ by hand, Exercise 11.16 F = (2+λ)/3 = 0.789293, Example 11.24 3/7, 1/7, 1/35, Grover p-values at k = 25 (M = 4), k_opt for M = 3, QFT product form and phases 0.5/0.25/0.625, gate counts 60/220, Exercise 11.24, Example 11.30's 0.9133 (strict "within 1")). Sister-book refs checked: QM Example 12.12 (parameter count), QM §8.4.3 (neutron interferometry), QM §12.4.1 (gloves), computational-physics §9.1.2 (mutual information). THEORY Ch 11 exercises 1–8 all present with full answers (Ex 11.4; Ex 11.11+11.9; Ex 11.9+11.6; Ex 11.14; Ex 11.17; Example 11.23+Ex 11.19; Ex 11.21 with the corrected 0.0625408; Example 11.30); worked examples (a)–(c) = Examples 11.18, 11.26, 11.29.

## 10-open-systems.md

### B-10  [cross-reference] [severity: error (book rule; known item)] [confidence: high]
File: 10-open-systems.md, lines ~7, 21, 35, 93, 152, 193
Text: "the density operator and partial trace of Chapter 1", "the partial trace over `E` that Chapter 1 introduced", "In the language of Chapter 1", "the same freedom that Chapter 1 found for ensembles", "the Peres test for entanglement of Chapter 1", "the column completion of Chapter 1 used there for Naimark's theorem"
Problem: the six plain-text "Chapter 1" references listed in proof-known.md are still unlinked.
Fix: link each, preferably to the exact section: partial trace → `[§1.3.1](01-density-operators.md#131-…)` (whichever section defines it), weighted deck → `[Chapter 1](01-density-operators.md)`, ensemble freedom → the HJW section (§1.2.x), Peres test → `[§1.3.3](01-density-operators.md#133-…)`, Naimark column completion → `[§1.4.3](01-density-operators.md#143-naimark-dilation-and-information)`. (Exact anchors to be filled in from Chapter 1's headings.)
Verified: grep; link script.

### B-11  [numbers] [severity: imprecise] [confidence: high]
File: 10-open-systems.md, after Example 10.27 (line ~865)
Text: "Watching the qubit fifty times per Rabi period nearly freezes it."
Problem: `γ_φ = 50Ω` is a dephasing rate fifty times the Rabi *angular frequency*; a Rabi period is `2π/Ω`, so that is about `50 × 2π ≈ 314` dephasing times per Rabi period, not fifty.
Fix: "Dephasing at fifty times the Rabi frequency nearly freezes the qubit."
Verified: arithmetic (`γ_φ · 2π/Ω = 100π`).

Chapter 10 checks that passed: SIGMA_MINUS convention stated once (line 9) and used consistently (σ₋ takes |1⟩ to |0⟩; ground at r_z = +1; amplitude-damping Bloch map p + (1−p)r_z); T₂ ≤ 2T₁ uses the corrected argument (late times, relaxation to the ground state, phase-covariant generators only), not THEORY's flawed "every Lindblad term" claim; re-derived the OBEs and the precession axis (Ω, 0, −Δ), steady state, FWHM, Exercise 10.7 gauge shift, Exercise 10.19 (ρ₀₁ = i/3, purity 7/9), Exercise 10.20 rate-equation reduction, Exercise 10.22 (c(t) from the master equation), parity formula R = (e + c)/(1 + ce), Pauli-channel weight p_x = −0.0171 and Choi 2p_x, Zeno expansion term +π⁴/(32N²), slow eigenvalue of the (v, w) block; numbers: A(2p) = (2/3)⁸α⁵mc²/ħ and |⟨1s|r|2p m⟩|² = 2¹⁵/3¹⁰ a₀², Ex 10.9 0.5343, Ex 10.16 4.7992 / 0.00830 / 0.00817, Ex 10.23 230.26, Ex 10.24 0.996920, RK4 R(−x) values and the 2.785294 limit (computational-physics book §3.2.1, verified). THEORY Ch 10 exercises 1–8 all present with full answers (Examples 10.1+10.7, 10.4+10.5, §10.3.1 "Why T₂ cannot exceed 2T₁"+10.17, 10.21, 10.18, 10.24, 10.26, 10.13); worked examples (a)–(c) = 10.16/10.11, 10.20, 10.23.

### B-16  [cross-reference] [severity: imprecise] [confidence: high]
File: 12-dirac.md, after Example 12.19 (line ~655)
Text: "What [Chapter 9](09-atomic-structure.md) saw as a coincidence is a symmetry"
Problem: Chapter 9 does not call it a coincidence; it says the opposite: "This is not a coincidence." (§9.1.3, line ~256) and "A conspiracy that clean has a deeper reason: in the Dirac equation …" (line ~262).
Fix: "What [Chapter 9](09-atomic-structure.md#913-spinorbit-coupling-and-the-j-only-formula) traced to the Dirac equation is, more precisely, a symmetry: …"
Verified: read 09-atomic-structure.md lines 254–262.

## 09-atomic-structure.md

### B-12  [numbers] [severity: error] [confidence: high]
File: 09-atomic-structure.md, Exercise 9.14 answer (line ~642)
Text: "Even a strong laboratory field moves the ground state by less than a part in `10¹⁰` of its binding energy."
Problem: At `10⁶ V/m` the shift is 56 kHz = 2.3 × 10⁻¹⁰ eV, i.e. 1.7 × 10⁻¹¹ of 13.6 eV (true). But at `10⁸ V/m`, the other field of the same exercise, it is 560 MHz = 2.3 × 10⁻⁶ eV, 1.7 × 10⁻⁷ of the binding energy; even at 10⁷ V/m it is 1.7 × 10⁻⁹. The sentence is false for the exercise's own second case.
Fix: "At `10⁶ V/m` the ground state moves by about two parts in `10¹¹` of its binding energy; even at `10⁸ V/m`, far beyond static laboratory fields, by less than a part in `10⁶`."
Verified: 5.5987e4 Hz × h = 2.316e-10 eV; 5.5987e8 Hz × h = 2.316e-6 eV; ratios to 13.606 eV.

### B-13  [consistency (cross-book)] [severity: imprecise] [confidence: high]
File: 09-atomic-structure.md, §9.1.3 (line ~212); see also B-3 (Ch 12)
Text: "The electron's spin magnetic moment is `μ = −g_s (e/2m) S` with `g_s = 2` (the quantum mechanics book, §8.4.1; …)"
Problem: The cited section writes `μ = γS`, `γ = gμ_B/ħ` with the electron's `g = −2.0023` (negative; the sign of the charge is in `g`). This book uses `g_s = +2` with an explicit minus sign. Same physics, opposite sign convention for the electron's `g`; the citation suggests the QM book uses this book's form.
Fix: add a clause: "(the quantum mechanics book, §8.4.1, writes the same moment as `γS` with `g = −2.0023`, putting the electron's negative charge into `g`; here `g_s` is positive and the sign is explicit)". Make the same remark once in Ch 12 §12.3.1 (B-3) or the Introduction's notation list.
Verified: quantum-mechanics/book/08-spin.md lines 767–771.

### B-14  [cross-reference (sister-book form)] [severity: typo] [confidence: high]
Files: 09-atomic-structure.md line ~595; 04-golden-rule.md lines ~138 and ~223
Text: "The first course's Example 11.18 found the same value…"; "the shift that Example 11.1 of the first course found"; "the two-level formula of the first course (§7.4.1 there)"
Problem: The book's convention cites the prerequisite as "the quantum mechanics book, §N.k" (and that is what every other chapter does). These three use "the first course" with a section/example number, which a reader cannot resolve to a book.
Fix: "The quantum mechanics book's Example 11.18 …"; "the shift that the quantum mechanics book's Example 11.1 found"; "the two-level formula of the quantum mechanics book, §7.4.1".
Verified: grep; the targets exist (QM Example 11.18 is the grid Stark calculation; QM §7.4.1 is Rabi oscillations).

### B-15  [consistency] [severity: imprecise] [confidence: medium]
Files: 10-open-systems.md §10.2.1 (line ~305) vs 04-golden-rule.md §4.4.2 and 09-atomic-structure.md Exercise 9.18 (line ~791)
Text: Ch 10: "`A = ω³|d|²/(3πε₀ħc³)`, `d = e⟨f|r|i⟩`"; Ch 9: "the electric-dipole formula of §4.4.2 with `e²|d|²/ε₀` replaced by `μ₀|μ|²`" and "effective dipole length `d = μ_B/(ec)`"
Problem: `d` is a dipole *moment* (C m) in Ch 10 but a dipole *length* (m) in Ch 9 (and in the module's `spontaneous_emission_rate(omega, dipole_length)`); Ch 4 writes `|⟨f|r|i⟩|²` explicitly. A reader moving between chapters meets two meanings of `d` in the same formula.
Fix: In Ch 9 Ex 9.18 write "with `e²|⟨f|r|i⟩|²/ε₀` replaced by `μ₀|μ|²`" and "an effective dipole length `|⟨f|r|i⟩| = μ_B/(ec)`", or rename Ch 10's symbol consistently.
Verified: read the three passages and aqm.spontaneous_emission_rate docstring.

### B-17  [physics] [severity: imprecise] [confidence: high]
File: 09-atomic-structure.md, §9.3.2 "Fine Structure and the Lamb Shift Get in the Way" (line ~669)
Text: "and `2p₃/₂` lies `10.95 GHz` above both."
Problem: 10.95 GHz is the `2p₃/₂–2p₁/₂` interval; `2p₃/₂` lies about 9.9 GHz above `2s₁/₂` (Example 9.21's own diagonal: 10949.3 − 1057.8 = 9891.5 MHz).
Fix: "and `2p₃/₂` lies `10.95 GHz` above `2p₁/₂` (9.9 GHz above `2s₁/₂`)."
Verified: from the diagonal (1057.845, 0, 10949.3) MHz quoted in Example 9.21.

Chapter 9 checks that passed: ⟨p⁴⟩ trick and ⟨(E−V)²⟩ values; radial moments by Hellmann–Feynman and the force argument; Darwin coefficient and ⟨δr²⟩ = ¾(ħ/mc)²; B′ and the factor 2 before Thomas; Exercise 9.6 identity both signs; (5/256)α⁶mc² for the 2p interval (computed: coefficient 0.0195319 vs 5/256 = 0.0195313); g_J values; m_j = ±½ blocks and Exercise 9.10 levels (−0.5474/−0.4477); Example 9.15 deviations; z-matrix element −3a₀; CG factors −1/√3, √(2/3) → √3, −√6 (the corrected √3 eℰa₀ regime is used, as course-errors.md requires); Dalgarno–Lewis; Unsöld bound; α_d in SI 7.4195e-41 and 0.6668 Å³; hyperfine formula from the contact term; Breit 79.9 ppm included (as course-errors.md requires); Ex 9.17 34.4 ppm / 33.3 ppm; Ex 9.18 A = 2.869e-15 s⁻¹, 11.0 Myr; Ex 9.19 muonium 4464.2 MHz, +202 ppm; Bethe 135.644 MHz × 7.6621 = 1039.3 MHz; Ex 9.20 8127 MHz, ratio 7.820; QM refs §10.1.1, §10.2.2 (virial), §11.3.1, §11.3.2, §7.4.2, Example 10.17 (−1.8113e-4 eV) all verified. THEORY Ch 9 exercises 1–8 all present with full answers (Ex 9.5, 9.6, 9.7, 9.11, Examples 9.20–9.21+Ex 9.16, Examples 9.17–9.19, Ex 9.17, Example 9.26); worked examples (a)–(c) = 9.7, 9.11–9.13, 9.24.

## 08-path-integrals.md

### B-18  [mathematics] [severity: imprecise] [confidence: high]
File: 08-path-integrals.md, §8.4.1 "The Van Vleck Determinant" (line ~824)
Text: "Since `−∂S_cl/∂x_a = p_a`, the prefactor is `|∂p_a/∂x_b|`"
Problem: The prefactor of the displayed formula is `√(|∂p_a/∂x_b|/(2πħ))`, not `|∂p_a/∂x_b|`; it is the *squared* modulus `|K|²` that is proportional to `|∂p_a/∂x_b|` (as Example 8.21 checks).
Fix: "the squared prefactor is `|∂p_a/∂x_b|/(2πħ)`" (or "the prefactor is `√(|∂p_a/∂x_b|/(2πħ))`").
Verified: compare with the displayed Van Vleck formula two lines above and with `|K|² = |S_ab|/(2πħ)` (line ~357).

Chapter 8 checks that passed (no other findings): Fresnel integral and principal root; free-kernel derivation; composition (Exercise 8.1) and update rule (Exercise 8.9); Strang BCH coefficients (+[B,[B,A]]/12 − [A,[A,B]]/24); Example 8.4 continuum action ½ + 0.01π²; Exercise 8.6 S₄ = 0.58; two-slit phase xd/t₂, fringes ±7.854 and single-slit 0.005066; S_cl, quadratic term (π² − 1)/4 and Exercise 8.11 (−0.3831a²); K/K₀ phase −t(x_a² + x_a x_b + x_b²)/6; lattice oscillator matching cos ω̃ε = 1 − ω²ε²/2, M = m sin ω̃ε/ω̃ε and expansions (Exercise 8.13); Hessian eigenvalues and Morse = Maslov count (Exercise 8.16); Euclidean action sign; Euclidean lattice cosh ω̃Δτ = 1 + Δτ²/2 and the Δτ⁴ term 3u⁴/1280 (Exercise 8.20); Exercise 8.17 (9.99583); Exercise 8.19 (rectangle-rule error 2e^{−2π²Δτ/h²} ≈ 9.7e-4, matches the module-bug note in course-errors.md); kink x = a tanh(τ/2), S₀ = 2a²/3 and the 24%/4% comparison; Exercise 8.21 scaling 2^{−2/3} × 1.0603621; Exercise 8.22; J₀ stationary phase and next term; Brownian-bridge variance ε(1 − 1/N) and mean speed; prepoint factor and Exercise 8.26 values. Sister-book refs checked: QM §1.1.2, §1.4.1, §2.3.1 (σ(5), σ(10) are there), §5.4.1, §7.3.1; computational-physics §1.3.2 (Richardson), §10.1.2 (transfer matrix in Ising enumeration), §12.3.2 (BCH). In-book: Example 2.5 in §2.1.2 is the 2π rotation (correct). THEORY Ch 8 exercises 1–7 all present with full answers (Examples 8.7, 8.21+8.8, 8.11+8.12, 8.14+8.17, 8.16, 8.23, 8.18); worked examples = 8.6, 8.9, 8.15.

## 07-wkb.md

### B-19  [physics/numbers] [severity: imprecise] [confidence: high]
File: 07-wkb.md, after Example 7.24 (line ~837)
Text: "The textbook formula looks *better* than the instanton from `a = 3` on, but by a coincidence of errors."
Problem: This is THEORY.md's "From a = 3 on it is closer" claim, which course-errors.md flags as true only for the sampled `a`. With the chapter's own numbers: at `a = 10` the naive/instanton ratio is 0.93826 (Example 7.25) while exact/instanton ≈ 1 − 71/(72·66.67) = 0.985, so the textbook formula is ~4.8% off and the bare instanton only ~1.5%. The textbook formula is closer only for roughly `3 ≤ a ≲ 7` (crossover where 1 − 71/(72S₀) ≈ (1 + naive/inst)/2, S₀ ≈ 35). The next section itself says the textbook error is a permanent 7% while the instanton's vanishes, so "from a = 3 on" contradicts §7.4.3's own conclusion.
Fix: "For `a = 3` to 5 the textbook formula looks *better* than the bare instanton, but by a coincidence of errors that does not last (Example 7.25)."
Verified: ratios from Examples 7.24–7.25 and the 71/(72S₀) correction (computed for a = 5…10).

### B-20  [numbers] [severity: imprecise] [confidence: high]
File: 07-wkb.md, Exercise 7.19 answer (line ~682)
Text: "doubling the field gives `T ≈ e^{−G} = 1.473×10⁻³`, nearly a thousandfold more"
Problem: 1.473e-3 / 2.169e-6 = 679 (= e^{G} with G = 6.52). "Nearly a thousandfold" overstates it by ~50%.
Fix: "about 680 times more".
Verified: arithmetic; G = 2√(2m)W^{3/2}/(3ħeF) = 6.5205 recomputed in SI.

Chapter 7 checks that passed: residual ε = ½ƛƛ″ − ¼ƛ′² and ψ″ expansion; ramp ε = 5/(32|x|³); S₁ = (i/2)ln p; current |C|²/m; oscillator tail expansion (Exercise 7.3, 1 + 3/(16x²)); Exercise 7.2 1/(8E²); Exercise 7.4 d = 5^{2/3}ℓ; Exercise 7.5 (0.30100 vs 0.29751); Airy asymptotics and the factor 2; Exercise 7.6 (ℓ = 0.3365 nm, 0.1968 nm, 4.57 ℓ); Bohr–Sommerfeld phases; bouncer formula and ℓ, mgℓ; Exercise 7.12 neutron numbers (0.6016 peV, 5.869 µm, 13.72 µm); Morse formula and level values; Langer substitution, Exercise 7.10 integral, l(l+1) 2p value −0.136455 (+9.16%); x⁴ scaling, Exercise 7.13 Beta-function proof, |x|^k law; Gaussian variational 0.681420; Exercise 7.15 n ≥ 188; WKB node condition and Exercise 7.16; Airy-patch amplitude A² = 2πℓ/T½; Langer uniform approximation; Kemble/parabola G = π(V₀ − E)/ħω; Gamow integral, 2G₀ and its expansion (Exercise 7.23: −85.187, +2.175, 87.922); Example 7.20 numbers (μc², R, b, V(R)); Example 7.21 uses the *correct* t½ = ln2·(2R/v)e^{2G} (model − measured −1.61 … +0.01, as course-errors.md requires); Geiger–Nuttall slope 1.7034; Exercise 7.21 decades; double-well curvature, barrier, kink, S₀, instanton prefactor 4a/√π, √(e/π). QM refs checked: §5.2.1 (Example 5.10, 1/3), §6.3.1, §6.4.2 (G convention stated), §7.4.1, §10.1.2, §11.2, §11.4.1, Example 6.23 (97.4, 10⁴); computational-physics §11.1. THEORY Ch 7 exercises 1–7 all present with full answers (Examples 7.4, 7.13+Ex 7.10, 7.14–7.15, 7.12, 7.11, 7.22, 7.26); worked examples = 7.8/7.15, 7.24–7.25, 7.21.

## 06-scattering.md

### B-21  [language] [severity: typo] [confidence: medium]
File: 06-scattering.md
- Exercise 6.24 answer (line ~872): "The p wave contributes `1.3 × 10⁻⁴` of this." reads as a fraction; it is the absolute contribution (12 sin²δ₁/0.01 = 1.3 × 10⁻⁴ out of 3.98682, a fraction 3.3 × 10⁻⁵). → "The p wave contributes `1.3 × 10⁻⁴` to this sum."
No other problems found in Chapter 6.

Chapter 6 checks that passed: spherical-wave current; classical hard-sphere and Rutherford orbit formulas (Exercises 6.1–6.2, 4.732116); reduced mass and E_cm (3653.2 MeV, 4.9004 MeV; Exercise 6.3); Green's-function normalization −m/(2πħ²) and the flux 1 + (kr)²/2; (2π)³⟨k′|V|ψ⁺⟩; Fraunhofer phase and Exercise 6.5; radial Green's function; Born integral and Gaussian/square-well transforms (Exercises 6.7–6.9); Yukawa forward/backward ratio; Rutherford limit and Example 6.10 numbers (227.514 MeV fm, k = 0.9784 fm⁻¹, ratio 0.99999896); fixed-target caveat present (as course-errors.md requires); screening: η = 22.3, d/a_TF = 2ημ/k = 0.24° (the corrected classical statement, not the notebook's Born-only claim); counting rate 95/s; Exercise 6.11 (2999), 6.12 (29.5, 4.86, 5.50 fm); Born validity at low and high energy; Yukawa threshold 1.6798; Example 6.13 Richardson; Rayleigh expansion; partial-wave f and σ; Numerov recursion and the tan δ code; Exercise 6.17 second-order sign argument; unitarity bound and the 79%/80% figures; Born phase shifts via Q_l, Q₀(3/2) = ½ ln 5; Exercise 6.18 on-shell δ term; threshold law stated for fast-falling potentials (as course-errors.md requires); p-wave limit (1 − x cot x)/x² − 1/3 = 0.024574; a = R[1 − tan K₀R/K₀R]; Levinson table; effective-range pole condition and deuteron a = 5.415 fm; Exercise 6.22 (20.4 b, 2.77 b, 17.65 b); Exercise 6.23 12/13; hard-sphere phase shifts and the 12–55% / factor 5–60 statements; Exercise 6.25 soft sphere (0.2384, 0.6683, 0.9000); 2πa² estimate and edge strip; Babinet/Airy pattern; black-disk model in Example 6.28; Exercise 6.26–6.27. Sister-book refs checked: QM §2.4.1, §4.2.2, §6.1.1, §6.1.2, §6.3.2, §9.2.2, §9.3.1–2, §10.3.1; computational-physics §11.3 (Numerov). THEORY Ch 6 exercises 1–7 all present with full answers (Example 6.10, Ex 6.10, 6.18, 6.24, 6.21, 6.22, 6.23); worked examples = 6.15, 6.12/6.18, 6.21, 6.26.

## 05-geometric-phases.md

### B-22  [numbers] [severity: imprecise] [confidence: high]
File: 05-geometric-phases.md, after Example 5.4 (line ~185)
Text: "They add at `T = 20` and nearly cancel at `T = 50`, which therefore leaks less than the slower turn at `T = 200`."
Problem: At `T = 20` the boundary terms do not add: the interference factor is `sin²(ΩT/2) = 1.9891e-3/6.1307e-3 = 0.32` (ΩT/2 = 10.031 = 3π + 0.606), against 1 for constructive addition. In the table no row is near full addition (T = 5: 0.25, T = 20: 0.32, T = 50: 0.014, T = 200: 0.25).
Fix: "They nearly cancel at `T = 50` (`sin²(ΩT/2) = 0.014`, Exercise 5.4) and only partly at `T = 5`, 20 and 200 (0.25–0.32), so `T = 50` leaks less than the slower turn at `T = 200`."
Verified: ratios of the quoted columns; Ω = √(1 + (π/2T)²) recomputed.

No other problems found in Chapter 5.

Chapter 5 checks that passed: amplitude equation and ⟨m|ṅ⟩ identity; Example 5.2 values (sin²(½) = 0.229849, ½ sin 1); Exercise 5.3 (A′ = A + 1); integration-by-parts factor iħ/(E_n − E_m); rotating-frame Rabi reduction H′ = (ω₀/2)σ_z − (W/2)σ_y and envelopes; Exercise 5.4 (50π, 25.0123 = 8π − 0.1204, 0.0144); sudden overlap 4√2/(3π), P₂ = ½, Exercise 5.5 general P_n and P₃ = 0.129691; Exercise 5.6 (|⟨2|∂_L 1⟩| = 4/(3L), 11.103, 9π/8); LZ eigen-weights and the 8V/3 window; η = ħα/(8V²); Fresnel fast limit; Exercise 5.10 P/η⁵ values; Exercise 5.11 (3.50e-3, 0.945, 3%); Berry curvature −½ sin θ and the monopole; Foucault numbers (88.92°, 271.08°/day, 11.33°/h); Bargmann expansion e^{−iA·ΔR}; Pancharatnam/geodesic polygon; spin-j phases mod 2π (j = 3/2 → +π/2, consistent with course-errors.md's mod-2π note); Exercise 5.14 derivation; Exercise 5.16 c = 3.876; Aharonov–Anandan rotating-frame solution, first-order expansion and Exercise 5.17 numbers (−1.806416, −1.594358), exact ⟨H⟩ = E′ + (ω/2)cos θ′; Exercise 5.19 (3.2e-5); AB phase 1.5193 rad, h/e, h/2e; boxed particle −2cos(π/7); Chern/degree sign conventions and the gap-closing points. QM refs §7.4.1–7.4.3, §8.3.1, §8.4.2–8.4.3 verified. THEORY Ch 5 exercises 1–7 all present with full answers (Ex 5.9, Example 5.8, Example 5.17+Ex 5.14, Ex 5.15, Example 5.5, Example 5.21, Examples 5.23–5.24+Ex 5.22); worked examples = 5.10, 5.15, 5.18.

## 04-golden-rule.md

### B-23  [cross-reference] [severity: error (book rule; known item)] [confidence: high]
File: 04-golden-rule.md, opening (line ~9)
Text: "the Born approximation of Chapter 6 is the golden rule for scattering"
Problem: plain-text in-book reference (proof-known.md item), still unlinked.
Fix: "the Born approximation of [Chapter 6](06-scattering.md#62-the-born-approximation)".
Verified: grep / link script.

### B-24  [consistency] [severity: imprecise] [confidence: medium]  (extends B-7)
File: 04-golden-rule.md, Examples 4.7, 4.17, 4.19, 4.21 (lines ~302, 650, 736, 775)
Text: "This is Exercise 1 of the course's theory companion." (and Exercises 3, 7, 5)
Problem: A third phrasing for THEORY.md (Ch 1 and 11: "THEORY.md's …"; Ch 12: "the theory text's …"; Ch 4: "the course's theory companion"). See B-7; pick one form book-wide (or drop the attributions).
Verified: grep.

(Sister-book form issues in Ch 4, lines ~138 and ~223, are listed under B-14.)

No other problems found in Chapter 4.

Chapter 4 checks that passed: interaction-picture derivation; V_I = λ(σ_x cos t + σ_y sin t) and ‖[V_I(0), V_I(π/2)]‖ = 2λ²; Example 4.3 hand integrals and secular term; Exercise 4.4 sign chain; Example 4.4 rotating frame and P = 0.464554; Exercise 4.5 (16π²b⁶ = 2.47e-6); constant switch-on and Example 4.5 values; harmonic amplitude, Example 4.6 term sizes (0.047943, 0.000700) and ratio 68; Exercise 4.6 (Hermiticity → B coefficients); Exercise 4.7 (admixture 0.002500 vs exact 0.002481); sinc² height/width/area, x = 1.39156; Lorentzian ratio 1 − (1 − e^{−at})/(at); Exercise 4.8 (0.886 MHz); Exercise 4.9 (0.9028π = 2 Si(2π)); Rabi expansion; Exercise 4.10–4.11 (0.5322, 6.659e-4, 4718); golden-rule derivation; Example 4.11 scales; state counting incl. photons 8πν²/c³; Weyl wall term 3πR²/8 and 9/(4R); 2D DOS and Exercise 4.13 count; memory kernel, its area Γ and the half-delta; resolvent, infinite-ladder cot, band-edge c = 4V²/(δB) = 0.007191, Z² = 1.014539 (the residue/intercept ln Z² = 0.0144 is stated, as course-errors.md requires; band width uses B = Nδ, not W); Exercise 4.16 (0.039490, 1.00967, 0.039872); quadratic start and crossing at 2π/B; Bixon–Jortner echo (2/e)² and the second revival (x = 3 ± √5, 0.3819, 525.80); Exercise 4.18 (0.836, 0.325, 0.036); sudden box (32/(9π²), ½, P₃); tritium overlap 16√2/27, 5 keV kinematics (v = 19.0 au, 0.0525 atomic times), ⟨H_new⟩ = −1.5 E_h; Exercise 4.21 (−½, 0.952332); Einstein A derivation (8π/3 polarization sum), 2p integral 128√6/243, A = (4/3)αω³|r|²/c² = (2/3)⁸α⁵mc²/ħ, 6.6e7 atomic times; Lyman-α 121.50 → 121.57 nm, 6.2649e8; Exercise 4.24 (81/(64√6) = 0.516689, 1.6734e8). QM refs checked: §1.1.1, §5.1.2, §7.4.1, Example 7.18 (Bloch–Siegert), §10.3.1, §11.1, §11.1.2, Example 11.1. THEORY Ch 4 exercises 1–7 all present with full answers (Example 4.7, Ex 4.10, Example 4.17 with the derivation in §4.3.3, Ex 4.21, Example 4.21, Example 4.24+Ex 4.23, Example 4.19); worked examples = 4.9–4.10, 4.13–4.16, 4.20, 4.23.

## 03-clebsch-gordan.md

### B-25  [cross-reference] [severity: error (book rule)] [confidence: high]
File: 03-clebsch-gordan.md, eight places
Text / Problem: unlinked in-book references:
- line ~7: "…the rotations (…) and parity (…) of Chapter 2." → `[Chapter 2](02-time-reversal.md)`
- line ~9: "The Zeeman shifts of Sub chapter 3.3" → `[Sub chapter 3.3](#33-tensor-operators-and-the-wignereckart-theorem)`
- line ~107: "an extra label of the kind written `α` in Sub chapter 3.3" → same link
- line ~222 (Exercise 3.6) and ~511: "the swap rule of Sub chapter 3.4" → `[§3.4.1](#341-phases-of-the-coefficients)` (the swap rule is there)
- line ~656: "(Section 3.3.3)" → `([§3.3.3](#333-the-projection-theorem-and-the-landé-factor))`
- lines ~881 and ~924: "the symmetries of Section 3.2.3", "By the definition of Section 3.2.3" → `[§3.2.3](#323-wigner-3j-symbols)`
Fix: as listed (verify the generated slugs for headings with "–" and "é").
Verified: link script; headings exist.

### B-26  [consistency (cross-book)] [severity: imprecise] [confidence: high]  (same issue as B-3/B-13)
File: 03-clebsch-gordan.md, §3.3.3 "The Landé g-Factor" (line ~746)
Text: "`μ = −μ_B(L + g_s S)`, with … `g_s ≈ 2` (the quantum mechanics book, §8.4.1; …)"
Problem: the cited QM §8.4.1 writes the electron's `g = −2.0023` (sign inside `g`); this book uses `+g_s` with an explicit minus. Needs the one-line convention note proposed in B-13, or the citation reworded.
Verified: quantum-mechanics/book/08-spin.md line 771.

No other problems found in Chapter 3 (the course-errors.md items are handled correctly: Edmonds is shown to coincide with this book's normalization, only Sakurai–Napolitano differs by √((2J+1)/(2J′+1)); Example 3.20 counts 10/6/6/4 allowed elements, not "12 to 48"). The Sakurai–Napolitano form quoted (divide by √(2J+1) of the ket) is, to my knowledge, unchanged in the 3rd edition (eq. 3.11.31) — confidence medium, not checked against the book.

Chapter 3 checks that passed: J algebra and J² flip-flop form; Example 3.2/3.6 matrix entries; triangle counting and Exercise 3.3; lowering constructions (Examples 3.4–3.5, Exercises 3.4–3.5) including J₊|0 0⟩ = 0 coefficients; Exercise 3.9 (18 non-zero); J₊ recursion and alternating signs, Exercise 3.11 ratio −1/√2; Racah formula evaluations (Example 3.12, Exercise 3.12); 2916 = 54²; j₂ = ½ and J = 0 closed forms, d-electron values and Exercise 3.14; 3j definition, symmetries, Exercises 3.15–3.16 (1/√6, √(2/15)); spherical components and Exercise 3.17; rank-2 lowering T₁, T₀ = √(2/3)(3J_z² − J²), diagonal ±√6; Exercise 3.18; Wigner–Eckart blocks (82 of 108 forbidden), ⟨1‖L₁‖0⟩ = √2; ⟨J‖J‖J⟩; Exercises 3.19–3.20 (−2/√3, √2/3); Exercise 3.21; projection factors 2/3, 1/3, 4/3, −1/3; ⟨½ ½|S_z|3/2 ½⟩ = −√2/3; Zeeman shifts and Exercise 3.23 (1.3341064, 28.0087 GHz, 16.2 MHz); Exercise 3.24 g values; Example 3.27 ⟨L_z⟩ = (1 ± 2√2/3)/2; Exercise 3.27 phase (−1)^{2J+2J′} = +1; Exercise 3.28 Sakurai relation; line strength sum rule (12). QM refs §9.1.2 (Example 9.4 sign), §9.4.1, §12.2.2, §12.3.1 checked. THEORY Ch 3 exercises 1–7 all present with full answers (Ex 3.4, Example 3.5, Ex 3.25, Ex 3.15, Ex 3.22, Ex 3.23, Ex 3.19); worked examples = 3.13, 3.20, 3.24.

## 02-time-reversal.md

### B-27  [mathematics] [severity: error] [confidence: high]
File: 02-time-reversal.md, Exercise 2.1 answer (line ~91)
Text: "`‖φ + iψ‖² = ‖φ‖² + ‖ψ‖² + 2 Re⟨φ|iψ⟩ = ‖φ‖² + ‖ψ‖² + 2 Im⟨φ|ψ⟩`" … "`‖Aφ − iAψ‖² = ‖Aφ‖² + ‖Aψ‖² − 2 Im⟨Aφ|Aψ⟩`"
Problem: With the book's inner product (antilinear in the first slot), `Re⟨φ|iψ⟩ = Re(i⟨φ|ψ⟩) = −Im⟨φ|ψ⟩`, so the first identity has the wrong sign; likewise `Re⟨Aφ|−iAψ⟩ = +Im⟨Aφ|Aψ⟩`, so the second also has the wrong sign. The two errors cancel and the conclusion `Im⟨Aφ|Aψ⟩ = −Im⟨φ|ψ⟩` is right, but both displayed identities are false.
Fix: "`‖φ + iψ‖² = ‖φ‖² + ‖ψ‖² + 2 Re⟨φ|iψ⟩ = ‖φ‖² + ‖ψ‖² − 2 Im⟨φ|ψ⟩`" and "`‖Aφ − iAψ‖² = ‖Aφ‖² + ‖Aψ‖² + 2 Im⟨Aφ|Aψ⟩`, so `Im⟨Aφ|Aψ⟩ = −Im⟨φ|ψ⟩`".
Verified: numerically with random vectors in C³: ‖φ + iψ‖² − ‖φ‖² − ‖ψ‖² = 2.16587 = −2 Im⟨φ|ψ⟩ (np.vdot convention).

### B-28  [cross-reference] [severity: error (book rule; partly known)] [confidence: high]
File: 02-time-reversal.md, eleven places
Text / Problem: unlinked in-book references:
- line ~7: "Chapter 1 gave the states" → `[Chapter 1](01-density-operators.md)`; "Chapter 12 builds the Dirac equation" → `[Chapter 12](12-dirac.md)` (the two proof-known items)
- line ~21: "the density operator `|ψ⟩⟨ψ|` of Chapter 1" → `[Chapter 1](01-density-operators.md#111-…)` (a third Chapter-1 mention, not in proof-known.md)
- line ~65 and ~410: "Sub chapter 2.3" → `[Sub chapter 2.3](#23-time-reversal)`
- lines ~67 and ~513: "(Section 2.1.2)" → `([§2.1.2](#212-generators-translations-and-rotations))`
- line ~157: "Section 2.3.2" → `[§2.3.2](#232-time-reversal-with-spin)`
- line ~634: "Compare Section 2.2.1" → `[§2.2.1](#221-noethers-theorem-in-quantum-mechanics)`
- lines ~648 and ~867: "Section 2.4.2" → `[§2.4.2](#242-integer-spin-no-protection)`
Fix: as listed (check generated slugs).
Verified: link script; headings exist.

No other problems found in Chapter 2. Course-errors items handled correctly: Stone's theorem is stated with strong continuity (line ~121); the spin-1 invariant vectors are identified in the correct order y, z, x (lines ~727, ~786).

Chapter 2 checks that passed: Example 2.2 difference |c − c*| max|ψ_i|; Exercises 2.2–2.3; translation operator; group commutator R_z(+ε²) and [J_x, J_y] = iJ_z; 2π rotation and Exercise 2.5 characters (1.800894, 2.243220); Robertson bound; Noether derivation; Example 2.6 closed forms (cos(Jt)/2, cos(bt)); dimer spectrum and b-split triplet (−0.05, 0.25, 0.55); Exercise 2.9; parity algebra, selection rule, oscillator x matrix (√((n+1)/2)); Laporte angular factors (1/√3, 2/√15, 3/√35) and 128√2/243; Exercise 2.11–2.12; Θ i Θ⁻¹ = −i, Θe^{−iHt}Θ⁻¹ = e^{iHt}; Example 2.12 grid formulas; Exercises 2.13–2.15 (φ*(−p)); −iσ_y K action and Bloch vector numbers; Θ² = UU* = (−1)^{2j}, (−1)^N; Kramers proof; Exercise 2.19 (both parts); real basis and Exercise 2.22; zero-field splitting (0, D ± E) and Exercise 2.23 (0.793845, 1.206155); level-repulsion ratio ~10; antiunitary eigenvalue phase; UH*U† = H; Dyson counts 36/21/15 and Exercise 2.25 n(2n − 1). QM refs §2.1.2, §3.3.1, §3.3.2, §3.4.2, §4.2.1, §5.1.2, §7.4.2, §8.4.3, §9.1.2–9.1.3, §11.3.1–11.3.2, §12.2.2 all exist and fit. THEORY Ch 2 exercises 1–7 all present with full answers (Ex 2.4, 2.16, 2.17, 2.10, 2.8, Example 2.20, Ex 2.21); worked example = Examples 2.17 and 2.22.

## 01-density-operators.md

### B-29  [mathematics/numbers] [severity: error] [confidence: high]
File: 01-density-operators.md, after Example 1.2 (line ~75)
Text: "Five independent real numbers (three states, three weights summing to 1) have been compressed into the three that a 2 × 2 Hermitian matrix of unit trace holds."
Problem: An ensemble of three pure qubit states with weights has 3 × 2 = 6 real parameters for the states (a point on the Bloch sphere each) plus 2 for the weights: eight, not five.
Fix: "Eight independent real numbers (three pure states of two parameters each, and three weights summing to 1) have been compressed into the three …"
Verified: parameter count; the Bloch-sphere parametrization of §1.1.3.

### B-30  [numbers] [severity: error] [confidence: high]
File: 01-density-operators.md, after Example 1.17 (line ~536)
Text: "The entropy is already 0.6 bit at `θ = π/8`, a quarter of the way in angle, because the binary entropy is steep near 0."
Problem: The scan runs from `θ = 0` (product) to `θ = π/4` (Bell state); `π/8` is half way in angle, not a quarter.
Fix: "…at `θ = π/8`, half way in angle, …"
Verified: table rows 0π/16 … 4π/16.

### B-31  [cross-reference] [severity: error (book rule)] [confidence: high]
File: 01-density-operators.md, §1.1.3 (line ~214)
Text: "which is the geometric root of Sub chapter 1.2"
Fix: "[Sub chapter 1.2](#12-mixtures-ensembles-and-their-ambiguity)".
Verified: link script.

### B-32  [language] [severity: typo] [confidence: medium]
File: 01-density-operators.md
- line ~283: "The book's image for decoherence fits: a whisper lost in a crowd." — "the book's image" reads as a reference to an image the reader has not met yet (it is used later, in Chapter 10). → "A picture this book returns to in [Chapter 10](10-open-systems.md#1031-relaxation-and-dephasing-of-a-qubit) fits: a whisper lost in a crowd."

Addendum to B-7 (THEORY.md naming): in Chapter 1 the six places are Examples 1.6, 1.16, 1.18, 1.20, 1.24 and 1.27 ("This is THEORY.md's n-th exercise").
Addendum to B-10 (Ch 10 links to Chapter 1): suggested anchors — partial trace `01-density-operators.md#131-the-partial-trace`; ensemble freedom `#122-one-density-operator-many-ensembles`; Peres test `#132-the-schmidt-decomposition` (Example 1.18 lives there); Naimark column completion `#143-naimark-dilation-and-information`; "weighted deck" `#111-from-state-vectors-to-density-operators`.

Chapter 1 checks that passed: Example 1.1 values; Example 1.2 ρ entries; Example 1.3 eigenvalues and det ρ = 0.155, Cayley–Hamilton; Exercise 1.2 (0.860555, 0.76, r = (0, −0.6, 0.4)); purity bounds; (½,½,0) vs (2/3,1/6,1/6) purity ½ and entropies 0.693/0.868; Example 1.5–1.6 entropies; Exercise 1.3–1.4 (Gibbs; −ln 0.625 = 0.470004); Example 1.7 chord values; Exercise 1.5 (−0.019615); Exercise 1.6; ⟨σ_y⟩ = −2 Im ρ₀₁; Example 1.9 entropies; Exercise 1.7; the cross terms ±√3/4 are attributed to each projector and cancel in the mixture (the corrected form required by course-errors.md); HJW "if" direction; Fourier ensembles (Example 1.11, Exercise 1.10); Exercise 1.9 (t = √0.75); partial-trace index formula and singlet ρ_A; Bob's unitary invariance; Example 1.15 Bloch vectors; Exercise 1.12 (0.416496 nats, 0.600876 bits); Schmidt via SVD, ρ_B = (c†c)*; golden-ratio state (λ = (3 ± √5)/6, s = φ/√3, 1/(φ√3), S_E = 0.381264); Page's formula 1/3; Werner spectrum, purity (1 + 3p²)/4, F^{T_B} = 2|Φ⁺⟩⟨Φ⁺|, PT eigenvalues; Exercise 1.13 (0.636514), Exercise 1.14 (1.242453); purification and Example 1.20 expansion, MUᵀ; Gleason/Kochen–Specker remarks; hidden-variable model area argument; trine/anti-trine probabilities and Example 1.24 (0.622008, 0.044658, 0.353269); tetrahedron POVM; Naimark rows; I = 1/3 bit, log₂(3/2), best projective 0.459148, "75% more"; Exercise 1.22 (0.600876). Sister-book refs checked: QM §7.1.1, §7.2.2, §8.2.1, §8.3, §8.3.1–8.3.2, §12.3.1–12.3.3 (partial_trace code listed), §12.4.2–12.4.3; computational-physics §9.1.1, §9.1.2, §9.2.1 (Gibbs' inequality). THEORY Ch 1 exercises 1–7 all present with full answers (Examples 1.6, 1.10 (+ §1.2.2 text), 1.16, 1.20, 1.24, 1.27, 1.18); worked example = Examples 1.14, 1.10, 1.8, 1.26.

## 00-introduction.md

### B-33  [numbers / course-error propagation] [severity: error] [confidence: high]
File: 00-introduction.md, roadmap, Chapter 7 paragraph (line ~360)
Text: "one formula without fitted parameters tracks six measured half-lives, from 164 µs to `1.4 × 10¹⁰` years, 21.4 decades, to within 1.2 decades"
Problem: "within 1.2 decades" is THEORY.md's number, produced by the module bug in `alpha_decay_log10_half_life` (course-errors.md: every value 0.460 decades too large). Chapter 7 (Example 7.21) uses the correct formula and finds model − measured from −1.61 (Po-210) to +0.01: Po-210 is outside 1.2 decades, and the other five are within 0.47.
Fix: "…21.4 decades: five of them to within half a decade, while Po-210, a closed-shell nucleus, lives 1.6 decades longer than predicted, and explains the Geiger–Nuttall law."
Verified: Example 7.21 output in 07-wkb.md (lines ~737–745) and course-errors.md.

### B-34  [physics / course-error propagation] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Why it matters", Quantum technology (line ~101)
Text: "Chapter 10 derives why `T₂ ≤ 2T₁` for any qubit obeying a Lindblad equation."
Problem: Not true for every Lindblad qubit (course-errors.md: a σ_x jump leaves r_x undamped, so the x-coherence never decays while populations relax). Chapter 10 correctly restricts the statement to relaxation toward the ground state / phase-covariant generators (§10.3.1, line ~541: "holds for every Lindblad qubit of this form").
Fix: "Chapter 10 derives why `T₂ ≤ 2T₁` for a qubit that relaxes to its ground state."
Verified: 10-open-systems.md lines 533–541; course-errors.md (Ch 10).

### B-35  [physics / course-error propagation] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Explain every discrepancy" (line ~725)
Text: "The 21 cm frequency … is 56 ppm above the measured value … The remainder is recoil, QED and the proton's finite size."
Problem: This is THEORY.md's list, which course-errors.md flags for omitting the relativistic Breit correction (+79.9 ppm for 1s, the largest single piece). Chapter 9 (after Example 9.24) gives the corrected account: Breit +79.9 ppm, higher-order QED, recoil and proton structure, partly cancelling.
Fix: "The remainder is a sum of partly cancelling corrections: the relativistic (Breit) term of +80 ppm, higher-order QED, recoil and the proton's finite size."
Verified: 09-atomic-structure.md lines ~774–777; course-errors.md (Ch 9).

### B-36  [consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Explain every discrepancy" (line ~718)
Text: "the correction `1/(1 − 4V²/(δW))`"
Problem: Chapter 4 calls the band width `B = Nδ` (Example 4.11, §4.3.2: `c = 4V²/(δB)`) and uses `W` for the generalized Rabi frequency `√(Δ² + 4|V|²)` (§4.2.3); the Introduction reintroduces THEORY.md's double use of `W` that the chapter deliberately avoided (course-errors.md, Ch 4).
Fix: "`1/(1 − 4V²/(δB))`, with `B = Nδ` the band width".
Verified: 04-golden-rule.md lines ~366, ~449, ~571.

### B-37  [consistency] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, "Phase and sign conventions" (lines ~803–806)
Text: "Sakurai and Napolitano divide by `√(2J + 1)` of the ket, and Edmonds adds a phase and writes a 3j symbol. Only quantities such as `|⟨…⟩|²` and energies compare across books."
Problem: In this list of convention differences, Edmonds reads as a third, different normalization — the THEORY.md error flagged in course-errors.md. Chapter 3 (§3.4.2, Exercise 3.27) shows Edmonds' reduced elements are identical to this book's.
Fix: "…and Edmonds writes the same theorem with a 3j symbol and a phase, which gives the same reduced elements as this book (§3.4.2)."
Verified: 03-clebsch-gordan.md lines ~881, ~920–925.

### B-38  [cross-reference] [severity: error (book rule)] [confidence: high]
File: 00-introduction.md, throughout (outside the now-linked roadmap headings)
Problem: about 60 plain "Chapter N" references remain unlinked, e.g. lines ~101, 103, 109–110, 114–116, 122–126, 162 ("(Chapter 1)"), 207–211, 244, 250, 254, 257, 430, 461–468, 477, 487–488, 512, 576–577, 601–603, 717, 721, 725, 728, 741–752 (units list), 765, 791–793, 810, 816, 827. The book's rule ("Every reference to this book is a Markdown link") applies to the Introduction too. (Bare chapter numbers in the comparison table and the dependency table, and "(2)", "(3)"… in the list of traps, are reasonable to leave.)
Fix: link the first mention of each chapter in each paragraph, e.g. "[Chapter 10](10-open-systems.md) derives why…". A coordinator decision may be to accept plain text in the Introduction; flagging it so the decision is explicit.
Verified: link script output (B-work/links.py).

### B-39  [language / consistency] [severity: typo] [confidence: high]
File: 00-introduction.md
- line ~742: the continuation line "lengths are in units of the range of the potential). With lengths" of the first Units bullet is not indented (the next line is); harmless in most renderers but inconsistent with every other bullet. Re-wrap the bullet.
- line ~741: "in the model calculations of Chapters 4–7, 10 and 11" — Chapters 2 and 3 also use `ħ = 1` (02-time-reversal.md line ~9), and Chapter 11 uses no `ħ` at all ("no ħ appears", 11-quantum-information.md line ~9). → "Chapters 2–7 and 10".
- line ~790: "`γ₅`" — Chapter 12 writes `γ⁵` (superscript) throughout (6 times, never `γ₅`). Use one form.
- line ~468: "Chapter 9 quotes one result from Chapter 12, that the Dirac equation gives `g_s = 2`" — Chapter 9 also quotes the exact Dirac–Coulomb energies (§9.1.3 "Against the Exact Dirac Energy", Example 9.8) and the Zitterbewegung picture of the Darwin term. → "Chapter 9 quotes two results from Chapter 12, `g_s = 2` and the exact Dirac–Coulomb levels, and can be read first with both taken on trust."

Introduction checks that passed: 88 = 4×7 + … (7 per chapter for Ch 1–8, 8 for Ch 9–12) and all present (my per-chapter tallies above); roadmap numbers against the chapters (2916 coefficients, 27.9925 GHz, π²/4, 0.73%, 1.2e-5, 0.7023, 6.27e8 s⁻¹ / 1.60 ns, 0.20787805 vs 0.20787958, ratio 4.002, −314/−1.59 rad, 1.5193 rad, Chern +1/−1/0, 15% / factor 2, −8.40R vs −0.75R, 5.176 b/sr, 18%, √(e/π), ratio 4.000, Δτ²/48, e^{1/2}, −56.6032 µeV, 10.949 GHz, 0.7823 T, 9/2, 81.4%, 1420.485 MHz, 56 ppm, 1039.3 MHz, T₂ = 1.25, ⅓, 7/8, −0.110701, 25 iterations / 0.999461 / 2.3e-4, 115.159/128.135/132.280 keV); the `partial_trace` listing matches aqm.py verbatim; the CHECK_CLOSE description matches book_check.py; scorecard 386/386 matches THEORY.md; σ₋ convention statement (proof-known item) is correct; QM refs §7.1–7.4, §8.1–8.3, §9.1, §10.1–10.2, §11.1, §11.3, §12.3–12.4 and the "second course" remark (QM 08-spin.md line ~623) verified; roadmap headings are now linked (proof-known item done).

