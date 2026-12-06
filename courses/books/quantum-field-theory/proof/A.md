# Proofreader A — quantum-field-theory book

## Summary

All 13 files read in full, front to back (00 → 12), with every worked number either recomputed or checked against its derivation; sister-book section numbers and the Peskin–Schroeder section numbers checked.

25 findings.

| Category | error | imprecise | typo | total |
|---|---|---|---|---|
| 1 Physics / mathematics | 4 (A-1, A-8, A-19, A-20) | 6 (A-2, A-3, A-9, A-15, A-17, A-24) | 0 | 10 |
| 2 Numbers | 0 | 0 | 0 | 0 |
| 3 Cross-references | 1 (A-13) | 7 (A-5, A-10, A-14, A-18, A-21, A-23, A-25) | 2 (A-7, A-11) | 10 |
| 4 Consistency | 0 | 3 (A-12, A-16, A-22) | 1 (A-6) | 4 |
| 5 Citations | 0 | 0 | 0 | 0 |
| 6 Language | 0 | 1 (A-4) | 0 | 1 |

Five most serious:
1. **A-20** (Ch 10 §10.4.2): the crossing that is described (outgoing μ⁻ moved into the initial state) gives e⁻μ⁺ → e⁻μ⁺, not e⁻μ⁻ → e⁻μ⁻ as stated. |M|² happens to be the same at tree level, so no number changes.
2. **A-1** (Ch 1 §1.4.3): "below Δx = 1/m, Δp exceeds m". With the chapter's own Δp ≥ 1/(2Δx) it is m/2 there (Example 1.23 prints 0.500000); Δp > m only below 1/(2m). The Intro (A-2) repeats the factor-2 slip.
3. **A-19** (Ch 10 Exercise 10.19): the intermediate factor `(−η)` in the Bhabha interference has the wrong sign. With η = −1 it gives −4e⁴u²/(st), contradicting the stated (correct) +4e⁴u²/(st).
4. **A-24** (Ch 12 §12.4.3): "Δr < 0 … raising m_W" is true only with the on-shell sin²θ_W = 1 − m_W²/M_Z² solved with m_W. With the chapter's fixed sin²θ_W = 0.2311 the same formula lowers m_W, to 78.75 GeV. The printed 80.47 GeV is right for the on-shell form.
5. **A-17** (Ch 9 §9.2.3): the massless-formula shortcut misses the exact |M|² by ≈ 2r, called "twice the correction it meant to neglect". The neglected correction is r sin²θ, so at the example's cos θ = 0.6 the miss is 3.1 times it. This is a leftover of the THEORY slip listed in course-errors.

Also notable: A-8 (Ch 3: the cutoff bulk term L/(2πε²) pulls the walls together under the chapter's own sign convention; it does not push them apart) and A-13 (Ch 6: `radial_fourier_3d` is cited as §1.3.2; it is §1.4.2).

Known items: every one was checked. Plain chapter references are still present in Ch 3 (more than the known list: Chapters 2, 4, 5, 7, 8, plus 13 unlinked "§3.x / Sub chapter 3.x"), Ch 6 (3, 4, 7) and Ch 10 (3, 7). Ch 2 and Ch 12 have the same problem (A-5, A-23). The Intro's singular "Chapter N" are all linked now. The ε^{0123} = +1 / −4iε convention is used consistently (Ch 7, 8, 9). The sign of e: Ch 8 and 9 use e = −|e|; Ch 10 softens it (A-22); Ch 12 is consistent. The Peskin–Schroeder sections cited in Ch 6 (4.5, 4.7, 10.2) look right from memory. Ch 12 Example 12.6 still prints the noisy h = 1e-5, 1e-6 rows. Every course-errors correction that a chapter restates is used in its corrected form (Ch 1 Δp, Ch 2 current sign, Ch 3 Casimir term, Ch 4 ε < 0 bug, Ch 5 S₁₅/S₁₄ and the quadrature limit, Ch 6 seed 5, Ch 7 "faithful", Ch 8 surface term, Ch 11 0.149, Ch 12 ξ = √2/m_h and the BFGS ray). Ch 9 is the exception: it uses the correction only partly (A-17).

## Findings

### 00-introduction.md and 01-why-fields.md

Checked and found right (no entry): every roadmap number against a quick independent computation (99 MeV/193 m_e, 35/37, 18.92°, 386.159/1.414 fm, −π/24 values, −0.02583 eV at 1 μm, 945 = 9!!, 38.73 nb, 86.85 nb/s, R = 2, 10/3, 11/3, 288.39 keV, 0.317 σ_T at 1 MeV, 1.30 mPa/13.0 Pa, α/2π, 1.8 ppb, v = 246.22 GeV, 0.52 %); the γ⁵-trace convention (Tr γ⁰γ¹γ²γ³γ⁵ = Tr(−iγ⁵γ⁵) = −4i = −4iε^{0123} with ε^{0123} = +1, consistent); all sister-book section numbers cited in Intro and Ch 1 (QM §5.1.2, 5.1.3, 12.1, 12.3–12.4, 12.3.3, 12.4.3, 3.3.2; AQM §12.1.2, 12.2, 12.4, 12.4.1, 12.4.3, 4.1, 6.1–6.2, 6.2.2, 2.1.2, 2.2.1, 9.1.1, 9.1.3; CP §4.3, 4.3.1, 3.3, 3.4, Ch 10, 5.3.2); Ch 1 algebra (Galilean defect matrix, Exercises 1.6, 1.7, 1.12, 1.14, 1.16, 1.19, 1.21 Lagrange weights, ∂_tD and U closed forms, K₂ asymptotic 1.1967, H(r) kernel from −∂_ε of U(−iε), Thomas factor γ²/(γ+1)); sense of the Wigner rotation (computed: R sends x to (0.946, 0.324), i.e. towards y, as stated).

### A-1  [physics] [severity: error] [confidence: high]
File: 01-why-fields.md, §1.4.3 "Confining a Particle Below Its Compton Wavelength" (line ~786)
Text: "Confining to `Δx` needs `Δp ≳ 1/(2Δx)`; below `Δx = 1/m`, `Δp` exceeds `m` and so does the energy spread."
Problem: With Δp = 1/(2Δx), at Δx = 1/m the spread is m/2, not m (the chapter's own §1.1.2, line ~97, says "At Δx = ƛ, Δp reaches m/2", and Example 1.23 prints dp/(m_e c) = 0.500000 at the Compton wavelength). Δp exceeds m only below Δx = 1/(2m).
Fix: "Confining to `Δx` needs `Δp ≳ 1/(2Δx)`; at `Δx = 1/m`, `Δp` is already `m/2`, and below `Δx = 1/(2m)` it exceeds `m`, and so does the energy spread."
Verified: arithmetic; Example 1.23 output row "Compton wavelength ... 0.500000".

### A-2  [physics] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, "What quantum field theory is" (line ~64)
Text: "To confine a particle of mass `m` within its reduced Compton wavelength `ƛ = 1/m` takes a momentum spread `Δp ≳ m`"
Problem: Chapter 1 (line ~97, Example 1.23) uses Δp ≥ 1/(2Δx), which gives m/2 at ƛ. The Intro's "≳ m" is a factor 2 off the chapter it summarizes (the next sentence, "1 fm … 99 MeV", uses the 1/(2Δx) form).
Fix: "takes a momentum spread `Δp ≳ m/2`, comparable with the mass, and with it an energy uncertainty …"
Verified: compared with 01 §1.1.2 and Example 1.23.

### A-3  [math] [severity: imprecise] [confidence: high]
File: 01-why-fields.md, Exercise 1.20 answer (line ~760)
Text: "which vanishes at `t = 0` for `r > 0`. Its slope there at `r = 2` is `K₂(2)/(8π²) = 3.2139 × 10⁻³`"
Problem: "Its" refers to ∂_tD, whose slope in t at r = 2 is K₂(2)/(16π²) = 1.607e-3. The number 3.2139e-3 = K₂(2)/(8π²) is the slope of U/i = 2∂_tD, which is what Example 1.22 prints (U(1e-6, 2) = 3.2139e-9 i).
Fix: "The slope of `U` there at `r = 2` is `iK₂(2)/(8π²) = 3.2139 × 10⁻³ i`, as Example 1.22 found."
Verified: K₂(2) = 0.25376; /(8π²) = 3.2139e-3; ∂_tD = m²tK₂/(4π²s²) at s = 2 gives tK₂(2)/(16π²).

### A-4  [language] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Why it matters" (line ~136)
Text: "The Casimir force of [Chapter 8] is 1.30 mPa between ideal plates"
Problem: 1.30 mPa is a pressure (force per area), not a force.
Fix: "The Casimir pressure of [Chapter 8](08-photons.md) is 1.30 mPa between ideal plates a micrometre apart …"
Verified: π²ħc/(240a⁴) at 1 μm = 1.300e-3 Pa.

### 02-classical-fields.md

Checked and found right (no entry): Ex. 2.1 boost numbers; Ex. 2.2 integration by parts sign; (sin x/x)² series through (ka)⁶/20160; Ex. 2.5 N = 1, 2 ring eigenvalues; Ex. 2.8 a² ratios and Exercise 2.9 explanation (a⁴ part falls by 16: 1.71e-6/16 reproduces −4.5118e-4); Exercises 2.8, 2.10, 2.18, 2.20 numbers; U(1) current sign for φ → e^{−iα}φ (this fixes THEORY's sign mismatch noted in course-errors); T^{μν}, trace, Ex. 2.12 P = ½A²ωkL; Ex. 2.16 closed form 18.924094 and lattice average (2/a²)(1 − cos k₀a e^{−a²/4}); KDK shadow energy and θ/dt expansion; CFL growth factor 1.25056; Maxwell F^{i0} = E^i, F^{ij} = −ε^{ijk}B^k, canonical and Belinfante tensors, T_c^{00} = ½(E²+B²) + E·∇A⁰, Exercises 2.21–2.23; computational-physics §1.3.2, §3.4.1, §3.4.2 (angular momentum under Verlet: Example 3.18 there), §4.2.1, §4.3.1; Belinfante (1940) and Noether (1918) citations.

### A-5  [cross-reference] [severity: imprecise] [confidence: high]
File: 02-classical-fields.md, lines ~36, 253, 273, 298, 317, 379, 400, 661, 1003, 1057, 1456
Text: "Chapter 3 quantizes exactly the oscillators built here", "as Chapter 4 proves", "the starting point of Chapter 12", "the Dirac field of Chapter 7", …
Problem: Eleven bare, unlinked "Chapter N" references to this book (the book's rule: every reference to this book is a Markdown link). The chapter does link Chapter 1 and §8.1.1, so the others were presumably written before the files existed.
Fix: Link each: `[Chapter 3](03-canonical-quantization.md)`, `[Chapter 4](04-propagators.md)`, `[Chapter 7](07-dirac-field.md)`, `[Chapter 12](12-symmetry-breaking.md)`.
Verified: grep for "Chapter [0-9]" not preceded by "[".

### A-6  [consistency] [severity: typo] [confidence: medium]
File: 02-classical-fields.md, Example 2.10 output (line ~791; printed by ch02.py)
Text: "after phi -> e^(i 0.73) phi:"
Problem: The chapter's convention (line ~763, and the sign argument at line ~838) is φ → e^{−iα}φ; the output label rotates the other way. Invariance holds either way, but a reader comparing with the text sees the opposite sign.
Fix: In ch02.py (next phase), print and use `e^(-i 0.73)`; or say in the text "(either sense of rotation leaves ℒ unchanged)".
Verified: read text vs output.

### A-7  [language/reference style] [severity: typo] [confidence: high]
File: 02-classical-fields.md, passim (lines ~268, 291, 344, 397, 840, 869, 883, 911, 937, 940, 955, 1007, 1040, 1112, 1118, 1242, 1291, 1367)
Problem: Links to sections of this same chapter are written as `(02-classical-fields.md#…)` instead of the in-chapter form `(#…)` the brief/BOOKS.md shows. They resolve, so low priority; only fix if the book wants one style.
Fix: `[§2.3.2](#232-energy-and-momentum-the-canonical-tensor)` etc.

### 03-canonical-quantization.md

Checked and found right (no entry): ladder algebra; Exercise 3.3 frequencies; site-basis Hamiltonian and coupling −0.353553; Example 3.4/3.13 levels and the index list "4, 6, 9, 10, 12 and 13" (recomputed all combinations: ω₃, 3ω₁, 2ω₁+ω₂, 4ω₁, 2ω₁+ω₃, ω₁+2ω₂); Example 3.5 ratios (~50, 18.6→34, 138, 1757); Exercise 3.5 ring levels; mode-expansion commutators on the ring and in the continuum; inversion a_p and [a_p, a_q†]; H and P mode sums; Example 3.9 e^{−8m′}/√2 = 2.572e-4; Exercise 3.13 (−0.00399859 recomputed); complex field a/b decomposition, Q = φ₂π₁ − φ₁π₂ = −L_z; Example 3.16 closed form and 2/(πa²); Exercise 3.20 (5.25e-10 J/m³ = (2.24 meV)⁴, ratio 10^{120.7}); Laurent series 1/t² − 1/12 + t²/240 − t⁴/6048; piston force and sign; ζ(−1), ζ(−3); Exercises 3.23, 3.25 Euler–Maclaurin; lattice cot formula and expansion to π⁵a⁴/(967680L⁵); periodic ring cot(π/2N) and −π/(6L); Example 3.23 (−0.2583 eV, 0.4138 pN); Casimir/Lamoreaux/Bressi/Pauli citations; QM §5.2.3, §5.3.1, §12.1.1, §12.3.1 and CP §4.1.2, §4.2.1.

### A-8  [physics] [severity: error] [confidence: medium]
File: 03-canonical-quantization.md, §3.4.2 "Why the Divergent Term Exerts No Force" (line ~803)
Text: "The bulk term alone would push the walls apart with an infinite force."
Problem: The chapter's own bulk term is `E_bulk = L/(2πε²)`, which grows with L, so `F = −dE_bulk/dL = −1/(2πε²)`: by the chapter's sign convention (line ~785: negative F means attraction) the bulk term would pull the walls together (a vacuum-energy "tension", p = −ρ), not push them apart. The physical direction is in any case regulator-dependent, and the point of the paragraph (it is cancelled by the outside) does not need a direction.
Fix: "The bulk term alone would exert an infinite force on the walls (with this cutoff, `−dE_bulk/dL = −1/(2πε²)`, a pull)."
Verified: differentiated L/(2πε²); compared with the sign convention used for −π/(24L²) at line ~785 and in the piston formula.

### A-9  [math] [severity: imprecise] [confidence: high]
File: 03-canonical-quantization.md, Example 3.3 (line ~151)
Text: "compares it with the overlap of two Gaussians … the overlap is `(det A det B)^{1/4}/det((A + B)/2)^{1/2}`"
Problem: The printed "Gaussian overlap formula 0.946192" is the *square* of that expression (ch03.py computes `sqrt(det A det B)/det((A+B)/2)`), since it is compared with the probability |⟨000|0⟩|². The expression as written evaluates to 0.97272, which a reader checking will not find in the output.
Fix: "… and compares it with the squared overlap of two Gaussians. … the overlap is `(det A det B)^{1/4}/det((A + B)/2)^{1/2}`, so the probability is `(det A det B)^{1/2}/det((A + B)/2)`:"
Verified: det √K = 2, det B = 2√2, det((√K+√2)/2) = 2.51368 → overlap 0.972722, squared 0.946188; read ch03.py lines 82–86.

### A-10  [cross-reference] [severity: imprecise] [confidence: high]
File: 03-canonical-quantization.md
Problem: Bare references to this book.
(a) Chapters (known item lists only 4 and 7; there are more): line ~9 "Chapter 4 uses … Chapter 5 adds"; ~227 "(Chapter 5)"; ~518 "the propagator of Chapter 4"; ~587 "fermions (Chapter 7)"; ~648 "The negative-charge solutions of Chapter 2"; ~689 "Chapter 4 computes … Chapter 7 quantizes"; ~855 "Chapter 8 turns it into".
(b) Own sections, unlinked: ~13 "Sub chapter 3.2"; ~165 "§3.1.1"; ~233 "Sub chapter 3.1"; ~249 "§3.1.1"; ~287 "(§3.2.2)", "§3.1.1"; ~396 "Sub chapter 3.4"; ~411 "Sub chapter 3.4"; ~526 "§3.4.1"; ~575 "Sub chapter 3.4"; ~695 "§3.2.2"; ~703 "§3.2.1"; ~721 "§3.4.3"; ~869 "Sub chapter 3.1".
Fix: link each, e.g. `[Chapter 4](04-propagators.md)`, `[§3.1.1](#311-one-oscillator-then-many)`, `[Sub chapter 3.4](#34-the-vacuum-energy-and-the-casimir-effect)`.
Verified: grep.

### 04-propagators.md

Checked and found right (no entry): Example 4.1/Exercise 4.3 error budget (4.5e-5 + 1.0e-5); Jacobian E′/E; angular integral and D = mK₁(mr)/(4π²r); Abel limit and remainder −m²/(2p²) + 3m⁴/(8p⁴); Exercises 4.4 (0.999739), 4.5 (Hankel series 3/(8x), −15/(128x²)); Example 4.6 boost; 1D correlator K₀(mr)/(2π) and lattice normalization; Exercise 4.9; oscillator commutator −i sin ωt/ω; Example 4.10/Exercise 4.11 (5/3, v = 4/5, Λ = R_z(π)B(−2η)); Exercise 4.10; C_ε ≈ −εU and the ε² ratio 91; Hankel identities and C = i mJ₁(mσ)/(4πσ) (0.02662 matches J₁(√3)); massless light-cone δ-function sign, Example 4.16 and the Exercise 4.18 antiderivative and branch; all contour residues (4.19, 4.20, retarded, Feynman); G_R − G_A, G_F − G_R, principal value; vacuum projection weight exp(−|α|²e^{−2εT}) and Exercise 4.25 (2.647); Wick rotation direction and Exercise 4.26; ω′ formula and Exercise 4.27; dG_F/dε (0.4353978 + 0.3506120i); Exercise 4.28; the ε < 0 module bug is correctly flagged in the text, with the course-errors numbers; Exercise 4.29 tail estimate 4e-4; QM §5.1.2, §5.3.1, §5.4.1, §12.4.3, AQM §8.3.3, §12.4; Jordan–Pauli 1928, Feynman 1949, Watson 1944 citations.

### A-11  [cross-reference] [severity: typo] [confidence: high]
File: 04-propagators.md, lines ~5, 9, 148, 219, 241, 375, 413
Text: "[Chapter 1](01-why-fields.md#142-a-particle-outside-its-light-cone)", "[Chapter 3](03-canonical-quantization.md#331-…)", "[Chapter 11](11-running-alpha.md#111-where-loops-diverge)", "[Chapter 3](03-canonical-quantization.md#321-…)"
Problem: Link text says "Chapter N" but the target is a specific section; the brief asks that the "Chapter N"/"§N.k" wording agree with the link target. In the PDF these become page references to a section while reading "Chapter 1".
Fix: Either name the section, e.g. "[§1.4.2](01-why-fields.md#142-a-particle-outside-its-light-cone)", "[§3.3.1](…#331-…)", "[§11.1](…#111-…)", "[§3.2.1](…#321-…)", or drop the anchor and link the chapter file.
Verified: read link texts and anchors.

(No physics or numerical errors found in Chapter 4.)

### 05-feynman-diagrams.md

Checked and found right (no entry): [g_n] table; Exercise 5.2; Example 5.3 (J̃(ω) = 0.7602, N̄ = 0.2889, one-quantum probability 0.2164, second/fourth-order gaps); Example 5.4 real part −|J̃|²/(4ω); Example 5.5 ratios 112 and 98.4; Example 5.6 residual 6.6e-5/T and −6.6e-4/T and Exercise 5.6 phase −4.44 rad; x⁴ normal-ordering identity; Example 5.9 time spans 1.7+1.8 = 0.4+3.1; Example 5.10 √2 factor; Exercise 5.10; double-factorial counts, 19!!, 27!! (2.5 days); first-order 1/2 and 1/8; tadpole −λ/(16ω⁴); L = I − V + 1 and 4V = 2I + E; all symmetry factors (double scoop, two tadpoles, sunset 288/288/192 = 1152/S; four third-order bubbles 1/24, 1/32, 1/48, 1/48; W₃ = −11/96); 74 diagrams total; Example 5.18 105/128 decomposition; ⟨x²⟩ series and next term 34/9; ln Z 1/12; ΔE₁, ΔE₂ = −7/1536 and −(21/8)g² (matches QM §11.2.1 line 295 there); Exercise 5.18 dimensions; closed form √(3/λ)e^{3/4λ}K_{1/4}(3/4λ) and the Exercise 5.20 substitution; Stirling estimate (2/3)ⁿn!/(√2πn), ratio 2n/3 − 2/3 + 1/(8n), 1 − 3/(16n) correction; Example 5.25 barrier e^{−15}; smallest-term estimate; c₄ = 25025/98304; Exercise 5.24 Lagrange remainder; the best partial sum is quoted as S₁₅ (2.18e-8) with S₁₄ = 2.25e-8 also shown, consistent with the course-errors note; cited sections AQM §4.1.1, §4.1.2, §8.3, QM §5.3, §11.2, §11.2.1, §11.2.2; Wick 1950, Gell-Mann–Low 1951, Dyson 1952, Bender–Wu 1969 citations. No bare cross-references.

### A-12  [consistency] [severity: imprecise] [confidence: medium]
File: 05-feynman-diagrams.md, §5.1.3 (lines ~189, 212, 218)
Text: "Since `H₀|0⟩ = 0`, `e^{−iHT}|0⟩ = … = U(0, −T)|0⟩`" … "`|⟨Ω|0⟩|²e^{−iE_Ω·2T} = ⟨0|U(T, −T)|0⟩`" … "The denominator is … `|⟨Ω|0⟩|²e^{−i(E_Ω − E₀)·2T}`"
Problem: Line ~189 sets E₀ = 0 (H₀|0⟩ = 0), line ~212 accordingly has e^{−iE_Ω·2T}, but line ~218 and Example 5.6 (which subtracts ω/2) use e^{−i(E_Ω − E₀)2T}. In the one-mode laboratory H₀ = ω(a†a + ½), so H₀|0⟩ = (ω/2)|0⟩ ≠ 0 and the line-212 formula is off by the phase e^{iω T}·… The reader sees two versions of the same denominator.
Fix: At line ~189 write "Since `H₀|0⟩ = E₀|0⟩` (zero for the normal-ordered field Hamiltonian, `ω/2` for the one-mode laboratory), `e^{−iHT}|0⟩ = e^{−iE₀T}U(0, −T)|0⟩`", and at line ~212 use `|⟨Ω|0⟩|²e^{−i(E_Ω − E₀)·2T}`.
Verified: U(0, −T) = e^{−iHT}e^{iH₀T}; compared with Example 5.6, which converges to E_Ω − ω/2.

### 06-scattering.md

Checked and found right (no entry): Example 6.1 scales; Exercise 6.1 (2.164e-3 fm, ~650×); Jacobian E′/E; pulse S-matrix and first-order S₂₁, FWHM 4√ln2/τ, area 2π, Exercise 6.4 (0.016862); [M] = 4 − n and [dΠ_n] = 2n_f − 4 bookkeeping; unitarity algebra and Example 6.6 (2(1 − cos θ)); optical theorem Im M = 2E_cm|p|σ_tot; one-loop Im V(s) = −β/(32π), interval length β, Im M = λ²β/(32π) = 2√s|p|σ_tot; Exercise 6.7; Example 6.8 closed form; Källén–Lehmann statements and the 3m threshold; Exercise 6.9 (2c/27, c = 3.375); Example 6.10 transient (magnitude 0.13728); LSZ time integral; Exercises 6.11, 6.12 (576), 6.13 (0.102084); Example 6.13 pole and residue; box normalization and flux; Example 6.15 invariant 189.83; decay width and Example 6.16 (τ, cτ, sinh(1)cτ = 1165.7 fm); Exercises 6.15, 6.16 (9.947e-5 GeV, 6.62e-21 s); Källén λ = 8064 and |p*| = 4.489989; MC weight 1/(2π)²; β/(8π) table; dσ/dΩ and Example 6.20 (6.1644 nb/sr); 1/v law σv_rel → (√3/2)/(64π); Exercises 6.21 (62.2 GeV), 6.23 (1/(12πs)); Mandelstam sums, t(cos θ), dσ/dt; Example 6.24 (2σ); Yukawa derivation Ṽ = −M/(4m₁m₂) (m_red√s = m₁m₂) and the link back to Ch 1's −g²e^{−Mr}/(4πr); Example 6.29 |M|² at cos 0 = 7.0864e-4; Exercise 6.30. Peskin–Schroeder section numbers (known item): 4.5 = "Cross Sections and the S-Matrix", 4.7 = "Feynman Rules for Fermions" (contains the Yukawa-potential subsection and the attraction/repulsion discussion), 10.2 = "Renormalization of … / renormalized perturbation theory" with the one-loop φ⁴ V(p²) — all as I remember them (confidence medium-high, from memory, no copy at hand). AQM §4.1.2, §4.2.2, §4.3.1, §6.2.1, §6.3.2, §6.3.3 and QM §12.1.1 all exist with the cited content. LSZ 1955, Taylor 1972 citations fine.

### A-13  [cross-reference] [severity: error] [confidence: high]
File: 06-scattering.md, Example 6.25 (line ~914)
Text: "the module's `radial_fourier_3d`, the Gauss–Legendre routine of [§1.3.2](01-why-fields.md#132-causality-in-quantum-theory)"
Problem: `radial_fourier_3d` is introduced in §1.4.2 ("A Particle Outside Its Light Cone", 01-why-fields.md line ~675, "The Amplitude as a Momentum Integral"), not §1.3.2 ("Causality in Quantum Theory"), which has nothing about Fourier integrals.
Fix: "the Gauss–Legendre routine of [§1.4.2](01-why-fields.md#142-a-particle-outside-its-light-cone)"
Verified: read 01-why-fields.md §1.3.2 and §1.4.2.

### A-14  [cross-reference] [severity: imprecise] [confidence: high]
File: 06-scattering.md, lines ~9 (twice), ~40, ~244, ~287, ~298
Text: "normalized as in Chapter 3", "spinors enter in Chapter 7", "of Chapter 3", "The `iε` of Chapter 4", "For the free field, Chapter 4 found", "the small friction of Chapter 4"
Problem: Bare chapter references (known item lists Chapters 3, 4, 7; confirming all six places).
Fix: link: `[Chapter 3](03-canonical-quantization.md)`, `[Chapter 4](04-propagators.md)`, `[Chapter 7](07-dirac-field.md)`; for line ~287 better "[§4.3.2](04-propagators.md#432-retarded-feynman-and-advanced) found".
Verified: grep script.

### A-15  [physics] [severity: imprecise] [confidence: medium]
File: 06-scattering.md, §6.4.1 "t, u and the Scattering Angle" (line ~885)
Text: "moving particle 2 to the final state as its antiparticle exchanges the roles of `s` and `t`"
Problem: Moving only particle 2 to the final state turns 2 → 2 into 1 → 3; the s ↔ t exchange needs particle 2 moved out *and* particle 3 moved in (p₂ ↔ −p₃), as in the Bhabha/μ-pair crossing the sentence cites.
Fix: "exchanging an incoming particle 2 with an outgoing particle 3, each replaced by its antiparticle (`p₂ ↔ −p₃`), exchanges the roles of `s` and `t`"
Verified: s = (p₁ + p₂)² ↔ t = (p₁ − p₃)² under p₂ ↔ −p₃.

### 07-dirac-field.md

Checked and found right (no entry): Clifford algebra derivation; (γ⁵)² sign count; γ⁵ in both representations; Example 7.3 (p·q = 2E + 1.38 = 4.497691); Lorentz-algebra commutator and vector generators (Peskin–Schroeder form); S^{ij}, S^{0i} Hermiticity (Exercise 7.3); boost S = exp(ηα_x/2) and sense of the boost (ω^0_1 = +η); max|S†S − 1| = sinh η and Exercise 7.4 (1 − e^{−η}); rotation sense e^{−iθΣ_z/2} ↔ Λ rotating x → y; neutron-interference intensity (1 + cos θ/2)/2; "no faithful finite-dimensional unitary representation" (the course-errors correction is used); Example 7.9 off-shell 0.311769; π = iψ†, ℋ, h(p) = γ⁰(γ·p + m); Noether current sign; Exercise 7.8; u, v blocks and normalizations; ūv = 0 argument; helicity/chirality fraction (E + h|p|)/(2E) derivation and Exercise 7.10 (6.528e-8); spin sums, projectors; Casimir trick and Example 7.16 (17.939006, 6.899006); Exercises 7.11 (20.5508), 7.12 (12.819006), 7.13, 7.14, 7.15; four-gamma reduction; 40 of 256 non-zero; contraction identities; γ⁵ trace −4i with ε^{0123} = +1 (consistent with the Intro); charge conjugation derivation (γ²γ^{μ*} = −γ^μγ², ψ^c = iγ²ψ* = Cψ̄ᵀ, Cᵀ = −C, C² = −1); parity relations and Example 7.22 (1.12, 0.2); Weyl blocks and Exercise 7.17 helicity; H with commutators/anticommutators, −E/2 per fermionic oscillator, Exercise 7.18 (−2.1059691, SUSY cancellation), Exercise 7.19 spin-sum algebra; six-mode levels 0.802985; Exercise 7.21 (−4.8108807); four-term commutator identity; Example 7.31 values (2D(s) at s = 0.866, J₁ point); citations Dirac 1928, Jordan–Wigner 1928, Pauli 1940, Rauch et al. 1975, Werner et al. 1975, Streater–Wightman 1964; QM §8.4.3, AQM §12.2.1, §12.2.3, §12.4. No bare cross-references.

### A-16  [consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md, roadmap paragraph for Chapter 7 (line ~368)
Text: "the trace theorems, checked over all 596 index combinations"
Problem: 596 is THEORY.md's count (16 + 256 + 68 + 256). The book's Chapter 7 never states 596 and checks a different set: 1092 odd traces (4 + 64 + 1024, Example 7.17), 16 two-gamma, 256 four-gamma, and 16 + 1 + 256 γ⁵ traces (Examples 7.18, 7.20). A reader looking for "596" in Chapter 7 will not find it.
Fix: "checked over every index combination" (or give the book's own count).
Verified: grep "596" in book/ and THEORY.md (THEORY line ~1325).

### 08-photons.md

Checked and found right (no entry): F_{0i} = E^i, F_{ij} = −ε_{ijk}B^k, F^{0i} = −E^i (consistent with Ch 2's F^{i0} = E^i); F² = 2(B² − E²); FF̃ = −4E·B with ε^{0123} = +1 (recomputed; Example 8.1 E·B = −0.73); Example 8.1 matrix entries; Example 8.2 (1.43996 MeV, 27.21139 eV); field equation and plane-wave ∂F; Bianchi components (Exercise 8.2); canonical momenta; Proca count; covariant derivative and [D_μ, D_ν] = ieF_{μν}; F_{xz} = −0.1; ℒ_QED current eψ̄γψ; Example 8.9 (2E e = 0.739283); Exercise 8.8 seagull term −2q²A|φ|²; Example 8.11 ε₁; helicity algebra (k̂·S)v = ik̂ × v and Exercise 8.9; Exercise 8.10 enclosed charge; Example 8.14 (2.3305 eV, 2.678e15/s, 3.3356 pN); ρ₀ = Λ⁴/(8π²) and Example 8.15 (6240 J/m³ vs 4.334e-4 J/m³); Exercise 8.12 (7.55e29/s); [a_μ, a_ν†] = −g_{μν}; Gupta–Bleuler norms and Exercises 8.15–8.17; Ward identity and −g rule; Examples 8.20/8.21 arithmetic (12.087557, −9.703757, c = 3.631886); propagator inverse coefficient identity; Example 8.22 (D_00, D_11 for ξ = 0.5, 1, 3); Coulomb-gauge combination; Exercise 8.22 sign (like charges repel); Example 8.24 residual −(π/2)(πε)⁴/6048; mode count excess Ω/24 (derived in closed form) and Dirichlet −Ω²/(8π); f(n) closed form, f(0) = 318.31; Euler–Maclaurin ingredients f‴(0) = −π²/a³, f⁽⁵⁾(0) = −6π⁴δ²/a⁵, bulk 3a/(π²δ⁴), −π²/(720a³) and π⁴δ²/(5040a⁵); "no surface term" explanation uses the course-errors correction; Example 8.28 and a = 2 check; Example 8.29 (0.4334 nJ/m², 1.3001 mPa, 13.00 Pa, 1.283 atm); PFA ring algebra and π³ħcR/(360a³), Example 8.30 value; λ_p = 137.8 nm; Exercises 8.27 (10.64 nm), 8.28 (13 μg), 8.29 (18.93 mPa, 6.9 %, 0.51 μm); Gupta 1950, Bleuler 1950, Casimir 1948, Lamoreaux 1997, Bressi 2002 citations; QM §1.1.1, §1.2.2, §5.1.3; AQM §4.4.2, §5.3.1, §5.4.2; CP §1.3.2. e = −|e| convention stated as in Ch 9 (line ~7). No bare cross-references.

(No findings in Chapter 8.)

### 09-qed-tree-level.md

Checked and found right (no entry): sign of e (e = −|e|, D = ∂ + ieA, vertex −ieγ^μ) consistent with Intro, Ch 8, Ch 10; Exercises 9.1–9.3; iM and M = (e²/s)[v̄γu][ūγv] (P&S sign); Feynman-rule table; Example 9.6 helicity reading and Exercise 9.7 (e⁻ spin-down along +z and e⁺ spin-up moving −z are both helicity −½); Ward identity v̄(p̸₁ + p̸₂)u = 0; Example 9.8 kinematics (t = −0.07985); Example 9.9 row sums 2.72 and Exercise 9.9; tensor contraction 32[…] (redone term by term); dot-product formula; Exercises 9.10–9.12; massless limit; exact massive 1 + r + (1 − r)c² and the "massive t, u in massless formula" value (1 − r/2)² + (1 − r)c² (redone; differences r(1+c²) and 2r − r²/4); dσ/dΩ and Example 9.15 (17.625 pb/sr); σ = 86.85 nb/s, 0.2171 nb, 217 pairs per pb⁻¹; Exercises 9.15 (0.776 nb, 7.8e8), 9.17 (9.320 GeV, 9.3 TeV); α^i = γ⁵Σ^i and helicity–chirality; d¹ functions; same-helicity r sin²θ and isotropy at threshold; Example 9.21 (β = 0.534344, 0.725232, ≈ 1.008 μb); Example 9.22 ratio 2/(1 + r); Exercises 9.20–9.22; R values incl. 5 above top; QCD correction coefficient (3/4)C_F = 1; Example 9.25 and Exercise 9.23 (3.546); Sakharov factor X = πα/β; Example 9.26; Z couplings, ρ(s) = √2G_FM_Z²s/(πα(s − M_Z²)), a_F, a_B, first-order A_FB = (3/32)ρ and low-energy −3G_Fs/(16√2πα); Example 9.27 leading values recomputed (−0.0077, −0.0969); Exercise 9.26 (7/3, 1/3, bounds ±3/4); QM §9.1.3 (has "Rotations Relate the Components"), AQM §6.3.3, §12.2.1; Feynman 1949 citation.

### A-17  [physics] [severity: imprecise] [confidence: high]
File: 09-qed-tree-level.md, §9.2.3 "The Massless Limit" (line ~526)
Text: "gives `(1 − r/2)² + (1 − r)cos²θ`, *below* `1 + cos²θ` by about `r(1 + cos²θ)`: it misses the exact answer by about `2r`, twice the correction it meant to neglect, with the opposite sign."
Problem: The correction being neglected is `r sin²θ` (the text's own exact form, line ~524). The miss is `2r − r²/4 ≈ 2r`, which is `2/sin²θ` times that correction: twice it only at θ = 90°. At the example's cos θ = 0.6 it is 3.1 times (Example 9.14 prints 7.14e-5 for r sin²θ and 2.23e-4 for 2r). THEORY's original "about twice the mass term" was flagged in course-errors; the book fixed the first half but kept "twice the correction".
Fix: "…it misses the exact answer by `2r − r²/4 ≈ 2r`, several times the correction `r sin²θ` it meant to neglect (3.1 times at `cos θ = 0.6`), and with the opposite sign."
Verified: exact − shortcut = [1 + r + (1−r)c²] − [(1 − r/2)² + (1−r)c²] = 2r − r²/4; ratio to r sin²θ at c = 0.6: 2/0.64 = 3.1; Example 9.14 output.

### A-18  [cross-reference] [severity: imprecise] [confidence: medium]
File: 09-qed-tree-level.md, §9.1.1 "The Gauge Principle" (line ~26)
Text: "By Noether's theorem ([§2.3.3](02-classical-fields.md#233-the-u1-charge-of-the-complex-field)) this global symmetry gives the conserved current `j^μ = ψ̄γ^μψ`"
Problem: §2.3.3 is the U(1) charge of the complex *scalar*; the Dirac current ψ̄γ^μψ is derived in §7.2.1 ("The Conserved Current"). The reader following the link finds i(φ*∂φ − φ∂φ*), not ψ̄γψ.
Fix: "By Noether's theorem ([§2.3.1](02-classical-fields.md#231-symmetries-and-conserved-currents), applied to the Dirac field in [§7.2.1](07-dirac-field.md#721-the-lagrangian-and-the-hamiltonian))".
Verified: read 02 §2.3.3 and 07 §7.2.1.

### 10-compton-mott-bhabha.md

Checked and found right (no entry): Compton kinematics and Examples 10.1–10.3 (288.39 keV, 3.42 %, 486.16 keV, Co-60 edges 963.4/1118.1 keV); Exercises 10.1, 10.2; HL Larmor dP/dΩ = e²a²sin²ψ/(16π²) and dσ/dΩ = r_e² sin²ψ; Exercise 10.5 (2.966e-7, Z⁴/A² ≈ 10³ for gold, ~10⁵); amplitude sign (−ie)²i = −ie²; Ward-identity cancellations of both photons (Exercise 10.7); Example 10.8 KN numerator 13.871; trace result and rest-frame reduction to −sin²θ; lab phase space and Jacobian mω/(ω′E′) (1.5422 at k = 10, 120°); KN formula; backward value; Exercise 10.10 (6e-8); total-cross-section integrand and closed form; small-k series to −(133/10)k³; high-energy (3/8k)(ln 2k + ½); Example 10.14 (3.3428e23 e/g, 0.0706 cm²/g, 9.82 cm, factors 3.15, 13.05); Rutherford relativistic → classical and (2E/(E + m))² = 1.00005; gold numbers (129.4 μb/sr, half for Mott); Mott spin sum and helicity split cos²(θ/2) + (m/E)²sin²(θ/2); Exercises 10.13–10.17 (E′/E = 0.99458, |q| = 7.17 fm⁻¹); Bhabha kinematics; Example 10.21 decomposition 50 + 1.25 − 9 and 60.25 (ratio 1.426, i.e. 43 %); Example 10.22 terms at cos θ = 0; small-angle 16α²/(sθ⁴) and the luminometer integral 89.1 nb; Exercises 10.20 (0.46654 nb/sr), 10.22 (0.89/s, 13 days), 10.23 (3.125, 9.6 μrad, 24 μm); P&S §5.5 = Compton scattering; QM §1.2.2; CP §1.2.2 (1 − cos x); citations Compton 1923, Klein–Nishina 1929, Mott 1929, Bhabha 1936.

### A-19  [math] [severity: error] [confidence: high]
File: 10-compton-mott-bhabha.md, Exercise 10.19 answer (line ~720)
Text: "In `¼Σ|M|²` the cross term is `¼e⁴ · 2 · (−η)(−8u²)/(st) = 4e⁴u²/(st)` for `η = −1`"
Problem: With M = e²{A/t + ηB/s}, the cross term of Σ|M|² is 2ηRe ΣAB*/(st) e⁴. With ΣAB* = −8u² (the answer's own trace), ¼ × that is ¼e⁴·2·η·(−8u²)/(st) = −4ηe⁴u²/(st), which is +4e⁴u²/(st) for η = −1, the stated (and correct) result. The intermediate factor `(−η)` gives −4e⁴u²/(st) for η = −1, contradicting the right-hand side.
Fix: "`¼e⁴ · 2 · η(−8u²)/(st) = 4e⁴u²/(st)` for `η = −1`"
Verified: expanded |A/t + ηB/s|²; checked the final value against the standard Bhabha formula 2e⁴[(s²+u²)/t² + 2u²/(st) + (t²+u²)/s²] and Example 10.21 (−9.0 at s = 100, t = −25, u = −75: 4·5625/(−2500) = −9).

### A-20  [physics] [severity: error] [confidence: high]
File: 10-compton-mott-bhabha.md, §10.4.2 "Crossing Symmetry" (line ~755)
Text: "move the positron to the final state as an electron of momentum `p₃′ = −p₂`, and the `μ⁻` to the initial state with momentum `p₂′ = −p₃`. The new reaction is `e⁻μ⁻ → e⁻μ⁻`"
Problem: Crossing an outgoing μ⁻ into the initial state makes it an incoming μ⁺ (crossing exchanges particle and antiparticle, as the paragraph itself says for the positron), and the outgoing μ⁺(p₄) stays a μ⁺. The crossing described gives e⁻μ⁺ → e⁻μ⁺, not e⁻μ⁻ → e⁻μ⁻. (The variable map s → t′, t → s′, u → u′ is right for this crossing.) At tree level the two processes have the same |M|² = 2e⁴(s² + u²)/t², so no number changes, and Example 10.23 does compute e⁻μ⁻ directly.
Fix: "…and the `μ⁻` to the initial state as a `μ⁺` of momentum `p₂′ = −p₃`. The new reaction is `e⁻μ⁺ → e⁻μ⁺`; … So `¼Σ|M(e⁻μ^± → e⁻μ^±)|² = 2e⁴(s² + u²)/t²` (at tree level the single photon exchange gives the same `|M|²` for either muon charge)." Alternatively cross the outgoing μ⁺(p₄) into an incoming μ⁻ (p₂′ = −p₄), which gives e⁻μ⁻ → e⁻μ⁻ with s → u′… (then the variable map changes; the first fix is simpler).
Verified: crossing rule (incoming particle ↔ outgoing antiparticle) stated in the same paragraph; tree-level e⁻μ^± amplitudes differ only by an overall sign.

### A-21  [cross-reference] [severity: imprecise] [confidence: high]
File: 10-compton-mott-bhabha.md, lines ~7, 285, 523, 673, 675
Text: "completeness relations of Chapter 7", "(Chapter 7)", "chosen in Chapter 3", "The scalar operators of Chapter 3", "from Chapter 7"
Problem: Bare chapter references (known item; confirmed, five places).
Fix: `[Chapter 7](07-dirac-field.md)` etc.; better `[§7.2.3](07-dirac-field.md#723-spin-sums-and-completeness)` at line ~285 and `[§3.3.1](03-canonical-quantization.md#331-the-vacuum-and-one-particle-states)` at line ~523.
Verified: grep script.

### A-22  [consistency] [severity: imprecise] [confidence: medium]
File: 10-compton-mott-bhabha.md, line ~9 and §10.3.1 (lines ~481, 485, 493)
Text: "`e` is the electron's charge, of either sign by convention"; "the nucleus of charge `Ze` … `A⁰(x) = Ze/(4π|x|)`"
Problem: (Known item on the sign of e.) Ch 9 §9.1.1 fixes e = −|e| (as do the Intro and Ch 8). Line 9's "of either sign by convention" softens that, and with e = −|e| a nucleus "of charge Ze" is negatively charged. Nothing numerical depends on it (only Z²e⁴ enters), but the convention is not followed literally.
Fix: line 9: "`e` is the electron's charge, `e = −|e|` as in [§9.1.1](…); only `e²` appears at tree level". §10.3.1: "a nucleus of charge `−Ze` (that is, `Z|e|`) … `A⁰(x) = −Ze/(4π|x|)`", or say "charge `Z|e|`".
Verified: read Ch 8 line ~7, Ch 9 line ~42, Intro line ~812.

### 11-running-alpha.md

Checked and found right (no entry): line-end relations and Example 11.1 rows; D = 4 − 3N_e/2 − N_γ (redone) and Example 11.2; Exercises 11.1, 11.2; self-energy numerator −2k̸ + 4m; Furry trace identity and Cγ^μC⁻¹ = −γ^{μT} (consistent with Ch 7's C); Exercises 11.3, 11.4; Wick-rotation factor i(−1)ⁿ and Example 11.5 closed form iπ/(2a³); cutoff bubble closed form and Example 11.6; Exercises 11.5 (1/64π²), 11.6 (1.257e-4 gap); d-dimensional bubble and 1/(8π) at d = 3; Example 11.8 slopes (1 − 2m²/Λ²)/16π² and −γ_E + ln 4π = 1.9538; trace for Π^{μν}(0), J(Λ) closed form (0.313494 at Λ = 10m), dim-reg cancellation (d/2 − 1 + 1 − d/2 = 0); Exercises 11.7, 11.8; transverse projector; bubble chain; e² = e₀²/(1 − Π(0)) and Π₂(0); Example 11.12 (133.962, 126.102, Landau pole 10^277.2 GeV) and Exercise 11.10 (10^72.5); Feynman-parameter identities and Δ; Π₂ and Π̂(−Q²) closed form and limits (−5/18, 1/15); Uehling contact term −4Zα²/(15m²), ΔE_nS, 2/5 strength, 2S shift −27.129 MHz, 5 × 27.129 = 135.645 MHz, next-order factor 1 − (25π/64)α; Exercise 11.11 (1/140, 3/28); Example 11.16 (134.470, 134.647, 132.200, 132.730; 2.39/1.26/0.66); dispersion relation, R_ℓ = β(3 − β²)/2; Δα_had = 0.0279 from 128.9; Exercise 11.13 (0.47 per lepton); Gordon identity; vertex Δ and F₂ (P&S forms), F₂(0) = α/2π, closed form F₂(−Q²) and 0.860818 at Q = m; C₂ = −0.328479, C₃, C₄, diagram counts 7/72/891; heavy-VP 1/45 limit; Example 11.21 residuals, muon insertion 5.19738676e-7, remainder 2.08e-12 = 1.8 ppb (matches Intro); Exercise 11.15 (1.0827551 + 0.0119); Exercise 11.16; IR formulas and Example 11.22 (sum 0.788591 recomputed); Example 11.23 (0.2114, 0.4228, 0.7820, e^{−0.782} = 0.4575); eikonal radiator derivation (8π ln(s/m²) − 8π) and Example 11.24 (0.087692 at 10.58 GeV); Exercises 11.17 (0.202), 11.18 (0.149 = 0.1^β − 0.01^β, uses the course-errors correction); AQM §9.4.2 (Bethe formula with 19/30 = 5/6 − 1/5), §12.3.1, §12.4.3 (Schwinger and C₂ quoted there); citations Schwinger 1948, Uehling 1935, 't Hooft–Veltman 1972, Gell-Mann–Low 1954, Bloch–Nordsieck 1937, YFS 1961, Laporta 2017. No bare cross-references.

(No findings in Chapter 11.)

### 12-symmetry-breaking.md

Checked and found right (no entry): Example 12.1 (V(v) = −8, 2v sin 0.35 = 1.939723); d²V/dr² = 2μ²; kink completing-the-square, σ = (2√2/3)μ³/λ = 15.085 and the tanh profile; Exercises 12.1–12.3; σ/π expansion (redone); Example 12.4 (4.014155e-4, 1.25e-9); Example 12.6 explanation (the diagonal stencil has step 2h, error (4h²/12)·6λ = 2λh², mixed stencils exact for this quartic); Exercises 12.4, 12.5; uniform-mode Hamiltonian, Example 12.7 ratios 24→37, S = Lσ, Exercise 12.6 (1.039e-7 recomputed); Goldstone proof; Example 12.9 vectors and unbroken axis; dim counts; Example 12.11 (2nv²sin²(π/n), 157.914); Exercises 12.8, 12.9; tilted hat m_π² = ε/v, Example 12.12 and Exercise 12.10 (v = 2.877160, 3.9495); Exercise 12.11; Example 12.13 vectors and Q = T₃ + Y; D_μφ in polar form, m_A = ev; M² = Φ₀†{X_a, X_b}Φ₀; unitary gauge; Higgs couplings (hAA = m_A²/v etc.) and Example 12.15; London equation from Proca (∇×B = −m_A²A, ∇²B = m_A²B); Example 12.16 (3.9465 eV, ~5e-11 m_W); κ = m_h/(√2 m_A) = √λ/e with ξ = √2/m_h (the course-errors correction is used) and Example 12.17 / Exercise 12.14; ε_L and ε_L − k/m = −m/(E+|k|)(1,0,0,−1); R_ξ propagator partial fractions (redone); Exercises 12.16, 12.17 (12.44, ~155); electroweak M² entries, eigenvectors, e = g sinθ = g′cosθ, Z coupling (g/cosθ)(T₃ − sin²θ Q); Example 12.21 (sin²2θ = 0.71077, sin²θ = 0.2311, g = 0.6495, g′ = 0.3561, m_W = 79.96); ρ formula and doublet/triplet/septet values, triplet masses m_W = gu, m_Z = √2√(g²+g′²)u (ρ = ½); Exercises 12.20–12.22 (−0.0378 vector coupling); G_F/√2 = g²/(8m_W²), v = 246.2197; muon lifetime 2.187 μs and factors 0.999813, 0.995796 → 2.19699 μs; α(0) gives 80.94 GeV (+0.70 %), on-shell 0.2230 vs 0.2311 (3.6 %); Δρ = 0.00934, Δr = −0.03106 and m_W = 80.47 GeV (recomputed self-consistently, see A-24); Exercises 12.23 (λ = 0.1293, μ = 88.53), 12.24; dof count 12 = 12; citations Goldstone 1961, GSW 1962, Englert–Brout 1964, Higgs 1964, Mermin–Wagner 1966, Weinberg 1967, Coleman 1973, Elitzur 1975; AQM §5.4.2, §7.4.3, §8.3.3; QM §8.1.2, §9.1.3; CP Ch 4, §1.4.1, §10.3.2. Known item (Example 12.6 rows h = 1e-5, 1e-6 print rounding noise): still present in the text as quoted (lines ~192–193).

### A-23  [cross-reference] [severity: imprecise] [confidence: high]
File: 12-symmetry-breaking.md, lines ~98, 456, 597, 702
Text: "Section 12.1.3 meets the tension…", "the O(2) hat of Section 12.1", "The proof of Section 12.2.1 assumed…", "with the inputs of Section 12.4.3"
Problem: Bare "Section N.k" references to this book; the book's rule requires links written with §.
Fix: `[§12.1.3](#1213-infinite-volume-and-the-choice-of-vacuum)`, `[§12.1](#121-hidden-symmetry)`, `[§12.2.1](#1221-the-theorem-at-tree-level)`, `[§12.4.3](#1243-numbers-from-three-inputs)`.
Verified: grep script.

### A-24  [physics] [severity: imprecise] [confidence: high]
File: 12-symmetry-breaking.md, §12.4.3 "The Top Quark's Shadow" (line ~888) and Example 12.26
Text: "In `m_W² = πα/(√2G_F sin²θ_W (1 − Δr))` it enters as `Δr ⊃ −(cos²θ_W/sin²θ_W)Δρ`, raising `m_W`."
Problem: Read with the chapter's fixed tree-level `sin²θ_W = 0.2311` (the only definition used up to here), a negative Δr *lowers* m_W (m_W ∝ (1 − Δr)^{−1/2} = 1.03106^{−1/2}: 79.96 → 78.75 GeV). The stated rise to 80.47 GeV requires the on-shell `sin²θ_W = 1 − m_W²/M_Z²`, solved together with m_W: m_W²(1 − m_W²/M_Z²) = πα/(√2G_F(1 − Δr)). Recomputing that way with Δr = −0.03106 gives m_W = 80.47 GeV, the printed value. The text never says the mixing angle in this formula is the mass-dependent on-shell one, so a reader plugging in 0.2311 gets the opposite sign.
Fix: "In the on-shell form `m_W²(1 − m_W²/M_Z²) = πα/(√2G_F(1 − Δr))`, where `sin²θ_W = 1 − m_W²/M_Z²` moves with `m_W`, it enters as `Δr ⊃ −(cos²θ_W/sin²θ_W)Δρ`; a negative `Δr` raises `m_W`."
Verified: solved x(1 − x/M_Z²) = 1477.55/1.03106 → x = 6474.8, m_W = 80.47; fixed-angle version gives 78.75.

### A-25  [cross-reference] [severity: imprecise] [confidence: medium]
File: 12-symmetry-breaking.md, Example 12.3 commentary (line ~98)
Text: "Section 12.1.3 meets the tension 15.08 again as a tunnelling exponent."
Problem: §12.1.3 uses μ = λ = 1, whose tension is S₀ = 2√2/3 = 0.9428 (Example 12.8); the 15.0849 printed there is S = L·S₀ at L = 16. It equals this example's tension (μ = 2, λ = 0.5) only because μ³/λ = 16 = L. A reader is led to think the same tension reappears.
Fix: "[§12.1.3](#1213-…) meets the tension again, as the tunnelling exponent per unit volume." (drop "15.08").
Verified: Example 12.8 output and σ formula.
