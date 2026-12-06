# Proofreader C — advanced-quantum-mechanics

## Summary

33 findings (C-1 … C-33), every book file read in full in the order
06–12, 00, 01–05.

| category | error | imprecise | typo | total |
|---|---|---|---|---|
| 1 physics / mathematics | 1 | 4 | 0 | 5 |
| 2 numbers | 2 | 9 | 0 | 11 |
| 3 cross-references | 0 | 2 | 6 | 8 |
| 4 consistency | 0 | 2 | 3 | 5 |
| 5 citations (content) | 0 | 0 | 0 | 0 |
| 6 language | 0 | 2 | 2 | 4 |
| total | 3 | 19 | 11 | 33 |

(C-14 is a bibliography *format* inconsistency, counted under 4; no citation
content error was found in any chapter.)

All 88 THEORY.md worked exercises are present in the book with full,
checked answers (mapping given per chapter below). All proof-known items
were checked: roadmap links done; σ₋ convention consistent; Sakurai–
Napolitano normalization holds for the 3rd ed.; the bare Chapter 1/6/12
references in Chs 2, 4, 10 are still unlinked (C-13, C-28, C-30). The
chapters use the corrected course-errors versions everywhere; the
Introduction does not in three places (C-17, C-18, C-29).

Five most serious:
1. C-17 — Introduction, Ch 7 roadmap: "to within 1.2 decades" is the
   module-bug number; Chapter 7 (corrected) has −1.61 … +0.01.
2. C-19 — Introduction: "T₂ ≤ 2T₁ for any qubit obeying a Lindblad
   equation" is false (σ_x jump); Ch 10 correctly restricts it to
   phase-covariant generators.
3. C-27 — Exercise 2.1 answer: both intermediate polarization-identity
   signs are wrong (they cancel in the conclusion).
4. C-24 — Ch 1 after Example 1.17: θ = π/8 is halfway (not a quarter of
   the way) from product to Bell state.
5. C-29 / C-18 — Introduction repeats THEORY.md's uncorrected claims that
   Edmonds' reduced element is a different normalization (Ch 3 proves it is
   the same) and that the 21 cm remainder is "recoil, QED and finite size"
   (omits the dominant Breit term that Ch 9 names).

Also notable: C-16/C-31 (chapters 1, 4, 11, 12 refer the reader to
"THEORY.md"/"the theory text"/"the theory companion"), C-28/C-15/C-22
(many bare §/Section/Chapter references), C-14 (Ch 10 and Ch 3
bibliography style), C-6 (Ch 7 repeats "from a = 3 on" for the textbook
double-well formula).


Reading order: 06, 07, 08, 09, 10, 11, 12, 00, 01, 02, 03, 04, 05.

Global mechanical check (script C-work/links.py): every Markdown link in the
book resolves to an existing file and anchor, and every "§N.k"/"Chapter N"
link label agrees with its target heading. Bare (unlinked) references to this
book are reported per file below.

## 06-scattering.md

All 7 THEORY.md Ch 6 exercises present with full answers: Ex 1 → Example 6.10
(+ Exercise 6.12), Ex 2 → Exercise 6.10, Ex 3 → Exercise 6.18, Ex 4 →
Exercise 6.24, Ex 5 → Exercise 6.21, Ex 6 → Exercise 6.22, Ex 7 → Exercise
6.23. proof-known/course-errors items for Ch 6 (fixed target 2 %, screening
angle 2ημ/k, threshold law needs fast-falling potential) are all handled
correctly in the text (§6.1.1 Example 6.3, §6.2.2, §6.3.3).

### C-1  [2 numbers] [severity: imprecise] [confidence: high]
File: 06-scattering.md, §6.1.2 Example 6.6 (line ~176 output header; line ~183 prose)
Text: "|error| of Born sums n = 1, 2, 4, 8" / "The error of the Born sums falls by about the spectral radius per term"
Problem: ch06.py prints the *relative* error |sum_n − T|/|T| (line 190 of ch06.py), not |error|. Exercise 6.6 correctly calls the n = 1 value a "relative error"; the table header and the prose do not.
Fix: in ch06.py's header print "relative error of Born sums n = 1, 2, 4, 8" (and update the quoted block); prose "The relative error of the Born sums falls …".
Verified: read ch06.py lines 184–193; independently, first Born s-wave T_B = 0.2·¼ln5 = 0.0805 vs exact 0.0830+0.0069i gives |diff|/|T| = 0.088.

### C-2  [2 numbers] [severity: imprecise] [confidence: medium]
File: 06-scattering.md, §6.2.3 after Example 6.13 (line ~453)
Text: "so one Richardson step gives `E_b` to six digits"
Problem: the output shows E_b = −0.010286, five significant figures (six decimal places). The Richardson value −0.0102859 is not shown to six significant digits.
Fix: "gives `E_b` to five significant digits" (or "to six decimal places").
Verified: Richardson by hand: −0.0102849 − (2.9e-6)/3 = −0.0102859; printed with %.6f.

### C-3  [6 language/imprecise] [severity: imprecise] [confidence: high]
File: 06-scattering.md, §6.2.3 after Example 6.13 (line ~453)
Text: "At `g = −0.1` Born's `−0.2` is 10% below the exact `−0.2226`."
Problem: −0.2 is numerically *above* −0.2226; it is 10 % smaller in magnitude.
Fix: "Born's `−0.2` is 10% smaller in magnitude than the exact `−0.2226`."
Verified: 0.2/0.2226 = 0.898.

### C-4  [2 numbers] [severity: imprecise] [confidence: high]
File: 06-scattering.md, Exercise 6.24 answer (line ~872)
Text: "The p wave contributes `1.3 × 10⁻⁴` of this."
Problem: 12 sin²δ₁/(ka)² = 1.32e-4 is the absolute p-wave contribution to σ/(πa²) = 3.98682; "of this" reads as a fraction (which is 3.3 × 10⁻⁵).
Fix: "The p wave contributes `1.3 × 10⁻⁴` to this sum."
Verified: δ₁ = −3.3135e-4, 12·(3.3135e-4)²/0.01 = 1.318e-4.

### C-5  [2 numbers] [severity: imprecise] [confidence: medium]
File: 06-scattering.md, Exercise 6.3 answer (line ~98)
Text: "and `(12/13)` MeV `= 0.9231` MeV on carbon (mass ratio about 12)"
Problem: the proton value 0.4997 uses real masses, the carbon value uses the mass-number ratio but is quoted to four digits. With m(¹²C)/m_n = 12/1.008665 = 11.897, E = 0.9225 MeV.
Fix: "and `11.90/12.90` MeV `= 0.9225` MeV on carbon (about `12/13`)".
Verified: 12/(12 + 1.008665) = 0.92247.

No language issues found in 06 beyond C-3.

## 07-wkb.md

All 7 THEORY.md Ch 7 exercises present: Ex 1 → Example 7.4 (+ Exercise 7.4),
Ex 2 → Example 7.13 + Exercise 7.10, Ex 3 → Examples 7.14/7.15 + Exercise
7.13, Ex 4 → Example 7.12 (+ Exercise 7.11), Ex 5 → Example 7.11 (+ §7.2.3
derivation), Ex 6 → Example 7.22, Ex 7 → Example 7.26. The alpha-decay
module bug (course-errors) is avoided: Example 7.21 uses the corrected
formula (Th-232 +17.65, Po-210 −1.61, "within −1.61 .. +0.01"), consistent
with Exercises 7.21–7.22. The QM-book notation difference (G vs 2G) is
stated (§7.4.1). The QM-book callbacks (§5.2.1/Example 5.10, §6.3.1, §6.4.2,
Example 6.23 exponent 97.4, §10.1.2, §11.2, §11.4.1, §7.4.1) were checked
against quantum-mechanics/book and are correct.

### C-6  [1 physics / 3 claim] [severity: imprecise] [confidence: medium]
File: 07-wkb.md, §7.4.3 after Example 7.24 (line ~837)
Text: "The textbook formula looks *better* than the instanton from `a = 3` on, but by a coincidence of errors."
Problem: course-errors.md (Ch 7) flags THEORY's "from a = 3 on it is closer" as true only for the sampled a. The book repeats it. It holds for a = 3, 4, 5 only: at a = 10 Example 7.25 gives naive/instanton = 0.938, while exact/instanton ≈ 1 − 71/(72·66.7) = 0.985, so the naive formula is ~4.7 % off and the instanton ~1.5 %; for deeper barriers the instanton is always closer (naive → 7 % low). Example 7.25's later "At moderate depths…" is correct, but this sentence reads as "for all a ≥ 3".
Fix: "The textbook formula looks *better* than the instanton for `a = 3` to 5, but by a coincidence of errors (by `a = 10` the instanton is closer, Example 7.25)."
Verified: numbers from Examples 7.24/7.25; 1 − 71/(72·66.67) = 0.9852 with O(S₀⁻²) ≈ 2×10⁻⁴.

### C-7  [2 numbers] [severity: imprecise] [confidence: medium]
File: 07-wkb.md, Example 7.2 discussion (line ~74)
Text: "for `x⁴` the density at `b` is the same for every level (Example 7.17)"
Problem: Example 7.17 shows that the *Airy-patch estimate* 2πℓAi(0)²/T½ is level-independent (0.21357); the exact |ψ(b)|² varies (0.197 at n = 0, 0.215 at n = 2, 0.2139 at n = 10).
Fix: "for `x⁴` the density at `b` is nearly the same for every level (the Airy-patch value 0.2136 of Example 7.17)".
Verified: Example 7.17 output.

### C-8  [2 numbers] [severity: imprecise] [confidence: high]
File: 07-wkb.md, Exercise 7.19 answer (line ~682)
Text: "doubling the field gives `T ≈ e^{−G} = 1.473×10⁻³`, nearly a thousandfold more"
Problem: 1.473e-3 / 2.169e-6 = 679, "nearly 700-fold".
Fix: "about 680 times more".
Verified: G = 6.5207 recomputed from SI constants (2/3·√(2mW)·(W/eF)/ħ); e^{6.5207} = 679.

### C-9  [6 language] [severity: typo] [confidence: high]
File: 07-wkb.md
- Exercise 7.6 answer (line ~249): the field is called `E` in "`ℓ = (ħ²/(2m_e eE))^{1/3}`" and `F` in "Its width `W/(eF)`" two lines later (and `F` in Exercise 7.19). → write `eF` in the ℓ formula (`E` is the energy throughout the chapter).

## 08-path-integrals.md

All 7 THEORY.md Ch 8 exercises present: Ex 1 → Example 8.7, Ex 2 → Examples
8.8 + 8.21, Ex 3 → Examples 8.11 + 8.12 (+ Exercise 8.16), Ex 4 → Example
8.14 + last line of Example 8.17, Ex 5 → Example 8.16 + Exercise 8.20, Ex 6 →
Example 8.23 + Exercise 8.26, Ex 7 → Example 8.18. The transfer-matrix grid
failure from course-errors is Exercise 8.19 (correct). Derivations checked by
hand: Fresnel/principal root, symmetric BCH, composition (Exercise 8.1),
Gaussian update rule, S_cl and ẋ(0), ẋ(t), lattice oscillator (cos ω̃ε =
1 − ω²ε²/2, M; ω̃ and M expansions), Euclidean rotation, cosh matching and
the 3u⁴/1280 term, Hessian eigenvalues of Exercise 8.16, kink and S₀,
J₀ stationary phase, prepoint factor. Comp-phys refs §1.3.2, §11.x, §12.3.2
checked. Citations all correct.

### C-10  [3 cross-reference (sister book)] [severity: imprecise] [confidence: medium]
File: 08-path-integrals.md, §8.3.2 "One Slice as a Matrix" (line ~636)
Text: "the Ising model, whose partition function the computational-physics book, §10.1.2, wrote as the trace of a power of a row-to-row transfer matrix"
Problem: computational-physics §10.1.2 is "Exact Enumeration of Small Lattices"; the transfer matrix `Z = Tr(Tᴸ)` appears only in the answer to its Exercise 10.5 (and a mention of Onsager in §10.3). "wrote … as" overstates it.
Fix: "…whose partition function can be written as the trace of a power of a row-to-row transfer matrix (the computational-physics book, Exercise 10.5)".
Verified: grep of computational-physics/book/10-ising.md (lines 103, 209–213, 493).

### C-11  [2 numbers] [severity: imprecise] [confidence: low]
File: 08-path-integrals.md, Exercise 8.21 answer (line ~779)
Text: "`(4 × 0.667969 − 0.667916)/3 = 0.667986`"
Problem: with the printed six-digit values the arithmetic gives 0.6679867 → 0.667987; the 0.667986 comes from unrounded inputs. A reader checking the line gets a different last digit.
Fix: quote seven digits for the two inputs, or write "≈ 0.667986".
Verified: (2.671876 − 0.667916)/3 = 0.6679867.

No language issues found in 08.

## 09-atomic-structure.md

All 8 THEORY.md Ch 9 exercises present: Ex 1 → Exercise 9.5, Ex 2 →
Exercise 9.6, Ex 3 → Exercise 9.7, Ex 4 → Exercise 9.11, Ex 5 → Examples
9.20/9.21 + Exercises 9.15/9.16, Ex 6 → Examples 9.17–9.19, Ex 7 → Exercise
9.17, Ex 8 → Example 9.26. Both Ch 9 course-errors items are handled
correctly: the Stark crossover is treated as a 3-level problem with the
±√3 eℰa₀ intermediate regime (Example 9.21), and the 56 ppm remainder names
the Breit correction (+79.9 ppm) first (Example 9.24).
Independently verified: ⟨p⁴⟩ trick, the three radial averages and their
derivations, Darwin coefficient ⟨δr²⟩ = ¾(ħ/mc)², the j-only identity
(Exercise 9.6, both signs), the (5/256)α⁶mc² = 0.364 MHz Dirac correction to
the 2p interval (from the α⁶ term of the Dirac expansion), the m_j = ±½
blocks and eigenvalues, Clebsch–Gordan signs −1/√3, √(2/3), the 2s–2p radial
integral, Unsöld bound, α_d in SI (7.4195e-41, 0.6668 Å³, 56 kHz), the 21 cm
M1 rate (2.869e-15 s⁻¹, 11.0 Myr), muonium (4464.2 MHz, 201 ppm), Bethe
prefactor 135.644 MHz and the 1S estimate (8127 MHz). QM-book callbacks
(§10.1.1, §10.2.2, Example 10.17, Example 11.18, §11.3.1–2, §7.4.2, §8.4.1)
exist and say what is claimed. Citations correct.

No findings in 09.

## 10-open-systems.md

All 8 THEORY.md Ch 10 exercises present: Ex 1 → Examples 10.1 + 10.7, Ex 2 →
Examples 10.4 + 10.5, Ex 3 → Example 10.17 + "Why T₂ Cannot Exceed 2T₁",
Ex 4 → Example 10.21, Ex 5 → Example 10.18, Ex 6 → Example 10.24, Ex 7 →
Example 10.26, Ex 8 → Example 10.13. proof-known σ₋ convention: stated once
(line 9: |0⟩ ground, σ₋ = |0⟩⟨1|, ground at r_z = +1) and used consistently
(Bloch map of amplitude damping, "σ₋ takes |1⟩ to |0⟩", optical Bloch
equations relax to w = −1). course-errors Ch 10 (T₂ ≤ 2T₁ argument): the
book restricts the positivity argument to late times and the general claim
to phase-covariant generators — correct. Verified by hand: Kraus sets and
mixing matrix W, depolarizing identity, Choi eigenvalues of Φ_λ, Pauli-
generator decay rates and p_x = −0.0171, Lindblad shift invariance
(Exercise 10.7), row-major vec identity, RK4 factor values and the 2.785294
root, optical Bloch equations (all three signs), steady state, Exercise
10.19 (ρ₀₁ = i/3, purity 7/9), Exercise 10.20 reduction, parity formula
R = (e + c)/(1 + ce), Exercise 10.22, Zeno expansions incl. +π⁴/(32N²),
slow eigenvalue of the (v, w) block. Citations correct (but see C-14).

### C-12  [1 physics / 2 numbers] [severity: imprecise] [confidence: medium]
File: 10-open-systems.md, §10.4.2 after Example 10.27 (line ~865)
Text: "Watching the qubit fifty times per Rabi period nearly freezes it."
Problem: the example has γ_φ = 50Ω, i.e. 50 dephasing events per radian of Rabi phase; a Rabi period is 2π/Ω, so this is ~314 γ_φ-times per period. Matched to projective measurements every τ (transfer rate Ω²τ/4 against Ω²/(2γ_φ) for ρ₁₁), τ = 2/γ_φ, i.e. about 157 measurements per Rabi period. "Fifty times per Rabi period" is off by a factor 3–6.
Fix: "Dephasing at fifty times the Rabi frequency, the equivalent of measuring about 150 times per Rabi period, nearly freezes it."
Verified: ρ̇₁₁(0⁺) from ẇ = −(Ω²/γ_φ)w with w = −1 gives Ω²/(2γ_φ); from cos²(Ωτ/2) per interval, Ω²τ/4.

### C-13  [3 cross-reference] [severity: typo] [confidence: high]
File: 10-open-systems.md, lines 7, 21, 35, 93, 152, 193
Text: "partial trace of Chapter 1", "that Chapter 1 introduced", "In the language of Chapter 1", "that Chapter 1 found for ensembles", "Peres test for entanglement of Chapter 1", "column completion of Chapter 1"
Problem: the six bare "Chapter 1" references listed in proof-known.md are still unlinked.
Fix: link each, e.g. `[Chapter 1](01-density-operators.md)` or to the specific section (partial trace §1.2.x, ensembles/HJW §1.1.x, Peres §1.3.x, Naimark §1.4.x — use the anchors of 01-density-operators.md).
Verified: C-work/links.py bare-reference scan.

### C-14  [4 consistency / 5 citation format] [severity: imprecise] [confidence: high]
File: 10-open-systems.md, Further reading (lines 897–904)
Text: e.g. `G. Lindblad, "On the generators of quantum dynamical semigroups", *Commun. Math. Phys.* 48, 119–130 (1976).`
Problem: site/BOOKS.md requires "Initials Surname, *Title*, Publisher, Year." (title in italics, year last, no parentheses), the form every other chapter uses (e.g. Ch 8: "G. Lindblad"-style entries such as "M. Kac, *On distributions of certain Wiener functionals*, Transactions of the American Mathematical Society, 1949."). Ch 10's eight article entries use quotes, italic journal abbreviations, volume, pages and "(year)". The PDF merges these into one bibliography, so the style will be visibly mixed.
Fix: rewrite in the book's form, e.g. "G. Lindblad, *On the generators of quantum dynamical semigroups*, Communications in Mathematical Physics, 1976." (same for Gorini–Kossakowski–Sudarshan, Choi, Zurek, Brune et al., Misra–Sudarshan, Itano et al.).
Verified: compared with BOOKS.md and the Further reading of Chs 6–9.

## 11-quantum-information.md

All 8 THEORY.md Ch 11 exercises present: Ex 1 → Exercise 11.4, Ex 2 →
Example 11.11 + Exercise 11.9, Ex 3 → Example 11.9 + Exercise 11.6, Ex 4 →
Exercise 11.14, Ex 5 → Exercise 11.17, Ex 6 → Example 11.23 + Exercise
11.19, Ex 7 → Exercise 11.21, Ex 8 → Example 11.30. course-errors Ch 11:
θ = arcsin(1/16) is given correctly as 0.0625408, and k_opt = ⌊π/(4θ)⌋ is
justified as the nearest integer to π/(4θ) − ½ (Exercise 11.22). Verified:
memory table, Pauli/H/S/T identities, Euler product matrix, T·HTH angle and
axis, the algebraic-integer irrationality proof (4x² + 4x − 7 = 0), counting
bound, cloner fidelities and sphere average, D₂ = ½, teleportation
expansion (all four coefficients), Exercises 11.15/11.16 ((2 + λ)/3 =
0.789293), superdense/no-ebit table, DJ bias and 2C(N/2,k)/C(N,k), Grover
numbers (θ, period 50.2573, p at k = 25/50/75, M = 3, 4), QFT product form,
gate counts and Example 11.30 convergents. Citations correct.

### C-15  [3 cross-reference] [severity: typo] [confidence: high]
File: 11-quantum-information.md, lines 29, 112, 178, 303, 375, 448
Text: "the Hadamard gate `H` of §11.1.2", "Bernstein–Vazirani (§11.4.1)", "the Bell state `|Φ⁺⟩` of §11.2.2", "phase kickback (§11.4.1)", "as teleportation does in §11.3.1", "superdense coding (§11.3.2)"
Problem: six bare, unlinked "§11.k.m" references to this chapter — violates the book's reference convention.
Fix: `[§11.1.2](#1112-the-standard-gates)`, `[§11.4.1](#1141-deutschjozsa)`, `[§11.2.2](#1122-bell-states-and-the-ebit)`, `[§11.3.1](#1131-teleportation)`, `[§11.3.2](#1132-superdense-coding)` (anchors as generated by the site; check with the build).
Verified: C-work/links.py bare-reference scan, headings of the chapter.

### C-16  [6 language / unclear] [severity: imprecise] [confidence: high]
File: 11-quantum-information.md lines 537, 705, 803, 897, 915; also 01-density-operators.md lines 201, 498, 548, 612, 757, 840
Text: "THEORY.md's worked example teleports…", "The THEORY.md exercise:", "The THEORY.md worked example:", "THEORY.md's Exercise 8 applies…"; Ch 1: "This is THEORY.md's first exercise." (and third, seventh, fourth, fifth, sixth)
Problem: the book replaces THEORY.md in the PDF (BOOKS.md: "uses them as its main text, replacing THEORY.md"); the reader of the book has no "THEORY.md" and these phrases are internal bookkeeping. No other chapter does this.
Fix: drop the phrase (e.g. "**Example 11.26** (…). `aqm.grover_success` simulates…") or say "the course's companion notes" if a pointer is wanted.
Verified: grep "THEORY" over book/*.md (only Chs 1 and 11).

## 12-dirac.md

All 8 THEORY.md Ch 12 exercises present: Ex 1 → Example 12.9, Ex 2 →
Examples 12.3/12.6 (+ Exercise 12.3), Ex 3 → Example 12.13, Ex 4 → Example
12.17, Ex 5 → Example 12.20 (+ 12.21), Ex 6 → Example 12.22, Ex 7 → Example
12.26 (+ Exercise 12.22), Ex 8 → Example 12.29 (+ Exercise 12.24). Worked
examples (a)–(d) also present. course-errors Ch 12 (dirac_landau_levels
truncation rule) is described correctly in Exercise 12.14 (38 levels, the
dropped n = 19 eigenvector with 73 % on the top level, the artefact at E = m).
Independently verified: KG current and ρ = (E/m)|φ|², spin-0 Coulomb
dictionary and ν, Exercise 12.5 (0.250757 at Z = 68), (Zα)⁴ expansions
(Exercises 12.6/12.17), 13/4 and 7/12 brackets, (γ⁵)² by counting swaps,
the Dirac→Weyl unitary (both γ⁰ and γ⁵), the 4-gamma trace, [H, Σ_z],
[H, L_z], Frobenius norm 4|p_⊥|, (σ·π)² and [π_x, π_y], Landau E_n, cyclotron
energy 1.157676e-4 eV and B_c, U⁹¹⁺ 1s and n = 2 bindings, step matching
(b, c, R, T, current 2 Re a), all Klein-zone numbers incl. E = 1.2 case,
Zitterbewegung drift/amplitude/max at p = m/√2, electron scales, critical
fields, g − 2 numbers. n_fock = 80 gives the "320×320" of Example 12.16.
QM-book callbacks (§2.4.1, §6.2.1, §8.2.2, §8.4.1, §8.4.3, §9.3.1, §10.2.3,
Exercise 1.18) checked. Citations correct.

Ch 12 has the same internal-bookkeeping phrasing as C-16: "This is the
theory text's first exercise" / "worked example (c) of the theory text" in
Examples 12.9, 12.13, 12.16, 12.17, 12.18, 12.20, 12.22, 12.23, 12.26, 12.29
(lines 314, 457, 561, 604, 624, 685, 752, 774, 862, 933). Included in C-16
(fix: delete the sentence; the reader has no "theory text").

No other findings in 12.

## 00-introduction.md

Verified: the 88-exercise count (7 × 8 + 8 × 4 from THEORY.md), the roadmap
numbers against each chapter (Chs 1–6, 8–12 consistent; Ch 7 see C-17), the
CG swap sign (+0.816497 → −0.816497), 27.9925 GHz, AB phase 1.5193 rad,
h/e, Lyman-α 121.50/121.57 nm, the QM-book "second course" remark (§8.3.2),
appendices (site/pdf.py adds A and B).

### C-17  [2 numbers / course-errors not propagated] [severity: error] [confidence: high]
File: 00-introduction.md, roadmap "Chapter 7" (line ~360–363)
Text: "one formula without fitted parameters tracks six measured half-lives, from 164 µs to `1.4 × 10¹⁰` years, 21.4 decades, to within 1.2 decades"
Problem: "within 1.2 decades" is THEORY.md's figure, produced by the confirmed module bug in alpha_decay_log10_half_life (course-errors Ch 7). Chapter 7 itself (Example 7.21) uses the correct formula and finds model − measured from −1.61 (Po-210) to +0.01, five of six within 0.47 decades. The introduction contradicts the chapter.
Fix: "…21.4 decades, five of them to within half a decade; the sixth, Po-210 with its closed neutron shell, lives 1.6 decades longer than predicted"
Verified: Example 7.21 output and prose (07-wkb.md lines 744–748); course-errors.md.

### C-18  [1 physics / course-errors not propagated] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Why every number is checked", third bullet (line ~723–726)
Text: "The remainder is recoil, QED and the proton's finite size."
Problem: course-errors (Ch 9) notes that this THEORY.md sentence omits the relativistic Breit correction (+79.9 ppm for 1s), the largest single piece; Chapter 9 (Example 9.24) lists Breit first. The introduction repeats the uncorrected version, and the bullet's own heading is "Explain every discrepancy".
Fix: "The remainder is a sum of partly cancelling pieces: the relativistic (Breit) correction, +79.9 ppm, higher-order QED, recoil, and the proton's finite size and structure."
Verified: 09-atomic-structure.md lines 774–777; course-errors.md.

### C-19  [1 physics] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Why it matters", Quantum technology (line ~101)
Text: "Chapter 10 derives why `T₂ ≤ 2T₁` for any qubit obeying a Lindblad equation."
Problem: false in that generality, and not what Chapter 10 claims. Chapter 10 (§10.3.1) proves it for phase-covariant generators (jumps σ₋, σ₊ and σ_z dephasing); course-errors (Ch 10) gives the counterexample: a σ_x jump leaves r_x undamped while r_z relaxes, so the x-coherence outlives 2T₁.
Fix: "Chapter 10 derives why `T₂ ≤ 2T₁` for a qubit relaxing through decay, excitation and dephasing (a phase-covariant Lindblad equation)."
Verified: 10-open-systems.md line 541; for L = √γ σ_x, Γ_x = 0, Γ_z = 2γ (Pauli-generator rates of §10.2.3).

### C-20  [4 consistency] [severity: typo] [confidence: high]
File: 00-introduction.md, "Explain every discrepancy", first bullet (line ~718)
Text: "the correction `1/(1 − 4V²/(δW))`"
Problem: Chapter 4 writes the band width as `B = Nδ` and the correction as `c = 4V²/(δB)` (04-golden-rule.md lines 571, 589), precisely to avoid THEORY.md's double use of `W` (course-errors Ch 4). The introduction reverts to `W`.
Fix: "`1/(1 − 4V²/(δB))`, with `B` the band width".
Verified: grep of 04-golden-rule.md.

### C-21  [4 consistency] [severity: typo] [confidence: high]
File: 00-introduction.md, Notation, "Pauli and Dirac matrices" (line ~790)
Text: "`γ⁰ = β`, `γ^i = βα_i`, and `γ₅`."
Problem: Chapter 12 writes `γ⁵` (superscript) throughout (lines 268, 310–330).
Fix: "`γ⁵`".
Verified: grep of 12-dirac.md.

### C-22  [3 cross-reference] [severity: typo] [confidence: high]
File: 00-introduction.md, many lines outside the roadmap: 101, 103, 109, 110, 114, 116, 122, 123, 125, 126, 162, 207–211, 244, 250, 254, 257, 430, 461–488, 576–577, 601–603, 717–728, 741–765, 791–793, 810, 816, 827
Text: e.g. "Chapter 10 derives why…", "Kramers degeneracy (Chapter 2)", "(Chapter 4)"
Problem: proof-known.md covers only the roadmap headings (now linked). The book's rule is that every reference to this book is a Markdown link; the introduction has ~60 bare "Chapter N".
Fix: link at least the first mention per paragraph, `[Chapter 10](10-open-systems.md)`, etc. (or have the coordinator decide that the introduction is exempt and say so).
Verified: C-work/links.py bare-reference scan.

### C-23  [3 claim] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, "Dependencies between chapters" table (lines 446–459)
Text: "6 Scattering | (4) | (none)"; "7 WKB | (none) | 8"; "8 Path integrals | 7 | (none)"; "9 Atomic structure | 3, (2) | 12"; "12 Dirac | 9, (2), (3)"
Problem: by the table's own definition ("parentheses mark a light dependence, one section or one comparison") several backward dependencies are missing: Ch 6 uses §1.1.1 (Exercise 6.22), §2.3.1 (Exercise 6.4) and §3.1.2 (Exercise 6.22); Ch 7 uses §5.1.2 (the adiabatic-condition comparison); Ch 8 uses §2.2.2 (parity) and §2.1.2; Ch 9 uses §4.4.2 (Exercise 9.18) and §5.2/§5.3.1; Ch 12 uses §11.1.1. The "Used by" column is correspondingly incomplete (e.g. 1 is used by (6); 5 is used by (7), (9) — so "Chapter 5 is a leaf" (line 465) is not quite right either).
Fix: add the parenthesised entries, or restrict the caption to "dependencies needed to follow the chapter".
Verified: cross-chapter link census of book/*.md (backward links only).

## 01-density-operators.md

All 7 THEORY.md Ch 1 exercises present: Ex 1 → Example 1.6, Ex 2 → Example
1.10 (+ text of §1.2.2), Ex 3 → Example 1.16, Ex 4 → Example 1.20, Ex 5 →
Example 1.24, Ex 6 → Example 1.27, Ex 7 → Example 1.18 (+ Exercise 1.14).
course-errors Ch 1 (cross terms ±√3/4 belong to each projector, ±√3/8 in
the mixture): the book attributes ±√3/4 to the projectors — correct.
Verified by hand: Examples 1.1–1.3 (incl. det = 0.155, min eigenvalue
0.191779), Exercise 1.2, purity/entropy pairs, Jensen bound, Bloch maps,
HJW one-line proof, Fourier ensembles, Schmidt/ρ_B = (c†c)*, golden-ratio
state, Page's formula (1/3), Werner purity and PT spectrum via F^{T_B},
purifications and MUᵀ, the hidden-variable projection-area argument, trine
and tetrahedron probabilities, Naimark rows, mutual informations (1/3,
log₂(3/2), 0.459148), Exercise 1.22. Citations correct.

### C-24  [2 numbers] [severity: error] [confidence: high]
File: 01-density-operators.md, after Example 1.17 (line ~536)
Text: "The entropy is already 0.6 bit at `θ = π/8`, a quarter of the way in angle, because the binary entropy is steep near 0."
Problem: the table runs from θ = 0 (product) to θ = π/4 (Bell state); π/8 is halfway in angle, not a quarter. (It is a quarter of 0…π/2, but the text's scale is product → Bell.) The point being made (0.6 of the 1-bit maximum at the angular midpoint) survives.
Fix: "…at `θ = π/8`, halfway in angle, because…"
Verified: table rows 0π/16 … 4π/16.

### C-25  [2 numbers / unclear] [severity: imprecise] [confidence: medium]
File: 01-density-operators.md, after Example 1.2 (line ~75)
Text: "Five independent real numbers (three states, three weights summing to 1) have been compressed into the three that a 2 × 2 Hermitian matrix of unit trace holds."
Problem: the count does not add up. Three pure qubit states take two real parameters each (6) and three weights summing to 1 take 2: eight numbers. If the states are regarded as given, only the 2 weights are free. "Five" matches neither reading.
Fix: "Eight real numbers (two angles for each of the three states, and two independent weights) have been compressed into the three…"
Verified: parameter count.

### C-26  [3 cross-reference] [severity: typo] [confidence: high]
File: 01-density-operators.md, §1.1.3 "Convexity: Mixtures Are Chords" (line ~214)
Text: "which is the geometric root of Sub chapter 1.2."
Problem: bare, unlinked reference (elsewhere the chapter links "[Sub chapter 1.2](…)").
Fix: "[Sub chapter 1.2](01-density-operators.md#12-mixtures-ensembles-and-their-ambiguity)" (or `[§1.2](#12-…)`).
Verified: links.py scan.

Ch 1 also has the "THEORY.md's Nth exercise" phrasing (Examples 1.6, 1.16, 1.18, 1.20, 1.24, 1.27) — see C-16.

## 02-time-reversal.md

All 7 THEORY.md Ch 2 exercises present: Ex 1 → Exercise 2.4, Ex 2 →
Exercise 2.16, Ex 3 → Exercise 2.17, Ex 4 → Example 2.9 + Exercise 2.10,
Ex 5 → Exercise 2.8 (+ Example 2.7), Ex 6 → Example 2.20, Ex 7 → Exercise
2.21. Both Ch 2 course-errors items are handled: the invariant spin-1
vectors are correctly identified as y, z, x (line 727, Exercise 2.21), and
Stone's theorem is stated with strong continuity (line 121). Verified:
group-commutator sign, characters, dimer dynamics, parity selection rules
and grid values, Laporte angular integrals, Exercise 2.11, grid momentum
closed forms, Θ for spin ½ and its action, Exercise 2.19, zero-field
levels, Exercise 2.23, quaternion block condition, Dyson counts. Citations
correct.

### C-27  [1 mathematics] [severity: error] [confidence: high]
File: 02-time-reversal.md, Exercise 2.1 answer (line ~91)
Text: "`‖φ + iψ‖² = ‖φ‖² + ‖ψ‖² + 2 Re⟨φ|iψ⟩ = ‖φ‖² + ‖ψ‖² + 2 Im⟨φ|ψ⟩`" … "`‖Aφ − iAψ‖² = ‖Aφ‖² + ‖Aψ‖² − 2 Im⟨Aφ|Aψ⟩`"
Problem: with the book's convention (linear in the second argument, Introduction "Notation"), ⟨φ|iψ⟩ = i⟨φ|ψ⟩ and Re(iz) = −Im z, so ‖φ + iψ‖² = ‖φ‖² + ‖ψ‖² − 2 Im⟨φ|ψ⟩; likewise Re(−iw) = +Im w gives ‖Aφ − iAψ‖² = … + 2 Im⟨Aφ|Aψ⟩. Both intermediate signs are wrong; they cancel, so the conclusion Im⟨Aφ|Aψ⟩ = −Im⟨φ|ψ⟩ is right, but a student checking the algebra will get stuck.
Fix: "`… + 2 Re⟨φ|iψ⟩ = ‖φ‖² + ‖ψ‖² − 2 Im⟨φ|ψ⟩`" and "`‖Aφ − iAψ‖² = ‖Aφ‖² + ‖Aψ‖² + 2 Im⟨Aφ|Aψ⟩`".
Verified: z = a + ib ⇒ iz = −b + ia, Re(iz) = −b.

### C-28  [3 cross-reference] [severity: typo] [confidence: high]
File: 02-time-reversal.md, lines 65, 67, 157, 410, 513, 634, 648, 867 (plus the known bare Chapter 1 at 7, 21 and Chapter 12 at 7)
Text: "which matters in Sub chapter 2.3", "(Section 2.1.2)", "will matter in Section 2.3.2", "Contrast time reversal in Sub chapter 2.3", "(Section 2.1.2)", "Compare Section 2.2.1", "(Section 2.4.2)", "invariant vectors of Section 2.4.2"
Problem: bare "Section N.k.m"/"Sub chapter N.k" references — the convention forbids them ("A bare unlinked §N.k, or Section N.k, that means this book is a finding"). The same pattern occurs in Ch 3 (lines 9, 107, 222, 511, 656, 881, 924) and Ch 1 (line 214, C-26).
Fix: replace each by a link, e.g. `[§2.1.2](#212-generators-translations-and-rotations)`, `[§2.3](#23-time-reversal)`, `[§2.3.2](#232-time-reversal-with-spin)`, `[§2.2.1](#221-noethers-theorem-in-quantum-mechanics)`, `[§2.4.2](#242-integer-spin-no-protection)`; for Ch 3 likewise. Link Chapter 1/12 (proof-known).
Verified: grep for "Sub chapter N"/"Section N" not preceded by "[".

## 03-clebsch-gordan.md

All 7 THEORY.md Ch 3 exercises present: Ex 1 → Exercise 3.4, Ex 2 → Example
3.5, Ex 3 → Exercise 3.25, Ex 4 → Exercise 3.15, Ex 5 → Exercise 3.22, Ex 6
→ Exercise 3.23, Ex 7 → Exercise 3.19. course-errors Ch 3 handled: Edmonds'
reduced element is shown to equal the course's (§3.4.2, Exercise 3.27), and
Example 3.20 counts the allowed elements (10/6/6/4 of 48/24/24/12).
proof-known: Sakurai–Napolitano divide by √(2J + 1) of the ket — true in
the 3rd ed. (eq. 3.11.31) as in the 2nd. Verified by hand: J² flip-flop
matrices, Exercise 3.2 incl. the ladder form of (J₁ × J₂)_z, Exercises
3.4/3.5 lowering, the top-state sign recursion and Exercise 3.11, both
Racah evaluations of Example 3.12 and Exercise 3.12, the j₂ = ½ closed
forms and Exercise 3.14, 3j values (1/√6, √(2/15)), Exercise 3.17,
rank-2 lowering and ±√6, Example 3.21's √2, projection factors
(2/3, 1/3, 4/3, −1/3), −√2/3 off-diagonal S_z, Example 3.27's
(1 ± 2√2/3)/2, Exercise 3.23 (16.2 MHz), Exercises 3.24/3.27/3.28 and the
Sakurai-form numbers. QM §9.1.2 does contain the Y_1^1 phase. The bare
"Sub chapter 3.x"/"Section 3.x.y" references (lines 9, 107, 222, 511, 656,
881, 924) are included in C-28. The Further-reading entries for Racah
(1942) and Eckart (1930) use the quoted-title/journal-volume style of
Ch 10 (C-14); same fix.

No other findings in 03.

## 00-introduction.md (addendum after reading Ch 3)

### C-29  [4 consistency / 1 claim] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Phase and sign conventions", Wigner–Eckart bullet (lines ~803–806)
Text: "Sakurai and Napolitano divide by `√(2J + 1)` of the ket, and Edmonds adds a phase and writes a 3j symbol. Only quantities such as `|⟨…⟩|²` and energies compare across books."
Problem: this is THEORY.md's statement, which course-errors (Ch 3) flags: Edmonds' reduced matrix element is identical to the course's (total phase (−1)^{2J+2J′} = +1). Chapter 3 says so explicitly (§3.4.2: "Edmonds' formula looks different but defines the same number"; Exercise 3.27; Example 3.28 columns 1 and 2 equal). The introduction presents Edmonds as a third, incompatible normalization.
Fix: "Sakurai and Napolitano divide by `√(2J + 1)` of the ket; Edmonds writes a phase and a 3j symbol, which defines the same reduced element as this book. Mixing conventions is safe only for quantities such as `|⟨…⟩|²` summed into line strengths, and energies."
Verified: 03-clebsch-gordan.md lines 878–894, 920–926.

## 04-golden-rule.md

All 7 THEORY.md Ch 4 exercises present: Ex 1 → Example 4.7, Ex 2 →
Exercise 4.10, Ex 3 → Example 4.17, Ex 4 → Exercise 4.21, Ex 5 → Example
4.21, Ex 6 → Example 4.24 + Exercise 4.23, Ex 7 → Example 4.19. All Ch 4
course-errors items are fixed in the text (band width B = Nδ, the memory
regime t ≲ 1/B, the residue Z² = 1.0145 / ln Z² = 0.0144 in Exercise 4.14).
Verified by hand: interaction-picture algebra, Example 4.3's c_f⁽¹⁾,
c_i⁽²⁾ and E⁽²⁾ = −λ² (QM Example 11.1 is that Hamiltonian), Example 4.4's
rotating-frame P = 0.4646, Exercise 4.5 (16π²b⁶), Exercise 4.7 admixture,
sinc² FWHM/area, Exercises 4.8–4.11, mode counting (ρ(E), 8πν²/c³, Weyl
wall term 9/(4R), 2D count), memory kernel, missing-tail self-energy
c = 4V²/(δB), pole and residue, Exercises 4.15/4.16 (0.039490, 0.039872),
quadratic regime and 2π/B crossing, picket-fence revival (2/e)² and the
second revival x = 3 ± √5, P = 0.3819 at 525.80, Zeno estimate 0.836,
sudden-limit overlaps (32/(π²(4 − n²)²), 16√2/27, −½), 5 keV electron
timing, Einstein A derivation and (4/3)αω³|r|²/c², 128√6/243,
(3/2)⁸α⁻³ ≈ 6.6 × 10⁷, Lyman-β ratio 0.267. Citations correct.

### C-30  [3 cross-reference] [severity: typo] [confidence: high]
File: 04-golden-rule.md, line 9 and line 223
Text: "the Born approximation of Chapter 6 is the golden rule for scattering"; "the two-level formula of the first course (§7.4.1 there)"
Problem: (1) the bare "Chapter 6" listed in proof-known.md is still unlinked. (2) "(§7.4.1 there)" is a bare § for the sister book in a form the convention does not use; elsewhere the chapter writes "the quantum mechanics book, §7.4.1" (e.g. lines 246, 360).
Fix: "[Chapter 6](06-scattering.md#621-scattering-as-a-fourier-transform)"; "the two-level formula of the quantum mechanics book, §7.4.1".
Verified: links.py scan; line 223.

### C-31  [4 consistency / 6 language] [severity: typo] [confidence: high]
File: 04-golden-rule.md lines 302, 650, 736, 775 ("This is Exercise 1/3/7/5 of the course's theory companion"); 12-dirac.md (10 × "the theory text's …"); 01/11 ("THEORY.md's …", C-16)
Problem: three different names for the same thing in three chapters ("THEORY.md", "the theory text", "the course's theory companion"). The Introduction (line ~137) introduces it as "Its theory companion". If the coordinator keeps such pointers at all (see C-16), they should use one name.
Fix: either delete all these sentences (preferred, C-16) or write uniformly "the theory companion's Exercise N".
Verified: grep "THEORY\|theory text\|theory companion" over book/*.md.

## 05-geometric-phases.md

All 7 THEORY.md Ch 5 exercises present: Ex 1 → Exercise 5.9, Ex 2 →
Example 5.8 (+ §5.2.1 derivation), Ex 3 → Exercise 5.14 + Example 5.17,
Ex 4 → Exercise 5.15, Ex 5 → Example 5.5 (+ Exercise 5.5), Ex 6 → Example
5.21, Ex 7 → Examples 5.23/5.24 (+ Exercise 5.22). course-errors Ch 5
(berry_phase_cone limit −jΩ only mod 2π) is handled: Example 5.17 reduces
−jΩ to (−π, π]. Verified by hand: the amplitude equation and ⟨m|ṅ⟩,
A_φ = −sin²(θ/2), Exercise 5.3 (cos²(θ/2) = A + 1), integration by parts
and η, the rotating-frame Rabi solution of Example 5.4 and Exercise 5.4
(ΩT/2 = 8π − 0.1204), box overlaps, Exercise 5.6 (9π/8 = 3.534), the LZ
weight and window 16V/(3α), Fresnel first order, Exercises 5.10/5.11,
F_θφ = −½ sin θ, Foucault numbers (88.92°, 271.08°, 11.33°/h), Bargmann
small-step limit, Exercise 5.14, cos θ′ expansion and Exercise 5.17,
⟨H⟩ = E′ + (ω/2)cos θ′ and the exact AA phase, Exercise 5.19 (3.2e-5),
AB phase and h/2e, box energy −2cos(π/7), Chern/degree signs and the jumps
of Exercise 5.23. Citations correct.

### C-32  [2 numbers] [severity: imprecise] [confidence: medium]
File: 05-geometric-phases.md, after Example 5.10 (line ~409)
Text: "while doubling the interval shrinks the differences about tenfold"
Problem: from the printed rows the differences shrink by 7.4e-08 → 2.1e-08 (3.5×), 3.9e-07 → 3.4e-08 (11×) and 1.5e-06 → 2.0e-07 (7.5×): between 3.5 and 11, not "about tenfold".
Fix: "while doubling the interval shrinks the differences by factors of 3 to 11"
Verified: ratios of the "difference" and "T = 160" rows.

## Language / consistency across files

### C-33  [6 language] [severity: typo] [confidence: high]
- Spelling: "tunneling" in 00-introduction.md (7×) and 05-geometric-phases.md (2×), "tunnelling" in 07-wkb.md and 08-path-integrals.md (22×). The book otherwise uses British forms ("centre", "organised", "practises"). → "tunnelling" throughout.
- 07-wkb.md Exercise 7.6: field written `E` then `F` (C-9).
- 12-dirac.md line 763: trailing space after "the reflection is total. " (harmless).
- 00-introduction.md lines 741–743: the "Model units" list item has an unindented continuation line ("lengths are in units of the range of the potential). With lengths") between indented ones; renders, but the source is ragged → re-wrap the item.
