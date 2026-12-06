# Proofreader A: advanced-quantum-mechanics book

All 13 files read in full, in order (00, 01, …, 12), with THEORY.md's chapter, site/BOOKS.md, proof-known.md and course-errors.md. 26 findings (A-1 … A-26).

## Summary

Counts by category and severity:

| Category | error | imprecise | typo | total |
|---|---|---|---|---|
| 1 Physics / mathematics | 3 (A-5, A-6, A-13) | 4 (A-2, A-3, A-4, A-16) | 0 | 7 |
| 2 Numbers | 2 (A-1, A-19) | 2 (A-15, A-17) | 0 | 4 |
| 3 Cross-references | 0 | 1 (A-24) | 7 (A-7, A-8, A-9, A-12, A-20, A-22, A-26) | 8 |
| 4 Consistency | 0 | 2 (A-11, A-14) | 1 (A-18) | 3 |
| 5 Citations (format only) | 0 | 0 | 2 (A-10, A-21) | 2 |
| 6 Language | 0 | 0 | 2 (A-23, A-25) | 2 |
| Total | 5 | 9 | 12 | 26 |

Five most serious:
1. **A-1** (Introduction, roadmap Ch 7): "to within 1.2 decades" is THEORY.md's number from the buggy alpha_decay_log10_half_life; with the correct formula the book itself (Example 7.21) has −1.61 … +0.01, five of six within half a decade.
2. **A-13** (Ch 5, after Example 5.4): "They add at T = 20" is false; sin²(ΩT/2) = 0.32 there (0.25 at T = 5 and 200); only T = 50 is special (near cancellation).
3. **A-19** (Ch 9, Exercise 9.14): "less than a part in 10¹⁰ of its binding energy" is contradicted by the answer's own 560 MHz at 10⁸ V/m (1.7 × 10⁻⁷).
4. **A-5** (Ch 1, after Example 1.2): "Five independent real numbers" — three pure qubit states and three weights summing to 1 are eight.
5. **A-6** (Ch 1, after Example 1.17): θ = π/8 is halfway, not "a quarter of the way", from 0 to π/4.

Next in line: the Introduction repeats three THEORY.md statements that the chapters themselves corrected (A-2 Breit term missing from the 21 cm explanation; A-3 Edmonds' reduced element presented as differing; A-4 T₂ ≤ 2T₁ "for any qubit obeying a Lindblad equation"), plus W for the band width (A-11).

Exercise coverage: every one of THEORY.md's 88 worked exercises (7 + 7 + 7 + 7 + 7 + 7 + 7 + 7 + 8 + 8 + 8 + 8) appears as a worked Example or an Exercise with a full answer; the mapping is listed at the end of each chapter's section below. All course-errors.md items are handled correctly in the chapters (Ch 1 cross terms, Ch 2 |y⟩|z⟩|x⟩ order and strong continuity, Ch 3 Edmonds and the 10-of-48 count, Ch 4 B and Z², Ch 5 mod 2π, Ch 6 fixed target/screening/threshold/Numerov order, Ch 7 module bug, Ch 8 Δτ below h, Ch 9 three-level Stark and Breit, Ch 10 phase-covariant T₂ bound, Ch 11 0.0625408 and the floor rule, Ch 12 Landau artefacts); the exceptions are the Introduction (A-1, A-2, A-3, A-4) and Ch 7's "from a = 3 on" (A-16). proof-known.md: the Ch 2 (A-8), Ch 4 (A-12) and Ch 10 (A-20) plain-text chapter references are still unlinked; σ₋ = |0⟩⟨1| is stated and used consistently (Ch 10 line 9, Introduction line 811); Sakurai–Napolitano's 3rd-edition normalization (√(2J+1) of the ket) is attributed correctly.

Method: every displayed number in the prose was re-derived by hand or with short scripts in A-work/ (Dirac/KG levels, Bethe Lamb shift, 2p lifetime, etc.); all in-book link anchors resolve (A-work/links.py); QM-book and computational-physics section numbers were checked against those books' headings; `theory_examples.py` reproduces the quoted 386/386 scorecard.

---

## 00-introduction.md

### A-1  [consistency/numbers] [severity: error] [confidence: high]
File: 00-introduction.md, roadmap Chapter 7 (line ~362)
Text: "tracks six measured half-lives, from 164 µs to `1.4 × 10¹⁰` years, 21.4 decades, to within 1.2 decades"
Problem: "within 1.2 decades" is THEORY.md's figure, which inherits the module bug in aqm.alpha_decay_log10_half_life (0.460 decades too large, course-errors.md). With the correct model formula (which the book uses) model − measured runs from −1.61 (Po-210) to +0.01, so the worst case is 1.6 decades; five of six are within 0.47.
Fix: replace "to within 1.2 decades" with the figure Chapter 7 states (e.g. "five of them to within half a decade, the closed-shell Po-210 1.6 decades fast"); re-check against Chapter 7 wording.
Verified: course-errors.md (coordinator-confirmed module bug); to be cross-checked against 07-wkb.md (see later entry if it differs).

### A-2  [physics/consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Explain every discrepancy" (line ~723–726)
Text: "The remainder is recoil, QED and the proton's finite size."
Problem: Omits the relativistic (Breit) correction to the hyperfine splitting, +79.9 ppm for 1s, the largest single piece of the 56 ppm gap (course-errors.md, Ch 9).
Fix: "The remainder is the relativistic (Breit) correction, recoil, QED and the proton's finite size and structure."
Verified: course-errors.md; Breit factor for 1s: (1+3/2 (Zα)²) → 1.5·α² = 79.9 ppm.

### A-3  [physics/consistency] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, "Phase and sign conventions" (line ~803–806)
Text: "Sakurai and Napolitano divide by `√(2J + 1)` of the ket, and Edmonds adds a phase and writes a 3j symbol. Only quantities such as `|⟨…⟩|²` and energies compare across books."
Problem: Edmonds' reduced matrix element is numerically identical to the course's (his phase (−1)^{j′−m′} with the 3j symbol reproduces the CG coefficient divided by √(2J′+1) exactly; course-errors.md, Ch 3). Only Sakurai–Napolitano's differs, by √((2J+1)/(2J′+1)). The sentence implies Edmonds' reduced elements differ too.
Fix: "Edmonds writes the same theorem with a 3j symbol and a phase, which gives the same reduced matrix element; Sakurai and Napolitano divide by `√(2J + 1)` of the ket, so their reduced elements differ by `√((2J+1)/(2J′+1))`."
Verified: (−1)^{j−k+m′}√(2j′+1)(j k j′; m q −m′) = ⟨jm;kq|j′m′⟩ and the 3j symmetry under cyclic/odd permutations gives Edmonds' (−1)^{j′−m′}(j′ k j; −m′ q m) = ⟨jm;kq|j′m′⟩/√(2j′+1) (total phase (−1)^{2j′+... } = +1 for integer k).

### A-4  [physics] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, "Why it matters" (line ~101)
Text: "Chapter 10 derives why `T₂ ≤ 2T₁` for any qubit obeying a Lindblad equation."
Problem: T₂ ≤ 2T₁ follows for phase-covariant generators (amplitude damping + dephasing). For a general Lindblad generator it can fail (a σ_x jump leaves r_x undamped: T₂ for that coherence is infinite while T₁ is finite); course-errors.md, Ch 10. Check Chapter 10's own claim (see later entry).
Fix: "for any qubit whose relaxation is amplitude damping plus dephasing" (or "for the standard Lindblad model of a qubit").
Verified: L = √γ σ_x gives dr_x/dt = 0, dr_y/dt = −2γ r_y, dr_z/dt = −2γ r_z.

Intro: other numbers checked and fine: 2p lifetime A = 6.268e8 s⁻¹, 1.595 ns (→ "1.60 ns" OK); Rutherford 5.176 b/sr; a = −8.40R, Born −0.75R; 2s/2p −56.6032 µeV; 27.9925 GHz; AB phase 1.5193 rad; trine 1/3 bit exact; tritium 0.7023; Page/Werner etc. Links/anchors in all files resolve (script A-work/links.py). Pending cross-checks against chapters: W vs B in "1/(1 − 4V²/(δW))" (Ch 4), Grover numbers (Ch 11), LZ numbers (Ch 5).

## 01-density-operators.md

### A-5  [math] [severity: error] [confidence: high]
File: 01-density-operators.md, §1.1.1 after Example 1.2 (line ~75)
Text: "Five independent real numbers (three states, three weights summing to 1) have been compressed into the three"
Problem: Three pure qubit states carry 2 real parameters each (a point on the Bloch sphere) and three weights summing to 1 carry 2: eight real numbers, not five.
Fix: "Eight independent real numbers (two for each of the three states, two for the weights) have been compressed into the three …"
Verified: parameter count; pure qubit state = point on S².

### A-6  [math] [severity: error] [confidence: high]
File: 01-density-operators.md, §1.3.2, after Example 1.17 (line ~536)
Text: "The entropy is already 0.6 bit at `θ = π/8`, a quarter of the way in angle"
Problem: θ runs from 0 to π/4 in the table; π/8 is halfway in angle, not a quarter. The point (steepness of the binary entropy) is better made with θ = π/16, where S_E is already 0.23 bit at a quarter of the way.
Fix: "The entropy is already 0.6 bit at `θ = π/8`, halfway in angle, and 0.23 bit at `π/16`, a quarter of the way, because the binary entropy is steep near 0."
Verified: table rows 0π/16 … 4π/16.

### A-7  [cross-reference] [severity: typo] [confidence: high]
File: 01-density-operators.md, §1.1.3 "Convexity" (line ~214)
Text: "which is the geometric root of Sub chapter 1.2"
Problem: Bare unlinked in-book reference.
Fix: "[Sub chapter 1.2](#12-mixtures-ensembles-and-their-ambiguity)"
Verified: grep.

Ch 1 coverage: THEORY Ex 1 → Example 1.6; Ex 2 → Example 1.10 (cross terms correctly attributed to each projector, line 328); Ex 3 → 1.16; Ex 4 → 1.20; Ex 5 → 1.24; Ex 6 → 1.27; Ex 7 → 1.18 (+ Exercise 1.14). All present with full working. All other numbers in the chapter re-derived by hand (Ex 1.2 eigenvalues, Werner spectra, trine/anti-trine/projective mutual information 0.459148, Page average, HV-model ellipse area, Naimark rows) and correct.

## 02-time-reversal.md

### A-8  [cross-reference] [severity: typo] [confidence: high]
File: 02-time-reversal.md, several places
Problem: Bare, unlinked references to this book (the reference convention requires links; proof-known.md already lists the Chapter 1/12 ones):
- line 7: "Chapter 1 gave the states" → `[Chapter 1](01-density-operators.md)`; "Chapter 12 builds the Dirac equation" → `[Chapter 12](12-dirac.md)`
- line 21: "the density operator `|ψ⟩⟨ψ|` of Chapter 1" → link
- lines 65, 410: "Sub chapter 2.3" → `[Sub chapter 2.3](#23-time-reversal)`
- lines 67, 513: "(Section 2.1.2)" → `([§2.1.2](#212-generators-translations-and-rotations))`
- line 157: "Section 2.3.2" → `[§2.3.2](#232-time-reversal-with-spin)`
- line 634: "Compare Section 2.2.1" → `[§2.2.1](#221-noethers-theorem-in-quantum-mechanics)`
- lines 648, 867: "Section 2.4.2" → `[§2.4.2](#242-integer-spin-no-protection)`
Also "Section N.k.m" is not the book's wording; use "§N.k.m".
Verified: grep + anchor list (A-work/links.py).

Ch 2 coverage: THEORY Ex 1 → Exercise 2.4/Example 2.5; Ex 2 → Exercise 2.16; Ex 3 → Exercise 2.17; Ex 4 → Example 2.9/Exercise 2.10; Ex 5 → Exercise 2.8/Example 2.7; Ex 6 → Example 2.20 (+ Exercise 2.23); Ex 7 → Exercise 2.21, with the corrected order |y⟩, |z⟩, |x⟩ (course-errors item fixed, also at line 727). Stone's theorem stated with strong continuity (course-errors item fixed). Numbers re-derived and correct: characters at θ = 0.9, ⟨cos θ⟩ table, 128√2/243, grid ⟨p⟩ = 1.995444 (h = 20/401), Ex 2.23 levels, parameter counts 36/21/15, 1/6/15/28. QM-book section references checked against its headings (§2.1.2, §3.3.1, §3.3.2, §3.4.2, §4.2.1, §5.1.2, §7.4.2, §8.4.3, §9.1.2, §9.1.3, §11.3.1, §11.3.2, §12.2.2): all correct.

## 03-clebsch-gordan.md

### A-9  [cross-reference] [severity: typo] [confidence: high]
File: 03-clebsch-gordan.md, several places
Problem: Bare, unlinked in-book references:
- line 7: "and parity (…) of Chapter 2" → `of [Chapter 2](02-time-reversal.md)`
- lines 9, 107: "Sub chapter 3.3" → `[Sub chapter 3.3](#33-tensor-operators-and-the-wignereckart-theorem)` (line 9 means the Zeeman shifts, which are in §3.3.3: better `[§3.3.3](#333-the-projection-theorem-and-the-landé-factor)`; check the anchor slug)
- lines 222, 511: "the swap rule of Sub chapter 3.4" → `[§3.4.1](#341-phases-of-the-coefficients)`
- line 656: "(Section 3.3.3)" → `([§3.3.3](#…))`
- lines 881, 924: "Section 3.2.3" → `[§3.2.3](#323-wigner-3j-symbols)`
Verified: grep (A-work/links.py).

### A-10  [citation/format] [severity: typo] [confidence: high]
File: 03-clebsch-gordan.md, Further reading (lines ~939–940)
Text: `G. Racah, "Theory of complex spectra. II", *Phys. Rev.* 62, 438–462 (1942).` and the Eckart entry
Problem: Not in the book's required form "Initials Surname, *Title*, Publisher/Journal, Year." used by every other chapter (title quoted instead of italic, journal italic, volume/pages, year in parentheses). The PDF merges these lists into one bibliography, where the two entries will look different from all others. Content (Phys. Rev. 62, 438 (1942); Rev. Mod. Phys. 2, 305 (1930)) is correct.
Fix: "G. Racah, *Theory of complex spectra. II*, Physical Review, 1942." and "C. Eckart, *The application of group theory to the quantum dynamics of monatomic systems*, Reviews of Modern Physics, 1930."
Verified: BOOKS.md "Further reading" rule; other chapters' lists.

Ch 3 coverage: THEORY Ex 1 → Exercise 3.4; Ex 2 → Example 3.5; Ex 3 → Exercise 3.25; Ex 4 → Exercise 3.15; Ex 5 → Exercise 3.22; Ex 6 → Exercise 3.23; Ex 7 → Exercise 3.19. All full. course-errors items fixed in the chapter: Edmonds' reduced element identical (§3.4.2, Ex 3.27 proof checked: phase (−1)^{2J+2J′} = +1); "10 of 48 elements are allowed" (correct counts 10/6/6/4, 82 forbidden of 108, verified by hand). Re-derived and correct: Racah prefactors (Examples 3.12, Exercise 3.12), recursion for the top state, j₂ = ½ closed forms (160 and 45 coefficient counts), T₁/T₀ by lowering J₊², Exercise 3.20 (√2/3), Landé values, 28.0087 GHz and 16.2 MHz, Example 3.27 ⟨L_z⟩ = (1 ± 2√2/3)/2, S-N conversions and line strengths 20/3, 4/3, 4/3, 8/3. The S-N convention attributed to the 3rd edition (divide by √(2J+1) of the ket) is correct for that edition. Note the conflict with the Introduction's Edmonds sentence (A-3): the chapter is right.

## 04-golden-rule.md

### A-11  [consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Explain every discrepancy" (line ~718), against 04-golden-rule.md §4.3.2
Text (intro): "the correction `1/(1 − 4V²/(δW))` brings the prediction within `1.2 × 10⁻⁵` of the fit"
Problem: Chapter 4 deliberately renames the band width `B = Nδ` (THEORY.md's `W` is also its Rabi frequency, course-errors.md), and writes the correction `Γ/(1 − 4V²/(δB))`; Chapter 4 also uses `W` for the generalized Rabi frequency (§4.2.3). The Introduction keeps THEORY's `W` and never defines it.
Fix: "the correction `1/(1 − 4V²/(δB))`, with `B = Nδ` the band width, brings …"
Verified: grep of 04-golden-rule.md (B in Examples 4.11, 4.15; W in Rabi's formula line ~366).

### A-12  [cross-reference] [severity: typo] [confidence: high]
File: 04-golden-rule.md, opening (line ~9) and §4.2.1 (line ~223)
Text: "the Born approximation of Chapter 6 is the golden rule for scattering"; "the two-level formula of the first course (§7.4.1 there)"
Problem: "Chapter 6" is a bare in-book reference (known item, not yet fixed). "(§7.4.1 there)" does not follow the sister-book form.
Fix: "[Chapter 6](06-scattering.md#…)" (the Born-approximation section); "the two-level formula of the first course (the quantum mechanics book, §7.4.1)".
Verified: grep.

Ch 4 coverage: THEORY Ex 1 → Example 4.7; Ex 2 → Exercise 4.10; Ex 3 → Example 4.17 (derivation in the topic before it); Ex 4 → Exercise 4.21; Ex 5 → Example 4.21; Ex 6 → Example 4.24 + Exercise 4.23; Ex 7 → Example 4.19. All full. course-errors items fixed (band width B; quadratic regime; residue Z², intercept ln Z² = 0.0144). Re-derived and correct: Example 4.8's closed form 1 − (1 − e^{−at})/(at); Example 4.4 P = 0.464554; Exercise 4.5 16π²b⁶; Example 4.6 term sizes; Weyl count 511818 and 9/(4R); 2-d count 125,264; Σ(z) band-edge term c = 4V²/(δB), Γ′, Z; Exercise 4.16 shift 0.039490 and 1/(1 − Σ′) = 1.00967; Exercises 4.17 (x = 3 ± √5, P = 0.3819 at 525.80) and 4.18 (0.836, 0.325); Einstein A derivation and 2¹⁵/3¹⁰; 5 keV electron v/c = 0.1389, 19.0 a.u.; Exercise 4.24 (81/(64√6), 1.6734e8). QM-book Examples 11.1 and 7.18 referenced correctly.

## 05-geometric-phases.md

### A-13  [numbers/physics] [severity: error] [confidence: high]
File: 05-geometric-phases.md, §5.1.2, after Example 5.4 (line ~185)
Text: "The factor `sin²(ΩT/2)` is the interference of the two boundary terms, of equal magnitude `η` and relative phase `ΩT`. They add at `T = 20` and nearly cancel at `T = 50`"
Problem: At T = 20 the two terms do not add: the table gives 1 − P = 1.9891e-3 against the envelope 6.1307e-3, i.e. sin²(ΩT/2) = 0.32 (ΩT/2 = 10.031 = 3π + 0.606). At T = 5 and T = 200 the factor is also ≈ 0.25. None of the four rows is near constructive interference; only T = 50 is special (sin² = 0.0144, Exercise 5.4).
Fix: "They nearly cancel at `T = 50` (`sin² = 0.014`, Exercise 5.4), which therefore leaks less than the slower turn at `T = 200`; at the other three durations `sin²(ΩT/2)` is between 0.25 and 0.33."
Verified: Ω = √(1 + (π/2T)²); sin²(ΩT/2) = 0.248 (T = 5), 0.324 (T = 20), 0.0144 (T = 50), 0.254 (T = 200); ratios of the table's columns agree.

### A-14  [consistency/numbers] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, roadmap Chapter 5 (line ~333)
Text: "the Aharonov–Anandan construction extracts the latter to `2 × 10⁻⁵`"
Problem: `2 × 10⁻⁵` is THEORY.md's check tolerance. Chapter 5 (Example 5.18) states the agreement as `3 × 10⁻⁶` at every rate (−1.594532 against −1.594535).
Fix: "to `3 × 10⁻⁶`".
Verified: Example 5.18 output and text line ~689.

Ch 5 coverage: THEORY Ex 1 → Exercise 5.9; Ex 2 → Example 5.8 with the derivation in the topic before it; Ex 3 → Exercise 5.14 + Example 5.17 (observability discussed); Ex 4 → Exercise 5.15; Ex 5 → Example 5.5; Ex 6 → Example 5.21; Ex 7 → Examples 5.23–5.24 + Exercise 5.22. All full. course-errors item (−jΩ only mod 2π) handled in Example 5.17. Re-derived and correct: Example 5.4 closed form and Exercise 5.4 (25.0123 = 8π − 0.1204), P_n = 32/(π²(n² − 4)²), ⟨2|∂_L 1⟩ = −4/(3L) and u ≪ 9π²ħ/(8mL), Exercise 5.7 (αt = ∓8V/3), Fresnel first order, Exercise 5.10 ratios, Exercise 5.11, Foucault 271.08° and 11.33°/h, cos θ′ = 0.419314 at ω = 0.1, dynamical phase −(ω₀T/2)cos(θ′ − θ), the two-line proof of β, Exercise 5.17 expansions, box energy −2cos(π/7), h/2e, gap-closing points and Chern jumps.

## 06-scattering.md

### A-15  [numbers] [severity: imprecise] [confidence: high]
File: 06-scattering.md, Exercise 6.3 answer (line ~98)
Text: "`(12/13)` MeV `= 0.9231` MeV on carbon (mass ratio about 12)"
Problem: The proton value in the same answer (0.4997 MeV) uses the real masses, but the carbon value uses the mass ratio 12 exactly. With m(¹²C) = 12 u and m_n = 1.008665 u, E = 12/13.008665 MeV = 0.9225 MeV. The carbon number is not checked by ch06.py (only the n–p value is, line 627).
Fix: "`m_C/(m_n + m_C)` MeV `= 0.9225` MeV on carbon (close to 12/13 = 0.9231)", and add a CHECK.
Verified: 12/(12 + 1.008665) = 0.92246; grep of ch06.py.

No other errors found. Ch 6 coverage: THEORY Ex 1 → Example 6.10; Ex 2 → Exercise 6.10; Ex 3 → Exercise 6.18; Ex 4 → Exercise 6.24; Ex 5 → Exercise 6.21; Ex 6 → Exercise 6.22; Ex 7 → Exercise 6.23. All full. course-errors items handled in the chapter: fixed-gold caveat with 4.90 MeV (line ~349), classical screening angle 2ημ/k = 0.24° (Example 6.11), threshold law restricted to fast-falling potentials (line ~694), Numerov second order at a step (Example 6.16). Re-derived and correct: k = 0.9784 fm⁻¹, a_TF = 10918 fm, η = 22.3, counting rate 95/s (n t = 5.907e22 m⁻²), Exercise 6.11 (2999), 6.12 (29.5 fm, 4.86 fm vs 5.50 fm), Example 6.6 Green's function and T = e^{iδ}sin δ, Q₀(3/2) = ½ ln 5, p-wave threshold limit 0.024574, Levinson δ₀(K₀R = 1.6) = 3.1192, deuteron κ = 0.23161 fm⁻¹ and a = 5.415 fm, n–p 20.4 b (2.77 + 17.65), soft-sphere a/R = 0.2384, 0.6683, 0.9000, hard-sphere δ₁(1) = −0.2146, Example 6.28 black-disk model, ka for 1 MeV neutrons (1.5).

## 07-wkb.md

(A-1 confirmed: Chapter 7, Example 7.21, gives model − measured −1.61 … +0.01 and "five of them to within half a decade"; the Introduction's "to within 1.2 decades" must change.)

### A-16  [physics/numbers] [severity: imprecise] [confidence: high]
File: 07-wkb.md, after Example 7.24 (line ~837)
Text: "The textbook formula looks *better* than the instanton from `a = 3` on, but by a coincidence of errors."
Problem: This repeats THEORY.md's over-general claim (course-errors.md, Ch 7: holds only for the sampled a). "From a = 3 on" reads as "for every deeper barrier", but the chapter's own numbers contradict it: the naive/instanton ratio tends to 0.930 (Example 7.25) while exact/instanton tends to 1 − 71/(72S₀) → 1. At a = 10 (S₀ = 66.7) the naive formula is ≈ 4.8% low (0.93826/0.985) while the instanton is ≈ 1.5% high, so the instanton is better; the crossover lies near a ≈ 6.
Fix: "For `a = 3`, 4 and 5 the textbook formula looks *better* than the instanton, but by a coincidence of errors (Example 7.25 shows it falling behind for deeper barriers)."
Verified: ratios from Examples 7.24–7.25; exact/instanton ≈ 1 − 71/(72S₀) (checked at a = 5: 0.938 vs 0.941).

### A-17  [numbers/language] [severity: imprecise] [confidence: medium]
File: 07-wkb.md, Exercise 7.19 answer (line ~682)
Text: "doubling the field gives `T ≈ e^{−G} = 1.473×10⁻³`, nearly a thousandfold more"
Problem: 1.473e-3 / 2.169e-6 = 679, i.e. about seven hundredfold; "nearly a thousandfold" overstates it.
Fix: "almost seven hundred times more".
Verified: arithmetic; G = 6.5207 recomputed from 2√(2m)W^{3/2}/(3ħeF) (6.521).

No other errors found. Ch 7 coverage: THEORY Ex 1 → Example 7.4; Ex 2 → Exercise 7.10 + Example 7.13; Ex 3 → Examples 7.14–7.15; Ex 4 → Example 7.12 (+ Exercise 7.11); Ex 5 → Example 7.11; Ex 6 → Example 7.22; Ex 7 → Example 7.26. All present. The module-bug item (alpha_decay_log10_half_life, 0.460 decades) is correctly avoided: Example 7.21 values are THEORY's minus 0.46, and the text says "five within half a decade, Po-210 1.6 decades long". The QM-book G = e^{−G} notation difference is stated (line ~634). Re-derived and correct: residual ε = ½ƛƛ″ − ¼ƛ′² and 5/(32|x|³), Exercise 7.3 expansion (1 + 3/(16x²)), Exercise 7.5 (0.30102), neutron bouncer units (0.6016 peV, 5.869 µm, 13.72 µm), Langer integral, Gaussian variational 0.681420 (α³ = 6), Airy-patch density A² = 2πℓ/T½ and 0.21357, U-238 barrier numbers (R = 9.2996 fm, b = 60.7011 fm, V(R) = 27.872 MeV), Exercise 7.23 expansion (−85.187, +2.175), Geiger–Nuttall slope 1.7034, instanton 0.016782 and 0.014024. QM-book Example 6.23 (exponent 97.4, 10⁴ too long) and Example 5.10 (1/3) are cited correctly.

## 08-path-integrals.md

### A-18  [consistency/numbers] [severity: typo] [confidence: low]
File: 08-path-integrals.md, Example 8.19 (line ~768) against 07-wkb.md, Example 7.23 (line ~806)
Text: ch08 "E_0: transfer matrix 0.460339   grid 0.460383"; ch07 "E_0 = 0.460381"
Problem: The same double-well ground energy (a = 3) is quoted as 0.460383 ("grid") in Chapter 8 and 0.460381 in Chapter 7. Both are program output (different grids or extrapolation), so neither is wrong, but a reader comparing the two chapters sees two "grid" values for one number. The splittings agree (0.013546 vs 0.01354598).
Fix: in Example 8.19 say which grid (e.g. "grid (Richardson) 0.460383"), or quote Chapter 7's value; optional.
Verified: both outputs read; not recomputed.

No errors of substance found. Ch 8 coverage: THEORY Ex 1 → Example 8.7; Ex 2 → Examples 8.8/8.21; Ex 3 → Examples 8.11–8.12; Ex 4 → Examples 8.14 and 8.17 (Tr T²⁰⁰ at Δτ = 0.01); Ex 5 → Example 8.16 + Exercise 8.20; Ex 6 → Example 8.23; Ex 7 → Example 8.18. All full. course-errors item (transfer_matrix_spectrum below the grid spacing) is Exercise 8.19, with a correct explanation (aliasing e^{−2π²Δτ/h²} ≈ 9e-4). Re-derived and correct: symmetric BCH terms, Example 8.4 continuum action, Exercise 8.6 (0.58), two-slit fringes 7.854 and 0.005066, Fresnel update rule, S_cl and Van Vleck −1/sin 1, Exercise 8.11 (−0.3831a²), lattice-oscillator matching (cos ω̃ε = 1 − ω²ε²/2, M = m(1 − u²/6)), Hessian eigenvalues and Morse index, Euclidean matching cosh(ω̃Δτ) = 1 + Δτ²/2, 3u⁴/1280, −ln Z/β = ½ + ln(1 − e^{−β})/β, kink a tanh(τ/2), J₀ next term, prepoint factor 1.6066/1.6446/1.64831, bridge variance ε(1 − 1/N). Sister-book references (QM §1.1.2, §1.4.1, §2.3.1, §5.4.1, §7.3.1; computational-physics §1.3.2, §10.1.2, §12.3.2) checked against their headings.

## 09-atomic-structure.md

(A-2 confirmed: §9.4.1, line ~777, correctly lists the Breit correction, +79.9 ppm, among the effects behind the 56 ppm; the Introduction's "recoil, QED and the proton's finite size" omits it.)

### A-19  [numbers] [severity: error] [confidence: high]
File: 09-atomic-structure.md, Exercise 9.14 answer (line ~642)
Text: "Even a strong laboratory field moves the ground state by less than a part in `10¹⁰` of its binding energy."
Problem: The answer has just computed 560 MHz at 10⁸ V/m. Against the 13.6 eV = 3.29 × 10¹⁵ Hz binding energy that is 1.7 × 10⁻⁷, not below 10⁻¹⁰. Only the 10⁶ V/m value (56 kHz, 1.7 × 10⁻¹¹) satisfies the sentence.
Fix: "A strong laboratory field of `10⁶ V/m` moves the ground state by about two parts in `10¹¹` of its binding energy, and even `10⁸ V/m` by less than two parts in `10⁷`."
Verified: 5.5987e4/3.2898e15 = 1.7e-11; 5.5987e8/3.2898e15 = 1.7e-7.

No other errors found. Ch 9 coverage: THEORY Ex 1 → Exercise 9.5; Ex 2 → Exercise 9.6; Ex 3 → Exercise 9.7; Ex 4 → Exercise 9.11; Ex 5 → Examples 9.20–9.21 + Exercises 9.15–9.16; Ex 6 → Examples 9.17–9.19; Ex 7 → Exercise 9.17; Ex 8 → Example 9.26. All full. Both course-errors items are corrected in the chapter: the Stark crossover treated as a three-level problem (√3 eℰa₀ between 2.76e4 and 2.85e5 V/m, Example 9.21, second-order +0.3650 MHz checked by hand) and the Breit term in the 21 cm discussion. Re-derived and correct: Example 9.1 scales (Lamb 1.0406e-4 eV, hyperfine 4.4081e-6 eV), ⟨1/r²⟩ by Hellmann–Feynman, ⟨1/r³⟩ by the radial force, ⟨δr²⟩ = (3/4)(ħ/mc)², Exercise 9.4 (−α⁴mc²/8), Dirac 2p splitting 10.949648 GHz (+0.3644 MHz = (5/256)α⁶mc² to 4e-5), Paschen–Back residues ξ/(2x), Example 9.15 weak/strong limits, m_j = ±½ blocks, Unsöld bound 16/3, α_d = 7.4195e-41 C m²/V, 0.6668 Å³, CG factors √3 and −√6, A(21 cm) = 2.8689e-15 s⁻¹ (11.0 Myr), muonium 4464.2 MHz (+202 ppm), Bethe 1039.3 MHz and 1S 8127 MHz. QM-book Examples 10.17 and 11.18 referenced correctly.

## 10-open-systems.md

(A-4 confirmed: §10.3.1, line ~541, correctly restricts T₂ ≤ 2T₁ to phase-covariant generators; the Introduction's "for any qubit obeying a Lindblad equation" overstates it.)

### A-20  [cross-reference] [severity: typo] [confidence: high]
File: 10-open-systems.md, lines ~7, 21, 35, 93, 152, 193
Text: "partial trace of Chapter 1", "that Chapter 1 introduced", "In the language of Chapter 1", "that Chapter 1 found for ensembles", "the Peres test for entanglement of Chapter 1", "the column completion of Chapter 1"
Problem: Six bare references (listed in proof-known.md as to be linked; still plain text).
Fix: link each, preferably to the section: `[Chapter 1](01-density-operators.md#131-the-partial-trace)` (lines 7, 21), `[§1.1.1](01-density-operators.md#111-from-state-vectors-to-density-operators)` (line 35, the deck of cards), `[§1.2.2](01-density-operators.md#122-one-density-operator-many-ensembles)` (line 93), `[§1.3.2](01-density-operators.md#132-the-schmidt-decomposition)` (line 152, Peres test), `[§1.4.3](01-density-operators.md#143-naimark-dilation-and-information)` (line 193).
Verified: grep; anchors from A-work/links.py.

### A-21  [citation/format] [severity: typo] [confidence: high]
File: 10-open-systems.md, Further reading (lines ~897–904)
Problem: Eight entries use quoted titles, abbreviated journals with volume and pages and the year in parentheses (e.g. `G. Lindblad, "On the generators of quantum dynamical semigroups", *Commun. Math. Phys.* 48, 119–130 (1976).`), unlike the "Initials Surname, *Title*, Journal, Year." form of BOOKS.md and of most chapters (same issue as A-10 in Ch 3). The bibliographic data themselves are correct.
Fix: rewrite in the book's form, e.g. "G. Lindblad, *On the generators of quantum dynamical semigroups*, Communications in Mathematical Physics, 1976."
Verified: BOOKS.md rule; comparison with Ch 1, 2, 4–9.

No errors of physics found. Ch 10 coverage: THEORY Ex 1 → Examples 10.1/10.7; Ex 2 → Examples 10.4–10.5; Ex 3 → Example 10.17 with the phase-covariant restriction (course-errors item fixed); Ex 4 → Example 10.21; Ex 5 → Example 10.18; Ex 6 → Example 10.24; Ex 7 → Example 10.26; Ex 8 → Example 10.13. All full. The σ₋ = |0⟩⟨1| convention is stated (line 9) and used consistently (ground state at r_z = +1, Example 10.2, Exercise 10.17, the Bloch equations relax toward w = −1 with w = ρ₁₁ − ρ₀₀). Re-derived and correct: amplitude-damping Bloch map, Example 10.3 mixing matrix, depolarizing Kraus identity, Choi spectra (2 − p, p; ±), Exercise 10.4 ((1 + 3λ)/2), superoperator row-major formula, RK4 R(−x) table and 2.785294, Exercise 10.7 gauge shift, Pauli generator rates and p_x = −0.0171, |r|² argument and 3.3799, thermal bath eigenvalues, 5 GHz/50 mK numbers (4.7992, 0.00830, 0.00817), optical Bloch equations from the master equation (all signs), Exercise 10.19 (ρ₀₁ = i/3, purity 7/9), Exercise 10.20, parity formula R = (e + c)/(1 + ce), Exercise 10.22 derivation, Zeno expansion +π⁴/(32N²), dephasing-Zeno eigenvalue.

## 11-quantum-information.md

### A-22  [cross-reference] [severity: typo] [confidence: high]
File: 11-quantum-information.md, lines ~29, 112, 178, 303, 375, 448
Text: "the Hadamard gate `H` of §11.1.2", "(§11.4.1)" (twice), "the Bell state `|Φ⁺⟩` of §11.2.2", "as teleportation does in §11.3.1", "superdense coding (§11.3.2)"
Problem: Bare unlinked in-chapter section references (the book's rule requires `[§11.1.2](#1112-the-standard-gates)` etc.).
Fix: link each: `#1112-the-standard-gates`, `#1141-deutschjozsa`, `#1122-bell-states-and-the-ebit`, `#1131-teleportation`, `#1132-superdense-coding` (check the slug of "Deutsch–Jozsa" with the site's anchor rule).
Verified: grep (A-work/links.py).

### A-23  [language/consistency] [severity: typo] [confidence: medium]
File: 01-density-operators.md (lines 201, 498, 548, 612, 757, 840) and 11-quantum-information.md (lines 537, 705, 803, 897, 915)
Text: "This is THEORY.md's first exercise.", "THEORY.md's worked example …", "The THEORY.md exercise: …"
Problem: The book prose names a repository file. The Introduction (lines 137, 628) and Chapter 4 (lines 302, 650, 736, 775) call the same document "the course's theory companion"; a printed book should not refer to a Markdown filename, and the two styles are inconsistent.
Fix: "This is the first exercise of the course's theory companion." (and likewise in the other ten places), as in Chapter 4.
Verified: grep "THEORY.md" over book/*.md.

No errors of physics or numbers found. Ch 11 coverage: THEORY Ex 1 → Exercise 11.4; Ex 2 → Example 11.11 + Exercise 11.9; Ex 3 → Example 11.9 + Exercise 11.6; Ex 4 → Exercise 11.14; Ex 5 → Exercise 11.17; Ex 6 → Exercise 11.19/Example 11.23; Ex 7 → Exercise 11.21 (θ = 0.0625408, course-errors item fixed); Ex 8 → Example 11.30. All full; the k_opt = ⌊π/(4θ)⌋ justification is given (Exercise 11.22, line ~797). Re-derived and correct: Ex 11.3 sign pattern for x = 101, rotation parameters of H/S/T/X, Euler product matrix, T·HTH axis (c, s, c)/√(1 + c²) and the algebraic-integer irrationality proof (4x² + 4x − 7 = 0), counting bound 19.93/29.90/59.79, cloning fidelities and sphere average ½, Example 11.12 copier outputs, D₂ = ½, teleportation coefficients (Ψ⁻ ↔ XZ), Exercise 11.16 F = (2 + λ)/3 = 0.789293, Exercise 11.18 decoding table, random-query probabilities 3/7, 1/7, 1/35, Grover θ = 0.0312551, period 50.2573, M = 3 k_opt = 14 vs 14.51, QFT product phases, r = 3 P(0) = 0.375 and convergents of 5/16, gate counts 60 and 220.

## 12-dirac.md

### A-24  [cross-reference] [severity: imprecise] [confidence: medium]
File: 02-time-reversal.md, opening (line ~7)
Text: "Chapter 12 builds the Dirac equation, whose own parity and time-reversal operators follow the pattern set here."
Problem: Chapter 12 never constructs the Dirac parity or time-reversal operators. It mentions parity only as a label of the Dirac–Coulomb levels (lines ~487, 596) and time reversal only through the 2π spinor sign (line ~487). The forward reference promises content that is not there. (The same sentence also has the bare "Chapter 12" of A-8.)
Fix: "[Chapter 12](12-dirac.md) builds the Dirac equation, whose spinors show the same sign under a 2π rotation that makes `Θ² = −1` here ([§12.2.3](12-dirac.md#1223-spin-helicity-and-total-angular-momentum))." — or add the Dirac P and T operators to Chapter 12.
Verified: grep "parity|time revers" in 12-dirac.md.

### A-25  [language/consistency] [severity: typo] [confidence: medium]
File: 12-dirac.md, Examples 12.9, 12.13, 12.16, 12.17, 12.18, 12.20, 12.22, 12.23, 12.26, 12.29
Text: "This is the theory text's first exercise", "worked example (c) of the theory text", …
Problem: A third name for the same document (see A-23: "THEORY.md" in Ch 1 and 11, "the course's theory companion" in the Introduction and Ch 4). Use one name throughout.
Fix: "the course's theory companion" everywhere.
Verified: grep.

No errors of physics or numbers found. Ch 12 coverage: THEORY Ex 1 → Example 12.9; Ex 2 → Examples 12.3 and 12.6; Ex 3 → Example 12.13; Ex 4 → Example 12.17; Ex 5 → Examples 12.20–12.21; Ex 6 → Example 12.22; Ex 7 → Examples 12.26–12.27; Ex 8 → Example 12.29. All full. course-errors item (dirac_landau_levels drops one real artefact and one exact n = 19 vector) is correctly described in Exercise 12.14 (38 levels, 73%). Re-derived and correct: Ex 12.1 (Schrödinger limit), Ex 12.2 (s = 0.040812, 10.32 keV), KG current and ρ = (E/m)|φ|², Example 12.4 charge −0.410927, KG Coulomb dictionary and ν, KG 2p − 2s = α²Ry/6 = 29.20 GHz (computed exactly: 29.2013 GHz), Ex 12.5 (Zα ≤ ½, 0.292893, 0.250757 at Z = 68), Ex 12.6/12.17 expansions, (γ⁵)² sign counting, U Dirac→Weyl (checked γ⁰, γ^i, γ⁵), Tr of four gammas, [H, Σ_z] and its norm 4|p_⊥| = 2, [H, L_z], (σ·π)² = π² − qσ·B and [π_x, π_y] = iqB with the Fock operators, Landau levels and 320 = 4 × 80 Fock dimension, B_c = 4.414e9 T, 1s Dirac binding 13.6058743 eV, −(5/128)α⁴mc², U⁹¹⁺ 1s (115.159/128.135/132.280 keV) and n = 2 levels (34.215, 29.650 keV), Klein-step matching and currents (R = 0.016133; √6; 0.25 at V₀ = 4; limit 0.928203; Ex 12.21 r = 4.342481, R = 0.391428), Zitterbewegung drift mp/E² and amplitude 1/(3√3), electron scales, critical field 1.3233e18 V/m, a_e terms (1.7576e-6, −1.7723e-6, 0.84%, three-loop 1.48e-8), muon factor 42753.

Also checked: `make theory` (theory_examples.py) prints "theory scorecard: 386 / 386 checks passed", as quoted in the Introduction; NumPy 2.4.6, SciPy 1.17.1, Python 3.11 in the venv, as stated.

## Addendum: Introduction, bare references

### A-26  [cross-reference] [severity: typo] [confidence: medium]
File: 00-introduction.md, many lines outside the (now linked) roadmap: ~101–131 ("Chapter 10 derives why …", "Chapter 11 simulates each", "Chapter 9 computes …", "(Chapter 2)", "(Chapter 5)", "(Chapter 7)", "Chapters 2, 10 and 12 settle each"), 162–172 ("(Chapter 1)" and the "(2) … (12)" list), 207–211, 217–257 (Parts I–IV and the "Four ideas" bullets), 461–488 (reading paths), 576–577, 601–603, 717–728 ("(Chapter 4)", "(Chapter 9)", "(Chapter 7)"), 741–759 (units), 791–793, 810–827 (conventions).
Problem: Plain "Chapter N" references to this book; the book's rule is that every in-book reference is a Markdown link (the PDF turns them into page references). Tables with a bare chapter-number column are fine; running prose is not.
Fix: link at least the first mention of each chapter in each paragraph or bullet, e.g. "[Chapter 10](10-open-systems.md#1031-relaxation-and-dephasing-of-a-qubit) derives …".
Verified: A-work/links.py lists 89 hits in the Introduction (some are sister-book references, e.g. lines 497–501, 522–523, 842, 847, which are fine).
