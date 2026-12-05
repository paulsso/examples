# Proofreader A: quantum-mechanics book (reading order 00 → 12)

## Summary

All 13 files read in full, in order. 30 findings (A-1 … A-30).

| Category | error | imprecise | typo | total |
|---|---|---|---|---|
| 1 physics / maths / code | 2 (A-8, A-22) | 6 (A-3, A-11, A-12, A-19, A-24, A-28) | 0 | 8 |
| 2 numbers | 3 (A-1, A-2, A-21) | 2 (A-13, A-23) | 0 | 5 |
| 3 cross-references | 0 | 7 (A-5, A-6, A-10, A-14, A-15, A-17, A-26) | 0 | 7 |
| 4 consistency | 0 | 3 (A-9, A-27, A-30) | 0 | 3 |
| 5 citations | 0 | 0 | 3 (A-16 low, A-20, A-25) | 3 |
| 6 language / Markdown | 0 | 1 (A-4) | 3 (A-7, A-18, A-29) | 4 |
| total | 5 | 19 | 6 | 30 |

Five most serious:
1. A-22 (Ch 10, Ex 10.25 and §10.4.2): sign error. Moving the hard-sphere wall outward is said to *lower* the energy; it raises it (dE/da = +½u′(a)²), as the section's own derivation and Examples 10.22–10.23 show.
2. A-1 (Intro roadmap): ties Davisson–Germer's 50.9° to the 100 eV wavelength 0.1226 nm; 50.9° belongs to 54 eV (0.1669 nm), and 100 eV gives 34.8°.
3. A-2 (Ch 2 §2.3.2): "τ is about 17 seconds times σ₀² in mm" should be 17 milliseconds (Example 2.18's own 17.28 ns at 1 μm).
4. A-21 (Ch 10, Ex 10.9): garbled answer; 121.568/9 is 13.508 nm with the hydrogen reduced mass, not the infinite-mass 13.500 nm (= 121.502/9).
5. A-8 (Ch 4, Ex 4.12; also A-19, Ch 9 Ex 9.21): restates THEORY.md's flawed reason for the deuteron's lack of excited states (flagged in course-errors.md); the reason is z₀ just above π/2, below 3π/2.

Also notable: A-24 (Ch 11 Ex 11.14 contradicts Ch 10 on which n = 2 levels fine structure splits), A-11 (Ch 5 generalizes "the finite-difference method errs low", contradicting Ch 4 Example 4.20; known item), A-27 (Intro dependency table omits Ch 12 → Ch 9, Ch 11), A-29 (broken Markdown table in Ch 8).

Known items (proof-known.md) checked: unlinked references found in Ch 3, 4, 6, 7, 8, 12 and the Intro body (A-5/6/10/14/15/17/26; Ch 1, 2, 5, 9, 10, 11 are clean); Rayleigh/Jeans attribution correct in Ch 1 (the Intro names no year); Intro roadmap headings are linked but the body is not (A-5); the "smaller on every state" wording is gone but the generalization survives in Ch 5 §5.4.2 (A-11); "Example 1.21 (100 eV)" in Ch 2 matches; all anchors resolve (script); Ch 10 Example 10.20 garbage values still printed (A-23). course-errors.md corrections are respected everywhere except the deuteron reasoning (A-8, A-19); the bob_state division by p is quoted unguarded (A-28).

Scripts: A-work/anchors.py (link/anchor audit), A-work/unlinked.py (unlinked references); program outputs in A-work/outNN.txt.

## 00-introduction.md

Read in full. Checked numerically (all OK): electron-in-1-nm-box E1 = 0.376 eV;
packet doubling 29.9 fs and ~1 Myr for 1 ug / 1 um; box Δx Δp = 0.568ħ; ⌈2z0/π⌉ = 6;
oscillator grid shift h²(2n²+2n+1)/32 (first-order −(h²/24)⟨p⁴⟩); step |t|² = 1.3726,
T = 0.9706; Rabi 80 % at 1.118Ω; Larmor ratio 658.21; MRI 127.7 MHz at 3 T, ESR 9.8 GHz
at 0.35 T; cone angles 45° and 17.55°; reduced-mass shift 7.4 meV; Hα air/vacuum ratio;
1s/2p error ratio 48; helium chain; work-function threshold 543.8 nm; fd_hamiltonian
excerpt matches qm.py; CHECK_CLOSE tolerance description matches book_check.py;
NumPy 2.4 / SciPy 1.17 / Python 3.11 match the venv.

Candidates noted while reading the Intro, resolved after the chapters: the Davisson–Germer sentence is A-1; the WKB prefactor sentence is A-12; the "kets from Chapter 7" vs "Dirac notation informally from Chapter 3" wording is consistent (Ch 3 uses ⟨f|g⟩ informally, Ch 7 formalizes) — no finding. Further Intro findings: A-5, A-27, A-30.

### A-1  [numbers/physics] [severity: error] [confidence: high]
File: 00-introduction.md, "A roadmap", Chapter 1 paragraph (line ~265)
Text: "de Broglie's matter waves give a 100 eV electron the wavelength 0.1226 nm, which is why Davisson and Germer saw electrons diffract from nickel at 50.9°, against the 50° they measured."
Problem: The 50.9° prediction is for 54 eV electrons (λ = 0.1669 nm, d = 0.215 nm), as Example 1.19 states. A 100 eV electron (λ = 0.1226 nm) gives sin θ = 0.570, θ = 34.8°. The sentence ties the 50.9° to the 100 eV wavelength.
Fix: "de Broglie's matter waves give a 100 eV electron the wavelength 0.1226 nm, and a 54 eV electron 0.1669 nm, which is why Davisson and Germer saw electrons diffract from nickel at a predicted 50.9°, against the 50° they measured."
Verified: Ch 1 Example 1.19 output (54 eV, 50.9°); asin(0.1226/0.215) = 34.8°.

## 01-planck-and-photons.md

Read in full. Recomputed by hand/script (all agree): mode count shell 3e-5; Ex 1.2 energy 0.44 J/m³ and ratio 72,000; Ex 1.5 x = 0.1877, 10.66 GHz; X = 2.6908; Ex 1.7 339.3 THz / 883 nm; Ex 1.9 5.60; 61 min; thresholds 543.8 / 413 / 275.5 nm; microwave photon rate 4.928e26; sail 0.908 mN; neutron 0.1798 nm; 20.75 keV vs 20.44 keV; Davisson–Germer 50.9°, 32.54 eV, 45.0° at 65 eV; 7.43 keV; v_g = 0.5482c, v_p = 1.8241c; He 1367 m/s 0.0729 nm; C60 2.52 pm; Tonomura 50 keV λ, v, 124 km; thermal wavelengths 4.30 nm / 0.0190 nm; Ex 1.26 N = 37; Ex 1.27 1.06e-5. Citations in Further reading all correct. Rayleigh/Jeans attribution correct (known item). No findings in this chapter beyond A-1 (which it confirms).

## 02-schrodinger-equation.md

### A-2  [numbers] [severity: error] [confidence: high]
File: 02-schrodinger-equation.md, §2.3.2 "The Spreading Time" (line ~647)
Text: "For an electron `ħ/m ≈ 1.16 × 10⁻⁴ m²/s`, so `τ` is about 17 seconds times the square of `σ₀` in millimetres."
Problem: τ = 2σ₀²/(ħ/m) = 2 × (10⁻³ m)²/(1.158 × 10⁻⁴ m²/s) = 0.0173 s for σ₀ = 1 mm, i.e. 17 milliseconds, not 17 seconds. The chapter's own Example 2.18 gives 17.276 ns for σ₀ = 1 μm, which scales (×10⁶) to 17.3 ms at 1 mm.
Fix: "so `τ` is about 17 milliseconds times the square of `σ₀` in millimetres" (or "about 17 ns times the square of σ₀ in micrometres", which matches Example 2.18 directly).
Verified: computed ħ/m = 1.1577e-4 m²/s and τ(1 mm) = 0.01728 s; consistent with Example 2.18's 17.2760 ns at 1 μm.

### A-3  [physics/consistency] [severity: imprecise] [confidence: medium]
File: 02-schrodinger-equation.md, §2.1.1 "Normalizable States" (line ~79)
Text: "physical states are also continuous, with continuous slopes except at infinite steps of the potential."
Problem: The slope is also discontinuous at a delta-function potential, which Chapter 4 treats (delta well, `E = −mα²/(2ħ²)`, whose bound state `e^{−κ|x|}` has a kink). As written the rule contradicts Chapter 4.
Fix: "with continuous slopes except where the potential is infinite (an infinite wall or a delta function, [Chapter 4](04-square-wells.md))."
Verified: read Intro roadmap and Ch 4 delta-well section (slope jump −2mα/ħ² ψ(0)).

### A-4  [language/clarity] [severity: imprecise] [confidence: high]
File: 02-schrodinger-equation.md, Example 2.3 (line ~81)
Text: "The program integrates three candidate densities, `e^{−2|x|}`, `1/(1 + x²)` and `1/√(1 + x²)`"
Problem: The output table's columns are labelled with the wave functions (`exp(-|x|)`, `(1+x^2)^(-1/2)`, `(1+x^2)^(-1/4)`), not the densities named in the sentence, and the next paragraph again speaks of the wave function `(1 + x²)^{−1/2}/√π`. The reader sees two different sets of functions for the same three columns.
Fix: "The program integrates `|ψ|²` for three candidate wave functions, `e^{−|x|}`, `(1 + x²)^{−1/2}` and `(1 + x²)^{−1/4}` (the column headings), whose densities are `e^{−2|x|}`, `1/(1 + x²)` and `1/√(1 + x²)`, over `[−L, L]`:"
Verified: read the quoted block and the following paragraph.

Other checks in Ch 2 (all agree): Ex 2.5 x12 and 4/(3π); Ex 2.13 c_n = 8√15/(nπ)³ and ⟨H⟩ = 5; Ex 2.13–2.15 Bohr frequencies and x12 integral; closed-form packet and s_t; σ̇/σ = t/(4σ₀⁴+t²); Ex 2.18 times (0.1728 fs, 17.276 ns, 2.267 μs; mass ratio 1.31e6); Ex 2.19/2.20 (29.9 fs, 1.04 Myr; σ₀ = 7.608 μm, 10.760 μm); Ex 2.12 heat-equation norm; Ex 2.24 0.159 beyond x = 100; Ex 2.25 shortfall 0.189 %; Ex 2.26 0.67 % + 0.125 %; Ex 2.25 (exercise) h < 0.0355; Nyquist 64.34 and alias −58.68; neutron 0.1809 nm, 2187 m/s. Known item "Example 1.21 (100 eV)" still matches Ch 1. Real-packet current statement (known DOCUMENTATION error) is worded correctly here. Sister-book refs §11.2, §11.2.1, §12.3.1 exist. Citations OK.

Link audit (script A-work/anchors.py, all files): every Markdown link resolves to an existing file and heading anchor, and every "§N.k" / "Chapter N" link text matches its target's number. Unlinked references (script A-work/unlinked.py) are reported per file below.

### A-5  [cross-reference] [severity: imprecise] [confidence: high]
File: 00-introduction.md, throughout (lines 94–826)
Text: e.g. "Chapter 10 derives both, and Chapter 11 gets within a few percent" (l. 94–95); "bound states in wells (Chapter 4), tunnelling through barriers (Chapter 6)" (l. 100–101); the "Four more ideas" list (l. 228–244); "Why every number is checked" (l. 690–720); Units list (l. 738–751); "Chapter 7 explains why that matters" (l. 826)
Problem: The book's rule is that every reference to this book is a link. Only the roadmap's bold headings were linkified; about 70 "Chapter N" references in the Introduction's running prose are plain text (lines 94, 95, 100–102, 111–119, 125, 188–193, 199–242, 436–508, 563–586, 690–720, 738–751, 775, 800, 826). (Line 655 is a quoted output line and line 840 cites the sister book; both are correct as plain text.)
Fix: Link each "Chapter N" (at least its first occurrence per paragraph) as `[Chapter N](NN-slug.md)`; extend linkify_roadmap.py to the whole file.
Verified: A-work/unlinked.py lists each line.

## 03-uncertainty.md

### A-6  [cross-reference] [severity: imprecise] [confidence: high]
File: 03-uncertainty.md, lines 25, 37, 39, 130, 255, 294, 324, 744
Text: "Section 3.1.2 shows that `⟨A⟩` is the average of many measurements." (l. 37); "the Schrödinger equation of Chapter 2" (l. 25); "the Gaussian packet of Chapter 2" (l. 39, twice); "Chapter 2's real packets" (l. 130); "by Chapter 1" (l. 255); "the Hamiltonian of Chapter 2" (l. 294); "Chapters 4 and 5" (l. 324); "the Chapter 2 packet" (l. 744)
Problem: Unlinked references to this book; "Section 3.1.2" in particular is the bare form the brief names.
Fix: "[§3.1.2](#312-the-measurement-postulate) shows…"; link the Chapter references, e.g. "[Chapter 2](02-schrodinger-equation.md)", "[§2.3](02-schrodinger-equation.md#23-the-free-gaussian-wave-packet)" for the packet, "[Chapter 4](04-square-wells.md) and [Chapter 5](05-harmonic-oscillator.md)".
Verified: A-work/unlinked.py; anchors checked.

### A-7  [language/convention] [severity: typo] [confidence: medium]
File: 03-uncertainty.md, lines 27, 56, 122, 199, 364, 387, 435, 482, 506, 572(ok, other file), 583, 738, 758, 831(other file), 869, 951, 1042
Text: "[§3.2.1](03-uncertainty.md#321-the-momentum-operator)" and similar
Problem: References within the chapter carry the chapter's own file name; the convention (BOOKS.md / brief) writes in-chapter links as `[§3.2.1](#321-…)`. The links work, so this is cosmetic; other chapters use the short form.
Fix: Drop the "03-uncertainty.md" prefix from in-chapter links.
Verified: grep of "](03-uncertainty.md#" in the file.

Other checks in Ch 3 (all agree): c_n and |c_n|² = 960/(n⁶π⁶); ⟨H²⟩ partial sums 30 − 120/(π²N); Ex 3.6 heavy-tail claims (n ≥ 9 carries 1.50 of the variance 5 = 30 %, probability 2.9e-6); Ex 3.6 ΔH = 3π²/4; Ex 3.8 integrals (−i/60); box Δx 0.18076 L, 37 % narrower; φ₁(p) and 4/π³; p⁻⁴ tail slope 4π; [X,T_fd] = iP, [X,P] = (iħ/2)(S+S†); ‖[X,P]‖_F = √99; Ex 3.17 factor 0.999375; Robertson/Schrödinger covariance ħ²t/(4mσ₀²); sech Δx = π/√12, Δp = 1/√3; Exercise 3.21 1/√2; aliasing sum (h/2)²/sin²(ph/2) and π⁴/16; (π²/3)(4 ln 2 − 1) = 5.8316; 0.295h × 0.568 = 0.168h; Richardson 0.56786211; microscope 4π; Gabor numbers; Exercise 3.33 0.0212. Citations correct.

## 04-square-wells.md

### A-8  [physics/course-errors] [severity: error] [confidence: high]
File: 04-square-wells.md, Exercise 4.12 answer (line ~403)
Text: "A weak three-dimensional attraction need not bind, which is why the barely bound deuteron has no excited states."
Problem: This restates THEORY.md's original reasoning, which course-errors.md flags as wrong. That a weak 3D well need not bind does not explain the absence of excited states. The reason is the threshold count: an s state needs z₀ > π/2, a second s state z₀ > 3π/2, and the deuteron's well is only just past the first threshold. (The chapter's own §4.2.2 text at line ~363, "bound so weakly that it has no excited state", is fine.)
Fix: "A weak three-dimensional attraction need not bind at all. A second s state would need the next odd branch, `z₀ > 3π/2`; the deuteron's well is only just past the first threshold `π/2`, which is why it has no excited states."
Verified: branch argument of §4.2.2 (odd branches start at π/2, 3π/2, …); course-errors.md (Intro) item.

### A-9  [consistency/exercise] [severity: imprecise] [confidence: high]
File: 04-square-wells.md, Exercise 4.9 (line ~295)
Text: "Derive `P(|x| > a)` for an odd state, and evaluate it for level 2 of the standard well (even, `E = −23.32709173`)."
Problem: The exercise asks for the odd-state formula but then evaluates an even level with the even formulas from the text, so the derived formula is never used. Level 1 or 3 (odd) would exercise it: P = 0.01427 (level 1) or 0.07016 (level 3).
Fix: "…and evaluate it for level 3 of the standard well (odd, `E = −16.75681466`)", with the answer "Level 3: `k = 5.52145`, `κ = 5.78910`, the odd formulas give `0.07016`." (The program's check would need the same change.) Alternatively keep level 2 and drop "for an odd state".
Verified: recomputed with qm.finite_well_energies: P(|x|>a) = 0.00343, 0.01427, 0.03461, 0.07016, 0.14117, 0.54204 for levels 0–5.

### A-10  [cross-reference] [severity: imprecise] [confidence: high]
File: 04-square-wells.md, lines 7, 60, 208, 264, 275, 447, 613, 648, 669, 745, 762, 764, 767, 824, 934
Text: "Sub chapter 4.1 solves the infinite well…" (l. 7, also "Sub chapter 4.2/4.3/4.4"); "(Sub chapter 4.4 explains the matrix)" (l. 60); "from root finding (Section 4.2.3)" (l. 208); "the grid Hamiltonian of Sub chapter 4.4" (l. 264); "an effect Section 4.4.3 measures" (l. 275); "the grid calculations of Sub chapter 4.4" (l. 447); "it previews Sub chapter 4.4" (l. 613); "(Section 4.4.3)" (l. 648, 762, 767, 824); "Section 4.4.2" (l. 669, 745, 764); "the walls of Sub chapter 4.1" (l. 934)
Problem: Unlinked in-book references ("Section N.k" is the form the brief names). Targets are correct in content.
Fix: link each, e.g. "[§4.4.3](#443-the-box-around-the-well)", "[§4.4.2](#442-convergence-and-the-edge-of-a-step)", "[§4.2.3](#423-root-finding-and-the-spectrum)", "[§4.4](#44-finite-differences-for-bound-states)", "[§4.1](#41-the-infinite-square-well)".
Verified: A-work/unlinked.py and grep "Sub chapter"; read each target section.

Other checks in Ch 4 (all agree): uncertainty floor 3.8258 and ratio (0.5679/0.5)²; ħ²/m = 0.0762 eV nm²; Ex 4.5 wavelengths and L = 6.61 nm; Ex 4.4–4.5 exercises; Ex 4.6 k, κ; outside probabilities (script); 9.7536 eV; z₀ = 8.1004; Ex 4.11 V₀ = E₁; effective-width table and 21 %/29 %; Ex 4.14 −126.9072 vs −126.9074; delta well κ, z₀ = √(αa), 2/3 coefficient, Ex 4.16 0.98687/0.98667; Ex 4.17 ħ/√2; Ex 4.18 −6.5617 eV; lattice delta r² + 2αhr − 1 = 0, E(h) and series; Ex 4.19 r; free-box error π⁴h²/24; kinetic −(h²/6)[…] and edge (h²/3)V₀κψ(a)² terms (trapezoid Euler–Maclaurin sign checked); naive Richardson 5.762e-3 / 2.653e-4; wall-shift identity re-derived (sign and factor 2κ); Ex 4.24 d = 0.850, L = 3.70; Ex 4.26 d = 8.19, L = 18.4. Citations (Richardson 1911, Brent 1973) correct.

## 05-harmonic-oscillator.md

### A-11  [consistency/numerics] [severity: imprecise] [confidence: high]
File: 05-harmonic-oscillator.md, §5.4.2 opening and "Levels Below the Truth" (lines ~874 and ~880)
Text: "A method whose levels are guaranteed to lie above the true ones is called *variational*. The finite-difference method is not; it errs low." … "The grid levels lie below because the grid's operator is smaller, not because of any principle."
Problem: Stated as a property of "the finite-difference method" in general. That holds for the oscillator (a smooth potential sampled at the points), but Chapter 4, Example 4.20, shows finite-well grid levels 0–2 lying *above* the exact ones, because the trapezoid-sampled step raises the potential energy. This is the known item "smaller on every state … check it is not generalized"; the generalization is here (the "smaller on every state" wording itself no longer appears).
Fix: "The finite-difference method is not; for the oscillator it errs low." and "For a smooth potential like this one the grid levels lie below because the grid's kinetic operator is smaller; at a step in the potential the sampling error can push them above ([§4.4.1](04-square-wells.md#441-the-grid-hamiltonian-in-a-box), Example 4.20)."
Verified: Ch 4 Example 4.20 table (levels 0–2 FD − root > 0); Ch 5 Examples 5.23–5.27 (all below for the oscillator).

Other checks in Ch 5 (all agree): Lennard-Jones V″ = 72ε/r_m², V‴ = −1512ε/r_m³; ion x₀ = 15.9 nm, 48 μK; 1 g x₀ = 1.30e-16 m, n = 2.98e27; pendulum 3.1316 rad/s, 2.0064 s; x₀ = 8.729 nm; a†a algebra; ψ₂ normalization; H_n(0); 171! > 1.8e308; Ex 5.8 0.11161; ⟨n|x⁴|n⟩ = 3(2n²+2n+1)/4; Ex 5.10; truncation diag and (N−1)/2; Γ(9/2) and √π e^{−1/4}; Poisson P(3) = P(4) = 0.195367; overlaps e^{−16}, e^{−0.25}; coherent orbit (clockwise) and ⟨p⟩ sign; Ex 5.20 Δx; squeezed Δx²(t), −6.11 dB, 1.081658; Ex 5.18 ω_eff = 0.998437, −2.828393; Ex 5.17 2.380039; FD expansion and −h²(2n²+2n+1)/32; Ex 5.21 0.7 %; Richardson gain ~1600×; Ex 5.22 h = 0.0123, 1621 points, h = 0.04; Ex 5.23 −1/6; Ex 5.24 n ≈ 64. Citations correct (Dirac 1958, Ehrenfest 1927, Glauber 1963, Golub–Welsch 1969, Numerov 1924).

## 06-tunneling.md

### A-12  [physics/consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md, roadmap Chapter 6 paragraph (line ~333)
Text: "The WKB estimate `e^{−2∫κ dx}` gets the exponent right but misses a prefactor that tends to 4 for a thick rectangular barrier."
Problem: For a thick rectangular barrier the missing prefactor tends to `16E(V₀ − E)/V₀²` (Ch 6, "The Thick-Barrier Limit" and the summary table). It equals 4 only at `E = V₀/2`, the case of Example 6.21; at `E = 0.2V₀` (Example 6.14) it is 2.56.
Fix: "…but misses a prefactor `16E(V₀ − E)/V₀²`, which tends to 4 for a thick rectangular barrier at half its height."
Verified: Ch 6 Examples 6.14 (prefactor 2.56) and 6.21 (ratio → 4 at E = V₀/2).

### A-13  [numbers] [severity: imprecise] [confidence: high]
File: 06-tunneling.md, after Example 6.23 (line ~772)
Text: "The difference, a factor `e^{57} ≈ 10²⁴` in the tunnelling probability"
Problem: e^{57.23} = 7.1 × 10²⁴ (Exercise 6.17's own value), i.e. 10^{24.85}, closer to 10²⁵ than to 10²⁴.
Fix: "a factor `e^{57} ≈ 7 × 10²⁴`"
Verified: ΔG = 97.383 − 40.157 = 57.226; exp(57.226) = 7.1e24.

### A-14  [cross-reference] [severity: imprecise] [confidence: high]
File: 06-tunneling.md, lines 25, 164, 172, 224, 303, 323, 389, 431 (twice), 435, 491, 517
Text: "the bound-state energies of Chapter 4" (l. 25); "Section 6.3.1 computes the quantum version" (l. 164); "Bound states (Chapters 4 and 5)" (l. 172); "Section 6.1.2 showed that the probabilities are" (l. 224); "(Section 6.1.2)" (l. 303, 389); "the uncertainty principle of Chapter 3" (l. 323); "(Section 6.2.2) … the two-prism effect of Section 6.1.2" (l. 431); "(Section 6.4.1)" (l. 435); "(Section 6.3.2)" (l. 491); "the derivation of Section 6.3.1" (l. 517)
Problem: Unlinked in-book references. All point at the right content.
Fix: "[§6.1.2](#612-the-continuity-equation-and-r--t--1)", "[§6.2.2](#622-below-the-step-total-reflection-and-penetration)", "[§6.3.1](#631-tunnelling-below-the-top)", "[§6.3.2](#632-above-the-top-transmission-resonances)", "[§6.4.1](#641-transfer-matrices-for-any-staircase)", "[Chapter 3](03-uncertainty.md#332-robertsons-inequality)", "[Chapter 4](04-square-wells.md)", "[Chapter 5](05-harmonic-oscillator.md)". (Check the §6.1.2 slug, which contains "+" and "=".)
Verified: A-work/unlinked.py; content of each target read.

Other checks in Ch 6 (all agree): proton k = 219.5 /nm, 28.62 pm; σ > 100 ≈ 16 wavelengths; current of a+b exponentials 2κ Im(ab*) = −0.2877; optical-potential dj/dx; step r, t, R, T table and (V₀/4E)²; E = 1.8V₀ for 4 %; Ex 6.6 0.6708/0.8812; r = −0.8 − 0.6i; penetration numbers 0.1952 nm, 0.2707, 7.1e-5; hard-wall |ψ(0)|; barrier derivation (products of brackets, 1/T, energy form) re-derived; Ex 6.13 ratio 166; thick-barrier 24 %; STM 3.81 eV Å², 1.0868 Å⁻¹, 8.790, 2.965; E→V₀ limit 2/3 and 1/3; proton 1.83e-95; resonances and well version (T = 0.935468 at E = 0.1); sech² Landau–Lifshitz form, WKB exponent and π(1 − √ε) integral, exp(πα/(4√(2V₀))); Gamow b, R, V(R) ≈ 35 MeV, measured lives, ratio 23, prefactor 1.5, G → 2πη; double barrier Fabry–Pérot, Γ estimate, 23 round trips, 4T₁T₂/(T₁+T₂)² = 0.7026, e^{−κ} = 0.2926. Sister-book §11.3 (inverted pendulum) and §12.4 exist with that content. Citations correct.

## 07-two-level-systems.md

### A-15  [cross-reference] [severity: imprecise] [confidence: high]
File: 07-two-level-systems.md, lines 13, 81, 89, 105, 250, 366, 413, 455, 467, 497, 637, 649, 682, 792, 878
Text: "Section 7.1.1 defines kets… Section 7.1.2 introduces…" (l. 13); "the projector of Section 7.2.2" (l. 81); "(Section 7.1.2 shows why)" (l. 89); "Section 7.4.3 returns to this distinction" (l. 105); "Section 7.2.1 proves… Section 7.2.2 states… the time-evolution operator of Sub chapter 7.3" (l. 250); "Section 7.4.3 returns to the freedom" (l. 366); "the `n̂·σ` of Section 7.4.1" (l. 413); "Section 7.3.1 shows… Section 7.3.2 looks…" (l. 455); "The change-of-basis matrix `S` of Section 7.1.2" (l. 467); "in the sense of Section 7.2.2" (l. 497, 682); "Section 7.4.1 … Section 7.4.2 … Section 7.4.3" (l. 637); "the propagator of Sub chapter 7.3" (l. 649); "(Section 7.3.2)" (l. 792); "as the Born rule did in Section 7.1.1" (l. 878)
Problem: About 22 bare "Section 7.x.y" references, the form the brief names; every target is correct in content.
Fix: Link each, e.g. "[§7.2.2](#722-the-spectral-theorem-and-functions-of-operators)", "[§7.1.2](#712-completeness-and-change-of-basis)", "[§7.4.3](#743-eigenvectors-have-no-phase)", "[§7.3](#73-time-evolution-and-unitary-operators)".
Verified: A-work/unlinked.py; each target section read.

### A-16  [citation] [severity: typo] [confidence: low]
File: 07-two-level-systems.md, Further reading (line ~960)
Text: "P. A. M. Dirac, *A new notation for quantum mechanics*, Mathematical Proceedings of the Cambridge Philosophical Society, 1939."
Problem: In 1939 the journal was titled *Proceedings of the Cambridge Philosophical Society*; "Mathematical Proceedings" is its name from 1975. Publisher databases list old papers under the current name, so either form is defensible.
Fix (optional): "Proceedings of the Cambridge Philosophical Society, 1939."
Verified: from memory of the journal's history; not checked online.

Other checks in Ch 7 (all agree): Ex 7.1 overlaps and (1+i)/√3; Ex 7.2 3/(2√5); Ex 7.3 |+i⟩ probabilities; ±53.13°; Ex 7.5 φ(1) = 0.328606; S σ_z S† = σ_x, Sσ_yS† = −σ_y (Hadamard as π rotation about (x+z)/√2); σ_xσ_z = −iσ_y; e^{0.8iσ_x}; √NOT; cosh/sinh 1; det U phase −0.5527; e^{−0.6}; Bohr period 4.458986, 15 frequencies; Euler growth 1110.5 and 1.771e5; CN phase lag (EΔt)³/12; rotating-frame equations and RWA Hamiltonian re-derived; Bloch–Siegert (Ω/4ω)²; U(t) closed form and Rabi formula; W = 1.118, π/W = 2.8099; FWHM 2Ω; π/√2; 0.5 μs; π/2 pulse; 2π pulse −1; avoided-crossing algebra, mixing angle and weights (135°, 163.30°); gap excess 0.017984; Ex 7.24 1.0698 = 2 sin(1.25) × 0.5637; gauge fix of (0, 0.6, 0.8i). Sister-book refs §2.4.1 (Jacobi), §12.1.2, §12.2.1, Chapter 4 (normal modes) exist. RWA coupling convention (ħΩ cos ωt, off-diagonal ħΩ/2) is stated correctly, per course-errors.

## 08-spin.md

### A-17  [cross-reference] [severity: imprecise] [confidence: high]
File: 08-spin.md, lines 31, 49, 71, 83, 129, 266, 298, 320, 399, 419, 480, 499, 603, 607, 689, 763, 791, 795, 865
Text: "(Sub chapter 8.4 explains both)" (l. 31); "precess about the field (Section 8.4.1)" (l. 49); "(Section 8.2.1)" (l. 71); "Section 8.2.1 shows that `S_x`, `S_y` and `S_z` cannot all be sharp" (l. 83); "(Section 8.3.1)" (l. 129); "for the reason Sub chapter 8.4 shows" (l. 266); "Sub chapter 8.3 watches this incompatibility" (l. 298); "Section 8.4.1 uses the picture" (l. 320); "Section 8.4.2 shows that this operator rotates" (l. 399); "Sub chapter 8.4 shows that this is a physical fact" (l. 419); "(Section 8.3.2)" (l. 480, 499); "the oven of Section 8.1.1" (l. 603); "by Section 8.2.1" (l. 607); "In the language of Section 8.2.1" (l. 689); "of the kind Section 8.2.1 diagonalized" (l. 763); "By Section 8.2.2" (l. 791); "the commutators of Section 8.2.1" (l. 795); "Section 8.4.1 showed this" (l. 865)
Problem: Known item (proof-known.md) confirmed: all in-chapter references are plain text. Every target is correct in content (checked each).
Fix: Link each, e.g. "[§8.4.1](#841-larmor-precession)", "[§8.2.1](#821-products-commutators-and-anticommutators)", "[§8.2.2](#822-vectors-dotted-into-σ)" (check the slug of the heading with σ), "[§8.3.2](#832-measuring-along-an-arbitrary-axis)", "[§8.4](#84-spin-in-a-magnetic-field)".
Verified: A-work/unlinked.py plus grep "Sub chapter"; headings listed with grep.

### A-18  [language] [severity: typo] [confidence: medium]
File: 08-spin.md
- l. ~818: "sweeps down to latitude `z = cos 2α` and back" → "sweeps down to height `z = cos 2α` and back" (the chapter defines latitude as an angle, §8.3.1; here `z` is the Cartesian component).
- l. ~882–899: the book is turned "90° about the `x` axis, then 90° about `y`", but the first product printed, `R_x(90°) R_y(90°)`, applies `y` first; Example 8.25 then calls that "the first order". Suggest "Turn it 90° about the `y` axis, then 90° about `x`; …" so that the first product matches the first physical order (no physics changes).

Other checks in Ch 8 (all agree): Ex 8.1 a = 5.18e4 m/s², deflection 0.127 mm, 5284 g; Ex 8.1 exercise 3937 T/m, 1.016 mm; binomial noise 0.0013; cone angles 54.7356°, 45°, 39.2315°; ΔS_z = 0.48ħ; |+y⟩ construction; n̂·σ eigenvector; Ex 8.6 axis numbers; Ex 8.9 1 ± √3; Ex 8.10 product matrix; quaternion signs IJK = −1; Ex 8.9 eigenvalues; Bloch-vector formulas; θ = 106.26°; Ex 8.14 36.8699°; cos²(0.55) = 0.726798; Ex 8.16 z-scores and 23 %; Ex 8.17 purities; Ex 8.17 (exercise) √0.58, 0.85; N-filter chain values and 3e-4; sin²Θ/4; Zeeman 115.9019 μeV, 1.3450 K, tanh = 0.002242; Larmor direction (ω₀ = −γB); d⟨S⟩/dt = γ⟨S⟩×B derivation; tilted-field Example 8.23 (Ω = ω/2, Δ = ω, 0.2); MRI polarization 1.0217e-5, 6.7e22 protons/cm³; R_xR_y and R_yR_x products and axes; neutron γ/2π, v = 2197.8 m/s, BL = 15.072 mT cm; 3.4288 μs; Earth-field 1.4012 MHz / 2128.9 Hz; ratio 658.211. SIGMA_0 exists in qm.py. Citations correct.

## 09-angular-momentum.md

### A-19  [physics/course-errors] [severity: imprecise] [confidence: medium]
File: 09-angular-momentum.md, Exercise 9.21 answer (line ~732)
Text: "In three dimensions a weak attraction need not bind; the deuteron barely binds and has no excited states."
Problem: Same juxtaposition as A-8 (THEORY.md's flawed "which is why"), softened to two sentences, but the reader is still invited to read the first fact as the reason for the second. The reason is that the deuteron's z₀ is just above π/2 while a second s state needs z₀ > 3π/2.
Fix: "In three dimensions a weak attraction need not bind. The deuteron's well is only just past `z₀ = π/2`; a second s state would need `z₀ > 3π/2`, so it has no excited states."
Verified: as A-8.

### A-20  [citation/consistency] [severity: typo] [confidence: high]
File: 09-angular-momentum.md, Further reading (line ~1029) vs 05-harmonic-oscillator.md (line ~974)
Text: Ch 9 "*Calculation of Gauss quadrature rules*"; Ch 5 "*Calculation of Gauss Quadrature Rules*"
Problem: The same work is listed with different capitalization; the merged bibliography will show two entries or an arbitrary one.
Fix: Use one form in both (the original title is "Calculation of Gauss Quadrature Rules").
Verified: grep of both files.

No unlinked references in Ch 9. Other checks (all agree): Example 9.1 matrix; [L_x, L_y] expansion; [L², L_z] cancellation; Ex 9.2 vector-operator rotation; degree-3 spectrum 7+3; [J_z, J±]; Ex 9.4 L₊z and L₋(x+iy) = −2z, √2; J∓J± identity and ladder norms; Ex 9.5 j = 5/4 norms 5/2, 3, 3/2, −2; Ex 9.6/9.7 numbers; U J_z U† = J_x (checked for spin ½ by hand); Ex 9.6 (exercise) (1/2, 1/√2, 1/2); Tr J_z² = 10; differential L± and Example 9.10 (L₋L₋f = −e^{−3iφ/2}/sin^{3/2}θ, norm 0, non-normalizable) re-derived; Ex 9.10 √(3/8π) = 0.345494; Ex 9.11; Y_1^0(0.7, 1.9); argument-order trap values; Unsöld 7/(4π); x/r, y/r in Y_1^{±1}; Gauss–Legendre counts (5 points, 9 azimuthal points, consistent with the course-errors correction "5 × 9 is the minimum"); Example 9.15 largest error 1.006 is ⟨Y_2^0|Y_4^0⟩ (script); 11 × 21 and 121; Example 9.17 u″; Bessel zeros and shell totals; V_eff minimum, curvature 4; secant slope 0.9784; π²/8; Ex 9.22 h and level shifts; Richardson 1.50000001; cone angles; L_x distributions; precession equations and ΔL_z = 0.866; Robertson table; toy top l = 1.19e31, 2.9e-16 rad; 3282.1 and 999,999.33.

## 10-hydrogen.md

### A-21  [numbers/language] [severity: error] [confidence: high]
File: 10-hydrogen.md, Exercise 10.9 answer (line ~270)
Text: "the `2 → 1` line is at `121.568/9`, without the reduced mass `13.500 nm`, in the extreme ultraviolet."
Problem: Garbled sentence, and the arithmetic does not match: 121.568 nm is hydrogen's Lyman α *with* the proton reduced mass, and 121.568/9 = 13.508 nm, not 13.500 nm. The infinite-mass value the exercise asks for is 121.502/9 = 13.500 nm (qm.hydrogen_line_nm(1, 2, z=3, nuclear_mass=None) = 13.50025 nm).
Fix: "…and the `2 → 1` line is at one ninth of the infinite-mass Lyman α, `121.502/9 = 13.500 nm`, in the extreme ultraviolet."
Verified: computed with qm: Lyα(∞ mass) = 121.50227 nm, Lyα(H) = 121.56845 nm, Li²⁺(∞) = 13.50025 nm.

### A-22  [physics/sign] [severity: error] [confidence: high]
File: 10-hydrogen.md, Exercise 10.25 answer (line ~839), and §10.4.2 text (line ~783)
Text: "A wall at `a` moving outward lowers the energy at the rate `(ħ²/2m)u′(a)²`, the force on the wall, by the Wronskian argument above. Pushing it in from 0 to `a` raises it by …"
Problem: The wall is the hard sphere at radius `a` around the nucleus. Moving it outward (larger `a`) confines the electron more and *raises* the energy, `dE/da = +½u′(a)²`, as the section's own derivation and Example 10.23 show. The answer gives the opposite sign and then, moving the wall from 0 to `a` (which is outward), says the energy rises. The section text "Pushing the wall in from 0 to `a`" has the same direction problem: going from 0 to `a` is outward.
Fix (answer): "Moving the hard sphere's surface outward, from `a` to `a + δ`, raises the energy at the rate `(ħ²/2m)u′(a)²`, the force of the wave on the wall, by the Wronskian argument above. Growing the sphere from radius 0 to `a` raises it by `∫₀^a (ħ²/2m)u′(s)² ds ≈ (ħ²/2m)u′(0)²a` for small `a`, which is `2Z³a/n³` for s states in atomic units." Text (l. ~783): "Growing the hard sphere from radius 0 to `a` raises the level by `ΔE ≈ ½u′(0)²a`."
Verified: re-derived (E − E′)∫uw = −½u(a+δ)w′(a+δ) ⇒ E′ − E = ½u′(a)²δ > 0; Example 10.22–10.23 shifts are positive.

### A-23  [numbers/known item] [severity: imprecise] [confidence: high]
File: 10-hydrogen.md, Example 10.20 and the paragraph after it (lines ~714–720)
Text: "bisection on M:      1s -3.2e+04   2s -3.2e+04   (garbage)" … "Bisection … returns garbage of exactly the permitted size."
Problem: (1) Known item (proof-known.md): the quoted garbage values come from LAPACK bisection and are platform- and LAPACK-build-dependent, yet they sit in a ```text block that must match the output verbatim. (2) The prose says "exactly the permitted size", but −3.2e4 is about a quarter of the bound ε‖M‖ ≈ 1.2e5 printed on the line above: within the permitted size, not equal to it.
Fix: Print only a platform-independent statement, e.g. "bisection on M: 1s and 2s errors > 1 hartree (garbage)", and check it in ch10.py. In the prose: "returns garbage within the size the bound permits."
Verified: compared the two quoted numbers; proof-known.md item.

No unlinked references in Ch 10. Other checks (all agree): Ex 10.1 numbers and 24 as; collapse time a₀³/(4r_e²c) = 1.5562e-11 s (re-derived dr/dt); uncertainty estimate r = a₀; Ex 10.1–10.3 exercises (1.5198e-16 s; 0.3969 Å, −54.423 eV; r = 1/4, −2 hartree); V_eff minimum and depth; level−minimum 1/(2l(l+1)²); local energy of r e^{−κr}; 2p u = r²e^{−r/2}; power-series recursion and 3s/3p coefficients and nodes (9 ∓ 3√3)/2; 12e^{−12}; degeneracies; Li²⁺ −122.451 eV; normalization and ⟨r⟩; circular-state peaks; 13e^{−4}; 4f; 2s/2p penetration 0.03432/0.00366 (script); Runge–Lenz; γ = √(1 − 2β/L²) and 0.557080 rad; l′ and 2p −0.129323; eccentricity 0.36; lithium model 677.4 nm vs 670.8 nm; Ex 10.15 6.5e-6 (script); reduced-mass factors and isotope shift; He⁺ 30.3797 nm; positronium; muonic hydrogen (185.84, 284.7 fm, −2528.5 eV, 1.896 keV); series limits; fine structure α²/32, −α²/8 and the five Hα components (all five recomputed); He II 468.716 nm; Pickering 656.202 nm; log-grid point counts; χ equation; ‖M‖ entries 2.8e20; Ex 10.27 C, dx, 63,000 points; cusp error derivation (∫(u″)² = 5 and 1/16, +h²/8, −h²/384, ratio 48), odd-extension jump ±4, Kato; Ex 10.27 table (2s closed form, r_min/r² = 0.01); Z⁴h²/8; (8n − 3)/n⁴ and 1/(8n⁴). Citations correct.

## 11-approximation-methods.md

### A-24  [physics/consistency] [severity: imprecise] [confidence: medium]
File: 11-approximation-methods.md, Exercise 11.14 (line ~634–639)
Text: "relativistic fine structure, which this book does not treat, separates the `2p` levels by about `4.5 × 10⁻⁵ eV`. Estimate the field above which the Stark splitting `6eFa₀` exceeds this, and say what happens to the linear effect below it." Answer: "Well below it the splitting acts as a gap `D` … and the shifts become quadratic"
Problem: The linear Stark effect of n = 2 comes from mixing 2s with 2p. Fine structure splits 2p₃/₂ from the pair 2s₁/₂, 2p₁/₂, but leaves that pair degenerate (Dirac); only the Lamb shift, about 4.4 × 10⁻⁶ eV (1.06 GHz), separates 2s₁/₂ from 2p₁/₂. Chapter 10 (§10.3.2, "Beyond the Bohr Levels") says exactly this. So below ≈1.4 × 10⁵ V/m the 2s₁/₂–2p₁/₂ pair still shows a linear effect; the crossover to quadratic happens near the Lamb-shift scale, roughly ten times lower in field. The answer's "the shifts become quadratic" contradicts Chapter 10's level scheme.
Fix: Reword the question to the 2p₃/₂ splitting ("…separates `2p₃/₂` from the pair `2s₁/₂`, `2p₁/₂` by about `4.5 × 10⁻⁵ eV`…") and add to the answer: "The pair `2s₁/₂`, `2p₁/₂` stays degenerate under fine structure; only the Lamb shift, about `4.4 × 10⁻⁶ eV`, separates it, so their mixing stays linear down to fields about ten times weaker, and becomes quadratic only below that."
Verified: Ch 10 Example 10.17 and its text (2s₁/₂, 2p₁/₂ degenerate in Dirac; Lamb shift ~1 GHz); 6eFa₀ = 4.4e-6 eV gives F ≈ 1.4e4 V/m.

### A-25  [citation format/consistency] [severity: typo] [confidence: high]
File: 11-approximation-methods.md, Further reading (lines ~945–948)
Text: e.g. "C. M. Bender and T. T. Wu, "Anharmonic oscillator", *Phys. Rev.* 184, 1231–1260, 1969."
Problem: These four entries use quoted titles, italic abbreviated journals and volume/page numbers. BOOKS.md and every other chapter use "Initials Surname, *Title*, Venue, Year." (title italic, full venue, no volume/pages). The merged bibliography will be inconsistent. The data themselves are correct.
Fix: e.g. "C. M. Bender and T. T. Wu, *Anharmonic oscillator*, Physical Review, 1969." and likewise for Bender–Wu 1973 (Physical Review D), Dyson 1952 (Physical Review), Clementi–Roetti 1974 (Atomic Data and Nuclear Data Tables).
Verified: compared with the other chapters' lists and BOOKS.md.

No unlinked references in Ch 11. Other checks (all agree): √(1+4λ²) expansion and Catalan coefficients (Ex 11.1 to λ⁸); Ex 11.2 c = −λ + λ³; Ex 11.3 units (5.00 meV, −2.88e-6 eV); tilted-box ⟨m|x|n⟩ and closed form (n²π² − 15)/(24n⁴π⁴); no odd orders (x → 1 − x argument); Ex 11.5 variance bound 0.0022070; x⁴|0⟩ components, E⁽²⁾ = −21/8, ⟨4|x⁴|4⟩ = 30.75; λ = 0.60208; Bender–Wu c₂₅ (hand estimate 1.090e36); binomial coefficients of √(1+λ)/2; optimal-truncation numbers; Ex 11.13 table; Ex 11.14 block eigenvalues −0.1 ± √0.34 and good states (0.870, 0.493); square-box s = 256/(81π⁴), nodal lines of the ± combinations; Ex 11.12 selection rule; Stark radial integral −3√3, ⟨2s|z|2p₀⟩ = −3; 0.1588 meV, 7.625 D; Dalgarno–Lewis α = 9/2, 2p₀ share 66 %, 1s shift −2.32e-7 meV; Gaussian trial a³ = 3/4, E* = (3/4)^{4/3}; 9× better than 2nd order; Ex 11.15–11.17; Eckart 0.00333/0.00778; tail ratios; helium chain, Koopmans 24.98 eV, correlation −0.04204 hartree, measured − exact = +0.009 eV; H⁻ −0.472656; virial for ζ*. Course-errors corrections (second order "or leaves it unchanged", inversion symmetry for no linear Stark, "best product of one shared orbital", 4000/8000 intervals) all respected.

## 12-entanglement-and-bell.md

### A-26  [cross-reference] [severity: imprecise] [confidence: high]
File: 12-entanglement-and-bell.md, lines 5, 87, 111, 348, 449, 476, 550, 650, 677, 699
Text: "Sub chapters 12.1 and 12.2 ask … Sub chapters 12.3 and 12.4 ask …" (l. 5); "in Sub chapter 12.2, the distinguishable result is always the average" (l. 87); "the triplet and the singlet of Section 12.2.2" (l. 111); "(formalized in Sub chapter 12.3)" (l. 348); "The two-particle wave function of Sub chapter 12.1" (l. 449); "introduced in Section 12.3.2" (l. 476); "the purity `Tr ρ_A²` of Section 12.3.3" (l. 550); "Section 12.4.3 rests on that fact" (l. 650); "the Bell test of Sub chapter 12.4" (l. 677); "the rotational invariance of Section 12.3.2" (l. 699)
Problem: Unlinked in-book references; targets correct in content.
Fix: link each, e.g. "[§12.2.2](#1222-overlap-spin-and-hunds-rule)", "[§12.3.2](#1232-the-schmidt-decomposition)", "[§12.3.3](#1233-density-matrices-and-the-partial-trace)", "[§12.4.3](#1243-no-signaling)", "[§12.4](#124-epr-bell-and-no-signaling)".
Verified: A-work/unlinked.py plus grep "Sub chapter".

### A-27  [consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Dependencies between chapters" table (lines ~421–434)
Text: "| 11 Approximation methods | 5, 7, 9, 10 | (none) |" and "| 12 Identical particles, Bell | 7, 8, (3), (4) | (none) |"
Problem: Chapter 12's opening says it "draws on … `s(s + 1)` from [Chapter 9] and perturbation theory from [Chapter 11]" (first-order perturbation theory for the exchange integrals J and K, Example 12.11), and Chapter 11's opening says "[Chapter 12] uses first-order perturbation theory again". The table lists neither dependency, and the text below it ("Chapter 12 can follow Chapter 8 directly") relies on the table.
Fix: "| 11 … | 5, 7, 9, 10 | (12) |", "| 12 … | 7, 8, (3), (4), (9), (11) |", and add "(12)" to Chapter 9's "Used by". The sentence "Chapter 12 can follow Chapter 8 directly" can stay, since both extra dependencies are light.
Verified: Ch 12 line 9, Ch 11 line 7, Ch 12 §12.2.2 (S² = s(s+1), ⟨W⟩ to first order).

### A-28  [code excerpt] [severity: imprecise] [confidence: low]
File: 12-entanglement-and-bell.md, §12.4.3 code excerpt (line ~908–915)
Text: "conds.append(branch / p)"
Problem: course-errors.md records this as a module bug: for an outcome of probability zero (e.g. a product state with Alice's axis along her spin) the division returns NaN. The book quotes the line without comment and only uses states where both outcomes have p = ½, so nothing printed is wrong; the excerpt teaches the unguarded pattern.
Fix (optional): add "(a zero-probability branch would need to be skipped; the module does not guard against it)" after the excerpt, or wait for the module fix and re-quote.
Verified: course-errors.md Ch 12 item; excerpt text.

Other checks in Ch 12 (all agree): Example 12.1 densities; ⁴He/³He fermion counts; Ex 12.2 normalization 2 ± 2|s|²; symmetric/antisymmetric dimensions; filling sums 14, 30, 55 and 19; Ex 12.6 7.145 eV / 20.682 eV; exchange expansion and ⟨x₁x₂⟩_±; 1/6 − 5/(8π²) = 0.103341, rms 0.1961/0.3215/0.4102 L (Intro's 0.20/0.32/0.41 L match); diagonal integral 1; Ex 12.7 0.110377 (course-errors correction respected: only the second moment coincides); Ex 12.8 integrals; Ex 12.9 ½ ± 0.360253; ⟨n|x|m⟩ table; Dirac SWAP identity, S² values; J, K contact expansion (∫((ψ₁ψ₂)′)² = 5π², 1 − (5π²/2)w²); Ex 12.10 0.112840/0.112424/0.113255; Ex 12.12 Fourier positivity; parameter counts; det c and s₁s₂; H₂(cos²(π/8)) = 0.600876, H₂(¾) = 0.811278; U c Uᵀ = det(U) c; ρ_A, ρ_B; singlet correlation −a·b and Exercise 12.20 trace −3; glove-model lunes θ/π; CHSH bound and game ½ + S/8; S = −2√2 and family cos 3φ − 3 cos φ; mismatch triangle inequality; 𝓑² identity re-derived; 2√(1 + sin²2t); Bell's circle model S = −2; non-local model S = 4; no-signaling algebra; Example 12.26 σ = 0.0035. Course-errors corrections (same-spin coincidence, symmetrization postulate vs [H, P₁₂] = 0) respected. Citations correct.

### A-29  [language/Markdown] [severity: typo] [confidence: high]
File: 08-spin.md, table in §8.3.2 "Mixed States Inside the Ball" (lines ~615 and ~617)
Text: "| | 50/50 mixture of `|+z⟩` and `|−z⟩` | superposition `(|+z⟩ + |−z⟩)/√2` |" and "| each atom is | … | in one definite state, `|+x⟩` |"
Problem: A `|` inside backticks in a table cell splits the cell in GitHub-flavoured Markdown (the rule noted in course-errors.md and the brief). The header row breaks into extra columns. This is the only table in the book with the problem (script scan of all files).
Fix: Write the kets with an escaped bar or without the bar, e.g. `\|+z⟩`, or move the kets out of the table header ("mixture of up and down along z | superposition along +x"), or use the HTML entity `&#124;` inside the cell.
Verified: A-work scan of every table row for `|` inside a code span.

## Language (all files)
Automated scans (doubled words, `$`, pipes in table code spans) found nothing beyond A-29; the doubled tokens found ("g g", "½ ½", "c c") are mathematics. Reading turned up no other typos worth listing beyond A-4 and A-18.

### A-30  [consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "The chapter programs" (line ~675–677)
Text: "They are printed to at most about eight significant digits, so that they do not depend on the linear-algebra library underneath."
Problem: Many quoted outputs carry more digits: Example 1.8 `x = 4.9651142317` (11), Example 1.9 `6.493939402267` (13), Example 2.25 `1.9962275903` (11), Example 5.15 `11.6317283966` (12), the 10-digit finite-well energies of Ch 4 (accepted in proof-known.md), and Example 10.20 even prints LAPACK-dependent garbage (A-23). The claim is not true as stated.
Fix: "Most are printed to about eight significant digits; where more are shown, they come from closed forms or well-conditioned sums that do not depend on the linear-algebra library underneath."
Verified: the examples cited.
