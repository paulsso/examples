# Proofreader B notes: quantum-mechanics

## Summary

30 findings (B-1 … B-30).

By category: physics/maths 9 (B-2, B-3, B-4, B-7, B-9, B-16, B-18, B-24, B-29); numbers 4 (B-8, B-10, B-23, B-26); cross-references 10 (B-1, B-11, B-12, B-13, B-14, B-15, B-21, B-22, B-25, B-27); consistency 3 (B-17, B-19, B-28); citations 1 (B-6); language/notation/markdown 3 (B-5, B-20, B-30).

By severity: error 6 (B-2, B-7, B-8, B-18, B-23, B-24), imprecise 21, typo 3 (B-6, B-20, B-30).
By confidence: low 3 (B-10, B-16, B-22), medium 5 (B-3, B-6, B-14, B-27, B-28), high 22.

Top 5:
1. B-23 (Ch 2 §2.3.2): "τ is about 17 seconds times σ₀² in millimetres" — it is 17 *milliseconds* (Example 2.18's own 17.3 ns at 1 μm).
2. B-7 (Ch 10 Ex 10.25): says a hard wall moving outward *lowers* the energy; it raises it (the text above says so); the answer contradicts itself.
3. B-24 (Ch 2 after Ex 2.2): "Bell's theorem shows no hidden position reproduces all the predictions" — Bell excludes *local* hidden variables; de Broglie–Bohm hidden positions reproduce everything.
4. B-2 (Ch 12 Ex 12.19): (|00⟩+|11⟩)/√2 is claimed perfectly (anti)correlated along every axis; along (x̂+ŷ)/√2 the correlation is 0.
5. B-18 (Ch 4 Ex 4.12): repeats THEORY's wrong reason for the deuteron having no excited state (course-errors item); also B-8 (Ch 10 Ex 10.9: "121.568/9 … 13.500 nm" mixes reduced-mass and infinite-mass values) and B-3 (Ch 11 Ex 11.14 ignores that 2s₁/₂ and 2p₁/₂ stay degenerate under fine structure).

Systematic items: unlinked "Section N.k"/"Sub chapter N.k"/"Chapter N" references in Ch 3, 4, 6, 7, 8, 12 and the Introduction (B-1, B-12, B-13, B-15, B-21, B-25), and 40 "[Chapter N](…#section)" links in Ch 9 whose text does not match the section target (B-11). All anchors resolve (scripted check).


## Chapter 12 (12-entanglement-and-bell.md)

### B-1  [cross-ref] [severity: imprecise] [confidence: high]
File: 12-entanglement-and-bell.md, several places
Text: line 111 "the triplet and the singlet of Section 12.2.2"; line 476 "introduced in Section 12.3.2"; line 550 "the purity `Tr ρ_A²` of Section 12.3.3"; line 650 "Section 12.4.3 rests on that fact"; line 699 "the rotational invariance of Section 12.3.2"; also "Sub chapter(s) 12.x" at lines 5, 87, 348, 449, 677.
Problem: bare, unlinked references to this book (book convention: every reference to the book is a Markdown link).
Fix: link them, e.g. `[§12.2.2](#1222-overlap-spin-and-hunds-rule)`, `[§12.3.2](#1232-the-schmidt-decomposition)`, `[§12.3.3](#1233-density-matrices-and-the-partial-trace)`, `[§12.4.3](#1243-no-signaling)`, `[§12.3.2](#1232-the-schmidt-decomposition)`; and `[§12.2](#122-the-exchange-force)`, `[§12.3](#123-entanglement)`, `[§12.1](#121-identical-particles)`, `[§12.4](#124-epr-bell-and-no-signaling)` for the "Sub chapter" ones (line 5 may stay as an overview, but the others are references).
Verified: grep for "Section|Sub chapter N" not inside a link.

### B-2  [physics] [severity: error] [confidence: high]
File: 12-entanglement-and-bell.md, Exercise 12.19 answer (line ~677)
Text: "the entangled state is perfectly correlated or anticorrelated along every axis at once"
Problem: for (|00⟩ + |11⟩)/√2, ⟨(n·σ)⊗(n·σ)⟩ = n_x² − n_y² + n_z², which is ±1 only for axes in the x–z plane (+1) or along y (−1). For n = (x̂ + ŷ)/√2 it is 0: no correlation at all with both on the same axis. (Only the singlet is anticorrelated along every common axis.) What is true: for every axis Alice picks, Bob has an axis (the mirror image n → (n_x, −n_y, n_z)) with perfect correlation.
Fix: "the entangled state is perfectly correlated along `x` as well as `z` (and anticorrelated along `y`): for every axis Alice picks there is an axis for Bob with perfect correlation, which is what the Bell test of …".
Verified: ⟨Φ+|σ_i⊗σ_j|Φ+⟩ = diag(1, −1, 1); plugged n = (1,1,0)/√2.

## Chapter 11 (11-approximation-methods.md)

### B-3  [physics] [severity: imprecise] [confidence: medium]
File: 11-approximation-methods.md, Exercise 11.14 and answer (lines ~634–638)
Text: "fine structure … separates the 2p levels by about 4.5 × 10⁻⁵ eV … Well below it the splitting acts as a gap D … and the shifts become quadratic"
Problem: fine structure separates 2p₃/₂ from 2p₁/₂, but 2s₁/₂ and 2p₁/₂ stay degenerate (same n and j) in the Dirac theory; only the Lamb shift (≈ 4.4 × 10⁻⁶ eV, 1058 MHz) separates them. So below ~1.4 × 10⁵ V/m the 2s₁/₂–2p₁/₂ pair still has a linear Stark effect down to fields about ten times weaker; the answer implies the whole n = 2 effect turns quadratic.
Fix: in the answer add: "Strictly, 2s₁/₂ and 2p₁/₂ remain degenerate under fine structure; only the much smaller Lamb shift (about 4.4 × 10⁻⁶ eV) separates them, so for that pair the linear effect persists to fields about ten times weaker." (Or rephrase the exercise to "the n = 2 levels of different j".)
Verified: standard hydrogen n = 2 structure (Dirac energies depend on n, j only); 2p fine-structure interval 0.365 cm⁻¹ = 4.53 × 10⁻⁵ eV; Lamb shift 1057.8 MHz = 4.37 × 10⁻⁶ eV.

### B-4  [math] [severity: imprecise] [confidence: high]
File: 11-approximation-methods.md, after Example 11.1 (line ~49)
Text: "The error is almost exactly `−λ⁴`, the first term left out"
Problem: the first term left out of `E₀ = −λ² + λ⁴ − …` is `+λ⁴`; the printed error (second order − exact) is minus it. As written the sentence calls the left-out term −λ⁴.
Fix: "The error (second order minus exact) is almost exactly `−λ⁴`, minus the first term left out, so …"
Verified: exact −0.00249378 vs −0.0025 at λ = 0.05: approx − exact = −6.22e-6 = −λ⁴(1 − …).

### B-5  [language/notation] [severity: imprecise] [confidence: high]
File: 11-approximation-methods.md, Exercise 11.17 (line ~751)
Text: "`H = p²/2 + |x|ᵖ`, the optimal `s` satisfies `2⟨T⟩ = p⟨V⟩`"
Problem: `p` is both the momentum and the power in the same Hamiltonian.
Fix: use another letter for the power, e.g. `H = p²/2 + |x|^ν` … `2⟨T⟩ = ν⟨V⟩`, `V₁s^ν`, "For `ν = 4`" (and in Exercise 11.21's reference to it).
Verified: reading.

### B-6  [citations/format] [severity: typo] [confidence: medium]
File: 11-approximation-methods.md, Further reading (lines 945–948)
Text: `C. M. Bender and T. T. Wu, "Anharmonic oscillator", *Phys. Rev.* 184, …`
Problem: article titles in quotes with the journal in italics; BOOKS.md and the other chapters (e.g. Ch 12) use "Initials Surname, *Title*, Venue, Year." Bibliographic data themselves are correct.
Fix: `C. M. Bender and T. T. Wu, *Anharmonic oscillator*, Physical Review 184, 1231–1260, 1969.` etc., same for the other three articles.
Verified: compared with site/BOOKS.md and Ch 12's list.

(Other Ch 11 checks passed: all hand values of Examples 11.1–11.28 and Exercises 11.1–11.21 recomputed — RS coefficients, Catalan series, box ⟨m|x|n⟩ and (n²π²−15)/(24n⁴π⁴), x⁴ components, Eckart bounds, Stark integral −3√3, 7.625 D, α = 9/2, helium ladder and eV conversions, Richardson value.)

## Chapter 10 (10-hydrogen.md)

### B-7  [physics] [severity: error] [confidence: high]
File: 10-hydrogen.md, Exercise 10.25 answer (line ~839)
Text: "A wall at `a` moving outward lowers the energy at the rate `(ħ²/2m)u′(a)²` … Pushing it in from 0 to `a` raises it by …"
Problem: self-contradictory and wrong sign. The wall is an inner hard sphere at r = a; moving it outward (a increasing, from 0 to a) shrinks the allowed region and *raises* the energy, as the text above it says ("The level rises at the rate `dE/da = ½u′(a)²`").
Fix: "A hard wall at `a` raises the energy at the rate `(ħ²/2m)u′(a)²` as it moves outward (the force of the wave on the wall), by the Wronskian argument above. Moving it from 0 to `a` raises it by `∫₀^a (ħ²/2m)u′(s)² ds ≈ …`".
Verified: redid the Wronskian: (E − E′)∫uw = −½u(a+δ)w′(a+δ) < 0, so E′ > E for the wall at a + δ.

### B-8  [numbers] [severity: error] [confidence: high]
File: 10-hydrogen.md, Exercise 10.9 answer (line ~270)
Text: "the `2 → 1` line is at `121.568/9`, without the reduced mass `13.500 nm`, in the extreme ultraviolet"
Problem: garbled, and the arithmetic does not hold: 121.568 nm is hydrogen's Lyman α *with* the proton reduced mass; 121.568/9 = 13.5076 nm. The infinite-mass value is 121.502/9 = 13.500 nm.
Fix: "the `2 → 1` line is at `121.502/9 = 13.500 nm` (121.502 nm being Lyman α for an infinitely heavy nucleus; 121.568 nm includes hydrogen's reduced mass), in the extreme ultraviolet."
Verified: 4/(3R∞) = 121.5023 nm; /9 = 13.5003 nm; 121.568/9 = 13.5076 nm.

### B-9  [physics] [severity: imprecise] [confidence: high]
File: 10-hydrogen.md, §10.1.2 "From Three Dimensions to a Half-Line" (line ~104)
Text: "angular momentum costs kinetic energy, the more so the closer the electron comes to the axis"
Problem: the barrier `l(l + 1)/(2r²)` grows as `r → 0`, i.e. toward the centre (the nucleus), not toward an axis (that would be L_z / cylindrical distance).
Fix: "… the closer the electron comes to the nucleus".
Verified: reading of V_eff.

### B-10  [numbers] [severity: imprecise] [confidence: low]
File: 10-hydrogen.md, after Example 10.20 (line ~720) (relates to known item on Example 10.20)
Text: "returns garbage of exactly the permitted size"
Problem: the printed garbage (−3.2e+04) is within, not exactly, the permitted ε‖M‖ ≈ 1.2e+05; besides, the value is LAPACK-dependent (known item). 
Fix: "returns garbage within the permitted error ε‖M‖" (and, per the known item, consider printing only that the error exceeds 1 hartree).
Verified: compared printed numbers.

(Ch 10 checks that passed: Larmor collapse time, uncertainty estimate, recursion and 3s/3p polynomials, R_nl, ⟨r⟩, 13e⁻⁴, 2s/2p inside r = 1, Runge–Lenz and 1/r² precession 2π(1/γ − 1) and 2p closed form, lithium line 677.4 nm, reduced masses, D–H shift, He⁺/Ps/muonic H numbers, Rydberg series limits, Dirac components of Hα (all five recomputed), He II 468.716 nm, Pickering 656.202 nm, χ-equation, Wronskian wall shift 2Z³r_min/n³, cusp integrals 5, 1/16, (8n−3)/n⁴, 3d core probability 6.5e-6.)

## Chapter 9 (09-angular-momentum.md)

### B-11  [cross-ref] [severity: imprecise] [confidence: high]
File: 09-angular-momentum.md, throughout (40 links; e.g. lines 5, 25, 78, 118, 126, 128, 239, 241, 254, 258, 271, 279, 291, 295, 333, 450, 500, 562, 603, 605, 624, 628, 655, 694, 728, 740, 764, 787, 825, 867, 887, 891, 910, 944, 948)
Text: e.g. "[Chapter 4](04-square-wells.md#441-the-grid-hamiltonian-in-a-box)", "[Chapter 3](03-uncertainty.md#332-robertsons-inequality)", "[Chapter 5](05-harmonic-oscillator.md#541-the-finite-difference-levels)"
Problem: the link text says "Chapter N" but the target is a specific section; the brief counts "Chapter N"/"§N.k" wording disagreeing with the link target as a finding. In the PDF these become page references to a section labelled as a chapter. Every other chapter writes such links as "[§N.k](…)". (Outside Ch 9 the same pattern occurs 7 times, mostly in chapter openings: 02 lines 3, 175, 230; 03 line 3; 07 line 13; 08 lines 71, 284.)
Fix: change the link text to the section number, e.g. "[§4.4.1](04-square-wells.md#441-the-grid-hamiltonian-in-a-box)", "[§3.3.2](03-uncertainty.md#332-robertsons-inequality)", or point "Chapter N" at the chapter file without an anchor. (A script: for each `[Chapter N](NN-x.md#abc-…)`, replace the text by `§a.b.c` from the anchor digits.)
Verified: link-checking script over all chapters (all anchors resolve; only text/target mismatches reported).

(Ch 9 checks that passed: commutators, ladder norms, j = 5/4 norms, j = 1 matrices, U J_z U† = J_x, harmonics and normalizations, Example 9.10's second lowering −e^{−3iφ/2}/sin^{3/2}θ, x/r and y/r in Y_1^{±1}, quadrature thresholds 5 × 9 (default 6 × 10), spherical Bessel zeros and shell totals, sodium magic numbers, 3D-oscillator V_eff minimum and curvature 4, FD error −h²(2n²+2n+1)/32, Ex 9.25 Richardson, cone angles, spin-coherent ΔL_z = √(l/2) sin β, toy top l = 1.19 × 10³¹, Ex 9.32.)

## Chapter 8 (08-spin.md)

### B-12  [cross-ref] [severity: imprecise] [confidence: high] (known item, confirmed; full list)
File: 08-spin.md
Text: 19 bare references: lines 31 "Sub chapter 8.4", 49 "Section 8.4.1", 71 "Section 8.2.1", 83 "Section 8.2.1", 129 "Section 8.3.1", 266 "Sub chapter 8.4", 298 "Sub chapter 8.3", 320 "Section 8.4.1", 399 "Section 8.4.2", 419 "Sub chapter 8.4", 480 "Section 8.3.2", 499 "Section 8.3.2", 603 "Section 8.1.1", 607 "Section 8.2.1", 689 "Section 8.2.1", 763 "Section 8.2.1", 791 "Section 8.2.2", 795 "Section 8.2.1", 865 "Section 8.4.1".
Problem: unlinked references to this book.
Fix: `[§8.4.1](#841-larmor-precession)`, `[§8.2.1](#821-products-commutators-and-anticommutators)`, `[§8.3.1](#831-every-spinor-points-somewhere)`, `[§8.4.2](#842-rotations-of-spinors)`, `[§8.3.2](#832-measuring-along-an-arbitrary-axis)`, `[§8.1.1](#811-the-stern-gerlach-experiment)`, `[§8.2.2](#822-vectors-dotted-into-σ)` (check the slug of "Vectors Dotted into σ" against the site build), `[§8.4](#84-spin-in-a-magnetic-field)`, `[§8.3](#83-the-bloch-sphere-and-measurement)`. All the targets say what the referring sentence claims (checked each).
Verified: grep; each target section read.

(Ch 8 checks that passed: Stern–Gerlach deflection 0.127 mm, Ex 8.1 3937 T/m, spinor algebra, product/commutator/anticommutator rules, quaternion identities, Example 8.9 eigenvalues, Ex 8.9, rotation operator and composition, Bloch formulas, Example 8.13 angles, cos²(Θ/2) statistics, z-x-z ¼, N-filter cos^{2N}(π/2N) and its approximation, Zeeman 115.90 μeV, polarization tanh, tilted-field Rabi 0.2, R_xR_y products as 120° rotations, neutron 4π BL = 15.07 mT cm, ESR/MRI frequencies, Ex 8.21 1.02e-5, Ex 8.26–8.27.)

## Chapter 7 (07-two-level-systems.md)

### B-13  [cross-ref] [severity: imprecise] [confidence: high]
File: 07-two-level-systems.md (21 places)
Text: lines 13 "Section 7.1.1", "Section 7.1.2"; 81 "Section 7.2.2"; 89 "Section 7.1.2"; 105 "Section 7.4.3"; 250 "Section 7.2.1", "Section 7.2.2", "Sub chapter 7.3"; 366 "Section 7.4.3"; 413 "Section 7.4.1"; 455 "Section 7.3.1", "Section 7.3.2"; 467 "Section 7.1.2"; 497 "Section 7.2.2"; 637 "Section 7.4.1/7.4.2/7.4.3"; 649 "Sub chapter 7.3"; 682 "Section 7.2.2"; 792 "Section 7.3.2"; 878 "Section 7.1.1".
Problem: bare, unlinked references to this book (same issue as the known Ch 8 item). Roadmap sentences (13, 250, 455, 637) could arguably stay, but the callbacks (81, 89, 105, 366, 413, 467, 497, 649, 682, 792, 878) should be links.
Fix: `[§7.1.1](#711-states-as-vectors)`, `[§7.1.2](#712-completeness-and-change-of-basis)`, `[§7.2.1](#721-hermitian-operators)`, `[§7.2.2](#722-the-spectral-theorem-and-functions-of-operators)`, `[§7.3](#73-time-evolution-and-unitary-operators)`, `[§7.3.1](#731-unitary-operators-and-the-propagator)`, `[§7.3.2](#732-dynamics-in-the-energy-basis)`, `[§7.4.1](#741-rabi-oscillations)`, `[§7.4.2](#742-avoided-crossings)`, `[§7.4.3](#743-eigenvectors-have-no-phase)`.
Verified: grep; anchors exist.
(Same pattern elsewhere, for the record: Ch 4 has 18 ("Sub chapter 4.x" at 7, 60, 264, 447, 613, 934; "Section 4.2.3/4.4.2/4.4.3" at 208, 275, 648, 669, 745, 762, 764, 767, 824); Ch 6 has 9 (164, 224, 303, 389, 431 ×2, 435, 491, 517); Ch 3 has 1 (line 37 "Section 3.1.2"). Ch 8 and Ch 12 are in B-12 and B-1. Ch 1, 2, 5, 9, 10, 11 and the Introduction have none.)

### B-14  [cross-ref] [severity: imprecise] [confidence: medium]
File: 12-entanglement-and-bell.md, §12.1.1 "Bosons and Fermions" (line ~48)
Text: "`P₁₂` is Hermitian and unitary, both an observable and a symmetry in the sense of [§7.2.1](07-two-level-systems.md#721-hermitian-operators)"
Problem: §7.2.1 treats Hermitian operators (observables) only; unitarity is §7.3.1, and neither section defines a "symmetry". The callback claims more than the target says.
Fix: "`P₁₂` is Hermitian ([§7.2.1](07-two-level-systems.md#721-hermitian-operators)) and unitary ([§7.3.1](07-two-level-systems.md#731-unitary-operators-and-the-propagator)): both an observable and a symmetry operation."
Verified: read §7.2.1 and §7.3.1.

(Ch 7 checks that passed: Examples 7.1–7.4 by hand, Ex 7.6 Sσ_yS† = −σ_y, rotating-frame equations and RWA Hamiltonian, Bloch–Siegert (Ω/4ω)² and Ω²/(4ω), Rabi formula, chevron FWHM 2Ω, avoided-crossing eigenvectors and Example 7.22 angles, Ex 7.15 factor 1110.5, Ex 7.16 phase lag (EΔt)³/12, Ex 7.23 0.017984, Example 7.24's 1.069844 = 2 sin 1.25 × 0.5637, Ex 7.25.)

## Chapter 6 (06-tunneling.md)

### B-15  [cross-ref] [severity: imprecise] [confidence: high]
File: 06-tunneling.md, lines 25, 172, 323 (plus the 9 "Section 6.x" of B-13)
Text: "the bound-state energies of Chapter 4" (25); "Bound states (Chapters 4 and 5) can be chosen real" (172); "by the uncertainty principle of Chapter 3" (323)
Problem: unlinked references to this book.
Fix: "[Chapter 4](04-square-wells.md)", "([Chapters 4](04-square-wells.md) and [5](05-harmonic-oscillator.md))", "the uncertainty principle of [§3.3.2](03-uncertainty.md#332-robertsons-inequality)".
Verified: grep for unlinked "Chapter N". (Same in Ch 3: lines 25, 39, 42, 130, 255, 294, 324, 744; Ch 5: line 64 — listed again under those chapters.)

### B-16  [physics] [severity: imprecise] [confidence: low]
File: 06-tunneling.md, §6.3.2 (line ~559)
Text: "electrons of about 1 eV pass through argon or xenon gas almost without scattering"
Problem: the Ramsauer–Townsend minimum lies well below 1 eV (about 0.2–0.3 eV for argon, about 0.6–0.7 eV for xenon, by the usual quoted values). "About 1 eV" overstates it; "below 1 eV" is safe.
Fix: "electrons of a fraction of an electronvolt pass through argon or xenon gas almost without scattering".
Verified: from memory of standard data only (no source at hand); hence low confidence.

(Ch 6 checks that passed: plane-wave numbers, current algebra and ψ*ψ′ cross terms, evanescent current 2κ Im(ab*), step r and t, Examples 6.6–6.11, Ex 6.5–6.8, barrier derivation line by line, 1/T formula, thick-barrier prefactor, STM κ = 1.0868 Å⁻¹ and 8.790, Ex 6.9–6.13 (Ex 6.10's 1.83 × 10⁻⁹⁵ and Ex 6.13's 0.935469 recomputed with qm), resonances E_n, sech² Landau–Lifshitz formula and WKB exponent 2π(√(2V₀) − k)/α, ratio exp(πα/(4√(2V₀))), Gamow G, radii, turning points, measured lives, Ex 6.17 incl. G → 2πη, Fabry–Pérot formulas, Γ estimate, Ex 6.18–6.20.)

## Chapter 5 (05-harmonic-oscillator.md)

### B-17  [consistency/notation] [severity: imprecise] [confidence: high]
File: 05-harmonic-oscillator.md, §5.1.1 "Oscillator Units" (line ~58) against §5.3.1/§5.3.2 and §5.4
Text: "x₀ = √(ħ/(mω)),     p₀ = ħ/x₀ = √(ħmω),     E₀ = ħω."
Problem: the same symbols are reused with other meanings in the same chapter: `x₀`, `p₀` are the coherent-state centre in §5.3.1 ("Write `α = (x₀ + ip₀)/√2`", line ~610; "displaced to `x₀ = 2√2`", Example 5.21; Ex 5.17 "x₀ = 0 and p₀ = 2√2"), and `E₀` is the ground-state energy ħω/2 elsewhere (Example 5.23 header "E_0(h = 0.05)", §5.4.2 "the ground-state energy `E₀`", and `E_n` with n = 0 throughout the book). A reader meeting `E₀ = ħω` then `E₀ = ½` in the same chapter is misled.
Fix: in §5.1.1 write the scales without the clash, e.g. "`ℓ = √(ħ/(mω))`, `ħ/ℓ = √(ħmω)` and `ħω`" (or `x_osc`, `p_osc`), and adjust the following sentence ("Measuring `x` in `ℓ`, `p` in `ħ/ℓ` …", "the two are equal at `L = ℓ`") and Example 5.2/Ex 5.2 ("`x₀`" → "`ℓ`", program output may keep x0). Alternatively keep `x₀` for the length and rename the coherent centre to `x_c`, `p_c`; in any case drop "E₀ = ħω".
Verified: read §5.1.1, §5.3.1, Example 5.21, Ex 5.17, Example 5.23, §5.4.2.

(Ch 5 checks that passed: Lennard-Jones V″ = 72ε/r_m² and V‴ = −1512ε/r_m³, Example 5.2 x₀ and quanta, Ex 5.1–5.2, factorization and commutators, Hermite H_n(0) and ψ_n(0), recurrence, classical 1/3 and erfc(1), Ex 5.8 = 0.11161, x⁴/p⁴ = 3(2n²+2n+1)/4, Ex 5.10, truncated commutator and (x²+p²)/2, D_N recurrence and Golub–Welsch, Γ(9/2), Ex 5.12, coherent-state coefficients, Ex 5.14–5.15, ⟨x⟩(t), Ehrenfest, Example 5.20 Δx, squeezed Δx²(t) and 6.11 dB, Ex 5.17–5.19, FD kinetic (1 − cos ph)/h² expansion, error formula, Ex 5.21–5.24 incl. 221h²/336 and n ≈ 64. Cross-chapter claims from Ch 9 (§5.2.3 Gauss–Hermite) and Ch 10 (§5.1.2 mentions the power series; §5.2.2 virial sharing) hold.)

## Chapter 4 (04-square-wells.md)

### B-18  [physics] [severity: error] [confidence: high] (course-errors item restated)
File: 04-square-wells.md, Exercise 4.12 answer (line ~403)
Text: "A weak three-dimensional attraction need not bind, which is why the barely bound deuteron has no excited states."
Problem: this repeats THEORY.md's wrong causal link (course-errors.md, Intro/Ch 4 item). That a weak 3D well need not bind (z₀ > π/2 needed) does not explain the absence of excited states; an excited s state needs z₀ > 3π/2, and the deuteron's well is only just past the first threshold. The main text at line 363 words it acceptably; Ch 9 Ex 9.21 also words it correctly ("the deuteron barely binds and has no excited states").
Fix: "A weak three-dimensional attraction need not bind at all. A second s state would need `z₀ > 3π/2`; the deuteron's well is only just past the first threshold, `π/2`, which is why it has a single, barely bound state."
Verified: odd-branch counting of §4.2.2 (branches start at π/2, 3π/2, …); course-errors.md.

### B-19  [consistency/notation] [severity: imprecise] [confidence: high]
File: 04-square-wells.md, §4.2.3 "Below the Infinite Well" (lines ~451–459)
Text: "`z = nπ/2`, the *right* end of each branch, or `E_n + V₀ = n²π²ħ²/(8ma²)` … `E_n + V₀ < n²π²ħ²/(8ma²)` for every level … `E_n + V₀ ≈ n²π²ħ²/(8ma²(1 + 1/z₀)²)`"
Problem: the chapter labels finite-well levels from 0 (`E_k`, k = 0…5, Examples 4.6–4.13; Ex 4.15 uses `(k + 1)(π/2)`), but here `E_n` with `n²` uses n from 1 for the same levels: level 0 would get `0` on the right. Example 4.13's table ("level 0 … n²π²/8 = 1.23370") silently uses n = level + 1.
Fix: write `E_k + V₀ < (k + 1)²π²ħ²/(8ma²)` and `E_k + V₀ ≈ (k + 1)²π²ħ²/(8ma²(1 + 1/z₀)²)`, "branch k ends at `z = (k + 1)π/2`"; or state once "with `n = k + 1`".
Verified: compared with Examples 4.10, 4.13 and Ex 4.15.

### B-20  [language] [severity: typo] [confidence: high]
File: 04-square-wells.md, Exercise 4.9 (line ~295)
Text: "Derive `P(|x| > a)` for an odd state, and evaluate it for level 2 of the standard well (even, `E = −23.32709173`)."
Problem: asks to evaluate the odd-state formula for an even level; the answer then switches to the even formulas.
Fix: "Derive `P(|x| > a)` for an odd state, and evaluate the even-state formula for level 2 of the standard well (`E = −23.32709173`)." (Or ask for level 3, odd.)
Verified: recomputed all six P(|x| > a) (0.00343, 0.01427, 0.03461, 0.07016, 0.14117, 0.54204): the numbers are right.

(Ch 4 checks that passed: box spectrum, Δx bounds and Example 4.3, Ex 4.2–4.6 numbers, ħ²/m = 0.0762 eV nm², Example 4.5 wavelengths and 6.61 nm, matching conditions, z₀ = 8 wells and 9.7536 eV, branch and phase-form root equations, ⌈2z₀/π⌉, Ex 4.10–4.11, effective-width estimate and Ex 4.14, delta-well jump, weak-well expansion and Ex 4.16 (2/3)α³a, Ex 4.17–4.18, lattice delta well r² + 2αhr − 1 = 0 and E(h), Ex 4.19, kinetic and Euler–Maclaurin edge error terms (both re-derived), naive-step a − h/2, wall shift 2κ|ψ(a)|²e^{−2κd} (Wronskian re-derived), L = 3.70 threshold, Ex 4.26 d = 8.19. Known item: grid errors of both signs are stated correctly.)

## Chapter 3 (03-uncertainty.md)

### B-21  [cross-ref] [severity: imprecise] [confidence: high]
File: 03-uncertainty.md, lines 25, 37, 39, 130, 255, 294, 324, 744
Text: "the Schrödinger equation of Chapter 2" (25); "Section 3.1.2 shows that `⟨A⟩` is the average" (37); "Take the Gaussian packet of Chapter 2" (39); "This is why Chapter 2's real packets spread in place" (130); "by Chapter 1 it describes a particle of definite momentum" (255); "the Hamiltonian of Chapter 2" (294); "the "zero-point" energy of Chapters 4 and 5" (324); "evolves the Chapter 2 packet" (744)
Problem: unlinked references to this book.
Fix: link each, e.g. "[§2.2.3](02-schrodinger-equation.md#223-stationary-states)" (25, 294), "[§3.1.2](#312-the-measurement-postulate)" (37), "[§2.3](02-schrodinger-equation.md#23-the-free-gaussian-wave-packet)" (39, 130, 744), "[§1.3.1](01-planck-and-photons.md#131-the-de-broglie-hypothesis)" (255), "[Chapters 4](04-square-wells.md) and [5](05-harmonic-oscillator.md)" (324). (Example titles such as "the Gaussian of Chapter 2" in bold may stay plain if preferred.)
Verified: grep.

### B-22  [cross-ref] [severity: imprecise] [confidence: low]
File: 12-entanglement-and-bell.md, §12.1 (line ~13)
Text: "Quantum particles have no trajectories ([§3.4.3](03-uncertainty.md#343-what-the-uncertainty-principle-says))"
Problem: §3.4.3 discusses spreads over an ensemble, Heisenberg's microscope and Gabor's limit; it never says particles have no trajectories. The callback attributes a claim the target does not make. (§3.3.2's "no state is an eigenstate of both x and p" is the closer support.)
Fix: "Quantum particles have no trajectories: no state has sharp position and momentum at once ([§3.3.2](03-uncertainty.md#332-robertsons-inequality))".
Verified: read §3.4.3 in full.

(Ch 3 checks that passed: parabola c_n and Σ = 1, ⟨H⟩ = 5 and grid 5 − 5h², ⟨H²⟩ series tail 120/(π²N), Example 3.6 variance-tail 30% and 3 ppm, Ex 3.6, lattice momentum sin(kh)/h, Example 3.8 integrals, Gaussian transform, Nyquist and 10⁻¹⁶⁸⁸, Ex 3.11 alias −22.83, box φ₁(p) and tails, 4πP growth, Robertson proof, saturation equation, sech π/6, box √(π²/12 − 1/2), Schrödinger covariance ħ²t/(4mσ₀²), Ex 3.22–3.23, FD ⟨p²⟩ expansion, coherent-alias sum (h/2)²/sin², π⁴/16, (π²/3)(4 ln 2 − 1), 0.168h, Ex 3.25–3.26, [X, P] = (iħ/2)(S + S†) re-derived, Heisenberg microscope h = 4π(ħ/2), Gabor 1/(4π), Ex 3.31, 3.33.)

## Chapter 2 (02-schrodinger-equation.md)

### B-23  [numbers] [severity: error] [confidence: high]
File: 02-schrodinger-equation.md, §2.3.2 "The Spreading Time" (line ~647)
Text: "For an electron `ħ/m ≈ 1.16 × 10⁻⁴ m²/s`, so `τ` is about 17 seconds times the square of `σ₀` in millimetres."
Problem: τ = 2σ₀²/(ħ/m) = 2 × (10⁻³ m)²/(1.16 × 10⁻⁴ m²/s) = 0.0173 s for σ₀ = 1 mm: 17 *milliseconds*, not 17 seconds. The chapter's own Example 2.18 gives 17.276 ns for σ₀ = 1 μm, i.e. 17.3 ms for 1 mm.
Fix: "so `τ` is about 17 milliseconds times the square of `σ₀` in millimetres" (equivalently "17 ns times σ₀² in micrometres").
Verified: computed 2(10⁻³)²/1.1577 × 10⁻⁴ = 1.728 × 10⁻² s; scaled Example 2.18's 17.2760 ns by 10⁶.

### B-24  [physics] [severity: error] [confidence: high]
File: 02-schrodinger-equation.md, after Example 2.2 (line ~73)
Text: "The probability does not express ignorance of a position the particle already had; [Chapter 12](12-entanglement-and-bell.md) shows, with Bell's theorem, that no such hidden position reproduces all the predictions."
Problem: Bell's theorem (and Chapter 12, §12.4.2) rules out *local* hidden variables, and is about correlations of separated spins, not about a hidden position of one particle. A hidden-position theory that reproduces all predictions exists (de Broglie–Bohm, which is nonlocal). As written the sentence overclaims, and Chapter 12 does not show it.
Fix: "…; [Chapter 12](12-entanglement-and-bell.md) shows, with Bell's theorem, that no *local* hidden variables, values fixed in advance and carried by each particle, reproduce all the predictions of quantum mechanics." (Or drop the clause about position.)
Verified: read §12.4.1–12.4.2 (locality and measurement-independence assumptions stated there).

(Ch 2 checks that passed: Example 2.2 erf values, Ex 2.1–2.2, Example 2.3 limits 2 asinh L, Example 2.5 ⟨x⟩ and P_left formulas, Ex 2.5 3π/16, phase/group velocity, Ex 2.8 neutron, heat-equation norm √(2σ₀²/(2σ₀²+t)) e^{−2σ₀²k₀²t/(2σ₀²+t)} re-derived, c_n = 8√15/(nπ)³ (agrees with Ch 3), Ex 2.13 x₁₂, Ex 2.15 4π², Gaussian closed form incl. x₀ shift, σ̇/σ = t/(4σ₀⁴ + t²), Example 2.18 spreading times, Ex 2.19–2.21, continuity derivation, Ex 2.23, wrap-around 0.159, ⟨sin(k dx)⟩ factor, lattice velocity and Example 2.26 0.67% + 0.125%, Ex 2.25 h < 0.0355, Ex 2.26 alias −58.68.)

## Chapter 1 (01-planck-and-photons.md)

No findings. Checked: mode counting and g(ν), Example 1.1 R ≈ 1700, Example 1.3 RJ energies and aT⁴, Ex 1.2 (1.065 × 10¹⁷ modes, 72,000×), Planck mean energy and limits, Example 1.5 (249 nm), X = (3π⁴/15)^{1/3} = 2.6908, Ex 1.5–1.6 (x = 0.1877, 10.66 GHz), Wien root and Lambert-W form, b, Ex 1.7 and 1.9 (B_ν peaks 883 nm, 17.0 μm, factor 5.60), σ and solar luminosity, photoelectric numbers and Millikan fit (5 points for φ = 3 eV), Ex 1.10–1.15, de Broglie and relativistic wavelengths (Ex 1.16–1.18, 20.75 keV), Davisson–Germer 50.9° and 32.54 eV, He and C₆₀ wavelengths, phase/group velocities (Ex 1.21 v_g = 0.5482c, v_p = 1.8241c), two-slit numbers, sinc² heights, ½ + 1/π, Tonomura 50 keV, thermal wavelengths (Example 1.28), Ex 1.26 N = 37, Ex 1.27. The Rayleigh/Jeans attribution is the corrected one; Example 1.21 is the 100 eV electron that Ch 2 cites (known item: consistent, Ch 2's 1 eV numbers scale correctly).

## Introduction (00-introduction.md)

### B-25  [cross-ref] [severity: imprecise] [confidence: high]
File: 00-introduction.md, many places outside the roadmap: lines 94–95, 100–102, 111–125, 188–193, 199–242 (Part I–IV and the "four ideas" list), 436–463 (reading paths), 481, 490, 495–505, 563–564, 583–586, 690–726, 738–751
Text: e.g. "Chapter 10 derives both, and Chapter 11 gets within a few percent…"; "bound states in wells (Chapter 4), tunnelling through barriers (Chapter 6)"; "The ladder operators of the oscillator in Chapter 5 come back as the angular-momentum ladders of Chapter 9"
Problem: the roadmap headings are now linked (known item done), but every other "Chapter N" in the Introduction is plain text, while the Introduction's own "References" section (line 835) says "References inside this book are links". (The dependency table and "Chapters 1–5" style ranges may reasonably stay plain; running prose references should be links.)
Fix: link the first mention of each chapter in each paragraph, e.g. "[Chapter 10](10-hydrogen.md)", "[Chapter 6](06-tunneling.md)"; for the "Part" headings "([Chapters 1](01-planck-and-photons.md)–[3](03-uncertainty.md))".
Verified: grep for unlinked "Chapter N".

### B-26  [numbers/physics] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Why it matters", Matter itself (lines ~92–95)
Text: "The size of hydrogen is the Bohr radius `a₀ = 0.52917721 Å` … and its binding energy is 13.605693 eV. Chapter 10 derives both"
Problem: 13.605693 eV is the Rydberg energy for an infinitely heavy nucleus; hydrogen's binding energy, which Chapter 10 (Example 10.13) derives and the roadmap itself quotes (line 377), is 13.598287 eV.
Fix: "…and its binding energy is 13.6 eV (13.605693 eV for an infinitely heavy nucleus, 13.598287 eV with the proton's motion). [Chapter 10](10-hydrogen.md) derives both".
Verified: Example 10.13 output; roadmap line 377.

### B-27  [cross-ref/consistency] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, "Dependencies between chapters" table and text (lines ~421–440)
Text: "| 12 Identical particles, Bell | 7, 8, (3), (4) | (none) |"; "| 11 Approximation methods | 5, 7, 9, 10 | (none) |"; "| 6 Scattering, tunneling | 2, 4 | (none) |"; "Chapter 12 can follow Chapter 8 directly."
Problem: Chapter 12's own opening says it draws on "`s(s + 1)` from [Chapter 9] and perturbation theory from [Chapter 11]" (§12.2.2 uses §9.1.2 and first-order perturbation theory §11.1.1 for J ± K). Chapter 11's opening names "the wells of Chapter 4" (tilted box, square box), and §11.4.2 uses the WKB tail of §6.4.2. So the table omits (9), (11) for Ch 12, (4), (6) for Ch 11, and Ch 6, 9 and 11 are "used by" more than listed.
Fix: Ch 12 row "7, 8, (3), (4), (9), (11)"; Ch 11 row "5, 7, 9, 10, (4), (6)"; "Used by" of 6 → "(11)", of 9 → "10, 11, (12)", of 11 → "(12)"; and "Chapter 12 can follow Chapter 8 directly, borrowing `s(s + 1)` from §9.1.2 and the first-order energy shift from §11.1.1."
Verified: read the openings of Ch 11 and Ch 12 and the cited sections; link scan per chapter.

### B-28  [consistency] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, "References" (line ~842); also 03-uncertainty.md §3.4.3 (line ~995)
Text: "The topics this book leaves for later (density operators, the addition of angular momenta, …) are said to belong to "a second course"."; Ch 3: "(A second course makes ensembles precise as density operators.)"
Problem: the book does introduce density matrices: §8.3.2 ("Mixed States Inside the Ball", ρ = (1 + r·σ)/2, purity) and all of §12.3.3 (reduced density matrices, partial trace, purity, mixed vs superposed). Saying density operators are left for later contradicts this (Ch 8 itself words it as "A second course develops density matrices fully").
Fix: Intro: "(density operators beyond the spin and reduced density matrices of Chapters 8 and 12, the general addition of angular momenta, …)"; Ch 3: "([§8.3.2](08-spin.md#832-measuring-along-an-arbitrary-axis) and [§12.3.3](12-entanglement-and-bell.md#1233-density-matrices-and-the-partial-trace) describe ensembles by density matrices.)"
Verified: read §8.3.2 and §12.3.3.

### B-29  [physics] [severity: imprecise] [confidence: high]
File: 00-introduction.md, roadmap Chapter 6 (lines ~333–334)
Text: "The WKB estimate `e^{−2∫κ dx}` gets the exponent right but misses a prefactor that tends to 4 for a thick rectangular barrier."
Problem: the missing prefactor is `16E(V₀ − E)/V₀²` (Ch 6 §6.3.1 and the table in §6.4.2); it equals 4 only at `E = V₀/2`, the case of Example 6.21.
Fix: "…misses a prefactor, `16E(V₀ − E)/V₀²` for a thick rectangular barrier (4 at half the barrier height)."
Verified: Ch 6 thick-barrier formula and Example 6.21.

(Intro checks that passed: all roadmap numbers against the chapters' outputs (1.00502/1.71828/2202.5, 2.6908 < 2.821, b, 543.8 nm, 0.1226 nm, 50.9°, 29.9 fs, ~10⁶ years, 9.921, 0.568ħ, 13.6%, 54.6×, 0.3%, |t|² = 1.37/T = 0.97, 2.2%, 8.8 per Å, 80% at 1.118Ω, Larmor ratios, 17.5°, −13.598287 eV, 7.4 meV, 656.470/656.288 nm, 48×, series coefficients, 2.0%, helium chain, rms 0.20/0.32/0.41 L); theory scorecard 339/339 (ran it); CHECK_CLOSE tolerance rule and final-line format match book_check.py; NumPy 2.4.6 / SciPy 1.17.1 / Python 3.11 in the venv; sister-book section numbers (§2.3–2.4, §11.x, §12.x) all exist in computational-physics/book with the stated topics.)

## Markdown (all files)

### B-30  [language/markdown] [severity: typo] [confidence: high]
File: 08-spin.md, table "Mixtures and superpositions" (lines 615 and 617)
Text: "| | 50/50 mixture of `|+z⟩` and `|−z⟩` | superposition `(|+z⟩ + |−z⟩)/√2` |" and "| each atom is | up or down, we don't know which | in one definite state, `|+x⟩` |"
Problem: a `|` inside backticks in a table cell splits the cell in GitHub-flavoured Markdown (the course-errors note on the Introduction); these rows will render with extra columns.
Fix: escape the bars inside the code spans as `\|` (e.g. `` `\|+z⟩` ``), which GFM renders as a literal bar inside table cells; check the PDF pipeline treats `\|` the same, or write the kets without code formatting in this table.
Verified: scripted scan of every table row for `|` inside code spans (only these two rows in the book).

(Other scans: no doubled words outside formulas, no `$…$` LaTeX, no unbalanced backticks except a deliberate two-line code span in the Introduction lines 650–651.)

