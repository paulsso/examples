# Proofreader B — quantum-field-theory book

## Summary

27 findings (B-1 … B-27). Read in order 12 → 1, then the Introduction; also read BOOKS.md and skimmed THEORY.md, qft.py and the sister-book sections cited.

| category | error | imprecise | typo | total |
|---|---|---|---|---|
| 1 physics / math | 3 (B-6, B-7, B-23) | 4 (B-2, B-5, B-8, B-13) | – | 7 |
| 2 numbers (incl. known item B-4) | – | 4 (B-3, B-4, B-18, B-24) | 1 (B-17) | 5 |
| 3 cross-references | 1 (B-14) | – | 6 (B-1, B-9, B-16, B-19, B-21, B-25) | 7 |
| 4 consistency across chapters | – | 4 (B-10, B-11, B-12, B-22) | 1 (B-26) | 5 |
| 5 citations | – | 1 (B-15) | – | 1 |
| 6 language / format | – | – | 2 (B-20, B-27) | 2 |
| total | 4 | 13 | 10 | 27 |

Five most serious:
1. B-6 (Ch 10, Ex. 10.19): the Bhabha cross term is written ¼e⁴·2·(−η)(−8u²)/(st), which gives −4e⁴u²/(st), the opposite of the stated (and correct) +4e⁴u²/(st); should be η, not −η. Checked by summing A·B* over spinors (= −8u²).
2. B-7 (Ch 10, §10.4.2 crossing): moves the outgoing μ⁻ to the initial state "as a μ⁻", violating the crossing rule stated two sentences earlier; the reaction obtained is e⁻μ⁺ → e⁻μ⁺ (same |M|², so numbers survive).
3. B-23 (Ch 1 §1.4.3 and Intro): "below Δx = 1/m, Δp exceeds m" / "within ƛ takes Δp ≳ m": with Δp ≥ 1/(2Δx) it is m/2 at Δx = 1/m, as Ch 1's own line 97 and Example 1.23 say.
4. B-2 (Ch 12, top-quark shadow): "Δr ⊃ −(c²/s²)Δρ … raising m_W" is only true with the on-shell s² = 1 − m_W²/m_Z² solved self-consistently (as ch12.py does); with the chapter's fixed s² = 0.2311 the same formula lowers m_W to 78.75 GeV. The text never says so.
5. B-14 (Ch 6, Example 6.25): radial_fourier_3d is attributed to §1.3.2 (Causality in Quantum Theory); it is introduced in §1.4.2 (Ch 8 cites it correctly).
Also notable: B-22 (Chs 8, 9, 12 reintroduce the Noether-current sign mismatch that course-errors.md records and Ch 2 fixed), B-12 (Ch 10 uses b/d for electron/positron where Chs 7 and 9 use a/b), B-13 (Coulomb-gauge condition ∇²λ = −∇·A has the wrong sign for the chapter's own A_μ → A_μ + ∂_μλ).

proof-known.md items: Intro links (partly done; plural refs remain, B-25); conventions (γ⁵, ε^{0123} = +1, −4iε trace, metric, ūu = 2m) consistent in every chapter that uses them; sequel name used everywhere except Ch 12 line 898 (B-27); sign of e (B-10, B-11); Ch 10 bare Chapters 3/7 (B-9); Ch 6 bare Chapters 3/4/7 (B-16) and P&S sections (4.5 and 10.2 right; 4.7 should be 4.7–4.8, B-15); Ch 3 bare and chapter-level links (B-19; Ch 3 still links Chapters 8 and 11 only at chapter level, lines 443 and 920); Ch 12 Example 12.6 noise rows (still open, B-4).
course-errors.md items: every chapter that restates a corrected fact uses the corrected version (Ch 1 Δp bound, Ch 2 current sign, Ch 3 next lattice term, Ch 4 grid h and the ε < 0 bug, Ch 5 S_14/S_15 and 1 − 3/(16n), Ch 6 seed 5 and rapidity 0.6, Ch 7 "faithful", Ch 8 no-surface-term reasoning, Ch 9 "misses by 2r", Ch 11 0.149 resummed, Ch 12 ξ = √2/m_h), with the two exceptions noted in B-18 (Ch 5's "best partial sum" label) and B-22 (Noether sign in Chs 8, 9, 12).

Scripts: B-work/links.py (anchors), B-work/bare.py (unlinked refs), B-work/bhabha_int.py (B-6). All intra-book links resolve.


Reading order: 12, 11, …, 01, 00.

## Chapter 12 — 12-symmetry-breaking.md

### B-1  [cross-ref] [severity: typo] [confidence: high]
File: 12-symmetry-breaking.md, lines 98, 456, 597, 702
Text: "Section 12.1.3 meets the tension…", "the O(2) hat of Section 12.1", "The proof of Section 12.2.1 assumed", "with the inputs of Section 12.4.3"
Problem: bare unlinked in-book references (book rule: every reference to this book is a link, written §N.k).
Fix: "[§12.1.3](#1213-infinite-volume-and-the-choice-of-vacuum)", "[§12.1](#121-hidden-symmetry)", "[§12.2.1](#1221-the-theorem-at-tree-level)", "[§12.4.3](#1243-numbers-from-three-inputs)".
Verified: grep for unlinked "Section N.k"; anchors generated from the headings.

### B-2  [physics] [severity: imprecise] [confidence: high]
File: 12-symmetry-breaking.md, §12.4.3 "The Top Quark's Shadow" (line ~888)
Text: "In `m_W² = πα/(√2G_F sin²θ_W (1 − Δr))` it enters as `Δr ⊃ −(cos²θ_W/sin²θ_W)Δρ`, raising `m_W`."
Problem: with the sin²θ_W used so far in the chapter (0.2311, fixed from the couplings), a negative Δr makes 1 − Δr > 1 and LOWERS m_W (79.96 → 78.75 GeV). The formula raises m_W only because sin²θ_W here is the on-shell 1 − m_W²/m_Z², so the equation m_W²(1 − m_W²/m_Z²) = πα/(√2G_F(1 − Δr)) is solved for m_W (root above m_Z/√2, where the left side decreases). ch12.py's m_w_from_inputs does exactly that, but the text never says so; a reader who plugs in gets the opposite sign.
Fix: "In `m_W²(1 − m_W²/m_Z²) = πα/(√2 G_F (1 − Δr))`, the on-shell form with `sin²θ_W = 1 − m_W²/m_Z²`, it enters as `Δr ⊃ −(cos²θ_W/sin²θ_W)Δρ`; a smaller right-hand side means a larger `m_W` on the physical root, so the top raises `m_W`."
Verified: hand calculation with α = 1/128.9: fixed s² = 0.2311 gives m_W = 79.96/√1.03106 = 78.75 GeV; on-shell quadratic x² − m_Z²x + m_Z²·1433.1 = 0 gives x = 6474.7, m_W = 80.47 GeV (the printed value); read ch12.py lines 60–62, 515–516.

### B-3  [numbers] [severity: imprecise] [confidence: medium]
File: 12-symmetry-breaking.md, §12.1.1, after Example 12.3 (line 98)
Text: "Section 12.1.3 meets the tension 15.08 again as a tunnelling exponent."
Problem: 15.08 is the tension for μ = 2, λ = 0.5. §12.1.3 uses μ = λ = 1, where the tension is 0.9428; 15.08 appears there only as S = Lσ at L = 16, which equals 16 × 0.9428 by numerical coincidence ((2√2/3)·μ³/λ = 16·(2√2/3) in both cases). The sentence suggests the same tension reappears.
Fix: "[§12.1.3](#1213-infinite-volume-and-the-choice-of-vacuum) meets the tension again, as the tunnelling exponent per unit volume."
Verified: (2√2/3)·8/0.5 = 15.085; 16·(2√2/3) = 15.085; Example 12.8 prints S_0 = 0.9428.

### B-4  [known item] [severity: imprecise] [confidence: high]
File: 12-symmetry-breaking.md, Example 12.6 (lines 191–192)
Text: rows "1e-05  2.69e-06  +1.41e-06" and "1e-06  2.33e-04  +7.32e-06"
Problem: proof-known item still open: these digits are rounding noise and platform-dependent; quoted output should print a bound.
Fix: as in proof-known.md (print e.g. "< 1e-05"/"< 1e-03" for the two rows, and adjust the prose "The trends cross…" unchanged).
Verified: the table is still in the chapter as quoted.

Ch 12 other checks (no finding): no language problems found. Checked: all numbers of Examples 12.1–12.26 and Exercises 12.1–12.24 by hand or by the program's exercise output; kink tension and profile; expansion about the vacuum; R_ξ partial fractions; ρ formula for doublet/triplet/septet; Fermi matching; muon-lifetime corrections; Δρ; sister-book sections comp-phys §10.3.2, §1.4.1, Ch. 4, QM §8.1.2, §9.1.3, AQM §5.4.2, §7.4.3, §8.3.3 all exist and fit.)

## Chapter 11 — 11-running-alpha.md

### B-5  [physics] [severity: imprecise] [confidence: medium]
File: 11-running-alpha.md, §11.4 intro (line ~696)
Text: "so every particle's charge is renormalized the same way, by the photon's `Π(0)` alone; that is why an electron and a proton, with very different strong interactions, have exactly opposite charges."
Problem: Z₁ = Z₂ explains why the renormalized charges keep the ratio of the bare charges (radiative corrections, including the proton's strong interactions, cannot spoil it). It does not explain why the charges are opposite in the first place; that is charge quantization, an input. As written the sentence claims more than the Ward identity gives.
Fix: "…by the photon's `Π(0)` alone; that is why an electron and a proton, with very different strong interactions, keep exactly opposite charges once their bare charges are opposite."
Verified: Z₁ = Z₂ argument (P&S §7.4): e = Z₃^{1/2} e₀ for every species; the ratio e_p/e_e = e₀p/e₀e is unchanged, its value is not explained.

Ch 11 other checks (no finding): power counting and Example 11.1/11.2 table (each row's vertex relations); self-energy contraction; Furry trace identity (re-derived with C γ^T C⁻¹); Wick rotation signs and Example 11.5 closed form; cutoff bubble, its expansion (Ex. 11.6) and its ln Λ² slope; d-dimensional bubble and Γ(ε/2) expansion; J(Λ) closed form and its vanishing in d dimensions; tadpole (Ex. 11.8); transverse projector and bubble chain; e² = e₀²/(1 − Π(0)) and Landau pole 10^277.2 GeV; Feynman-parameter identities; Π₂ and its Q ≫ m / Q ≪ m limits, −5/18, 1/140; Uehling delta strength 2/5, ΔE_nS formula, 19/30 = 5/6 − 1/5, 25π/64 correction; running of 1/α and per-lepton shifts 2.39/1.26/0.66; dispersion relation and R_ℓ; Gordon identity; F₂(0) and F₂(−Q²) closed form at Q = m; heavy-lepton insertion and 1/45; muon light insertion 1.0828 + 0.0119; IR cancellation table (Example 11.22) and Sudakov table recomputed by hand; beam radiator angular integrals (8π ln(s/m²) and 4π each); Ex. 11.18 0.1^β − 0.01^β = 0.149 (uses the corrected value from course-errors.md). AQM §9.4.2, §12.3.1, §12.4.3 exist and say what is claimed. Callbacks to §4.3.3, §3.4.2, §3.4.3, §8.3.3, §9.1.2, §9.2.2, §9.3.1, §9.3.3, §9.4.1 re-checked when those chapters are read.

## Chapter 10 — 10-compton-mott-bhabha.md

### B-6  [math] [severity: error] [confidence: high]
File: 10-compton-mott-bhabha.md, Exercise 10.19 answer (line ~720)
Text: "In `¼Σ|M|²` the cross term is `¼e⁴ · 2 · (−η)(−8u²)/(st) = 4e⁴u²/(st)` for `η = −1`"
Problem: with M = e²{A/t + ηB/s}, |M|² ⊃ 2e⁴ Re(η A B*)/(st). With η = −1 and ΣAB* = −8u², ¼e⁴·2·η·(−8u²)/(st) = +4e⁴u²/(st). The written "(−η)" gives (+1)(−8u²) → −4e⁴u²/(st), the opposite of the stated result (and of the −9 in Example 10.21).
Fix: "`¼e⁴ · 2 · η(−8u²)/(st) = 4e⁴u²/(st)` for `η = −1`"
Verified: summed A·B* over the 16 spin states with qft spinors at √s = 10 GeV, cos θ = 0.5, m = 10⁻⁶: ΣAB* = −45000.000 = −8u²; then ¼·2·(−1)(−45000)/(100·(−25)) = −9 = 4u²/(st), the interference in Example 10.21. (Script: B-work/bhabha_int.py.)

### B-7  [physics] [severity: error] [confidence: high]
File: 10-compton-mott-bhabha.md, §10.4.2 "Crossing Symmetry" (line ~755)
Text: "move the positron to the final state as an electron of momentum `p₃′ = −p₂`, and the `μ⁻` to the initial state with momentum `p₂′ = −p₃`. The new reaction is `e⁻μ⁻ → e⁻μ⁻`"
Problem: by the crossing rule stated two sentences earlier, an outgoing μ⁻ moved to the initial state becomes an incoming μ⁺, so this reaction is e⁻μ⁺ → e⁻μ⁺ (outgoing μ⁺(p₄)). Its tree-level |M|² happens to be the same function, so the formula survives, but the particle bookkeeping contradicts the rule. To get e⁻μ⁻ → e⁻μ⁻ one crosses the μ⁺(p₄) instead, which changes the variable map.
Fix: "and the `μ⁺` to the initial state as a `μ⁻` of momentum `p₂′ = −p₄`. The new reaction is `e⁻μ⁻ → e⁻μ⁻`, with the `μ⁻` leaving with `p₃`; the old `s = (p₁ + p₂)²` becomes `(p₁ − p₃′)² = t′`, the old `u = (p₁ − p₄)²` becomes `s′`, and the old `t` becomes `u′`. So ¼Σ|M|² = 2e⁴(t² + u²)/s² → 2e⁴(s′² + u′²)/t′²." (Then the later sentence "e⁻μ⁻ → e⁻μ⁻ where t > 0 and s < 0" should read "where s > 0, t < 0 of the old variables… " — simplest: "lives where the old u > 0".) Alternative minimal fix: call the crossed reaction e⁻μ⁺ → e⁻μ⁺ and add "which at tree level has the same ¼Σ|M|² as e⁻μ⁻ → e⁻μ⁻ (the formula is symmetric in s′ ↔ u′)".
Verified: crossing rule as stated in the chapter (incoming particle p ↔ outgoing antiparticle −p); recomputed the invariants for both assignments; 2(s²+u²)/t² is symmetric under s ↔ u, which is why Example 10.23's numbers still agree.

### B-8  [physics] [severity: imprecise] [confidence: medium]
File: 10-compton-mott-bhabha.md, §10.2.1 (line ~199)
Text: "The uncertainty principle permits either loan for a time of order `1/|q² − m²|`"
Problem: dimensionally wrong: 1/|q² − m²| is a length squared (GeV⁻²), not a time. The energy imbalance of an off-shell line is |q⁰ − E_q| ≈ |q² − m²|/(2E_q).
Fix: "for a time of order `2E/|q² − m²|`, the inverse of its energy imbalance" (or "for a time inversely proportional to `|q² − m²|`").
Verified: dimensional analysis in natural units; q² − m² = (q⁰ − E_q)(q⁰ + E_q).

### B-9  [cross-ref] [severity: typo] [confidence: high]
File: 10-compton-mott-bhabha.md, lines 7, 285, 523, 673, 675
Text: "of Chapter 7", "(Chapter 7)", "chosen in Chapter 3", "of Chapter 3 commuted", "from Chapter 7"
Problem: bare unlinked chapter references (also in proof-known.md; still open).
Fix: link them: [Chapter 7](07-dirac-field.md) (or the exact sections: completeness relations §7.2.x, Jordan–Wigner §7.3.x), [Chapter 3](03-canonical-quantization.md) (normalization ⟨p|q⟩ = 2E(2π)³δ³ is in §3.3.x).
Verified: grep for unlinked references.

Ch 10 other checks (no finding): Compton kinematics and Examples 10.1–10.3 by hand (ω′, edges, backscatter); Ex. 10.1–10.2; three lengths; Thomson derivation in HL units (Larmor e²a²/16π², flux E₀²/2); σ_T in GeV⁻² and ratio to σ_μμ; Ex. 10.4–10.5 (Z⁴/A² ≈ 10³ for gold); Compton amplitude and both Ward-identity contractions (s and u channel, and Ex. 10.7 for the outgoing photon); polarization sum argument; P&S §5.5 citation; trace result and its rest-frame reduction; lab-frame Jacobian mω/(ω′E′) and assembly to Klein–Nishina; back/forward formula; total cross section substitution, small-k cancellation estimate, series 1 − 2k + 26k²/5 − 133k³/10; high-energy asymptote; water attenuation numbers; Mott: Fourier transform, static-source dσ/dΩ = |M|²/16π², Born correspondence, spinless Rutherford and its NR limit and (2E/(E+m))² factor, gold numbers, recoil 0.99458, |q| = 7.17 fm⁻¹; spin trace; helicity spinors and flip/no-flip split; Bhabha kinematics, Fermi sign, Example 10.21/10.22 terms, Ex. 10.18 Møller, Ex. 10.20 0.46654 nb/sr; small-angle limit 16α²/(sθ⁴), luminometer 89.13 nb, Ex. 10.22–10.23. Sister refs QM §1.2.2, CP §1.2.2, AQM §6.2.1, §6.2.2, §12.2.3 verified.

## Chapter 9 — 09-qed-tree-level.md

### B-10  [consistency] [severity: imprecise] [confidence: high]
File: 09-qed-tree-level.md, §9.1.1 (line ~42)
Text: "Here `e` is the electron's charge, `e = −|e|` as in Peskin and Schroeder (1995); … so `e = √(4πα) = 0.3028`."
Problem: the same sentence declares e negative and then gives it the positive value 0.3028 (Example 9.1 also prints "e = sqrt(4 pi alpha) = 0.30282212").
Fix: "so `|e| = √(4πα) = 0.3028`" (and, if the program line is touched, "|e| = sqrt(4 pi alpha)").
Verified: read the sentence; α = e²/4π fixes only |e|.

### B-11  [consistency] [severity: imprecise] [confidence: medium]
File: 10-compton-mott-bhabha.md, line 9 (against 09-qed-tree-level.md §9.1.1)
Text (Ch 10): "As in [§9.1.1], `e` is the electron's charge, of either sign by convention, since only `e²` appears at tree level"
Problem: §9.1.1 fixes the sign, e = −|e|. "Of either sign by convention" contradicts the "As in §9.1.1" it cites (proof-known item: Ch 10 should follow §9.1.1).
Fix: "As in [§9.1.1](…), `e` is the electron's charge, `e = −|e|`; only `e²` appears at tree level, and `α = e²/4π`."
Verified: compared the two sentences.

### B-12  [consistency] [severity: imprecise] [confidence: high]
File: 10-compton-mott-bhabha.md, §10.4.1 "Where the Minus Sign Comes From" and Example 10.20 (lines ~671–681), against 07-dirac-field.md §7.4.1 and 09-qed-tree-level.md §9.1.2
Text (Ch 10): "The field `ψ` contains `b` (destroy an electron) and `d†` (create a positron), and `ψ̄` contains `b†` and `d`."
Problem: Chapter 7 (line 703: ψ = Σ(a u e^{−ipx} + b† v e^{ipx})) and Chapter 9 (§9.1.2: "ψ ⊃ a u e^{−ip·x} + b†v e^{ip·x}") use `a` for electrons and `b` for positrons. In Chapter 10 `b` means the electron operator, the opposite of the positron meaning it had two chapters earlier. A reader following the callbacks gets the operator roles crossed.
Fix: rename in Ch 10 to the book's `a` (electron) and `b` (positron): "`ψ` contains `a` (destroy an electron) and `b†` (create a positron) … The t-channel uses `a₃†a₁` at one vertex and `b₂b₄†` … `−b₄†b₂` … `a₃†b₄†` … `b₂a₁` … initial state `a₁†b₂†|0⟩` … final `a₃†b₄†|0⟩`", and the same in Example 10.20's printed labels (program change).
Verified: grep of 07-dirac-field.md lines 703, 750; 09 line 124; 10 lines 671–681.

Ch 9 other checks (no finding): gauge transformation of D_μ and Ex. 9.1; Ex. 9.2 (−14.40 eV); Ex. 9.3 ūγu = v̄γv = 2p; second-order Dyson term and 1/2! cancellation; Wick contraction, phases and iM → M = (e²/s)[…][…]; fermion propagator identity; loop sign argument and Ex. 9.5 (seven exchanges); Example 9.6 J_z and helicity bookkeeping, Ex. 9.7; Ward identity q·j = 0; kinematics and Example 9.8 numbers; Ex. 9.8; Example 9.9 row sums 2.72 and m_e²/s ≈ 6.5e-10; conjugate chain; trace theorems incl. Tr γ⁰γ¹γ²γ³γ⁵ = −4i with γ⁵ = iγ⁰γ¹γ²γ³, ε^{0123} = +1 (matches the Introduction); electron tensor and the full contraction (re-derived term by term); massless limit; the shortcut (1 − r/2)² + (1 − r)c² and "misses by about 2r" (uses the corrected statement from course-errors.md); Ex. 9.13; dσ/dΩ and σ, 86.85 nb GeV², Ex. 9.15–9.17; chirality projectors and α^i = γ⁵Σ^i; helicity amplitudes and d¹ functions; threshold integral and Examples 9.21–9.22, Ex. 9.20–9.22; R values; QCD factor 1 + α_s/π = 1 + (3/4)C_F α_s/π; Sommerfeld X = πα/β; Z coupling, ρ(s), A_FB leading formula (re-derived) and Example 9.27 leading column; Ex. 9.25–9.26. Sister refs AQM §12.2.1, §6.3.3 (threshold law), QM §9.1.3 (rotations e^{−iϑJ}) verified.

## Chapter 8 — 08-photons.md

### B-13  [math] [severity: imprecise] [confidence: high]
File: 08-photons.md, §8.2.1 intro (line ~294)
Text: "if `∇·A ≠ 0`, a gauge transformation with `∇²λ = −∇·A` removes the divergence."
Problem: the chapter's gauge transformation is `A_μ → A_μ + ∂_μλ` (§8.1.2, line 129). With A_i = −A^i that is A → A − ∇λ for the 3-vector, so ∇·A′ = ∇·A − ∇²λ, which vanishes for ∇²λ = +∇·A. The stated sign doubles the divergence instead of removing it.
Fix: "a gauge transformation with `∇²λ = ∇·A` removes the divergence."
Verified: A^i = −A_i ⇒ A′^i = A^i − ∂_iλ; ∇·A′ = ∇·A − ∇²λ.

Ch 8 other checks (no finding): F components and invariants with ε^{0123} = +1 (F F̃ = −4E·B re-derived), Example 8.1 numbers; HL charge and Coulomb energies; Euler–Lagrange derivation; plane-wave ∂F; Bianchi (Ex. 8.2); π^μ = −F^{0μ}; Proca (Ex. 8.5); covariant derivative, [D,D] = ieF, Example 8.8 F_xz; QED Lagrangian; Ex. 8.8 current and seagull term; Coulomb-gauge A⁰; Gaussian cloud and Ex. 8.10 enclosed charge; helicity (k̂·S)v = i k̂ × v and ε_± eigenvalues; Ex. 8.9; transverse commutator sign; laser photons (Example 8.14), Λ⁴/8π² and Example 8.15 (6240.6 J/m³ vs 4.33e-4 J/m³); FM photons; gauge-fixing total-derivative identity; Gram matrices and Ex. 8.15–8.17; Ward identity and −g rule, Example 8.21 columns (−2c Re M⁰ − c² + phys at c = 3 → 12.0876); propagator inverse coefficient identity and Example 8.22 D_00, D_11; Coulomb-gauge propagator combining to −J₁·J₂/k² (re-derived using k⁰J⁰ = k·J); Ex. 8.22; 1D Casimir expansion incl. t⁴/6048; mode counts Ω/24 and −Ω²/(8π) + Ω/48 (re-derived from the closed sums); f(n) closed form; Ex. 8.23 dim-reg integral −κ³/(6π) and ζ(−3) = 1/120; Euler–Maclaurin ingredients f‴(0), f⁽⁵⁾(0) and the B₄, B₆ terms; bulk 3a/(π²δ⁴); a = 2 correction π⁴δ²/(5040·32); SI numbers (0.4334 nJ/m², 1.3001 mPa, 1.283 atm at 10 nm); PFA force π³ħcR/(360a³) and Example 8.30; λ_p = 137.8 nm; Ex. 8.27–8.29. The "no surface term" sentence uses the corrected reasoning from course-errors.md. Sister refs QM §1.1.1, §1.2.2, §5.1.3, AQM §4.4.2, §5.3.1, §5.4.2, CP §1.3.2 verified. Callbacks to §3.4.2 ("lattice cutoff and zeta-function regularization gave the same number") and §3.4.3 ("boundary energy −1/(2a)") checked when reading Ch 3.

## Chapter 7 — 07-dirac-field.md

No findings of substance. (Ch 10's notation clash with this chapter's a/b operators is B-12.)

Ch 7 checks: Clifford algebra from squaring the Dirac operator; (γ⁵)² = 1 swap count; p·q = 4.497691, E = √2.43; Lorentz-algebra commutator and S^{ij}, S^{0i} (Hermiticity, Ex. 7.3); boost S = cosh(η/2) + α_x sinh(η/2) and Example 7.5/7.6 numbers (1.004135, 0.606867, 2m cosh η = 2.00827, sinh 0.7 = 0.758584); Ex. 7.4 (1 − e^{−η}); "no faithful finite-dimensional unitary representation" (uses the corrected wording from course-errors.md); 2π rotation and interference (1 + cos(θ/2))/2; Hamiltonian density (Ex. 7.7); Ex. 7.8 ℒ − ℒ* = i∂(ψ̄γψ); Noether current with δψ = −iαψ; u, v spinor entries (recomputed u(p,0), v(p,0) components), ūv = 0; helicity/chirality fraction (E + h|p|)/2E re-derived and Example 7.14 numbers; Ex. 7.10 6.528e-8; Λ± projectors; Example 7.16 traces 17.939006 and 6.899006 and Ex. 7.11–7.13; 40 non-zero four-gamma traces (4 + 36); contraction identities; γ⁵ trace sign and ε_{0123} = −1 (Ex. 7.15); charge conjugation steps, C^T = −C, C² = −1, Cψ̄^T = iγ²ψ*; parity on u and v; ψ̄ψ = 1.12 in Example 7.22; Weyl blocks and Ex. 7.17; mode-expansion H, commutator failure and Example 7.25; Ex. 7.18 (−2.1059691) and 7.19 ({ψ, ψ†} = δ³); six-mode sea, Ex. 7.20, Ex. 7.21 (−4.8108807); antiparticle spin bookkeeping; anticommutator = (i∂̸ + m)[D(x−y) − D(y−x)], timelike limit +i m J₁(mσ)/(4πσ) (sign checked against the standard Pauli–Jordan function), Example 7.24's 2.2 = 2|p_z| recomputed; Ex. 7.22 identity. Sister refs AQM §12.2.1, §12.2.3 (2π sign stated there), §12.4, QM §8.4.3 verified. Citations (Rauch et al. 1975 Phys. Lett. A; Werner et al. 1975 PRL; Jordan–Wigner 1928; Streater–Wightman 1964) look right.

## Chapter 6 — 06-scattering.md

### B-14  [cross-ref] [severity: error] [confidence: high]
File: 06-scattering.md, Example 6.25 (line ~914)
Text: "with the module's `radial_fourier_3d`, the Gauss–Legendre routine of [§1.3.2](01-why-fields.md#132-causality-in-quantum-theory)"
Problem: §1.3.2 (Causality in Quantum Theory) does not introduce `radial_fourier_3d`. Chapter 1 shows the routine ("does the last integral by Gauss–Legendre quadrature on panels", line 675) in §1.4.2, A Particle Outside Its Light Cone; Ch 8 (Example 8.10) correctly cites §1.4.2 for the same function.
Fix: "[§1.4.2](01-why-fields.md#142-a-particle-outside-its-light-cone)".
Verified: grep of 01-why-fields.md: headings §1.3.2 at line 501, §1.4.1 at 584, §1.4.2 at 659; `radial_fourier_3d` appears at lines 619 and 675 only.

### B-15  [citation] [severity: imprecise] [confidence: medium]
File: 06-scattering.md, §6.4.1 end of "The Yukawa Potential from t-Channel Exchange" (line ~912)
Text: "Scalar exchange between like particles always attracts, whereas vector exchange, as by the photon, repels like charges (Peskin and Schroeder 1995, Section 4.7)."
Problem: P&S §4.7 (Feynman Rules for Fermions) ends with the Yukawa potential (attraction). The repulsion of like charges by vector exchange is the "Coulomb potential" part of §4.8 (Feynman Rules for Quantum Electrodynamics). (proof-known asks to verify the P&S section numbers: 4.5 for cross sections from wave packets is right; 10.2 for the one-loop φ⁴ amplitude, Renormalized Perturbation Theory, is right.)
Fix: "(Peskin and Schroeder 1995, Sections 4.7 and 4.8)."
Verified: from memory of P&S's table of contents; confidence medium.

### B-16  [cross-ref] [severity: typo] [confidence: high]
File: 06-scattering.md, lines 9 (×2), 40, 244, 287, 298
Text: "normalized as in Chapter 3", "spinors enter in Chapter 7", "states … of Chapter 3", "The `iε` of Chapter 4", "Chapter 4 found", "the small friction of Chapter 4"
Problem: bare chapter references (proof-known item, still open).
Fix: link: [Chapter 3](03-canonical-quantization.md#331-the-vacuum-and-one-particle-states) (twice), [Chapter 7](07-dirac-field.md), [Chapter 4](04-propagators.md#433-feynmans-reading-and-the-vacuum) (iε / friction), [Chapter 4](04-propagators.md#432-retarded-feynman-and-advanced) (D̃_F).
Verified: grep.

### B-17  [numbers] [severity: typo] [confidence: medium]
File: 06-scattering.md, Exercise 6.22 answer (line ~828)
Text: "between the two momenta `s` changes by `1.0 × 10⁻⁴` and `|p_f|` by `−0.7 × 10⁻⁴`, relative, and the two nearly cancel."
Problem: s = 4(1 + |p_i|²) and |p_f|² = 0.75 + |p_i|² move in the same direction between |p_i| = 0.001 and 0.01 (both up by 1.0e-4 and 0.67e-4 going to 0.01, both down going to 0.001). The opposite signs are wrong; in σ ∝ |p_f|/s they enter with opposite powers, which is why they partly cancel (net 3.3e-5 → 10.0003).
Fix: "between the two momenta `s` changes by `1.0 × 10⁻⁴` and `|p_f|` by `0.7 × 10⁻⁴`, relative, in the same direction; since `σ ∝ |p_f|/s` the two nearly cancel."
Verified: s(0.01)/s(0.001) − 1 = 0.99e-4; |p_f|(0.01)/|p_f|(0.001) − 1 = ½·0.99e-4/0.75 = 0.66e-4; 10(1 + 0.99e-4 − 0.66e-4) = 10.0003.

Ch 6 other checks (no finding): Example 6.1 scales; boost Jacobian E′/E; Ex. 6.1–6.2; pulse S-matrix θ = gτ√π, first-order line, FWHM 4√ln2/τ, area 2π; [M] = 4 − n table; Ex. 6.3–6.5; unitarity relation and Example 6.6; optical theorem Im M = 2E|p|σ; one-loop φ⁴ (P&S eq. 10.24 form, sign of M), Im V = −β/(32π), Example 6.7 at √s = 2.5; Ex. 6.6–6.7; retarded poles (Ex. 6.8); spectral sum rule 2c/27 and c = 3.375; LSZ time integral; Example 6.10 transient (|·| = 0.137279); 105/24 contractions; 10395, 576 per bubble, S = 2; pole mass and Z (Example 6.13), Ex. 6.13 root 0.102084; box normalization and P/T; flux factor in CM and Example 6.15 (189.8315); decay widths and lifetimes (Example 6.16, Ex. 6.15–6.17); Källén λ = 8064, |p*| = 4.489989; equal-mass phase space β/(8π); dσ/dΩ and dσ/dt; Example 6.24 (99 GeV², 2σ); Yukawa from t-channel incl. Ṽ = −M/(4m₁m₂); φ⁴ σ = λ²/(32πs), sσ = 3873.23 GeV² nb; Example 6.22 threshold √3/2/(64π); Ex. 6.23 1/(12πs); Example 6.29 |M|² at cos 0; Ex. 6.28–6.30. Book states seed 5 and the boost rapidity 0.6 explicitly (resolves the course-errors notes). Sister refs AQM §4.1.2, §4.2.2, §4.3.1, §6.2.1, §6.3.2, §6.3.3, QM §12.1.1 verified.

## Chapter 5 — 05-feynman-diagrams.md

### B-18  [numbers] [severity: imprecise] [confidence: medium]
File: 05-feynman-diagrams.md, Example 5.27 output and the sentence before it (lines ~928, 936)
Text: "best partial sum S_(n*-1) = S_14: error 2.25e-08;  S_15: error 2.18e-08"
Problem: the line calls S_14 the "best" partial sum while printing a smaller error for S_15 on the same line; Example 5.28's table then gives the best error at λ = 0.1 as 2.177e-08 at N = 15. This is the course-errors item (THEORY's "best N = 15" vs phi4_optimal_truncation returning S_14) surfacing as an internal inconsistency in the book's own output.
Fix: in ch05.py print "partial sum before the smallest term, S_(n*-1) = S_14: error 2.25e-08;  S_15: error 2.18e-08 (the best)" and keep the prose ("the partial sums on both sides of the smallest term are good to about half of it"), which is right.
Verified: Example 5.26 (N = 15: 2.18e-08) and Example 5.28 (best 2.177e-08 at N = 15).

Ch 5 other checks (no finding): coupling dimensions and zeros at d = 2n/(n − 2); Ex. 5.2 equation of motion (−(λ/3!)φ³); Dyson second-order term and Example 5.3 (J̃ = 0.76017, N̄ = 0.28893, e^{−N̄} = 0.74906, Re A = −0.14447), Ex. 5.4; commutator [x_I(t₁), x_I(t₂)] = −i sin(ω(t₁ − t₂))/ω; Gell-Mann–Low projection; Example 5.5 factors 98.4 and 112; Example 5.6 overlap term 6.6e-5/T and −6.6e-4/T; Ex. 5.6 phase −4.44 rad and −0.011; normal ordering identity and 0.75; contraction = D_F; Example 5.9 "1.7 + 1.8 = 0.4 + 3.1"; ⟨2|:xx:|0⟩ = √2 e^{iω(t_k+t_l)}/(2ω); contraction counts (7 diagrams at n = 3, 44 at n = 2, E = 4), 19!! = 654 729 075, 27!! ≈ 2.1e14; first-order two-point 12/3 contractions; 1D tadpole −λ/(16ω⁴) in real and imaginary time; L = V − E/2 + 1; S for double scoop, tadpoles, sunset (288/288/192); Example 5.18 sum 105/128; Example 5.19 coefficients and the λ⁴ estimate; ΔE₁ = λ/32, ΔE₂ = −7λ²/1536 = −21g²/8 (matches QM §11.2.1); W₃ = −11/96 and the four bubbles; [λ] = 3 in 0+1 D; Bessel closed form via both substitutions (Ex. 5.20); c₄ = 25025/98304; Stirling estimate, exact ratio 2n/3 − 2/3 + 1/(8n), correction 1 − 3/(16n) (uses the corrected statement from course-errors.md); Example 5.25 barrier e^{−15}; Example 5.28 and Ex. 5.23–5.24. The text acknowledges mode_propagator_numeric failing at ε ≤ 1e-4 (course-errors item). Sister refs AQM §4.1.1, §4.1.2, §8.3, QM §5.3, §11.2, §11.2.1, §11.2.2 verified. Callback to §4.4.1 for the one-mode G_F checked with Ch 4.

## Chapter 4 — 04-propagators.md

No findings.

Ch 4 checks: grid h = 12/601 = 0.01997 (uses the corrected value from course-errors.md); one-mode correlator and Ex. 4.3 error budget (h²/8 from QM §5.4.1's 1 − h²(2n²+2n+1)/32; 4.5e-5 + 1.0e-5 = 5.6e-5); invariant measure and Example 4.2 (p′_x = 0.95340, E′ = 2.16966; boost sign as in course-errors note); angular integral and D = mK₁(mr)/(4π²r); Abel limit r/(r² + ε²) and p/E − 1 expansion; Example 4.5 ratios; small-x and Hankel series of K₁ (Ex. 4.4–4.5); Example 4.6 boost (rapidity atanh(−½)); U = 2i∂_tD and its K₂ closed form (Ex. 4.7); lattice correlator ⟨φφ⟩ = K^{−1/2}/(2a) and K₀/(2π), Ex. 4.9; commutator c-number, Example 4.9 ((3cos1)/2), rotation reversing a spacelike interval, Λ⁰₀ = 5/3, Ex. 4.11 v = 4/5; Cauchy–Schwarz bound; Ex. 4.10, 4.12; complex-field particle/antiparticle split, Example 4.12; C_ε ≈ −εU and Ex. 4.14 (ratio 91); boundary values s → ±iσ, Hankel identities K₁(±ix) (checked against DLMF 10.27.8), C = i m J₁/(4πσ); massless δ-function −(i/2π)sgn(t)δ(t² − r²) via Sokhotski–Plemelj; Ex. 4.18 closed form at ε = 0.05 (−0.0770466); Ex. 4.16; Green's-function jump −i; G_R − G_A, G_F − G_R; Ex. 4.20; principal value = i Im G_F and table; Ex. 4.21–4.23; D_F(x²) invariant form; coherent-state vacuum weight exp(−|α|²e^{−2εT}), Ex. 4.25 εT = 2.647; Wick rotation and Ex. 4.26; ω′ real/imaginary parts and ε²/(8ω³); dG_F/dε at t = 2 (0.4353978 + 0.3506120i); Ex. 4.27–4.31 (anti-Feynman = −G_F*; the module bug for ε < 0 is stated openly, matching course-errors.md). Sister refs QM Ch. 5, §5.1.2, §5.3.1, §5.4.1, §12.4.3, AQM §8.3.3, §12.4 verified. Callback "Exercise 4.8, and §1.3.2" checked with Ch 1.

## Chapter 3 — 03-canonical-quantization.md

### B-19  [cross-ref] [severity: typo] [confidence: high]
File: 03-canonical-quantization.md, lines 9, 13, 165, 227, 233, 249, 287 (×2), 396, 411, 518, 526, 575, 587, 648, 689 (×2), 695, 703, 721, 855, 869
Text (examples): "Chapter 4 uses the mode expansion…; Chapter 5 adds interactions", "The continuum theory of Sub chapter 3.2", "The decoupling argument of §3.1.1", "(Chapter 5)", "The chain of Sub chapter 3.1", "of §3.1.1", "(§3.2.2)", "from §3.1.1", "the subject of Sub chapter 3.4", "the Casimir energy of Sub chapter 3.4", "becomes the propagator of Chapter 4", "(after normal ordering, §3.4.1)", "fermions (Chapter 7)", "The negative-charge solutions of Chapter 2", "Chapter 4 computes…; Chapter 7 quantizes…", "The Hamiltonian of §3.2.2", "from §3.2.1", "it returns in §3.4.3", "Chapter 8 turns it into", "The chain of Sub chapter 3.1"
Problem: about 22 unlinked in-book references. proof-known lists only Ch 3's Chapters 4 and 7; the same-chapter "§3.x.y" / "Sub chapter 3.x" ones and Chapters 2, 5, 8 are also bare.
Fix: link each: [§3.1.1](#311-one-oscillator-then-many), [§3.2.1](#321-the-mode-expansion-of-the-field), [§3.2.2](#322-hamiltonian-momentum-and-time-evolution), [§3.4.1](#341-the-infinite-zero-point-energy-and-normal-ordering), [§3.4.3](#343-a-lattice-regulator-and-regulator-independence), [§3.1](#31-from-oscillators-to-a-quantum-field), [§3.2](#32-the-free-scalar-field-as-operators), [§3.4](#34-the-vacuum-energy-and-the-casimir-effect) (write "§3.x" rather than "Sub chapter 3.x" if that is the book's style elsewhere; Ch 10 writes "[Sub chapter 10.1](#…)", linked), [Chapter 2](02-classical-fields.md#233-the-u1-charge-of-the-complex-field), [Chapter 4](04-propagators.md), [Chapter 5](05-feynman-diagrams.md), [Chapter 7](07-dirac-field.md#741-mode-expansion-and-the-sign-problem), [Chapter 8](08-photons.md#841-zero-point-energy-between-plates).
Verified: grep for unlinked references (B-work/bare.py).

### B-20  [language] [severity: typo] [confidence: high]
File: 03-canonical-quantization.md (Further reading, lines 969–972) and 08-photons.md (lines 1012–1016), against 05, 07, 09, 10, 11, 12
Text (Ch 3): `H. B. G. Casimir, "On the attraction between two perfectly conducting plates", *Proc. K. Ned. Akad. Wet.* 51, 793–795, 1948.`; (Ch 8): `S. N. Gupta, *Theory of longitudinal photons in quantum electrodynamics*, Proc. Phys. Soc. A 63, 681, 1950.`
Problem: three different citation styles for papers across chapters: Ch 3 quoted title + italic journal + volume/pages; Ch 8 italic title + plain journal + volume/pages; Ch 5, 7, 9–12 italic title + journal + year only. BOOKS.md asks for one "Initials Surname, *Title*, Publisher, Year." form, and the PDF merges all lists into one bibliography, where the mix will show.
Fix: bring Ch 3 and Ch 8 to the majority form, e.g. "H. B. G. Casimir, *On the attraction between two perfectly conducting plates*, Proceedings of the Royal Netherlands Academy of Arts and Sciences, 1948." (or decide on one style book-wide).
Verified: read all Further-reading lists.

Ch 3 other checks (no finding): ladder commutator; Example 3.1 truncated commutator; normal-mode canonical transformation and Ex. 3.1–3.3 (ω = 1.259280, √3, 2.101003, E₀ = 2.546167); site-basis Hamiltonian, Gaussian overlap formula; Example 3.4 level assignments; Example 3.5 error ratios (≈50; 19→34; 138 and 1757); Ex. 3.5 ring levels; Ex. 3.6 (6.2e10 states, 3e22 bytes); lattice Lagrangian and rescaling; Example 3.6 frequencies; mode-function commutator algebra incl. the factor-2 slip in Example 3.7; continuum expansion and inversion (a_p formula, cross terms ½√(E_p/E_q) + ½√(E_q/E_p)); Ex. 3.9 (−0.0024, −0.0181; −k⁴a²/(24ω²)); Hamiltonian aa and aa† terms; Example 3.9 m′ = 0.989866 and e^{−8m′}/√2 = 2.572e-4; P and Heisenberg phases; Example 3.10 coherent state; Ex. 3.12–3.13 (−(m/π)ΣK₁(nmL)/n ≈ −0.0039986 at m = 1, L = 4; small-m limit −π/(6L)); vacuum covariance ½K^{−1/2}; ⟨0|φ(x)|p⟩; Example 3.12 boosts (E′ = 3.259284); Ex. 3.15–3.16; Example 3.13 index assignment of all levels up to 14 (recomputed the sorted spectrum); Example 3.14; complex-field ladders a = (a₁ + ia₂)/√2, b = (a₁ − ia₂)/√2, Q = φ₂π₁ − φ₁π₂ = −L (re-derived from i(φ*φ̇ − φφ̇*)); Ex. 3.17–3.19; Λ⁴/(16π²) and the massive closed form; 1D lattice density 2/π; Ex. 3.20 (ρ_Λ = 5.25e-10 J/m³ = (2.24 meV)⁴, ratio 10^120.7); Ex. 3.21; Casimir sum and Laurent series; piston force; ζ(−1); Ex. 3.23 (24.96875, −0.125); Ex. 3.25 Euler–Maclaurin (−t²/120); lattice cot formula and its expansion incl. π⁵a⁴/(967680L⁵) (the course-errors addition); regulator table; Example 3.23 (0.2583 eV, 0.4138 pN); Ex. 3.26–3.28. Ch 8's callbacks ("a lattice cutoff and zeta-function regularization gave the same number"; "boundary energy −1/(2a)") and Ch 11's (§3.4.2 zeta, §3.4.3 regulator independence) match this chapter. Sister refs QM §5.1.2, §5.1.3, §5.2.3, §5.3.1, §12.1.1, §12.3.1, CP §4.1.2, §4.2.1, AQM §12.1.2 verified.

## Chapter 2 — 02-classical-fields.md

### B-21  [cross-ref] [severity: typo] [confidence: high]
File: 02-classical-fields.md, lines 36, 253, 273, 298, 317, 379, 400, 661, 1003, 1057, 1456
Text: "Chapter 3 quantizes exactly the oscillators built here", "the canonical momentum that Chapter 3 will turn into an operator", "as Chapter 4 proves for the quantum field", "Chapter 3 quantizes by imposing commutators", "the starting point of Chapter 12", "the symmetry breaking of Chapter 12", "and Chapter 3 quantizes it oscillator by oscillator", "the zero-point energy … of Chapter 3", "in Chapter 3 it will tell particles from antiparticles", "Chapter 3 quantizes the complex field", "For the Dirac field of Chapter 7"
Problem: 11 bare chapter references; not in proof-known.md (which lists Ch 3, 6, 10 only).
Fix: link them, e.g. [Chapter 3](03-canonical-quantization.md), [Chapter 4](04-propagators.md#421-a-c-number-commutator), [Chapter 12](12-symmetry-breaking.md#121-hidden-symmetry), [Chapter 7](07-dirac-field.md), and for line 1057 [Chapter 3](03-canonical-quantization.md#332-many-particles-and-bose-statistics). (Minor: the chapter's 18 links to its own sections are written `02-classical-fields.md#…` instead of the `#…` form BOOKS.md uses for same-chapter links; they resolve, so optional.)
Verified: grep (B-work/bare.py).

### B-22  [consistency] [severity: imprecise] [confidence: medium]
File: 02-classical-fields.md §2.3.1 (lines ~761–841) against 08-photons.md §8.1.3 (lines 216, 257), 09-qed-tree-level.md §9.1.1 (line 26), 12-symmetry-breaking.md §12.3.1 (line 448)
Text (Ch 2): "`φ → e^{−iα}φ` … `j^μ = i(φ*∂^μφ − φ∂^μφ*)` … Rotating the other way, `φ → e^{+iα}φ`, gives `−j^μ`"; (Ch 9): "constant phase, `ψ → e^{iλ}ψ` … By Noether's theorem (§2.3.3) this global symmetry gives the conserved current `j^μ = ψ̄γ^μψ`"; (Ch 8): "invariant under `ψ → e^{iα}ψ` … `e` times the Noether current of the global phase symmetry ([§2.3.3] derived the scalar analogue `i(φ*∂^μφ − φ∂^μφ*)`)"; (Ch 12): "global symmetry `φ → e^{iα}φ`, with the particle number as its Noether charge"
Problem: Ch 2 (and Ch 7 §7.2.1, which uses ψ → e^{−iα}ψ) fixes the convention that the e^{−iα} rotation gives +ψ̄γψ / +i(φ*∂φ − φ∂φ*), and states that e^{+iα} gives minus that. Chs 8, 9 and 12 then apply Noether to e^{+iα} and quote the positive currents, with a link to §2.3.3. This is the THEORY.md sign mismatch recorded in course-errors.md, fixed in Ch 2 but reintroduced by the later chapters' wording. Physics is unaffected (overall sign of a Noether current is a convention), but a reader who applies §2.3.1's formula to Ch 9's e^{iλ} gets −ψ̄γψ.
Fix: in Ch 9 line 26: "is unchanged by a constant phase, `ψ → e^{iλ}ψ` … By Noether's theorem ([§2.3.3]…) this global symmetry gives a conserved current, which with the sign convention of §2.3.1 (rotation `e^{−iλ}`) is `j^μ = ψ̄γ^μψ`"; similarly a half-sentence in Ch 8 line 257 ("…of the global phase symmetry, with the sign convention of §2.3.1") and Ch 12 line 448 is enough. Alternatively write the global symmetry as e^{−iα} in those three places (the local gauge transformations can stay as they are).
Verified: applied j^μ = (∂ℒ/∂(∂_μψ))Δψ with Δψ = +iψ: iψ̄γ^μ(iψ) = −ψ̄γ^μψ.

Ch 2 other checks (no finding): Example 2.1 (k·x = −1.52918, ℒ = 0.124567, boosted k⁰ = 3.563639); Euler–Lagrange derivation; first variation (M² − m²)∫ηφ; Ex. 2.1–2.3; dispersion, phase/group velocity and pion numbers (1.41382 fm, 1.41461 fm⁻¹); Example 2.4 and Ex. 2.4 (5.69132198, half for the standing wave); Ex. 2.5–2.6; lattice Lagrangian, series-spring argument, EoM; Example 2.5 small rings (N = 1, 2 via np.roll); (sin y/y)² series and the (ka)⁶/20160 next term; Example 2.6 numbers; Ex. 2.7–2.8 (1.047801, 2.214072); Example 2.7–2.9 (incl. 4384.7 MeV cutoff, ratio 2/π); Ex. 2.9–2.11 (group velocity 0.780492 vs 0.883384); Noether derivation; complex-field current (−iφ, +iφ*); ∂_μj^μ = i(φ*□φ − φ□φ*); Ex. 2.12–2.13; canonical T^{μν}, T^{0i} = −π∂_iφ (consistent with Ch 3's P = −∫π∇φ); Example 2.12 (P = 5.02762304), trace formula, Ex. 2.14–2.15; U(1) charge Q = 2ω∫|f|², Example 2.14 (7.926655; Poisson aliasing e^{−π²/a²}), Example 2.15 (2.913398), Ex. 2.16–2.17; complex lattice energy without ½ and the force −(λ/2)|φ|²φ; Example 2.16 (lattice gradient term 7.933691, total 18.881742 vs 18.924094); discrete Noether for kick and drift; leapfrog step matrix, θ/dt expansion, shadow energy v² + ω²(1 − ω²h²/4)x²; Example 2.19 frequencies (2.233089, 2.233274); CFL and Example 2.20 (c = −1.0251, growth 1.25055); Ex. 2.18–2.20; Maxwell canonical tensor, T_c^{00} = ½(E² + B²) + E·∇A⁰ (Ex. 2.22, 0.7 after the gauge change); Belinfante improvement re-derived; T^{00}, T^{0i}, trace 0; ∂_μM^{μνρ} = T^{νρ} − T^{ρν}; Ex. 2.21, 2.23. F^{μν} components agree with Ch 8. Sister refs CP §1.3.2 (second difference), §3.4.1, §3.4.2 (discrete Noether for L), §4.2.1, §4.3.1, AQM §12.1.1, §12.1.2 verified. Callback "mattress of springs of §1.4.3" checked with Ch 1.

## Chapter 1 — 01-why-fields.md

One finding, B-23 (written below, after the checks list; it also touches the Introduction).

Ch 1 checks: conversion constants (6.58e-25 s, 5.0677 GeV⁻¹ per fm); atomic scales (a₀ = 268.1728 MeV⁻¹ = 52917.7 fm, Ry = 13.6057 eV, 2/α² ≈ 37,600); Ex. 1.1–1.2 (M_Pl = 1.22089e19 GeV, 1.61626e-20 fm, (m_p/M_Pl)² ≈ 6e-39); Δp ≥ 1/(2Δx) (corrected statement per course-errors.md); Compton wavelengths and the 460/137/quarter ratios; W range 2.45e-3 fm; σ_T and σ_μμ at 10 GeV, ratio m_e²/(2s); Ex. 1.3–1.5 (4.72e-24 s, 3.8938 μb, 8.69 s⁻¹, 7.5e5/day); Minkowski products; Lorentz condition, 6 parameters, four components; Galilean defect [[−v², v],[v, 0]]; Ex. 1.6–1.7; boost matrix active/passive reading (documents the boost_matrix sign noted in course-errors.md), Doppler e^η = 2, ten boosts (3¹⁰−1)/(3¹⁰+1), LHC γ = 7247.36, η = 9.5815, 1 − v = 9.52e-9; 35/37; Ex. 1.8; non-commuting boosts (Λ⁰₀ = 25/12, four-velocities, spatial block); Thomas–Wigner cos θ formula and table; slow limit v₁v₂/2; Thomas precession γ²/(γ+1); Ex. 1.10 (18.92°), 1.11–1.12; interval classification and frame-dependent order (Examples 1.13–1.15, t′ = −0.25); Ex. 1.13–1.14 (t = (4 − 5v)/(2 − v), −5/11); no-signalling algebra; Example 1.17 and Ex. 1.16 (A(t) = Ae^{−2iHt}, −2i sin σ_y⊗σ_y); KG density (E/m)|φ|², current sign of the negative-energy wave; kernel −m²K₂(mr)/(2π²r²) (derived from ∂_ε of the regulated transform), r = 5 values, Ex. 1.18; Ex. 1.19 minimum −0.25; radial Fourier reduction; Gaussian test; U = 2i∂_tD and its K₂ form; Example 1.22 (Hankel 1 + 15/(8z) + 105/(128z²) = 1.1967, s^{−5/2}e^{−ms}), slope K₂(2)/(8π²) = 3.2139e-3; Ex. 1.21 Lagrange weights 1/3, −2, 8/3; Ex. 1.22 and the on-cone limit it/(π²s⁴); localization table (Example 1.23); regulated commutator ∝ ε (−4itε), inside-cone 0.02383i; lattice dispersion Example 1.25 and Ex. 1.24; Ex. 1.23 (98.66 MeV, 193 m_e c, 0.934 for the muon); Ex. 1.25. Callbacks from other chapters into §1.1.2 (Yukawa/Compton range), §1.3.2 (no-signalling), §1.4.2 (radial_fourier_3d is here — see B-14), §1.4.3 (mattress, localization) all match. Sister refs AQM §6.2.2, §9.1.1, §9.1.3 (Thomas half), §12.1, §12.1.2, §12.4, §12.4.1, QM §5.1.2, §12.3.3, §12.4.3, CP §4.3.1, §5.3.2 (Gauss–Legendre vs rectangle) verified. Citations (Thomas 1926 Nature; Wigner 1939 Ann. Math.; Yukawa 1935; Newton–Wigner 1949; Hegerfeldt 1974; Lieb–Robinson 1972) look right.

### B-23  [physics] [severity: error] [confidence: high]
File: 01-why-fields.md, §1.4.3 "Confining a Particle Below Its Compton Wavelength" (line ~786); also 00-introduction.md line ~65
Text (Ch 1): "Confining to `Δx` needs `Δp ≳ 1/(2Δx)`; below `Δx = 1/m`, `Δp` exceeds `m` and so does the energy spread."
Text (Intro): "To confine a particle of mass `m` within its reduced Compton wavelength `ƛ = 1/m` takes a momentum spread `Δp ≳ m`"
Problem: with Δp ≥ 1/(2Δx), Δx = 1/m gives Δp = m/2, as Ch 1 itself says at line 97 ("At `Δx = ƛ`, `Δp` reaches `m/2`") and as Example 1.23 prints (dp/(m_e c) = 0.500000 at the Compton wavelength, kinetic energy 0.06 MeV, an eighth of m_e). Δp exceeds m only below Δx = 1/(2m). The two sentences overstate the bound by a factor 2 and contradict the chapter's own example.
Fix (Ch 1): "Confining to `Δx` needs `Δp ≳ 1/(2Δx)`; at `Δx = 1/m` that is already `m/2`, and below `Δx = 1/(2m)` the momentum spread, and with it the energy spread, exceeds `m`." Fix (Intro): "…within its reduced Compton wavelength `ƛ = 1/m` takes a momentum spread `Δp ≳ m/2`, and with it an energy uncertainty comparable with the rest energy; squeezing further makes room for a particle–antiparticle pair."
Verified: arithmetic; Ch 1 line 97 and Example 1.23's printed row.

## Introduction — 00-introduction.md

### B-24  [numbers] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, roadmap paragraph for Chapter 7 (line ~369)
Text: "the trace theorems, checked over all 596 index combinations"
Problem: 596 = 16 + 256 + 68 + 256 is the count in THEORY.md's harness. The book's Chapter 7 checks a different and larger set (Example 7.17: 4 + 64 + 1024 odd traces; Example 7.18: 16 + 256; Example 7.20: 16 + 256 γ⁵ traces) and never mentions 596, so the number cannot be found in the chapter it summarizes.
Fix: "checked for every index combination" (or give the book's own count, 1092 odd + 272 even + 272 with γ⁵ = 1636).
Verified: Examples 7.17, 7.18, 7.20 text; THEORY.md ch7 worked example.

### B-25  [cross-ref] [severity: typo] [confidence: high]
File: 00-introduction.md, lines 115, 145, 239, 244, 249, 254, 279, 458–462, 467, 471, 480, 752; and the bare numbers "(2)", "(3)", … "(12)" in the list at lines 179–189 and "(8, 10)", "(11)", "(12)", "(5)" at lines 274–283
Text (examples): "built with the rules of Chapters 5 and 9", "Chapters 3, 4 and 7 answer each", "**Part I, free fields** (Chapters 1–4)", "(Chapters 3 and 8)", "the interacting scalar theory of Chapters 5 and 6", "Chapters 7 and 8", "it needs Chapters 2 and 8", "Chapters 1–6", "then Chapters 10 and 11", "Chapters 1–9", "in Chapters 1, 2 and 4"
Problem: the render step (proof-known item) linked only singular "Chapter N"; plural and range references and the bare parenthetical numbers remain unlinked. Ranges such as "Chapters 1–4" are arguably fine as plain text, but pairs such as "Chapters 5 and 9" are references to this book and the brief's rule asks for links.
Fix: link each member: "[Chapter 5](05-feynman-diagrams.md) and [Chapter 9](09-qed-tree-level.md)" etc.; the parenthetical lists at lines 179–189 can stay as numbers if the coordinator accepts them as a table-like enumeration, otherwise "([Chapter 2](02-classical-fields.md))".
Verified: grep (B-work/bare.py).

### B-26  [consistency] [severity: typo] [confidence: medium]
File: 00-introduction.md, "Overloaded letters" (line ~835) and "Fields, states and normalizations" (line ~778)
Text: "`β` is a velocity `v/c`, the threshold factor `√(1 − 4m²/s)` or the radiator of soft photons in Chapter 11"; "`{b_p, b_q†} = (2π)³δ³(p − q)` for fermions"
Problem: (a) §11.3.2 and §11.4.1 also use `β = √(1 + 4m²/Q²)` (spacelike, β > 1), not in the list; (b) the fermion operators of Chapter 7 are `a` (particle) and `b` (antiparticle), so "{b_p, b_q†} … for fermions" reads as if `b` were the generic fermion operator, and Chapter 10 then uses `b` for electrons (B-12).
Fix: (a) add "…, `√(1 + 4m²/Q²)` in the spacelike vacuum polarization and form factor of Chapter 11"; (b) "`{a_p, a_q†} = {b_p, b_q†} = (2π)³δ³(p − q)` for the fermion and antifermion operators of Chapter 7".
Verified: 11-running-alpha.md lines 522–524, 750–752; 07-dirac-field.md line 750.

Intro other checks (no finding): 52 exercises in THEORY.md (counted 5+4+4+5+4+4+4+4+5+5+4+4); theory scorecard 239/239 (ran theory_examples.py); library versions (Python 3.11.15, NumPy 2.4.6, SciPy 1.17.1) match the stated ones; every roadmap number matches its chapter (3.989, 7.926655, 1.3e-7, −0.1308999/−0.1308996, −0.02583 eV, 2.93e-3, 0.02662i, 945 → 7, 2.18e-8, 4.8%, 0.4%, 38.73 nb, −2.1059691, 10.191900/12.087557, 2e-8, 1.30 mPa/13.0 Pa, 86.85 nb, 0.2171 nb, 288.39 keV, 0.317 σ_T, 43%, 132.730, 0.028, 1.8 ppb, 246.22 GeV, 79.96 GeV, 0.52%, 0.70%); conventions (γ⁵, ε^{0123} = +1, −4iε trace, ūu = 2m, e negative, D = ∂ + ieA) agree with Chapters 7–12; failure list (one per chapter) matches each chapter's "Where it fails"; dependency table plausible; sister refs QM §3.3.2, §5.1.2, §5.1.3, §12.1, §12.3–12.4, AQM §2.1.2, §2.2.1, §4.1, §6.1–6.2, §12.1.2, §12.2, §12.4.3, CP Ch. 4 (§4.3), §3.3, §3.4, Ch. 10 verified.

### B-27  [language] [severity: typo] [confidence: high]
Files: 11-running-alpha.md line 50; 12-symmetry-breaking.md line 898
- 11-running-alpha.md:50 — trailing space after "and `L = 2`."
- 12-symmetry-breaking.md:898 "a test of the electroweak theory as a quantum field theory that belongs to a second course." → "… that belongs to a second course in quantum field theory." (the book's fixed name for the sequel; every other mention uses the full phrase)
Verified: grep.
