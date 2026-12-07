# Applied fixes — C (chapters 09–12, ch09–ch12.py)

## Chapter 9
- A-18 = C-8 (+ B-22 Ch 9 part) → 09 line 26 → Noether link now [§7.2.1] with the recipe of [§2.3.1] and its rotation `e^{−iλ}`; "j^μ = ψ̄γ^μψ, up to a conventional sign".
- B-10 → 09 line 42 → "`|e| = √(4πα) = 0.3028`"; ch09.py Example 9.1 label now "|e| = sqrt(4 pi alpha)" (output block re-pasted; "The first line is the coupling `|e|`").
- C-9 → 09 line 42 → loop factor "`e²/(16π²) = α/4π` times numbers of order one and logarithms … accurate to a few tenths of a percent" (dropped the unsupported α/π).
- A-17 → 09 line 526 → "misses the exact answer by `2r − r²/4 ≈ 2r`, several times the correction `r sin²θ` it meant to neglect (`2/sin²θ`, 3.1 times at `cos θ = 0.6`)"; ch09.py Example 9.14 prints and CHECKs "gap / (r sin^2) = 3.125 = 2/sin^2", block re-pasted.
- C-10 → 09 line 766 → "(the production analogue of the threshold law `δ_l ∝ k^{2l+1}` of the advanced quantum mechanics book, §6.3.3)".
- Word count (12466 → 12553 after the fixes) trimmed back to 12497: dropped "The program also checks that massless t and u give 1 + cos²θ exactly", "the often-quoted 86.8 nb…" clause, "The 1/s fall is why…" sentence; shortened "far below any measurement".
- book-check CH=9: ok.

## Chapter 10
- C-16 = A-21 = B-9 → 10 lines 7, 285, 523, 673, 675 → linked: [Chapter 7](07-dirac-field.md#723-…), [§7.2.3](…#723-…), [§3.3.1](03-…#331-…), [Chapter 3](03-canonical-quantization.md), [§7.4.1](07-…#741-…).
- A-22 = B-11 = C-14 → 10 line 9 → "`e` is the electron's charge, `e = −|e|`; only `e²` appears at tree level, and `α = e²/4π`."; §10.3.1 → "nucleus of charge `Z|e| = −Ze`", `A⁰(x) = −Ze/(4π|x|)`, `Ã⁰(q) = −Ze/|q|²` (M = Ze²ū′γ⁰u/|q|² now follows from −ieūγ⁰uÃ⁰ without a dropped sign).
- C-15 = B-8 → 10 line 199 → "for a time of order `1/ΔE`, with `ΔE ≈ |q² − m²|/(2E)` the energy borrowed".
- C-13 = B-12 → 10 §10.4.1 and Example 10.20 → operators renamed to the book's `a` (electron) / `b` (positron), with a link to §7.4.1; ch10.py Example 10.20 variables and printed labels renamed (a1, b2, a3, b4), output block re-pasted.
- A-19 = B-6 = C-12 → 10 Exercise 10.19 → `(−η)` → `η`.
- A-20 = B-7 = C-11 → 10 §10.4.2 → crossed μ⁻ now enters "as a `μ⁺`"; reaction named `e⁻μ⁺ → e⁻μ⁺`, display `¼Σ|M(e⁻μ⁺ → e⁻μ⁺)|²`, plus "At tree level a single photon exchange gives the same ¼Σ|M|² for either muon charge, so this is also the result for e⁻μ⁻ → e⁻μ⁻."; "physical regions" sentence now `e⁻μ⁺ → e⁻μ⁺` where t > 0, s < 0 (consistent: s′ = t, t′ = s). Example 10.23 (computes e⁻μ⁻ directly) consistent via the added sentence.
- book-check CH=10: ok, 12484 words.

## Chapter 11
- B-5 → 11 line 696 → "keep exactly opposite charges once their bare charges are opposite."
- B-27 → 11 line 50 → removed trailing space after "and `L = 2`."
- book-check CH=11: ok.

## Chapter 12
- A-23 = B-1 = C-18 with A-25 = B-3 → 12 line 98 → "[§12.1.3](#1213-infinite-volume-and-the-choice-of-vacuum) meets the tension again, as the tunnelling exponent per unit volume." (dropped the coincidental "15.08"); lines 456, 597, 702 → linked [§12.1], [§12.2.1], [§12.4.3].
- B-22 (Ch 12 part) → 12 line 448 → "(the current [Chapter 2](02-classical-fields.md#231-…) derives for the rotation `e^{−iα}`; the other sense flips its sign)".
- A-24 = B-2 = C-17 → 12 line 888 → on-shell form `m_W²(1 − m_W²/M_Z²) = πα/(√2G_F(1 − Δr))` with sin²θ_W = 1 − m_W²/M_Z² solved with m_W; "a negative Δr raises m_W. (With sin²θ_W held at 0.2311, the same Δr would lower it, to 78.75 GeV.)"; ch12.py Example 12.26 prints and CHECKs the 78.75 GeV line; block re-pasted.
- B-27 (Ch 12 part) → 12 line 898 → "…; that test of the electroweak theory at loop level belongs to a second course in quantum field theory." (full sequel name, sentence recast to avoid repeating "quantum field theory").
- B-4 = C-19 (known item) → ch12.py Example 12.6 → rows h = 1e-5, 1e-6 now print the bound 1e-14/(4h²) (ten times the rounding estimate) for both columns and CHECK the values stay below it; block re-pasted; prose adds "the digits are then machine dependent, so the table prints ten times that estimate as a bound."
- book-check CH=12: ok, 12154 words.

## Verification
- `make -C quantum-field-theory book-check CH=9/10/11/12`: all ok, 0 failed (words 12497, 12484, 12471, 12154).
- `python3 site/build.py --out ~/scratch/qc/books/quantum-field-theory/proof/site-fix-C`: built 369 pages, no errors.
- All links in 09–12 resolve to existing anchors with matching § numbers (C-work/links.py); no bare in-book references remain in 09–12.
- SKIPPED: none. (B-26(b) and C-22 are in 00-introduction.md, A's file.)
- Nothing committed.
