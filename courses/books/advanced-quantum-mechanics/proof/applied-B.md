# Applied fixes, B (chapters 05–08 and ch05–ch08.py)

## 05-geometric-phases.md
- A-13 = B-22 → 05-geometric-phases.md line ~185 → "They add at T = 20 and nearly cancel at T = 50, …" replaced by "They nearly cancel at T = 50 (sin² = 0.014, Exercise 5.4), which therefore leaks less than the slower turn at T = 200; at the other three durations sin²(ΩT/2) is about 0.25 to 0.32." (A-13's "between 0.25 and 0.33" adjusted: the T = 5 value is 0.248). ch05.py: Example 5.4 now prints the interference factors (0.248, 0.324, 0.014, 0.254) after the quoted table and CHECKs them.
- C-32 → line ~409 → "shrinks the differences about tenfold" → "by factors of 3 to 11". ch05.py prints the factors (3.5, 11.3, 7.8) after Example 5.10's quoted block and CHECKs 3 ≤ r ≤ 11.5.
- C-33 (spelling) → ch05 already uses "tunneling"; nothing to change.

## 06-scattering.md
- C-1 → ch06.py Example 6.6 header and 06-scattering.md line ~176 (quoted block re-pasted) → "|error| of Born sums" → "relative error of Born sums"; prose line ~183 "The error of the Born sums" → "The relative error of the Born sums".
- C-2 → line ~453 → "gives `E_b` to six digits" → "to five significant digits".
- C-3 → line ~453 → "Born's `−0.2` is 10% below the exact `−0.2226`" → "10% smaller in magnitude than the exact `−0.2226`".
- C-4 = B-21 → line ~872 (Exercise 6.24) → "contributes 1.3 × 10⁻⁴ of this" → "to this sum".
- A-15 = C-5 → line ~98 (Exercise 6.3) → "(12/13) MeV = 0.9231 MeV on carbon (mass ratio about 12)" → "m_C/(m_n + m_C) MeV = 0.9225 MeV on carbon (close to 12/13 = 0.9231)". ch06.py now computes 12C at 12 u = 11177.93 MeV, prints 0.9225 and CHECKs it.
- C-33 (spelling) → ch06 has no "tunnelling"; nothing to change.

## 07-wkb.md
- A-16 = B-19 = C-6 → line ~837 → "from `a = 3` on, but by a coincidence of errors." → "for `a = 3` to 5, but by a coincidence of errors that does not last (Example 7.25)." (C-6's range; the "a = 10" clause left out because the exact splitting there is not computed, only estimated, and Example 7.25 already shows the textbook formula falling behind.)
- A-17 = B-20 = C-8 → line ~682 (Exercise 7.19) → "nearly a thousandfold more" → "about 680 times more". ch07.py prints "7.19 doubling the field multiplies T by e^G = 680" and CHECKs e^G = 680 (0.5%).
- C-7 → line ~74 → "the density at `b` is the same for every level (Example 7.17)" → "is nearly the same for every level (the Airy-patch value 0.2136 of Example 7.17)".
- C-9 → line ~249 (Exercise 7.6) → "`(2m_e eE)`" → "`(2m_e eF)`".
- C-33 → prose "tunnelling" → "tunneling" (lines ~7, 9, 82, 249, 618, 696, 721, 766, 796, 819). Headings "7.4 Tunnelling" and "7.4.3 Tunnelling Splitting in a Double Well" kept (rule: never rename a heading; ch08 links to the #743 anchor); link anchors untouched.
- A-18 → handled in 08 (see below); Chapter 7's 0.460381 left as is.

## 08-path-integrals.md
- B-18 → line ~824 → "the prefactor is `|∂p_a/∂x_b|`" → "the squared prefactor is `|∂p_a/∂x_b|/(2πħ)`".
- C-10 (rejected, B's wording applied per decisions.md) → line ~636 → "the computational-physics book, §10.1.2, wrote as" → "the computational-physics book, §10.1.2 (Exercise 10.5), writes as".
- C-11 → line ~779 (Exercise 8.21) → "`(4 × 0.667969 − 0.667916)/3 = 0.667986`" → "`… ≈ 0.667986`".
- A-18 → ch08.py Example 8.19 prints "grid (Richardson) 0.460383" (quoted block re-pasted, line ~768); prose line ~771 "against `0.013546` on a grid." → "on a Richardson-extrapolated grid (the unextrapolated grid of Example 7.23 gives `E₀ = 0.460381`)." (both values already printed and checked by their programs; ch07's grid_states has no Richardson step, aqm.grid_energies does.)
- C-33 → prose "tunnelling" → "tunneling" (lines ~5, 548) and the Example 8.19 title (ch08.py and the quoted header). Headings 8.3.3 and "#### Tunnelling as an Imaginary-Time Path" kept; link anchors untouched.

## Not applicable to 05–08 (checked)
- No bare in-book §/Section/Chapter references exist in 05–08 (link script); no "THEORY.md"/"theory text" phrases in 05–08.

## Verification
- make book-check CH=5..8: all ok, 0 failed (words 12449, 12426, 11988, 12445).
- python3 site/build.py --out ~/scratch/qc/books/advanced-quantum-mechanics/proof/site-fix-B: built 344 pages, no errors.
- Nothing committed.
