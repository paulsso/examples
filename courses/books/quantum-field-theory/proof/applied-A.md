# Applied fixes — A (00-introduction.md, 01–04; ch01–ch04.py)

## 00-introduction.md
- A-2 (= B-23, Intro part) → line ~65: "`Δp ≳ m`, and with it an energy uncertainty large enough to make a particle–antiparticle pair" → "`Δp ≳ m/2`, and with it an energy uncertainty comparable with the rest energy; squeezing further makes room for a particle–antiparticle pair".
- A-4 → line ~135: "The Casimir force of [Chapter 8] is 1.30 mPa" → "The Casimir pressure of …".
- A-16 (= B-24 = C-20) → line ~369: "checked over all 596 index combinations" → "checked over every index combination".
- B-26b → line ~779: "`{b_p, b_q†} = (2π)³δ³(p − q)` for fermions" → "`{a_p, a_q†} = {b_p, b_q†} = (2π)³δ³(p − q)` for the fermion and antifermion operators of [Chapter 7](07-dirac-field.md)".
- B-26a (= C-22) → line ~836: β list gains "its spacelike continuation `√(1 + 4m²/Q²)` in [§11.3.2](11-running-alpha.md#1132-the-vacuum-polarization-function)".
- B-25 (= C-21) → plural and range chapter references linked in the quantum-mechanics book's style ("[Chapters 3](…), [4](…) and [7](…)", "[Chapters 1](…)–[4](…)"): lines ~115, 146, 240, 245, 250, 255, 280, 459, 460, 462, 463, 468, 472, 481–483, 753. The bare parenthetical chapter numbers in two enumerations, "(2) … (12)" in the failure list (lines ~180–189) and "(8, 10)", "(11)", "(12)", "(5)" at lines ~274–283, and the reading-path number lists "1, 3, 4, 5, …" (lines ~469–475) are left as numbers. They are enumerations, not "Chapter N" text, and B-25 allowed it. Sister-book "§N.k" references (QM, AQM, CP) stay plain by rule.

## 01-why-fields.md
- A-1 (= B-23) → §1.4.3 line ~786: "below `Δx = 1/m`, `Δp` exceeds `m` and so does the energy spread" → "at `Δx = 1/m` that is already `m/2`, and below `Δx = 1/(2m)` the momentum spread, and with it the energy spread, exceeds `m`".
- A-3 (= C-25 second item) → Exercise 1.20 answer line ~760: "Its slope there at `r = 2` is `K₂(2)/(8π²) = 3.2139 × 10⁻³`" → "The slope of `U` there at `r = 2` is `iK₂(2)/(8π²) = 3.2139 × 10⁻³ i`" (the number is unchanged and already checked in ch01.py).
- C-25 first item → line ~538: "(Lieb and Robinson (1972))" → "(Lieb and Robinson 1972)".
- C-24 → §1.1.2 line ~99: after "the Coulomb force has infinite range." added "The picture explains the range, not the sign: this Yukawa potential attracts, which no game of catch can mimic ([§6.4.1](06-scattering.md#641-mandelstam-invariants) derives the sign)."
- book-check CH=1: ok (12441 words).

## 02-classical-fields.md
- A-5 (= B-21 = C-26) → 11 bare chapter references linked: lines ~36, 253, 298, 400 → [Chapter 3](03-canonical-quantization.md); ~273 → [Chapter 4](04-propagators.md#421-a-c-number-commutator); ~317, 379 → [Chapter 12](12-symmetry-breaking.md); ~661 "the zero-point energy … of Chapter 3" → [§3.4.1](03-canonical-quantization.md#341-the-infinite-zero-point-energy-and-normal-ordering); ~1003, 1057 → [Chapter 3](03-canonical-quantization.md#332-many-particles-and-bose-statistics) (the complex field and its antiparticles); ~1456 → [Chapter 7](07-dirac-field.md).
- A-7 → all 18 same-chapter links written `(02-classical-fields.md#…)` changed to `(#…)`.
- A-6 (the text-only alternative, per decisions.md; ch02.py unchanged) → Example 2.10 lead-in line ~784: "a phase rotation by `α = 0.73`" → "… (the program turns by `e^{+iα}`; either sense of rotation leaves `ℒ` unchanged)".
- book-check CH=2: ok (12469 words).

## 03-canonical-quantization.md
- A-10 (= B-19 = C-28) → all bare references linked:
  - Chapters: line ~9 [Chapter 4](04-propagators.md), [Chapter 5](05-feynman-diagrams.md); ~227 [Chapter 5]; ~518 [Chapter 4]; ~587 [Chapter 7](07-dirac-field.md); ~648 [Chapter 2](02-classical-fields.md#233-the-u1-charge-of-the-complex-field); ~689 [Chapter 4](04-propagators.md#421-a-c-number-commutator) and [Chapter 7](07-dirac-field.md#741-mode-expansion-and-the-sign-problem); ~855 [Chapter 8](08-photons.md#841-zero-point-energy-between-plates).
  - Own sections: ~13 [Sub chapter 3.2](#32-…); ~165, 249, 287 [§3.1.1](#311-…); ~233, 869 [Sub chapter 3.1](#31-…); ~287, 695 [§3.2.2](#322-…); ~396, 411, 575 [Sub chapter 3.4](#34-…); ~526 [§3.4.1](#341-…); ~703 [§3.2.1](#321-…); ~721 [§3.4.3](#343-…).
  - Known item, chapter-level links made exact: line ~443 [Chapter 8](08-photons.md#822-mode-expansion-and-fock-space); line ~920 [Chapter 11](11-running-alpha.md#113-vacuum-polarization-and-the-running-of-α).
- A-9 (= C-27) → Example 3.3 line ~151: "compares it with the overlap of two Gaussians" → "…the squared overlap…"; after the overlap formula added ", so the probability is `(det A det B)^{1/2}/det((A + B)/2)`".
- A-8 → §3.4.2 line ~803: "The bulk term alone would push the walls apart with an infinite force." → "The bulk term alone would exert an infinite force on the walls (with this cutoff, `−d/dL` of `L/(2πε²)` is `−1/(2πε²)`, a pull)."
- B-20 (= C-29, as decided) → Further reading: Casimir, Lamoreaux, Bressi et al. and Pauli brought to "Initials Surname, *Title*, Journal, Year." (quotes, abbreviated italic journals, volumes and pages removed). Journal names: "Proceedings of the Royal Netherlands Academy of Arts and Sciences" (Casimir), "Physical Review Letters", "Physical Review". NOTE for B (Ch 8 has the same three Casimir-related papers): use identical strings so the merged bibliography has one entry each.
- book-check CH=3: ok. The checker now counts 12667 words (target note shown), up from 12477. The prose itself grew by only 23 words (12330 → 12353 with link targets removed); the rest is the ~35 new link URLs, which the counter counts as words. Not trimmed. Flagged for the coordinator.

## 04-propagators.md
- A-11: not applied (rejected in decisions.md). No other accepted finding has its text in this file (B and C found none). The remaining "Chapter 1" occurrences are the title of Example 4.7 and a heading, which stay as they are. No change.

## Verification
- book-check: chapters 1–4 ok (Ch 3 shows the word-count note, see above). In the full run, Ch 12 failed at the time, on the Example 12.6 block, which is C's in-progress edit and not one of my files.
- book_check does not cover 00-introduction.md. Its links were checked with C-work/links.py (no errors), as were 01–04.
- Site build: `python3 site/build.py --out …/proof/site-fix-A` built 369 pages with no warnings.
- ch01–ch04.py: unchanged. No number changed, and no quoted output changed.
