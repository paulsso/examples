# Applied fixes (B): chapters 05–08 and ch05–ch08.py

Verification:
- `make -C quantum-mechanics book-check CH=5/6/7/8` all pass, with 0 failed checks and word counts 12491 / 12498 / 12499 / 12479.
- The four programs pass 283 / 167 / 198 / 213 checks, with 0 failed.
- `site/build.py --out …/proof/site-fix-B` built 319 pages; there were no broken links or anchors.
- Nothing is committed.

## 05-harmonic-oscillator.md, ch05.py
- **A-11** → l. ~874: "it errs low" now reads "for the oscillator it errs low". l. ~880: "The grid levels lie below because the grid's operator is smaller…" now reads "For a smooth potential like this one the grid levels lie below because the grid's kinetic operator is smaller, not because of any principle; at a step in the potential the sampling error can push them above ([§4.4.1](04-square-wells.md#441-the-grid-hamiltonian-in-a-box), Example 4.20)."
- **B-17**, symbol clash:
  - l. 58: "E₀ = ħω" is now "ħω". `E₀` is no longer used for the energy unit.
  - `x₀`, `p₀` keep their meaning as the oscillator length and momentum, as in §5.1.1, Example 5.2 and the Introduction's units list. So the Introduction is unaffected.
  - The coherent-state centre is renamed `x_c`, `p_c` in §5.3.1 "The Coherent State in Position Space" (l. ~610–614). There is a note "(`x0` and `p0` in the code below)", and the phase reads `e^{−ix_c p_c/2}`.
  - Example 5.21's prose now reads "displaced to `x_c = 2√2`". In the Ex 5.17 answer, "`x_c = 0` and `p_c = 2√2`".
  - ch05.py, Example 5.21: the output labels "x0 = 2 sqrt2" and "x0 cos t" are now "x_c". The quoted block is re-pasted from the real output.
- **C-19** → l. ~606: "fluctuates by parts in `10¹⁴`" now reads "by a few parts in `10¹⁴`". ch05.py's exercise section gains a printed and checked line, `1/√n_lab = 1.83e-14` (CHECK 1e-14 < x < 1e-13).
- **A-20** (Golub–Welsch title): no change in Ch 5. It already has the original capitalisation, "Calculation of Gauss Quadrature Rules"; Ch 9 (C's file) is to match it.
- **B-15 side remark on l. 64**: dropped, as decisions.md says.

## 06-tunneling.md
- **B-15 / A-14 / C-1**, unlinked references:
  - l. 25: "Chapter 4" → [Chapter 4](04-square-wells.md).
  - l. 172: "(Chapters 4 and 5)" → linked.
  - l. 323: "uncertainty principle of Chapter 3" → [§3.3.2](03-uncertainty.md#332-robertsons-inequality).
  - Section references at l. 164, 224, 303, 389, 431 (twice), 435, 491 and 517 → `[§6.1.2](#612-the-continuity-equation-and-r--t--1)`, §6.2.2, §6.3.1, §6.3.2, §6.4.1 links. The site build confirms the anchors.
- **A-13** → l. ~772: "`e^{57} ≈ 10²⁴`" now reads "`e^{57} ≈ 7 × 10²⁴`". This was already printed and checked by Ex 6.17: "e^dG = 7.1e+24".
- **B-16** → l. ~559: "electrons of about 1 eV" now reads "electrons of a fraction of an electronvolt".
- **Word-count trim**: the links pushed the chapter to 12,515 words, so I cut three phrases, with no change of content:
  - The cars-on-a-road clause is shortened to "(cars per kilometre times speed)".
  - "or a magnetic memory cell" is dropped from the tunnel-junction sentence.
  - "and for most purposes it *is* a plane wave" now reads "and it is practically a plane wave".

## 07-two-level-systems.md
- **B-13 / A-15 / C-2**: all 21 bare "Section 7.x.y" / "Sub chapter 7.3" references (l. 13, 81, 89, 105, 250, 366, 413, 455, 467, 497, 637, 649, 682, 792, 878) are now `[§7.x.y](#…)` links. I used a scripted replacement against the chapter's own headings (B-work/linkify.py).
- **B-11** (side list) → l. 13: "[Chapter 2](…#21-the-wave-function-and-the-born-rule)" now reads "[§2.1](…)".
- **A-16** → Further reading: "Mathematical Proceedings of the Cambridge Philosophical Society, 1939" now reads "Proceedings of the Cambridge Philosophical Society, 1939".
- **Word-count trim**: the links pushed the chapter to 12,538 words.
  - l. 35: dropped "This is the physicists' convention, linear in the second slot; many mathematics texts use the mirror image." The same point is in the property list above it and in the Introduction.
  - l. 177: the music sentence is shortened to "A piece of music can be stored as a waveform or as a spectrum."
  - l. 792: dropped the parenthesis "(normal modes are in the computational-physics book, Chapter 4)".
  - The chapter is now 12,499 words.

## 08-spin.md
- **B-12 / A-17 / C-3**: all 19 bare "Section 8.x.y" / "Sub chapter 8.x" references (l. 31, 49, 71, 83, 129, 266, 298, 320, 399, 419, 480, 499, 603, 607, 689, 763, 791, 795, 865) are now `[§8.x.y](#…)` links by the same script. This includes `#811-the-sterngerlach-experiment` and `#822-vectors-dotted-into-σ`, both confirmed by the build.
- **B-11** (side list):
  - l. 71: "[Chapter 9](…#912-…)" now reads "[§9.1.2](…)".
  - l. 284: "[Chapter 9](…#91-…)" now reads "[§9.1](…)".
- **A-29 / B-30 / C-20** → table in §8.3.2 (l. 615, 617): the kets no longer carry `|` inside code spans.
  - The header reads "50/50 mixture of `+z` and `−z` | equal-phase superposition of `+z` and `−z`".
  - The row reads "in one definite state, `+x`".
  - There are now 4 cell separators per row.
- **A-18 (1)** → l. ~818: "sweeps down to latitude `z = cos 2α`" now reads "sweeps down to height `z = cos 2α`".
- **A-18 (2)** → l. ~882: "Turn it 90° about the `x` axis, then 90° about `y`" now reads "…about the `y` axis, then 90° about `x`". This matches `R_x(90°)R_y(90°)` and Example 8.25's "first order carries +z to +x".

## SKIPPED
- None in 05–08.
