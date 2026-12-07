# Applied by A: 00-introduction.md, 01–04 (and ch03.py)

Verification:
- `make -C quantum-field-dynamics book-check CH=1..4`: all ok, 0 failed.
  - Word counts: 01 12460, 02 12551, 03 12491, 04 12529.
  - 02 and 04 go over 12,500 only through the added link URLs. The only added prose is about 15 words of the dim-reg qualifier in 04, and its trailing "for its one-loop potentials" was dropped to compensate.
- Introduction: 8022 words (was 7952). The additions are the qualifiers required by decisions (dim reg, colour counting, FF̃ sign).
- `site/build.py --out proof/site-fix-A`: built, so all anchors resolve. A-work/links.py also finds no bad link or anchor in 00–04.
- A-work/bare.py finds no bare in-book reference left in 00–04; what remains is sister-book or DLMF.

## 00-introduction.md
- A-1 = B-29 = C-22 → lines 418–421. Removed the 3-space indentation of the last lines of the Chapter 12 roadmap paragraph.
- A-19 = B-24 = C-19 → lines 417–418. "grows from 0.8 to 33.3 sweeps between β = 1 and 4" → "grows from 0.8 sweeps at `β = 1` to about 35 at `β = 4` (34.9 in a 15 000-sweep run)". This is A-19's wording, as decisions chose.
- A-20 = B-25 = C-20 → lines 116–118 and 403–404. B-25's wording: "and, with the quark charges 2/3 and −1/3 that are measured, they do so only if quarks come in three colours"; "only for three colours, given the measured hypercharges".
- A-12 = B-27 = C-18 → lines 762–766. Added "except [Chapter 8](…), which keeps [Chapter 4](…)'s `d = 4 − 2ε` for its one-loop potentials".
- C-21 → lines 802–804. "the opposite convention flips the sign of the anomaly" → "… flips the sign with which the anomaly is written in terms of `FF̃`; the `E·B` form is the same in both".
- B-26 → dependency table, lines 433–443.
  - Ch 4 "Used by" → "5, 6, 8, (10), (11), (12)".
  - Ch 6 "Used by" → "7, (8), 10". I added (8) because Ch 8 §8.2.3 uses §6.2.2, consistent with the new Ch 8 row.
  - Ch 8 "Uses" → "1, 3, 4, (5), (6)".
  - Ch 10 "Used by" → "(11), (12)".
  - Ch 11 "Uses" → "2, 9, (1), (3), (4), (10)".
  - Line ~451: "can follow Chapter 3 directly" → "can follow [Chapter 3](…) once the dimensional regularization of [§4.2.2](…) is known".
- B-28 = A-21 (4th bullet) → lines 55, 62, 67, 232, 242, 248, 253, 257, 261, 270, 282, 444 (×2), 456, 460, 470, 497–498, 727, 751, 765.
  - Every plural "Chapters N …" now links each number, in the book's style "Chapters [5](…) and [6](…)". Ranges link both ends, e.g. "Chapters [1](…)–[3](…)", because decisions asks for EVERY bare reference.

## 01-path-integrals.md
- A-2 = B-23 = C-23 → line 273: "instantons (Chapter 11)" → "instantons ([Chapter 11](11-anomalies-instantons.md#1132-the-dilute-instanton-gas))".
- A-2 = B-23 = C-23 → line 855: "which Chapter 11 meets" → "which [Chapter 11](11-anomalies-instantons.md#1122-gauge-anomalies-must-cancel) meets".
- A-3 = C-24 → line 744: "∫dθ f(θ) = ∫dθ (a + bcθ′) → bc" → "∫dθ f(θ) = b,  ∫dθ′ (a + bcθ′) = bc".

## 02-euclidean-lattice.md
- A-4 = B-21 = C-25 → every bare in-book reference linked:
  - line 5: Sub chapters 2.1, 2.2, 2.3, 2.4;
  - line 9: §2.1.2;
  - line 49: §1.3.3 (into Ch 1);
  - line 184: §2.3.2;
  - line 224: §2.3.3;
  - line 339: §2.3.1;
  - lines 702 and 706: §2.3.2;
  - line 714: §2.2.1;
  - line 773: "Chapters [7](…) and [12](…)";
  - line 834: §2.3.3.
- B-22 → line 838: the sentence after the five-point-derivative display now begins "which approximates `−∂²` …", so it has one main verb.

## 03-generating-functional.md
- C-26 → line 929 (Exercise 3.25 answer): "its smallest term, about `e^{−3/2}/√π ≈ 0.13`" → "its smallest term, `|c₂| = 0.091` (the estimate `e^{−N*}/√(πN*)` with `N* = 3/2` gives 0.10)".
- examples/ch03.py:
  - Replaced the old CHECK on e^{−3/2}/√π with a printed line: "Ex: lam = 1, |c_n| for n = 0..3: 1.0000 0.1250 0.0911 0.1253; smallest |c_2| = 0.091; …: 0.103".
  - Added three CHECKs: the smallest of c₀…c₃ is c₂; |c₂| = 35/384; the estimate is 0.10 ± 0.005.
  - No quoted text block is affected.

## 04-loops-regularization.md
- A-5 = B-20 = C-27 → line 714: "the chiral anomaly of Chapter 11" → "… of [§11.1.1](11-anomalies-instantons.md#1111-two-currents-and-one-triangle)".
- A-12 family (C-27 note, B-11 addendum) → line 9: added "(except [Chapter 8](08-effective-potential.md), which keeps this chapter's `d = 4 − 2ε`)".
- A-12 family → line 525 (Exercise 4.14): "From Chapter 5 on" → "From [Chapter 5](…) on (except in [Chapter 8](08-effective-potential.md))".

## Not in my files
All other accepted findings concern 05–12 and belong to B or C.

SKIPPED: none. No clause of decisions.md that touches my files looked wrong.
