## Summary

The textbook for **quantum-field-dynamics**, *Quantum Field Dynamics: Path Integrals, Renormalization and the Renormalization Group*: an Introduction and 12 chapters in `quantum-field-dynamics/book/`, 149,139 words, which typeset to **325 A4 pages**. It was written with the course-book skill: THEORY.md is the outline, and the course module `qfd.py` and the notebooks are the material.

- **Every number checked:** each chapter has a self-checking program, `book/examples/chNN.py`. It imports `qfd` and checks every number and quoted output against an independent value, 157–265 checks per chapter.
- **Exercises:** every exercise in THEORY.md is in the book, as a worked Example or as an Exercise with a full, checked answer.
- **Callbacks:** the book cites the quantum field theory book (#27), the advanced quantum mechanics book and the computational-physics book section by section.

## Verification

- `make -C quantum-field-dynamics book-check`: 12/12 chapters pass, and every `text` block is verbatim program output.
- `make -C quantum-field-dynamics theory`: 257/257; `site/theory_check.py` ok.
- `python3 site/build.py`: no broken links or anchors (strict).
- `python3 -m unittest discover -s site/tests`: 40 tests, OK.
- `python3 site/pdf.py quantum-field-dynamics`: 325 pages.

## Proofreading

Three independent proofreaders read the book: A front to back, B back to front, C from the middle. They made 21, 29 and 30 findings, then cross-reviewed one another's. All were accepted; C withdrew half of one finding. The fixes were applied in three file ranges. The main ones:

- **Signs and conventions:**
  - Chapter 12's lattice link is now `e^{−iagA}`, consistent with Chapter 9's `D = ∂ − igA`.
  - Chapter 9's U(1) ring follows the same convention.
  - Chapter 8 now says it keeps d = 4 − 2ε, and the convention statements say so too.
  - V_eff is minus the sum of 1PI graphs.
- **Physics statements:**
  - The first *two* β coefficients are universal, not only the first.
  - M_W lies below G_F^{−1/2} by g/2^{5/4} ≈ 0.27, not by g.
  - The Γ gap in Chapter 8 is the entropy *lost* to mixing.
  - The Introduction's colour-counting claim now holds only for the measured quark charges, as Chapter 11 shows.
  - The Introduction now uses Chapter 12's τ_int ≈ 35.
- **Citations:**
  - A sister-book §5.3.2 was linked into this book; it is now plain text.
  - Missing bibliography entries are added: Aizenman 1981, Gross–Jackiw 1972, Weinberg 1975, Lüscher 1998, Madras–Sokal 1988 and Kos et al. 2016.
- **Consistency:** every in-book cross-reference is now a link.

## Known issue in the PDF build (not changed here)

`site/ssg/book.py`'s `autocite` cites an author at the first mention of a surname that is unique in the bibliography, whatever year the text gives. It also matches only the first author's surname and the year. The missing entries above fix the cases in this book except one: "Nielsen and Ninomiya (1981)" (Chapters 10–12) prints two citation numbers, because two 1981 Nielsen entries match. Fixing that needs a change to `autocite`, for example matching the second author too. The earlier books may have similar mis-numbered citations.

## Errors found in the course text

The book states the correct versions; the course files are unchanged. Fixing them needs a go-ahead.

- **Ch 11, the anomaly sign:** with THEORY.md's own conventions (ε^{0123} = +1, γ⁵ = iγ⁰γ¹γ²γ³, E^i = F^{i0}), `∂j⁵ = … + (e²/8π²)FF̃` has the wrong sign. FF̃ = −4E·B and the physical result is +(e²/2π²)E·B.
- **Ch 11, colour counting:** "quadratic in N_c" and "cancel only when N_c = 3" hold only with the measured charges. With anomaly-free hypercharges for any N_c, only Witten's odd-N_c condition survives. The isovector factor is N_c/3 for ūγγ⁵u − d̄γγ⁵d, but N_c/6 with τ³/2.
- **Ch 12:** τ_int(Q²) = 33.3 at β = 4 comes from a 3000-sweep run that under-samples topology. That run gives ⟨Q²⟩ = 0.221 against the exact 0.482; 15,000 sweeps give τ_int = 34.9.
- **Ch 3:**
  - "dumbbell" names two different diagrams.
  - "Γ⁽ⁿ⁾ is the sum of 1PI diagrams" has the wrong sign with vertices −λ.
  - Γ⁽⁴⁾ = −W⁽⁴⁾/(W⁽²⁾)⁴ omits a W‴ term, which vanishes only at φ = 0.
  - The Stieltjes argument is incomplete.
- **Ch 4:**
  - The worked example labels |I(d,1)| as the terms of P.
  - "each term ~0.54" is 0.486 at d = 1.2.
  - The φ³ (4, 2) diagram is a tree, not a loop.
- **Ch 10:** 132.200 is the leading-log value. The full one-loop lepton value is 132.73, so the hadronic part is about 3.8.
- **Other imprecisions:**
  - **Ch 1:** the fermion-loop −1 compares a complex fermion with a real boson.
  - **Ch 2:** reflection positivity as stated holds only for link reflection.
  - **Ch 5:** Exercise 1's O(λ²/ε) argument.
  - **Ch 6:** `b` is used for two quantities.
  - **Ch 7:** the Gaussian point is called "stable" above d = 4, and the Migdal–Kadanoff duality is left unexplained.
  - **Ch 8:** "8 × 10⁻⁷" should be −7.5 × 10⁻⁷.
  - **Ch 9:** `sun_generators(3)` orders the generators differently from `gell_mann_matrices()`.
  - **Ch 12:** `binning_errors`' stopping level is undocumented.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
