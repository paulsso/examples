# quantum-field-dynamics book proofreading: decisions (after the three cross-reviews)

Sources: `A.md`, `B.md`, `C.md` (findings) and `review-A.md`, `review-B.md`,
`review-C.md` (verdicts), all in
`~/scratch/qc/books/quantum-field-dynamics/proof/`.

Rule: a finding is accepted when its finder and at least one other reviewer
accept it.

## Verdicts
- **Accepted:** every finding of A (A-1…A-21), B (B-1…B-29) and C
  (C-1…C-30). No finding was rejected.
- **C-17:** only the Lüscher (1998) half stands. C withdrew the
  Madras–Sokal half: THEORY.md's Further reading, which the PDF merges into
  the bibliography, already lists Madras and Sokal (1988).
- **A-22 (new, from A's review; the coordinator checked `site/ssg/book.py`
  `autocite`):** accepted. A surname that is unique in the merged
  bibliography is cited at its first mention, whatever year the text gives.
  So "Aizenman (1981)" prints the number of the 2021 Aizenman–Duminil-Copin
  entry, and "Gross and Jackiw 1972" prints the number of Gross–Wilczek
  1973. "Weinberg 1975" and "Lüscher (1998)" get no citation. Add a
  Further-reading entry for each, in the chapter of its first mention, in
  that chapter's existing format:
  - **Aizenman 1981** (PRL, the triviality of φ⁴ in d > 4): Chapter 5 (B).
  - **Gross and Jackiw 1972** (Phys. Rev. D, "Effect of anomalies on
    quasi-renormalizable theories"): Chapter 11 (C).
  - **Weinberg 1975** (Phys. Rev. D, "The U(1) problem"): Chapter 11 (C).
  - **Lüscher 1998** (A-18 = C-17): Chapter 12 (C).
  - Cite only what you are sure of. If you are unsure of a title, give
    author, journal and year.
- **Duplicates:** apply each group once, using the maps in the review
  files.

## Chosen fixes, where the proposals differ
- **Dim-reg convention** (A-12 = B-27 = C-18; B-11 = C-14): keep Chapter 8
  as it is (d = 4 − 2ε). Qualify the statements instead:
  - the Introduction: "From Chapter 5 on … d = 4 − ε, except Chapter 8,
    which keeps Chapter 4's d = 4 − 2ε for its one-loop potentials";
  - Chapter 4: the same qualifier;
  - Chapter 10: C-14's wording.
  - Chapter 8 must say once, where it introduces dimensional
    regularization, that it uses Chapter 4's d = 4 − 2ε.
- **Plaquette and link signs** (B-1 = C-16 with B-8, as A amended):
  - In Chapter 12, apply C-16: the link becomes `U = e^{−iagA}`, so that
    `−ig[A,A]` and Chapter 9's `D = ∂ − igA` are consistent. Check every
    later formula in §12.1 that uses the link's exponent.
  - In Chapter 9, apply A's amendment of B-8: θ_x is "the lattice −agA(x)
    of §12.1.2", with θ_x → θ_x + α_x − α_{x+1}.
  - C (09–12) owns both files.
- **C-1 (Ch 6, after Ex 6.17):** use B's AMEND. A finite step shifts the
  λ³ coefficient, which §5.3.2 shows is the same in every scheme; the
  shift, b² ln 2, vanishes as the step shrinks. The printed number must be
  CHECKed in ch06.py if it isn't already.
- **C-9 (Ch 8 line ~61):** use B's AMEND. "Apart from the free term
  ½m²φ², it is *minus* the sum of all 1PI graphs with vertices −λ (the sign
  of §3.3.2) …"
- **C-12 (Ch 9, ω-averaging):** drop the attribution: "Take G^a =
  ∂^μA^a_μ − ω^a(x) …".
- **`s` against `b`** (A-11 = B-17): keep `b` in Chapter 7. Add B-17's
  sentence at its first use, and fix line ~780 as B-17 gives it.
- **τ_int(Q²) in the Introduction** (A-19 = B-24 = C-19): use A-19's
  wording, "about 35 at β = 4 (34.9 in a 15 000-sweep run)".
- **Colour counting in the Introduction** (A-20 = B-25 = C-20): use B-25's
  wording, in both places.
- **M_W against G_F^{−1/2}** (A-7 = B-16 = C-2): the factor is
  g/2^{5/4} ≈ 0.27.
- **"Three times"** (A-8 = B-12 = C-6): "about five times".
- **Sister-book §5.3.2 link in Ch 5** (A-6 = B-19 = C-28): plain text, "the
  quantum field theory book, §5.3.2".
- **Unlinked references** (all lists, including A-4, A-10, A-16, B-7,
  B-10, B-13, B-21, B-23, C-25): convert EVERY bare "§N.k", "Section N.k",
  "Sub chapter N.k" or "Chapter(s) N" that means this book into a Markdown
  link to the exact anchor, the Introduction included. Example and
  Exercise references stay plain text. Sister-book references stay plain
  text.
- **Everything else:** apply the finder's fix as written, with any AMEND
  in the review files.

## Who edits what (no two agents on the same file)
- **A:** `00-introduction.md` and `01`–`04` (and `ch01`–`ch04.py`).
- **B:** `05`–`08` (and `ch05`–`ch08.py`).
- **C:** `09`–`12` (and `ch09`–`ch12.py`).

A finding belongs to the file that contains the text being changed,
whoever found it. Cross-chapter findings are split by file.

## Rules
- Make the smallest edit that fixes each problem.
- Never rename a heading: other chapters link to the anchors.
- Keep labels, numbering and every ```` ```text ```` block.
- A changed number in prose or in an exercise answer must be printed and
  CHECKed in the program. If a quoted output changes, re-paste the
  program's real output.
- Word counts stay within 11,500–12,500 for prose. Link URLs may push the
  checker's count somewhat over; that is acceptable, but don't add prose to
  a chapter already at the limit without trimming. The Introduction's
  prose limit is about 8,000.
- No AI or model names in any file.
- Don't commit; the coordinator commits each range.

## Verify
From `~/Projects/examples-wt/books-qfd`, with
`export PATH=~/.venvs/examples/bin:$PATH`:

    make -C quantum-field-dynamics book-check CH=N      # each of your chapters: ok, 0 failed
    python3 site/build.py --out ~/scratch/qc/books/quantum-field-dynamics/proof/site-fix-<LETTER>

## Log
Log every fix in
`~/scratch/qc/books/quantum-field-dynamics/proof/applied-<LETTER>.md`:
- one line per fix: finding id → file and line → what changed;
- `SKIPPED: reason` for anything you couldn't apply.
