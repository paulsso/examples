# advanced-quantum-mechanics book proofreading: decisions (after the three cross-reviews)

Sources: `A.md`, `B.md`, `C.md` (findings) and `review-A.md`, `review-B.md`,
`review-C.md` (verdicts), all in
`~/scratch/qc/books/advanced-quantum-mechanics/proof/`.

Rule: a finding is accepted when its finder and at least one other reviewer
accept it.

## Verdicts
- **Accepted:** every finding of A (A-1…A-26), B (B-1…B-39) and C
  (C-1…C-33), except C-10.
- **C-10 (Ch 8, the citation of the computational-physics book's
  §10.1.2):** withdrawn by its finder, so it is rejected. However, A and B
  both suggest softening "wrote … as". Apply B's wording, a harmless
  improvement: "…the computational-physics book, §10.1.2 (Exercise 10.5),
  writes as the trace of a power of a row-to-row transfer matrix."
- **Duplicates:** apply each group once, using the duplicate maps in the
  review files.

## Chosen fixes, where the proposals differ
- **Alpha decay, "to within 1.2 decades"** (A-1 = B-33 = C-17, the
  Introduction's Chapter 7 roadmap): replace it with Chapter 7's own
  correct result. Model minus measured runs from −1.61 to +0.01 decades:
  five of the six nuclei agree within half a decade, and Po-210 (closed
  N = 126 shell) is 1.6 decades short.
- **T₂ ≤ 2T₁** (A-4 = B-34 = C-19, the Introduction): use C-19's fix. It
  holds for phase-covariant Lindblad generators, as Chapter 10 shows, not
  for any Lindblad equation.
- **Edmonds' reduced matrix element** (A-3 = B-37 = C-29, the
  Introduction): use C-29's fix. Edmonds' normalization is identical to the
  book's (Chapter 3 proves it), and only Sakurai–Napolitano's differs.
- **21 cm remainder** (A-2 = B-35 = C-18, the Introduction): name the
  Breit correction (+79.9 ppm), as Chapter 9 does, before recoil, QED and
  finite size.
- **"From a = 3 on"** (A-16 = B-19 = C-6, Ch 7): use C-6's fix, with the
  range for which the statement holds according to the chapter's own
  numbers.
- **Zeno dephasing count** (B-11, C-12, Ch 10): use B-11's count-free
  wording ("Dephasing at fifty times the Rabi frequency…"), or give the
  correct count, about 150 equivalent measurements per Rabi period.
- **Polarization identity signs** (B-27 = C-27, Ch 2, Exercise 2.1): with
  the book's inner-product convention, ‖φ+iψ‖² = ‖φ‖² + ‖ψ‖² − 2 Im⟨φ|ψ⟩.
  Correct both displayed identities, as B-27 gives them.
- **"Five" independent parameters** (A-5 = B-29 = C-25, Ch 1): eight.
- **"A quarter of the way"** (A-6 = B-30 = C-24, Ch 1): halfway (π/8 on
  0…π/4).
- **"They add at T = 20"** (A-13 = B-22, Ch 5): rewrite as A-13 gives it.
  Only T = 50 stands out, where the terms nearly cancel.
- **Exercise 9.14, "a part in 10¹⁰"** (A-19 = B-12): the exercise's own
  10⁸ V/m case gives 1.7 × 10⁻⁷. Use B-12's wording.
- **The electron's g sign** (B-3, B-13, B-26):
  - Add ONE convention note, at the first place the book cites the QM book
    for g (the earliest chapter among 3, 9 and 12): the quantum mechanics
    book, §8.4.1, writes μ = γS with g = −2.0023, while this book uses
    g = +2 with an explicit minus sign.
  - Fix the three citations so they don't misdescribe that section. It
    never says "Pauli equation" (B-3).
- **The name for THEORY.md** (A-23/A-25 = B-7/B-24 = C-16/C-31): use "the
  course's theory companion" everywhere (the Introduction defines it). In
  the PDF the reader has no file called THEORY.md.
- **Unlinked references** (A-7, A-8, A-9, A-12, A-20, A-22, A-26; B-10,
  B-23, B-28, B-38; C-13, C-15, C-22, C-26, C-28, C-30): convert EVERY
  bare "§N.k", "Section N.k", "Sub chapter N.k" or "Chapter N" that means
  this book into a Markdown link to the exact anchor, the Introduction
  included. This covers Chapter 2's references to Chapters 1 and 12,
  Chapter 4's to Chapter 6, and Chapter 10's six to Chapter 1 (use B-10's
  anchors). Example and Exercise references stay plain text.
- **Bibliography format** (A-10, A-21 = C-14, Ch 3 and Ch 10): the
  `site/BOOKS.md` form, `Initials Surname, *Title*, Journal/Publisher,
  Year.`
- **Example 6.6 label** (C-1): it prints a relative error labelled as
  absolute. Change the printed header in `ch06.py` and re-paste the quoted
  block.
- **A-14 (Introduction):** quote 3 × 10⁻⁶, as Chapter 5 does.
- **A-18 (Ch 7 and Ch 8 double-well energies):** make the two quotes
  consistent. Either quote the same value, or say each comes from its
  chapter's own grid.
- **A-24 (Ch 2's promise about Chapter 12):** soften the promise to what
  Chapter 12 delivers. Don't add material.
- **C-33 (tunneling against tunnelling):** use "tunneling" throughout,
  following the quantum mechanics book.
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
- Word counts stay within 11,500–12,500. The Introduction's limit is
  6,000–8,000 for prose; link URLs may push the checker's count over.
- No AI or model names in any file.
- Don't commit; the coordinator commits each range.

## Verify
From `~/Projects/examples-wt/books-aqm`, with
`export PATH=~/.venvs/examples/bin:$PATH`:

    make -C advanced-quantum-mechanics book-check CH=N      # each of your chapters: ok, 0 failed
    python3 site/build.py --out ~/scratch/qc/books/advanced-quantum-mechanics/proof/site-fix-<LETTER>

## Log
Log every fix in
`~/scratch/qc/books/advanced-quantum-mechanics/proof/applied-<LETTER>.md`:
- one line per fix: finding id → file and line → what changed;
- `SKIPPED: reason` for anything you couldn't apply.
