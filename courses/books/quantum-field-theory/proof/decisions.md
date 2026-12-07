# quantum-field-theory book proofreading: decisions (after the three cross-reviews)

Sources: `A.md`, `B.md`, `C.md` (findings) and `review-A.md`, `review-B.md`,
`review-C.md` (verdicts), all in
`~/scratch/qc/books/quantum-field-theory/proof/`.

Rule: a finding is accepted when its finder and at least one other reviewer
accept it.

## Verdicts
- **Accepted:** every finding of A (A-1…A-25), B (B-1…B-27) and C
  (C-1…C-29), except A-11.
- **A-11 (Ch 4, "Chapter N" link text pointing at a section):** rejected
  by both B and C. BOOKS.md uses this form, and other chapters do the same.
  Make no change.
- **B-25 / C-21 (plural or range chapter references in the
  Introduction):** accepted, since B and C found it independently. Link
  them, as the quantum mechanics book does.
- **Duplicates:** apply each group once, using the maps in the review
  files.

## Chosen fixes, where the proposals differ
- **Crossing in Ch 10 §10.4.2** (A-20 = B-7 = C-11): take the smallest
  edit. Keep the stated moves, name the crossed reaction e⁻μ⁺ → e⁻μ⁺, and
  note that its tree-level |M|² is the same function. Check that the
  surrounding text (the "t > 0 and s < 0" sentence, the Bhabha check) is
  consistent with that reaction.
- **Noether-current sign** (A-18 = C-8 in Ch 9, B-22 in Ch 8 and Ch 12):
  in Ch 9 use C-8's wording with A-18's links. In Ch 8 and Ch 12 add
  B-22's half-sentence, which says the current is the one Chapter 2
  derives for the e^{−iα} rotation.
- **A-6 (Ch 2, Example 2.10 rotation sign):** use A's text-only
  alternative. `ch02.py` stays unchanged.
- **Citation format** (C-29 = B-20): bring the Further-reading entries of
  Ch 3 AND Ch 8 to the BOOKS.md form, `Initials Surname, *Title*,
  Journal/Publisher, Year.`, with no volume or pages.
- **"596 index combinations"** (A-16 = B-24 = C-20, the Introduction):
  replace it with "checked over every index combination". No count.
- **Ch 12 line ~98** (A-23 / B-1 / C-18 with A-25 / B-3): these edit the
  same sentence. Apply them together, once.
- **Exercise 6.22 sentence** (B-17, C-6 first item): use B-17's fix.
- **Factor 2 in Δp** (A-1 = B-23 in Ch 1; A-2 in the Introduction): Δp is
  m/2 at Δx = 1/m. Say "Δp exceeds m/2", or move the threshold to
  Δx = 1/(2m).
- **Bhabha sign in Exercise 10.19** (A-19 = B-6 = C-12): the factor is η,
  not (−η).
- **m_W and Δr in Ch 12 §12.4.3** (A-24 = B-2 = C-17): state that the
  rise holds with the on-shell sin²θ_W = 1 − m_W²/M_Z², solved together
  with m_W, as ch12.py does. Note that with the fixed 0.2311 the same
  formula lowers m_W.
- **`radial_fourier_3d`** (A-13 = B-14 = C-23, Ch 6): it is introduced in
  §1.4.2.
- **Gaussian overlap, Example 3.3** (A-9 = C-27): the formula is the
  amplitude, and the printed 0.9462 is its square. Fix the wording.
- **Unlinked references** (all lists): convert EVERY bare "§N.k",
  "Section N.k", "Sub chapter N.k" or "Chapter(s) N" that means this book
  into a Markdown link, the Introduction included. Example and Exercise
  references stay plain text.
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
  program's real output. Fix Example 12.6's noisy rows (h = 1e-5, 1e-6)
  by printing a bound instead.
- Word counts stay within 11,500–12,500. The Introduction's prose limit
  is about 8,000; link URLs may push the checker's count over.
- No AI or model names in any file.
- Don't commit; the coordinator commits each range.

## Verify
From `~/Projects/examples-wt/books-qft`, with
`export PATH=~/.venvs/examples/bin:$PATH`:

    make -C quantum-field-theory book-check CH=N      # each of your chapters: ok, 0 failed
    python3 site/build.py --out ~/scratch/qc/books/quantum-field-theory/proof/site-fix-<LETTER>

## Log
Log every fix in
`~/scratch/qc/books/quantum-field-theory/proof/applied-<LETTER>.md`:
- one line per fix: finding id → file and line → what changed;
- `SKIPPED: reason` for anything you couldn't apply.
