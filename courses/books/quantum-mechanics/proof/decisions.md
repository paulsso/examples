# quantum-mechanics book proofreading: decisions (after the three cross-reviews)

Sources:
- Findings: `A.md`, `B.md`, `C.md`.
- Verdicts: `review-A.md`, `review-B.md`, `review-C.md`.
- All are in `~/scratch/qc/books/quantum-mechanics/proof/`.

Rule: a finding is accepted when its finder and at least one other reviewer
accept it.

## Verdicts
- **Accepted:** every finding of A (A-1…A-30), B (B-1…B-30) and C
  (C-1…C-21), except A-19.
- **Rejected:** A-19 (Ch 9, Exercise 9.21, deuteron). It was withdrawn by
  A, and B and C read it as acceptable. Make no change.
- **Duplicates** (use the duplicate maps in the review files): apply each
  group once.

## Chosen fixes, where the proposals differ
- **17 ms, not 17 s** (A-2 = B-23 = C-15, Ch 2 §2.3.2): "about 17
  milliseconds times σ₀² in mm²". Any of the three wordings will do.
- **The Li²⁺ line** (A-21 = B-8 = C-4, Ch 10, Exercise 10.9): rewrite the
  garbled sentence. 121.568/9 = 13.508 nm includes hydrogen's reduced mass;
  the infinite-mass value is 121.502/9 = 13.500 nm. Make the printed and
  checked numbers in ch10.py's exercise answers agree with the text.
- **Deuteron** (A-8 = B-18 = C-17, Ch 4, Exercise 4.12): use C-17's
  wording. Binding needs z₀ > π/2, and a second s state needs
  z₀ > 3π/2; the deuteron is just over the first threshold.
- **Hard-wall sign** (A-22 = B-7, Ch 10, Exercise 10.25 and §10.4.2):
  moving the wall outward RAISES the energy (dE/da = +½u′(a)²). Fix the
  answer, and also the section sentence "pushing the wall in from 0 to
  a", as A-22 notes.
- **Example 10.20** (A-23, B-10): use A-23. Don't print the
  LAPACK-dependent "garbage" eigenvalues. Print a platform-independent
  statement (the error exceeds 1 hartree) and keep the check. Fix the
  prose "exactly the permitted size" to what is true (about a quarter of
  it, or drop the claim). Re-paste the output.
- **Exercise 4.9** (A-9, B-20): use B-20's fix ("the even-state formula
  for level 2"). No program change.
- **Exercise 11.14, fine structure** (A-24 = B-3, plus C-7): use A's
  combined rewrite in `review-A.md` (AMEND of C-7). Link §10.3.2 and
  Example 10.17. 2p₃/₂ lies about 4.5 × 10⁻⁵ eV above the pair
  2s₁/₂, 2p₁/₂, which only the Lamb shift (about 4.4 × 10⁻⁶ eV) separates;
  the answer adds the linear-to-quadratic remark. Also drop "this book does
  not treat fine structure" wherever it appears.
- **Ch 11 citation format** (C-6, A-25, B-6): use the `site/BOOKS.md`
  form, `Initials Surname, *Title*, Journal, Year.`, as A-25 and C-6 give
  it (e.g. "C. M. Bender and T. T. Wu, *Anharmonic oscillator*, Physical
  Review, 1969."). No volume or pages.
- **Exercise 11.17 exponent letter** (B-5 = C-21): use `q` for the
  exponent, as C-21 gives it.
- **The Introduction's dependency table** (A-27 = B-27 = C-13): apply
  B-27's edits (Ch 12 uses Ch 9 and 11; Ch 11 uses Ch 4 and 6), plus
  C-13's softening of "Chapter 6 is a branch that nothing later needs". It
  must agree with each chapter's opening.
- **The Introduction's WKB prefactor** (A-12 = B-29 = C-12): "tends to 4"
  only at E = V₀/2; in general it is 16E(V₀−E)/V₀².
- **Davisson–Germer** (A-1 = C-11, Introduction): 50.9° belongs to 54 eV
  electrons (0.1669 nm); 100 eV would give 34.8°. Fix the sentence.
- **A-11 (Ch 5 §5.4.2):** add "for the oscillator" (or "for smooth
  potentials"), with a link to Ch 4, Example 4.20 if that fits.
- **B-15 (unlinked references in Ch 6):** apply it, but drop its side
  remark about Ch 5 line 64; that names a module block, not a part of the
  book.
- **B-11 (Ch 9, 40+ "[Chapter N](…#section)" links):** apply it. Where the
  target is a section, make the link text "§N.k" (or "§N.k.m") to match.
  Low priority, but make the text agree with the target.
- **Unlinked references** (A-5/6/10/14/15/17/26, B-1/12/13/15/21/25, C's
  lists): convert EVERY bare "Section N.k", "Sub chapter N.k",
  "Chapter N" or "§N.k" that means this book into a Markdown link to the
  exact anchor. That covers the Introduction body and Ch 3, 4, 6, 7, 8
  and 12. Example and Exercise references stay plain text.
- **The Ch 8 table broken by `|`** (A-29 = B-30 = C-20): write the kets
  without a `|` inside code spans in table cells, e.g. `↑z` / `+z`, or
  move the kets out of the table. The table must render on GitHub.
- **A-30 (Introduction):** "at most about eight significant digits" is
  false. Reword to what is true ("printed to the precision the check
  supports"), or drop it.
- **Everything else:** apply the finder's fix as written, with any
  AMEND in the review files.

## Who edits what (no two agents on the same file)
- **A:** `00-introduction.md` and `01`–`04` (and `ch01`–`ch04.py`).
- **B:** `05`–`08` (and `ch05`–`ch08.py`).
- **C:** `09`–`12` (and `ch09`–`ch12.py`).

A finding belongs to the file that contains the text being changed,
whoever found it. Cross-chapter findings are split by file: the
Introduction parts go to A, Ch 3 to A, Ch 12 to C, and so on.

## Rules
- Make the smallest edit that fixes each problem.
- Keep headings: other chapters link to the anchors, so never rename one.
- Keep labels, numbering and every ```` ```text ```` block.
- A changed number in prose or in an exercise answer must be printed and
  CHECKed in the program (the exercise-answer section is unquoted). If a
  quoted output must change, change the program and re-paste its real
  output.
- Word counts stay within 11,500–12,500 (the Introduction is 6,000–8,000).
- No AI or model names in any file.
- Don't commit; the coordinator commits each range.

## Verify
From `~/Projects/examples-wt/books`, with
`export PATH=~/.venvs/examples/bin:$PATH`:

    make -C quantum-mechanics book-check CH=N          # each of your chapters: ok, 0 failed
    python3 site/build.py --out ~/scratch/qc/books/quantum-mechanics/proof/site-fix-<LETTER>

## Log
Log every fix in `~/scratch/qc/books/quantum-mechanics/proof/applied-<LETTER>.md`:
- one line per fix: finding id → file and line → what changed;
- `SKIPPED: reason` for anything you couldn't apply.

If writing the file is refused, put the log in your report.
