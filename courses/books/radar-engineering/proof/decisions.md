# radar-engineering book proofreading: decisions (after the three cross-reviews)

Sources: `A.md`, `B.md`, `C.md` (findings) and `review-A.md`, `review-B.md`,
`review-C.md` (verdicts), all in
`~/scratch/qc/books/radar-engineering/proof/`.

Rule: a finding is accepted when its finder and at least one other reviewer
accept it.

## Verdicts
- **Accepted:** every finding of A (A-1…A-34), B (B-1…B-30) and C
  (C-1…C-36), except those listed below.
- **Rejected or withdrawn:**
  - **A-9:** rejected by B and C. The text is right: a fraction u/τ of the
    half-width τ is u.
  - **A-14, A-19:** withdrawn by A, rejected by C. "[Chapter N](…#anchor)"
    is the BOOKS.md form.
  - **A-34:** withdrawn by A.
  - **C-3:** withdrawn by C.
  - **C-16:** C withdrew its direction; the citation format is decided
    below.
- **Duplicates:** apply each group once, using the maps in the review
  files. Where the fixes differ, use the one review-A.md names: B-13 over
  A-23, C-5 over B-14, and B-4's wording for C-17.

## Chosen fixes, where the proposals differ
- **Carrier convention** (A-18 = B-18 = C-35, with C-27). All three
  reviews agree on `√2·Re{s(t) e^{+i2πf_c t}}` throughout, so that `|s|²`
  is the cycle-averaged power, as in Ch 5 and the `rect_pulse` docstring.
  Edits:
  - **Intro** (~line 747): add the √2.
  - **Ch 1 §1.1.2** (~258–267): add the √2 and demodulate with
    `√2 e^{−i2πf_c t}`. Example 1.5's echo is `√2 cos(…)`.
    - The product equals the `2cos·e^{−i…}` that `ch01.py` averages, so the
      output doesn't change. If the program's printed label names the
      factors, make it match.
  - **Ch 4 §4.2.1** (~502): add the √2; the mixers become `√2 cos` and
    `−√2 sin`.
  - **Ch 6** (~92) and **Ch 7** (~50): add the √2.
  - **Ch 5:** unchanged.
  - **C-27** needs no edit of its own.
- **Citation format** (B-28, C-16, B-9): use the BOOKS.md form that every
  other book in this repository uses, `Initials Surname, *Title*,
  Journal/Publisher, Year.`, with no volume or pages.
  - Convert the Further-reading lists of Ch 5, Ch 11 and Ch 12, which use
    the article form, to it.
  - Make repeated works word-for-word identical across chapters: Taylor
    1955, Marcum 1960, Swerling 1960, Cumming and Wong (A-2: one title,
    with its subtitle) and Richards, Scheer and Holm.
  - C (09–12) owns Ch 11 and Ch 12. B (05–08) owns Ch 5.
- **PDF citation numbering** (C-12, C-13, C-14, C-15; A's C-14 AMEND):
  **fixed in `site/ssg/book.py` by the coordinator on a separate branch.**
  Make no text edits for these. In particular, don't add a second Nyquist
  entry and don't reword the "Nyquist rate" mentions.
- **A-8** (Intro 10.103 vs 10.104 km): use C's AMEND. Change only the
  Intro, to "about 10.1 km".
- **A-21** (Ch 6 Exercise 6.22): use B's AMEND. A complex ADC at about
  1 MHz can represent beats from 0 to −1.0 MHz without ambiguity. It needs
  an anti-alias filter centred on −0.5 MHz, or an LO offset; with a
  symmetric low-pass filter it must sample at 2 MHz.
- **A-29 = B-6 = C-10** (Ch 10, SMI): "takes about 3N (K ≈ 50)". At 4N
  the loss is 1.14 dB.
- **B-11 = B-30** (Example 8.2 cancellation): fix `ch08.py` so it prints
  1.0007e-07. Compute β/(1 − β) without cancellation (for example from
  `expm1`, or as a closed form), re-paste the block, and tighten the
  CHECK's tolerance so it can fail. Also tighten the other can't-fail
  CHECKs B found (ch01, 02, 06, 07, 09, 11) to a relative tolerance, each
  in its own file's range. A check that would then fail is a finding:
  report it.
- **FMCW velocity span** (A-32 = B-24 = C-22):
  - In the Intro and at Ch 12's first statement of the span, give the true
    span, ±15.81 m/s.
  - Say once that the module's axis (±16.22 m/s) uses the sweep-start
    wavelength.
  - (The module is being fixed separately. Phrase this so it stays true:
    "the course's first version of the axis used …".)
- **Bare references** (A-10, A-15, A-25, A-28, A-31, B-1, B-12, B-22, C-7,
  C-11, C-18, C-29, C-32, …): convert EVERY bare "§N.k", "Section N.k",
  "Sub chapter N.k" or "Chapter(s) N" that means this book into a Markdown
  link to the exact anchor, the Introduction included. Example and
  Exercise references stay plain text. Sister-course references stay plain
  text; the Intro's "its Chapter 7" (A-1 = B-23 = C-21) becomes plain text.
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
  checker's count somewhat over, which is acceptable. Chapters 1, 4, 7 and
  10 are at the limit, so trim to offset added prose. The Introduction's
  prose limit is about 8,000.
- No AI or model names in any file.
- Don't commit; the coordinator commits each range.

## Verify
From `~/Projects/examples-wt/books-radar`, with
`export PATH=~/.venvs/examples/bin:$PATH`:

    make -C radar-engineering book-check CH=N      # each of your chapters: ok, 0 failed
    python3 site/build.py --out ~/scratch/qc/books/radar-engineering/proof/site-fix-<LETTER>

## Log
Log every fix in
`~/scratch/qc/books/radar-engineering/proof/applied-<LETTER>.md`:
- one line per fix: finding id → file and line → what changed;
- `SKIPPED: reason` for anything you couldn't apply.
