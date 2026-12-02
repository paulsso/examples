# Course books: working notes and plan

This branch (`book-work-notes`) is a backup of working material for the
course books. It is **never merged**. The books themselves live on the
working branch and in `main`. Use this branch to resume the work in a new
session.

## Where things stand (updated at each milestone)

| Step | Status |
|---|---|
| Computational physics book: 12 chapters + Introduction written, `make book-check` passes | done |
| Expanded to 300–400 pages (149,020 words, 305 pages A4) | done |
| Three independent proofreaders (A, B, C): findings | done: 67 findings |
| Cross-review (compare notes) | done: 66 accepted, 1 rejected (C-20), 3 amended |
| Apply corrections (A: 00–04, B: 05–08, C: 09–12) | done: all accepted fixes applied; 149,565 words, 306 pages |
| Re-verify (book-check, `make -C computational-physics run`, site build, site tests, `site/pdf.py`), commit, merge PR #16 | done (merging) |
| C Programming book (12 chapters), same loop | **applying proofreading fixes**: 52 findings, all accepted (5 amended); reference convention adopted (linked § = book, plain 'C11 §' = standard); see proofreading/c-programming/decisions.md |
| C++ Game Engine book (15 chapters), same loop | queued, after C Programming |

The user's decisions so far:
- **Length:** 300–400 pages per book is the target. Falling below 300 after
  proofreading corrections is acceptable (computational physics).
- **Content:** fill out the existing chapters. Don't add new ones. Make the
  theory explanations generous: analogies, comparisons and callbacks to
  earlier sections.
- **Structure:** chapter → sub chapter → section (+ section exercises) →
  topic (+ topic examples).
- **Verification:** every number in a book comes from a self-checking
  example program (`make book-check`).
- **Quality:** three independent proofreaders per book, who then compare
  notes. A fix is applied when its finder plus at least one other reviewer
  accept it.
- **PDF:** no hyperlinks; citations point to a numbered bibliography.
- **Merging:** merge each book to `main` when its loop is done.

## The loop for each remaining course

1. **Infrastructure.** Copy `book_check.h` from
   `computational-physics/book/examples/`; it compiles as C and C++. Add a
   `book-check` Makefile target modelled on
   `computational-physics/Makefile` (use `CXX` and `-std=c++17` flags for
   cpp-game-engine). `site/book_check.py` is language-agnostic: it runs
   `book/examples/build/chNN`.
2. **Write the chapters.** One writer per chapter, using
   `briefs/book-brief.md` adapted to the course. Write straight to the
   final length (12 chapters: about 12,000 words each; 15 chapters: about
   10,000 each, as `book_check.py` counts them), with the "Explanations"
   style rule of `site/BOOKS.md` from the start, so no separate expansion
   pass is needed. Set `TARGET_WORDS` in `site/book_check.py` per course,
   or pass it in.
3. **Check and build.** Verify each chapter (`make book-check CH=N`), commit
   and push each one as it passes, then build the PDF and check the page
   count.
4. **Proofread.** Three proofreaders with `briefs/proof-brief.md`, in three
   reading orders (front to back, back to front, from the middle). Then
   compare notes, then `decisions.md`, then apply fixes by chapter range
   with no shared files.
5. **Re-verify, open a PR, merge.**

## Files here

- `briefs/book-brief.md`: chapter writer brief (pilot)
- `briefs/expand-brief.md`: the expansion pass brief (pilot)
- `briefs/proof-brief.md`: proofreader brief
- `proofreading/computational-physics/`: A.md, B.md, C.md (findings);
  review-A/B/C.md (cross-review verdicts); decisions.md (consolidation);
  applied-A/B/C.md (fix logs); *-work/ (the proofreaders' check scripts)
