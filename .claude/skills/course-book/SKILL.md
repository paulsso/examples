---
name: course-book
description: Turn a course in this repo into a proofread, college-level textbook (book/ chapters + self-checking example programs + PDF), using the write → verify → three-proofreader → fix → PR loop that produced the computational-physics, c-programming and cpp-game-engine books. Use when asked to write, expand, proofread or fix a course book, to continue that work, or to bring a book in line with changed course code.
---

# Course books: how they are made, and where the work stands

This skill lets a fresh session continue the course-book work without the
history of the sessions that started it. Read it all before acting. Then
read `STATUS.md` (next to this file) for the current state, and
`site/BOOKS.md` for the exact chapter format.

## What a course book is

- **Content.** A course's `THEORY.md` is the outline. The book fills out the
  chapters the course already has, and adds no new chapters. New courses
  come from the `new-course` skill, which writes `THEORY.md` first.
- **Structure:**
  - `<course>/book/00-introduction.md`, then `01-<slug>.md` … `NN-<slug>.md`;
  - one self-checking example program per chapter, `<course>/book/examples/chNN.<ext>`.
- **Length:** 300–400 A4 pages per book. Fewer than 300 after proofreading
  is acceptable. The per-chapter target is about 150,000 words divided by
  the number of chapters:
  - 12 chapters: 11,500–12,500 words each;
  - 15 chapters: 9,500–10,500 words each.
- **Levels** (checked by `site/book_check.py`):
  - `# Chapter N — Title`;
  - `## N.k` sub chapters, then `### N.k.m` sections;
  - `#### topic`, each with at least one `**Example N.j**`;
  - every section ends with `#### Exercises`, with at least two
    `**Exercise N.j.**` items, each answered in `<details>`;
  - `## Further reading` last.
- **Explanations are generous.** The author's explicit request: analogies,
  comparisons (small tables are welcome) and callbacks to earlier sections,
  linked to the exact section.
- **Every number is verified.** Each chapter's program prints, and
  `CHECK`s against an independent value, every number and output the
  chapter states. Each ```` ```text ```` block in the chapter must appear
  verbatim in the program's stdout. Programs are deterministic: seeded RNGs,
  and no timings, addresses or thread IDs. Performance claims are asserted
  only as orderings or loose ratios.
  - C and C++ programs build with ASan and UBSan, and must never execute
    undefined behaviour or leak.
  - Numeric exercise answers are checked under a printed
    `--- Exercise answers` section that the chapter does not quote.
- **Reference convention:**
  - Every reference to the book itself is a Markdown link, e.g.
    `[§5.2](05-x.md#52-…)` or `[Chapter 5](05-x.md)`.
  - Example and Exercise references are plain text.
  - Standards are cited in plain text, never linked: `C11 §6.5.5p6`,
    `C++20 [class.copy.ctor]`.
  - A sister book is cited as "the C book, §5.3".
- **PDF** (`site/pdf.py`, WeasyPrint): no hyperlinks. In-book references
  print as "(p. N)", and citations point to a numbered bibliography built
  from the chapters' Further reading lists.
- **No AI or model names** anywhere in repository files, commits or PR text.

## Infrastructure (already in place; reuse it)

- **`site/book_check.py <course> [--chapter N] [--target LO-HI]`:** checks
  structure and numbering, runs `book/examples/build/chNN`, and checks that
  every text block is in its output. Word counts outside the target are
  reported but do not fail the check.
- **Per-course `book-check` Makefile target.** Copy the one in
  `cpp-game-engine/Makefile` (C++), or in `c-programming/Makefile` or
  `computational-physics/Makefile` (C). The root `make book-check` picks up
  every course that has a `book/` directory. Add `book/examples/build/` to
  the course's `.gitignore`.
- **`book_check.h`** (in any existing `book/examples/`): `example("N.j", "title")`,
  `CHECK(cond, fmt, ...)`, `CHECK_CLOSE(got, want, tol, msg)` and
  `book_finish(N)`. It compiles as C and C++.
  - **Python courses:** `book/examples/book_check.py` (in the quantum and
    radar courses) has the same functions and printed format, and puts the
    course directory on `sys.path` so a chapter can `import` the course
    module. The `book-check` target writes a two-line wrapper
    `book/examples/build/chNN` that runs `chNN.py`. To add both to another
    Python course, copy the target from `quantum-mechanics/Makefile` and the
    helper.
  - For Rust or shell courses there is no helper yet. Write an equivalent
    first (same printed format: `--- Example N.j: title` and a final
    `Chapter N examples: X checks passed, Y failed`, with exit status 1 on
    failure). Then wire `book-check` to run it as `book/examples/build/chNN`.
- **Reusing the course's code:** a chapter program can include it with
  `#define main course_main` / `#include "../../main.c"` / `#undef main`.
- **Verification commands** (from the repo root):

      make -C <course> book-check [CH=N]
      make -C <course> run          # and `theory`, if the course has it
      make book-check
      python3 site/build.py --out <scratch>/site     # fails on any broken link/anchor
      python3 -m unittest discover -s site/tests
      python3 site/pdf.py <course> --out <scratch>/pdf   # prints the page count

## The loop (one course at a time)

1. **Infrastructure.** Add the `book-check` target, `book_check.h` (or the
   language equivalent), the `.gitignore` entry and the word target. Commit.
2. **Write.** Start one writer agent per chapter, plus one for the
   Introduction, all in parallel and in the background. Each gets
   `briefs/writer-brief.md` filled in for the course: language, flags,
   chapter list with file names, word target, sister-book examples and the
   reader level.
   - Each writer has its own scratch subfolder: agents sharing one folder
     clashed.
   - As each writer reports, run `make -C <course> book-check CH=N`,
     spot-check its claims, then commit and push that chapter alone.
   - Writers report errors they found in THEORY.md, DOCUMENTATION.md or the
     course code. Collect these for the user; don't fix course code unasked.
3. **Build.** Run the full verification list above. Check that the PDF page
   count is 300–400. Render a page or two
   (`pdftoppm -f P -l P -r 80 -png`) to check that the math glyphs print.
4. **Proofread.** Start three proofreader agents with
   `briefs/proof-brief.md`, in three reading orders: A front to back,
   B back to front, C from the middle. They write findings only, to
   `proof-<course>/A.md`, `B.md` and `C.md`, and edit nothing.
   - Add a "things already known to check" list. It should cover the
     Introduction's quoted figures, the THEORY.md corrections the writers
     reported (check that every chapter uses the corrected fact), and any
     doubtful citations.
5. **Compare notes.** Send each proofreader `briefs/review-instructions.md`
   (resume the same agents with SendMessage, so they keep their context).
   Each writes `review-X.md` with CONFIRM, AMEND or REJECT on each of the
   other two readers' findings, and marks duplicates.
6. **Decide.** Write `decisions.md` from `briefs/decisions-template.md`.
   - A finding is accepted when its finder plus at least one other reviewer
     accept it.
   - Choose one wording wherever the amendments differ.
   - Split the files by chapter range, with no file shared between agents
     (for 15 chapters: A 00–05, B 06–10, C 11–15).
7. **Apply.** Resume the three agents to apply the fixes in their ranges and
   log them in `applied-X.md`. Commit each range as it passes `book-check`.
   - A proofreader may correctly refuse a wrong clause in `decisions.md`.
     Check its evidence.
8. **Re-verify, PR, merge.** Run the whole verification list again.
   - Open the PR with `gh api repos/<owner>/<repo>/pulls` (only `gh api`
     REST works here). Use these sections: summary, verification, errors
     found in the course text.
   - **Merge only with the user's explicit go-ahead for that PR.** An
     earlier "merge when done" covered the book loops. A merge of PR #19
     without a fresh go-ahead was blocked by the permission check, so ask.
   - After a merge, restart the working branch from `origin/main`.

**Backups.** The branch `book-work-notes` (never merged) holds the plan,
every brief and the full proofreading notes of the three finished books.
Update its `PLAN.md` at milestones, if the session can push to it.

**Session limits.** Commit and push each verified chapter as it lands, so a
usage limit or context reset loses at most the chapters in flight. Agents
can be resumed with SendMessage after a limit resets.

## When course code changes under a book

The books teach through the course's code and its bugs. If the course code
is fixed later, follow `briefs/codefix-brief.md`:
- Keep the lesson by running a verbatim copy of the original code in the
  chapter program (`namespace first_version { … }`).
- Call it the first version in the prose, and say the course now has the
  fix.
- Make quoted excerpts match the current code exactly.

## The user's standing preferences for this work

- Fill out existing chapters; add none. Be generous: analogies, comparisons,
  callbacks.
- Verify every example by a program.
- Make the theory the main text of the PDF, with no hyperlinks, citations
  to a numbered bibliography, and 300–400 pages (fewer than 300 is fine
  after proofreading).
- Three independent proofreaders compare notes before fixes are applied.
- Course-code fixes need the user's go-ahead. The last instruction was to
  fix them *without* adding unit tests.
- Commits end with the session's attribution trailers, and PR bodies with
  the generated-by line. No model names in commits, files or PRs.
