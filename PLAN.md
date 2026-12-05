# Course books: working notes and plan

This branch (`book-work-notes`) is a backup of working material for the
course books. It is **never merged**. The books themselves live on the
working branch and in `main`. Use this branch to resume the work in a new
session.

**New courses and their books (December 2026):** the four quantum courses and radar-engineering, and the books planned for them, are resumed from [`courses/PLAN.md`](courses/PLAN.md).

## Where things stand (updated at each milestone)

| Step | Status |
|---|---|
| Computational physics book: 12 chapters + Introduction written, `make book-check` passes | done |
| Expanded to 300–400 pages (149,020 words, 305 pages A4) | done |
| Three independent proofreaders (A, B, C): findings | done: 67 findings |
| Cross-review (compare notes) | done: 66 accepted, 1 rejected (C-20), 3 amended |
| Apply corrections (A: 00–04, B: 05–08, C: 09–12) | done: all accepted fixes applied; 149,565 words, 306 pages |
| Re-verify (book-check, `make -C computational-physics run`, site build, site tests, `site/pdf.py`), commit, merge PR #16 | done (merging) |
| C Programming book (12 chapters), same loop | done: 150,386 words, 371 pages; proofread (52 findings, all accepted); merging |
| C++ Game Engine book (15 chapters), same loop | done: 157,137 words, 373 pages; proofread (A 16, B 47, C 29 findings; all accepted, formatting nits optional); bibliography de-duplicated for all books (62d99fa); merged as PR #18 (546e6bf) |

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

## Resume point: C++ Game Engine (as of the C book merge, PR #17 → d1aee2b)

- The working branch `ccr-7db3b10f-ribepf` has been restarted from `main` (d1aee2b) and is clean. Nothing for the C++ book exists yet.
- Course facts:
  - 15 chapters (THEORY.md: 1 From C to C++, 2 Classes & RAII, 3 Game Math, 4 Templates & the STL, 5 Polymorphism & Virtual Dispatch, 6 Move Semantics & Smart Pointers, 7 Memory & Performance, 8 ECS, 9 Game Loop & Timing, 10 Events & Input, 11 Collision & Physics, 12 Renderer Abstraction, 13 Pathfinding & AI, 14 Concurrency: A Job System, 15 Mini Game).
  - Course flags `-std=c++17 -Wall -Wextra -pedantic -O2 -pthread`; theory examples use `-std=c++20` plus a sanitized build (ASan+UBSan).
- Next steps:
  1. Infrastructure: copy `book_check.h` (it compiles as C++). Add a `book-check` target to `cpp-game-engine/Makefile` that builds with `$(CXX) -std=c++20 -Wall -Wextra -pedantic -O1 -g -pthread -fsanitize=address,undefined -fno-sanitize-recover=undefined`, then calls `python3 ../site/book_check.py cpp-game-engine`. Give `site/book_check.py` a per-course word target (15 chapters → about 9,500–10,500 words each, for ~370 pages).
  2. Brief: adapt `briefs/c-book-brief.md` to C++. Give each writer its own scratch subfolder (agents sharing the scratchpad top level clashed twice).
  3. Write: one writer per chapter plus the Introduction. Verify and commit each chapter as it lands.
  4. Build the PDF and check pages (300–400); proofread with three readers using `briefs/c-proof-brief.md` adapted, in their own `proof-cpp/` folders. Adopt the same reference convention (linked § = book, plain "C11/C++20 §" = standard). Then decisions, applying fixes by chapter range, re-verifying, opening a PR and merging.

## Resume point: C++ proofreading (as of f265f24)
- All 15 chapters + Introduction are committed on `ccr-7db3b10f-ribepf`; `make -C cpp-game-engine book-check` passes 15/15; site build, site tests, `make run`/`theory` pass; PDF 374 pages.
- Three proofreaders (A front-to-back, B back-to-front, C from Ch 8) write to proof-cpp/A.md, B.md, C.md using briefs/cpp-proof-brief.md. Then: cross-review (review-X.md), decisions.md, apply fixes by range (A: 00–05, B: 06–10, C: 11–15), re-verify, PR, merge.
- Course-code bugs found by writers (documented in the book, code unchanged; fixing awaits the user's go-ahead): EventBus::dispatch reentrancy, theory bus iterator, Subscription self-move, draw_text overflow, Animation % 0, draw_scene width, Player invariant, slerp guard, ArenaAllocator aligns offset not address, ObjectPool::release unchecked, ThreadPool ctor terminate, THEORY fnv1a offset basis.

## Status after the C++ proofreading (aee7259)
- All three books are done. Fixes applied: applied-A/B/C.md. One decision clause was wrong and correctly skipped by C: `-D_GLIBCXX_DEBUG` does not catch the one-element dangling `priority_queue::top()`; only `-D_GLIBCXX_SANITIZE_VECTOR` does.
- Remaining open offer to the user: fix the course-code bugs listed above (not done without their go-ahead).
