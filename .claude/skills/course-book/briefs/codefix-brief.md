# Brief: bring a book in line with fixed course code

<!-- Template, as used for cpp-game-engine (PR #19). Replace the commit, the list of changes and the chapter ranges. -->

The course code in /home/user/examples/cpp-game-engine/ has just been FIXED (commit f903af5; see `git show f903af5 -- cpp-game-engine/main.cpp cpp-game-engine/theory_examples.cpp cpp-game-engine/THEORY.md cpp-game-engine/DOCUMENTATION.md`). The pre-fix files are saved at
<SCRATCH>/main.cpp.orig and theory_examples.cpp.orig.

The book (cpp-game-engine/book/) was written against the OLD code and often teaches through its bugs ("the course's arena aligns the offset…", "the course's dispatch() never returns on a cycle", Exercise "find the bug in Animation"). Your job: make your chapters true again for the fixed code, keeping their teaching.

## What changed in the code
main.cpp:
1. `Player`: `take_damage`/`heal` ignore negative amounts (and don't overflow); constructor clamps a negative max_hp to 0. Invariant 0 <= hp <= max_hp always holds.
2. Ch 7 header comment: "~100x faster" → "tens of times faster … (about 70x in THEORY.md's run)".
3. `ArenaAllocator::allocate` aligns the ADDRESS (padding = `-address & (align-1)`), returns nullptr for a non-power-of-two alignment, and tests fit by subtraction (no wrap). `alloc_array<T>` returns nullptr if n*sizeof(T) would overflow. For alignments <= 16 results are identical to before.
4. `ObjectPool`: `acquire()` resets the slot to `T{}`; `release(const T*)` now returns bool, refusing (false, no change) a foreign pointer (checked with `std::less`) or a double release; a `live_` array tracks slots in use.
5. `EventBus::dispatch()`: swaps the queue into a local first (double buffer), so events published by handlers wait for the NEXT dispatch (a ping-pong cycle advances one hop per call; no infinite loop). The handler list is walked by index over its ORIGINAL size through a reference to the mapped vector (survives rehash), and each handler is copied before it runs. Handlers subscribed during dispatch run from the next event on.
6. `ConsoleRenderer::draw_text`: clips the row first, computes the visible range in 64-bit arithmetic (no signed overflow for any x), writes only visible glyphs.
7. `Animation`: `update` returns early if `frames` is empty or seconds_per_frame <= 0; `current()` returns ' ' when empty.
8. `ThreadPool`: constructor catches an exception from starting a thread, stops and joins the started workers (`stop_and_join()`), rethrows. Destructor calls `stop_and_join()`.
9. The mini game's header comment no longer claims vector math / fixed-step / input actions; it now describes the integer tiles, one update per frame, raw keys.
10. `draw_scene` is UNCHANGED (its ground loop is right without a camera; Chapter 12's camera remark stays valid as written).
theory_examples.cpp:
11. ch10 `Subscription` move assignment has a self-move guard; `deliver` holds a reference to the handler vector, not the map iterator.
12. `slerp` falls back to normalized lerp when the ends are nearly equal (c > 0.9995), so no 0/0.
13. `fnv1a` uses the real FNV-1a 64-bit offset basis 14695981039346656037 (0xcbf29ce484222325).
14. The Ch 15 float-sum line now prints "(exact 52364160.9)".
15. `Packed` is `alignas(64)`; the false-sharing line says "instead of a locked add" (not "lock xadd").
THEORY.md and DOCUMENTATION.md were corrected to match what the book already says (Sturmian/mechanical word, aliased harmonics vs beat, 0.4061 vs 0.4, float-clock per-binade error, bandwidth as likeliest explanation, lock add/xadd and store buffer, 64 MiB, the 34 ms frame, arena/pool/dispatch/draw_text/Animation/ThreadPool docs).

## How to update a chapter
- Keep the teaching. Where the book demonstrates a bug by RUNNING the course's code, copy the ORIGINAL code (from main.cpp.orig / theory_examples.cpp.orig) into your chNN.cpp under a clear name (e.g. `namespace first_version { class EventBus … }`, or `NaiveArena`), point the example at it, and keep the quoted output identical where possible. In the prose, present it as "a first version" / "the obvious version" / "the course's original version", and say that the course's `main.cpp` now uses the fixed version, with a link to the section that develops the fix where there is one. Don't leave any sentence that says the course's CURRENT code has a bug it no longer has.
- Where the book quotes a course excerpt as "the course's code" and that code changed, either update the excerpt to the real current code (copy exactly from main.cpp) or label the excerpt as the first version. Excerpts quoted from main.cpp must match it.
- "Find the bug" exercises about course code: keep them, but have them show the original code inline (or say "the course's first version of …"), and the answer may mention that main.cpp now has this fix.
- Where the book says THEORY.md or DOCUMENTATION.md is wrong about something that is now corrected there, reword (e.g. "an earlier version of THEORY.md said …" or just drop the remark). Don't leave claims that THEORY.md/DOCUMENTATION.md currently say something they no longer say: check the current files.
- Where an example's output legitimately changes because the course code changed (e.g. a pool now refuses a double release), change the program and re-paste the real output.
- Smallest edits that make the chapter true. Keep headings (anchors), Example/Exercise numbering and labels. Every ```text block must remain verbatim program output. Word count stays within 9,500–10,700.
- Reference convention: book references are Markdown links; Example/Exercise references plain text; the standard as plain "C++20 [stable.name]".
- No AI or model names in files. Don't commit.

## Verify
    make -C cpp-game-engine book-check CH=N        # each of your chapters: ok, 0 failed
    python3 site/build.py --out <SCRATCH>/codefix-<LETTER>/site
Also grep your chapters for every changed item (Player, take_damage, heal, ArenaAllocator, arena, ObjectPool, release, acquire, dispatch, EventBus, draw_text, Animation, ThreadPool, slerp, fnv/FNV/offset basis, 52376371, lock xadd, Packed, Sturmian, beat, 100x/100×, THEORY.md, DOCUMENTATION.md, main.cpp) and read each hit.

Put scratch files only in <SCRATCH>/codefix-<LETTER>/.

## Report back (short)
Per chapter: what you changed, final book-check line. Anything you couldn't make consistent.
