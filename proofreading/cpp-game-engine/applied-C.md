# Fixes applied by C (chapters 11–15 and ch11–ch15.cpp)

## 11-collision-physics.md
- B-17 / B-24 (aggregate): line ~86. The AABB definition now matches C++20 [dcl.init.aggr]p1: no user-declared or inherited constructors, no private or protected direct non-static data members, no virtual functions, and no virtual, private or protected base classes.
- C-26 = A-10 = B-15 (bare chapter references), three edits:
  - line ~262: "Chapter 3's dot product" → "the dot product of [§3.2.1](03-game-math.md#321-dot-and-cross-products)"
  - line ~386: "Chapter 9's fixed-step loop" → "[Chapter 9](09-game-loop.md#921-the-accumulator-loop)'s fixed-step loop"
  - line ~991: "Chapter 3's 2D cross product" → "the 2D cross product of [§3.2.1](…)"
- C-5 = A-11 = B-16: line ~638. "at two thirds of Nyquist" → "at 2/π ≈ 64 % of Nyquist".
- C-25 (Ch 11 part): line ~1107. §5.4.1 "weighs the same trade-off for a closed set of shapes" (was "for enemies").
- C-6: lines ~1263–1267. The (8, −4) miss is now explained by the y slab being occupied only for t ∈ [−2.25, −0.25], so the latest entry (0.5) comes after the earliest exit.
  - The new numbers are printed and CHECKed in ch11.cpp's exercise section, as "Ex 11.20 prose: … y slab t in [-2.25, -0.25], x entry 0.50".

## 12-renderer.md
- B-10: line ~195. Without `in_bounds`, an off-screen draw either wraps into a neighbouring row (silent overwrite) or, beyond the first or last row, overflows the heap (ASan).
- C-7 = B-11: Exercise 12.1 answer.
  - A LeakSanitizer-only build reports the leak.
  - Under the book's ASan build the run stops at the `delete` with new-delete-type-mismatch: the sized delete receives 8 bytes for a 40-byte object.
  - The 8 and 40 are the sizes Example 12.2 already prints.
- C-8 = A-12 = B-13: line ~380. "Chapter 5 measured" → "[§5.3.3](05-polymorphism.md#533-indirect-branch-prediction) measured".
- C-9 = B-12: line ~957.
  - Element pointers surviving the swap is now described as libstdc++ behaviour, which Example 12.15 checks by address.
  - The standard guarantees it only for container `swap` ([container.requirements.general]); a `Grid::swap` calling `cells_.swap` would use that guarantee.
- C-13: line ~86. "the C book, §5.4.2" → "the C book, §12.5.1".
- B-14 (formatting): removed the double blank line before Example 12.8.

## 13-pathfinding-ai.md
- B-7 / B-24 (aggregate): line ~86. The GridPos definition uses the same [dcl.init.aggr]p1 wording as Ch 11 (the old text said "no base classes").
- B-8: lines ~656–665.
  - ASan reports the reallocation case as heap-use-after-free.
  - It misses the one-element case, because the buffer stays allocated. Only `-D_GLIBCXX_SANITIZE_VECTOR` reports that case, as a container-overflow.
  - Re-verified in C-work/pq.cpp: silent with plain ASan; container-overflow with the macro.
  - I did NOT add decisions.md's "or under a debug-mode library": with `-D_GLIBCXX_DEBUG` the read is also silent (tested), so that would be wrong.
- B-9: line ~439. Dijkstra's route is now given in the order the picture shows: right 2, down 3, right 3, up 3, right 2 (13 steps).

## 14-concurrency.md
- B-6, two bullets:
  - Example 14.2's description names the value read after the join (`answer`).
  - Example 14.24's description adds the second, fresh deque holding the single job 7.
- B-5: line ~1308. "the false-sharing ping-pong" → "the same line ping-pong as in §14.3.2, but now on a word they truly share, the mutex".
- B-31: line ~673. ThreadPool's moves are not declared because of its user-declared destructor and deleted copies (as §6.2.2's table says). The mutex would also delete the implicit copies. Checked main.cpp:1965/1977.

## 15-mini-game.md
- C-10 = B-1: line ~236. The moved-from `survivors` may have any operation without preconditions called on it (`size()`, `clear()`, assignment, destruction); here it is simply destroyed. This now agrees with Exercise 15.5.
- B-23: line ~243. The callback now cites C++20 [vector.modifiers] for the vector rule; §8.1.3 is kept as "the same trap, and the deferred-destruction cure, for the ECS's hash maps".
- B-2: Exercise 15.1 answer. The score line overwrites only columns 0–14 of row 0.
  - ch15.cpp's exercise section prints and CHECKs that the line is 15 characters wide and narrower than the 24-wide field: "Ex 15.1: score line … covers columns 0-14 of 24".
- B-3: line ~713. "Each completion-order result differs from the slot-order one by one `float` spacing, 4 at this magnitude".
- B-19: line ~657. Pointer-key order "need not be reproducible between runs": it depends on which addresses collide, and ASLR moves mappings independently. This now matches §10.2.3.
- C-26 = A-13 = B-30 (Ch 15 part): line ~468. "Chapter 9's accumulator" → "[Chapter 9](09-game-loop.md#921-the-accumulator-loop)'s accumulator".

## SKIPPED
- The debug-mode clause of the B-8 decision: SKIPPED, because it is factually wrong (tested with `_GLIBCXX_DEBUG`: no report).
- None otherwise. Every accepted finding located in 11–15 is applied. The findings that touch these chapters only through other files (C-25's Ch 10 half, B-24's Ch 8 part, the Introduction rows) belong to A and B.

## Verification
- `make -C cpp-game-engine book-check CH=N`:
  - 11: ok, 10553 words, 123 checks, 0 failed
  - 12: ok, 10491 words, 94 checks, 0 failed
  - 13: ok, 10537 words, 190 checks, 0 failed
  - 14: ok, 10412 words, 76 checks, 0 failed
  - 15: ok, 10486 words, 116 checks, 0 failed
- Every word count is within 9,500–10,700. book_check flags 11 and 13 as over its default 10,500 target, but they still pass.
- `python3 site/build.py --out …/site-fix-C`: built 194 pages, with no anchor errors.
- Link script: no bare references to this book remain in 11–15. The only "§" hits left are the Itanium ABI §2.3 and the C book §6.2.1.
- No commits.
