# Fixes applied by A (00-introduction.md, 01–05, ch04.cpp, ch05.cpp)

All paths are under cpp-game-engine/book/. Line numbers are after editing. Nothing was committed.

## 00-introduction.md
- A-1: line 404 → "LeakSanitizer … fails the run if any allocation has leaked, that is, is no longer reachable at exit, such as a `shared_ptr` cycle" (C's wording).
- A-16 bullet 1 = B-45 = C-29 bullet 1: line 217 → "16 KiB … 64 MiB".
- B-43 = C-11: line 274 → "Shared resources, most likely memory bandwidth, limit the speedup: a parallel sum reached only 1.76× on 4 threads in one run, which no serial fraction explains," (C-11's wording).
- C-14: line 101 → "Its last sub chapter (the C book, §12.5), on interfaces built from function pointers, prepares for [Chapter 5](…)".
- A-15 = B-44 = C-12: dependency table, lines 297–310, the union of all three sets of row changes:
  - row 4 Used by +(9)
  - row 6 Used by +(7)
  - row 7: Uses +(6); Used by +(15)
  - row 8 Used by → "15, (10), (13), (14)"
  - row 9: Uses +(4); Used by → "10, 11, 15, (12), (13)"
  - row 10 Uses → "2, 4, 6, 9, (5), (8)"
  - row 13 Uses → "3, 4, (8), (9)"
  - row 14 Uses +(8)
  - row 15 Uses → "6, 8, 9, 10, 12, (4), (7), (11), (14)"

  Every "uses"/"used by" pair now agrees in both directions.
- A-16 bullet 2: lines 316–322, every chapter number in the reading paths and stages is now a link to its chapter file.

## 01-from-c-to-cpp.md
- A-2 = B-41 = C-15: line 68 → "compiles with `gcc -std=c11 -Wall -Wextra -pedantic` without errors; its only warnings are for the four variables it never uses:".
- B-41 extension: Exercise 1.2 (line 187) "without warnings" → "without errors". Verified: the model answer compiled with gcc -std=c11 and g++ -std=c++20 (-Wall -Wextra -pedantic) gives 0 errors and only unused-variable warnings (A-work/ex12.c).
- A-3 + C-29 bullet 2: line 139 → "C11's grammar requires at least one member, so `struct S {};` is not valid C11 and the compiler must diagnose it (a struct whose members are all unnamed is undefined, C11 §6.7.2.1p8); GCC accepts an empty struct as an extension and gives it size 0." Table cell (line 167) → "not valid C11 (GCC extension: size 0)".

## 02-classes-raii.md
- A-4: line 267 → "the default access: members and base classes of a `struct` are public until a label says otherwise, those of a `class` private."
- B-40 bullet 1: Exercise 2.13 answer (line 989) "the same reordering" → "a similar reordering".

## 04-templates-stl.md and examples/ch04.cpp
- B-35: Exercise 4.6 answer (line 369): the witness `(2.5, 1.5, 0.5)` → "three `std::string`s"; the conclusion (ambiguous) is unchanged. Verified in A-work/po.cpp and po2.cpp.
- B-36 = C-19:
  - Example 4.15's output block now reads "11 allocations (10 of them reallocations) for 1000 push_backs; 1023 elements moved in total"; ch04.cpp's printf was changed and the block re-pasted from a real run.
  - Prose (line 875) → "which is 11 allocations, 10 of them reallocations that move elements".
  - Exercise 4.14 question "how many allocations" and answer (line 922) → "8 allocations (7 of them reallocations), final capacity 128".
  - The unquoted 4.14 line in ch04.cpp now prints "8 allocations (7 reallocations)", under the existing CHECK (reallocs == 8).
- C-18: line 887 → "(C++20 [unord.req]; the default 1.0 is in [unord.map.cnstr])".
- B-34 = C-16: line 1036 → "(C++20 [vector.erasure])".
- B-37 = C-17: line 1137 → "(the C book, §12.4.2)".

## 05-polymorphism.md and examples/ch05.cpp
- B-33 = C-20: §5.2.1 (line 667), C-20's like-for-like comparison: `Shape` (one float) is 16 bytes against `Plain`'s 4; `Circle` puts `r` in the padding, twice its 8 bytes of data.
- The new number is printed and CHECKed in ch05.cpp's unquoted exercise section: "sizeof(Shape) = 16 = 4 x sizeof(Plain)", with `CHECK(sizeof(Shape) == 16 && sizeof(Shape) == 4 * sizeof(Plain))`.

## Not in my files (left to B/C or the coordinator)
- A-5, A-6, A-7, A-8 (Ch 6, 7), A-9 (Ch 10), A-10, A-11, A-12, A-13 (Ch 11, 12, 15).
- A-14: the coordinator's site/ssg/book.py fix.

## SKIPPED
- B-39 (Ch 3), B-40 bullet 2 (Ch 2) and B-42 (Ch 1): formatting-only long source lines. They are optional per decisions.md and have no rendered effect, so I left them to keep the diff minimal.
- Ch 3 had no accepted content findings.

## Verification
- `make -C cpp-game-engine book-check CH=N` (there is no ch00 target, so N = 1–5):
  - ok 01-from-c-to-cpp.md, 10524 words, 25 checked outputs
  - ok 02-classes-raii.md, 10385 words, 27 checked outputs
  - ok 03-game-math.md, 10446 words, 29 checked outputs
  - ok 04-templates-stl.md, 10426 words, 27 checked outputs
  - ok 05-polymorphism.md, 10465 words, 28 checked outputs

  Each reported "1/1 chapters pass". All word counts are within 9,500–10,700 (Ch 1 is above the Makefile's 10,500 soft target but still "ok").
- The full checker, `python3 site/book_check.py cpp-game-engine` (including the others' in-progress chapters at that moment), gave "15/15 chapters pass; 157026 words".
- `python3 site/build.py --out …/proof-cpp/site-fix-A`: built 194 pages with no broken-link reports. The Introduction's new links resolve.
- Re-ran the unlinked-reference scan on 00–05: no bare references to this book remain. The two remaining hits are the Introduction's own explanation of the `§5.2` notation and a line-wrapped "the C book, §7.2.1".
