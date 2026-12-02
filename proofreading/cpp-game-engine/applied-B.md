# Applied fixes: proofreader B (files 06–10 and ch06–ch10.cpp)

## 06-move-semantics.md
- A-5 = B-30 = C-21 → line ~753: "Chapter 2's `PixelBuffer`" becomes "the `PixelBuffer` of [§2.4.1](02-classes-raii.md#241-ownership-and-copying)" (C-21's form).
- B-32 (optional formatting) → line ~9: re-wrapped the overlong line in the opening paragraph. The text is unchanged.

## 07-memory-performance.md (+ ch07.cpp)
- A-6 = B-26 = C-22:
  - The table row at line ~1198 is now 39.8 GB/s.
  - Line ~1247 now reads "SoA reached 39.8 GB/s".
  - The product is now `2.67 × 39.8/34.4 ≈ 3.09`.
  - ch07.cpp: the unquoted CHECKs now assert 24 B × 4·10⁷ / 24.1 ms = 39.8 GB/s and 8/3 × 39.8/34.4 ≈ 3.09.
  - No quoted output contains the figure.
- A-7 = B-27 = C-23 → lines ~1306 and ~1316: the bare §7.2 and §7.1 are now links.
- B-28 = C-24 → lines ~714-724:
  - C-24's text is applied: implicit-lifetime types are "aggregates such as `Vec2`, and classes with a trivial destructor and at least one trivial eligible constructor (C++20 [class.prop] …, [§3.1.1] link)".
  - The next sentence now begins "A type with a non-trivial destructor …".
- A-8 → line ~1253: "the trip count, 4 000 000, was a known multiple of 4".
- B-29 → Further reading: Hennessy & Patterson, 6th ed., is now 2019.

## 08-ecs.md (+ ch08.cpp)
- B-24 / B-17 (aggregate wording) → line ~124: "it has no user-declared constructors, no virtual functions, no private or protected data members and no base classes". This describes the components and agrees with C++20 [dcl.init.aggr]p1. The previous "no private members" was wrong for member functions.
- C-2 (as amended) → line ~309: "(C++20 [unord.req]; the default 1.0 is in [unord.map.cnstr])".
- C-1 → line ~1346: "between 3 and 7 writes; the program checks those bounds". ch08.cpp's unquoted CHECK is tightened from 8 to 7 writes per migration, and its comment explains 4 + 3.
- B-25 (optional formatting) → lines ~493 and ~1162: re-wrapped two overlong lines. The text is unchanged.

## 09-game-loop.md
- B-22 (amended) → line ~470: "The change as a fraction of one token, `alpha = accumulator/Δ` in [0, 1), says how far …".
- B-21 = C-3 → line ~975: "[−180°, 180°] with `std::remainder(b − a, 360)` (both ends occur only for an exactly opposite heading)".
- C-4 → line ~1119: "*spiral of death*: debt that grows faster than it is repaid. With `c = 1.2Δ` it compounds at 20 % per frame."
- C-27 → line ~1320: "the template-parameter technique of [§4.3.3](…), often called a *policy*".
- Formatting → line ~1372: re-wrapped one overlong line. The text is unchanged.

## 10-events-input.md
- A-9 → line ~267: [func.bind.partial] is now [func.bind.front].
- C-25 (Ch 10 part) → line ~397: "used it for a closed set of shapes". The Ch 11 part belongs to C.
- B-46 → line ~1471: "including the 32-bit FNV-1a checksum of the final state, the hash family that [§9.4.3](…) used, in its 64-bit form, to compare replays".
- B-20 (optional formatting) → lines ~10 and ~39: re-wrapped two overlong lines. The text is unchanged.

## Not in my files (left to A or C)
B-19, B-23 (ch15); B-31 (ch14); C-25's Ch 11 part; B-24's Ch 11 and Ch 13 parts.

SKIPPED: none.

## Verification
- `make -C cpp-game-engine book-check CH=N` for N = 6–10: every chapter "ok", "1/1 chapters pass".
- ch07 and ch08 were rebuilt (the binaries are newer than the sources) and exit 0.
- Word counts: 06 10461, 07 10516, 08 10452, 09 10508, 10 10475. All are within 9,500–10,700. 07 and 09 are slightly above the Makefile's 10,500 target, which book-check only notes.
- `python3 site/build.py --out …/site-fix-B`: "built 194 pages (11 courses, 117 source files)", no errors.
- Nothing committed.
