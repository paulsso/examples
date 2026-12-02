# Proofreader A — notes

## Summary

All 16 files read in full, front to back (00 → 15), plus BOOKS.md and the
relevant parts of THEORY.md, main.cpp and the chapter programs. All 15 chapter
programs were run (exit 0); every claim marked "Checked" below was re-derived
by hand or by a script in A-work/. A book-wide script checked every Markdown
link: all anchors resolve and every linked "§N.k"/"Chapter N" matches its
target.

Findings: 16 entries.

| Category | error | imprecise | typo | total |
|---|---|---|---|---|
| 1 C++/computing | 2 (A-2, A-9) | 3 (A-1, A-3, A-4) | – | 5 |
| 2 numbers | – | 2 (A-6, A-11) | – | 2 |
| 3 cross-references | – | – | 5 (A-5, A-7, A-10, A-12, A-13) | 5 |
| 4 consistency | – | 1 (A-15) | – | 1 |
| 5 citations | 1 (A-14) | – | – | 1 |
| 6 language | – | – | 2 (A-8, A-16) | 2 |

Five most serious:
1. A-14: the printed Bibliography (site/ssg/book.py merges THEORY.md's list
   with the chapters', de-duplicating only identical text) lists Ericson twice,
   as 2004 and 2005, and lists ~23 other works twice in two styles. Verified
   by assembling the book in memory.
2. A-9: Ch 10 cites `std::bind_front` as C++20 [func.bind.partial]; that is the
   C++23 stable name. C++20's is [func.bind.front].
3. A-2: Ch 1 says the C11 listing "compiles warning-free with
   `gcc -std=c11 -Wall -Wextra -pedantic`"; gcc 13.3 gives four unused-variable
   warnings.
4. A-6: Ch 7's SoA row "24.1 ms, 24 B × 4·10⁷, 39.9 GB/s" does not reproduce
   (= 39.8 GB/s); the brief's "39.9 vs 39.8" correction is not carried.
5. A-3 / A-15: Ch 1 calls `struct S {};` "undefined" in C11 (it is a
   grammar/constraint violation; 6.7.2.1p8 is about no *named* members);
   the Introduction's dependency table says nothing uses Ch 8 and omits Ch 7/8
   from Ch 15, whose §15.4.3 is built on both.

No findings in Ch 3, 4, 5, 8, 9, 13 and 14. All "things already known to
check" are satisfied in the chapter text (Ch 7 arena
and vectorization qualifier, Ch 9 Sturmian/alias, Ch 14 alignas and
lock add/xadd, Ch 15 FNV basis and exact sum, [dcl.init] for copy elision,
no "about 2×" SoA claim anywhere, Ericson 2005 in the chapter) except the
Bibliography merge (A-14) and the 39.9/39.8 figure (A-6).

## 00-introduction.md

Intro figures are checked against each chapter as that chapter is read; any
mismatch is filed under the chapter where it is found, with "Intro" in the
File line. Verified so far by computation: 16.7 ms at 60 Hz; 7.32/2.91 = 2.52
("2.5×"); (7.32-2.91) ns × 2.1 GHz / 0.5 mispredicts per call = 18.5 cycles;
Little's law 9.1 GB/s × 129.8 ns = 1181 B = 18.5 lines; 64/24 = 2.67;
200,000/4 = 50,000; (1+h²)^1000 − 1 = 2.09·10⁴ at h=0.1; h/(2−h)=0.0526;
2/h = 120 rad/s at 60 Hz; structure claims (3–4 sub chapters, 2–3 sections,
2–3 exercises per section) hold in all 15 chapters (script); theory run
prints "70/70 checks passed" (ran ./theory_examples).

### A-1  [1 C++/computing] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, "How to use the code", sanitizers (line ~403)
Text: "LeakSanitizer ... fails the run if any allocation is unfreed at exit, such as a `shared_ptr` cycle."
Problem: LSan reports only *unreachable* (leaked) blocks at exit; memory still reachable from globals or the stack is unfreed but not reported. "any allocation is unfreed" overstates it. (A shared_ptr cycle is unreachable, so the example is right.)
Fix: "fails the run if any allocation is leaked, unfreed and no longer reachable at exit, such as a `shared_ptr` cycle."
Verified: LSan documentation semantics (reachability-based leak detection); not run.

## 01-from-c-to-cpp.md

Checked and found correct: all overload-resolution outcomes (Ex 1.13–1.15,
Exercises 1.11–1.13, re-derived by rank); the g++ 13.3 diagnostics of the
C program (compiled in A-work: exactly the four quoted messages, same order);
the call_val/dot_ref assembly shape and `movl (%rdi), %eax` for HoldsRef
(compiled -O2); struct sizes 16/24/16; mangled names; MAX/SQUARE expansions;
tile counts; vector capacity/move counts; C11 clause numbers 6.3.2.3p1,
6.7.9p14, 6.4.4.4p10, 6.7.2.1p8. Intro's Ch 1 paragraph agrees with the chapter.

### A-2  [1 C++/computing] [severity: error] [confidence: high]
File: 01-from-c-to-cpp.md, §1.1.1 (line ~68)
Text: "The following C11 program compiles warning-free with `gcc -std=c11 -Wall -Wextra -pedantic`"
Problem: It does not. With exactly those flags gcc 13.3 emits four `-Wunused-variable` warnings (`tag`, `name`, `new`, `class`): none of the four variables is used.
Fix: "compiles without errors (only unused-variable warnings) with `gcc -std=c11 -Wall -Wextra -pedantic`", or add `(void)tag; (void)name; (void)new; (void)class;` — simplest is the wording change.
Verified: compiled the listing verbatim in A-work (gcc 13.3): rc 0, 4 warnings.

### A-3  [1 C++/computing] [severity: imprecise] [confidence: medium]
File: 01-from-c-to-cpp.md, §1.1.1 (line ~138) and table row (line ~165)
Text: "C11 makes a struct with no named members undefined (§6.7.2.1p8); GCC accepts one as an extension and gives it size 0." / "| `struct S {};` | undefined (GCC: size 0) |"
Problem: `struct S {};` is not merely undefined in C11: the grammar requires a non-empty struct-declaration-list (6.7.2.1p1), so an empty member list is a syntax error requiring a diagnostic (`gcc -std=c11 -pedantic` warns "struct has no members", `-pedantic-errors` rejects it). 6.7.2.1p8's undefined behaviour covers a non-empty list with no *named* members (e.g. only an unnamed bit-field).
Fix: "C11's grammar does not allow a struct with an empty member list (6.7.2.1), and one whose members are all unnamed is undefined (§6.7.2.1p8); GCC accepts `struct S {};` as an extension and gives it size 0." Table cell: "not valid C (GCC extension: size 0)".
Verified: C11 6.7.2.1 grammar; gcc -std=c11 -pedantic(-errors) in A-work.

## 02-classes-raii.md

Checked and found correct: sizes 40/40/40; mangled names; Exercise 2.4
values (150, −100); -Wreorder wording and the two errors of Exercise 2.6
(compiled in A-work); destruction orders of Ex 2.8/2.10/2.11/2.14; the
frames-in-flight hazard counts (2 for N=2, 3 for N=3, free at frames 5/6)
re-derived from the stated protocol; "ids 4 and 5, not the 1 and 2 that
./main prints" (ran ./main: ids 1 and 2); unique_ptr sizes; citations.
Intro's Ch 2 paragraph agrees.

### A-4  [1 C++/computing] [severity: imprecise] [confidence: high]
File: 02-classes-raii.md, §2.1.2 "Access Control" (line ~267)
Text: "The only difference between `struct` and `class` in C++ is the default: members of a `struct` are public until a label says otherwise, members of a `class` private."
Problem: There are two defaults that differ, not one: the default access of members *and* of base classes (`struct D : B` is public inheritance, `class D : B` private; C++20 [class.access.base]). Since the sentence says "the only difference", omitting the base-class default makes it wrong for derived classes, which Chapter 5 uses.
Fix: "The only difference between `struct` and `class` in C++ is the default access: members and base classes of a `struct` are public until a label says otherwise, those of a `class` private."
Verified: C++20 [class.access]/2 and [class.access.base]/2.

## 03-game-math.md

No findings. Checked: Euler-angle row 0 at pitch ±90° (multiplied out:
(0, sin(b−a), cos(b−a)) and (0, −sin(a+b), −cos(a+b))); Hamilton product
code; SU(2) matrix, det and U(k), U(i); S·R·T and turret numbers; rigid-inverse
residual −3t; normal transform under S(2,1); multiplication counts (6054,
N>4, 27→12); nlerp steps 0.20305/0.28662, ratio 1.4116, peak speed
4tan(Ω/2)=2.8859, end speed 2sinΩ=1.8980 (Python); drift ratios 284×/0.284,
4.63 h, |q|² ≈ 3.4%, N<167, ~600; float π/2 error 4.371e−8; 1 − 1e−8 in float.
Intro's Ch 3 paragraph (point → (100, 51), direction → (0, 1), q = −1 at 2π,
0.2030..0.2866) agrees with Examples 3.12, 3.24, 3.27.

Book-wide link check (script over all files, A-work): every `[..](file#anchor)`
resolves, and every linked "§N.k"/"Chapter N" agrees with its target. Unlinked
references to this book are filed per chapter in the language entries below.

## 04-templates-stl.md

No findings. Checked: CLAMP call counts and Exercise 4.1 (7, i = 8);
deduction table; Exercise 4.6's ambiguity (compiled in A-work: GCC 13.3 and
Clang 18 both report "ambiguous"); mangled `_Z8my_clampIiET_S0_S0_S0_`
(nm on main.cpp at -O2: GCC gives the static template specializations no
`L`, so the symbol quoted is the real one); neighbour sum 208; vector growth
counts (consistent with Ch 1's Exercise 1.21: "reallocations" here counts
every allocation incl. the first, matching Ch 1's eight); accumulate
truncation (0, 8); std::function 32 B and 16/24-byte closure behaviour
(libstdc++ local-storage rule); concept outcomes for int/float/double/long
double/string/complex; Grid instantiations in main.cpp (Grid<char>,
Grid<int>). Intro's Ch 4 paragraph agrees.

## 05-polymorphism.md

No findings. Checked: Beacon/Beacon2 layouts (32 B with Pinger at 16, r at
24; 24 B with r in Shape's tail padding at 20) and the secondary vtable at
+48; `_ZThn16_` meaning; member-pointer ptr words 17/25/33; float bit
patterns (−2.0f = −1073741824, 8.0f, 9.0f, π); draw_scene call counts
(1+22+1+1+21+22 = 68; 48); Example 5.21 arithmetic (4.41/0.5 = 8.82 ns,
×2.1 GHz = 18.5 cycles; 998612/2e6 = 0.4993; E = n/2, σ = √n/2 ≈ 707,
1388 below = 1.96σ); variant sizes 8/16/12; ratios 3.78 and 8.2; 14π.
Intro's Ch 5 paragraph (16 B, area at offset 16, 7.32 vs 2.91 ns, ~18 cycles,
"2.5×" in How to use the code) agrees.

## 06-move-semantics.md

Checked and found correct: value categories (all 13 rows + Exercise 6.3);
overload choices of Example 6.5; implicit-declaration table against C++20
[class.copy.ctor]/8 and [class.copy.assign]/4; relocation counts 15 and 31;
[dcl.init]/17.6.1 citation (as the open item requires); NRVO/implicit-move
counts; -Wpessimizing-move / -Wdeprecated-copy(-dtor) claims; use counts
(3, 6); libstdc++ marks std::move `_GLIBCXX_NODISCARD` and does not mark
unique_ptr::release (read /usr/include/c++/13); THEORY.md's run "copy 34.06 ms,
move 0.04 us" matches the Intro and the chapter's "34 ms ... about 0.04 µs".

### A-5  [3 cross-reference] [severity: typo] [confidence: high]
File: 06-move-semantics.md, §6.2.2 after Example 6.12 (line ~753)
Text: "Only `Plain` moves; Chapter 2's `PixelBuffer`, which follows the rule of three"
Problem: Unlinked reference to this book (the book's rule: every reference to this book is a Markdown link).
Fix: "Only `Plain` moves; [Chapter 2](02-classes-raii.md#241-ownership-and-copying)'s `PixelBuffer`, which follows the rule of three"
Verified: script listing unlinked "Chapter N" outside code (A-work); PixelBuffer is defined in §2.4.1.

## 07-memory-performance.md

Checked and found correct: cycle column (1.8/5.7/35.0/129.8 ns × 2.1 GHz =
3.8/12/74/273), ratio 72; Little's law 9.1 × 130 = 1183 B = 18.5 lines, 0.49
GB/s, ×18.5; roofline (67.2 GFLOP/s, ridge 7.38, 1.52/0.57 GFLOP/s, factors
44/118, 59); Sattolo tour and H_65536 ≈ 11.67; TLB reach; allocation
counts/bytes (16 376, 8188, 21, 660/s, 1020 B); Exercise 7.11 (160/70);
SIZE_MAX/8+1 wraps to 0; ParticleAoS offsets; padding examples; 25 000 B;
64/24, 64/32, 32/24, 128/24; 166 667/128 205/53 419 misses, 7.8%;
⌊1024/12⌋ = 85; 6 vs 12 memory instructions; the arena "offset, not address"
and SoA-vectorization corrections are present. Intro's Ch 7 paragraph agrees
(1.8/129.8 ns, 9.1 GB/s, ~18 lines, 29/32 B, 64/24, 2.67×, 3.09×).

### A-6  [2 numbers] [severity: imprecise] [confidence: medium]
File: 07-memory-performance.md, §7.3.3 "The Measurement" table (line ~1198) and line ~1247–1248
Text: "| SoA | 24.1 ms | 24 B × 4·10⁷ | 39.9 GB/s |" / "SoA reached 39.9 GB/s of traffic" / "`2.67 × 39.9/34.4 ≈ 3.09`"
Problem: The row does not reproduce from its own columns: 24 B × 4·10⁷ / 24.1 ms = 9.6·10⁸ B / 0.0241 s = 39.83 GB/s, i.e. 39.8 (the AoS row does reproduce: 2.56·10⁹ / 0.0745 = 34.36 → 34.4). THEORY.md's 39.9 was computed from the unrounded time (≈24.06 ms). A reader checking the table gets 39.8; the brief lists "39.9 vs 39.8 GB/s" as a correction Ch 7 was meant to carry, but the chapter still prints 39.9.
Fix: Write "39.8 GB/s" in the table and at line ~1247 ("SoA reached 39.8 GB/s of traffic, AoS 34.4"), and "`2.67 × 39.8/34.4 ≈ 3.09`" (= 3.085, still 3.09); or keep 39.9 and add "(rates from the unrounded times)" after the table.
Verified: python: 24*4e7/24.1e-3 = 39.83e9; 64*4e7/74.5e-3 = 34.36e9; 2.6667*39.8/34.4 = 3.085.

### A-7  [3 cross-reference] [severity: typo] [confidence: high]
File: 07-memory-performance.md, §7.4 intro (line ~1306) and §7.4.1 "The Frame Budget" (line ~1316)
Text: "supports the allocation patterns of §7.2." / "makes the numbers of §7.1 concrete."
Problem: Bare unlinked "§7.2"/"§7.1" referring to this book; the book's rule requires a link.
Fix: "[§7.2](07-memory-performance.md#72-custom-allocators)" and "[§7.1](07-memory-performance.md#71-the-memory-hierarchy)".
Verified: script for unlinked § (A-work); both anchors exist (used in the chapter opening).

### A-8  [6 language] [severity: typo] [confidence: medium]
File: 07-memory-performance.md
- §7.3.3 (line ~1251–1253): "because it had been inlined where the four arrays were visibly distinct and the trip count, 4 000 000, a known multiple of 4." → "… visibly distinct and the trip count, 4 000 000, was a known multiple of 4." (the second clause has no verb).

## 08-ecs.md

No findings. Checked: residue counts of the 200 000-entity population
(33 334/33 333/66 666/66 667; queries 100 000, 133 333, 66 667; 400 000 for
600 000); join counts 333/250/83 and 750; Σ_{k=0}^{999}(10000−k) = 9 500 500,
×950; 351 061 is prime (script), load factor 0.5697; 19.87/2.49 = 7.98;
48·10⁵·20 = 96 MB; traces of Examples 8.14, 8.17 and Exercise 8.16 (auto&
bug) redone by hand; ⌊n/2⌋ skipped; capacities 1 2 4 4 8 8 → reallocations
at 1 2 3 5, 16 after the 9th; handle 5|(1<<24) = 16 777 221, C++20
[expr.shift] modulo-2^N rule; migration/sparse-set write counts (5.40,
2.75, ratio 1.96; per-toggle bounds); 4096/256 = 16. Intro's Ch 8 paragraph
(200 000 entities, 4 archetypes, 8.0×, 50 000 migrations) agrees.

## 09-game-loop.md

No findings. Checked: closed form y_n = y₀ − g h² n(n+1)/2 and the three
heights (4.93150/5.01325/5.06094); 491 Hz; 24 m/s; Example 9.8 row by row
(alphas, render x, 7 steps + 7.33 ms); Beatty patterns for r = 6/5, 4/5, 5/12
and round(1.2x) increments; aliases at 50 Hz and 144 Hz; stddev 0.4;
semi-implicit/explicit matrices, det, trace, spectral radii 1.877328 and
1.00005; bound h/(2−h) derived from the shadow energy (x²+v²)/2 − (h/2)xv;
1.01^1000 = 20 959; spiral/stable/clamped recurrences (0.625, n* = 2, 5);
float spacings at 1/60/3600/16384/86400 s and the four per-add roundings
(546/273/137/68 spacings, −4.07e−6/+5.70e−5/−6.51e−5), ~93 000 frames;
freeze at 2¹⁹ s = 6.07 days, ×1.875 one binade earlier; 292.3 years;
14.99999 steps, 8.25 s. The Ch 9 corrections ("Sturmian" only for
irrational r; aliased harmonics vs beat) are present. Intro's Ch 9 paragraph
agrees (3 steps / none, 1 1 1 1 2, 10 and 20 Hz, 2.793 s, 1.82·10⁻⁸ s).

## 10-events-input.md

Checked and found correct: Event/variant sizes (12, 12, 16); closure sizes
and libstdc++'s in-place rule, consistent with Ch 4 (16-byte buffer, two
function pointers, 32 B); Exercise 10.17's 6 allocations; 2 × (12+5) = 34;
cycle periods (0 3 6) and fan-out 1…32 = 63; binding counts 8 → 9;
edge-detector tables; Example 10.23's two strings by hand; Example 10.24 uses
raw `rng()` (read ch10.cpp:1062–1070), so the "every conforming library"
claim holds; invalidation rules; C++20 [basic.stc] on invalid pointer values.
Intro's Ch 10 paragraph (audio 2 hits, UI 12, 1 event per frame) agrees.

### A-9  [1 C++/computing: standard citation] [severity: error] [confidence: high]
File: 10-events-input.md, §10.1.2 before Example 10.3 (line ~266–267)
Text: "with C++20's `std::bind_front` (C++20 [func.bind.partial])"
Problem: In C++20 (N4861) `std::bind_front` is specified in its own clause with stable name [func.bind.front] ("Function template bind_front"). [func.bind.partial] ("Function templates bind_front and bind_back") is the C++23 name, introduced when `bind_back` was added; it does not exist in C++20. The book cites the 2020 edition.
Fix: "(C++20 [func.bind.front])".
Verified: C++20 (N4861) §20.14.14 [func.bind.front] vs C++23 (N4950) §22.10.14 [func.bind.partial]; from the standards' tables of contents (not a compiled check).

## 11-collision-physics.md

Checked and found correct: push distances and MTVs (Examples 11.2, 11.14,
11.15, Exercise 11.2); 46 340²/46 341² vs INT_MAX and 2·32 768² = 2³¹;
one-step values 9.90190/10/9.95095; bouncing-ball closed form (y₁₃ = 1.0729,
step 14 = −0.30, lead 0.6867 m, rebound 8.24, next two pairs), Exercises
11.7–11.9 (2.3482; 3669.7, step 86, 1.4333 s); matrices of all four methods
at h = 0.1 incl. Verlet −0.09975 and RK4 0.995004/0.099833, ρ_RK4 = 1 − h⁶/144;
max|x| 3.2021 and 6.327·10⁵ at hω = 1.9/2.1 (re-simulated in Python);
shadow Hamiltonian v² + x² − hxv conserved (Python: drift 2·10⁻¹⁵ over 10³
steps) and the band [−h/(2+h), h/(2−h)] and |x| bound re-derived; Verlet band
h²/4; crossing 18/h⁴; 288 steps; SAT gap 0.4/√2; slab-method times
(0.6; 0.25/0.5; 2/3); v* = 0.3679 and 0.0613; eigenvalues −4, −0.25; 1.2810;
k = 4. C++20 [class.abstract] for abstract parameter types is stated in its
C++20 (P0929) form. Ericson cited as 2005. Intro's Ch 11 paragraph agrees.

### A-10  [3 cross-reference] [severity: typo] [confidence: high]
File: 11-collision-physics.md, lines ~262, ~385, ~990
Text: "(Chapter 3's dot product of a vector with itself)" / "(the `dt` of Chapter 9's fixed-step loop)" / "tested with Chapter 3's 2D cross product"
Problem: Three unlinked references to this book.
Fix: "[Chapter 3](03-game-math.md#321-dot-and-cross-products)'s dot product…", "[Chapter 9](09-game-loop.md#921-the-accumulator-loop)'s fixed-step loop", "[Chapter 3](03-game-math.md#321-dot-and-cross-products)'s 2D cross product".
Verified: script listing of unlinked "Chapter N" (A-work); anchors exist.

### A-11  [2 numbers] [severity: imprecise] [confidence: high]
File: 11-collision-physics.md, §11.2.2 after Example 11.9 (line ~638)
Text: "the integrator fails first, at two thirds of Nyquist."
Problem: The ratio is (2/h)/(π/h) = 2/π = 0.637, i.e. about 64 %, not two thirds (0.667); with the numbers printed just above, 120/188.5 = 0.637.
Fix: "the integrator fails first, at 2/π ≈ 64 % of Nyquist."
Verified: arithmetic.

## 12-renderer.md

Checked and found correct: frames of Example 12.1 (hero 8/11/14); sizes 8/32/40;
clipping outputs; vtable offsets 16…56 and Exercise 12.5 (byte 64; shifted
slots); `movb $120, 1(%rdx,%rax,2)` addressing; call counts 68 and 128;
Example 12.7 (16+16+11 = 43, 32 visible, 14 '*'); camera picture; 175 B and
(H+2)(W+5) = 2295; 1003 mod 20/4 and 175 525 B; Exercise 12.14 (.A...C);
animation counts; float phase-accumulator bound (2⁻²⁷ spacing, 2⁻²⁸ per add,
216 000 × 3.7·10⁻⁹ = 0.8 ms); midpoint table of Example 12.20; error invariant
−dx < e ≤ dx and strict (−2dx, 2dx) bound for d (re-derived, incl. the dy = dx
case); 91 first-octant lines with 28 ties and 224 tie lines among the 625
(Python with exact fractions); supersampling errors (+2.4/−1.0/+0.9/−0.1 %).
Intro's Ch 12 paragraph (43 calls, 11 clipped, 625 lines, 224) agrees.

### A-12  [3 cross-reference] [severity: typo] [confidence: high]
File: 12-renderer.md, §12.1.2 "Coarse Calls and Their Count" (line ~380)
Text: "which also keeps the branch predictor right, as Chapter 5 measured."
Problem: Unlinked reference to this book.
Fix: "as [§5.3.3](05-polymorphism.md#533-indirect-branch-prediction) measured."
Verified: script (A-work); §5.3.3 is the measurement (Examples 5.21–5.22).

## 13-pathfinding-ai.md

No findings. Checked: demo-map edge counts (46 + 46, degree sum 184), 18 240,
index arithmetic; BFS table entries (9, 13, 15) and layer sum 56; swamp costs
15/13; Dijkstra traces of Example 13.7 and Exercise 13.9 (7 pushes/2 stale;
6/1) by hand; tuple sizes 12/16/24 from libstdc++'s reversed tuple layout;
reduced costs (92/92, 13 − 7 = 6); ratios 15.8 %, 7.3×, 20.2×, 36 %, 1.011…
1.242, 7.24×; percolation threshold 0.593; 1 − (15/16)² = 0.121, 35/400,
123/400 ≈ "almost a third"; guard trace PCCAAP incl. the 1.5 tie; sine
crossings at t = 157/314/471; band widths in σ; 390/260 ticks;
⌈2505/b⌉ = 11/6/3/1; citations. Intro's Ch 13 paragraph agrees.

## 14-concurrency.md

No findings. Checked: partial sums of squares (338 350 … 12 368 350,
21 413 400); Amdahl table (all 16 entries recomputed) and Exercise 14.14
(3.077, p = 36, ×2.6); fitted f = 0.319/0.576/0.650 and predicted 1.31;
31.97/26.98 = 1.185, 31.97/18.14 = 1.762; 128 MiB rates 4.20/7.40 GB/s;
Little's law 18.5 lines (same as Ch 7); 207 617 856; parallel-sum partials and
the short-by-3 case; 13 µs per tiny job; 238.3/72.6 = 3.28; efficiencies
9.1/50/90.9/99.0 %, 12 % of a frame; 9 µs/900 particles; Exercise 14.17's
64-byte argument; stable names cited (intro.races p2/p21, atomics.order p2/p4/p10,
thread.* clauses). The Ch 14 corrections (`Packed` needs alignas(64); lock add
vs lock xadd) are present. Intro's "eight jobs" matches main.cpp's
demo_job_system (lines 2076–2086: 8 jobs × 10 000); Ch 14 runs the same count
with eight threads. Intro's Ch 14 paragraph (80 000, 1.76×, 3.3×) agrees.

## 15-mini-game.md

Checked and found correct: replica table (player path, spawns, alive/dodged);
k+5/k+6 timing and Exercise 15.3's reachability argument; 30 + 12 = 42 draw
calls, 15-char score line; sizeof(mt19937) = 624·8 + 8 = 5000, GameState 40;
FNV-1a basis 0xcbf29ce484222325 = 14695981039346656037 and the published
vectors for "a"/"foobar"; mt19937/mt19937_64 10 000th values and
mt19937(42) = 1608637542; multiply-shift and modulo columns for draws 1, 2, 4;
2³² = 24·178 956 970 + 16, bias 5.59e−9, rejection 3.73e−9; Example 15.11's
two float sums by hand (−99 999 992, 8 vs 7); 27 808/40 320 = 69 %; the four
partials of Exercise 15.13 are multiples of 4 and sum to 52 345 312; exact sum
523 641 600 tenths and THEORY's 12 211.2 excess; 42 536.9 and 18 848.9;
bounds 3 490 940.5 and 62.4 (Python); FMA examples in double and float
(2⁻⁵⁴, tie-to-even 2⁻²⁴); ulp of 0.3 = 2⁻⁵⁴, k = 50.7; 38 vs 992 bytes
(Σ alive = 72, consistent with Example 15.4's 30 for the first 12 frames);
216 012 B ≈ 211 KiB; D = 5; ⌊INT_MAX/999⌋ = 2 149 633. The Ch 15 corrections
(FNV basis; exact sum 52 364 160) are present. Intro's Ch 15 paragraph
(seed 42, 4123659995, 52321624.0, 52345312.0, frame 6) agrees.

### A-13  [3 cross-reference] [severity: typo] [confidence: high]
File: 15-mini-game.md, Exercise 15.6 answer (line ~468)
Text: "the fixed `dt` of Chapter 9's accumulator"
Problem: Unlinked reference to this book.
Fix: "the fixed `dt` of [Chapter 9](09-game-loop.md#921-the-accumulator-loop)'s accumulator"
Verified: script (A-work).

## Book-wide / bibliography

### A-14  [5 citations + 4 consistency] [severity: error] [confidence: high]
File: THEORY.md "Further reading" (line ~1500) as merged into the printed Bibliography; 11-collision-physics.md Further reading (line ~1383)
Text: THEORY.md: "Christer Ericson, *Real-Time Collision Detection* (2004) — SAT, GJK, …"; Ch 11: "C. Ericson, *Real-Time Collision Detection*, Morgan Kaufmann, 2005."
Problem: The book itself cites Ericson once, correctly as 2005. But the PDF build (site/ssg/book.py `assemble`) merges THEORY.md's Further reading into the one numbered Bibliography, and its de-duplication key is the whole entry text, so the THEORY entry survives beside the chapter's: the printed Bibliography lists Ericson twice, as 2004 and as 2005. The same happens for almost every THEORY entry, because THEORY.md uses a different style (full first names, year in parentheses, trailing notes): Fiedler, Hairer–Lubich–Wanner, Gilbert–Johnson–Keerthi, Shoemake, Sakurai–Napolitano, Gregory, Nystrom, Gamma et al., Itanium ABI, Driesen–Hölzle, Sutton et al., Drepper, Hennessy–Patterson, Williams et al., Acton, Hart et al., Pohl, Bresenham, Amdahl, Blumofe–Leiserson/Chase–Lev, Goldberg and Bettner–Terrano each appear twice (88 entries, of which 23 are THEORY-style duplicates; van den Bergen 2003 is the only THEORY-only work).
Fix: In THEORY.md change Ericson's year to 2005 (the open item's resolution), and either restyle THEORY.md's Further reading to the book's "Initials Surname, *Title*, Publisher, Year." form, character-for-character equal to the chapter entries so the merge de-duplicates them (BOOKS.md already prescribes "the same … form as THEORY.md"), or have the build skip THEORY's list when book chapters exist. If THEORY.md must not change in this phase, at minimum flag the duplicate Ericson for the editor.
Verified: called `ssg.book.assemble` in-process from A-work/bib.py (no files written; `git status` clean) and listed `book.bibliography.entries` → A-work/bibout.txt: entry 3 "Christer Ericson … (2004)", entry 63 "C. Ericson … 2005"; read the key logic in site/ssg/book.py lines 111–116.

## 00-introduction.md (items found while reading the chapters)

### A-15  [4 consistency] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, "Dependencies between chapters" table (lines ~302, ~303, ~310)
Text: "| 7 Memory and performance | 2, 4, (3) | 8, 14 |", "| 8 Entity component system | 3, 4, 7, (5) | (none) |", "| 15 Mini game | 6, 9, 10, 12, (4), (11), (14) | (none) |"
Problem: Chapter 15 builds its final section on Chapter 8 and Chapter 7: §15.4.3 rebuilds Asteroid Dodge on Chapter 8's `World`, `TransformComp`/`VelocityComp` and `movement_system` and on §7.2.2's `ArenaAllocator` (its table lists both), and §15.2.3 analyses Chapter 8's `unordered_map` iteration. The table says nothing uses Chapter 8 and omits 7 and 8 from Chapter 15's uses.
Fix: Ch 7 "Used by" → "8, 14, (15)"; Ch 8 "Used by" → "(15)"; Ch 15 "Uses" → "6, 9, 10, 12, (4), (7), (8), (11), (14)".
Verified: read §15.2.3 and §15.4.3 (lines ~651, ~1312–1375).

### A-16  [6 language / reference convention] [severity: typo] [confidence: medium]
File: 00-introduction.md
- Line ~217–218: "in one run from 1.8 ns per load at 16 KB to 129.8 ns at 64 MB" → "16 KiB … 64 MiB" (the Conventions section defines KiB/MiB, and Ch 7 measures 16 KiB/64 MiB working sets).
- Lines ~316–321: "Chapters 1, 2, 4, 5 and 6", "Chapters 3, 9 and 11", "Chapters 5, 7, 8 and 14", "Chapters 8, 9, 10, 12 and 15", "(Chapters 1–4)…" are unlinked references to this book; by the book's rule they should be links (e.g. "Chapters [1](01-from-c-to-cpp.md), [2](02-classes-raii.md), …"), or the editor should explicitly exempt chapter lists from the rule.

