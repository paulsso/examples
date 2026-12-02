# Proofreader C — findings

## Summary

Read in full, in the order 08 → 15, 00, 01 → 07, plus BOOKS.md and the relevant parts of THEORY.md, DOCUMENTATION.md, main.cpp, the C book's headings, and the chapter programs' outputs (run from the existing build; small test programs compiled in C-work/). 29 entries (C-1 … C-29).

Counts by category: 1 (C++/computing/maths) 11 · 2 (numbers) 3 · 3 (cross-references, callbacks, analogies) 9 · 4 (cross-chapter consistency) 2 · 5 (citations) 1 · 6 (language) 3.
Counts by severity: error 2 · imprecise 18 · typo 9.

Five most serious:
1. C-10 (Ch 15, §15.1.2): says a moved-from vector "may only [be] destroy[ed] or assign[ed] to"; valid-but-unspecified allows any operation without preconditions (size(), clear() …). It contradicts the chapter's own Exercise 15.5 and the Introduction.
2. C-25 (Ch 10 §10.1.3, Ch 11 §11.3.3): both say §5.4.1 used std::variant "for enemies"; §5.4.1's closed set is shapes (CircleV/SquareV), and Enemy is the open hierarchy.
3. C-7 (Ch 12, Exercise 12.1): says LeakSanitizer reports the leak; under the book's ASan build the run first aborts with new-delete-type-mismatch (sized delete of 8 bytes for a 40-byte object). Reproduced with g++ 13.3.
4. C-11 (Introduction, Ch 14 roadmap): states "Memory bandwidth bounds the speedup" as fact, where Ch 14 explicitly says this is "the likeliest explanation, not a measured fact" (one thread reached only 4.2 of 9.1 GB/s). C-12: the chapter-dependency table also contradicts the chapters (Ch 10 builds "above all" on Ch 9, yet row 10 omits 9; Ch 15 rebuilds on Ch 8 and Ch 7, yet row 8 says "used by (none)").
5. C-22 (Ch 7, §7.3.3): the table row "24 B × 4·10⁷ in 24.1 ms = 39.9 GB/s" does not compute (39.8); this is the 39.9/39.8 open item, still unfixed in the chapter.

Also notable: C-15 (Ch 1 claims a listing compiles "warning-free" with -Wall -Wextra; it gives four -Wunused-variable warnings), C-1 (Ch 8 gives a 3-8 write bound whose maximum is 7), C-3 (std::remainder range is closed, [−180, 180]), C-5 (2/π, not "two thirds", of Nyquist).

Chapters with no findings: 02, 03, 13, 14 (each has a note of what was checked). Ch 10's section says "no findings" for the first pass; C-25 later found a wrong callback in it.


Reading order: 08, 09, …, 15, 00, 01, …, 07.

## 08-ecs.md

### C-1  [1 numbers/maths] [severity: imprecise] [confidence: high]
File: 08-ecs.md, §8.3.3 "Choosing a Storage Design", after Example 8.21 (line ~1344)
Text: "fills the hole in the source with another full row, between 3 and 8 writes; the program checks those bounds"
Problem: The stated upper bound is not attainable. Adding a velocity writes 4 into {P,V,H} plus at most 3 to fill a hole in {P,H}; removing writes 3 into {P,H} plus at most 4 in {P,V,H}. Maximum is 7, minimum 3 (removal from the last row). The program's CHECK uses 8 as a loose bound, but the prose presents "3 and 8" as the range.
Fix: "between 3 and 7 writes; the program checks that they stay within 3 and 8" (or tighten the CHECK to 7 in a later phase and say "between 3 and 7 writes; the program checks those bounds").
Verified: counted the ++column_writes_ sites in ch08.cpp lines 184-197 (push_row: 1 + one per column; swap_remove fill: 1 + one per column) for both directions.

### C-2  [1 standard citation] [severity: imprecise] [confidence: medium]
File: 08-ecs.md, §8.1.2 after Example 8.4 (line ~308)
Text: "`max_load_factor()`, which is 1.0 by default (C++20 [unord.req])"
Problem: The default value 1.0 is stated by the container's constructors, C++20 [unord.map.cnstr] ("max_load_factor() returns 1.0"), not by the general requirements [unord.req].
Fix: "which is 1.0 by default (C++20 [unord.map.cnstr])"
Verified: recalled wording of [unord.map.cnstr]/1 and [unord.req] table; medium because from memory of the standard text.

## 09-game-loop.md

(Checked: Examples 9.1, 9.3, 9.5-9.17, 9.21-9.29 recomputed by hand or from the printed output; all Beatty/alias/ulp/eigenvalue figures, Exercises 9.3-9.22. All correct except below.)

### C-3  [1 C++/library] [severity: imprecise] [confidence: high]
File: 09-game-loop.md, §9.3.2 "What Not to Interpolate" (line ~975)
Text: "reduce the difference to (−180°, 180°] with `std::remainder(b − a, 360)`"
Problem: `std::remainder` rounds the quotient to nearest with ties to even, so `remainder(-180, 360)` is −180 (quotient −0.5 rounds to 0) and `remainder(180, 360)` is +180. The result range is the closed interval [−180°, 180°], not the half-open one stated.
Fix: "reduce the difference to [−180°, 180°] with `std::remainder(b − a, 360)` (both ends occur only for an exactly opposite heading)"
Verified: IEEE 754 remainder definition x − n·y with n = round-half-even(x/y); x/y = −0.5 gives n = 0.

### C-4  [3 analogy] [severity: imprecise] [confidence: medium]
File: 09-game-loop.md, §9.4.1 "An Unstable Recurrence" (line ~1119)
Text: "This is the *spiral of death*, debt at an interest rate above 100 %."
Problem: The recurrence multiplies the backlog by `c/Δ` per frame; instability starts at `c/Δ > 1`, i.e. any positive interest rate (Example 9.23's c = 1.2Δ is 20 % per frame). "Above 100 %" would mean a growth factor above 2.
Fix: "debt that grows faster than it is repaid: with `c = 1.2Δ` it compounds at 20 % per frame." (or "debt whose repayment costs more than 100 % of the amount repaid")
Verified: algebra of n' = R/Δ + (c/Δ)n; Example 9.23 ratio 1.216.

## 10-events-input.md

No findings on the first pass (but see C-25, a wrong callback to §5.4.1, found later). Checked: variant sizes (Ex 10.5, Ex 10.5 answer 16), std::function layout and libstdc++ local-storage rule (trivially copyable and ≤16 bytes), allocation counts (Ex 10.4, Ex 10.17: 2 per delivery), Beatty-free cycle arithmetic (Ex 10.10, 10.11), Ex 10.13 mechanism (libstdc++ list order depends only on insertion order and which keys collide; 4096 mod 13 = 1), edge-detector tables (Ex 10.22, 10.20), latch trace (Ex 10.23), consistency with Ch 9 (8 ms frame 0 steps, 41 ms frame 3 steps), [basic.stc] invalid-pointer wording, [stmt.jump] destruction order, [depr.impldec], [lib.types.movedfrom]; Ex 10.24's "same with every conforming library" holds because ch10.cpp uses `rng() % n`, not a distribution.

## 11-collision-physics.md

(Checked and correct: Examples 11.1-11.22 arithmetic, closed forms y_n, Ex 11.7-11.26; integrator matrices incl. Verlet and RK4 entries, |R(ihω)|², shadow Hamiltonian invariance (scripted: drift 3e-15 over 1000 steps), energy band edges, crossing n = 18/h⁴, Minkowski box, slab times, fixed point v* = egh/(1+e), sizes of Polygon/Disc. Citations correct.)

### C-5  [2 numbers] [severity: imprecise] [confidence: high]
File: 11-collision-physics.md, §11.2.2 "The Stability Edge" (line ~638)
Text: "the integrator fails first, at two thirds of Nyquist"
Problem: The ratio is (2/h)/(π/h) = 2/π ≈ 0.637, not 2/3 (0.667); the chapter's own numbers are 120 vs 188.5 rad/s.
Fix: "the integrator fails first, at 2/π ≈ 64 % of the Nyquist limit"
Verified: 120/188.5 = 0.6366.

### C-6  [1 maths explanation] [severity: imprecise] [confidence: medium]
File: 11-collision-physics.md, §11.4.1 after Example 11.20 (line ~1263)
Text: "Moving away from the box the entry times are negative and the function reports a miss."
Problem: The move (8, −4) is not "away from the box": it still approaches in x (x slab entered at t = 0.5). It misses because the y slab of the fattened target [4,9]×[1,9] is occupied only for t ∈ [−2.25, −0.25]: both its entry and exit times are negative, so the latest entry (0.5) is after the earliest exit (−0.25).
Fix: "Moving by (8, −4), the box heads away from the target in y: the y slab is occupied only for t between −2.25 and −0.25, before the move starts, so the latest entry (0.5) comes after the earliest exit and the function reports a miss."
Verified: slab computation by hand with the mover's corner at (0, 0) and the target fattened by the unit box.

## 12-renderer.md

(Checked and correct: call counts 68/128, vtable slot offsets incl. Ex 12.5 (byte 64), present() byte formula (H+2)(W+5), Ex 12.7 counts, Ex 12.8 camera picture, Ex 12.14 trace, animation float bounds (2⁻²⁷, Sterbenz, 0.8 ms), Ex 12.16 simulated in float (index 2 then 1), midpoint derivation and invariant proof, tie parity, 91/63/28 counts, top-left counts, Ex 12.26 sampling, stroke area 16.597.)

### C-7  [1 tools/UB claim] [severity: imprecise] [confidence: high]
File: 12-renderer.md, §12.1.1 Exercise 12.1 answer (line ~243)
Text: "In practice GCC calls only `~IRenderer`, so `~Grid<char>` never runs and the 100-byte cell vector leaks; LeakSanitizer reports it at exit."
Problem: In the book's own build (ASan+UBSan, which includes LeakSanitizer), the run never reaches the leak report. With sized deallocation (GCC's default in C++14 and later), `delete` through `IRenderer*` calls `operator delete(void*, 8)` for a 40-byte object, and AddressSanitizer aborts at once with "new-delete-type-mismatch (size of the allocated type: 40 bytes; size of the deallocated type: 8 bytes)". The leak is only reported by a LeakSanitizer-only build (-fsanitize=leak). GCC 13 also gives no -Wall warning here, because the delete is inside the system header.
Fix: append: "Under the book's AddressSanitizer build you see an earlier error first: new-delete-type-mismatch, because the sized `operator delete` receives 8 bytes for a 40-byte object; a LeakSanitizer-only build (-fsanitize=leak) shows the leak."
Verified: compiled an equivalent reduced program in C-work/nvd.cpp with g++ 13.3 -fsanitize=address,undefined: ASan reports new-delete-type-mismatch (32 vs 8 bytes for the reduced class) and no compiler warning.

### C-8  [3 cross-reference] [severity: typo] [confidence: high]
File: 12-renderer.md, §12.1.2 "Coarse Calls and Their Count" (line ~380)
Text: "which also keeps the branch predictor right, as\nChapter 5 measured."
Problem: Bare unlinked "Chapter 5" referring to this book (the book's convention requires a link). The measurement is in §5.3.3.
Fix: "as [§5.3.3](05-polymorphism.md#533-indirect-branch-prediction) measured."
Verified: link checker script (C-work/links.py) and the target anchor exists.

### C-9  [1 standard citation] [severity: imprecise] [confidence: medium]
File: 12-renderer.md, §12.3.2 after the DoubleBufferedRenderer code (line ~957)
Text: "so `std::swap` uses its implicit moves, which transfer the vectors' pointers and copy no cells: constant time. Container swap also invalidates no pointers to elements; they now refer into the other container (C++20 [container.requirements.general])."
Problem: `std::swap(front_, back_)` on two `Grid`s does not call container swap: it performs one move construction and two move assignments of `Grid`, hence of `std::vector`. The cited no-invalidation guarantee is for `swap()` member/non-member on containers. That pointers survive a vector move assignment is what libstdc++ does (and the program checks addresses), but C++20 does not state it; it was only added by LWG 2321 for C++23.
Fix: "…copy no cells: constant time. On libstdc++ the element pointers survive, now referring into the other `Grid` (the program checks the addresses); C++20 guarantees this only for container `swap`, so a `Grid::swap` that calls `cells_.swap(other.cells_)` makes it portable."
Verified: reading of the swap and move rules ([container.requirements.general] "no swap() function invalidates any references, pointers, or iterators"); recollection of LWG 2321; medium confidence on the issue number.

## 13-pathfinding-ai.md

No findings. Checked: edge counts (Ex 13.2, 13.1), BFS distances/layers, Ex 13.5's 181 pushes (= 1 + 180 edges, grid is bipartite), Dijkstra traces (Ex 13.7, 13.9), lazy-deletion sums (Ex 13.9), tuple sizes, reduced costs and telescoping, 2×Manhattan half-edge count, expansion ratios (36 %, 7.3×, 20.2×, 7.24×), weighted-A* bound proof, crossing times 157/314/471, band widths in σ, ⌈2505/budget⌉, Ex 13.17-13.23; citations (Dijkstra 1959, Hart-Nilsson-Raphael 1968, Pohl 1970, Johnson 1977, ARA* 2003). Minor observation only: Ex 13.18 reports 35/400 = 8.8 % isolated-corner maps against the predicted 12.1 % without remarking that this is a ~2σ sampling low; not an error.

## 14-concurrency.md

No findings. Checked: Σk² partials, Amdahl table (all 16 entries), inverse-Amdahl fits 0.319/0.576/0.650 and prediction 1.31, Little's law 1183 B / 18.5 lines, 4.2 and 7.4 GB/s, 2²² sum 207 617 856, Ex 14.14/14.19 answers, efficiency table, timing ratios (238.3/72.6 = 3.3), GCC 13.3 codegen (compiled C-work/at.cpp: seq_cst store = xchg, acquire load = mov, fetch_add unused = lock add, used = lock xadd), 260 MiB L3 / 4 CPUs / 2.1 GHz matches lscpu of this machine; [intro.races] p2/p21, [atomics.order] p2/p4/p10; THEORY's "tsan CI step … 100x" exists; citations (Sewell et al. 2010, Boehm-Adve 2008, Blumofe-Leiserson 1999, Chase-Lev 2005, Amdahl 1967) correct.

## 15-mini-game.md

(Checked and correct: Ex 15.2 timing k+5/k+6 and conservation, Ex 15.3 reachability argument, draw-call count 30+12 and 15-char score line, mt19937 size 5000 and GameState 40, FNV-1a vectors and basis 14695981039346656037, mt19937/mt19937_64 10000th values, multiply-shift/modulo columns of draws 1 and 4, 2³² = 24·178956970 + 16 and bias/rejection rates, Ex 15.11 float sums 8 and 7 (re-derived by hand with spacing 8 near 10⁸), 27808/40320 = 69 %, Ex 15.13 exactness argument, exact sum 523 641 600 tenths and THEORY's +12 211.2, Higham bounds 3 490 940 and 62.4, FMA examples in double and float (tie to even), logistic step 51, replay sizes 38 and 216 012 bytes, D = 5 frames, ⌊INT_MAX/999⌋ = 2 149 633; libstdc++ uses Lemire's method for mt19937 (range 2³²−1); citations correct.)

### C-10  [1 C++ library rule] [severity: error] [confidence: high]
File: 15-mini-game.md, §15.1.2 "Containers and Moves" (line ~236-239)
Text: "And `survivors` is left *valid but unspecified* (§6.1.3): libstdc++ leaves it empty, but the code may only destroy it or assign to it, which is exactly what happens at the closing brace."
Problem: "Valid but unspecified" (C++20 [lib.types.movedfrom]) means any operation without preconditions is allowed: `size()`, `empty()`, `clear()`, `capacity()`, as well as assignment and destruction. "May only destroy it or assign to it" is too strict, and the chapter's own Exercise 15.5 says the opposite ("It may call it … member functions without preconditions are allowed").
Fix: "…libstdc++ leaves it empty, but the code may not rely on that: it may call only operations without preconditions (`size()`, `clear()`, assignment, destruction). Here it is simply destroyed at the closing brace."
Verified: C++20 [lib.types.movedfrom] wording; cross-read with Exercise 15.5 (line ~357).

## 00-introduction.md

(Roadmap figures for Chapters 8-15 all match the chapters: 8.0×, 50 000 migrations, 3 steps / 0 steps, 1 1 1 1 2, 10/20 Hz, 2.793 s, 1.82·10⁻⁸ s, 2 hits/12 damage, 2.10·10⁴, 5.26·10⁻², 2·10⁻¹⁴, 120 rad/s, 3000 pairs/≤5 iterations, 43/11 calls, 625/224 lines, 6924/2505/190/343/220, 47→3, 8 jobs × 10 000 = 80 000 (demo_job_system indeed uses 8 jobs), 1.76×, 3.3×, 4123659995, 52321624.0/52345312.0, frame 6. "70/70 checks passed" confirmed by running ./theory_examples. Platform cache sizes match lscpu (48 KiB L1d, 2 MiB L2 per core, 260 MiB L3). All "the C book, §…" references were checked against c-programming/book headings; see C-13 for the one that points at the wrong section. Figures for Chapters 1-7 are checked below, after those chapters.)

### C-11  [4 consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md, roadmap, Chapter 14 paragraph (line ~274)
Text: "Memory bandwidth bounds the speedup: a parallel sum reached 1.76× on 4 threads in one run"
Problem: Chapter 14 (§14.3.1, "The Bandwidth Ceiling", lines ~1080-1091) explicitly says the opposite of a settled fact: one thread moved only 4.2 GB/s, well below the 9.1 GB/s streaming rate, four threads 7.4 GB/s, "still below one core's streaming rate"; a bandwidth ceiling is "the likeliest explanation, not a measured fact". The Introduction states it as established.
Fix: "Shared resources, most likely memory bandwidth, limit the speedup: a parallel sum reached only 1.76× on 4 threads in one run, which no serial fraction explains,"
Verified: read §14.3.1 and Examples 14.17-14.18.

### C-12  [4 consistency / cross-reference] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Dependencies between chapters" table (lines ~294-310)
Text: rows "| 9 Game loop and timing | 3, (1) | 11, 15, (12) |", "| 10 Events and input | 2, 4, 6, (5) | 15, (12) |", "| 8 Entity component system | 3, 4, 7, (5) | (none) |", "| 15 Mini game | 6, 9, 10, 12, (4), (11), (14) | (none) |"
Problem: The table contradicts the chapters' own openings and content. Chapter 10 says it builds on "the ECS (Chapter 8) and above all the fixed-step loop of Chapter 9" and §10.4.2 depends on §9.2.1 throughout; yet row 10 lists neither 9 nor 8, and row 9's "Used by" omits 10. Chapter 15's §15.4.3 rebuilds the game on Chapter 8's `World`/`movement_system` and Chapter 7's `ArenaAllocator` (its own table lists Chapters 8 and 7), and §15.2.3 analyses Chapter 8's unordered_map iteration; yet row 8 says "Used by (none)" and row 15 lists neither 7 nor 8 (row 7's "Used by" also omits 15).
Fix: row 10 Uses "2, 4, 6, 9, (5), (8)"; row 9 Used by "10, 11, 15, (12), (13)"; row 8 Used by "15, (10), (13), (14)"; row 7 Used by "8, 14, (15)"; row 15 Uses "6, 8, 9, 10, 12, (4), (7), (11), (14)".
Verified: read the opening paragraphs of Chapters 10, 13, 14, 15 and §10.4.2, §15.2.3, §15.4.3.

### C-13  [3 cross-reference, C book] [severity: imprecise] [confidence: medium]
File: 12-renderer.md, §12.1.1 "Game Code Never Names the Platform" (line ~86)  (found while checking the Introduction's C-book table)
Text: "In C (the C book, §5.4.2) the same seam is a struct of function pointers that every backend fills in, plus a `void *` for the backend's state."
Problem: The C book's §5.4.2 is "Dispatch Tables and Type Safety" (an array of name/function pairs and a context-pointer callback). The struct-of-function-pointers interface that backends fill in is the C book's §12.5 "Interfaces as Structs of Function Pointers", §12.5.1 "Vtables in C", which is what the Introduction (§12.5) and Chapter 5 (§12.5.1) cite for the same idea.
Fix: "In C (the C book, §12.5.1) the same seam is …"
Verified: grep of c-programming/book headings and of the §5.4.2 text.

### C-14  [6 language] [severity: typo] [confidence: medium]
File: 00-introduction.md, "Who this book is for" (line ~101)
Text: "the sister C book is the prerequisite. Its last chapter, on interfaces built from function pointers, prepares for Chapter 5."
Problem: The C book's last chapter is "Advanced Topics" (variadics, preprocessor, errors, void*, interfaces); interfaces of function pointers are its last sub chapter, §12.5.
Fix: "Its last sub chapter (the C book, §12.5), on interfaces built from function pointers, prepares for [Chapter 5](05-polymorphism.md)."
Verified: c-programming/book/12-advanced-topics.md headings.

## 01-from-c-to-cpp.md

(Checked and correct: g++ 13.3 diagnostics for the C11 program compiled as C++ (reproduced exactly), C/C++ type differences, overload ranks and every pick/describe/place verdict incl. Ex 1.11-1.13, nullptr → std::string and libstdc++'s logic_error, mangled names, sizes in Ex 1.8 and Ex 1.7, macro expansions, tiles_for, auto deductions, 28 characters, string SSO 15, vector capacities and Ex 1.21 (8 allocations, 127 moves). Intro's Chapter 1 figures (describe(2.5) ambiguous; int& member → sizeof 8; Vec2 in one SSE register) match.)

### C-15  [1 tools claim] [severity: imprecise] [confidence: high]
File: 01-from-c-to-cpp.md, §1.1.1 "Valid C That C++ Rejects" (line ~68)
Text: "The following C11 program compiles warning-free with `gcc -std=c11 -Wall -Wextra -pedantic`:"
Problem: It does not. GCC 13.3 with those flags emits four `-Wunused-variable` warnings (for `tag`, `name`, `new` and `class`, none of which is used). It compiles without errors, and without any warning about the four constructs the section discusses.
Fix: "The following C11 program compiles with `gcc -std=c11 -Wall -Wextra -pedantic` without errors, and its only warnings are for the four unused variables:" (or add `(void)tag; (void)name; (void)new; (void)class;` before `free(hp);` and keep "warning-free").
Verified: compiled the exact listing (C-work/c11.c) with gcc 13.3: exit 0, four -Wunused-variable warnings; as C++ the three errors and one warning match the text.

## 02-classes-raii.md

No findings. Checked: sizes 40/40/32 and TextureHandle padding, mangled names incl. D1/D2, Ex 2.4 hit-point values (150, −100), construction/destruction logs (Ex 2.11-2.19, Ex 2.8, 2.10, 2.13, 2.14), exception rules ([except.ctor], [except.spec], [except.terminate]), unique_ptr sizes 8/16, deferred-deletion frame arithmetic (Ex 2.25-2.27, Ex 2.19 N = 3 → frame 6, 3 hazards), citations. Intro's Chapter 2 figures (130 damage, "+tex +snd -snd -tex") match.

## 03-game-math.md

No findings. Checked: Exercise 3.5's (3, 6) under C++17 operand sequencing of overloaded compound assignment, std::min/max NaN behaviour and libstdc++ std::clamp returning NaN, float/double π directions and cos values, 360° overshoot 1.748e-7, T·R·S / S·R·T traces, turret position, Ex 3.14 counts (18 000 vs 6 054, N > 4.5, affine product 12), camera view coordinates, rigid-inverse failure (diag 4, −3t), gimbal-lock rows for ±90° pitch (derived by hand), SU(2) map and determinant, Pauli identities, Ex 3.20 kernel argument, nlerp angle formula and Ex 3.25 derivatives (4 tan(Ω/2) = 2.886, 2 sin Ω = 1.898, ratio 1.52), drift ratios (284×, 0.28, 4.6 h, 3.4 %), Ex 3.23 (167 / ~600). Citations (Shoemake 1985, Stuelpnagel 1964, Kuipers 1999, Sakurai-Napolitano 2011) correct. Intro's Chapter 3 figures ((100, 51), (0, 1), q = −1 at 2π, slerp 0.25, nlerp 0.2030-0.2866) match.

## 04-templates-stl.md

(Checked and correct: macro evaluation counts, mangled `_Z8my_clampIiET_S0_S0_S0_` (compiled a static function template: GCC adds no `L` for templates, so the symbol is right), deduction table, Ex 4.6 ambiguity (reproduced: GCC 13.3 and Clang 18.1.3 both report the call as ambiguous), two-phase lookup, neighbour sum 208, allocation counts, sizes 32/18/240, vector<bool> capacity 64, accumulate truncation (0, 8), lambda sizes, std::function SBO consistent with Ch 10, VectorSpace verdicts incl. long double, subsumption examples, citations. The callbacks from Ch 8 (§4.3.1 texture registry, Example 4.16's operator[] trap) and Ch 13 (§4.3.3) point at the right places. Intro's Chapter 4 figures match.)

### C-16  [1 standard citation] [severity: typo] [confidence: high]
File: 04-templates-stl.md, §4.3.2 "Searching and Removing" (line ~1035)
Text: "C++20 wraps the idiom as `std::erase` and `std::erase_if` (C++20 [vector.erase])."
Problem: The stable name of that clause is [vector.erasure] ("Erasure", 22.3.11.6 in N4861); there is no [vector.erase]. Chapter 15 cites it correctly as C++20 [vector.erasure], and Chapter 8 the analogous [unord.map.erasure].
Fix: "(C++20 [vector.erasure])"
Verified: N4861 clause names; cross-read 15-mini-game.md line ~253 and 08-ecs.md line ~478.

### C-17  [3 cross-reference convention] [severity: typo] [confidence: high]
File: 04-templates-stl.md, §4.3.3 "Templates Against std::function" (line ~1135)
Text: "the pattern of the C book's `void *` callbacks (§12.4.2) packaged safely"
Problem: A bare "§12.4.2" is, by the book's own convention, a reference to this book, and this book has a §12.4.2 ("Ties, Seams and Aliasing"), so the reader is sent to the wrong place. The C book is to be cited as "the C book, §N".
Fix: "the pattern of the C book's `void *` callbacks (the C book, §12.4.2) packaged safely"
Verified: link-check script flagged the bare §; c-programming/book §12.4.2 is "Callbacks with Context".

### C-18  [2 cross-reference to standard] [severity: imprecise] [confidence: medium]
File: 04-templates-stl.md, §4.3.1 "unordered_map: The Asset Registry" (line ~885-887)
Text: "The standard keeps the *load factor* … at or below `max_load_factor()`, 1.0 by default, by rehashing into more buckets as it fills (C++20 [unord.req])."
Problem: Same as C-2 (Chapter 8): the default 1.0 comes from the constructors' specification, C++20 [unord.map.cnstr]; [unord.req] states the general requirements. The two chapters should be fixed together.
Fix: "(C++20 [unord.req]; the default 1.0 is in [unord.map.cnstr])"
Verified: as for C-2.

### C-19  [6 language/precision] [severity: typo] [confidence: medium]
File: 04-templates-stl.md, Exercise 4.14 answer (line ~922) (and the prose after Example 4.15, line ~875)
Text: "Capacities 1, 2, 4, …, 128: 8 reallocations, final capacity 128." / "which is 11 reallocations"
Problem: The first of these (capacity 0 → 1) is an allocation, not a reallocation; Chapter 1 (Exercise 1.21) counts the same sequence correctly as "eight allocations" (seven of them reallocations). The two chapters describe the same libstdc++ growth with different words.
Fix: Exercise 4.14: "8 allocations (7 of them reallocations), final capacity 128." Prose: "which is 11 allocations". (The program's output line "11 reallocations for 1000 push_backs" would need the same wording change in a later phase.)
Verified: compared with 01-from-c-to-cpp.md Exercise 1.21.

## 05-polymorphism.md

(Checked and correct: sizes and offsets (Enemy 16, Pickup/HealthPack tail-padding reuse, Beacon 32 / Beacon2 24 with r at 20), vtable layouts and the secondary vptr at +48, thunk mangling `_ZThn16_`, member-pointer ptr words 17/25/33, float bit patterns (−2.0f, 8.0f, 9.0f, π), misprediction arithmetic (4.41 ns, 8.8 ns, 18.5 cycles; consistent with Ch 12's "about 9 ns" and the Introduction's 2.5×/18 cycles), Ex 5.21 expectation n/2 and σ ≈ 707, variant sizes, timing ratios (3.78×, 8.2×), 14π, 4π, citations.)

### C-20  [2 numbers / comparison] [severity: imprecise] [confidence: medium]
File: 05-polymorphism.md, §5.2.1 "The vptr Is the First Word" (line ~667-672)
Text: "`Plain` is one float. `Circle` is 8 bytes of vptr, `scale` at 8, `r` at 12: 16 bytes, aligned to 8 because a pointer is. One `virtual` keyword quadrupled the object. For an enemy that is irrelevant; for a million particles it quadruples the memory traffic"
Problem: The comparison is not like with like: `Circle` carries two floats (`scale`, `r`, 8 bytes of data) while `Plain` carries one. Against the same data the vptr doubles `Circle` (8 → 16); the factor 4 holds for `Shape` itself (one float, sizeof 16), which is what `Plain` mirrors ("the same data without virtual functions"). Example 5.27 gets the comparison right (CircleC 4 vs CircleCV 16, same data).
Fix: "`Plain` is one float; a polymorphic class with the same one float, `Shape`, is 16 bytes: the vptr, the float and 4 bytes of padding. One `virtual` keyword quadrupled the object. `Circle` adds `r` in that padding: 8 bytes of vptr, `scale` at 8, `r` at 12, 16 bytes, twice its 8 bytes of data. For an enemy that is irrelevant; for a million small particles it multiplies the memory traffic."
Verified: layout arithmetic (vptr 8 + float 4 → 16 with 8-byte alignment); Example 5.27 for the like-for-like case.

## 06-move-semantics.md

(Checked and correct: value-category table and Ex 6.3, overload choices of Ex 6.5, moved-from guarantees ([lib.types.movedfrom], [defns.valid], [unique.ptr.single.ctor], [string.cons]), implicit-declaration table vs [class.copy.ctor] p8 / [class.copy.assign] p4, relocation counts 15 and 31, guaranteed elision cited as [dcl.init] 17.6.1 (as the brief requires), NRVO/implicit-move paragraphs, smart-pointer sizes, control-block allocations, cycle example, Ex 6.22 count 6. Compiled checks: libstdc++ 13 marks std::move [[nodiscard]] (warning reproduced) and does not warn on a discarded `unique_ptr::release()`, both as the text says. THEORY.md's "copy 34.06 ms, move 0.04 us" matches the text and the Introduction.)

### C-21  [3 cross-reference convention] [severity: typo] [confidence: high]
File: 06-move-semantics.md, §6.2.2 after Example 6.12 (line ~753)
Text: "Only `Plain` moves; Chapter 2's `PixelBuffer`, which follows the rule of three, likewise copies whenever it is \"moved\"."
Problem: Bare unlinked "Chapter 2" referring to this book; the convention requires a link (PixelBuffer is in §2.4.1).
Fix: "Only `Plain` moves; the `PixelBuffer` of [§2.4.1](02-classes-raii.md#241-ownership-and-copying), which follows the rule of three, likewise copies whenever it is \"moved\"."
Verified: link-check script (BARECH hit at 06:753); PixelBuffer is defined in §2.4.1 "The Rule of Zero and the Rule of Three".

## 07-memory-performance.md

(Checked and correct: line/page counts, utilization, Sattolo tour and H_65536 ≈ 11.67, latency table cycles and the 72× ratio, TLB reach, Little's law (1183 B, 18.5 lines, 0.49 GB/s, 18×), roofline numbers (67.2, 7.38, 1.52/0.57 GFLOP/s, 44/118), allocation counts (16 376 B, 660/s, 21, 8188 B, 1020 B), alignment rounding incl. align 6 → 2, Ex 7.11 (160/70), particle layout 29/32, padding examples, vector<bool> 25 000 B, traffic model 64/24/32 B and 2.67×, 74.5/24.1 = 3.09, AoS 34.4 GB/s, instruction counts 6 vs 12, frame budget figures, citations. The SoA/AoS figure is "3.09×" (measured) / "2.67×" (model) consistently in Ch 7 and the Introduction; no "about 2×" occurs anywhere in the book. Intro's Chapter 7 figures match the chapter.)

### C-22  [2 numbers] [severity: imprecise] [confidence: high]
File: 07-memory-performance.md, §7.3.3 "The Measurement" table (line ~1198), repeated at line ~1247-1248
Text: "| SoA | 24.1 ms | 24 B × 4·10⁷ | 39.9 GB/s |" and "SoA reached 39.9 GB/s of traffic, AoS 34.4 … `2.67 × 39.9/34.4 ≈ 3.09`"
Problem: The row does not compute: 24 B × 4·10⁷ = 9.6·10⁸ B in 24.1 ms is 39.8 GB/s (39.83). THEORY.md's 39.9 was evidently computed from the unrounded time (about 24.06 ms); a reader who checks the table gets 39.8. (The AoS row, 2.56·10⁹ B / 74.5 ms = 34.4, does check.) The product statement holds with either value (2.67 × 39.8/34.4 = 3.09).
Fix: table "| SoA | 24.1 ms | 24 B × 4·10⁷ | 39.8 GB/s |"; prose "SoA reached 39.8 GB/s of traffic, AoS 34.4 … `2.67 × 39.8/34.4 ≈ 3.09`" (optionally a footnote that THEORY.md prints 39.9 from the unrounded 24.06 ms).
Verified: 9.6e8 / 0.0241 = 3.983e10; THEORY.md line 659 prints "SoA 24.1 ms (39.9 GB/s)".

### C-23  [3 cross-reference convention] [severity: typo] [confidence: high]
File: 07-memory-performance.md, §7.4 intro and §7.4.1 (lines ~1306 and ~1316)
Text: "how the standard library supports the allocation patterns of §7.2." / "makes the numbers of §7.1 concrete."
Problem: Bare unlinked "§7.2" and "§7.1" referring to this book; the convention requires links.
Fix: "[§7.2](07-memory-performance.md#72-custom-allocators)" and "[§7.1](07-memory-performance.md#71-the-memory-hierarchy)".
Verified: link-check script (BARE hits at 07:1306 and 07:1316).

### C-24  [1 C++ rule, wording] [severity: imprecise] [confidence: medium]
File: 07-memory-performance.md, §7.2.2 "Object Lifetime in Raw Storage" (line ~714-717)
Text: "*Implicit-lifetime types* (C++20 [basic.types]) include scalars, arrays, and classes like `Vec2` with a trivial destructor and a trivial constructor."
Problem: Read naturally, this says Vec2's default constructor is trivial, which Chapters 3 and 8 explicitly deny (default member initializers make it non-trivial; Example 3.1 prints "trivially default constructible: no"). Vec2 qualifies because it is an aggregate, and also because its copy/move constructors are trivial: the rule ([class.prop]) asks for "at least one trivial eligible constructor", not a trivial default constructor.
Fix: "…include scalars, arrays, aggregates such as `Vec2`, and classes with a trivial destructor and at least one trivial eligible constructor (for `Vec2` its copy constructor; its default constructor is not trivial, §3.1.1)."
Verified: C++20 [class.prop]/9 definition of implicit-lifetime class; Example 3.1 output.

## Cross-chapter items found while resolving callbacks

(All callbacks noted while reading 8-15 were checked against their targets after reading 1-7: §4.3.1 texture registry, Example 4.16, §7.1.2, §7.2.3, §5.3.2, §6.2.3, §6.4.1, §2.1.2, §10.1.2, §3.2.2, §3.3.1, §3.4.3, §11.2.1/§11.2.3, §11.4.1/§11.4.2, §15.4.1, §10.4, §2.4.1, §6.2.1, §3.1.1, §12.3.2, §15.2.2/§15.2.3, §15.3.1, §1.4.1, §7.1.1, §7.1.3, §6.2.2, §5.1.3, §4.2.1, §2.3.1, §5.3.3 — all correct except the following.)

### C-25  [3 callback] [severity: error] [confidence: high]
File: 10-events-input.md, §10.1.3 (line ~396-397) and 11-collision-physics.md, §11.3.3 (line ~1106-1107)
Text: 10: "[§5.4.1](05-polymorphism.md#541-closed-sets-with-stdvariant) used it for a closed set of enemies; here the closed set is the events." 11: "[§5.4.1](05-polymorphism.md#541-closed-sets-with-stdvariant) weighs the same trade-off for enemies."
Problem: §5.4.1 does not use enemies. Its closed set is shapes (`std::variant<CircleV, SquareV>`, `area_of`, the 2 000 000 shuffled shapes of Example 5.24, "Bytes per shape", adding a `Triangle`), and its closing remark is that "events and collision shapes are closed sets". `Enemy` is the open hierarchy of §5.1.
Fix: 10: "…used it for a closed set of shapes; here the closed set is the events." 11: "…weighs the same trade-off for the `Shape` hierarchy."
Verified: read §5.4.1 (05-polymorphism.md lines ~1342-1512).

### C-26  [3 cross-reference convention] [severity: typo] [confidence: high]
File: 11-collision-physics.md (lines ~262, ~385, ~990) and 15-mini-game.md (line ~468)
Text: "(Chapter 3's dot product of a vector with itself)"; "(the `dt` of Chapter 9's fixed-step loop)"; "tested with Chapter 3's 2D cross product"; "the fixed `dt` of Chapter 9's accumulator"
Problem: Bare unlinked "Chapter N" references to this book (convention: every reference to this book is a link). Same class as C-8 (Ch 12) and C-21 (Ch 6).
Fix: "[§3.2.1](03-game-math.md#321-dot-and-cross-products)'s dot product…", "the `dt` of [Chapter 9](09-game-loop.md#921-the-accumulator-loop)'s fixed-step loop", "tested with the 2D cross product of [§3.2.1](03-game-math.md#321-dot-and-cross-products)", "the fixed `dt` of [Chapter 9](09-game-loop.md#921-the-accumulator-loop)'s accumulator".
Verified: link-check script BARECH hits; anchors exist.

### C-27  [3 callback] [severity: imprecise] [confidence: low]
File: 09-game-loop.md, §9.4.3 "Injecting the Clock" (line ~1320)
Text: "This is the *policy* style of [§4.3.3](04-templates-stl.md#433-lambdas-and-function-objects); a virtual `IClock::now()` would allow switching clocks at run time"
Problem: §4.3.3 never uses the term "policy"; what it shows is a callable passed as a template parameter (inlined, one instantiation per type) against `std::function`. The idea matches, the name does not, so a reader looking for "policy" in §4.3.3 finds nothing.
Fix: "This is the template-parameter technique of [§4.3.3](…) (often called a *policy*): …"
Verified: read §4.3.3.

### C-28  [5 citation] [severity: imprecise] [confidence: medium]
File: THEORY.md line ~1500 (feeds the PDF bibliography), against 11-collision-physics.md line ~1383
Text: THEORY.md: "Christer Ericson, *Real-Time Collision Detection* (2004)"; Ch 11: "C. Ericson, *Real-Time Collision Detection*, Morgan Kaufmann, 2005."
Problem: The book itself uses 2005 consistently (only Ch 11 cites Ericson, with 2005). But BOOKS.md says the PDF merges each chapter's Further reading with THEORY.md's list into one bibliography, so the merged bibliography will carry Ericson with 2004 from THEORY.md as well (a duplicate entry or a conflicting year). The open item in the brief asks for 2005 everywhere.
Fix: THEORY.md: "(2005)" (Morgan Kaufmann; released December 2004, copyright 2005).
Verified: grep for "Ericson" over book/*.md and THEORY.md.

### C-29  [6 language] [severity: typo]
- 00-introduction.md line ~217-218: "from 1.8 ns per load at 16 KB to 129.8 ns at 64 MB" → "at 16 KiB … at 64 MiB" (Ch 7 measures 16 KiB/64 MiB working sets, and the Introduction's own conventions define KiB/MiB).
- 01-from-c-to-cpp.md line ~139: "C11 makes a struct with no named members undefined (§6.7.2.1p8)" → "(C11 §6.7.2.1p8)" (every other C-standard citation in the chapter carries the "C11" prefix; a bare § reads as a reference to this book).
- 04-templates-stl.md: see C-17 (bare "§12.4.2").

