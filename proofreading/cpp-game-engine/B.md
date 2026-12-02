# Proofreader B notes (C++ Game Engine book)

## Summary (proofreader B, read back to front: 15 → 01, then 00)

47 entries (B-1 … B-47). Entries B-4, B-18, B-38, B-47 record "no findings" plus what was re-derived; B-14, B-20, B-25, B-32, B-39, B-42 are formatting-only nits.

Substantive findings by category and severity:

| Category | error | imprecise | typo | total |
|---|---|---|---|---|
| 1 C++ / computing / maths | 5 (B-7, B-8, B-34, B-35, B-41) | 9 (B-1, B-2, B-5, B-10, B-11, B-12, B-17, B-21, B-28) | 0 | 14 |
| 2 Numbers | 1 (B-26) | 2 (B-3, B-16) | 0 | 3 |
| 3 Cross-references / callbacks | 0 | 2 (B-23, B-31) | 5 (B-13, B-15, B-27, B-30, B-37) | 7 |
| 4 Cross-chapter consistency | 0 | 5 (B-19, B-24, B-43, B-44, B-46) | 1 (B-45) | 6 |
| 5 Citations | 0 | 0 | 1, low confidence (B-29) | 1 |
| 6 Language / clarity | 0 | 1 (B-36) | 5 with content (B-6, B-9, B-22, B-33, B-40) + 6 formatting-only (B-14, B-20, B-25, B-32, B-39, B-42) | 12 |

Five most serious:
1. B-26: Ch 7's table still says SoA 39.9 GB/s; its own 24 B × 4·10⁷ / 24.1 ms = 39.8 GB/s (the THEORY.md correction the brief lists for Ch 7 is not in the text).
2. B-7: Ch 13 defines an aggregate as having "no base classes", which has been false since C++17. Ch 8 and Ch 11 give two more variants of the definition (B-17, B-24).
3. B-8: Ch 13 says AddressSanitizer reports the dangling `const auto& [f,x,y] = open.top(); open.pop();` with one element in the heap. It does not, because the vector buffer is still allocated. Reproduced with GCC 13.3: silent without `-D_GLIBCXX_SANITIZE_VECTOR`.
4. B-34: Ch 4 cites `std::erase`/`erase_if` as C++20 [vector.erase]. The stable name is [vector.erasure], which Ch 15 already uses correctly.
5. B-35: In Ch 4 Exercise 4.6, the second witness for "neither is more specialized" is wrong: `T f(T, int, int)` does accept `(2.5, 1.5, 0.5)` (compiled).
Next most serious: B-41 (Ch 1's C11 program is said to compile "warning-free" with -Wall but gives 4 unused-variable warnings), B-43 (the Introduction restates "memory bandwidth bounds the speedup", which Ch 14 retracts), and B-44 (the Introduction's dependency table contradicts several chapter openings, e.g. Ch 10 "above all" uses Ch 9, and Ch 15 uses Ch 7 and Ch 8).

Brief's known-issue checks: Ericson is cited once (Ch 11, 2005, which is correct). Guaranteed elision is cited as C++20 [dcl.init] 17.6.1 (correct). No "about 2×" SoA figure remains anywhere; the book uses 2.67×/3.09× consistently. The Sturmian, beat, offset-not-address, `Packed alignas(64)`, `lock add`/`lock xadd` and FNV-basis corrections appear only in their own chapters and are not contradicted elsewhere. Ch 9/10 use correct FNV bases. The exception is 39.9 vs 39.8 (B-26).


## 15-mini-game.md

### B-1  [1 C++] [severity: imprecise] [confidence: high]
File: 15-mini-game.md, §15.1.2 "Containers and Moves" (line ~236-239)
Text: "`survivors` is left *valid but unspecified* ... libstdc++ leaves it empty, but the code may only destroy it or assign to it"
Problem: Too strict, and contradicts Exercise 15.5 of the same chapter (and C++20 [lib.types.movedfrom]): a valid-but-unspecified library object may have any operation without preconditions called on it (size(), clear(), empty(), ...), not only destruction or assignment. Exercise 15.5's answer says "It may call it [size()]".
Fix: "... libstdc++ leaves it empty, but the code may use it only through operations without preconditions (destroy, assign, `clear()`, `size()`), and here it is simply destroyed at the closing brace."
Verified: re-read Exercise 15.5 answer (line ~357) and [lib.types.movedfrom] wording.

### B-2  [1 C++/logic] [severity: imprecise] [confidence: high]
File: 15-mini-game.md, Exercise 15.1 answer (line ~176-179)
Text: "And at row 0 it would be overwritten by the score line, drawn after the asteroids."
Problem: The score line is `"dodged:N hits:M"`, 15 characters (the chapter itself says so in Example 15.4), drawn at x = 0. On a 24-column field, an asteroid at row 0 in columns 15-23 would NOT be overwritten, so the second "independent reason" holds only for columns 0-14.
Fix: "And in columns 0-14 of row 0 it would be overwritten by the 15-character score line, drawn after the asteroids." (or drop the claim of a second full reason)
Verified: run_mini_game in main.cpp (draw_text(0, 0, "dodged:" + ... + " hits:" + ...)), W = 24; Example 15.4 prose "The 15 characters of each score line".

### B-3  [2 numbers] [severity: imprecise] [confidence: high]
File: 15-mini-game.md, after Example 15.12 (line ~713)
Text: "The three results differ by one `float` spacing, 4 at this magnitude"
Problem: 52364164 and 52364156 differ from each other by 8, two spacings. Only each completion-order result differs from the slot-order result by one spacing.
Fix: "Each completion-order result differs from the slot-order one by one `float` spacing, 4 at this magnitude"
Verified: arithmetic on the quoted output (52364164 - 52364156 = 8; ulp in [2^25, 2^26) = 4).

### B-4  [6 language/clarity] [severity: typo] [confidence: high]
File: 15-mini-game.md
- No language errors of note found. (Checked: all quoted numbers of Ex. 15.1-15.26 re-derived: FNV vectors, mt19937 [rand.predef] values, 2^32 mod 24 = 16, Higham bounds 3490940.5 / 62.4, exact sum 52364160.0 and the 12211.2 gap, logistic one-ulp 2^-54 and step 50.7, 216012-byte replay, 2149633 safe additions, sizeof(mt19937) = 5000, sizeof(GameState) = 40, float absorption at 1e8 giving 7 vs 8.)

## 14-concurrency.md

### B-5  [1 hardware] [severity: imprecise] [confidence: medium]
File: 14-concurrency.md, §14.3.3 "Contention and Job Granularity" (line ~1307-1310)
Text: "pulling its cache line from each other: the false-sharing ping-pong of [§14.3.2](...), now on the mutex word."
Problem: The mutex word is genuinely shared and written by every worker; its line bouncing is true sharing (contention on one variable), not false sharing, which §14.3.2 defines as threads that share no data but share a line. The coherence mechanism is the same; the label is wrong.
Fix: "pulling its cache line from each other: the same line ping-pong as in [§14.3.2](...), but now on a word they truly share, the mutex."
Verified: re-read §14.3.2 definition ("the program shares no data, but the hardware shares a line").

### B-6  [6 language/clarity] [severity: typo] [confidence: high]
File: 14-concurrency.md
- Example 14.24 (line ~1343-1346): the prose describes only the six-push / two-pop / two-steal script, but the output's last line "one job left: owner pop -> 7, thief steal -> empty" comes from a second, fresh deque holding the single job 7 (ch14.cpp builds `StealDeque one; one.push(7);`). Add: "... a thief steals two; then a fresh deque holding one job, 7, is popped by the owner and stolen from by a thief."
- Example 14.2 (line ~163): "Reading `answer` and `frames` after the join" — `answer` appears in neither the code excerpt nor the prose (the output says "value written by the thread"). Either name it in the example's description ("reads a value, `answer`, written by the thread") or say "Reading the thread's value and `frames` ...".
- Verified OK (no finding): Amdahl table, f fits 0.319/0.576/0.650 and prediction 1.31, Little's law 1183 B = 18.5 lines, 128 MiB (2^25 ints, theory_examples.cpp) / 31.97 ms = 4.2 GB/s, 207617856, p = 36 in Ex. 14.14, Ex. 14.19 answer 900 particles; GCC 13 -O2 code generation checked: seq_cst store = xchg, fetch_add unused = lock add, used = lock xadd, release store / seq_cst load = plain mov.

## 13-pathfinding-ai.md

### B-7  [1 C++ standard] [severity: error] [confidence: high]
File: 13-pathfinding-ai.md, §13.1.1 "Vertices, Edges and GridPos" (line ~86-88)
Text: "`GridPos` is an *aggregate* (C++20 [dcl.init.aggr]): a class with no user-declared constructors, no private members, no base classes and no virtual functions."
Problem: Since C++17 an aggregate may have base classes; C++20 [dcl.init.aggr]/1 forbids only virtual, private or protected *base classes*, and "no private members" is really "no private or protected direct non-static data members" (private member functions are allowed). Also no *inherited* constructors.
Fix: "a class with no user-declared or inherited constructors, no private or protected direct non-static data members, no virtual functions, and no virtual, private or protected base classes."
Verified: C++20 [dcl.init.aggr]/1 wording (public non-virtual bases allowed since C++17, P0017).

### B-8  [1 C++/tools] [severity: error] [confidence: high]
File: 13-pathfinding-ai.md, §13.2.2 "Structured Bindings and the Copy from top()" (line ~656-660)
Text: "with one element, or after an `emplace` that reallocates the vector, it dangles, and reading through it is undefined behaviour that AddressSanitizer reports."
Problem: Only the reallocation case is caught by ASan by default (heap-use-after-free). In the one-element case `pop_back` ends the tuple's lifetime but the vector's buffer stays allocated, so plain `-fsanitize=address` reports nothing; libstdc++ annotates vector capacity for ASan only with `-D_GLIBCXX_SANITIZE_VECTOR` (then it reports container-overflow).
Fix: "... it dangles, and reading through it is undefined behaviour; AddressSanitizer reports the reallocation case, but the one-element case only if libstdc++'s vector annotations are enabled with `-D_GLIBCXX_SANITIZE_VECTOR`."
Verified: B-work/pq.cpp: priority_queue with one entry, `const auto& [f,x,y] = open.top(); open.pop();` then read: with -fsanitize=address,undefined (GCC 13.3) prints "7 1 1 size 0", exit 0, no report; with -D_GLIBCXX_SANITIZE_VECTOR ASan reports container-overflow.

### B-9  [6 language/clarity] [severity: typo] [confidence: medium]
File: 13-pathfinding-ai.md
- Example 13.6 prose (line ~439): "Dijkstra walks round the swamp: down 3, across 7, up 3" — the printed path goes right 2, down 3, right 3, up 3, right 2 (the move totals are right, but the order is not what the picture shows; "down 3, across 7, up 3" describes Example 13.3's route). Suggest: "Dijkstra walks round the swamp: 7 steps across and 3 down and 3 up, 13 steps of cost 1".
- Verified OK (no finding): edge counts 46+46, 18240, 9215 / (1,45), BFS layers sum 56, Example 13.7 and Exercise 13.9 traces, reduced cost 6 = 13-7+0, 10473/20946, weighted A* ratios (15.8%, 7.3x, 20.2x, 36%), 1-(15/16)^2 = 0.121, sin crossings at t = 157, 314, 471, band widths in sigma, 390 / 260 ticks, ceil(2505/budget). Guard trace of Example 13.17 re-derived by hand.

## 12-renderer.md

### B-10  [1 C++/UB] [severity: imprecise] [confidence: high]
File: 12-renderer.md, §12.1.1 "Clipping Is Part of the Contract" (line ~195-198)
Text: "so without the `in_bounds` test an off-screen draw would write outside the buffer: undefined behaviour, reported by AddressSanitizer as a heap buffer overflow."
Problem: `Grid::at` computes `y*width + x` on the flat vector, so many off-screen draws stay inside the buffer: x = width (or any x in [width, ...) with y < height-1) wraps into the next row and silently overwrites a visible cell; negative x with y > 0 wraps into the previous row. Only draws whose flat index falls outside [0, w*h) are heap overflows that ASan sees. E.g. Example 12.3's `draw_glyph(10, 0, 'X')` on the 10 x 3 grid is index 10 = cell (0, 1). (The out-of-range index is still a precondition violation of the class, but there is no UB and no ASan report.)
Fix: "... an off-screen draw would either wrap into a neighbouring row (x past an edge lands in the next or previous row) and corrupt a visible cell silently, or, past the first or last row, write outside the buffer: undefined behaviour, reported by AddressSanitizer as a heap buffer overflow."
Verified: main.cpp Grid::at (cells_[y*width_ + x], no check); index arithmetic for Example 12.3's four X's: (-1,0) -> -1 (overflow), (10,0) -> 10 (inside, wraps), (0,-1) -> -10 (overflow), (0,3) -> 30 (overflow).

### B-11  [1 tools] [severity: imprecise] [confidence: high]
File: 12-renderer.md, Exercise 12.1 answer (line ~243-245)
Text: "In practice GCC calls only `~IRenderer`, so `~Grid<char>` never runs and the 100-byte cell vector leaks; LeakSanitizer reports it at exit."
Problem: True for standalone LeakSanitizer (`-fsanitize=leak`), but the book's own build is `-fsanitize=address`, and there GCC's sized deallocation passes 8 bytes (sizeof(IRenderer)) for a 40-byte object, so AddressSanitizer stops first with "new-delete-type-mismatch" and the leak report never appears. A reader who tries this with the book's flags sees a different error.
Fix: append "(Under the book's AddressSanitizer build the program stops even earlier, at the `delete`, with a new-delete-type-mismatch report: the sized `operator delete` receives 8 bytes for a 40-byte object.)"
Verified: B-work/nvd.cpp (interface with non-virtual dtor, final derived holding a 100-byte vector, deleted via unique_ptr<Base>): -fsanitize=address,undefined -> "ERROR: AddressSanitizer: new-delete-type-mismatch"; -fsanitize=leak -> "100 byte(s) leaked in 1 allocation(s)".

### B-12  [1 C++ standard] [severity: imprecise] [confidence: medium]
File: 12-renderer.md, §12.3.2 "Back Buffer, Front Buffer, Swap" (line ~957-961)
Text: "so `std::swap` uses its implicit moves, which transfer the vectors' pointers and copy no cells: constant time. Container swap also invalidates no pointers to elements; they now refer into the other container (C++20 [container.requirements.general])."
Problem: `swap(front_, back_)` on `Grid<char>` is the generic std::swap: one move construction and two move assignments of `Grid`, i.e. vector move ctor/move assignment, not `vector::swap`. The cited guarantee ("no swap() function invalidates any references, pointers, or iterators") is about container `swap`; for move construction/assignment C++20 does not state it (it is LWG 2321, adopted only later). libstdc++ does transfer the buffers, which is what Example 12.15 observes.
Fix: either give `Grid` a member/ADL `swap` that calls `cells_.swap(...)` (then the citation applies), or reword: "... constant time. With libstdc++ (and every mainstream library) the moved buffers keep their addresses, so pointers to cells now refer into the other grid; the standard guarantees this outright only for container `swap` (C++20 [container.requirements.general])."
Verified: read code excerpt (using std::swap; swap(front_, back_) on Grid, which has no swap of its own per §12.3.2/main.cpp Grid); C++20 [container.requirements.general] p? wording on swap only.

### B-13  [3 cross-reference convention] [severity: typo] [confidence: high]
File: 12-renderer.md, §12.1.2 (line ~380)
Text: "which also keeps the branch predictor right, as Chapter 5 measured."
Problem: unlinked reference to this book's chapter (convention: every reference is a Markdown link); the measurement is in §5.3.3.
Fix: "as [§5.3.3](05-polymorphism.md#533-indirect-branch-prediction) measured."
Verified: link-convention script over all chapters (B-work/links.py and an unlinked "Chapter N" scan).

### B-14  [6 language] [severity: typo] [confidence: high]
File: 12-renderer.md
- line ~576-578: two consecutive blank lines after the CameraRenderer code block (harmless, but the only double blank in the chapter).
- Verified OK (no finding): Example 12.1 positions (8/11/14, 24-char borders), Example 12.4 vtable offsets, speculative devirtualization asm (reproduced with GCC 13.3 -O2: `movq 24(%rax)`, `cmpq`, `jne`, and `movb $120, 1(%rdx,%rax,2)` for the final-class call), Exercise 12.4 = 128 / 68, Example 12.7 counts 43/32/30, Exercise 12.11 (H+2)(W+5), Exercise 12.14 ".A...C", Example 12.18 float spacings, Sterbenz argument and the 0.8 ms bound, Exercise 12.16 in float (index 2 then 1, checked by running), Example 12.20 trace, Bresenham invariant proof, 91/63/28 counts, Example 12.27 stroke area 16.597 and error percentages.

## 11-collision-physics.md

### B-15  [3 cross-reference convention] [severity: typo] [confidence: high]
File: 11-collision-physics.md, lines ~262, ~385, ~990
Text: "(Chapter 3's dot product of a vector with itself)"; "(the `dt` of Chapter 9's fixed-step loop)"; "tested with Chapter 3's 2D cross product"
Problem: unlinked references to chapters of this book (book convention: every reference is a Markdown link).
Fix: "([Chapter 3](03-game-math.md#321-dot-and-cross-products)'s dot product ...)"; "(the `dt` of [Chapter 9](09-game-loop.md#921-the-accumulator-loop)'s fixed-step loop)"; "tested with [Chapter 3](03-game-math.md#321-dot-and-cross-products)'s 2D cross product".
Verified: unlinked-"Chapter N" scan (B-work); anchors exist (heading list).

### B-16  [2 numbers] [severity: imprecise] [confidence: high]
File: 11-collision-physics.md, §11.2.2 "The Stability Edge" (line ~637-638)
Text: "the integrator fails first, at two thirds of Nyquist."
Problem: (2/h)/(π/h) = 2/π = 0.637, i.e. about 64 %, nearer "under two thirds"; 120/188.5 = 0.637.
Fix: "the integrator fails first, at 2/π ≈ 64 % of Nyquist."
Verified: arithmetic.

### B-17  [1 C++ standard] [severity: imprecise] [confidence: medium]
File: 11-collision-physics.md, §11.1.1 (line ~86-87)
Text: "`AABB` is an *aggregate*, a class with no user-declared constructors, no private members and no virtual functions (C++20 [dcl.init.aggr])"
Problem: incomplete/inexact list (private member *functions* are allowed; the rule is about private or protected direct non-static data members; virtual/private/protected bases and inherited constructors are also excluded). Not wrong for AABB, but the same definition appears, worse, in 13-pathfinding-ai.md §13.1.1 (B-7, "no base classes"). Use one correct wording in both chapters.
Fix: "a class with no user-declared or inherited constructors, no private or protected direct non-static data members, no virtual functions and no virtual, private or protected base classes (C++20 [dcl.init.aggr])"
Verified: C++20 [dcl.init.aggr]/1.

### B-18  [6 language] [severity: typo] [confidence: high]
File: 11-collision-physics.md
- No typos found. Verified OK (no finding): Example 11.2 push distances, 11.6 one-step values, ball closed form y13 = 1.07 / step 14 = -0.30 / lead 0.69 / rebound 8.24, Exercise 11.8 (step 86, 1.4333 s), spectral radii, max|x| over 20 steps at hw = 2.1 (6.327e5, reproduced with numpy) and 1.9 (3.2021), shadow Hamiltonian A^T Q A = Q and Verlet's conserved form (checked numerically to 1e-16), RK4 |R(iy)|^2 expansion (by hand), 18/h^4, energy band 0.1/1.9, Exercise 11.14 band, SAT gap 0.2828 and raw-normal 0.8, slab-method times 0.6 / 0.5 / 2/3, fixed point v* = 0.3679 and 0.0613, eigenvalues -4 and -0.25, 4^60 ~ 1e36, Exercise 11.26 k = 4. Citations OK (Ericson 2005).

## 10-events-input.md

### B-19  [4 consistency / 3 callback] [severity: imprecise] [confidence: medium]
File: 15-mini-game.md, §15.2.3 "Unordered Containers" (line ~657-660), against 10-events-input.md §10.2.3 (line ~855-862)
Text (ch15): "With pointer keys it is not even reproducible between runs, because addresses change with address-space layout randomization, as [§10.2.3](...) showed."
Problem: §10.2.3 explicitly corrects THEORY.md's version of this claim: on libstdc++ the order depends on which keys collide, i.e. on address *differences*, "so a uniform shift of every object would change nothing"; orders change when objects come from mappings that move independently, when allocation history changes, or under a scrambling hash. Ch15 restates the uncorrected THEORY wording and attributes it to §10.2.3.
Fix (ch15): "With pointer keys it need not be reproducible between runs: the order depends on which addresses collide in the bucket array, and address-space layout randomization moves the heap and each mapping independently, as [§10.2.3](...) showed."
Verified: read both passages.

### B-20  [6 language] [severity: typo] [confidence: high]
File: 10-events-input.md
- line ~10: very long line joining two sentences ("...wants to hear about damage. Input works the same way at the edge of the engine: the") — source formatting only, renders fine; ignore if line length is not policed.
- line ~39: same (paragraph re-wrapped mid-line: "behaviour appears only in fragments that are never run. The platform is x86-64 Linux, GCC 13.3, libstdc++ and the Itanium C++").
- Verified OK (no finding): Example 10.4 allocation table against libstdc++'s rule (16 bytes and trivially copyable), Exercise 10.3, variant sizes 12 and 16, 2 x (12 + 5) = 34, 1 2 4 8 16 32 / 63, 4096 mod 13 = 1 for Example 10.13, Exercise 10.17's 6 allocations, Example 10.21 binding counts, Example 10.23 traces, Exercise 10.20 edges; Example 10.24's "same with every conforming library" holds because ch10.cpp uses raw `rng() % 8` and `rng() % kActions`, no distribution.

## 09-game-loop.md

### B-21  [1 library] [severity: imprecise] [confidence: high]
File: 09-game-loop.md, §9.3.2 "What Not to Interpolate" (line ~974-975)
Text: "reduce the difference to (−180°, 180°] with `std::remainder(b − a, 360)`"
Problem: `std::remainder` rounds the quotient to nearest with ties to even, so it returns values in the closed interval [−180, 180]: remainder(-180, 360) = -180 (quotient -0.5 rounds to 0). The half-open interval stated is not what the function gives.
Fix: "reduce the difference to [−180°, 180°] with `std::remainder(b − a, 360)` (both ends describe the same half turn)"
Verified: IEEE remainder definition (x − n·y, n = x/y rounded to nearest, ties to even): x = −180, y = 360 -> n = round_even(−0.5) = 0 -> −180.

### B-22  [6 language] [severity: typo] [confidence: high]
File: 09-game-loop.md
- line ~470-471: "The change, `alpha = accumulator/Δ` in [0, 1), says how far ..." — "The change" (meaning the coins in the change tray of the analogy) reads as a typo for "The chance"/"The phase"; suggest "The leftover, `alpha = accumulator/Δ` in [0, 1), says ...".
- Verified OK (no finding): Example 9.6 closed form (4.93150 / 5.01325 / 5.06094; 13 cm), 9.7 tunnelling, 9.8 alphas and 7.3 ms leftover, 9.10 step count 119793, Beatty increments for 6/5, 4/5, 5/12 and round(1.2x), 3003 steps / 16.683 s, judder aliases at 50 Hz and 144 Hz, stddev 0.4, Example 9.14 table, spiral fixed points, 0.625 slow motion, float spacings 2^-18 / 2^-12 / 2^-9 / 2^-7, per-binade rounding table (546/273/137/68 spacings), 93 000 frames, 1-year spacing 2 s, 292.3 years, Exercise 9.22 (2^19 s = 6.07 days, 1.875x).

## 08-ecs.md

### B-23  [3 callback] [severity: imprecise] [confidence: high]
File: 15-mini-game.md, §15.1.2 "Containers and Moves" (line ~242-244)
Text: "The pattern exists because erasing from a vector while a range-`for` walks it invalidates the loop's iterators, which is undefined behaviour ([§8.1.3](08-ecs.md#813-deferred-destruction))."
Problem: §8.1.3 states and illustrates the rule for *unordered* containers only (C++20 [unord.req]: erase invalidates only the erased element's iterator); it never discusses erasing from a `std::vector`, whose rule ([vector.modifiers]: iterators at or after the erase point) is different. The vector rule appears in Exercise 15.4's own answer; reallocation invalidation is in §8.3.1 "References Invalidated by Growth" and §10.3.2.
Fix: "... which is undefined behaviour (C++20 [vector.modifiers]; [§8.1.3](08-ecs.md#813-deferred-destruction) shows the same trap, and the deferred-destruction cure, for the ECS's hash maps)."
Verified: read §8.1.3 in full (only unordered_map discussed; grep for "vector" in lines 440-530 finds only the reap list and erase-remove on `alive_`).

### B-24  [4 consistency] [severity: imprecise] [confidence: medium]
File: 08-ecs.md §8.1.1 (line ~124-125), 11-collision-physics.md §11.1.1 (line ~86), 13-pathfinding-ai.md §13.1.1 (line ~86-88)
Text: three different short definitions of "aggregate" ("no user-declared constructors, no virtual functions, no private members"; "...no private members and no virtual functions"; "...no private members, no base classes and no virtual functions").
Problem: the three chapters define the same term three ways, one of them wrong (B-7). Use the one accurate wording everywhere (see B-7 / B-17).
Fix: as B-7.
Verified: grep of the three passages.

### B-25  [6 language] [severity: typo] [confidence: high]
File: 08-ecs.md
- line ~493: long merged line "table through its iterator and from the other tables by key. Collecting first separates the decision" (formatting only).
- line ~1162-1165: "Production engines do the same: Unity's DOTS has\n`EntityCommandBuffer`, ... Batching also helps performance, because the engine can sort" — odd early line break (formatting only).
- Verified OK (no finding): Example 8.3 positions/hp, Exercise 8.2 (16/16), residue counts 33334/33333/66666/66667, 133333 and 66667 query sizes, Σ = 9 500 500 and "950 times fewer", 750/333/250/83 join counts, 48 B x 100000 x 20 = 96 MB, capacity sequence 1 2 4 4 8 8 and 16, handle 0x01000005 = 16 777 221, 4096 generations = 16x, Example 8.21 ratios 5.40 / 2.75 (and the implied 625 last-row removals is consistent with the 1-or-4 rule), C++20 shift rule for 255 << 24.

## 07-memory-performance.md

### B-26  [2 numbers] [severity: error] [confidence: high]
File: 07-memory-performance.md, §7.3.3 "The Measurement" table (line ~1198) and "Why SoA Beats the Model" (line ~1247-1248)
Text: "| SoA | 24.1 ms | 24 B × 4·10⁷ | 39.9 GB/s |" ; "SoA reached 39.9 GB/s of traffic, AoS 34.4" ; "`2.67 × 39.9/34.4 ≈ 3.09`"
Problem: the table's own figures give 24 B × 4·10⁷ = 9.6·10⁸ B / 24.1 ms = 39.83 GB/s, i.e. 39.8, not 39.9. THEORY.md prints 39.9 because its program divides by the unrounded time; the brief lists "39.9 vs 39.8 GB/s" among Ch 7's corrections of THEORY.md, but the chapter still carries THEORY's 39.9 with no note. (AoS: 2.56·10⁹ B / 74.5 ms = 34.36 → 34.4 is consistent.) The 3.09 product is unaffected (2.667 × 39.83/34.36 = 3.09).
Fix: change both "39.9 GB/s" to "39.8 GB/s" and the product to "`2.67 × 39.8/34.4 ≈ 3.09`" (or add "THEORY.md prints 39.9, from the unrounded time; 24.1 ms gives 39.8").
Verified: arithmetic; THEORY.md line 659 prints "SoA 24.1 ms (39.9 GB/s)".

### B-27  [3 cross-reference convention] [severity: typo] [confidence: high]
File: 07-memory-performance.md, §7.4 intro (line ~1306) and "The Frame Budget" (line ~1316)
Text: "how the standard library supports the allocation patterns of §7.2." ; "makes the numbers of §7.1 concrete."
Problem: bare unlinked "§7.2" / "§7.1" referring to this book (convention: always a Markdown link).
Fix: "[§7.2](07-memory-performance.md#72-custom-allocators)" ; "[§7.1](07-memory-performance.md#71-the-memory-hierarchy)".
Verified: link-convention script (B-work/links.py) flags exactly these two.

### B-28  [1 C++ standard] [severity: imprecise] [confidence: medium]
File: 07-memory-performance.md, §7.2.2 "Object Lifetime in Raw Storage" (line ~714-724)
Text: "*Implicit-lifetime types* (C++20 [basic.types]) include scalars, arrays, and classes like `Vec2` with a trivial destructor and a trivial constructor." ... "A type with a non-trivial constructor or destructor, such as one holding a `std::string`, gets no implicit creation."
Problem: C++20 [class.prop]/9: an implicit-lifetime class is an aggregate, or a class with at least one trivial eligible constructor (a trivial copy or move constructor suffices) and a trivial, non-deleted destructor. A non-trivial *default* constructor does not by itself exclude a type (e.g. a class with a user-provided default constructor but trivial copy constructor and trivial destructor is implicit-lifetime); the decisive condition for the `std::string` example is the non-trivial destructor. The sentence as written teaches a wrong rule.
Fix: "... include scalars, arrays, aggregates such as `Vec2`, and classes with at least one trivial constructor and a trivial destructor (C++20 [basic.types], [class.prop])." and "A type with a non-trivial destructor, such as one holding a `std::string`, gets no implicit creation."
Verified: C++20 [class.prop]/9 and [basic.types]/9 wording.

### B-29  [6 language] [severity: typo] [confidence: low]
File: 07-memory-performance.md
- Further reading: Hennessy & Patterson, *Computer Architecture: A Quantitative Approach*, 6th ed., "2017" — the 6th edition appeared in late 2017 with a 2019 copyright date; either year is seen, flag only if the bibliography standardizes on copyright years (as the brief does for Ericson). Confidence low.
- Verified OK (no finding): Example 7.1/7.2 counts, Sattolo tour and H_n ≈ 11.7, latency table cycles (3.8/12/74/273) and ratio 72, TLB reach 256 KiB / 6 MiB / 64 MiB, Little's law 1183 B and 0.5 GB/s (18x), roofline 67.2 GFLOP/s, ridge 7.38, 44x and 118x, Exercise 7.8 59x, Example 7.9 11 allocations / 16376 B, 21 allocations for 10^6, 384 B, rounding table incl. align 6 -> 2, char/double packing 32 B, Exercise 7.11 160/70, 23-char string, ParticleAoS layout 29/32, Exercise 7.17 24/16, 0.99 x 20/60 = 0.33, 3125 words, 2.67 / 3.09 / 5.33, frame-budget miss counts, 85 particles, 8188 B. Offset-vs-address correction, vectorization qualifier, "three times faster" all present and consistent.

## 06-move-semantics.md

### B-30  [3 cross-reference convention] [severity: typo] [confidence: high]
File: 06-move-semantics.md, §6.2.2 after Example 6.12 (line ~753); also 15-mini-game.md Exercise 15.6 answer (line ~468)
Text: "Only `Plain` moves; Chapter 2's `PixelBuffer`, which follows the rule of three, likewise copies"; (ch15) "by the fixed `dt` of Chapter 9's accumulator"
Problem: unlinked chapter references (convention: always a Markdown link).
Fix: "[Chapter 2](02-classes-raii.md#241-ownership-and-copying)'s `PixelBuffer`"; "of [Chapter 9](09-game-loop.md#921-the-accumulator-loop)'s accumulator".
Verified: unlinked-"Chapter N" scan; PixelBuffer anchor to be confirmed when reading ch02 (see ch02 notes).

### B-31  [3 callback] [severity: imprecise] [confidence: medium]
File: 14-concurrency.md, §14.2.2 "Submitting Jobs and the Worker Loop" (line ~673-677)
Text: "It cannot anyway: `std::mutex` is neither copyable nor movable, so the compiler would delete both operations ([§6.2.2](...)), and the explicit `= delete` lines document the intent."
Problem: by §6.2.2's own table, `ThreadPool`'s move operations are *not declared at all*, because the class has a user-declared destructor (and user-declared, deleted copy operations); the mutex is not what removes them. Only the implicit copy operations would be "defined as deleted" because of the mutex member. As written, the callback attributes to §6.2.2 a rule it does not state and skips the rule it does state.
Fix: "It cannot anyway: the user-declared destructor (and the deleted copy operations) mean no move operations are declared ([§6.2.2](...)), and even the implicit copies would be deleted because `std::mutex` is neither copyable nor movable; the explicit `= delete` lines document the intent."
Verified: main.cpp ThreadPool (has ~ThreadPool and `= delete` copies); §6.2.2 table re-read.

### B-32  [6 language] [severity: typo] [confidence: high]
File: 06-move-semantics.md
- line ~9: very long source line (paragraph re-wrapped mid-line), formatting only.
- Verified OK (no finding): Example 6.3 categories (incl. make_vec().x xvalue, std::move(s).size() prvalue), [over.ics.rank] 3.2.3, [class.copy.ctor]/8 and [class.copy.assign]/4 suppression table, -Wdeprecated-copy vs -Wdeprecated-copy-dtor, Example 6.15 relocations 15 and Exercise 6.12 = 31, guaranteed elision cited as C++20 [dcl.init] 17.6.1 (correct clause per brief), [class.copy.elision] p1.1 and p3, Exercise 6.15/6.16, Example 6.23 sizes, GCC 13 gives no warning for a discarded `unique_ptr::release()` (checked: compiled with -Wall -Wextra, silent), libstdc++'s `std::move` is `_GLIBCXX_NODISCARD` (bits/move.h).

## 05-polymorphism.md

### B-33  [6 language / clarity] [severity: typo] [confidence: medium]
File: 05-polymorphism.md
- §5.2.1 (line ~667-669): "`Plain` is one float. `Circle` is 8 bytes of vptr, `scale` at 8, `r` at 12: 16 bytes ... One `virtual` keyword quadrupled the object." `Circle` also has a second float `r`, so Plain (4) vs Circle (16) is not a like-for-like comparison; the like-for-like pair is Plain vs `Shape` (vptr + `scale` + 4 padding = 16). Suggest "`Shape` itself is 16 bytes against `Plain`'s 4: one `virtual` keyword quadrupled the object."
- No C++/ABI/number errors found. Verified OK: vtable layout and thunk names (`_ZThn16_` = adjustment −16), Beacon offsets 0/8/16/24 and Beacon2 0/8/16/20 (sizeof 24 via tail-padding reuse), PTMF ptr values 17/25/33, float bit patterns (−2.0f = 0xC0000000 = −1073741824, 8.0f = 1090519040, 9.0f = 1091567616, π_f = 1078530011), Example 5.21 (4.41 ns / 0.4993 = 8.8 ns = 18.5 cycles; consistent with ch12's "about 9 ns" and THEORY's "roughly 18 cycles"), Exercise 5.21 expectation n/2 and 1.96 sigma, 10^6 x (π_f + 1) = 4141592.74, variant sizes 8/16/12, 14π = 43.9823, 4π = 12.5664, ratios 3.78 and 8.2. GCC 13 `-Wall` does include `-Woverloaded-virtual` (new in GCC 13).

## 04-templates-stl.md

### B-34  [1 C++ standard: stable name] [severity: error] [confidence: high]
File: 04-templates-stl.md, §4.3.2 "Searching and Removing" (line ~1034-1035)
Text: "C++20 wraps the idiom as `std::erase` and `std::erase_if` (C++20 [vector.erase])."
Problem: there is no stable name [vector.erase]; the C++20 subclause for `std::erase`/`std::erase_if` on vectors is [vector.erasure] (as 15-mini-game.md §15.1.2 correctly cites: "`std::erase_if` (C++20 [vector.erasure])"). Cross-chapter inconsistency too.
Fix: "(C++20 [vector.erasure])".
Verified: C++20 (N4861) 22.3.11.6 "Erasure" [vector.erasure]; sibling names [deque.erasure], [list.erasure], [unord.map.erasure] (the latter cited correctly in §8.1.3).

### B-35  [1 C++ / worked example] [severity: error] [confidence: high]
File: 04-templates-stl.md, Exercise 4.6 answer (line ~368-371)
Text: "It cannot: each template accepts argument lists the other rejects (`(2.5, 0, 1)` against `(2.5, 1.5, 0.5)`), so neither is more specialized"
Problem: the second illustration is wrong: the new template `T my_clamp(T, int, int)` does accept `(2.5, 1.5, 0.5)` (T = double from the first argument; 1.5 and 0.5 convert implicitly to `int`), so it is not an argument list that template rejects. (The conclusion, ambiguity, is right; partial ordering is decided by deduction against synthesized unique types, not by which call argument lists are accepted.) A correct witness that the new template rejects and the original accepts is three `std::string`s (no conversion `std::string` -> `int`).
Fix: "each template accepts argument lists the other rejects (`(2.5, 0, 1)` against three `std::string`s), so neither is more specialized" — or state the real rule: "deducing each from the other's synthesized parameter types fails both ways (C++20 [temp.func.order]), so neither is more specialized".
Verified: B-work/po.cpp: `template <typename T> T c2(T v, int lo, int hi)` called as `c2(2.5, 1.5, 0.5)` compiles with GCC 13.3 -std=c++20 -Wall.

### B-36  [6 terminology] [severity: imprecise] [confidence: medium]
File: 04-templates-stl.md, Example 4.15 prose (line ~871-876) and Exercise 4.14 (line ~922)
Text: "11 reallocations for 1000 push_backs" (output) / "which is 11 reallocations"; "Capacities 1, 2, 4, …, 128: 8 reallocations"
Problem: the first of the 11 (8) allocations is the initial allocation of an empty vector; only 10 (7) are re-allocations that move elements (hence "1 + 2 + … + 512 = 1023 moved"). Chapter 7 Example 7.9 calls the same 11 events "allocations", and §6.2.3 counts "four reallocations" for capacities 1 2 4 8 16. The quoted output line cannot change without the program, but the prose can.
Fix: prose: "The capacities double from 1 to 1024, which is 11 allocations, 10 of them reallocations that move elements, and the moved elements sum to ..."; Exercise 4.14: "8 allocations (7 reallocations), final capacity 128."
Verified: compared with 07 Example 7.9 and 06 Example 6.15 wording; 1+...+512 = 1023 needs exactly 10 moving reallocations.

### B-37  [3 citation convention] [severity: typo] [confidence: high]
File: 04-templates-stl.md, §4.3.3 (line ~1135-1136)
Text: "the pattern of the C book's `void *` callbacks (§12.4.2) packaged safely"
Problem: the bare "(§12.4.2)" reads as this book's §12.4.2 (Ties, Seams and Aliasing); the convention for the sister book is "the C book, §12.4.2".
Fix: "the pattern of the `void *` callbacks of the C book, §12.4.2, packaged safely".
Verified: link-convention scan flags it as a bare §.

### B-38  [6 language] [severity: typo] [confidence: high]
File: 04-templates-stl.md
- No other typos found. Verified OK: macro call counts 3/1/2 and Exercise 4.1 (7, i = 8), mangled name `_Z8my_clampIiET_S0_S0_S0_` and "nm lists exactly two" (checked: `nm` on main.cpp -O0 shows `_Z8my_clampIfET_S0_S0_S0_` and `_Z8my_clampIiET_S0_S0_S0_`), deduction table, Example 4.10 allocation counts, 208 = 2(6·9 + 10·5), Exercise 4.9 (16; (1,2)), FixedGrid sizes 18/240, Exercise 4.18 = 8, lambda sizes, std::function 32 B / 16-byte buffer, VectorSpace<int/float> false, quaternion lerp norm 1/√2.

## 03-game-math.md

### B-39  [6 language] [severity: typo] [confidence: high]
File: 03-game-math.md
- line ~1049: one very long source line ("`E(yaw, pitch, roll) = R_z(yaw)·R_y(pitch)·R_x(roll)`. Each angle has a meaning, but at pitch 90° the yaw and roll") — formatting only.
- No errors found. Verified OK: Euler row 0 of E(a, 90°, b) = (0, sin(b−a), cos(b−a)) (by hand), SU(2) matrix and det, Pauli products, Example 3.26 numbers, nlerp step range 0.2030..0.2866 and ratio 1.41 (python), Exercise 3.25 speeds 4 tan(Ω/2) = 2.8859, 2 sin Ω = 1.8980, ratio 1.52, Example 3.29 ratios 280 / 0.28, 4.6 h, 3.4 %, Exercise 3.23 (167, ~600), Exercise 3.14 (18000 vs 6054, N > 4, 12 products), Example 3.19 (−3t = (−15, 0)), Exercise 3.12 normal (0.5, −1), Exercise 3.10 (1.748e-7), float π and cos(π_f/2) = −4.37e-8, lerp counterexample 1e-8, clampf NaN semantics per [alg.min.max], Exercise 3.5 C++17 sequencing (3, 6).

## 02-classes-raii.md

### B-40  [6 language / precision] [severity: typo] [confidence: medium]
File: 02-classes-raii.md
- Exercise 2.13 answer (line ~987-989): "the log is still `+tex +snd +shd -shd -snd -tex`, as Example 2.17 shows for the same reordering" — Example 2.17's list is `shd, snd, tex`, the exercise's is `shd, tex, snd`; not "the same" reordering. Suggest "as Example 2.17 shows for a similar reordering".
- line ~1015: long merged source line (formatting only).
- No C++ errors found. Verified OK: sizes 40/40/32 and TextureHandle 40 (32 + 4 + 4 padding), mangled names and D1/D2 explanation, Example 2.7 counts (0/1/0 vs 1/1/1), Example 2.9 table, Exercise 2.4 (150, −100), partial-construction rule [except.ctor], destruction orders (Examples 2.11/2.12/2.16–2.18, Exercises 2.8, 2.10, 2.11, 2.14), GPU frames-in-flight hazards (2 for N = 2; frame 6 and 3 hazards for N = 3), Renderer member order. §2.4.1 does cover both the rule of three and the rule of zero, so the callbacks to it from ch04 (rule of zero), ch06 (rule of three) and ch10 (rule of three) are accurate.

## 01-from-c-to-cpp.md

### B-41  [1 tools claim] [severity: error] [confidence: high]
File: 01-from-c-to-cpp.md, §1.1.1 "Valid C That C++ Rejects" (line ~68-69) and Exercise 1.2 (line ~185-187)
Text: "The following C11 program compiles warning-free with `gcc -std=c11 -Wall -Wextra -pedantic`:"
Problem: it does not: `tag`, `name`, `new` and `class` are never used, and `-Wall` reports four `-Wunused-variable` warnings. (The C++ diagnostics quoted afterwards are reproduced exactly.) Exercise 1.2 then asks for a version that compiles "as both C11 and C++20 without warnings"; the model answer keeps the four unused variables, so it is not warning-free under the same flags either.
Fix: "The following C11 program compiles with `gcc -std=c11 -Wall -Wextra -pedantic` with no diagnostics other than unused-variable warnings:" — or keep the claim and add `(void)tag; (void)name; (void)new; (void)class;` before `free(hp);` (C++ still rejects the same lines). In Exercise 1.2 say "without errors" or add the same `(void)` uses.
Verified: B-work/c11.c with GCC 13.3: `gcc -std=c11 -Wall -Wextra -pedantic` -> 4 warnings "unused variable 'class' / 'new' / 'name' / 'tag'"; as C++ (`g++ -std=c++20`) the 3 errors + 1 warning quoted in the book appear verbatim.

### B-42  [6 language] [severity: typo] [confidence: high]
File: 01-from-c-to-cpp.md
- line ~1129: long merged line in Exercise 1.15's answer (formatting only); line ~729 likewise.
- Verified OK (no finding): overload-ranking table and Examples 1.13–1.15, Exercise 1.11/1.13 predictions, Exercise 1.12 (libstdc++ 13 throws logic_error for a null `const char*`; C++23 P2166 deleted nullptr_t ctor), mangled names (`_ZL8describei`, `_Z11course_mainiPPc`, spawn_enemy symbol), sizes (HoldsRef 8, CharThenRef 16, Exercise 1.7 24/16), macro results 5/9 and 7/6, Exercise 1.18 (9 vs 25), tiles 25 x 19 and 920, capacities 1 2 4 4 8 8 8 8 16 and 127 moves, 14 x 2 = 28 characters.

## 00-introduction.md

### B-43  [4 consistency with Ch 14] [severity: imprecise] [confidence: high]
File: 00-introduction.md, roadmap paragraph for Chapter 14 (line ~274-276)
Text: "Memory bandwidth bounds the speedup: a parallel sum reached 1.76× on 4 threads in one run"
Problem: Chapter 14 explicitly retracts this as a measured fact (§14.3.1 "The Bandwidth Ceiling", line ~1080-1091): one thread moved only 4.2 GB/s, below the 9.1 GB/s streaming rate, so it was not bandwidth-bound; four threads reached 7.4 GB/s; "the numbers show sublinear scaling caused by resources the threads share ... but they do not isolate a bandwidth ceiling"; the bandwidth explanation is "the likeliest explanation, not a measured fact". The Introduction restates THEORY.md's uncorrected claim.
Fix: "Speedup is limited by shared resources, not serial code: a parallel sum reached 1.76× on 4 threads in one run, which no single Amdahl serial fraction explains."
Verified: re-read 14-concurrency.md §14.3.1 (Examples 14.17-14.18 and following prose).

### B-44  [4 consistency: dependency table] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Dependencies between chapters" table (line ~294-310)
Problem: several rows contradict the chapters' own openings (and their bodies):
- Row 10 "Uses 2, 4, 6, (5)": 10-events-input.md line ~29-34 says it builds on Chapters 2, 4, 5, 6, "the ECS (Chapter 8) and above all the fixed-step loop of Chapter 9" (§10.4.2 is built on §9.2.1). Add 9 (not light) and (8); add 10 to row 9's "Used by" and (10) to row 8's.
- Row 15 "Uses 6, 9, 10, 12, (4), (11), (14)": §15.4.3 builds `EngineGame` on Chapter 8's `World`/`movement_system` and §7.2.2's `ArenaAllocator`; §15.2.3 discusses Chapter 8's maps. Add 8 and (7); row 8's "Used by" then cannot be "(none)", and row 7's "Used by 8, 14" gains (15).
- Row 7 "Uses 2, 4, (3)": 07-memory-performance.md line ~31-33 says it builds "on the RAII handles and move semantics of Chapter 2 and Chapter 6". Add (6) to row 7 and (7) to row 6's "Used by".
- Row 9 "Uses 3, (1)": 09-game-loop.md line ~25-26 "uses `lerp` from §3.2.2 and the templates of Chapter 4" (FixedLoop<Clock>, BasicClock<C>). Add (4).
- Row 13 "Uses 3, 4": 13-pathfinding-ai.md line ~34-35 "the fixed time step of Chapter 9 sets the rhythm in which AI runs" (§13.4.3). Add (9).
Fix: update the rows as listed.
Verified: compared each row with the opening paragraph of each chapter and the sections cited.

### B-45  [4 consistency: units] [severity: typo] [confidence: high]
File: 00-introduction.md, roadmap Chapter 7 (line ~217-218)
Text: "from 1.8 ns per load at 16 KB to 129.8 ns at 64 MB"
Problem: Chapter 7 measures 16 KiB and 64 MiB working sets, and the Introduction's own Conventions (line ~502) fix "1 KiB = 1024 bytes and 1 MiB = 1024 KiB".
Fix: "at 16 KiB to 129.8 ns at 64 MiB".
Verified: 07 §7.1.2 latency table ("16 KiB ... 64 MiB").

### B-46  [4 consistency] [severity: imprecise] [confidence: medium]
File: 10-events-input.md, Example 10.24 prose (line ~1470-1473)
Text: "including the FNV-1a checksum of the final state, the same state hash that [§9.4.3](...) used to compare replays."
Problem: ch10.cpp's `checksum()` is 32-bit FNV-1a (basis 2166136261, output "ead94828"); §9.4.3 uses 64-bit FNV-1a (basis 14695981039346656037, 16-hex-digit hashes). Same algorithm family, not the same hash.
Fix: "including a 32-bit FNV-1a checksum of the final state, the hash family that [§9.4.3](...) used (there in its 64-bit form) to compare replays."
Verified: grep of ch09.cpp (line 168: 64-bit basis) and ch10.cpp (line 507: `2166136261u // FNV-1a over the four fields`); both use correct published bases (so the THEORY.md basis error flagged in Ch 15 does not recur in Ch 9/10).

### B-47  [6 language] [severity: typo] [confidence: high]
File: 00-introduction.md
- No other typos. Every roadmap figure checked against its chapter: 1 (describe(2.5), sizeof 8), 2 (+tex +snd -snd -tex), 3 ((100,51), (0,1), q = ∓1, 0.2030..0.2866), 5 (16 bytes, offset 16, 7.32 vs 2.91 ns, ~18 cycles vs ch05's 18.5), 6 (0/0, 1 copy, 34.06 ms per THEORY.md vs ch06's rounded "34 ms", 0.04 µs, 3 owners), 7 (9.1 GB/s, ~18 lines, 64/24, 2.67x, 3.09x), 8 (200,000 / 4 / 8.0x / 50,000), 9 (3 steps / none, 10 and 20 Hz, 2.793 s, 1.82e-8 s), 10 (2 hits, 12 damage, 1 per frame), 11 (2.10e4, 5.26e-2, 2e-14, 120 rad/s, 3000, ≤ 5), 12 (43 / 11, 625 / 224), 13 (6924 / 2505 / 190 / 343 / 220, 47 -> 3), 14 (80,000, 1.76x, 3.3x), 15 (4123659995, 52321624.0, 52345312.0, frame 6). All match except B-43 (interpretation) and B-45 (units).
- Ericson cited only once in the whole book (ch11, 2005: correct per brief). No "about 2×" SoA claim remains anywhere; Ch 7, Ch 8 and the Introduction consistently use 2.67x predicted / 3.09x measured. "Sturmian"/"beat" corrections appear only in Ch 9 (correctly). Guaranteed elision is cited as C++20 [dcl.init] (Ch 6 §6.3.1, Intro).

