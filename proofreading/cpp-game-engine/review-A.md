# Review by proofreader A (of B.md and C.md)

Verdict counts (findings of B and C, excluding "no findings" entries B-4, B-18, B-38, B-47):
CONFIRM 63 · AMEND 3 (B-22, C-2, C-14) · REJECT 6 (formatting-only bullets B-14a, B-20, B-25, B-32, B-39, B-42a: no rendered effect).
Re-checks were done in A-work/ (pq.cpp, nvd.cpp, po.cpp/po2.cpp, greps of ch09/ch10/ch14.cpp and of the C book's headings).

## B.md

- B-1: CONFIRM (= C-10). Contradicts the chapter's own Exercise 15.5 and [lib.types.movedfrom]. Use C-10's fix wording. Missed by A.
- B-2: CONFIRM. The score line is 15 characters on a 24-wide field. Missed by A.
- B-3: CONFIRM. 52364164 − 52364156 = 8, which is two spacings. Missed by A.
- B-4: no verdict needed.
- B-5: CONFIRM. The mutex word is truly shared; §14.3.2 defines false sharing as sharing no data. Missed by A.
- B-6: CONFIRM, both bullets. ch14.cpp:705–706 builds `StealDeque one; one.push(7);`. I saw the unexplained `answer` but did not file it.
- B-7: CONFIRM (merge with B-17, B-24). C++20 [dcl.init.aggr]/1 allows public non-virtual bases since C++17. Missed by A.
- B-8: CONFIRM. Re-checked: A-work/pq.cpp (one-entry priority_queue, `const auto& [f,x,y] = open.top(); open.pop();` then read), built with -fsanitize=address,undefined on GCC 13.3, prints "7 1 1 0", exit 0, no report. Missed by A.
- B-9: CONFIRM. The pictured route is right 2, down 3, right 3, up 3, right 2; the prose gives Example 13.3's order. Minor.
- B-10: CONFIRM. `Grid::at` is unchecked `y*w + x`, so (10, 0) on a 10×3 grid is index 10, which wraps inside the buffer: no UB and no ASan report. Missed by A.
- B-11: CONFIRM (= C-7). Re-checked: A-work/nvd.cpp under the ASan build gives "new-delete-type-mismatch". Missed by A.
- B-12: CONFIRM (= C-9). `using std::swap; swap(front_, back_)` on a `Grid` with no swap of its own does a move-construct and two move-assigns. The cited guarantee covers container swap() only. Take C-9's fix.
- B-13: CONFIRM (= A-12 = C-8).
- B-14: The first bullet (double blank line) is a REJECT: it has no rendered effect. The verification list is noted.
- B-15: CONFIRM (= A-10; C-26 part).
- B-16: CONFIRM (= A-11 = C-5).
- B-17: CONFIRM (merge with B-7, B-24): one wording in Ch 8, 11 and 13.
- B-18: no verdict needed.
- B-19: CONFIRM. §10.2.3 corrects the "ASLR alone" explanation, and Ch 15 restates the uncorrected one. Missed by A.
- B-20: REJECT. Long source lines reflow in Markdown, so nothing is visible.
- B-21: CONFIRM (= C-3). IEEE remainder rounds ties to even, so remainder(−180, 360) = −180 and the range is closed. Missed by A: I checked the 350°→10° example but not the interval endpoints.
- B-22: AMEND. "The change" is deliberate: it refers to the coin tray in the analogy. But alpha is the change *as a fraction of a token*, not the change itself. Better: "The change as a fraction of one token, `alpha = accumulator/Δ` in [0, 1), says how far …".
- B-23: CONFIRM. §8.1.3 covers only unordered containers; the vector rule is [vector.modifiers]. Missed by A.
- B-24: CONFIRM (merge with B-7, B-17).
- B-25: REJECT (formatting only).
- B-26: CONFIRM (= A-6 = C-22).
- B-27: CONFIRM (= A-7 = C-23).
- B-28: CONFIRM (= C-24). C-24's fix wording is better. In my own pass I read the sentence as "at least one trivial constructor" and let it pass; the point about the non-trivial default constructor is right.
- B-29: CONFIRM at low confidence. I believe the 6th edition (Dec 2017) carries ©2019, the same situation as Ericson (released 2004, ©2005). If the editor adopts copyright years as the brief does for Ericson, use 2019 in Ch 7 and THEORY.md; otherwise leave it.
- B-30: CONFIRM (= A-5 + A-13; = C-21 + part of C-26).
- B-31: CONFIRM. ThreadPool has a user-declared destructor and deleted copy operations, so §6.2.2's own table says the moves are not declared; the mutex is not the reason. Missed by A.
- B-32: REJECT (formatting only).
- B-33: CONFIRM (= C-20). Use C-20's fuller fix. Missed by A.
- B-34: CONFIRM (= C-16). The C++20 stable name is [vector.erasure], and Ch 15 already cites it so. Missed by A.
- B-35: CONFIRM. Re-checked: A-work/po.cpp shows `c2(2.5, 1.5, 0.5)` compiles with `T c2(T, int, int)`; po2.cpp shows three `std::string`s are rejected by c2 and accepted by `T c1(T,T,T)`. That makes B's witness the correct one. I verified the ambiguity but missed that the illustration was wrong.
- B-36: CONFIRM (= C-19). I noticed the wording but judged it acceptable; agreed that it is inconsistent with Ch 1.
- B-37: CONFIRM (= C-17). My bare-§ scan skipped matches with "C book" nearby, and this one slipped through.
- B-38: no verdict needed.
- B-39: REJECT (formatting only).
- B-40: CONFIRM. The list orders are `shd, snd, tex` versus `shd, tex, snd`. Missed by A.
- B-41: CONFIRM (= A-2 = C-15). B's extension to Exercise 1.2 is right and should be applied too; I add it to A-2.
- B-42: REJECT (formatting only).
- B-43: CONFIRM (= C-11). Use C-11's fix ("Shared resources, most likely memory bandwidth, limit …"). Missed by A.
- B-44: CONFIRM (= C-12, superset of A-15). Merge with C-12 and add B's extra rows: row 7 Uses (6); row 9 Uses (4); row 13 Uses (9). I checked each against the chapter openings: Ch 7 lines 31–33, Ch 9 lines 25–26, Ch 13 lines 34–35.
- B-45: CONFIRM (= A-16 first bullet = C-29 first bullet).
- B-46: CONFIRM. ch10.cpp:507 uses the 32-bit basis 2166136261; ch09.cpp:168 uses the 64-bit basis. Missed by A.
- B-47: no verdict needed.

## C.md

- C-1: CONFIRM. I computed the same maximum of 7 but judged "between 3 and 8" true-but-loose and did not file it. C's framing (range versus check bound) is right.
- C-2: AMEND. The rehash-to-stay-under rule is [unord.req]; only "1.0 by default" comes from [unord.map.cnstr] ("max_load_factor() returns 1.0"). Use the same form as C-18 in Ch 8: "(C++20 [unord.req]; the default 1.0 is in [unord.map.cnstr])". Medium confidence; from memory of N4861.
- C-3: CONFIRM (= B-21).
- C-4: CONFIRM. A growth factor of c/Δ = 1.2 is 20 % interest per frame; "above 100 %" would mean doubling. Missed by A.
- C-5: CONFIRM (= A-11 = B-16).
- C-6: CONFIRM. With (8, −4) the box still approaches in x; the miss comes from the y slab, t ∈ [−2.25, −0.25]. Re-derived by hand. Missed by A.
- C-7: CONFIRM (= B-11).
- C-8: CONFIRM (= A-12 = B-13).
- C-9: CONFIRM (= B-12). Use C's fix.
- C-10: CONFIRM (= B-1). Use this fix.
- C-11: CONFIRM (= B-43).
- C-12: CONFIRM (= B-44, ⊇ A-15). Apply C-12's rows plus B-44's three extra light dependences. My A-15 is subsumed.
- C-13: CONFIRM. The C book's headings are §5.4.2 "Dispatch Tables and Type Safety" and §12.5.1 "Vtables in C" (grepped). Ch 10's other citation of §5.4.2, for context-pointer callbacks (line 105), is fine. Missed by A.
- C-14: AMEND. The C book's last chapter is titled "Advanced Topics: Variadics, Macros, Generic Code and Interfaces", so "its last chapter, on interfaces" is partial rather than wrong. C's fix is fine; also link Chapter 5 as C proposes. Typo-level.
- C-15: CONFIRM (= A-2 = B-41). Severity: I would keep "error", since the claim is false as stated.
- C-16: CONFIRM (= B-34).
- C-17: CONFIRM (= B-37).
- C-18: CONFIRM. Apply together with the amended C-2.
- C-19: CONFIRM (= B-36).
- C-20: CONFIRM (= B-33).
- C-21: CONFIRM (= A-5 = B-30 part).
- C-22: CONFIRM (= A-6 = B-26).
- C-23: CONFIRM (= A-7 = B-27).
- C-24: CONFIRM (= B-28). This is the preferred wording.
- C-25: CONFIRM. §5.4.1's closed set is shapes (CircleV/SquareV, "Bytes per shape"), and Enemy is the open hierarchy. I re-read both callbacks: Ch 10 line ~396 and Ch 11 line ~1106. Missed by A, and it is the most serious callback error found.
- C-26: CONFIRM (= A-10 + A-13).
- C-27: CONFIRM at low confidence. §4.3.3 never says "policy". I noticed this and judged it acceptable; C's fix is harmless.
- C-28: CONFIRM (= A-14). This is a site-generator matter per the instructions, so no book edit. My in-memory `assemble` run shows entry 3 "(2004)" and entry 63 "2005", plus about 22 other THEORY-style duplicates.
- C-29:
  - First bullet: CONFIRM (= A-16, = B-45).
  - Second bullet: CONFIRM. It is the same sentence as my A-3, so merge them. A-3's fix should read "(C11 §6.7.2.1p8)".
  - Third bullet: = C-17.

## My own findings after review

- WITHDRAW: none. Nobody contradicted any A finding.
- A-2: extend the fix to Exercise 1.2 as B-41 suggests (or say "without errors" there).
- A-3: change the citation in the fix to "C11 §6.7.2.1p8" (C-29b).
- A-15: superseded by C-12 + B-44. Apply their combined rows instead of mine.
- A-1 (LSan reports only unreachable blocks), A-4 (struct/class also differ in default *base* access), A-8, A-9 ([func.bind.front], not [func.bind.partial], for C++20) and the second bullet of A-16 (unlinked chapter lists in the Introduction's reading paths) were found by A only. They stand.

Missed by A and found by others: B-1/C-10, B-2, B-3, B-5, B-6, B-7/B-17/B-24, B-8, B-9, B-10, B-11/C-7, B-12/C-9, B-19, B-21/C-3, B-22, B-23, B-28/C-24, B-29, B-31, B-33/C-20, B-34/C-16, B-35, B-36/C-19, B-37/C-17, B-40, B-43/C-11, B-44/C-12 (beyond A-15), B-46, C-1, C-2/C-18, C-4, C-6, C-13, C-14, C-25, C-27, C-29b.
