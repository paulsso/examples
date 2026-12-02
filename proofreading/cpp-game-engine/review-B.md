# Review by proofreader B (of A.md and C.md)

Re-checks were done in B-work/. es.c is the C11 empty-struct test. The C book's headings are in /home/user/examples/c-programming/book. ch08.cpp's `column_writes_` sites were read, as was the libstdc++ 13 `<functional>` header.

## A's findings

- A-1: CONFIRM. LeakSanitizer reports only blocks that are unreachable at exit; memory still reachable from globals or the stack is not reported. The fix wording is right. I missed this.
- A-2: CONFIRM (= B-41 = C-15). Same 4 `-Wunused-variable` warnings reproduced (B-work/c11.c). Apply one fix. B-41 adds a note that Exercise 1.2's answer ("without warnings") has the same problem.
- A-3: CONFIRM. Checked: `gcc -std=c11 -pedantic` gives "warning: struct has no members", and with `-pedantic-errors` it is an error (rc 1; B-work/es.c). C11 6.7.2.1p1's grammar needs a non-empty member list; p8's undefined behaviour is for a list with no *named* members. Combine with C-29's second bullet: write "C11 §6.7.2.1p8" in the fixed sentence. I missed this.
- A-4: CONFIRM. The default base-class access also differs (C++20 [class.access.base]/2). I missed this.
- A-5: CONFIRM (= B-30 = C-21). Use the [§2.4.1] link text proposed by C-21; it is the more precise target.
- A-6: CONFIRM (= B-26 = C-22). A rates it "imprecise, medium"; I would keep "error, high": the table contradicts its own columns, and the brief named this as an open item.
- A-7: CONFIRM (= B-27 = C-23).
- A-8: CONFIRM. The clause "and the trip count, 4 000 000, a known multiple of 4" has no verb. I missed this.
- A-9: CONFIRM, medium confidence (not checkable offline). From memory, C++20 (N4861 20.14.14) has [func.bind.front]; [func.bind.partial] appeared in C++23 when `bind_back` was added (P2387). libstdc++ 13's header comments cite no stable name, and the only feature macro is `__cpp_lib_bind_front 201907L`, a C++20 feature. I missed this.
- A-10: CONFIRM (= B-15 = C-26, first three items).
- A-11: CONFIRM (= B-16 = C-5).
- A-12: CONFIRM (= B-13 = C-8).
- A-13: CONFIRM (= B-30, second part = C-26, fourth item).
- A-14: CONFIRM (= C-28). This is a site-generator matter, so I propose no book edit. The book text cites Ericson only once, as 2005 (B-47).
- A-15: CONFIRM (= B-44 = C-12). B-44 and C-12 add rows 10, 9, 7 and 13, so merge into the union. Rows to change: 10 Uses gains 9 and (8); 9 Used by gains 10 and (13); 8 Used by becomes "15, (10), (13), (14)"; 7 Uses gains (6) and Used by gains (15); 15 Uses gains 8 and (7); 13 Uses gains (9); 9 Uses gains (4); 6 Used by gains (7).
- A-16: first bullet CONFIRM (= B-45 = C-29, first bullet). Second bullet (chapter lists in "Some reading paths" are not linked): CONFIRM as an editorial decision. Either link them or exempt lists. I did not flag it.

## C's findings

- C-1: CONFIRM. ch08.cpp: `push_row` writes 1 + (number of columns) and the `swap_remove` hole fill writes 1 + (number of columns). For the {P,H} ↔ {P,V,H} toggles the maximum is 4 + 3 = 7 and the minimum is 3 (last row), so "between 3 and 8" is not the true range. C's fix is right. I missed this; I had only checked the 5.40 and 2.75 averages.
- C-2: CONFIRM. C++20 [unord.map.cnstr]/1 states "max_load_factor() returns 1.0". [unord.req] only describes what `max_load_factor()` means. I missed this.
- C-3: CONFIRM (= B-21).
- C-4: CONFIRM. The deviation is multiplied by c/Δ each frame, so instability starts at any per-frame "interest" above 0 %. Example 9.23 is 20 % per frame, not "above 100 %". I missed this.
- C-5: CONFIRM (= B-16 = A-11).
- C-6: CONFIRM. Re-derived: the mover's corner starts at (0, 0) and the target fattened by the unit box is [4,9]×[1,9]. The y slab is occupied only for t ∈ [−2.25, −0.25], while the x slab is entered at 0.5. So the move is not "away from the box" in x; the miss is because the y interval lies wholly before t = 0. I had only checked the outcome, not the explanation.
- C-7: CONFIRM (= B-11). Same reproduction (B-work/nvd.cpp).
- C-8: CONFIRM (= B-13 = A-12).
- C-9: CONFIRM (= B-12). C's fix is slightly better worded; use C-9's text.
- C-10: CONFIRM (= B-1). I rated it imprecise and C rated it error. Since it contradicts Exercise 15.5 in the same chapter, I accept "error". The fixes are equivalent; use C-10's.
- C-11: CONFIRM (= B-43). The fixes are equivalent; use C-11's.
- C-12: CONFIRM (= B-44 = A-15). Merge as described under A-15.
- C-13: CONFIRM. The C book's §5.4.2 is "Dispatch Tables and Type Safety" (an array of name/function pairs); the backend-fills-a-struct interface is §12.5.1 "Vtables in C". Ch 10 line ~105's "callbacks of the C book, §5.4.2" is correct, because §5.4.2 contains "Callbacks with a Context Pointer"; only Ch 12's use is wrong. I missed this.
- C-14: CONFIRM. The C book's last chapter is "Advanced Topics"; §12.5 is its last sub chapter. I missed this.
- C-15: CONFIRM (= B-41 = A-2).
- C-16: CONFIRM (= B-34). I rated it error, C rated it typo; either works, the fix is the same.
- C-17: CONFIRM (= B-37).
- C-18: CONFIRM. This pairs with C-2; fix both chapters together. I missed this.
- C-19: CONFIRM (= B-36). The fixes are the same.
- C-20: CONFIRM (= B-33). C's fix text is more complete; use C-20's.
- C-21: CONFIRM (= B-30 = A-5).
- C-22: CONFIRM (= B-26 = A-6).
- C-23: CONFIRM (= B-27 = A-7).
- C-24: AMEND (= B-28). C's fix covers only the first sentence. The paragraph's next sentence, "A type with a non-trivial constructor or destructor, such as one holding a `std::string`, gets no implicit creation.", repeats the same wrong rule, because a non-trivial default constructor does not exclude a class. Apply C-24's first-sentence text plus B-28's second change: "A type with a non-trivial destructor, such as one holding a `std::string`, gets no implicit creation."
- C-25: CONFIRM. Re-read §5.4.1: its closed set is `std::variant<CircleV, SquareV>` (shapes), and `Enemy` is the open hierarchy of §5.1. Both callbacks, Ch 10 line ~396 and Ch 11 line ~1106, are wrong. I missed this; I had checked these links only for anchor correctness.
- C-26: CONFIRM (= B-15 + B-30 second part = A-10 + A-13).
- C-27: CONFIRM, low confidence. grep finds no "policy" anywhere in 04-templates-stl.md. This is optional.
- C-28: CONFIRM (= A-14). This is a site-generator matter, so I propose no book edit.
- C-29: first bullet CONFIRM (= B-45 = A-16). Second bullet CONFIRM: my link script flagged 01:139 as a bare "§" and I wrongly dismissed it; combine with A-3. Third bullet = C-17 = B-37.

## My own findings: status after reading A and C

Withdrawn: none. Nothing in A.md or C.md contradicts any B finding.

Corroborated by both others:
- B-1 (C-10)
- B-11 (C-7)
- B-12 (C-9)
- B-13 (A-12, C-8)
- B-15 (A-10, C-26)
- B-16 (A-11, C-5)
- B-21 (C-3)
- B-26 (A-6, C-22)
- B-27 (A-7, C-23)
- B-28 (C-24)
- B-30 (A-5, A-13, C-21, C-26)
- B-33 (C-20)
- B-34 (C-16)
- B-36 (C-19)
- B-37 (C-17)
- B-41 (A-2, C-15)
- B-43 (C-11)
- B-44 (A-15, C-12)
- B-45 (A-16, C-29)

Found only by B, so the editor should weigh them on B's evidence:
- **C++ errors:**
  - B-7: aggregate defined with "no base classes" (Ch 13).
  - B-8: ASan does not report the one-element `top()`/`pop()` dangling reference (reproduced).
  - B-35: the Exercise 4.6 witness is wrong (compiled).
- **C++ imprecisions:**
  - B-2: the Exercise 15.1 score line covers only columns 0–14.
  - B-5: the mutex word is true sharing, not false sharing.
  - B-10: off-screen draws wrap into the next row rather than always overflowing.
  - B-17 and B-24: three different aggregate definitions across chapters.
- **Numbers:** B-3: the three float results are not all "one spacing" apart.
- **Callbacks:**
  - B-19: Ch 15's ASLR remark against §10.2.3.
  - B-23: Ch 15 cites §8.1.3 for the vector erase rule.
  - B-31: Ch 14's §6.2.2 callback on deleted moves.
- **Consistency:** B-46: 32-bit vs 64-bit FNV in Ch 10 against Ch 9.
- **Language:** B-6, B-9, B-22, B-40.

Missed by B and found by the others: A-1, A-3, A-4, A-8, A-9, A-14 (site), A-16 second bullet, C-1, C-2, C-4, C-6, C-13, C-14, C-18, C-25, C-27, C-28 (site), C-29 second bullet.

## Tally

- A: 16 findings: 16 CONFIRM, 0 AMEND, 0 REJECT.
- C: 29 findings: 28 CONFIRM, 1 AMEND (C-24, extend the fix to the second sentence), 0 REJECT.
- Severity notes, not rejections: A-6/C-22 should be error/high; C-10 as error is accepted.
