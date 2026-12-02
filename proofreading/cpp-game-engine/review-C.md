# Review by proofreader C (phase 2)

I read A.md and B.md in full. Re-checks were done in C-work/ (compiles noted per entry). Totals over the other two files: 59 verdicts. 54 CONFIRM, 5 AMEND, 0 REJECT. B-4, B-18, B-38 and B-47 only say "no findings" and need no verdict.

## Verdicts on A

- A-1: AMEND. The point is right: LeakSanitizer reports only unreachable blocks. The fix reads awkwardly; use: "fails the run if any allocation has leaked, that is, is no longer reachable at exit, such as a `shared_ptr` cycle."
- A-2: CONFIRM (= C-15 = B-41). Re-checked with gcc 13.3: four -Wunused-variable warnings. B-41's extension to Exercise 1.2 also applies.
- A-3: AMEND. I missed this one and it is right. Re-checked: `gcc -std=c11 -pedantic` warns "struct has no members" and `-pedantic-errors` rejects the code (C-work/es.c). Merge it with my C-29 bullet, which adds the missing "C11" before the bare §. Text fix: "C11's grammar does not allow a struct with an empty member list (C11 §6.7.2.1p1), and one whose members are all unnamed is undefined (C11 §6.7.2.1p8); GCC accepts `struct S {};` as an extension and gives it size 0." Table cell: "not valid C11 (GCC extension: size 0)".
- A-4: CONFIRM. I missed this. C++20 [class.access.base]/2: a base of a class is private by default, and a base of a struct is public by default.
- A-5: CONFIRM (= C-21 = B-30, first half). Apply one fix; A's and mine differ only in the link text.
- A-6: CONFIRM (= C-22 = B-26).
- A-7: CONFIRM (= C-23 = B-27).
- A-8: CONFIRM. "and the trip count, 4 000 000, a known multiple of 4" drops the verb. The gapped verb would have to be "was", but the clause before has "were".
- A-9: CONFIRM. I missed this. C++20 (N4861) names the clause [func.bind.front]; [func.bind.partial] is the C++23 name, introduced with bind_back. A grep shows the only use is 10-events-input.md:267.
- A-10: CONFIRM (= C-26 Ch 11 part = B-15).
- A-11: CONFIRM (= C-5 = B-16).
- A-12: CONFIRM (= C-8 = B-13).
- A-13: CONFIRM (= C-26 Ch 15 part = B-30, second half).
- A-14: CONFIRM (= C-28). Per the coordinator, this is a site-generator matter and needs no book edit.
- A-15: AMEND (= C-12 = B-44). The finding is right but the fix is incomplete. It misses the Ch 10 → Ch 9 dependency ("above all the fixed-step loop of Chapter 9") and B-44's further rows. Ch 15's use of Ch 8 is not light (§15.4.3 is built on `World` and `movement_system`), so it should be "15", not "(15)". Apply B-44's row list, with row 8's "Used by" as "15, (10), (13), (14)".
- A-16: CONFIRM. The KiB/MiB bullet is = C-29 = B-45. The unlinked chapter lists in "Some reading paths" are a valid instance of the rule. Either link them or exempt them explicitly; that is the editor's call.

## Verdicts on B

- B-1: CONFIRM (= C-10). B's fix and mine are equivalent; apply one.
- B-2: CONFIRM. I missed this. main.cpp:2172 draws "dodged:N hits:M" at (0, 0), which is 15 characters on a 24-wide field, so the second reason covers only columns 0-14.
- B-3: CONFIRM. 52364164 − 52364156 = 8, which is two spacings.
- B-5: CONFIRM. The mutex word is written by every worker, so this is true sharing; §14.3.2 defines false sharing as sharing no data.
- B-6: CONFIRM. ch14.cpp:705-709 builds a separate `StealDeque one; one.push(7);`. ch14.cpp:126-133 names the variable `answer`, but neither the excerpt nor the prose mentions it.
- B-7: CONFIRM (merge with B-17 and B-24). I noticed this while reading but let it pass. "No base classes" is wrong as a definition since C++17 (P0017). I would grade it imprecise rather than error, but the fix stands.
- B-8: CONFIRM. I missed this. Reproduced in C-work/pq.cpp: with a one-element priority_queue, `const auto& [f,x,y] = q.top(); q.pop();` followed by a read prints "7 1 1" and exits 0 under -fsanitize=address,undefined (g++ 13.3). ASan stays silent.
- B-9: CONFIRM. I made the same observation and judged it harmless. The order "down 3, across 7, up 3" does not match the printed path; B's rewording is fine.
- B-10: CONFIRM. I missed this. `Grid::at` indexes y·w + x, so `draw_glyph(10, 0)` on a 10×3 grid writes cell (0, 1). That is in bounds: no UB and no ASan report.
- B-11: CONFIRM (= C-7). Same reproduction as mine.
- B-12: CONFIRM (= C-9).
- B-13: CONFIRM (= C-8 = A-12).
- B-14: CONFIRM. This is formatting only and optional.
- B-15: CONFIRM (= C-26 = A-10).
- B-16: CONFIRM (= C-5 = A-11).
- B-17: CONFIRM. Apply one shared aggregate definition with B-7 and B-24.
- B-19: CONFIRM. Ch 15 restates THEORY.md's uncorrected wording that §10.2.3 explicitly refines. B's fix is good.
- B-20: CONFIRM. This is formatting only and optional.
- B-21: CONFIRM (= C-3).
- B-22: AMEND. This is not a typo. "The change" deliberately continues the coin analogy two sentences earlier ("the accumulator is the change in the tray"). The real imprecision is that alpha is the change divided by Δ, not the change itself. Fix: "The change measured in tokens, `alpha = accumulator/Δ` in [0, 1), says how far…".
- B-23: CONFIRM. I missed this. §8.1.3 states only the unordered-container rule. B's fix, citing [vector.modifiers] and keeping the §8.1.3 link for the deferred-destruction cure, is right.
- B-24: CONFIRM (merge with B-7 and B-17). Also check Ch 3 §3.1.1, whose wording "declares no constructors, has only public data members and no virtual functions" is acceptable as a description of Vec2.
- B-25: CONFIRM. This is formatting only (I noticed the same line 493 and dropped it as out of scope).
- B-26: CONFIRM (= C-22 = A-6).
- B-27: CONFIRM (= C-23 = A-7).
- B-28: CONFIRM (= C-24). B's fix is better than mine because it also corrects the second sentence ("non-trivial constructor or destructor" should be "non-trivial destructor"). Apply B-28's fix instead of C-24's.
- B-29: AMEND. As far as I know, the 6th edition (published December 2017) carries a © 2019 date. The brief already chose copyright years for Ericson, so use "2019" for consistency (medium confidence, not checked online).
- B-30: CONFIRM (= C-21 + C-26 Ch 15 part = A-5 + A-13).
- B-31: CONFIRM. ThreadPool has a user-declared destructor and deleted copies, so by §6.2.2's own table no move operations are declared. The mutex argument is a different rule from the one §6.2.2 states. B's fix is good.
- B-32: CONFIRM. This is formatting only.
- B-33: CONFIRM (= C-20).
- B-34: CONFIRM (= C-16).
- B-35: CONFIRM. I missed this. With `T f(T, int, int)`, the call `(2.5, 1.5, 0.5)` deduces T = double and converts 1.5 and 0.5 to int, so the witness is wrong. The conclusion is still right: re-checked that g++ 13.3 and clang 18 report the call as ambiguous (C-work/po.cpp). Prefer B's second fix, which states the real deduction rule.
- B-36: CONFIRM (= C-19).
- B-37: CONFIRM (= C-17).
- B-39: CONFIRM. This is formatting only.
- B-40: CONFIRM. I missed this. Example 2.17's order is shd, snd, tex; the exercise's is shd, tex, snd.
- B-41: CONFIRM (= C-15 = A-2), including the Exercise 1.2 extension.
- B-42: CONFIRM. This is formatting only.
- B-43: CONFIRM (= C-11). Either wording works; apply one.
- B-44: CONFIRM (= C-12 = A-15). This is the most complete version; apply it (see A-15 for the row-8 value).
- B-45: CONFIRM (= C-29 first bullet = A-16 first bullet).
- B-46: CONFIRM. I missed this. Example 10.24 prints an 8-hex-digit (32-bit) checksum, ead94828, while §9.4.3 hashes with 16 hex digits (64-bit).

## My own findings

- Withdrawn: none. Nothing in A.md or B.md contradicts any C entry.
- Superseded: C-24 should be applied with B-28's fix rather than mine.
- Only I found these, so they still need a second opinion:
  - C-1: Ch 8's 3-8 write bound; the maximum is 7.
  - C-2 and C-18: the default max_load_factor of 1.0 is in [unord.map.cnstr], not [unord.req].
  - C-4: the "interest rate above 100 %" analogy.
  - C-6: the Example 11.20 "moving away" explanation.
  - C-13: Ch 12 cites the C book's §5.4.2 where §12.5.1 is meant.
  - C-25: Ch 10 and Ch 11 say §5.4.1 is about "enemies"; it is about shapes.
  - C-27: Ch 9's "policy" callback to §4.3.3.
- Missed by me and found by the others: A-1, A-3, A-4, A-8, A-9; B-2, B-3, B-5, B-6, B-7/B-17/B-24, B-8, B-10, B-19, B-23, B-31, B-35, B-40, B-46. Also the extra dependency-table rows of B-44 and the Exercise 1.2 extension of B-41. B-22 I consider not a typo (amended above). The formatting-only items are B-14, B-20, B-25, B-32, B-39 and B-42.
