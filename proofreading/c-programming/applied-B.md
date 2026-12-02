# Applied fixes by B (files 05–08, ch05.c–ch08.c)

## Specific findings
- C-10 → 05-pointers.md l.3–8: the false `scanf` callback to Chapter 1 is replaced by `__builtin_add_overflow(a, b, &w)` in [§1.3.3] (Example 1.23), which really does pass an address.
- A-9 → 05-pointers.md l.~329–332: `bubble_sort` calls `swap(&arr[i], &arr[i + 1])`; `selection_sort` calls `swap(&arr[i], &arr[min_index])`.
- B-2 (amended, Ch 5 part) → 05-pointers.md l.~570–575: the reentrant pair is now `asctime_r` beside `asctime`, plus a sentence on why `strtok` is non-reentrant (pointers into the caller's string, hidden static position; `strtok_r` takes that position from the caller). The Ch 12 part is C's file.
- A-2 = A-10 (ISO title) → 05-pointers.md l.1945 and 07-dynamic-memory.md l.1962 now use the decided form. 06 and 08 already did.
- A-6 = B-8 (Seacord) → 05-pointers.md l.1953 (short title → full title) and 07-dynamic-memory.md l.1963 (2020 → 2nd ed., 2024). 06 and 08 already conformed. No in-text Seacord mentions exist in 05–08.
- A-11 = B-14 = C-14, footnote 95 → 06-structs-enums-unions.md l.1789: "(footnote 95, §6.4.1)" → "(C11 footnote 95; see [§6.4.1](…#641-unions))".
- A-12 = C-1 → 07-dynamic-memory.md l.~1793–1797: C-1's wording. "exact bound is 3n + 2" → "its amortized cost is −1. Exactly, the total is −1 + 3(n − 1) − Φ_n = 3n − 4 − Φ_n: at most 3n − 4 for n ≥ 2, and never more than 3n + 2, since Φ_n ≥ −2." Example 7.32's quoted output is unchanged. New unquoted check in ch07.c exercise_answers ("sec 7.4.2 …", n ≤ 10⁵) verifies the identity and both bounds.
- A-13 = B-7 = C-2 → 07-dynamic-memory.md l.1658: §7.22.3.5p4 → C11 §7.22.3.5p3.
- C-3 → 07-dynamic-memory.md l.647–656: Exercise 7.12 adds "4 GiB of swap", and the answer explains that the heuristic refuses only a request larger than RAM plus swap (12 GiB here). Printed and CHECKed in ch07.c exercise_answers ("ex 7.12 …").
- 07-dynamic-memory.md l.1725: the code comment "/* §7.4.2 */" (a bare book § that would now read as C11 §7.4.2, ctype) → "/* size overflow */".
- C-5 → 08-data-structures.md l.65: C11 §6.2.5p22 → C11 §6.7.2.3p4, matching Ch 6.
- C-4 → 08-data-structures.md l.478, table: "O(1) given the pointer to it" → "O(1) given the link that points to it (the predecessor's `next`); O(n) from the node pointer alone".
- A-14 → 08-data-structures.md l.671–673: check_brackets returns "the index of the first offending character, or the string's length when an opener is never closed". Added CHECK in ch08.c (l.~400–403) that "((x)" yields strlen.

## Book-wide reference convention
- Bare book § and "Section/Sub chapter N.k" → links:
  - 06 l.99, 259, 269, 523, 653, 1242, 1496 (§6.1.4, §6.1.3, §6.2 ×3, §6.3.2, §6.4.3);
  - 07 l.28, 29, 33, 164, 342, 354, 388, 442, 525, 564, 983, 1086, 1217, 1332 (§7.1, §7.2, §7.4, §7.3 ×2, §7.2.3 ×2, §7.4.2 ×3, §7.4.1, §7.3.1 ×2, §7.1.2);
  - 08 l.36, 143, 198, 547, 780, 1124, 1212, 1513, 1569, 1778 ("Section 8.x" → [§8.x]).
  - 05 had none.
- Bare "Chapter N" references → links to the chapter file: 05 (20 places), 06 (8), 07 (3, incl. "Chapters 4 and 6" split into two links), 08 (6). Left alone: "the course's Chapter N" (meaning the course code, e.g. 06 Example 6.1's title and 08 l.9), headings, and code.
- C11 prefix: the first unlinked § citation of every paragraph now reads "C11 §…" (05: 48 places, 06: 31, 07: 18, 08: 0, since 08 already had C11 everywhere). Headings are untouched (e.g. "The Rule of §6.5p7" stays). Fixed one resulting redundancy at 05 l.~427 ("C11 division truncates … (C11 §6.5.5p6)" → "Division truncates … (C11 §6.5.5p6)").
- C-15 (-ize) → 08: recognise → recognize (l.29), initialise → initialize (l.101), generalises → generalizes (l.1075), optimisation → optimization (l.1700), minimise → minimize (l.1428, found by an extra scan). 05–07 had no -ise forms ("practise" in 08 is the British verb and was left).

## SKIPPED
- Linking "Example N.j" / "Exercise N.j" references (about 270 in 05–08). The examples and exercises have no anchors (they are bold paragraphs, not headings), so there is nothing to link to. A link to the enclosing section would put a section anchor behind "Example N.j" text. These references are unambiguous (the standard has no examples or exercises numbered this way), so I left them as plain text. If the coordinator wants them linked, the site needs example anchors first.

## Verification
- make -C c-programming book-check CH=5…8: all ok, 0 failed (word counts 12679, 12498, 12652, 12565; all within 11,000–12,700).
- ch07: 133 checks passed, 0 failed; ch08: 132 checks passed, 0 failed.
- python3 site/build.py --out proof-c/site-fix-B: built 162 pages, no broken links or anchors.
- Not committed.
