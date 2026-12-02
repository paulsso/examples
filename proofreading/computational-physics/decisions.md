# Proofreading decisions (consolidated after the three cross-reviews)

Sources: proof/A.md, B.md, C.md (findings) and review-A.md, review-B.md, review-C.md (verdicts).

## Rule
A finding is ACCEPTED when its finder and at least one other reviewer accept it (CONFIRM or AMEND).

## Verdicts
- **ACCEPTED: every finding A-1…A-21, B-1…B-22 and C-1…C-24, EXCEPT C-20.**
- **REJECTED: C-20** (Ch. 5, Exercise 5.3). A and B both measured RK4's per-step energy error on the pendulum as O(h⁵) (ratios ~29–31 per halving). The existing text ("the leading term gives no net drift over a closed orbit") is correct. Do NOT apply C-20's replacement; leave that passage as it is.

## Amendments (apply the amended version)
- **B-14(b)** (Ch. 4, Exercise 4.19): don't delete the "4N³" figure. Explain it: it counts only multiplications (8N per rotation), against 12N flops per rotation (6N³ per sweep) when additions are counted too.
- **B-15** (Ch. 4 formatting): change only the quoted article titles in Further reading to the BOOKS.md form. Keep the in-text "(Author, Year)" style, which is used book-wide.
- **B-17** (Ch. 2, Schönhage): the year is 1964. If an entry is added, it is: A. Schönhage, "Zur quadratischen Konvergenz des Jacobi-Verfahrens", *Numerische Mathematik* 6, 1964. Make the in-text mention consistent with that.

## Where duplicates offer different fixes, use these
- Introduction dependency table (A-1 = B-20 = C-23): use **C-23**'s version. Check every row against the chapters' own openings.
- ε vs u in Ch. 8 (A-15 = C-6): use **C-6**'s fix (keep u = 1.1×10⁻¹⁶ as Chapter 1 defines it; the result is 4.8×10⁻⁶).
- A-20: use **B-3**'s wording.
- Preturbulence citation (C-5 = A-14): add J. L. Kaplan and J. A. Yorke, "Preturbulence: a regime observed in a fluid flow model of Lorenz", *Communications in Mathematical Physics* 67, 1979, to Ch. 8 Further reading, and make the in-text mention point to it.
- C-11 (Ch. 12): make the text agree with what the program computes. Either state the energy the program actually uses, or keep 0.0099 with "for E = 2". It must match the printed or checked numbers.
- For any other duplicate pair, use the most complete accepted fix. When fixes conflict, the one the most reviewers endorsed wins.

## Applying fixes: who edits what (no two agents on the same file)
- **A:** 00-introduction.md, 01, 02, 03, 04 (and ch01–ch04 .c)
- **B:** 05, 06, 07, 08 (and ch05–ch08 .c)
- **C:** 09, 10, 11, 12 (and ch09–ch12 .c)

A finding belongs to the file that contains the text being changed, whoever found it. For example, A-11 (the Ch. 3 text about Ch. 6) is edited by A. C-22 and A-10/B-8/C-21 (Ch. 6) are edited by B.

## Rules for the edits
- Make the smallest edit that fixes each problem. No rewrites beyond the finding.
- Keep headings, labels, Example/Exercise numbering and every ```text output block intact. If a fix changes a number stated in prose or an exercise answer, the chapter program must print and CHECK the new value (in its unquoted exercise/discussion section). If a fix would change a quoted output, change the program and re-paste its real output.
- Cross-chapter consistency fixes (ε/u, Jacobi flop counts, CN factorization, callbacks to sections that don't exist) must leave every chapter's text consistent with the text in other chapters as it stands.
- Callback fixes: a callback promising material that doesn't exist (e.g. A-16, A-9/B-11/C-15) is reworded to point where the material actually is, or the promise is removed.

## Verify (each agent, for its own files)
    make -C computational-physics book-check CH=N        # for each of your chapters: ok, 0 failed
    python3 site/build.py --out /tmp/claude-0/-home-user-examples/2a3683c9-fe3b-5e96-a15d-1c49fc604855/scratchpad/site-fix-<LETTER>
Word counts may move a little; each chapter must stay between 11,000 and 12,600.

Log every applied fix in proof/applied-<LETTER>.md: finding id → file and line → one-line description, plus "SKIPPED: reason" for any accepted finding you couldn't apply.
