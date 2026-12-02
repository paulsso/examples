# Phase 2: compare notes (cross-review)

All three proofreaders have finished: proof-cpp/A.md, B.md, C.md (in /tmp/claude-0/-home-user-examples/2a3683c9-fe3b-5e96-a15d-1c49fc604855/scratchpad/).

1. Read the OTHER two notes files in full.
2. For every finding of the other two, give a verdict:
   - CONFIRM: it's right and the fix is right (say how you checked if you re-checked);
   - AMEND: it's right but the fix should change (give the exact better fix);
   - REJECT: it's wrong (give the evidence: a compile, a script, the standard's text, the section read).
   Re-verify anything category 1–5 you aren't already sure of. Use your own X-work/ folder.
3. Mark duplicates: "= A-6" etc., so a fix is applied once.
4. For your OWN findings: WITHDRAW any the others convinced you were wrong, and note the ones the others found that you missed.
5. Entries that only say a chapter had no findings need no verdict.

Write everything to proof-cpp/review-<YOUR LETTER>.md, one line or short paragraph per finding id, e.g.
`B-7: CONFIRM (= C-x). Checked [dcl.init.aggr]p1 in N4861.`
Still do NOT edit any repository file. Report back briefly: counts of CONFIRM/AMEND/REJECT, and anything you REJECT or AMEND with the reason.

Note: A-14 and C-28 (THEORY.md's reading list merged into the PDF bibliography) are a site-generator matter the coordinator is fixing in site/ssg/book.py; give a verdict but propose no book edit for them.
