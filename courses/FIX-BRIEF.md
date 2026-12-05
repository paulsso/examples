# Brief: apply the review findings to a quantum course

Your task message names the course (`<course>`, module `<module>.py`).

The course is in the worktree `~/Projects/examples-wt/<course>/<course>/`,
committed. Two independent reviewers read it:

- `~/scratch/qc/<course>/review-A.md`: THEORY.md findings A-1, A-2, …
- `~/scratch/qc/<course>/review-B.md`: the module, theory program,
  notebooks, DOCUMENTATION.md and README.md, findings B-1, B-2, …
- `~/scratch/qc/<course>/notebook-notes.md` (if it exists): module issues
  the notebook author noted, N-1, N-2, …

Use the venv: `export PATH=~/.venvs/examples/bin:$PATH`.

## For each finding
1. **Verify it first.** Read the text, redo the algebra, or run a check.
   Reviewers are sometimes wrong.
   - If the finding is wrong, don't apply it. Log `REJECTED: <evidence>`.
   - If it is right but the fix is wrong, apply a correct fix and log
     the difference.
2. **Make the smallest edit that fixes it.** Keep headings (they are
   anchors other courses link to), chapter titles, exercise numbering and
   the four-part chapter structure.
3. **If a fix changes a number or a printed line,** change
   `theory_examples.py` (or the module) so that it prints the new value
   and *checks* it. Then re-run `make theory` and re-paste every affected
   ```` ```text ```` block verbatim. Every `text` block must stay real
   output.
4. **If a fix changes a module function's name or behaviour,** update
   every caller: theory_examples.py, the notebooks (regenerate them, or
   edit the JSON with nbformat; commit them without outputs) and
   DOCUMENTATION.md.
5. **Language and consistency groups** (Unicode math in backticks, test
   sketches using one alias, `L` against `ℒ`): apply them through the
   whole file, not only at the cited line.
   - Test sketches should run as written against the module. Use one
     consistent alias, e.g. `import <module> as <alias>`, stated once in
     the THEORY.md preamble.
6. **Citations.** Change a reference only when the finding is confident
   and you agree. Otherwise leave it and log why.

## Rules
- Edit only inside `~/Projects/examples-wt/<course>/<course>/`. If a
  finding needs a change in another course (a cross-course callback), make
  the fix on this side (reword or drop the callback), and log it.
- Don't commit; the coordinator commits.
- No AI or model names in any file.

## Verify (from `~/Projects/examples-wt/<course>/`)
    export PATH=~/.venvs/examples/bin:$PATH
    make -C <course> theory                       # all pass
    python3 site/theory_check.py <course>         # ok
    make -C <course> run                          # all 12 notebooks execute
Links to the three sibling quantum courses can't resolve in this
worktree, so skip the site build. The coordinator runs it on the combined
branch.

## Log
Write `~/scratch/qc/<course>/applied.md` with one line per finding id:
`A-3: applied (THEORY.md Ch 5, Exercise 1)`, `B-2: applied differently
— …`, or `A-8: REJECTED — …`. If you cannot write the file, put the log in
your report.

## Report back (short)
The counts (applied / applied differently / rejected), every rejection
with its reason, the final `make theory` scorecard, and the theory_check
and `make run` results.
