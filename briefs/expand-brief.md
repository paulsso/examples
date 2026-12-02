# Brief: expand one chapter of the Computational Physics textbook

`/home/user/examples/computational-physics/book/` holds a finished, checked textbook: an Introduction plus Chapters 01–12. It typesets to 239 pages. The author wants **300–400 pages**, gained by **more generous theory explanations**: analogies, comparisons, and callbacks to earlier chapters where they help. You expand ONE chapter (named in your task) from about 8,300 to **11,500–12,500 words** as `book_check.py` counts them. That is roughly 3,500–4,000 new words of explanatory prose. Other agents expand the other chapters in parallel.

## Read first
1. `/home/user/examples/site/BOOKS.md`: the format rules, including the new "Explanations" style rule.
2. Your chapter file, in full.
3. The **earlier chapters** your chapter builds on, plus the Introduction. Read at least their headings, openings and key results, and in full wherever you plan a callback. Callbacks must be accurate: cite the right section and the right result.

## What to add
Prose that helps a student understand the theory. For each sub chapter and section, ask where a student would get lost, and add explanation there:

- **Analogies.** A physical or everyday picture of the mathematics. For example: rounding error as a ruler with finite tick marks; a symplectic integrator as a slightly wrong but self-consistent planet; condition number as a lever arm.
- **Comparisons.** Set this method against the previous one, or this system against a familiar one, and say what changes and what doesn't. Small comparison tables are welcome.
- **Callbacks.** Tie the present idea to where the reader met it before, linking to the exact section: `[§3.2](03-ode-integrators.md#32-linear-stability-and-the-oscillator-test)`. Section ids are the heading lowercased: punctuation removed, spaces become `-`, and the dots of the number go too ("3.2 Linear Stability…" → `32-linear-stability…`). Verify every anchor; see below. Chapter 1 has no earlier chapters, so its callbacks go to the Introduction, and it may point forward to where an idea returns.
- **More intermediate steps** in derivations a student would find terse. Restate a result in words after deriving it. Say why each assumption is needed, and what fails without it.
- **Bridges** at the start and end of sub chapters and sections: where we are, why the next step is needed.

Spread the additions across the whole chapter; don't pile them into one place. Prefer several medium additions per section to one long digression. The text must stay correct, precise and readable. Avoid padding: no repetition for its own sake, no filler phrases, no "it is important to note that".

## What NOT to change
- Keep every existing example, exercise, answer, ```text output block, code excerpt, heading and number. You may lightly edit surrounding prose to fit new text in, but the chapter's structure and all of its labels stay the same.
- **Don't add new Examples or Exercises.** The headings and numbering stay exactly as they are.
- **No new unchecked numbers.** Prefer qualitative explanation. If a new sentence states a number that isn't already in the chapter, add a matching `CHECK`/`CHECK_CLOSE` to `book/examples/chNN.c`, printed under the program's existing unquoted section (e.g. `--- Numbers quoted in the discussion`). Never change what the quoted examples print.
- Touch ONLY your chapter file and, if needed, your `chNN.c`. Don't commit.

## Verify before you finish
From `/home/user/examples`:

    make -C computational-physics book-check CH=N
    python3 site/build.py --out /tmp/claude-0/-home-user-examples/2a3683c9-fe3b-5e96-a15d-1c49fc604855/scratchpad/site-chNN

1. The first must print `ok` with a word count of **11,500–12,500**, and the program must report 0 failed checks.
2. The second must succeed. It fails on any broken link or `#anchor`, which verifies your callbacks. Use YOUR OWN `--out` directory as shown (NN = your chapter), never the default `_site`: other agents build at the same time. Other chapters change while you work. If the build fails on a link that isn't yours, re-run it once; if it still fails, report it and don't edit their files.

## Report back (short)
Old and new word counts; the final book-check line; roughly how many analogies, comparisons and callbacks you added, and which earlier sections you linked; any number you added and how it is checked; anything you noticed was wrong in the chapter and fixed.
