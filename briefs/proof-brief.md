# Brief: proofread the Computational Physics textbook (independent review)

The book is `/home/user/examples/computational-physics/book/`: `00-introduction.md` and chapters `01-…` to `12-…`, about 150,000 words. It typesets to 305 pages. Each chapter was written, then expanded, by a different author. Each chapter has a self-checking C program `book/examples/chNN.c`, and `make -C computational-physics book-check` verifies structure and quoted outputs. All of that passes, but passing checks don't mean the text is right. **Your job is to find the mistakes the authors missed.** Two other proofreaders are doing the same review independently; afterwards you will compare notes.

**In this phase, do NOT edit any book file or program.** Write findings only.

## Read
Read every file in full, in the order given in your task. Also read `site/BOOKS.md` (format and conventions) and skim `computational-physics/THEORY.md` and `DOCUMENTATION.md` for context.

## What to look for, most important first
1. **Mathematics and physics errors:** wrong signs, factors, exponents, orders of convergence, limits, inequalities; derivations whose steps don't follow; wrong statements of theorems or their hypotheses; physically wrong claims.
2. **Numbers:** a number in the prose that contradicts the chapter's quoted output, the program, another chapter, or a quick independent computation. You may compile and run the programs, and write throwaway scripts in YOUR scratch folder (below). Never edit `chNN.c`.
3. **Cross-references and callbacks:** a callback that points at the wrong section, or claims an earlier section said something it doesn't. The "Chapter N"/"§N.k" wording disagreeing with the link target. An analogy or comparison that is misleading or wrong.
4. **Consistency across chapters:** the same quantity, notation or claim stated differently in two places (e.g. a flop count, a Lyapunov exponent, a symbol's meaning).
5. **Citations:** author, title, venue or year that you are confident is wrong. Flag uncertain ones as such; don't guess.
6. **Language:** typos, grammar, broken sentences, garbled Markdown (unclosed backticks, broken tables, a stray `|`), unclear sentences, words repeated by accident. Report these compactly, grouped per file.

Not in scope: stylistic preferences, restructuring, length. Don't report something you merely would have written differently.

**Verify before you report.** For every category 1–5 finding, check it: redo the algebra, run a computation, or read the referenced section. Record how you verified it. If you can't verify it, report it with confidence `low`.

## Notes file: write as you go
Write findings to `/tmp/claude-0/-home-user-examples/2a3683c9-fe3b-5e96-a15d-1c49fc604855/scratchpad/proof/<YOUR LETTER>.md`. **Append after each chapter** so that no work is lost if your context runs long. Use one entry per finding:

```
### <LETTER>-<n>  [category] [severity: error | imprecise | typo] [confidence: high | medium | low]
File: 05-pendulum.md, §5.2.1 (line ~123)
Text: "the exact quoted text, short"
Problem: what is wrong
Fix: the exact replacement text (or precise instruction)
Verified: how (algebra / script output / section read)
```

Number entries A-1, A-2, … (or B-…, C-…). Language-only items can be grouped: one entry per file listing `"old" → "new"` pairs. Use your scratch folder `/tmp/claude-0/-home-user-examples/2a3683c9-fe3b-5e96-a15d-1c49fc604855/scratchpad/proof/<LETTER>-work/` for scripts; don't write anywhere else.

## Finish
When every file is read, add a short summary at the top of your notes file: counts per category and severity, and the 5 most serious findings. Then report back briefly: the notes file path, the counts, and your top findings. The next phase (comparing notes) comes as a follow-up message.

No commits. No edits to the repository. No AI or model names in any file.
