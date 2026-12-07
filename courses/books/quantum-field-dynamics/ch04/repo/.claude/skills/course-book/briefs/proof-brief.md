# Brief: proofread the <COURSE TITLE> textbook (independent review)

<!-- Template, shown as used for the C++ book. Replace the course, sizes, language-specific checks and the "Things already known to check" list. -->

The book is `/home/user/examples/cpp-game-engine/book/`: `00-introduction.md` and chapters `01-…` to `15-…`, about 160,000 words. It typesets to 374 pages. Each chapter was written by a different author, in parallel. Each chapter has a self-checking C++20 program `book/examples/chNN.cpp`, built with ASan and UBSan, and `make -C cpp-game-engine book-check` verifies structure and quoted outputs. All of that passes, but passing checks don't mean the text is right. **Your job is to find the mistakes the authors missed.** Two other proofreaders are doing the same review independently; afterwards you will compare notes.

**In this phase, do NOT edit any book file or program.** Write findings only.

## Read
Read every file in full, in the order given in your task. Also read `site/BOOKS.md` (format and conventions) and skim `cpp-game-engine/THEORY.md`, `DOCUMENTATION.md`, `main.cpp` and `theory_examples.cpp` for context.

## What to look for, most important first
1. **Errors about C++ and computing:** wrong statements of the C++ standard (rules, stable names such as [class.copy.ctor], what is undefined, unspecified or implementation-defined, e.g. moved-from library objects are valid but unspecified); code excerpts that don't compile, contain undefined behaviour without saying so, or don't do what the text claims; wrong claims about GCC 13, libstdc++, the Itanium ABI (object and vtable layout), the memory model, caches or the hardware; wrong engine mathematics or physics (transforms, integrators, collision, timing); mathematical errors (complexity, counts, bounds, derivations).
2. **Numbers:** a number in the prose that contradicts the chapter's quoted output, the program, another chapter, or a quick independent computation. You may compile and run the programs, and write throwaway scripts in YOUR scratch folder (below). Never edit `chNN.cpp`.
3. **Cross-references and callbacks:** a callback that points at the wrong section, or claims an earlier section said something it doesn't. The "Chapter N"/"§N.k" wording disagreeing with the link target. An analogy or comparison that is misleading or wrong.
4. **Consistency across chapters:** the same quantity, notation or claim stated differently in two places (e.g. a cache-line size, a measured ratio, a frame rate, a symbol's meaning).
5. **Citations:** author, title, venue or year that you are confident is wrong. Flag uncertain ones as such; don't guess.
6. **Language:** typos, grammar, broken sentences, garbled Markdown (unclosed backticks, broken tables, a stray `|`), unclear sentences, words repeated by accident. Report these compactly, grouped per file.

Not in scope: stylistic preferences, restructuring, length. Don't report something you merely would have written differently.

**Verify before you report.** For every category 1–5 finding, check it: redo the algebra, run a computation, or read the referenced section. Record how you verified it. If you can't verify it, report it with confidence `low`.

## Notes file: write as you go
Write findings to `<SCRATCH>/proof-<course>/<YOUR LETTER>.md`. **Append after each chapter** so that no work is lost if your context runs long. Use one entry per finding:

```
### <LETTER>-<n>  [category] [severity: error | imprecise | typo] [confidence: high | medium | low]
File: 05-polymorphism.md, §5.2.1 (line ~123)
Text: "the exact quoted text, short"
Problem: what is wrong
Fix: the exact replacement text (or precise instruction)
Verified: how (algebra / script output / section read)
```

Number entries A-1, A-2, … (or B-…, C-…). Language-only items can be grouped: one entry per file listing `"old" → "new"` pairs. Use your scratch folder `<SCRATCH>/proof-<course>/<LETTER>-work/` for scripts and test programs (compile small C++ snippets there to test claims); don't write anywhere else, and never write into the scratchpad's top level.

## Finish
When every file is read, add a short summary at the top of your notes file: counts per category and severity, and the 5 most serious findings. Then report back briefly: the notes file path, the counts, and your top findings. The next phase (comparing notes) comes as a follow-up message.

No commits. No edits to the repository. No AI or model names in any file.

## Reference convention (the book's rule; report violations)
Every reference to this book is a Markdown link (`[§5.2](05-polymorphism.md#52-…)`, `[Chapter 5](…)`). Example/Exercise references are plain text. The C++ standard is cited in plain text by stable name with the version, e.g. `C++20 [expr.shift]`, never linked. The sister C book is cited in plain text as "the C book, §5.3". A bare unlinked "§N.k" meaning this book is a finding.

## Things already known to check
- The Introduction quotes figures derived in later chapters. Check every figure it quotes against the chapter that derives it.
- The chapters were written in parallel, so check cross-chapter consistency closely: a fact one chapter derives (a struct size, a vtable layout, a measured ratio, a frame-rate figure) restated differently elsewhere, and callbacks claiming an earlier chapter says something it doesn't.
- Several chapters corrected THEORY.md: Ch 7 (arena aligns the offset, not the address; SoA vectorization qualifier; 39.9 vs 39.8 GB/s), Ch 9 ("Sturmian" only for irrational ratios; judder lines are aliased harmonics, not a beat), Ch 14 (`Packed` needs `alignas(64)`; `lock add` vs `lock xadd`), Ch 15 (FNV offset basis; the exact float sum 52364160). Check that any other chapter mentioning the same fact uses the corrected version.
- Open items: Ericson's *Real-Time Collision Detection* is cited with year 2004 in some places and 2005 in others (Morgan Kaufmann; its copyright year is 2005, though it was released in December 2004: the book should use 2005 everywhere — check every citation). Guaranteed copy elision should be cited as C++20 [dcl.init] (also [class.temporary]), not some other clause. The SoA-vs-AoS speedup is given as "about 2×" in some places and 3.09× in others: check which figure each passage means and that they're consistent with Chapter 7.
- Timing claims: the programs assert only orderings and loose ratios. Any prose that states a precise timing must present it as one run on the book's platform (x86-64 Linux, GCC 13.3, libstdc++).
