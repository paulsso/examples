# Writing a course book

A course book turns a course's theory into a college-level textbook of
**300–400 pages** (A4). For a 12-chapter course that's about 12,000 words per
chapter (as `book_check.py` counts them; running prose sets at ~520 words per
page, code and output blocks at fewer). It doesn't add
chapters. It fills out the chapters each course already has: `THEORY.md`
is the outline, `DOCUMENTATION.md` and the course's code are the material.

The book lives in the course directory:

```
<course>/book/
  00-introduction.md        Introduction (optional; unnumbered)
  01-<slug>.md … NN-<slug>.md   one file per chapter, NN = chapter number
  examples/chNN.<ext>       one self-checking example program per chapter
  examples/book_check.h     (C courses) the CHECK / CHECK_CLOSE helpers
```

Both outputs pick the chapters up automatically. The PDF (`site/pdf.py`)
uses them as its main text, replacing `THEORY.md`. The website gives each
chapter a page under the course's **Book** menu.

## Structure of a chapter

The levels are chapter → sub chapter → section (+ section exercises) →
topic (+ topic examples):

```markdown
# Chapter 3 — ODE Integrators: Order, Symplecticity, Shadow Hamiltonians

Opening: what the chapter is about, why it matters, what the reader can do
after it, and how it connects to earlier and later chapters.

## 3.1 Local and Global Error

Short introduction to the sub chapter.

### 3.1.1 Taylor Expansion of a One-Step Method

Short introduction to the section.

#### Consistency and Order

The topic itself: definitions, derivation, discussion …

**Example 3.1** (Euler's local error). Statement of the worked example,
the working, and the program's output:

```text
--- Example 3.1: Euler's local error
h = 1e-02  local error 5.000e-05  ratio to h^2/2: 1.000
```

What the output shows, and why.

#### Stability Regions

… **Example 3.2** (…) …

#### Exercises

**Exercise 3.1.** Show that …

<details><summary>Answer</summary>

The working, then the result.

</details>

**Exercise 3.2.** …

### 3.1.2 Richardson Extrapolation
…

## Further reading

- E. Hairer, S. P. Nørsett and G. Wanner, *Solving Ordinary Differential
  Equations I*, 2nd ed., Springer, 1993.
```

Rules (`site/book_check.py` enforces each one):

- **Headings.** Exactly one `# Chapter N — Title`. Sub chapters are
  `## N.k Title` and sections are `### N.k.m Title`, numbered from 1 with no
  gaps. Topics are unnumbered `#### Title`. Every section ends with
  `#### Exercises`, and nothing follows it in that section.
- **Examples.** Each topic has at least one `**Example N.j**` (bold, chapter
  number, a running number j = 1, 2, … through the chapter), followed by a
  short title in parentheses.
- **Exercises.** Each section has at least two `**Exercise N.j.**` (note
  the full stop inside the bold), numbered through the chapter. Each has an
  answer, or a hint for open-ended ones, in a `<details>` block. The PDF
  prints the answers in full.
- **Output blocks.** Every ```` ```text ```` block must appear verbatim in
  the stdout of the chapter's example program, which must exit 0. Use
  ```` ```text ```` *only* for program output. Code goes in
  ```` ```c ````/```` ```python ```` fences, and displayed equations in
  indented blocks (four spaces).
- **Further reading.** An optional `## Further reading` list at the end of
  each chapter, in the same "Initials Surname, *Title*, Publisher, Year."
  form as `THEORY.md`. The PDF merges the chapters' lists into one numbered
  bibliography (`THEORY.md`'s list is used only by courses without book
  chapters). Authors named in the text with their year, such as "Onsager
  (1944)", "Bender and Wu (1969)" or "Bar-Shalom et al. (2001)", are cited
  automatically, so list every work the text names that way. A bare name
  is cited only when one entry has that first author, and not when the text
  gives another year, names an eponymous quantity ("the Nyquist rate") or
  a compound name the entry is not about ("Sherman–Morrison").

## Verification: every number is checked

The repository's standard holds for books too. Every number a chapter
states in an example (a measured error, an eigenvalue, a period, a count)
is printed by that chapter's program *and* asserted there:

```c
#include "book_check.h"

int main(void)
{
    example("3.1", "Euler's local error");
    double err = euler_local_error(1e-2);
    printf("h = 1e-02  local error %.3e  ratio to h^2/2: %.3f\n", err, err / 5e-5);
    CHECK_CLOSE(err, 5e-5, 1e-3, "Euler local error is h^2/2 for y' = y");
    return book_finish(3);
}
```

Programs must be deterministic: seeded random numbers, and no timings in
quoted output. Analytic results should be checked numerically where a
program can do it (a derived closed form against a computed value).
Exercise answers that state numbers are checked the same way.

```bash
make -C <course> book-check          # all chapters
make -C <course> book-check CH=3     # one chapter
```

## Style

- **Reader.** A college student who has had calculus, linear algebra and
  introductory physics or programming, as the course requires. Define every
  term at first use. The existing `THEORY.md` is written for an expert; the
  book takes the same material at a pace a student can follow, without
  dropping its depth.
- **Pacing.** Motivate, then define, derive, then show a worked example, and
  finish with what can go wrong. Prefer one idea per topic.
- **Content.** Keep every result, derivation and number of `THEORY.md`'s
  chapter. Expand each into teaching text: intermediate steps, intuition,
  figures described in words or as tables, common mistakes, and connections
  to other chapters.
- **Explanations.** Be generous in the theory: say each idea more than
  one way. Use *analogies* (a physical or everyday picture of the
  mathematics), *comparisons* (this method against the one before it, this
  system against a familiar one, what changes and what doesn't), and
  *callbacks* to earlier chapters ("the same eigenvalue argument as the
  oscillator test of §3.2"). Link to the exact section, e.g.
  `[§3.2](03-ode-integrators.md#32-linear-stability-and-the-oscillator-test)`;
  the site build checks every anchor.
- **Voice.** Plain declarative prose in the present tense. No marketing,
  no filler, no "In this chapter we will…" repeated at every level.
- **Mathematics.** Typeset as in the course text: Unicode math in backticks
  (`ω₀ = √(k/m)`, `J_n(β)`, `e^{iωt}`), and displayed equations as indented
  blocks. See `site/README.md`, "Authoring conventions".
- **Links.** Refer to other chapters with Markdown links to their files
  (`[Chapter 5](05-pendulum.md#52-…)`). In the PDF they become page
  references, on the website hyperlinks. Cite literature by author and year
  in the text, and list it under Further reading.
