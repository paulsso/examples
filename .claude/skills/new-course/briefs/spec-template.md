# Course spec: <course-dir>

<!-- Fill in every <…> in scratch (<SCRATCH>/course-<name>/SPEC.md). Show the user the "Chapters" list and wait for approval before step 2. Every agent brief points at this file. -->

## The course
- **Directory:** `<course-dir>` (lowercase, hyphenated, e.g. `python-optics`)
- **Title** (README H1; THEORY.md is "<Title> — Theory Companion"): <…>
- **One-paragraph summary** (README's first paragraph; the site's catalogue shows it): <…>
- **Language and tooling:** <C11 | C++20 | Python 3.10+ (+ NumPy) | Rust (std only) | YAML + Python>; build flags: <…>
- **Platform the numbers come from:** <e.g. x86-64 Linux, GCC 13.3, glibc 2.39 / Python 3.12, NumPy 2.x>
- **Reader:** <what the reader already knows; which sibling course is the prerequisite>
- **Site track** (`site/site.toml`): <Physics & signals | Systems programming | Infrastructure | new track: title + blurb>; `short` = "<…>", `lang` = "<…>"
- **Sibling courses to cross-reference:** <e.g. computational-physics §3 (integrators), python-audio §8 (FFT)>
- **The thread through the course** (the course's equivalent of python-fluids' "performance ladder", or cpp-game-engine's engine that grows chapter by chapter): <…>
- **Shared abstractions in theory_examples** (optional; e.g. an interface with several implementations, as python-fluids' `Scheme` / `PoissonSolver`): <…>

## Chapters

<!-- 10–15 chapters; 12 or 15 suit the course-book word targets. One block per chapter. -->

### Chapter 1 — <Title>
- **Course code (main):** <functions and the demo, with signatures, e.g. `advect_upwind(q, c, dt, dx)`; `demo_discrete_fluids()`>
- **Theory:** <the rules, derivations and results, with their sources>
- **Worked example:** <what is computed, and the numbers it will show and assert (closed form or second method for each)>
- **Where intuition or the naive code fails:** <the lesson the book will expand>
- **Exercises:** <3–5 one-liners>
- **Further reading:** <works you are certain exist>

### Chapter 2 — <Title>
…

## Decisions and open questions
- <e.g. Chapter 0 primer goes into the preamble, not a numbered chapter>
