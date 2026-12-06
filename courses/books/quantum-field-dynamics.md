# Book parameters: quantum-field-dynamics (module `qfd`)

- **Repository for this book:** `~/Projects/examples-wt/books-qfd/` (branch
  `book-quantum-field-dynamics`). **Use this path everywhere the brief
  says `~/Projects/examples-wt/books`.**
- **Course:** `quantum-field-dynamics`, *Quantum Field Dynamics: Path
  Integrals, Renormalization and the Renormalization Group*. Module
  `qfd.py`; notebooks in `quantum-field-dynamics/notebooks/`.
- **Book files:** `quantum-field-dynamics/book/NN-<slug>.md` and
  `quantum-field-dynamics/book/examples/chNN.py`.
- **Reader:** a graduate student who has finished a first course in
  quantum field theory, at the level of this series' quantum field theory
  book: canonical quantization, Feynman rules, tree-level QED and the idea
  of loops.
  - Familiarity with statistical mechanics (partition functions, the Ising
    model) helps; teach what is needed.
  - THEORY.md is written for an expert. Derive the steps it skips.
- **Units and conventions:**
  - Natural units ħ = c = 1.
  - State the Euclidean or Minkowski signature wherever it changes, and the
    dimensional-regularization convention (d = 4 − 2ε in the loop chapter
    or d = 4 − ε in the RG chapters, as THEORY.md uses). Say which,
    consistently.
  - The φ⁴ coupling is λφ⁴/4! unless stated.
  - Lattice quantities are in lattice units unless stated.
- **Sister books** (cite in plain text, never linked). These are in the
  same repository; read the relevant chapter and cite exact sections:
  - "the quantum field theory book, §N.k" (`quantum-field-theory/book/`),
    the direct prerequisite: Feynman rules, the bubble, running α;
  - "the advanced quantum mechanics book, §N.k" (path integrals in QM, its
    Chapter 8; WKB and instantons, its Chapter 7);
  - "the quantum mechanics book, §N.k" where useful;
  - "the computational-physics book, §N.k", above all its Ising chapter
    (Chapter 10), on which Chapters 7 and 12 here build: link the ideas,
    don't repeat them.
- **Analogies to draw on** (invent your own as well):
  - the path integral as summing all routes, weighted by phase;
  - Wick rotation as trading waves for diffusion (python-fluids' "diffusion
    as imaginary-time Schrödinger");
  - the generating functional as a moment-generating function;
  - Legendre transform as changing from a "source knob" to a "field
    knob";
  - counterterms as recalibrating an instrument;
  - running couplings as a zoom lens;
  - Wilson's RG as coarse-graining a photograph pixel block by pixel
    block;
  - universality as different metals boiling alike;
  - the effective potential as the true landscape after averaging the
    shaking;
  - ghosts as bookkeeping that cancels unphysical polarizations;
  - asymptotic freedom as anti-screening;
  - anomalies as a symmetry lost in the measure;
  - the lattice as a crystal of spacetime.
- **Canonical references** (cite only what you are sure of):
  - M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field
    Theory*, Addison-Wesley, 1995;
  - J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, Oxford
    University Press;
  - K. G. Wilson and J. Kogut, "The renormalization group and the ε
    expansion", Physics Reports, 1974;
  - S. Coleman, *Aspects of Symmetry*, Cambridge University Press, 1985;
  - J. Cardy, *Scaling and Renormalization in Statistical Physics*,
    Cambridge University Press, 1996;
  - I. Montvay and G. Münster, *Quantum Fields on a Lattice*, Cambridge
    University Press, 1994;
  - M. Srednicki, *Quantum Field Theory*, 2007;
  - A. Zee, *Quantum Field Theory in a Nutshell*;
  - the original papers in THEORY.md's Further reading.

## Chapters (exact titles; file names)
- 00-introduction.md: Introduction
- 01-path-integrals.md: Chapter 1 — Path Integrals for Fields
- 02-euclidean-lattice.md: Chapter 2 — Euclidean Field Theory and Statistical Mechanics
- 03-generating-functional.md: Chapter 3 — Perturbation Theory from the Generating Functional
- 04-loops-regularization.md: Chapter 4 — Loops, Divergences and Regularization
- 05-phi4-renormalization.md: Chapter 5 — Renormalization of φ⁴ Theory
- 06-renormalization-group.md: Chapter 6 — The Renormalization Group
- 07-critical-phenomena.md: Chapter 7 — Critical Phenomena and Universality
- 08-effective-potential.md: Chapter 8 — The Effective Potential and Symmetry Breaking
- 09-gauge-theories.md: Chapter 9 — Gauge Theories, Ghosts and BRST
- 10-asymptotic-freedom.md: Chapter 10 — Asymptotic Freedom and Running in QCD
- 11-anomalies-instantons.md: Chapter 11 — Anomalies, Instantons and Topology
- 12-lattice-field-theory.md: Chapter 12 — Lattice Field Theory
