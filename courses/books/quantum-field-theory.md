# Book parameters: quantum-field-theory (module `qft`)

- **Repository for this book:** `~/Projects/examples-wt/books-qft/` (branch
  `book-quantum-field-theory`). **Use this path everywhere the brief says
  `~/Projects/examples-wt/books`.**
- **Course:** `quantum-field-theory`, *An Introduction to Quantum Field
  Theory*. Module `qft.py`; notebooks in `quantum-field-theory/notebooks/`.
- **Book files:** `quantum-field-theory/book/NN-<slug>.md` and
  `quantum-field-theory/book/examples/chNN.py`.
- **Reader:** a first-year graduate student, or a strong final-year
  undergraduate.
  - They know quantum mechanics at the level of this series' advanced
    quantum mechanics book, including the Dirac equation and scattering
    theory.
  - They know special relativity with four-vectors, and classical
    mechanics in Lagrangian form.
  - THEORY.md is written for an expert. Take the same material at a pace
    this student can follow: derive the steps that THEORY.md skips.
- **Units and conventions:**
  - Natural units ħ = c = 1, with explicit conversions where numbers are
    quoted (ħc = 197.327 MeV·fm; 1 GeV⁻² = 0.3894 mb).
  - Metric (+, −, −, −).
  - State the γ-matrix representation, and the ε^{0123} sign wherever a
    trace with γ⁵ appears.
  - State normalizations of states and spinors (ū u = 2m, and so on).
- **Sister books** (cite in plain text, never linked). These are in the
  same repository; read the relevant chapter and cite exact sections:
  - "the quantum mechanics book, §N.k" (`quantum-mechanics/book/`);
  - "the advanced quantum mechanics book, §N.k"
    (`advanced-quantum-mechanics/book/`), the direct prerequisite, above
    all its Chapter 12 (Klein–Gordon and Dirac) and Chapter 6
    (scattering);
  - "the computational-physics book, §N.k" where useful.
  - The sequel, on path integrals, renormalization and the RG, is not
    written yet. Say "a second course in quantum field theory".
- **Analogies to draw on** (invent your own as well):
  - a field as a mattress of springs, and particles as its quanta;
  - normal ordering as setting the zero of a scale;
  - the Casimir effect as missing modes between two plates;
  - iε as a small friction that picks the causal direction;
  - Feynman diagrams as bookkeeping for Wick contractions;
  - cross section as the target area a dart sees;
  - spin–statistics and the exclusion principle;
  - gauge invariance as the freedom to choose a reference phase at each
    point;
  - vacuum polarization as dielectric screening;
  - the Higgs mechanism as a crowd slowing a celebrity, with its limits
    stated;
  - Goldstone bosons as rolling around the hat's brim.
- **Canonical references** (cite only what you are sure of):
  - M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field
    Theory*, Addison-Wesley, 1995;
  - M. D. Schwartz, *Quantum Field Theory and the Standard Model*,
    Cambridge University Press, 2014;
  - A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton
    University Press, 2010;
  - S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge
    University Press, 1995;
  - M. Srednicki, *Quantum Field Theory*, Cambridge University Press,
    2007;
  - D. Tong, *Lectures on Quantum Field Theory* (cite only as lecture
    notes, by author and year, if at all);
  - F. Mandl and G. Shaw, *Quantum Field Theory*, Wiley;
  - the original papers in THEORY.md's Further reading.

## Chapters (exact titles; file names)
- 00-introduction.md: Introduction
- 01-why-fields.md: Chapter 1 — Why Fields: Relativity, Causality and Natural Units
- 02-classical-fields.md: Chapter 2 — Classical Field Theory and Noether's Theorem
- 03-canonical-quantization.md: Chapter 3 — Canonical Quantization of the Free Scalar Field
- 04-propagators.md: Chapter 4 — Causality, Propagators and the Feynman iε
- 05-feynman-diagrams.md: Chapter 5 — Interacting Fields, Wick's Theorem and Feynman Diagrams
- 06-scattering.md: Chapter 6 — Scattering: The S-Matrix, LSZ and Cross Sections
- 07-dirac-field.md: Chapter 7 — The Dirac Field
- 08-photons.md: Chapter 8 — The Electromagnetic Field and Photons
- 09-qed-tree-level.md: Chapter 9 — Quantum Electrodynamics at Tree Level
- 10-compton-mott-bhabha.md: Chapter 10 — More QED Processes: Compton, Mott and Bhabha
- 11-running-alpha.md: Chapter 11 — Radiative Corrections: Loops, Regularization and Running α
- 12-symmetry-breaking.md: Chapter 12 — Symmetry Breaking: Goldstone Bosons and the Higgs Mechanism
