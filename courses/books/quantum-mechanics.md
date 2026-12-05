# Book parameters: quantum-mechanics (module `qm`)

- **Course:** `quantum-mechanics`, *An Introduction to Quantum Mechanics*.
  Module `qm.py`; notebooks in `quantum-mechanics/notebooks/`.
- **Book files:** `quantum-mechanics/book/NN-<slug>.md` and
  `quantum-mechanics/book/examples/chNN.py`.
- **Reader:** a second-year undergraduate in physics or engineering. They
  know calculus, ordinary differential equations, linear algebra
  (eigenvalues, complex vectors), introductory mechanics and
  electromagnetism, and basic Python. **No prior quantum mechanics.**
  THEORY.md is written for an expert; the book takes the same material at
  a pace this student can follow.
- **Units:** SI where the course uses constants; ħ = m = 1 model units in
  the grid calculations, as the module's docstrings say; atomic units
  (hartree, a₀) for hydrogen and helium. State which at each use.
- **Sister books** (cite in plain text, never linked):
  - "the computational-physics book, §11.2" (its quantum chapters 11–12
    cover stationary states and wave-packet dynamics in C);
  - "the C book, §N.k" where useful.
  - Later books in this series (advanced QM, QFT) are not written yet. Say
    "a second course" instead of citing them.
- **Analogies to draw on** (invent your own as well):
  - a guitar string's harmonics for standing waves in a box;
  - a Fourier trade-off between a short drum hit and a pure tone, for
    uncertainty (python-audio's Gabor limit);
  - tunnelling as frustrated total internal reflection;
  - a spinning top's precession for Larmor;
  - the Bloch sphere as a globe;
  - the Pauli principle as seats in a theatre;
  - Bell correlations as two gloves in boxes, and why that picture fails.
- **Canonical references** (cite only what you are sure of):
  - D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum
    Mechanics*, 3rd ed., Cambridge University Press, 2018;
  - J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed.,
    Cambridge University Press, 2020;
  - C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Wiley;
  - R. Shankar, *Principles of Quantum Mechanics*, 2nd ed., Springer, 1994;
  - L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic
    Theory*;
  - the original papers THEORY.md's Further reading lists (Planck, de
    Broglie, Bell, CHSH, …).

## Chapters (exact titles; file names)
- 00-introduction.md: Introduction
- 01-planck-and-photons.md: Chapter 1 — Why Quantum: Planck, Photons and de Broglie Waves
- 02-schrodinger-equation.md: Chapter 2 — The Wave Function and the Schrödinger Equation
- 03-uncertainty.md: Chapter 3 — Observables, Operators and Uncertainty
- 04-square-wells.md: Chapter 4 — Square Wells and Bound States
- 05-harmonic-oscillator.md: Chapter 5 — The Harmonic Oscillator
- 06-tunneling.md: Chapter 6 — Scattering in One Dimension: Steps, Barriers and Tunneling
- 07-two-level-systems.md: Chapter 7 — Dirac Notation and Two-Level Systems
- 08-spin.md: Chapter 8 — Spin One-Half
- 09-angular-momentum.md: Chapter 9 — Angular Momentum in Three Dimensions
- 10-hydrogen.md: Chapter 10 — The Hydrogen Atom
- 11-approximation-methods.md: Chapter 11 — Approximation Methods: Perturbation Theory and the Variational Principle
- 12-entanglement-and-bell.md: Chapter 12 — Identical Particles, Entanglement and Bell's Theorem
