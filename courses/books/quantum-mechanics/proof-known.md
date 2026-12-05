# quantum-mechanics book: things already known to check (for the proofreaders)
- Ch 8 writes references to its own sections as plain text ("Section 8.3.1"); the convention is a Markdown link for every reference to the book. Check all chapters for unlinked §/Section/Chapter references.
- Ch 1 says "Rayleigh 1900, with the factor corrected by Jeans in 1905"; THEORY.md says Rayleigh 1900 alone — check other chapters (Intro) use the corrected attribution.
- Intro: chapter roadmap entries are plain "Chapter N" except 06 and 11; run ~/scratch/qc/books/quantum-mechanics/intro/linkify_roadmap.py quantum-mechanics/book once all chapters exist.
- Ch 5 (~line 1067) says the grid Hamiltonian is "smaller on every state" — true for smooth potentials, false for a step (Ch 4, Example 4.20); check it is not generalized.
- Ch 2 refers to "Example 1.21" (100 eV electron) in plain text — check the number still matches Chapter 1.
- Ch 4 links Chapter 5 only as a whole chapter; anchors into Chapters 2, 3, 6, 12 may have changed while writers worked — the final site build verifies.
- Ch 4 quotes some root-finding energies to 10 significant digits (as THEORY.md does) — acceptable.
- Ch 10 Example 10.20 quotes 'garbage' eigenvalues (e.g. −3.2e+04) from LAPACK bisection — platform/LAPACK-dependent output in a quoted block; consider printing only the bound (error > 1 hartree) instead.
