## Summary

This PR adds the textbook for **quantum-field-theory**, *An Introduction to Quantum Field Theory*. It is an Introduction and 12 chapters in `quantum-field-theory/book/`: 149,221 words, typesetting to **327 A4 pages**. It was written with the course-book skill. THEORY.md is the outline; the course module `qft.py` and the notebooks are the material.

- **Every number is checked:** each chapter has a self-checking program, `book/examples/chNN.py`. It imports `qft` and checks every number and every quoted output against an independent value.
- **Course exercises:** every exercise in THEORY.md is in the book, either as a worked Example or as an Exercise with a full, checked answer.
- **Callbacks:** the book cites the quantum mechanics book (#25) and the advanced quantum mechanics book (#26) section by section.

## Verification

- `make -C quantum-field-theory book-check`: 12/12 chapters pass. Every `text` block is verbatim program output.
- `make -C quantum-field-theory theory`: 239/239 checks pass, and `site/theory_check.py` passes.
- `python3 site/build.py`: 369 pages build with no broken links or anchors (strict).
- `python3 -m unittest discover -s site/tests`: OK.
- `python3 site/pdf.py quantum-field-theory`: 327 pages.

## Proofreading

Three independent proofreaders read the book: A front to back, B back to front, C from the middle. They made 25, 27 and 29 findings and cross-reviewed each other's. All findings were accepted except one, which both other readers rejected. The fixes were applied in three file ranges. The main ones:

- **Signs and factors:**
  - Δp at the Compton wavelength is m/2.
  - The Bhabha crossing factor is η.
  - The crossed reaction is named e⁻μ⁺ → e⁻μ⁺.
  - e = −|e| is used consistently in the Mott amplitude.
  - The Noether-current sign is tied to the e^{−iα} rotation of Chapter 2.
- **Electroweak:** the m_W rise from Δr is stated with the on-shell sin²θ_W, solved together with m_W. The text notes that a fixed 0.2311 would lower m_W instead.
- **Numerics:**
  - Example 12.6 prints a rounding bound in place of its noisy rows.
  - Example 3.3 now distinguishes the overlap from its square.
  - The best partial sum is labelled S₁₅.
- **Consistency:** every in-book cross-reference is now a link, and the Further-reading entries are in one citation format.

## Errors found in the course text

The book states the correct versions. The course files are unchanged; fixing them needs a go-ahead.

- **`qft.mode_propagator(..., "feynman")` bug for ε < 0:** it takes the principal root of ω² − iε, which grows with |t|. The fix is to take the root with Im w < 0, so that one formula is right for both signs. The notebook's "Try this" invites ε < 0.
- **`qft.mode_propagator_numeric` is unreliable at ε ≤ 1e-4:** SciPy issues IntegrationWarnings, and at t = 1 it returns Im −0.58 instead of −0.42. DOCUMENTATION.md doesn't state the limit.
- **Smaller module issues:**
  - `boost_matrix(η)` is the passive boost for an observer moving at −v, which is undocumented.
  - `dirac_bar` always uses the Dirac-representation γ⁰.
  - `two_body_phase_space_mc` defaults to seed 1, while THEORY's numbers use seed 5.
  - `phi4_optimal_truncation` returns S₁₄, while THEORY quotes N = 15.
- **THEORY.md imprecisions:**
  - **Ch 2:** the sign of the Noether current.
  - **Ch 3:** the next Casimir lattice term needed for 1e-9 accuracy.
  - **Ch 7:** "no faithful" finite-dimensional unitary representation.
  - **Ch 8:** the surface-term argument.
  - **Ch 9:** the massless formula falls short by r(1 + cos²θ).
  - **Ch 11:** "one event in five" is first order only; resummed, it is 0.149.
  - **Ch 12:** the Ginzburg–Landau coherence length is √2/m_h.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
