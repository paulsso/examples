# quantum-field-theory book: things already known to check (for the proofreaders)
- Intro: no chapter files existed when written — every "Chapter N" is plain text. Coordinator: once all chapters exist, run `python3 ~/scratch/qc/books/quantum-field-theory/intro/render.py ~/scratch/qc/books/quantum-field-theory/intro/draft-full.md <repo>/quantum-field-theory/book/00-introduction.md` (links every Chapter N to existing files; protects sister-book numbers), then rebuild the site.
- Conventions stated in the Intro: γ⁵ = iγ⁰γ¹γ²γ³, ε^{0123} = +1, Tr γ^μγ^νγ^ργ^σγ⁵ = −4iε^{μνρσ}; metric (+,−,−,−); ū u = 2m. Check every chapter uses them consistently.
- The sequel is called "a second course in quantum field theory" (not linked).
- Sign of e: Ch 10 follows Ch 9 §9.1.1 (e carries the electron's sign). Check every chapter (5–12) uses the same convention.
- Ch 10 names Chapters 3 and 7 in plain text (files didn't exist yet); link them.
- Ch 6 names Chapters 3, 4, 7 in plain text (files didn't exist yet); link them. Ch 6 quotes Peskin & Schroeder section numbers 4.5, 4.7, 10.2 from memory — verify.
- Ch 3 names Chapters 4, 7 in plain text and links Chapters 8, 11 only at chapter level; link exactly.
- Ch 12 Example 12.6: rows h = 1e-5 and 1e-6 of the step-size table print rounding noise (platform-dependent digits) — print a bound instead.
