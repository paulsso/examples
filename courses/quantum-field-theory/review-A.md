# quantum-field-theory — reviewer A findings (THEORY.md)

Scripts: ~/scratch/qc/quantum-field-theory/review-A/ (verify1.py, links.py, theory_out.txt).
All derivations redone; every quoted block verbatim in a fresh run (244/244); 62 anchors resolve; 38 references checked.

A-1 [4 error high] Ch 10 (~1792–1795): "the companion first chapter of the introductory course has the history" of Compton scattering — quantum-mechanics/THEORY.md never mentions Compton. Fix: drop the callback (decision: drop it).
A-2 [4 error high] Ch 9 worked example (~1690): "spinors u(p, s), v(p, s) of the advanced course (Chapter 12 there)" — that chapter has no plane-wave spinors. Fix: "… of [Chapter 7](#chapter-7--the-dirac-field)".
A-3 [2 error high] Ch 5 Exercise 1 and answer (~1032, ~1044): "192 of the 4!²·2! = 1152 contractions" — there are 9!! = 945 contractions (worked example prints 945). Fix: "192 of the 9!! = 945 contractions, so S = 4!²·2!/192 = 6."
A-4 [2 imprecise high] Ch 5 (~1028) and program label: "first-order term, 4.4 % off" — 0.0439 is absolute; relative is 4.8 % (S₁ = 0.875 vs Z(1) = 0.91892). Fix: "off by 0.044 (4.8 %)" in text and theory_examples.py label (re-paste output).
A-5 [1 imprecise medium] Ch 9 (~1668) and Ex 5 answer: "The one seen near the Z pole comes from γ–Z interference" — interference vanishes at √s = M_Z. Fix: "Below the Z pole the asymmetry comes from γ–Z interference; on the pole itself the interference vanishes and the small asymmetry left comes from Z exchange alone."
A-6 [1 imprecise medium] Ch 1 (~119): "Newton and Wigner (1949) showed that no position operator … avoids this" — they constructed it; no-go is Hegerfeldt's. Fix: "constructed the natural position operator; its localized states have tails of size 1/m, and Hegerfeldt (1974) proved…".
A-7 [1 imprecise medium] Ch 7 (~1296): "Pauli (1940) proved the general statement" — free fields only. Fix: add "for free fields".
A-8 [1 imprecise high] Ch 8 (~1507): "measured by Lamoreaux (1997)" — sphere–plate; parallel plates: Bressi et al., PRL 88, 041804 (2002) (details less certain). Fix: say Lamoreaux measured sphere–plate (proximity-force form); optionally mention Bressi et al. (2002) for plates.
A-9 [2 imprecise high] Ch 1 (~130): "about 190 m_e" — answer 4 and program give 193. Fix: "about 193 m_e".
A-10 [1 imprecise medium] Ch 4 (~804): "the sign of ε alone decides" → "the placement of the iε alone decides".
A-11 [1 imprecise high] Ch 7 (~1346): "The non-unitarity is exactly sinh η" → "The largest entry of S†S − 1 is exactly sinh η".
A-12 [1 imprecise high] Ch 2 (~265–270): "unit masses … springs of stiffness 1/a²" — the L shown, aΣ[…], has masses a, springs 1/a, on-site stiffness a·m². Fix: reword to match.
A-13 [2 imprecise high] Ch 3 (~585): "The fourth level differs in the sixth decimal because…" — truncation error is 1.27e-7; digit flips because of rounding boundary. Fix: "has the largest truncation error, 1.3 × 10⁻⁷, enough to flip the last printed digit".
A-14 [1 imprecise high] Ch 11 (~2055): "A muon or tau loop inside the vertex" → "A muon or tau vacuum-polarization loop on the vertex's internal photon".
A-15 [5 typo high] Further reading (~2360–2361): Casimir 1948 appears twice. Delete one.
A-16 [6 typo high] Further reading: 't Hooft–Veltman first, out of order; Gell-Mann–Low 1954 before 1951. Fix ordering.
A-17 [6 typo high] Whole file: Ch 1–4 plain Unicode math vs backticks in 5–12; test sketches `course.` (1–4) vs `qft.` (5–12), prose of 9–12 says `course.`; Lagrangian `L` (Ch 7–8) vs `ℒ`; Ch 9 sketch uses Fraction, m_e, m_mu undefined.
A-18 [6 typo medium] Ch 4 (~699): "the e^{−mr} tail of Chapter 1, undamped" — unclear.
A-19 [6 typo medium] Ch 12 (~2262): "the Pauli matrices of the core" — "core" undefined for the reader (say "of qft.py's shared core" or "the Pauli matrices σ").
A-20 [6 typo high] Ch 2 (~394): "for all 2000 steps" — dt = 0.02 run has 1000 steps. Fix: "at every step of both runs".
A-21 [6 typo high] Ch 9 (~1716): "falls short by a similar amount" — 1.5e-4 vs 7.1e-5 excess. Fix: "about twice that".
