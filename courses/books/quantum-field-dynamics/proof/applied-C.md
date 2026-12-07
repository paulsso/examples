# Applied fixes, C (files 09–12, ch09.py, ch12.py)

Verification:
- `make -C quantum-field-dynamics book-check CH=9/10/11/12` gives ok for all four, 0 failed (outputs: 28/26/29/28).
- `python3 site/build.py --out proof/site-fix-C` built with no broken link or anchor.
- links.py over 09–12 finds no bare in-book reference left. What remains is sister-book references, the "Chapter N block of `qfd.py`" module references, Peskin–Schroeder's "Section 16.5", and the heading "… Compared with Chapter 4", which cannot carry a link.
- Word counts (checker): 09 11798, 10 12592, 11 12505, 12 12073. Ch 10's prose grew by 3 words (12313 → 12316 with link URLs removed); the excess over 12 500 is link URLs, which the decisions allow.
- Citations: I assembled the print HTML (ssg.book.assemble) and checked the autocite numbers. "Lüscher (1998)" → [79], the 1998 entry. "Lüscher (1982)" → [71], the 1982 entry. "Gross and Jackiw 1972" → [66], Gross–Jackiw. "Weinberg 1975" → [70], The U(1) problem. All are correct.

## Chapter 9
- C-12 (A's AMEND) → 09 line 443: "Faddeev and Popov used `G^a = …`" → "Take `G^a = …`" (no historical attribution).
- B-8 (A's AMEND, with C-16) → 09 line 867:
  - "carries an angle `θ_x`, the lattice `aA(x)`, as in [§12.1.2]" → "the lattice `−agA(x)` of [§12.1.2]";
  - "`θ_x → θ_x + α_{x+1} − α_x`" → "`θ_x → θ_x + α_x − α_{x+1}`";
  - holonomy "the lattice `∮A dx`" → "the lattice `−g∮A dx`", to match θ = −agA.
  - The stationarity condition sin θ_y = sin θ_{y−1} and the FP matrix are unchanged (re-derived: ∂F/∂α_y = sin θ_{y−1} − sin θ_y).
- B-8, program → examples/ch09.py `ring_brute_force`: docstring and gradient changed to the α_x − α_{x+1} convention. α → −α is a bijection, so the counts (6 and 12) are unchanged; the Ch 9 book-check passes with identical output.

## Chapter 10
- A-16 = B-7 = C-13 → 19 bare references linked:
  - line 5: [Chapter 9](#91);
  - line 7: [Chapter 12];
  - line 9: [Chapter 9];
  - line 17: [Chapter 9](#912);
  - line 26: [Chapter 9](#92);
  - line 28: [Chapter 9](#913);
  - line 176: [§5.4.1];
  - line 189: [Chapter 9](#931);
  - line 270: [Chapter 6](#621)'s;
  - line 278: "Sub chapter 10.4" → [§10.4];
  - lines 284, 335: "Section 10.4.1" → [§10.4.1](#1041-λ_qcd) (anchor checked with the site slugger);
  - lines 355, 754: "Section 10.4.3" → [§10.4.3];
  - line 446: "Sub chapter 10.3" → [§10.3];
  - line 638: "Section 10.2.1" → [§10.2.1];
  - line 644: [Chapter 12];
  - line 676: [Chapter 11](#113-instantons);
  - line 827: [Chapter 12].
- C-14 (= B-11, Ch 10 part) → line 9: "the convention of [Chapter 5] onward" → "the convention of Chapters [5]–[7] ([Chapter 8] uses [Chapter 4]'s `d = 4 − 2ε`)".
- A-17 → line 87: "all four known coefficients of pure Yang–Mills theory are positive" → "all four coefficients used here are positive for pure Yang–Mills theory". Line 434: "The four known coefficients grow quickly" → "The four coefficients the module uses grow quickly".

## Chapter 11
- C-15 = B-5 → line 7: "(§7.1.1 and §7.3.1)" → "(§7.1.1 and §7.3.1 for `γ⁵` and `ε`, §8.1.1 for `E` and `B`)". The QFT book's §8.1.1 line 23 defines F_{0i} = E^i.
- B-6 → line 909: "it is exactly an integer (Lüscher 1982)" → "it is exactly an integer; Lüscher (1982) showed how to define such a charge for SU(2) in four dimensions."
- A-21 (bullet 3) → "F F̃" → "FF̃" at lines 87, 121, 209 and 903 (4 places). The program's ASCII "F Ftilde" output is untouched.
- A-22 → Further reading: added "D. J. Gross and R. Jackiw, *Effect of anomalies on quasi-renormalizable theories*, Physical Review D, 1972." (after Witten) and "S. Weinberg, *The U(1) problem*, Physical Review D, 1975." (after 't Hooft).

## Chapter 12
- C-16 = B-1 → §12.1.2 and Exercise 12.3:
  - line 137: `U_μ(x) = e^{i a g A_μ(x)}` → `e^{−i a g A_μ(x)}`;
  - line 170: `U_p = exp(i a² g F_μν + O(a³))` → `exp(−i a² g F_μν + O(a³))`, with F still `… − ig[A,A]` (Ch 9);
  - line 177: `X = a²gF_μν` → `X = −a²gF_μν`, so Tr X² and everything after are unchanged;
  - line 218: continuum flux `g∫F₁₂ = 2πq` → `g∫F₁₂ = −2πq`, since θ_p = −a²gF₁₂ and Q = Σθ_p/2π; the action depends on q² only;
  - Exercise 12.3 (lines 222, 226): the link e^{−iagA}, `θ_p = −ag[…]`, first derivatives `−a²gF₁₂(c)`, `θ_p = −a²gF₁₂(c) + O(a⁴)`; 1 − cos θ_p is unchanged.
  - Unchanged and consistent: line 151 "A gauge transformation e^{iα(x)} shifts each link angle by α(x) − α(x + μ̂)", which now follows from A → A + ∂α/g. Ch 11's θ_μ rule is the same. No program uses the link exponent.
  - Verified: C-work/plaq_sign_fixed.py. log(U_p)/(−ia²g) → −ig[A₁, A₂] with residual 0.123, 0.063, 0.032 at a = 0.1, 0.05, 0.025. The U(1) link transforms as Ω(x)UΩ†(x+a) to 1e-8.
- B-2 → line 461: "Two cosines replace 128" → "Four cosines replace 128".
- B-3 → line 697: "its `τ_int` of 35 also shows that the short run's 33 was itself uncertain." → "its `τ_int` of 35 is close to the short run's 33, but the short run, with only 53 changes of `Q`, could not have established that value: its own statistical error is about half its size."
  - New check in examples/ch12.py after Example 12.22's CHECKs (nothing printed, so no output block changes): the Madras–Sokal relative error √(2(2⌈6τ⌉ + 1)/N) of the short run lies in (0.4, 0.6). It passes (≈ 0.52).
- B-4 → line 561: the display ends with ","; the next sentence "This rises to a **plateau**" → "which rises to a **plateau**".
- B-6 (Ch 12 part) → line 204: "for *any* configuration (Lüscher 1982): each link" → "for *any* configuration: each link". The attribution is now made correctly in Ch 11 §11.4.3, which this section links.
- A-18 = C-17 (Lüscher half) and A-22 → Further reading: added "M. Lüscher, *Exact chiral symmetry on the lattice and the Ginsparg–Wilson relation*, Physics Letters B, 1998." after Neuberger 1998.

## Not applied
- SKIPPED: A-22's "possible" Nielsen item. No fix was proposed, and none is possible in the text. The assembled HTML confirms the clash: "Nielsen and Ninomiya (1981)" (Ch 11 line ~181, Ch 12 line ~882) and "(Nielsen 1981)" (Ch 10, the spin-effect paragraph) each print "[76] [58]", the Nielsen–Ninomiya NPB 1981 entry AND N. K. Nielsen's AJP 1981 entry. autocite's pattern `Nielsen … 1981` (≤ 80 characters, no `.;[]` between) matches both works at every mention, and no correct author–year wording avoids it. This needs a fix in site/ssg/book.py (for example, match the second author too when an entry has one), which is outside my files. I'm reporting it to the coordinator.
- No clause of decisions.md proved wrong for files 09–12.
