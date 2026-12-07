# Applied fixes, proofreader B — files 05–08 (and ch05–ch08.py)

No commits. Other files untouched.

## 05-phi4-renormalization.md
- A-6 = B-19 = C-28 → §5.2.1 after Example 5.7 (line ~259): "[§5.3.2](#532-momentum-subtraction-…)" became plain text "the quantum field theory book, §5.3.2, counted symmetry factors…".
- C-29 → after Example 5.5 (line ~181): "The MS-bar mass changes by 0.7% …, the physical mass by 0.005%" became "The MS-bar mass squared changes by 0.7% …, the physical mass squared by 0.005%". The numbers are unchanged and already printed and checked.
- A-22 → Further reading: added "M. Aizenman, *Proof of the triviality of φ⁴_d field theory and some mean-field features of Ising models for d > 4*, Physical Review Letters, 1981." before the Aizenman–Duminil-Copin entry.
  - Verified with the print-book assembler (B-work/cites.py, which calls `ssg.book.assemble`).
  - "Aizenman (1981)" in Ch 5, Ch 6 and Ch 7 now cites [33], the 1981 entry; "Aizenman and Duminil-Copin (2021)" cites [34].

## 06-renormalization-group.md
- C-30 → §6.1.1 (line ~164): the link "[Chapter 5](…#531-minimal-subtraction-and-ms-bar)" now targets `#532-momentum-subtraction-and-scheme-independence`, because the MOM coupling is defined in §5.3.2.
- A-21a → line ~232: rewrapped so that `λ_a = 1/(2 − 0.0949886) = 0.524931` is one code span.
- A-21a → Ex 6.27 (line ~1539): rewrapped so that `r(t) = r₀e^{−2t}(λ(t)/λ₀)^{1/3}` is one code span.
- C-4 → after Example 6.3 (line ~300): "the mass has grown less than threefold" became "the squared mass has grown less than threefold (the mass by 1.65)". 1.65 = √2.71236, from the printed column.
- C-5 → §6.2.2 (line ~630): "Their ratio `1/(1 − x²)` is small for `x ≪ 1`" became "is close to 1 for `x ≪ 1`".
- C-3 → §6.2.3 (line ~795): "and lattice simulations ([Chapter 12](…)) saw it long before" became "and lattice simulations of the 1980s saw it long before". This is C's second option, dropping the link; I chose it over the longer variant to stay within the word limit.
- C-1 (B's AMEND, as decisions.md chose) → after Example 6.17 (line ~1052).
  - "a finite step changes only coefficients beyond the first, which are scheme dependent anyway (§5.3.2)" became "It is of two-loop order: a finite step shifts the `λ³` coefficient, which [§5.3.2](…) shows is the same in every scheme, by `b² ln 2`; the shift vanishes as the step shrinks."
  - ch06.py: added a CHECK (no new output line, so the quoted block is unchanged) that one shell's effective flow has λ³ coefficient shift b² ln 2: `(1/λ' − 1/λ)/ln2 − b)/λ → b² ln 2` at λ = 1e-3, tolerance 2e-3.
- B-18 → §6.4.1 (line ~1319): "The `[g]` of §6.3 are these eigenvalues" became "are these RG eigenvalues `y` (minus the eigenvalues of `M`)".
- A-7 = B-16 = C-2 → Ex 6.21 answer (line ~1248): "by a factor of the weak coupling `g ≈ 0.65`" became "by the factor `g/2^{5/4} ≈ 0.27`, with `g ≈ 0.65`".

## 07-critical-phenomena.md
- A-10 = B-13 = C-7 (bare references), each turned into a link:
  - line 7: §7.1 (`#71-…`), §7.2 (`#72-…`), §7.3 (`#73-…`), §7.4 (`#74-universality-and-the-ε-expansion`), and "Chapter 6" → `06-…#642-the-wilsonfisher-point-and-universality`.
  - line 9: §7.4 and "Chapter 6" → `#641-…`.
  - line 33: "returns in Section 7.3" → [§7.3.2](#732-the-migdalkadanoff-approximation).
  - line 35: (Section 7.2) → [§7.2].
  - line 61: "in the sense of Chapter 6" → [§6.3.2](06-…#632-relevant-irrelevant-and-marginal).
  - line 158 → [§7.3.3](#733-fixed-points-and-universality).
  - lines 186 and 818 → [§7.4].
  - line 856: "the one-loop flow of Chapter 6" → [§6.4.2](06-…#642-…).
  - The "Section 7.k" wording became "§7.k".
- A-11 = B-17 (kept `b`, as decisions.md says):
  - line ~590, first use in §7.3: "Every RG step with scale factor `b` (the `s` of [§6.3.1](06-…#631-integrating-out-a-momentum-shell), where `b` is the one-loop coefficient) has …".
  - line ~780: "where the flow was continuous with `b = e^{−Δt}`" became "where the flow was continuous, with rescaling factor `s = e^{ℓ}` (`ℓ = −Δt`)".
  - I put the sentence at the first use in §7.3, as A-11 and B-17 specify, not at the "zooming by b" of §7.1.2.
- B-14 = A-21b = C-8a, distance vs mass parameter:
  - line ~400: "and at `r = 0` the Coulomb law `G ∝ r^{−(d−2)}`" became "and at the critical point (`r = 0`) the Coulomb law `G(x) ∝ |x|^{−(d−2)}`".
  - line ~418: "`G ∝ r^{−(d−2)}`" became "`G(x) ∝ |x|^{−(d−2)}`".
- A-8 = B-12 = C-6 → after Example 7.29 (line ~1010): "is three times the error" became "is about five times the error". 0.018875/0.003557 = 5.31, from printed values.
- C-8b → after Example 7.28 (line ~994): "`β = 1/3` is within 2% of 0.3265" became "is about 2% above 0.3265".
- A-9 = B-15 → line ~1010: "(Kos, Poland, Simmons-Duffin and Vichi)" became "(… Vichi 2016)".
  - Further reading: added "F. Kos, D. Poland, D. Simmons-Duffin and A. Vichi, *Precision islands in the Ising and O(N) models*, Journal of High Energy Physics, 2016."
  - The print assembler now cites it as [41].
- Word count: I trimmed 9 words of prose in the opening paragraph ("… by Monte Carlo and compares it with Onsager's solution; here we ask why the exponents take the values they do" became "… by Monte Carlo; here we ask why the exponents take their values"). The checker shows 12 605 words; the excess over 12 500 is the 13 new link URLs, which the checker counts. Prose excluding URLs and code changed by +34 words, of which 22 are the new Further-reading entry.

## 08-effective-potential.md
- C-9 (B's AMEND, as decisions.md chose) → §8.1.1 (line ~61): "the sum of all 1PI graphs" became "apart from the free term `½m²φ²`, it is *minus* the sum of all 1PI graphs with vertices `−λ` (the sign of [§3.3.2](03-…#332-one-particle-irreducibility))".
- Dim-reg decision (Ch 8 must say once that it uses Ch 4's convention) → §8.1.2 (line ~186): "Now regulate `V₁` dimensionally, in `d = 4 − 2ε` as in [Chapter 4](04-…#422-dimensional-regularization), not the `d = 4 − ε` of [Chapters 5](05-…) to [7](07-…)."
- B-10 = A-13 = C-11 (bare references):
  - line ~237: "Chapter 11" → [Chapter 11](11-…#111-the-axial-anomaly).
  - line ~858: "Chapter 11" → [Chapter 11](11-…#1113-the-anomaly-in-the-measure).
- A-15 → §8.2.1 (line ~374): after `D_μ = ∂_μ + ieA_μ` added "(the sign of `e` is irrelevant here; only `e²` enters)".
- B-9 = C-10 (mixing entropy):
  - line ~757: "the entropy of mixing two species in proportions `(1 ± φ_c)/2`" became "the entropy lost by fixing the proportions at `(1 ± φ_c)/2` instead of ½ : ½, `ln 2 − S_mix`, with `S_mix` the entropy of mixing".
  - Example 8.24 lead-in: "with the mixing entropy" became "with the lost mixing entropy".
  - Ex 8.16 answer: "the mixing entropy reaches `ln 2 = 0.693`, the entropy of one choice out of two" became "the whole mixing entropy `ln 2 = 0.693` of the symmetric state is lost: the cost of one choice out of two".
  - ch08.py: the output label of Example 8.24 is now "N Gamma gap -> lost mixing entropy …", re-pasted in the chapter's text block. The Ex 8.16 print label became "lost mixing entropy at 0.9" (not quoted in the chapter).
  - ch08.py: added CHECK `ln 2 + p ln p + (1−p) ln(1−p) = gap value` at p = 0.75, tolerance 1e-12.
- A-14 → line ~771: dropped the parenthetical "(the computational-physics book, §10.3.2)". That section, Onsager's exact solution, does not discuss domains or intermediate magnetization.
- Word count: trimmed 26 words of prose.
  - "The ring integral (`loop_integral_radial`, by quadrature) and the derivative of the MS-bar formula agree with the closed form." became "The ring integral (`loop_integral_radial`) and the MS-bar derivative agree with the closed form."
  - Removed two notebook pointers: "The notebook plots the ratio against `e` over a wider range." and "The notebook plots the three curves on top of each other."
  - The checker shows 12 510; the excess is link URLs.

## Verification
- `make -C quantum-field-dynamics book-check CH=N`: all of 5, 6, 7 and 8 report "ok", 0 failed. Word counts: 12 500, 12 500, 12 605, 12 510.
- `python3 site/build.py --out …/proof/site-fix-B`: built 394 pages with no anchor errors.
- Print-book assembly (`ssg.book.assemble`, B-work/cites.py): no broken links.
- A scan of 05–08 for bare "Chapter N", "§N.k", "Section N.k" and "Sub chapter N.k" finds only headings, sister-book citations and "the Chapter 5 block of `qfd.py`", which is a module reference.

## Note on a decisions.md clause outside my files (for C / the coordinator)
- C-17's Madras–Sokal half was withdrawn on the ground that THEORY.md's Further reading is merged into the bibliography. That ground is false for a course with book chapters.
  - `site/ssg/book.py` `assemble()`: "With book chapters, THEORY.md is not printed and each chapter lists its own reading", so `bib.load_further_reading(theory)` runs only `if not chapters`.
  - Checked with B-work/cites.py: in the assembled book, Ch 12's "Madras and Sokal (1988)" gets no citation number, and no Madras–Sokal entry exists in the bibliography.
  - Ch 12 (C's file) still needs "N. Madras and A. D. Sokal, …, Journal of Statistical Physics, 1988." in its Further reading. I did not touch Ch 12.

SKIPPED: none.
