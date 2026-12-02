# Applied fixes — proofreader C (files 09, 10, 11, 12 and ch09.c–ch12.c)

- B-6 → 09-information-theory.md §9.4.3 (line ~1527) → callback to Example 8.12 now says anticorrelation made block means less noisy than σ/√n; positive correlation (§10.4.1) makes them noisier.
- C-8 (= A-17) → 10-ising.md §10.1.2 lines 173 and 189 → "κε, with ε the unit roundoff" → "κu, with u the unit roundoff"; single precision "ε ≈ 6×10⁻⁸" → "u = 2⁻²⁴ ≈ 6×10⁻⁸".
- C-9 → 10-ising.md §10.3.3 line 591 → "waves shorter than `h`" → "shorter than `2h`" (matches §1.3.2).
- C-10 (= A-21 = B-5) → 10-ising.md after Example 10.10 line 394 → "within their errors" → "to within about two standard errors".
- A-18 → 11-quantum-stationary.md Exercise 11.27 (line ~852–856) → "about 20 points per wavelength" → about 60 (θ²/12 = 10⁻³ ⇒ θ ≈ 0.11, 57 points; ~6000 grid points); question now says "relative accuracy of 10⁻³". ch11.c exercise section prints and CHECKs 57.4 ppw and ~5700 points.
- B-22 → 12-quantum-dynamics.md line 3 → "mean energy `E = 2` … exactly its own energy" → "central energy `k₀²/2 = 2` (mean energy 2.03, Example 12.9) … its central energy". (The Introduction's wording is A's file.)
- B-3 (= A-20 bullet 1 = C-12 bullet 1) → 12-quantum-dynamics.md line 137 → B-3 wording: "10⁻¹⁶ in amplitude (10⁻³² in squared norm) … 106 doublings, a factor 2^{106} ≈ 10³², bring that to order one".
- C-11 → 12-quantum-dynamics.md Exercise 12.14 answer (line ~451) → "× 0.0098" → "× 0.0099" (E = 2, Δt = 0.1, as the program uses). ch12.c exercise section now prints 1 − 1/1.01 = 0.0099 and 20·v(k₀)·0.0099 = 0.393 and CHECKs both (tolerance 1e-5 on 0.0099).
- B-1 → 12-quantum-dynamics.md Example 12.13 (lines ~577 and ~589) → states that the errors are L² distances ‖ψ − ψ_ref‖ against the same method; the FD-error sentence now says the spatial error cancels from the errors and the factor 35 and shows only in CN's ⟨x⟩ against 2 cos 1.
- B-2 → 12-quantum-dynamics.md Exercise 12.25 answer (line ~784) → "one `k` spacing from 3.724" → "within one `k` spacing (0.031) of 3.724".
- B-4 (= C-12 bullets 2–3 = A-20 bullets 2–3) → 12-quantum-dynamics.md → blank line inserted before "**Example 12.8**" (line ~344) and before "### 12.3.1" after the comparison table (line ~478).
- A-20 bullet 4 (spelling) → ch12.c lines 252, 517, 848 "tunneling" → "tunnelling"; output blocks of Examples 12.8 and 12.19 re-pasted to match ("main.c's tunnelling run", "main.c tunnelling setup").

## Not applied here (text lies in other agents' files)
- A-19: text is in 02-linear-algebra.md (A's file); ch12 Exercise 12.10 already agrees with A's fix, so nothing to change in ch12.
- B-22 Introduction part: 00-introduction.md (A's file).
- C-20: REJECTED per decisions.md (and in Ch. 5, B's file).
No accepted finding in files 09–12 was skipped.

## Verification
- make -C computational-physics book-check CH=9:  ok, 12467 words, 21 checked outputs, 1/1 pass
- CH=10: ok, 12433 words, 24 checked outputs, 1/1 pass
- CH=11: ok, 12430 words, 19 checked outputs, 1/1 pass
- CH=12: ok, 12515 words (book_check notes target 11500–12500; within decisions.md's 11,000–12,600), 20 checked outputs, 1/1 pass
- python3 site/build.py --out …/scratchpad/site-fix-C: exit 0, 136 pages, no warnings/errors in the log.
