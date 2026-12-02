# Fixes applied by B (files 05–08, ch05.c–ch08.c)

## 06-coupled-systems.md / ch06.c
- A-10 = B-8 = C-21 → 06 line 332: area coefficient `(π/3)E²` → `(π/6)E²`.
- A-12 = B-9 → 06 line 273 (Ex. 6.5): `x_{n+1} = −10⁻¹⁰` → `x_{n+1} = −10⁻¹⁰ x_n < 0`.
- C-22 → 06 line 400 (§6.2.3): replaced the "O(h⁵) defect … definite sign … O(t h⁴)" sentence with C-22's wording: O(h⁵) part averages out (bounded O(h⁴) wobble), sign-definite O(h⁶) part gives drift O(t h⁵); added a link to §3.2.2 and a mention of Exercise 5.3.
- C-22 → 06 line 421 (Ex. 6.9 question): "even though the drift per step is `O(h⁵)`" → "even though the defect per step is tiny".
- C-22 → 06 line 425 (Ex. 6.9 answer): "The local defects have the same sign…" reworded to refer to the sign-definite O(h⁶) part; "`∝ t h⁴`" → "`∝ t h⁵` (halving `h` divides the drift by about 32)". The new number 32 is printed and checked in ch06.c `exercise_answers` (RK4 in (q,p) from (0, ln 2) to t = 2000: h = 0.2 −6.202e-3, h = 0.1 −1.996e-4, ratio 31.1; CHECK 28 < ratio < 36).
- B-10 → 06 line 417: "(section 6.4.1 explains why)" → "(Section 6.4.1 …)".
- B-10 → 06 lines 33, 85, 451, 523, 555, 655, 687: nested citation parentheses "(Strogatz (2015))" etc. → "(Strogatz 2015)", "(van der Pol 1926)", "(Liénard 1928; Strogatz 2015)", "(Bogoliubov and Mitropolsky 1961)", "(Nayfeh and Mook 1979)", "(Abramowitz and Stegun 1964)", "(Guckenheimer and Holmes 1983)". The site's autocite regex (ssg/book.py, surname … year within 80 characters) matches both forms.

## 07-logistic-map.md / ch07.c
- A-16 → 07 line 7: "uses the same mathematics as the Ising model's critical exponents in Chapter 10" → "is the one-dimensional prototype of the renormalization-group theory of critical points, whose exponents Chapter 10 meets for the Ising model".
- A-16 → 07 line 589: "label the classes of critical phenomena in Chapter 10" → "label the universality classes of critical phenomena (the Ising exponents of Chapter 10 are those of one such class)".
- A-16 → 07 line 656: "plays the role of `T − T_c` in Chapter 10" → "… for the Ising model of Chapter 10, whose finite-size scaling uses `T − T_c` the same way (§10.3.3)" (link to #1033-finite-size-scaling).
- C-1 → 07 line 106 (Ex. 7.2): replaced "one more than the estimate, because the quadratic term slows the start" with C-1's wording (131.1 rounds up to 132 whole steps; the quadratic term makes no difference). ch07.c now also prints and checks the pure linear count (132) and the count from below x* (132).
- C-2 → 07 line 358 (Example 7.10): added "(the program uses `δ₃ ≈ 4.68`)".
- A-13 = B-7 = C-4 → 07 line 347: blank line inserted before "#### Newton's Method and the Extrapolated Guess".
- C-3 → 07 line 501 (Ex. 7.9): "should hold until `n ≈ 18`. That fits Example 7.13." → C-3's wording (degrades about five levels later, near n ≈ 17–18; δ₁₇ already off by 1.4×10⁻⁵, about four levels later than double). 1.4×10⁻⁵ is read from Example 7.13's printed table (4.669216 vs 4.669202) and is covered by the existing CHECK `ld_dev < 2e-5`.

## 08-lorenz.md / ch08.c
- A-15 = C-6 (C-6's fix) → 08 lines 557, 561 (Ex. 8.18): "Take `u ≈ 2.2×10⁻¹⁶`" → "`u ≈ 1.1×10⁻¹⁶`"; "`ε ~ u^{1/3} = 6.06×10⁻⁶`" → "`≈ 4.8×10⁻⁶`". ch08.c `exercise` line ~891 now prints cbrt(DBL_EPSILON/2) = 4.81e-06 and checks 4.8e-6 (was cbrt(DBL_EPSILON) = 6.06e-6).
- A-14 = C-5 → 08 line 773 (§8.4.1): "preturbulence (Kaplan and Yorke 1979; Yorke and Yorke 1979)" → "preturbulence, the name given in Kaplan and Yorke's 1979 paper *Preturbulence: a regime observed in a fluid flow model of Lorenz* (see also Yorke and Yorke 1979)"; Further reading: added "J. L. Kaplan and J. A. Yorke, *Preturbulence: a regime observed in a fluid flow model of Lorenz*, Communications in Mathematical Physics, 1979." (BOOKS.md form, italic title; decisions.md wrote it with quotes, which B-15/B-17 had flagged as non-standard). Caveat: the site's autocite (ssg/book.py) matches "Kaplan … 1979" for both Kaplan–Yorke entries, so the first mention (§8.3.3, the dimension) will carry both reference numbers; the in-text title at §8.4.1 makes the intended work unambiguous. Fixing that needs a change to site/ssg, outside my files.
- C-7 → 08 line 854: "within `10⁻³` of the QR spectrum" → "within about `10⁻³`".

## 05-pendulum.md / ch05.c
- No accepted finding has text in Chapter 5. C-20 (Ex. 5.3) is REJECTED per decisions.md; text left unchanged.

## Skipped
- None. (C-20 is rejected in decisions.md and was deliberately not applied.)

## Verification
- book-check CH=5: ok 05-pendulum.md 12401 words, 20 checked outputs; program 114 checks passed, 0 failed
- book-check CH=6: ok 06-coupled-systems.md 12511 words, 20 checked outputs; 132 passed, 0 failed
- book-check CH=7: ok 07-logistic-map.md 12544 words, 26 checked outputs; 150 passed, 0 failed
- book-check CH=8: ok 08-lorenz.md 12453 words, 24 checked outputs; 127 passed, 0 failed
- Word counts are within decisions.md's 11,000–12,600; 06 and 07 exceed book_check's soft target of 12,500 (a note, not a failure).
- python3 site/build.py --out …/scratchpad/site-fix-B: exit 0, "built 136 pages", no warnings in the log (anchors checked, including the new #1033-finite-size-scaling and #322-… links).
- Nothing committed.
