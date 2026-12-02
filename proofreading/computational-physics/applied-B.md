# Fixes applied by B (files 05–08, ch05.c–ch08.c)

## 06-coupled-systems.md / ch06.c
- A-10 = B-8 = C-21 → 06 line 332: area coefficient `(π/3)E²` → `(π/6)E²`.
- A-12 = B-9 → 06 line 273 (Ex. 6.5): `x_{n+1} = −10⁻¹⁰` → `x_{n+1} = −10⁻¹⁰ x_n < 0`.
- C-22 → 06 line 400 (§6.2.3): replaced the "O(h⁵) defect … definite sign … O(t h⁴)" sentence with C-22's wording: O(h⁵) part averages out (bounded O(h⁴) wobble), sign-definite O(h⁶) part gives drift O(t h⁵); added a link to §3.2.2 and a mention of Exercise 5.3.
- C-22 → 06 line 421 (Ex. 6.9 question): "even though the drift per step is `O(h⁵)`" → "even though the defect per step is tiny".
- C-22 → 06 line 425 (Ex. 6.9 answer): "The local defects have the same sign…" reworded to refer to the sign-definite O(h⁶) part; "`∝ t h⁴`" → "`∝ t h⁵` (halving `h` divides the drift by about 32)". The new number 32 is printed and checked in ch06.c `exercise_answers` (RK4 in (q,p) from (0, ln 2) to t = 2000: h = 0.2 −6.202e-3, h = 0.1 −1.996e-4, ratio 31.1; CHECK 28 < ratio < 36).
- B-10 → 06 line 417: "(section 6.4.1 explains why)" → "(Section 6.4.1 …)".
- B-10 → 06 lines 33, 85, 451, 523, 555, 655, 687: nested citation parentheses "(Strogatz (2015))" etc. → "(Strogatz 2015)", "(van der Pol 1926)", "(Liénard 1928; Strogatz 2015)", "(Bogoliubov and Mitropolsky 1961)", "(Nayfeh and Mook 1979)", "(Abramowitz and Stegun 1964)", "(Guckenheimer and Holmes 1983)". The site's autocite regex (ssg/book.py, surname … year within 80 characters) matches both forms.
