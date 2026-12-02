# Review by proofreader B (phase 2)

## Entries in A.md

A-1 | CONFIRM | partial dup of B-20 | Re-read the table. Row 4 lists 12 under "Used by", but row 12 does not list 4. Row 6 lists 8 under "Used by", but row 8 does not list 6. Row 1 says "especially 4, 11", but neither of those rows lists 1. A's internal-consistency angle and B-20's angle (the table disagrees with the chapters' own openings, e.g. ch04 uses 1–3 and ch10 uses 2) complement each other; merge them into one fix.
A-2 | CONFIRM (low) | – | Python: fl(1 + 1e-10) gives x a relative error of 8.274e-8, so 7.08 digits are correct and about 8.9 are lost. "About nine" is more accurate than "about eight". Marginal.
A-3 | CONFIRM | – | Python: the measured ratio is 0.916309, while the two-term series gives 0.917083. The sentence says the column "follows" a value that the column does not show. I had passed over this. A's wording with O(h³) is fine.
A-4 | CONFIRM | dup of B-12 | Root 1.21044 (my script).
A-5 | CONFIRM | dup of B-14(a) | 4 mult + 2 add is the cost of a pair of elements, not of one.
A-6 | CONFIRM | dup of B-13 | Rotation counts are exactly sweeps × N(N−1)/2.
A-7 | CONFIRM (low) | – | Brillouin introduced the zones c. 1930 (J. Phys. Radium); the 1946 book came later. As written, the attached year reads as the date of the naming. A's fix is good. Exact 1930 reference from memory.
A-8 | CONFIRM | – | Line 1070: κ = 2 arccosh(ω/2) is the decay constant; line 1073: cutoff 2√(κ/m), where κ is the spring. Clash confirmed. "Twelve orders" vs q₂₀/q₁ = 3.6e-12 → 11.4 orders; I had let this pass.
A-9 | CONFIRM | dup of B-11 | –
A-10 | CONFIRM | dup of B-8 | Checked numerically (B-work/lvarea.py).
A-11 | CONFIRM | – | ch03 line 1430: "For the non-Hamiltonian systems of Chapter 6 and Chapter 8 there is no structure to preserve, and RK4 … remain the right tools". This contradicts ch06 §6.2: LV is Hamiltonian in (q, p), and leapfrog wins in Examples 6.6/6.9/6.10. I missed it. A's fix is fine.
A-12 | CONFIRM | dup of B-9 | –
A-13 | CONFIRM | dup of B-7 | –
A-14 | CONFIRM (medium) | – | "Preturbulence" comes from Kaplan & Yorke, Commun. Math. Phys. 67 (1979), not from the LNM 730 dimension paper, which is the only Kaplan–Yorke 1979 entry in the reading list. The auto-citation therefore resolves to the wrong work. Venue and year from memory; I agree with A's confidence.
A-15 | CONFIRM | – | ch08 line 557: "Take `u ≈ 2.2×10⁻¹⁶`". By ch01's definitions that value is ε, not u. Missed by me; same family as B-18/B-19.
A-16 | CONFIRM | – | grep: 10-ising.md never mentions renormalization, universality or Wilson. Line 7 ("uses the same mathematics as the Ising model's critical exponents in Chapter 10") and line 589 ("dimension and symmetry label the classes … in Chapter 10") promise content ch10 lacks. Line 656 (T − T_c) is defensible via §10.3.3 and is softened by A's own fix.
A-17 | CONFIRM | – | ch10 lines 173/189 call ε "the unit roundoff" and set "ε ≈ 6×10⁻⁸" for single precision. That clashes with ch01 (ε_float = 2⁻²³ ≈ 1.19e-7; u = 2⁻²⁴ ≈ 6e-8). Same family as A-15 and B-18; fix them together.
A-18 | CONFIRM | – | θ²/12 = 1e-3 → θ = 0.1095 → 57 points per wavelength; 20 ppw gives 8.2e-3. I missed this. A's fix is good.
A-19 | CONFIRM | – | main.c lines 971–989: the Thomas forward sweep (cp[i] = a_off/m) runs inside the 4000-step loop. That matches Exercise 12.10 and contradicts ch02 line 29, which says the CN propagator factors once.
A-20 | CONFIRM | items 1–3 dup of B-3/B-4 | Item 4 (tunnelling/tunneling in the title vs the program string): agree it should be decided knowingly. Changing the bold title to the program's spelling costs nothing in ch12.c.
A-21 | CONFIRM | dup of B-5 | –

## Entries in C.md

C-1 | CONFIRM | – | Python: the linear model gives 1e-3·0.9^131 = 1.013e-9 > 1e-9, so the estimate of 131.1 already means 132 whole steps. A full logistic iteration from x* ± 1e-3 takes 132 steps from either side. The "quadratic term slows the start" explanation is wrong. Missed by me.
C-2 | CONFIRM | – | I had seen this in phase 1 (ch07.c line 380 uses 4.68) and judged it trivial. The printed guess indeed does not follow from the formula with δ₃ = 4.680771 (3.5666216 vs 3.5666236). C's fix is fine.
C-3 | CONFIRM (low) | – | The long-double δ₁₇ is already 1.4e-5 off, the same level the answer uses to call double "degraded" at n = 13. So the data show a gain of about four levels, not that long double "holds until 18". C's softened wording is good.
C-4 | CONFIRM | dup of B-7 / A-13 | –
C-5 | CONFIRM | dup of A-14 | Medium confidence on venue (CMP 67, 1979).
C-6 | CONFIRM | dup of A-15 | The fixes differ: A says "take machine epsilon 2.2e-16"; C says "u ≈ 1.1e-16 → 4.8e-6". Either is correct. I prefer C's, since it keeps u meaning what ch01 defines.
C-7 | CONFIRM | – | |−1.2069 − (−1.2082)| = 1.3e-3 > 1e-3 (the other pair differs by 7e-4). Missed by me; "within about 10⁻³" is enough.
C-8 | CONFIRM | dup of A-17 | –
C-9 | CONFIRM | – | ch10 line 591: "a grid of spacing h cannot represent waves shorter than h". §1.3.2 (line 501) says two spacings (kh = π). Missed by me.
C-10 | CONFIRM | dup of B-5 / A-21 | –
C-11 | CONFIRM (typo) | – | With E = 2 as stated, 1 − 1/1.01 = 0.0099. Note: 0.0098 is what the program effectively uses (lattice E = 1.9933, net of the Δt = 0.005 run's own lag: 0.00981 → lag 0.390). So an alternative fix is "≈ 0.0098 with the lattice energy and net of the small-step run". C's fix 0.0099 → 0.393 ≈ 0.39 is also fine.
C-12 | CONFIRM | dup of B-3, B-4 (A-20) | –
C-13 | CONFIRM | dup of B-18 | –
C-14 | CONFIRM | dup of B-17 | –
C-15 | CONFIRM | dup of B-11 / A-9 | –
C-16 | CONFIRM | dup of B-13 / A-6 | –
C-17 | CONFIRM | dup of B-14(a) / A-5 | –
C-18 | CONFIRM | dup of B-12 / A-4 | –
C-19 | CONFIRM | dup of B-15 | –
C-20 | REJECT | – | C claims that RK4's leading h⁵ error term is energy-neutral at every step, so the h⁵ drift in Exercise 5.3 is "predicted by §3.2.1". That holds only for the linear oscillator. On the pendulum the per-step energy error of RK4 is O(h⁵): from (q, p) = (1, 0.7), |ΔH| = 2.23e-8, 6.81e-10, 2.10e-11 for h = 0.1, 0.05, 0.025 (observed orders 5.03, 5.02; B-work script). Ch05's explanation, that the leading term gives no *net* drift over the closed orbit, is therefore correct, and it is the same mechanism C itself uses in C-22 ("the h⁵ part … averages out over a cycle"). Exercise 3.15 concerns the area defect, not energy. A light addition would be acceptable: "(on the linear oscillator §3.2.1 shows the h⁵ term is energy-neutral at every step)". The proposed replacement would introduce an error.
C-21 | CONFIRM | dup of B-8 / A-10 | –
C-22 | CONFIRM | – | Independently re-run (B-work/lvrk4.c, RK4 in (x, y) from (2, 1)): H − H₀ at t = 2000 is −1.645e-3, −5.057e-5, −1.561e-6 for h = 0.2, 0.1, 0.05. That is a ratio of 32.5 and 32.4 per halving, so the secular drift is ∝ t h⁵, not t h⁴. The claim in §6.2.3 and in the Exercise 6.9 answer is wrong, and I missed it in phase 1. C's fix is right. Side note: at fixed t = 40 my ratios are 25 and 22 (the bounded O(h⁴) wobble competes with the t·h⁵ drift). That is consistent with Example 6.20's 19.7/18.1 tending to 16 as h → 0, so Example 6.20's text can stay.
C-23 | CONFIRM | dup of B-20 / A-1 | C's merged table fix is the most complete of the three. Recommend adopting it, plus row 1's "especially" from A-1 and row 2's "used by (9), (10)" from B-20.
C-24 | CONFIRM | dup of B-21 | –

## Re-check of my own entries (B.md)

No withdrawals. A and C independently found B-3, B-4, B-5, B-7, B-8, B-9, B-11, B-12, B-13, B-14(a), B-15, B-17, B-18, B-20, B-21, each with the same verdict. Nothing in A.md or C.md contradicts B-1, B-2, B-6, B-10, B-14(b), B-16, B-19 or B-22, which only I raised.
B-1 … B-22 | KEEP | – | –
Items I missed in phase 1 and now confirm: A-2, A-3, A-7, A-8, A-11, A-14/C-5, A-15/C-6, A-16, A-17/C-8, A-18, A-19, C-1, C-2, C-3, C-7, C-9, C-11, C-22.

## Counts
Of the 45 entries reviewed (A-1…A-21, C-1…C-24): CONFIRM 44, REJECT 1 (C-20), AMEND 0. WITHDRAW 0 (of my 22).
