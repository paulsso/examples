# Proofreader C — phase 2 review of A.md and B.md

## A.md

A-1 | CONFIRM | dup of C-23 (A also notes row 1 "especially 4, 11" vs rows 4/11, and the Ch3→Ch12 understatement, both correct) | checked: re-read table rows and Ch12 line 9
A-2 | CONFIRM | Ex 1.8 "about eight digits": measured 8.27e-8 = 7.4e8·u, i.e. ~8.9 digits lost (−log10 8.27e-8 = 7.1 correct); "about nine" is more accurate. Minor | checked: arithmetic
A-3 | CONFIRM | Example 3.3: series gives 0.9171, column shows 0.9163; "follows … which is 0.917" reads as a mismatch. Minor imprecise; their fix is fine | checked: (e − 1.1¹⁰)/(0.05e) = 0.91631, series 0.91708 (re-derived 7h²/8 in phase 1)
A-4 | CONFIRM | dup of C-18 | checked (|λ| = 1.21044)
A-5 | CONFIRM | dup of C-17 | checked
A-6 | CONFIRM | dup of C-16 | checked
A-7 | CONFIRM | Brillouin zones date from Brillouin's 1930 work; "named after Brillouin (1946)" ties the name to the later book. Medium confidence, as A says | checked: history from memory, agrees with A
A-8 | CONFIRM | language: κ used for spring constant (§4.2.1 "spring κ", cutoff 2√(κ/m)) and decay constant in the same section; and q₂₀/q₁ = 3.6e-12 is 11.4 orders, not twelve | checked: read §4.3.3, Example 4.14
A-9 | CONFIRM | dup of C-15 | checked
A-10 | CONFIRM | dup of C-21 | checked
A-11 | CONFIRM | missed by me. 03 lines 1429–1432 call Chapter 6's systems "non-Hamiltonian … no structure to preserve, RK4 the right tool", contradicting §6.2 (LV Hamiltonian in log variables, leapfrog wins in Examples 6.6/6.9/6.10) | checked: read both passages
A-12 | CONFIRM | language: Ex 6.5 gives the factor −10⁻¹⁰, so x_{n+1} = −10⁻¹⁰ x_n | checked
A-13 | CONFIRM | dup of C-4 | checked
A-14 | CONFIRM | dup of C-5 | checked
A-15 | CONFIRM | dup of C-6 (A's alternative fix — keep 6.06e-6 but call it machine epsilon — is equally acceptable) | checked
A-16 | CONFIRM | missed by me. 10-ising.md contains no renormalization, universality class or relevant direction (grep renormal/universal/wilson/relevant: no hits); the three Ch7 callbacks promise content Ch10 lacks. Line 656's "T − T_c" callback is the least wrong (finite-size scaling uses it, §10.3.3) | checked: grep and read of Ch10
A-17 | CONFIRM | dup of C-8 | checked
A-18 | CONFIRM | missed by me. Ex 11.27: θ²/12 = 10⁻³ needs θ = 0.1095, i.e. 57 points per wavelength; 20 ppw gives 8.2e-3; Ex 11.10's 18 ppw is for 1% | checked: arithmetic (√0.012 = 0.1095, 2π/0.1095 = 57.4)
A-19 | CONFIRM | missed by me. main.c computes cp[0] (line 980) inside the 4000-step loop (line 972), so Ch2's "the Crank–Nicolson propagator … factor once and solve many times" contradicts main.c and Exercise 12.10 | checked: main.c lines 971–985
A-20 | CONFIRM | dup of C-12 (first three bullets); the tunnelling/tunneling spelling mismatch between bold title and program output is a fair note | checked
A-21 | CONFIRM | dup of C-10 (I filed it as category 2, imprecise) | checked

## B.md

B-1 | CONFIRM | missed by me. ch12.c ex_order computes err = sqrt(h Σ|ψ − ψ_ref|²) with ψ_ref the same propagator on the same grid at Δt/64, so the spatial FD error cancels from the errors and from the factor 35; the sentence about the FD error at h = 0.078 belongs only to the ⟨x⟩ line. Their fix (say "L² distance", move the FD remark) is right | checked: read ch12.c lines 674–715
B-2 | CONFIRM | Ex 12.25: 3.743 − 3.724 = 0.019 < 2π/204.8 = 0.0307, so "within one k spacing", not "one k spacing from" | checked: arithmetic
B-3 | CONFIRM | dup of C-12 bullet 1 (B also adds the squared-norm seed 10⁻³²; good) | checked
B-4 | CONFIRM | dup of C-12 bullets 2–3 | checked
B-5 | CONFIRM | dup of C-10 | checked
B-6 | CONFIRM | missed by me. Example 8.12 has lag-1 correlation −0.41 and §8.2.3 says the block spread is "well below the naive σ/√500": anticorrelation made the mean *more* precise, so ch09's "correlated samples carry less independent information than their number suggests", attributed to Example 8.12, inverts what that example found | checked: re-read 08-lorenz.md lines 446–452 and 09 lines 1524–1528
B-7 | CONFIRM | dup of C-4 | checked
B-8 | CONFIRM | dup of C-21 (B also confirms numerically: (A − 2πE)/E² → 0.5236 = π/6) | checked
B-9 | CONFIRM | dup of A-12 (Ex 6.5: x_{n+1} = −10⁻¹⁰ x_n) | checked
B-10 | CONFIRM | language: "(section 6.4.1 explains why)" lower case; nested "(Strogatz (2015))"-style citations in ch06 vs "(Strogatz 2015)" elsewhere | checked: quick read
B-11 | CONFIRM | dup of C-15 | checked
B-12 | CONFIRM | dup of C-18 | checked
B-13 | CONFIRM | dup of C-16 | checked
B-14 | CONFIRM | (a) dup of C-17; (b) new and correct: Exercise 4.19's "coarser count … 4N³ per sweep" is derived nowhere and adds a third Jacobi cost (3n³ in §2.4.1, 6N³ in §4.4.3) | checked: read Exercise 4.19 and §2.4.1 line 735
B-15 | CONFIRM | dup of C-19, plus in-text "(Golub and Van Loan, 2013)", "(Cooley and Tukey, 1965)" with a comma unlike elsewhere | checked
B-16 | CONFIRM | language: ch03 writes "section 3.x" in lower case in many places, other chapters "Section" | checked: quick grep
B-17 | CONFIRM | dup of C-14, plus the "(Henrici (1958); Schönhage)" nested/unyeared citation at 02 line 703. Schönhage 1961 (Numer. Math.) agrees with my recollection too; keep it flagged low-confidence as B does | checked
B-18 | CONFIRM | dup of C-13 | checked
B-19 | CONFIRM | language/consistency: §1.4.1 switches from u to ε (h* ~ ε^{1/5}, ε^{4/5}) mid-derivation. Minor (I noted it in phase 1 but did not file it) | checked: arithmetic as B gives
B-20 | CONFIRM | dup of C-23 (B adds that row 2's "used by" omits 9 and 10; correct) | checked
B-21 | CONFIRM | dup of C-24 (B files it as category 3; either classification is fine) | checked
B-22 | CONFIRM | missed by me. k₀²/2 = 2 is the central energy; Example 12.9 prints ⟨H⟩ = 2.0240 (lattice), continuum 2.03125, so "mean energy E = 2" (ch12 line 3) and the Introduction's "mean energy equals the barrier height" contradict the chapter's own numbers, and the distinction is the point of §12.4.2 | checked: Example 12.9 output; (k₀² + 1/(4σ²))/2 = 2 + 1/32

## Own findings re-read (C.md)

No withdrawals. Nothing in A.md or B.md contradicts any C entry; 16 of my 24 entries are independently found by A and/or B (C-4, C-5, C-6, C-8, C-10, C-12, C-13, C-14, C-15, C-16, C-17, C-18, C-19, C-21, C-23, C-24). Entries found only by me, re-checked:
- C-1 (Ex 7.2 "quadratic term" explanation): A and B both verified only the estimate 131.1, not the explanation. Stands: the linear model alone needs 132 whole steps (0.9¹³¹·10⁻³ = 1.013e-9 > 10⁻⁹).
- C-2 (Example 7.10 guess uses 4.68, not δ₃): A recomputed the printed 3.5666236, i.e. the 4.68 value; consistent with my finding. Stands (minor).
- C-3 (Ex 7.9 "holds until n ≈ 18"): A and B accepted 4.95 doublings, which I do not dispute; my point is the table shows ~4. Stands at medium confidence, low priority.
- C-7 (Example 8.24 "within 10⁻³"; 1.3e-3): stands.
- C-9 (§10.3.3 "waves shorter than h" vs §1.3.2's two spacings): stands.
- C-11 (Ex 12.14 "× 0.0098" → 0.0099): A recomputed the result 0.39 but did not check the factor; stands (typo).
- C-20 (Ex 5.3's "evidently … no net drift over this closed orbit"): stands at medium.
- C-22 (ch06 RK4 drift O(t h⁴) → O(t h⁵)): neither A nor B flagged it, and B lists "Exercise 6.9" implicitly among checked material. Re-confirmed by script: RK4 in (q, p) reproduces Example 6.10's printed −1.579e-3/−3.139e-3/−6.202e-3 at h = 0.2 and gives ratio 31.1–31.4 on halving h. Stands, high confidence.

## Counts

A.md: 21 entries — CONFIRM 21, REJECT 0, AMEND 0.
B.md: 22 entries — CONFIRM 22, REJECT 0, AMEND 0.
Own: WITHDRAW 0.
New to me (not in C.md): A-2, A-3, A-7, A-8, A-11, A-12/B-9, A-16, A-18, A-19, A-20 (spelling bullet), B-1, B-2, B-6, B-10, B-14(b), B-15 (comma), B-16, B-17 (Schönhage), B-19, B-22.
