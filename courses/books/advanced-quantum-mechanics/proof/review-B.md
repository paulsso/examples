# Review B: verdicts on A.md and C.md (advanced-quantum-mechanics)

Counts: A — 26 CONFIRM, 0 AMEND, 0 REJECT. C — 32 CONFIRM, 1 AMEND (C-10), 0 REJECT.
Nothing of my own withdrawn. Most findings are triplicated across A/B/C; duplicate groups are marked so each fix is applied once.

## Verdicts on A

- A-1: CONFIRM (= B-33 = C-17). Example 7.21 prints −1.61 … +0.01; "within 1.2 decades" is the module-bug figure. Any of the three fixes; C-17's wording is the most complete.
- A-2: CONFIRM (= B-35 = C-18). Breit 1.5α² = 79.9 ppm, named in §9.4.1.
- A-3: CONFIRM (= B-37 = C-29). Ch 3 Exercise 3.27 / Example 3.28 show that Edmonds' reduced element equals the book's.
- A-4: CONFIRM (= B-34 = C-19). For L = √γσ_x, r_x is undamped (Pauli-generator rates, §10.2.3).
- A-5: CONFIRM (= B-29 = C-25). 3×2 + 2 = 8.
- A-6: CONFIRM (= B-30 = C-24). A's longer fix, which adds the π/16 quarter point, is fine.
- A-7: CONFIRM (= B-31 = C-26).
- A-8: CONFIRM (= B-28 = Ch 2 part of C-28). Same line list as mine.
- A-9: CONFIRM (= B-25 = Ch 3 part of C-28). I agree that line 9 is better linked to §3.3.3.
- A-10: CONFIRM (also noted inside C-14; I missed it). Ch 3's Racah/Eckart entries use quoted titles, journal abbreviations and "(year)", unlike the other chapters. The data are correct. Note: THEORY.md's own list uses that style and the PDF merges the lists, so the book form is the one to standardize on, not THEORY's.
- A-11: CONFIRM (= B-36 = C-20).
- A-12: CONFIRM (= B-23 for "Chapter 6", plus the Ch 4 line-223 part of B-14 = C-30).
- A-13: CONFIRM (= B-22). sin²(ΩT/2) = 0.248, 0.324, 0.0144, 0.254 for T = 5, 20, 50, 200.
- A-14: CONFIRM (new to me). Example 5.18 differences are 0, 1e-6 and 3e-6; "2 × 10⁻⁵" is THEORY's tolerance.
- A-15: CONFIRM (= C-5; I missed it). 12/(12 + 1.008665) = 0.92246; with the CODATA masses 11177.93/(11177.93 + 939.565) = 0.92246 as well.
- A-16: CONFIRM (= B-19 = C-6).
- A-17: CONFIRM (= B-20 = C-8). Ratio 679.
- A-18: CONFIRM (low, optional; I missed it). ch07.py Example 7.23 uses a 2200-point grid without Richardson (0.460381). ch08.py Example 8.19 uses grid_energies with Richardson on 3000 points (0.460383), the better value. Fix as A says: label Ch 8's "grid (Richardson)", or note in Ch 7 that the 2200-point value is unextrapolated.
- A-19: CONFIRM (= B-12).
- A-20: CONFIRM (= B-10 = C-13). A's per-line anchors match my B-10 addendum.
- A-21: CONFIRM (= C-14; I missed it). Re-checked lines 897–904: eight entries in quoted-title style.
- A-22: CONFIRM (= B-6 = C-15).
- A-23: CONFIRM (= B-7 = C-16). One fix for the whole group A-23/A-25, B-7/B-24, C-16/C-31: either delete the pointers, or use "the theory companion" (the Introduction's term) everywhere.
- A-24: CONFIRM (new; I missed it). grep shows Ch 12 mentions parity only as a level label (lines 487, 655) and time reversal only via the 2π sign (line 487). There is no Dirac P or T operator, so Ch 2 line 7 promises content that is not there. A's replacement sentence is good; apply it together with the B-28 link fix on the same line.
- A-25: CONFIRM (= part of B-7 = C-16 note = C-31).
- A-26: CONFIRM (= B-38 = C-22). Coordinator to decide whether the Introduction prose must be linked.

## Verdicts on C

- C-1: CONFIRM (new; I missed it). ch06.py line 190: errs = |sum − T|/|T|. The header "|error|" and the prose should say "relative error".
- C-2: CONFIRM (new). −0.010286 is five significant figures, printed with %.6f. Same kind of slip as my B-1.
- C-3: CONFIRM (new; I saw the ambiguity and let it pass). −0.2 > −0.2226; "10% smaller in magnitude" is right.
- C-4: CONFIRM (= B-21).
- C-5: CONFIRM (= A-15). Either fix; add a CHECK in ch06.py.
- C-6: CONFIRM (= B-19 = A-16).
- C-7: CONFIRM (new; I missed it). Example 7.17: the exact |ψ(b)|² is 0.19672, 0.21513, 0.21389, 0.21370; only the Airy-patch value is level-independent.
- C-8: CONFIRM (= B-20 = A-17).
- C-9: CONFIRM (new). 07-wkb.md line 249 writes `eE`, while the rest of the answer and Exercise 7.19 use `F`.
- C-10: AMEND. The section citation is correct: the transfer-matrix statement (Exercise 10.5's answer, computational-physics 10-ising.md line 213) lies inside §10.1.2 ("Exact Enumeration of Small Lattices"). Only "wrote … as" overstates it. Better fix: "…whose partition function the computational-physics book, §10.1.2 (Exercise 10.5), writes as the trace of a power of a row-to-row transfer matrix."
- C-11: CONFIRM (low). (2.671876 − 0.667916)/3 = 0.6679867. I had noticed it and accepted the unrounded value; "≈ 0.667986", or seven-digit inputs, is better.
- C-12: CONFIRM (= B-11). C's equivalence argument checks out: ρ̇₁₁ = Ω²/(2γ_φ) against Ω²τ/4 gives τ = 2/γ_φ, about 157 measurements per period. Either fix works; mine is the shorter.
- C-13: CONFIRM (= B-10 = A-20).
- C-14: CONFIRM (= A-21, plus Ch 3 = A-10).
- C-15: CONFIRM (= B-6 = A-22).
- C-16: CONFIRM (= B-7 = A-23). Its "No other chapter does this" is superseded by C-31 (Ch 4 and Ch 12 do too).
- C-17: CONFIRM (= B-33 = A-1).
- C-18: CONFIRM (= B-35 = A-2).
- C-19: CONFIRM (= B-34 = A-4).
- C-20: CONFIRM (= B-36 = A-11).
- C-21: CONFIRM (= the γ₅ part of B-39).
- C-22: CONFIRM (= B-38 = A-26).
- C-23: CONFIRM (new as a table finding; overlaps the Ch 9 part of my B-39). Backward links exist from Ch 7 to §5.1.2, Ch 9 to §5.2/§5.3.1, Ch 6 to §2.3.1/§1.1.1/§3.1.2, and Ch 12 to §11.1.1. So "Chapter 5 is a leaf" and the table's "(none)" entries are incomplete. Medium importance at most.
- C-24: CONFIRM (= B-30 = A-6).
- C-25: CONFIRM (= B-29 = A-5).
- C-26: CONFIRM (= B-31 = A-7).
- C-27: CONFIRM (= B-27). I verified the sign numerically.
- C-28: CONFIRM (= B-28 + B-25 = A-8 + A-9).
- C-29: CONFIRM (= B-37 = A-3).
- C-30: CONFIRM (= B-23 + the Ch 4 part of B-14 = A-12).
- C-31: CONFIRM (= B-24 = A-25). Group fix as under A-23.
- C-32: CONFIRM (new; I noticed it and skipped it). Ratios 3.5, 11, 7.5.
- C-33: CONFIRM. The tunneling/tunnelling spelling is new to me: 00 has 6, 05 has 1 line, 07 has 11, 08 has 5. The other bullets duplicate C-9, B-5 (trailing space) and B-39 (ragged list item).

## My own findings

Withdrawn: none.

Confirmed by both others: B-6, B-7, B-10, B-12, B-19, B-20, B-22 (A only), B-23, B-25, B-27, B-28, B-29, B-30, B-31, B-33–B-38, and B-21 (C only).

Found only by me (still stand): B-1, B-2, B-3/B-13/B-26 (cross-book sign convention for g: QM §8.4.1 has g = −2.0023), B-4, B-8 (π/K, not 2π/K), B-9, B-14 (the Ch 9 line 595 "first course's Example 11.18" part), B-15, B-16, B-17, B-18, and the Ch 9-quotes and Ch 2/11 model-units items of B-39.

Missed by me, found by others: A-10, A-14, A-15/C-5, A-18, A-21/C-14, A-24, C-1, C-2, C-3, C-7, C-9, C-10, C-11, C-23, C-32, and C-33 (spelling).
