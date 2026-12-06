# Review by C of A.md and B.md (advanced-quantum-mechanics)

Verdicts: CONFIRM 63, AMEND 0, REJECT 0 (A: 26 confirmed; B: 37
confirmed — the 39 entries minus B-5/B-21, which duplicate C findings and
are counted there too; see below). Two entries (A-14, A-18) are confirmed
as optional/low-priority only. Own findings: C-10 WITHDRAWN.

Re-checks done for this review (beyond my own first pass): sin²(ΩT/2) for
Example 5.4 at T = 5, 20, 50, 200 (0.248, 0.324, 0.0144, 0.254); Stark
shift ratios 5.5987e4/3.2898e15 = 1.7e-11 and 5.5987e8/3.2898e15 = 1.7e-7;
QM book 08-spin.md §8.4.1 (μ = γS, γ = gμ/ħ, electron g = −2.0023, no
"Pauli equation"); QM §6.2.1/§6.2.2 headings; computational-physics §10.1.2
contains Exercise 10.5 with Z = Tr(Tᴸ); 12-dirac.md has no Dirac P or T
operator; 09-atomic-structure.md lines 254–262 ("This is not a
coincidence"), line 669 vs Example 9.21's diagonal (1057.845, 0, 10949.3)
MHz; Example 11.10 table against π/K and 2π/K.

## Verdicts on A

- A-1: CONFIRM (= B-33 = C-17). Example 7.21: −1.61 … +0.01.
- A-2: CONFIRM (= B-35 = C-18).
- A-3: CONFIRM (= B-37 = C-29). Ch 3 §3.4.2 / Exercise 3.27 prove equality.
- A-4: CONFIRM (= B-34 = C-19). L = √γσ_x: ṙ_x = 0, ṙ_z = −2γr_z.
- A-5: CONFIRM (= B-29 = C-25). 3 × 2 + 2 = 8.
- A-6: CONFIRM (= B-30 = C-24). A's fix (adding the π/16 = quarter-way remark) is the nicest; use it.
- A-7: CONFIRM (= B-31 = C-26).
- A-8: CONFIRM (= B-28 = C-28, Ch 2 part).
- A-9: CONFIRM (= B-25 = C-28, Ch 3 part). Swap rule is in §3.4.1 — link there.
- A-10: CONFIRM (= C-14, Ch 3 part). Format only; data correct.
- A-11: CONFIRM (= B-36 = C-20).
- A-12: CONFIRM (= B-23 + B-14 (third item) = C-30).
- A-13: CONFIRM (= B-22). I missed this: ΩT/2 = 10.031 = 3π + 0.606 at T = 20, sin² = 0.324; no row adds constructively.
- A-14: CONFIRM, optional. "to 2 × 10⁻⁵" is not contradicted by the chapter (3 × 10⁻⁶ is within it), but quoting the chapter's 3 × 10⁻⁶ is better. Missed by me.
- A-15: CONFIRM (= C-5). 12/13.008665 = 0.92247.
- A-16: CONFIRM (= B-19 = C-6). Use the fix "for a = 3 to 5".
- A-17: CONFIRM (= B-20 = C-8). 679×.
- A-18: CONFIRM, optional/low. Two program outputs from different grids; a reader-facing nit only. Missed by me.
- A-19: CONFIRM (= B-12). I missed this; 10⁸ V/m gives 1.7 × 10⁻⁷ of 13.6 eV, 10⁷ V/m 1.7 × 10⁻⁹. A's and B's fixes are both correct; prefer A's wording.
- A-20: CONFIRM (= B-10 = C-13). Use A's per-line anchors (B's addendum agrees, except the Peres test: Example 1.18 is in §1.3.2 → `#132-the-schmidt-decomposition`).
- A-21: CONFIRM (= C-14, Ch 10 part).
- A-22: CONFIRM (= B-6 = C-15).
- A-23: CONFIRM (= B-7 = C-16).
- A-24: CONFIRM. Ch 12 never builds Dirac P or T; only the 2π spinor sign and a pointer to §2.3.2 (line 487). Missed by me. A's first fix is good.
- A-25: CONFIRM (= part of B-7/B-24 = C-31).
- A-26: CONFIRM (= B-38 = C-22). Coordinator decision whether the Introduction is exempt.

## Verdicts on B

- B-1: CONFIRM. Relative difference 1.2e-5: five significant digits. (Same pattern as my C-2 in Ch 6.)
- B-2: CONFIRM. p̂·ẑ = 0.92; the commutator depends only on p_x, p_y. Missed by me.
- B-3: CONFIRM. QM §8.4.1 writes μ = γS with electron g = −2.0023 and never says "Pauli equation"; "g = 2 taken from experiment" misdescribes the prerequisite. Missed by me.
- B-4: CONFIRM. Total reflection is QM §6.2.2. I saw it and wrongly let it pass.
- B-5: CONFIRM (= C-33, trailing space).
- B-6: CONFIRM (= A-22 = C-15).
- B-7: CONFIRM (= A-23 = C-16).
- B-8: CONFIRM. K evenly spaced points: nearest at most π/K; table 2.57e-3 at K = 1000 vs π/K = 3.1e-3, 2π/K = 6.3e-3. Missed by me.
- B-9: CONFIRM. `n` is the qubit count in Ch 11. Missed by me.
- B-10: CONFIRM (= A-20 = C-13).
- B-11: CONFIRM (= C-12). B's fix is fine; mine adds the equivalent measurement count (~150 per period) — either.
- B-12: CONFIRM (= A-19).
- B-13: CONFIRM (same issue as B-3 and B-26). Apply one convention note (Introduction's notation list or Ch 9 §9.1.3) rather than three.
- B-14: CONFIRM (third item = A-12 = C-30). The other two ("the first course's Example 11.18", "Example 11.1 of the first course") are new to me.
- B-15: CONFIRM. Ch 9 Exercise 9.18's "e²|d|²/ε₀" uses d as a length; Ch 10 defines d = e⟨f|r|i⟩ as a moment. Missed by me.
- B-16: CONFIRM. Ch 9 line 256 says "This is not a coincidence." Missed by me.
- B-17: CONFIRM. 10949.3 − 1057.8 = 9891.5 MHz above 2s₁/₂. Missed by me.
- B-18: CONFIRM. I noticed the loose "prefactor" and wrongly let it pass; it is the squared prefactor ×2πħ.
- B-19: CONFIRM (= A-16 = C-6).
- B-20: CONFIRM (= A-17 = C-8).
- B-21: CONFIRM (= C-4).
- B-22: CONFIRM (= A-13).
- B-23: CONFIRM (= A-12 = C-30).
- B-24: CONFIRM (= A-25 = C-31).
- B-25: CONFIRM (= A-9 = C-28 Ch 3 part).
- B-26: CONFIRM (= B-13 issue; one note suffices).
- B-27: CONFIRM (= C-27).
- B-28: CONFIRM (= A-8 = C-28).
- B-29: CONFIRM (= A-5 = C-25).
- B-30: CONFIRM (= A-6 = C-24).
- B-31: CONFIRM (= A-7 = C-26).
- B-32: CONFIRM. "The book's image" appears before the image is introduced (Ch 10). Missed by me.
- B-33: CONFIRM (= A-1 = C-17).
- B-34: CONFIRM (= A-4 = C-19). B's fix ("relaxes to its ground state") matches the chapter's late-time argument; A's/mine ("phase-covariant: decay, excitation, dephasing") matches the chapter's general statement. Either is acceptable; prefer naming the processes.
- B-35: CONFIRM (= A-2 = C-18).
- B-36: CONFIRM (= A-11 = C-20).
- B-37: CONFIRM (= A-3 = C-29).
- B-38: CONFIRM (= A-26 = C-22).
- B-39: CONFIRM. Bullet indentation = C-33; γ₅ = C-21 (= part of B-39). New to me: "Chapters 4–7, 10 and 11" (Ch 2 also uses ħ = 1, Ch 11 has no ħ) and "Chapter 9 quotes one result from Chapter 12" (it also quotes the exact Dirac–Coulomb levels, Example 9.8).

## My own findings

- C-10 (computational-physics §10.1.2 "wrote as the trace … transfer matrix"): WITHDRAWN. A and B both checked §10.1.2; Exercise 10.5 inside that section does write Z = Tr(Tᴸ), so the reference is accurate enough.
- All other C findings stand. Duplicates: C-4 = B-21; C-5 = A-15; C-6 = A-16 = B-19; C-8 = A-17 = B-20; C-12 = B-11; C-13 = A-20 = B-10; C-14 = A-10 + A-21; C-15 = A-22 = B-6; C-16 = A-23 = B-7; C-17 = A-1 = B-33; C-18 = A-2 = B-35; C-19 = A-4 = B-34; C-20 = A-11 = B-36; C-21 = part of B-39; C-22 = A-26 = B-38; C-24 = A-6 = B-30; C-25 = A-5 = B-29; C-26 = A-7 = B-31; C-27 = B-27; C-28 = A-8 + A-9 = B-25 + B-28; C-29 = A-3 = B-37; C-30 = A-12 = B-23 (+ B-14 part); C-31 = A-25 = B-24; C-33 = B-5 + part of B-39.
- Unique to C (no A/B duplicate): C-1 (Example 6.6 header "|error|" is relative), C-2 (Example 6.13 "six digits"), C-3 (Example 6.13 "10% below"), C-7 (Example 7.2 "density at b is the same for every level" — only the Airy patch is), C-9 (Exercise 7.6 E/F for the field), C-11 (Exercise 8.21 rounding, low), C-23 (dependency table), C-32 (Example 5.10 "about tenfold"), C-33 tunneling/tunnelling.
- Missed by me, found by others: A-13/B-22, A-14, A-18, A-19/B-12, A-24, B-1, B-2, B-3/B-13/B-26, B-4, B-8, B-9, B-14 (first two items), B-15, B-16, B-17, B-18, B-32, B-39 (units chapter list; "one result from Chapter 12").
