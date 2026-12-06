# Review by A of B.md and C.md (advanced-quantum-mechanics)

Verdicts: CONFIRM / AMEND / REJECT. "= X" marks a duplicate, so each fix is applied once. Things I re-checked in this phase are noted; everything else I had already verified independently in phase 1.

## B.md

- B-1: CONFIRM (missed by A). (0.00498756 − 0.00498750)/0.00498756 = 1.2e-5, so the two terms agree to five significant digits, not six. Minor.
- B-2: CONFIRM (missed by A). In Example 12.13 p̂·ẑ = 1.2/1.3 = 0.92, so the spin axis is mostly along the momentum, not perpendicular to it. The commutator 2i(p_yα_x − p_xα_y) depends only on p_⊥.
- B-3: CONFIRM (missed by A); = B-13 = B-26 (one issue). Re-read QM 08-spin.md lines 765–775: μ = γS, γ = gμ_B/ħ, "the electron's g is −2.0023". There is no "Pauli equation" with g = +2. Apply one convention note: B-13's clause in Ch 9 §9.1.3, B-3's rewording in Ch 12 §12.3.1, and the citation in Ch 3 §3.3.3 adjusted as in B-26.
- B-4: CONFIRM (missed by A). Re-checked: QM §6.2.1 "Above the Step", §6.2.2 "Below the Step: Total Reflection". The fix "(its §6.2)" is simplest.
- B-5: CONFIRM (trailing space; = C-33 third bullet).
- B-6: CONFIRM (= A-22 = C-15).
- B-7: CONFIRM (= A-23 = C-16; also B-24, A-25, C-31). One fix for all four chapters. Either delete the sentences (C's preference) or say "the course's theory companion" everywhere. I prefer deleting in Ch 1, 11 and 12 and keeping Ch 4's form only if pointers are wanted at all.
- B-8: CONFIRM (missed by A). K evenly spaced points are 2π/K apart, so the nearest one lies within π/K. The data (2.57e-3 at K = 1000, 2.41e-4 at K = 10⁴) are below π/K and well below 2π/K. "the 1/K law" is the better wording.
- B-9: CONFIRM (missed by A). In Ch 11 `n` is the number of qubits; use another letter for the number to be factored.
- B-10: CONFIRM (= A-20 = C-13). Use the anchors listed in A-20 / B's addendum.
- B-11: CONFIRM (missed by A); = C-12. Re-checked: γ_φ = 50Ω means γ_φ · 2π/Ω = 314 dephasing times per Rabi period; C's equivalent-measurement count, πγ_φ/Ω ≈ 157, is also right (τ = 2/γ_φ). Use B's fix "Dephasing at fifty times the Rabi frequency nearly freezes the qubit", which states no count that needs justifying.
- B-12: CONFIRM (= A-19). B's fix wording is fine ("less than a part in 10⁶" at 10⁸ V/m: 1.7e-7, true).
- B-13: CONFIRM (= B-3, see there).
- B-14: CONFIRM (missed in part by A). A-12 covered only "(§7.4.1 there)" in Ch 4. B adds "Example 11.1 of the first course" (Ch 4 line ~138) and "The first course's Example 11.18" (Ch 9 line ~595). Apply all three; the Ch 4 line 223 part = A-12 = C-30(2).
- B-15: CONFIRM (missed by A). Re-read: Ch 10 has d = e⟨f|r|i⟩ (a moment), while Ch 9 Ex 9.18 uses `e²|d|²/ε₀` and "dipole length d = μ_B/(ec)" (a length). B's fix for Ch 9 is fine.
- B-16: CONFIRM (missed by A). Ch 9 lines ~256/262 say "This is not a coincidence" and give it "a deeper reason". Ch 12's "What Chapter 9 saw as a coincidence" misquotes it.
- B-17: CONFIRM (missed by A). The diagonal (1057.845, 0, 10949.3) MHz puts 2p₃/₂ 9.89 GHz above 2s₁/₂, not 10.95.
- B-18: CONFIRM (missed by A). The prefactor in the displayed formula is √(|S_ab|/2πħ) and it equals √(|∂p_a/∂x_b|/2πħ); |∂p_a/∂x_b| itself is the squared prefactor × 2πħ.
- B-19: CONFIRM (= A-16 = C-6). Fix: C's version, "for a = 3 to 5 … (by a = 10 the instanton is closer, Example 7.25)", is the most informative.
- B-20: CONFIRM (= A-17 = C-8). "about 680 times more".
- B-21: CONFIRM (= C-4; missed by A). Re-checked: 12 sin²δ₁/0.01 = 1.32e-4 is an absolute contribution, a fraction 3.3e-5 of the total.
- B-22: CONFIRM (= A-13). C's or A's fix wording both fine. This should be severity error: the sentence states an interference that does not occur.
- B-23: CONFIRM (= A-12 part = C-30(1)). Link target: C's `#621-scattering-as-a-fourier-transform` fits "Born approximation … golden rule for scattering" best; B's `#62-the-born-approximation` is also fine.
- B-24: CONFIRM (= B-7 group).
- B-25: CONFIRM (= A-9 = C-28 Ch 3 part).
- B-26: CONFIRM (= B-3 group).
- B-27: CONFIRM (missed by A). Re-derived: ⟨φ|iψ⟩ = i⟨φ|ψ⟩, Re(iz) = −Im z, so ‖φ + iψ‖² = … − 2 Im⟨φ|ψ⟩. Likewise ‖Aφ − iAψ‖² = … + 2 Im⟨Aφ|Aψ⟩. Both displayed signs are wrong; the conclusion is right. = C-27.
- B-28: CONFIRM (= A-8 = C-28 Ch 2 part).
- B-29: CONFIRM (= A-5 = C-25).
- B-30: CONFIRM (= A-6 = C-24).
- B-31: CONFIRM (= A-7 = C-26).
- B-32: CONFIRM (missed by A; I saw the phrase and let it pass). "The book's image" refers forward to an image not yet introduced. B's fix is good.
- B-33: CONFIRM (= A-1 = C-17). Use C-17's or B-33's wording (they are equivalent).
- B-34: CONFIRM (= A-4 = C-19). Fix: C's wording ("phase-covariant Lindblad equation") is the most precise; B's "relaxes to its ground state" is not quite enough (a σ_x jump also relaxes populations), so prefer C-19.
- B-35: CONFIRM (= A-2 = C-18).
- B-36: CONFIRM (= A-11 = C-20).
- B-37: CONFIRM (= A-3 = C-29). C-29's fix is fullest.
- B-38: CONFIRM (= A-26 = C-22). Coordinator to decide whether the Introduction is exempt.
- B-39: CONFIRM all four bullets. (a) Unindented continuation line = C-33 last bullet. (b) "Chapters 4–7, 10 and 11": Ch 2 and 3 also use ħ = 1 and Ch 11 has no ħ (missed by A). (c) γ₅ vs γ⁵ = C-21. (d) Ch 9 quotes more than g_s = 2 from Ch 12 (Example 9.8 uses the exact Dirac energies and links §12.3.2; the Darwin term links §12.4.2) (missed by A).

## C.md

- C-1: CONFIRM (missed by A). Re-checked ch06.py line ~190: errs = |sum − T|/|T|, so the error is relative and the "|error|" header is misleading. Note this fix changes program output and the quoted block.
- C-2: CONFIRM (missed by A; minor). −0.010286 has five significant figures.
- C-3: CONFIRM (missed by A; I saw it and let it pass). −0.2 is numerically above −0.2226; "10% smaller in magnitude".
- C-4: CONFIRM (= B-21).
- C-5: CONFIRM (= A-15).
- C-6: CONFIRM (= A-16 = B-19); use this fix.
- C-7: CONFIRM (missed by A). The exact |ψ(b)|² in Example 7.17 is 0.197, 0.215, 0.2139, 0.2137; only the Airy-patch value is level-independent.
- C-8: CONFIRM (= A-17 = B-20).
- C-9: CONFIRM (missed by A). Re-checked line 249: ℓ = (ħ²/(2m_e eE))^{1/3}, then W/(eF); F is the field in Ex 7.19.
- C-10: AMEND. The transfer matrix is in the answer to Exercise 10.5, which belongs to the computational-physics book's §10.1.2 (lines 103–209 lie inside that section). So "§10.1.2" is not wrong, but "wrote" overstates. Better fix: "…whose partition function is the trace of a power of a row-to-row transfer matrix (the computational-physics book, §10.1.2, Exercise 10.5)".
- C-11: CONFIRM (low). (2.671876 − 0.667916)/3 = 0.6679867.
- C-12: CONFIRM (= B-11); use B's fix wording.
- C-13: CONFIRM (= A-20 = B-10).
- C-14: CONFIRM (= A-21 for Ch 10 and = A-10 for Ch 3's Racah/Eckart entries).
- C-15: CONFIRM (= A-22 = B-6).
- C-16: CONFIRM (= A-23 = B-7).
- C-17: CONFIRM (= A-1 = B-33).
- C-18: CONFIRM (= A-2 = B-35).
- C-19: CONFIRM (= A-4 = B-34); preferred fix.
- C-20: CONFIRM (= A-11 = B-36).
- C-21: CONFIRM (= B-39(c); missed by A).
- C-22: CONFIRM (= A-26 = B-38).
- C-23: CONFIRM (missed by A). In phase 1 I checked only that the table is self-consistent. The backward links C cites exist (e.g. Ch 7 → §5.1.2, Ch 9 → §4.4.2 and §5.2, Ch 12 → §11.1.1, Ch 6 → §1.1.1, §2.3.1, §3.1.2), so "Chapter 5 is a leaf" is not accurate. Severity imprecise.
- C-24: CONFIRM (= A-6 = B-30).
- C-25: CONFIRM (= A-5 = B-29). Severity should be error, as in A-5/B-29.
- C-26: CONFIRM (= A-7 = B-31).
- C-27: CONFIRM (= B-27).
- C-28: CONFIRM (= A-8 for Ch 2, = A-9 for Ch 3, = B-25/B-28).
- C-29: CONFIRM (= A-3 = B-37); preferred fix.
- C-30: CONFIRM (= A-12, = B-23 + B-14 part).
- C-31: CONFIRM (= A-25 / A-23 group).
- C-32: CONFIRM (missed by A; I saw the 3.5× ratio in phase 1 and let it pass). Factors 3.5, 11 and 7.5.
- C-33: CONFIRM (missed by A). Re-checked counts: "tunneling" in 00 and 05, "tunnelling" in 07 and 08 (and 05/08 mix). Unify on "tunnelling". The other bullets = C-9, B-5, B-39(a).

## My own findings

- Withdrawn: none. Every A finding is either confirmed by another proofreader or stands on its own verification.
- Not found by B or C (still stand):
  - A-14: the Introduction's "2 × 10⁻⁵" for the Aharonov–Anandan agreement vs the chapter's 3 × 10⁻⁶. It is THEORY.md's tolerance; minor.
  - A-18 (low): double-well E₀ of 0.460381 in Ch 7 vs 0.460383 in Ch 8.
  - A-24: Ch 2's promise of Dirac parity and time-reversal operators in Ch 12, which Ch 12 never gives.
- Missed by A and found by the others: B-1, B-2, B-3/B-13/B-26, B-4, B-8, B-9, B-11 (= C-12), B-14 (the two "first course" example references), B-15, B-16, B-17, B-18, B-21 (= C-4), B-27 (= C-27), B-32, B-39(b,c,d) (= C-21), C-1, C-2, C-3, C-7, C-9, C-10, C-11, C-23, C-32, C-33. The most important of these are B-27/C-27 (wrong signs in the Exercise 2.1 working), B-17 (2p₃/₂ is not 10.95 GHz above 2s₁/₂), B-18 (Van Vleck prefactor), B-16 (misquote of Ch 9) and B-2.

## Counts

B: 39 findings, all CONFIRM (0 AMEND, 0 REJECT). Preferred fix wordings are noted for duplicates (B-19, B-34, B-37 → C's versions; B-11 over C-12).
C: 33 findings, 32 CONFIRM, 1 AMEND (C-10), 0 REJECT.
Total: 71 CONFIRM, 1 AMEND, 0 REJECT.
