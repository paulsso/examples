# Applied by C (chapters 09–12 and ch09–ch12.py)

All four chapters pass `make -C advanced-quantum-mechanics book-check CH=N`
(ok, 0 failed): ch09 12438 words, ch10 12448, ch11 12492, ch12 12500.
`python3 site/build.py --out …/proof/site-fix-C` exit 0, 344 pages, no
warnings; new anchors (#1141-deutschjozsa, #333-…landé-factor,
#913-…, #131/#111/#122/#132/#143 of Ch 1) present in the built HTML.
links.py: every remaining bare "§"/"Chapter" hit in 09–12 is a
quantum-mechanics-book reference or a heading.

## 09-atomic-structure.md, ch09.py
- A-19 = B-12 → 09 line 642 (Exercise 9.14): "less than a part in 10¹⁰" replaced by B-12's wording ("At 10⁶ V/m … about two parts in 10¹¹ …; even at 10⁸ V/m, far beyond static laboratory fields, by less than a part in 10⁶"). ch09.py: prints shift/13.6 eV for both fields (1.70e-11, 1.70e-07) and CHECKs 1.5e-11 < f < 2.5e-11 and f < 1e-6.
- B-14 (item 1) → 09 line 595: "The first course's Example 11.18" → "The quantum mechanics book's Example 11.18".
- B-17 → 09 line 669: "lies 10.95 GHz above both" → "above 2p₁/₂ (9.9 GHz above 2s₁/₂)". ch09.py: prints 2p3/2 − 2s1/2 = 9891.4 MHz and CHECKs 9.9 GHz (outside every quoted block).
- B-15 → 09 lines 791, 795 (Exercise 9.18): `e²|d|²/ε₀` → `e²|⟨f|r|i⟩|²/ε₀`; "effective dipole length `d = μ_B/(ec)`" → "`|⟨f|r|i⟩| = μ_B/(ec)`" (Ch 10's `d` = dipole moment now unambiguous).
- B-13 → 09 line 212: citation reworded so it no longer suggests the QM book uses this sign convention: "(the quantum mechanics book, §8.4.1, writes it as `γS` with a negative `g`; [§3.3.3](…) compares the conventions, and [§12.3.1](…) derives g_s = 2 …)". The single convention note itself is in Ch 3 §3.3.3 (A's file, earliest chapter).

## 10-open-systems.md
- C-13 = A-20 = B-10 → lines 7, 21, 35, 93, 152, 193: the six "Chapter 1" now links with B-10's anchors (#131-the-partial-trace ×2, #111-from-state-vectors-to-density-operators, #122-one-density-operator-many-ensembles, #132-the-schmidt-decomposition, #143-naimark-dilation-and-information).
- C-22-type bare self-reference → line 9: "the Chapter 10 functions of `aqm.py`" → "its own block of functions in `aqm.py`".
- B-11 / C-12 → line 865: "Watching the qubit fifty times per Rabi period nearly freezes it." → "Dephasing at fifty times the Rabi frequency nearly freezes the qubit." (B-11's count-free wording).
- C-14 = A-21 → Further reading (lines 895–904): the eight journal entries rewritten in the BOOKS.md form "Initials Surname, *Title*, Journal, Year." (data unchanged).

## 11-quantum-information.md
- C-15 = A-22 = B-6 → lines 29, 112, 178, 303, 375, 448: six bare §11.x linked (#1112-the-standard-gates, #1141-deutschjozsa ×2, #1122-bell-states-and-the-ebit, #1131-teleportation, #1132-superdense-coding).
- C-16 = A-23 = B-7 → lines 537, 705, 803, 897, 915: "THEORY.md…" → "the course's theory companion" (Examples 11.18, 11.23, 11.26, 11.29, 11.30).
- B-8 → line 262: "lies about `2π/K` from a target" → "lies within about `π/K` of a target (the points are `2π/K` apart)"; line 275: "the `2π/K` law" → "the `1/K` law".
- B-9 → line 913: "`x → aˣ mod n` … factors of `n`" → "mod `L` … factors of `L`".
- Word-count trim (the theory-companion wording pushed the chapter to 12519): removed two redundant sentences, "For `|+⟩` alone, `F = |⟨++|Φ⁺⟩|² = 0.500000`. … CNOT copies basis states perfectly and fails on superpositions." in Exercise 11.9 (line ~387; both stated in Example 11.11) and "The program also sums the four terms back to `|ψ⟩|Φ⁺⟩`." after Example 11.16 (line ~505).

## 12-dirac.md
- B-1 → line 67: "good to six digits" → "good to five significant digits".
- B-2 → line 503 (Exercise 12.13): "Example 12.13 concerns spin perpendicular to the momentum." → "… spin along a fixed axis that is not the direction of motion; the commutator is proportional to the momentum component `p_⊥` perpendicular to that axis."
- B-3 → line 513: "The Pauli equation of the quantum mechanics book (its Chapter 8) contains … `g = 2` taken from experiment." → "The quantum mechanics book (its §8.4.1) took the electron's `g` from experiment, writing the spin term as `−μ·B` with `μ = γS` ([§3.3.3](…) compares the sign conventions). With the charge `q` explicit the term is `−g(q/2m)S·B` with `g ≈ 2`."
- B-4 → line 734: "(its §6.2.1)" → "(its §6.2.1 and §6.2.2)".
- B-5 = part of C-33 → line 763: trailing space removed.
- B-16 → line 655: "What [Chapter 9](…) saw as a coincidence is a symmetry" → "What [Chapter 9](…#913-spinorbit-coupling-and-the-j-only-formula) traced to the Dirac equation is, more precisely, a symmetry".
- C-16 = A-25 = B-7 → Examples 12.9, 12.13, 12.16, 12.17, 12.18, 12.20, 12.22, 12.23, 12.26, 12.29: "the theory text's Nth exercise" → "Exercise N of the course's theory companion"; "worked example (x) of the theory text" → "… of the course's theory companion" (same form as Ch 4).

## Nothing else in 09–12
C-33 (tunneling): no occurrence in 09–12. No other accepted finding has its text in 09–12. ch10.py–ch12.py unchanged.
SKIPPED: none.
