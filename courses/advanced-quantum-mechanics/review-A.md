# Review A — advanced-quantum-mechanics THEORY.md

## Summary

10 findings (A-1 … A-10). THEORY.md is in very good shape: every quoted output line matches a fresh
run, every anchor resolves, and nearly every derivation and exercise answer survived an independent redo.

| category | error | imprecise | typo | total |
|---|---|---|---|---|
| 1 physics/maths | 1 (A-5) | 5 (A-2, A-3, A-6, A-7, A-8) | – | 6 |
| 2 numbers | – | 1 (A-4) | – | 1 |
| 3 code vs text | – | – | – | 0 |
| 4 cross-references | – | 1 (A-9) | – | 1 |
| 5 citations | – | – | – | 0 |
| 6 language/form | – | – | 2 (A-1, A-10 = 5 grouped items) | 2 |

Five most serious:
1. A-5 (Ch 10) Lindblad derivation: `K₀ = I − (iH + ½Σ L_k†L_k)dt` lacks the rates γ_k, so the Kraus set is
   not trace-preserving and does not give the equation printed below it.
2. A-7 (Ch 12) Dirac Landau levels: `n = n_L + ½ + σ/2` and the spin-up/spin-down pairing are reversed for
   qB > 0 (correct only for an electron with |qB|); should be `n_L + ½ − σ/2`.
3. A-6 (Ch 9) hierarchy table gives hyperfine ∝ (Zα)⁴; it is α(Zα)³ (|ψ(0)|² ∝ Z³).
4. A-4 (Ch 6 Ex 7) printed δ₀ = 1.36e-8 and σ/(4πR²) = 1.9e-10 are Numerov error (exact 1.67e-10 and
   3.6e-13, p-wave dominated), contradicting the answer's "σ comes from the p wave".
5. A-2 (Ch 4) "exponential … holds well past P ~ 1" mixes survival and transition P; means Γt ~ 1.

Global checks done:
- every ```text block in THEORY.md compared line-by-line with a fresh run of
  theory_examples.py (385/385 pass): all quoted lines appear verbatim.
- every Markdown anchor (internal and to ../quantum-mechanics, ../quantum-field-theory,
  ../quantum-field-dynamics worktrees, ../computational-physics, ../algorithms)
  resolves to an existing heading (anchors.py).
- every ```python test sketch executed against aqm.py (sketches.py).

## Chapter 1
No errors found. Checked: Bloch ball, HJW, Gleason, Naimark, trine numbers,
Exercises 1–7 redone by hand (S=0.5623351, S_E=0.3812641, 1/3 bit, log2(3/2),
Werner purity/PT eigenvalues).

## Chapter 2
No physics errors found. Checked Θ construction, Kramers argument, eigenvalue phase
argument, Ex 1–7 (d^1(π) action, rhombic levels 0, 0.8, 1.2, dimer energies).

## Chapter 3

### A-1  [6] [typo] [confidence: high]
File: THEORY.md, Chapter 3, Worked example (line ~568)
Text: "`⟨1 1; 1 −1|0 0⟩ = 1/√3 = 0.577350`, as the spec asks."
Problem: leftover authoring note — "the spec" is an internal planning document the reader has never seen.
Fix: "`⟨1 1; 1 −1|0 0⟩ = 1/√3 = 0.577350`, as Exercise 1 derives."
Verified: read; no "spec" exists in the course.

(Rest of Chapter 3 checked: 3j definition and symmetries, tensor-operator commutators, W–E in bra
normalization and ⟨J‖J‖J⟩, Sakurai ket-normalization remark, swap rule, 2916 = 54², projection-theorem
reduced elements (2/3)√15 and (4/3)√(3/2), Ex 1–7 redone by hand, μ_B/h CODATA 2022 = 13.9962449 GHz/T,
27.99249 / 28.00872 GHz.)

## Chapter 4

### A-2  [1] [imprecise] [confidence: high]
File: THEORY.md, Chapter 4, Theory, "Where it fails" (line ~723)
Text: "the decay of a level into a flat continuum is exponential, `P = e^{−Γt}`. That holds well past `P ~ 1`"
Problem: `P` here is the survival probability (as in the bullet just above, `1 − P ≈ …`), which
starts at 1, so "well past P ~ 1" is meaningless; two paragraphs up `P` is the transition probability.
The intended statement is that the exponential holds well past `Γt ~ 1` (where first order, P_trans = Γt, fails).
Fix: "… is exponential, `P_surv = e^{−Γt}`. That holds well past `Γt ~ 1`, where first order breaks down, because …"
Verified: read against lines 712–721 and 696.

(Rest of Chapter 4 checked: sinc² FWHM 4·1.39156/t, area 2πt, Rabi expansion, finite-band self-energy
ln((W/2+E)/(W/2−E)) → 4V²E/(δW) and 0.227833, NV²t² = 0.0018023, 16√2/27, (2/3)^8 α^5 derivation from
A = ω³|d|²/(3πε₀ħc³) redone symbolically, radial integral and 2^15/3^10, Ex 1–7 recomputed
(Vt = 0.53217, P = 0.25746; T + 2/Γ = 260.169; P(2s) = 1/4; A·μ/m_e, λ = 4/(3R∞)·m_e/μ = 121.57 nm;
P₁ = 32/(9π²)).)

## Chapter 5

### A-3  [1] [imprecise] [confidence: medium]
File: THEORY.md, Chapter 5, Exercise 3 answer (line ~1082)
Text: "Spin 1 at θ = π/3: γ = −π. On the equator, Ω = 2π: spin ½ gets −π, a sign flip observable against an unrotated beam; spin 1 gets −2π ≡ 0."
Problem: the question asks "Which of these is observable?". The answer singles out spin ½ on the equator,
but spin 1 at θ = π/3 also gets γ = −π, the same observable sign flip. As written the reader is led to
think only the spin-½ case is observable.
Fix: "Spin 1 at θ = π/3: γ = −π, a sign flip. On the equator, Ω = 2π: spin ½ also gets −π; spin 1 gets −2π ≡ 0, which no interference experiment can see. The two −π cases are observable against an unrotated beam."
Verified: γ = −jΩ redone (A_φ = ⟨J_z⟩ − j); j = 1, Ω = π gives −π.

(Rest of Chapter 5 checked: adiabatic-expansion equation, η = ħα/(8V²), first-order LZ 2πV²/(ħα) via the
Fresnel integral, Berry connection gauge law, A_φ = −sin²(θ/2), Aharonov–Anandan rotating-frame expansion
cos θ′ ≈ cos θ − (ω/ω₀)sin²θ, AB numbers 1.5193 rad and 4.1357 mT, Ex 7 Chern numbers and the sign
C = −deg(d̂) by an independent 400×400 degree integral and my own FHS code (ch5.py): m = −3, −1, 1, 3 →
deg 0, +1, −1, 0; C 0, −1, +1, 0 — agrees.)

## Chapter 6

### A-4  [2] [imprecise] [confidence: high]
File: THEORY.md, Chapter 6, Exercise 7 output block (line ~1398) and answer (line ~1372)
Text: "delta_0(kR = 0.001) = +1.36e-08 (mod pi), sigma/(4 pi R^2) = 1.9e-10" / "σ then comes from the p wave, ∝ k⁴"
Problem: both printed numbers are Numerov discretization error, not physics. From the closed-form
square-well matching at K₀R = 4.493409, kR = 0.001: δ₀ = 1.67e-10 (≈ k³/6), δ₁ = −3.33e-10 (≈ −k³/3),
σ/(4πR²) = 3.6e-13, 92 % of it p wave. The program's δ₀ is 80× too large, and its σ/(4πR²) = 1.9e-10 is
entirely that s-wave error (δ₀²/k² = 1.85e-10), i.e. the opposite of the prose's "σ comes from the p wave".
The check itself (|a| < 1e-3 R) is fine.
Fix: print δ₀ and σ from `square_well_phase_shift`-style closed-form matching (δ₀ = 1.67e-10, σ/(4πR²) = 3.6e-13),
or drop the σ value from the line. Optionally in the answer: "σ then comes mainly from the p wave (s and p
both ∝ k⁴; δ₁ ≈ −2δ₀, so p carries 12/13)".
Verified: ch6.py (spherical Bessel matching, k = 0.001, 0.01, 0.05).

(Rest of Chapter 6 checked: G₀⁺, Born central formula, Yukawa Born, Rutherford limit, Born validity
2m|g|/(ħ²μ), square-well a and a_B, all table rows (Born columns, a/R closed forms), σ_B integral, Ex 1
(11.3757 fm, 517.63 fm², 45.50 fm), Ex 4 δ₁ = −3.31348e-4, Ex 5 κR = 0.045676, E = −1.04316e-3, Ex 6
20.41 b / 2.77 b, Ex 7 root 4.493409 between π/2 and 3π/2.)

## Chapter 7
No errors found. Checked: S₁, |dƛ/dx|, Airy length, connection formula, Maslov counting (hard wall ½,
smooth ¼), quartic I = Γ(¼)²/(6√(2π)) = 0.874019 and c = 1.37651, p²+x⁴ scaling 2^(−2/3), Gamow 2G and
its R→0 limit, Geiger–Nuttall slope 1.7034, instanton prefactor mapped onto Zinn-Justin's
V = ½x²(1−√g x)² form (g = 1/(4a²), ΔE = 2/√(πg) e^(−1/(6g)), −71g/12 = −71/(72S₀)), √(e/π) = 0.93019,
all six α-decay Z_d/√Q values and measured log10 t½ (from NUBASE half-lives), 21.4 decades, 45 %, eleven
decades; Ex 1–7 recomputed (Morse levels, bouncer 2.3203 vs 2.33811, 0.016782 → 0.014024).

## Chapter 8
No errors found. Checked: slice kernel and prefactor, lattice-oscillator matching (cos ω̃ε = 1 − ω²ε²/2,
M = m sin(ω̃ε)/(ω̃ε), ω̃ = ω(1 + ω²ε²/24)), Euclidean analogue and −ħω³Δτ²/48, Mehler K(−0.5, 0.3; 1) =
0.38207 − 0.20775i by hand, Van Vleck, Maslov/principal-root argument, prepoint identity, Ex 1–7 redone
(cot(1)/2, −1/sin 1, 1/(2 sinh 1), ½coth 1, arccosh 1.125, (0.999)^(−499.5) = 1.64831, √(tanh 5/π)).

## Chapter 9
No errors found. Checked: ⟨H_rel⟩, ⟨H_SO⟩, ⟨H_D⟩ (Darwin redone from |ψ(0)|²), E_nj, all µeV entries of
(a) from E₂²/mc² = 22.641 µeV, α⁴mc²/32 = 10.949 GHz = 0.36523 cm⁻¹, Dirac difference 0.36 MHz, ξ = 2ΔE_fs/3,
slopes, B* = 0.7823 T, hyperfine formula (5.886 µeV), reduced-mass and a_e factors, 56 ppm; Ex 1 (α²Ry/54,
/162), Ex 2 algebra both branches and l = 0, Ex 4 block and eigenvalues, Ex 5 (3.8386 GHz, 2.756e4 V/m),
Ex 6 (Bethe–Salpeter formula reproduces (128√6/243)² at n = 2; bound sum 3.6633 = 81.4 %), Ex 7 Breit
(17/8 − 3/2)α² = 33 ppm, Ex 8 Bethe 1039.3 MHz (1.75 % low).

## Chapter 10

### A-5  [1] [error] [confidence: high]
File: THEORY.md, Chapter 10, Theory, "The Lindblad equation" (line ~2172)
Text: "`K₀ = I − (iH + ½Σ L_k†L_k)dt` and `K_k = √(γ_k dt) L_k`"
Problem: with `K_k = √(γ_k dt) L_k`, `Σ_k K_k†K_k = I + O(dt²)` requires the rates in `K₀` too:
`K₀†K₀ = I − Σ L_k†L_k dt` (as written) plus `Σ γ_k L_k†L_k dt` from the jumps is not `I` unless all γ_k = 1,
and the equation derived just below (with `γ_k` inside the anticommutator) does not follow from these
Kraus operators.
Fix: "`K₀ = I − (iH + ½Σ_k γ_k L_k†L_k)dt` and `K_k = √(γ_k dt) L_k`"
Verified: expanded K₀ρK₀† + Σ K_kρK_k† to first order in dt by hand.

(Rest of Chapter 10 checked: Choi matrix of transpose = SWAP, T₂ from √(γ_φ/2)σ_z, OBE steady state and
power-broadened FWHM, cat coherence and parity formula R = (e + c)/(1 + ce), all (b) and (c) numbers,
Ex 1–8 recomputed (Choi eigenvalues {0, 0, 0.3, 1.7}; thermal eigenvalues 0, 1, 1, 2; γt = −ln(7/8);
P₁₀ = 0.780546, P₁₀₀ = 0.975627, N = 246 (P₂₄₅ = 0.98998, P₂₄₆ = 0.99002); z(0.1) = e^0.2).)

### A-6  [1] [imprecise] [confidence: high]   (Chapter 9, found on re-read)
File: THEORY.md, Chapter 9, Theory, hierarchy table (line ~1920)
Text: "| hyperfine structure | `(Zα)⁴mc² · g_p m/M` | the nuclear magnetic moment |"
Problem: the hyperfine splitting scales as |ψ(0)|² ∝ Z³, not Z⁴: the Fermi energy is
(4/3) α(Zα)³ g_I (m/M) mc² / n³. The table puts it in the same Z-power as fine structure, which is wrong
for any Z > 1 (the chapter's own formula, `(4/3) g_p (m_e/m_p) α⁴ m_e c²/n³`, is the Z = 1 case).
Fix: "| hyperfine structure | `α(Zα)³mc² · g_p m/M` | the nuclear magnetic moment |"
Verified: |ψ_ns(0)|² = Z³/(πn³a₀³) (quoted in the same chapter) times μ_B μ_N μ₀; standard Fermi formula.

## Chapter 11
No errors found. Checked: T·HTH angle (cos(θ/2) = cos²(π/8), θ = 1.096057), no-cloning, teleportation
identity against Nielsen–Chuang β_xy labelling (β₁₁ → XZ|ψ⟩), DJ, Grover θ = arcsin(1/32), k_opt = 25,
p values at k = 1, 25; QFT product form and gate count; Ex 2 (cos⁶ + sin⁶ average ½), Ex 4 (2/3), Ex 5
(ZX|Φ⁺⟩ = Ψ⁻), Ex 7 (k_opt = 12, p = 0.999947), Ex 8.

## Chapter 12

### A-7  [1] [imprecise] [confidence: high]
File: THEORY.md, Chapter 12, Theory, "g = 2" (line ~2657)
Text: "`E_n = √(m² + 2nqB)`,   `n = n_L + ½ + σ/2`. Spin-up in Landau level `n_L` is degenerate with spin-down in `n_L + 1`"
Problem: the formula is written for qB > 0 (it takes √(2nqB)). For qB > 0, with σ the eigenvalue of σ_z
along B, a = (π_x + iπ_y)/√(2qB) gives (σ·π)² = 2qB(|↑⟩⟨↑| a†a + |↓⟩⟨↓|(a†a + 1)), so n = n_L + ½ − σ/2:
the zero mode (n = 0) is spin-UP, and spin-DOWN in n_L pairs with spin-up in n_L + 1. Equivalently the Pauli
term −(q/2m)σ·B lowers the spin aligned with B for q > 0. The text's version holds only for a negative
charge with qB read as |q|B (an electron), which the text does not say.
Fix: "`E_n = √(m² + 2n|qB|)`, `n = n_L + ½ − σ/2`, with σ = ±1 the spin along qB. Spin-down in Landau level `n_L` is degenerate with spin-up in `n_L + 1` …" (or state explicitly that σ is measured along −qB, as for the electron).
Verified: ladder-operator algebra above, with [π_x, π_y] = iqB as stated in worked example (c); and the
non-relativistic limit (qB/m)(n_L + ½) − (qB/2m)σ.

### A-8  [1] [imprecise] [confidence: medium]
File: THEORY.md, Chapter 12, Exercise 5 answer (line ~2833)
Text: "With a finite nucleus the level survives a little longer and then dives into the negative continuum."
Problem: with a finite nucleus the 1s level reaches −mc² only at Z_cr ≈ 170–173, i.e. some 35 units beyond
137, not "a little longer". Readers take away the wrong scale.
Fix: "With a finite nucleus the level survives up to Z ≈ 170, where it dives into the negative continuum."
Verified: standard result (Pieper–Greiner 1969; Gershtein–Zeldovich 1969), Z_cr ≈ 172 for a realistic nucleus; not recomputed.

(Rest of Chapter 12 checked: KG current and ρ = (E/m)|φ|², Pauli reduction and π×π = iqB, Dirac–Coulomb
formula, α⁶mc²/16 = 4.8228 neV, Klein-step r = ±√6 and R values, Ex 1 (Dirac→Weyl U and γ₅ = diag(−1,−1,1,1)
redone by hand), Ex 2 KG 2p−2s exact = 29.2013 GHz by 40-digit Decimal (α²Ry/6 = 29.198), Ex 3 commutator and
‖·‖_F = 4|p_⊥|, Ex 4 181.13 µeV, Ex 5 115.159/128.135/132.280 keV, Ex 6 R = 0.016133, Ex 7 Bloch precession,
p = m/√2, 1/(3√3), 1.5527e21 rad/s, 1.9308e-13 m, Ex 8 a_e values.)

## Cross-references
### A-9  [4] [imprecise] [confidence: high]
File: THEORY.md, Chapter 4, Theory (line ~707)
Text: "Rabi's formula `P = (4|V|²/Ω²) sin²(Ωt/2)` with `Ω = √(Δ² + 4|V|²)` (first course, Chapter 7)"
Problem: the cited chapter (QM Ch 7, line ~1324 of its THEORY.md) uses Ω for the bare Rabi frequency (coupling
ħΩ) and W = √(Ω² + Δ²) for the generalized one; this course's own Chapter 10 also uses Ω as the bare Rabi
frequency (`H = −Δ|1⟩⟨1| + (Ω/2)σ_x`). Here Ω means the generalized frequency. A reader following the link,
or reading Ch 4 then Ch 10, meets the same letter with two meanings.
Fix: "with `W = √(Δ² + 4|V|²)`" and `sin²(Wt/2)`, `4|V|²/W²` (and "W" in the next sentence if referenced).
Verified: read QM THEORY.md Ch 7 (lines 1324–1340) and AQM Ch 10.

All other callbacks checked and correct: every anchor resolves; QM Ch 6 has the 16E(V₀−E)/V₀² prefactor,
QM Ch 7 has Rabi and the avoided crossing, QM Ch 8 has R(2π) = −1, QFT Ch 11 has Schwinger α/2π, QFT Ch 8 has
Coulomb-gauge photon quantization, algorithms §1 has the Grover tie-in, internal links (Ch 3→9, 4→10, 5→4,
7→8, 9→3/12, 10→1/4, 12→9) all point at material that is there.

## Further reading
No entry I am confident is wrong. Checked all 63 entries' authors, titles, journal, volume, first page and year
from memory; all match what I know (e.g. Kramers Proc. Amsterdam 33, 959 (1930); Wigner Göttingen Nachr. 1932,
546; Cameron J. Math. Phys. 39, 126 (1960); Creutz–Freedman Ann. Phys. 132, 427 (1981); Bixon–Jortner JCP 48,
715 (1968); Garg AJP 68, 430 (2000); Fukui–Hatsugai–Suzuki JPSJ 74, 1674 (2005); QWZ PRB 74, 085308 (2006)).
Uncertain only on end pages of Kramers (959–972) and Wigner 1932 (546–559) — low confidence either way, not
reported as errors. Every in-text citation has a list entry. Note: "Wigner (1959) proved" (Ch 2) dates the
theorem by the English translation; the theorem is in the 1931 German edition. Acceptable as-is since the
list gives the 1959 edition; optional fix "Wigner (1931; English translation 1959)".

## Language and form (category 6)
### A-10  [6] [typo] [confidence: high]
File: THEORY.md, several places
1. Intro (line ~8): "has four parts: *Theory*, *Worked example*, …" — Chapters 5–12 title the section
   "Worked examples". Fix: "*Worked example(s)*" or rename consistently.
2. Ch 6 "Where it fails" (line ~1240): "The quantum σ tends to 2πa², not to the classical πa², at every
   energy." — "tends to … at every energy" is self-contradictory. Fix: "At high energy the quantum σ tends
   to 2πa², not to the classical πa²; it never approaches πa²."
3. Ch 2 Ex 7 answer (line ~440): "(note the `i` turning `−|0⟩` back into `+i|0⟩`)" is garbled. Fix:
   "(the `i` is needed: `K` turns `i|0⟩` into `−i|0⟩`, and `U` turns that back into `+i|0⟩`)".
4. Test sketches: Ch 5 uses bare `exp`, `pi`; Ch 6 bare `pi` (the others use `np.pi`); Ch 9 uses undefined
   `xi`, Ch 10 `rho0`, Ch 11 `psi`. As written, sketches 5, 6, 9, 10, 11 raise NameError when run
   (sketches.py); 1–4, 7, 8, 12 run and pass. Fix: `np.exp`/`np.pi`, and define `xi = 2*ΔE_fs/3`,
   `rho0`, `psi` in one line each.
5. Chapters 5–8 set inline math as plain text (e.g. "H(R(t))", "θ_n = −(1/ħ)∫…"), Chapters 1–4 and 9–12
   in code spans. Consistency only; no rendering breakage found (no stray `*`/`_` emphasis, no `$`).
