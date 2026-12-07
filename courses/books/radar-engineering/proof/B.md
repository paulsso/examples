# Proofreader B: radar-engineering book (reading order 12 -> 01, then 00)

(Summary to be added at the top when finished.)

## Chapter 12 (12-fmcw-sar.md)

Read in full. All program output reproduced (ch12.py exit 0). I re-derived
the beat phase, coupling `ṙTf_c/B`, walk `2ṙB/c`, `B_d = 2v/D`, minimum
antenna area, PRF window, quartic phase `πλ³R₀/(32D⁴)`, stationary-phase
`R₀/D(f_η)`, and recomputed by hand: Ex 12.2–12.3, 12.8, 12.10–12.15,
12.19–12.23, 12.28–12.29, and every exercise answer (12.1–12.33). All agree.
Sign conventions (range rate positive receding, tx·rx*; SAR exp(−i4πR/λ),
positive Doppler closing) are stated in the opening and used consistently;
the stretch claim (`stretch_beat_signal` = rx·tx*, `R = −cf/(2k)`) matches
radar.py lines 762–788. All link texts match their targets (script
B-work/links.py over the whole book: no mismatches).

### B-1  [3 cross-ref convention] [severity: imprecise] [confidence: high]
File: 12-fmcw-sar.md, throughout
Text: e.g. "(Chapter 6), the matched filter (Chapter 5) ... (Chapter 8)" (line 3)
Problem: ~38 bare, unlinked references to this book, against the book's rule
that every reference to this book is a Markdown link. Lines: 3 (Chapter 6, 5, 8),
9 (Chapter 8 ×3; "Sections 12.1.1, 12.2.1 and 12.3.2"), 31 (Chapter 6),
46 (Chapter 1), 79 ("Sub chapter 12.2"), 100 (Chapter 6's), 108 (Section 12.1.3),
172 (Chapter 2, Chapter 6), 180 (Section 12.1.3), 267 (Chapter 8),
347 (Section 12.2.2), 411 (Sub chapter 12.4), 468 (Chapter 2), 490 (Section 12.3.3),
540 (Section 12.4.2), 548 (Section 12.3.2), 552 (Chapter 2), 570 (Chapter 8's),
578 (Chapter 8), 590 (Section 12.4.2), 600 (Chapter 6), 615 (Chapter 6),
702 (Chapter 1), 718 (Chapter 2), 732 (Sub chapter 12.3), 751 (Chapter 8),
764 (Section 12.3.3), 779 (Chapter 5), 783 (Section 12.3.2), 881 (Section 12.3.2).
Fix: link each, e.g. `[Chapter 6](06-pulse-compression.md)`,
`[§12.1.3](#1213-stretch-processing-and-the-cheap-adc)`; write "Section 12.x.y" as
"§12.x.y" link. (Sister-course mentions, python-audio Ch 6/8, are correctly plain.)
Verified: B-work/barerefs.py (strips links and code, lists bare refs).

### B-2  [1 engineering] [severity: imprecise] [confidence: low]
File: 12-fmcw-sar.md, §12.4.3, after Example 12.31 (line ~950)
Text: "A real 4 m antenna has twice the gain on transmit and on receive, which the flat-beam model leaves out and which would restore the image SNR"
Problem: twice the gain each way gives +6 dB of echo power, which restores the
*peak*. Whether it "restores" the SNR depends on the processor: the course's
azimuth filter is all-pass over the whole PRF band, so image noise does not
depend on D and the statement holds; a processor that keeps only the Doppler
band B_d halves the noise for D = 4 m, and the SNR ends 3 dB *better* (point-
target SAR SNR ∝ N·G² ∝ (1/D)·D² = D). Not wrong as written for the course
code, but a reader may take "restore" as the general law.
Fix (optional): "...which would restore the image peak (and, with a processor
that keeps only the Doppler band 2v/D, raise the SNR by 3 dB, since the
noise bandwidth halves); only the resolution would suffer."
Verified: radar equation with N coherent pulses; module code lines 1555–1566
(azimuth filter is a pure phase over all f_η).

Language (12-fmcw-sar.md): none found.

## Chapter 11 (11-tracking.md)

Read in full. Re-derived by hand: the DWNA wander `k³/3 − k/12`, the
steady-state DARE algebra (`β²S = σ_w²T⁴`, `(α + β/2)² = 2β`, closed-form P),
closed-loop matrix, trace/determinant, `u`-quadratic and Kalata's form, the
Benedict–Bordner series (`α⁴/32`), Jury conditions (python-audio THEORY Ch 7
does state them, line ~931), VRR formula, lag and velocity lag, `r/√S = a/σ_w`,
Λ < 8 complex-pole proof, gate area, M-of-N and the K-miss mean time. Every
exercise answer recomputed (11.1–11.30): all correct. The computational-
physics citation (§2.1.1, "never form A⁻¹") checks. Exercise 11.10 correctly
says `P₁₁ = K₁σ_v²` at every step (course-errors item). No bare references.
Citations in Further reading all look right to me (Kalman 1960, Benedict–
Bordner 1962, Kalata 1984, Bar-Shalom–Tse 1975, Blom–Bar-Shalom 1988, Reid
1979, Kuhn 1955, Blackman–Popoli 1999).

### B-3  [1 maths wording] [severity: imprecise] [confidence: medium]
File: 11-tracking.md, §11.1.2, after Example 11.3 (line ~140)
Text: "its position entry goes as `T⁴`, so a radar that looks five times less often must allow 625 times more position wander per look"
Problem: `Q₁₁` is a variance; 625 = 5⁴ is the ratio of variances. The position
wander (a standard deviation, as the chapter uses "wander" in Example 11.4)
grows 25 times.
Fix: "...must allow 625 times the position variance per look (25 times the
standard deviation)."
Verified: Q₁₁ = 0.25 vs 156.25 m² (Example 11.3); √625 = 25.

### B-4  [6 language/clarity] [severity: typo] [confidence: medium]
File: 11-tracking.md, after Example 11.23 (line ~845)
Text: "Example 11.20 showed a mistuned filter's leaving it."
Problem: elliptical possessive ("a mistuned filter's [innovations] leaving it")
reads as broken; and it was Example 11.21 that showed innovations actually
leaving the gate (Example 11.20 shows the steady residual exceeding it for a
filter that is correctly tuned for DWNA but faces a manoeuvre).
Fix: "Examples 11.20 and 11.21 showed a manoeuvre driving the innovations out of it."
Verified: read Examples 11.20–11.21.

## Chapter 10 (10-phased-arrays.md)

Read in full. Re-derived: steering sign (carrier e^{+i2πft}, element reached
earlier sees +k x_m sin θ; matches `ula_steering_vector`), geometric series,
L'Hôpital limit, nulls, squint, fill-time band `0.886/T_fill`, HPBW/arcsine,
lopsided-beam edges (54.151°, 67.144°, endfire at 70.83°), scan loss and
`R_max ∝ √cos θ₀`, grating-lobe condition, element counts `G(1+sin)²/(4π)`,
monopulse Σ/Δ and noise formula (`θ_3dB/(1.392√(2SNR))`), MVDR Lagrangian,
Sherman–Morrison, null depth, Beta mean (RMB), `K = 2N − 3`. Every exercise
(10.1–10.25) recomputed: correct. Sister citations check: python-audio Ch 8
(windows), comp-phys §1.1 and §2.2.1, QM §1.3.2 (`d sin θ = nλ`, Davisson–
Germer). The `|AF| = −1` remark at ψ = 2π (course-errors item) is handled
correctly (line ~176). Ex 10.13 uses 13.2 dB → 165.89 km, consistent with Ch 1.

### B-5  [1 engineering] [severity: error] [confidence: high]
File: 10-phased-arrays.md, §10.4.2, after Example 10.27 (line ~868)
Text: "In the near sidelobes, at 10° and 5°, the loss stays under 1 dB."
Problem: 5° is not in a sidelobe. The 16-element broadside beam has its
half-power edge at 3.18° and its first null at 7.18° (Example 10.21), so 5°
is on the main lobe's skirt (the uniform response there is −8.57 dB, above the
−13.15 dB peak sidelobe). Only 10° (between the nulls at 7.18° and 14.48°)
is in the first sidelobe.
Fix: "In the first sidelobe, at 10°, and even on the skirt of the main lobe,
at 5°, the loss stays under 1 dB."
Verified: nulls at sin θ = q/8 → 7.18°, 14.48°; HPBW 6.359° (Example 10.10);
Example 10.27 table.

### B-6  [2 numbers] [severity: error] [confidence: high]
File: 10-phased-arrays.md, after Example 10.29 (line ~943)
Text: "at `K = 29` exactly 3.01 dB; halving that takes `4N`, and `10N` still leaves 0.42 dB"
Problem: halving the 3.01 dB mean loss (to 1.5 dB) takes K ≈ 51 ≈ 3.2N;
at K = 4N = 64 the loss is already 1.14 dB, about 38 % of 3 dB. Even the
table's K = 48 = 3N row (1.59 dB) is nearly half.
Fix: "halving that takes about `3N` (1.59 dB at K = 48; 1.5 dB at K = 51), `4N`
leaves 1.14 dB, and `10N` still leaves 0.42 dB".
Verified: −10 log₁₀((K + 2 − N)/(K + 1)) for N = 16 (B-work/ch10_check.py):
K = 48 → 1.587, 50 → 1.513, 51 → 1.478, 64 → 1.14 dB.

### B-7  [4 notation] [severity: imprecise] [confidence: medium]
File: 10-phased-arrays.md, §10.1.2, "Nulls, the Main Beam and the Aperture Transform" and Example 10.5 (lines ~157–176)
Text: "with `u = (D/λ) sin θ`" (line 157), then "and `u = λ/d = 2`" (163), "at `u = 0.9375` its sidelobe is 48 % larger", "At `u = 2`, `ψ = 2π`" (176)
Problem: `u` is defined as `(D/λ) sin θ` (Chapter 2's normalized variable) and
within a few lines used for `sin θ − sin θ₀` (the table's first column); with the
first definition (`D = Nd = 8λ`) `u = 2` would be `sin θ = 0.25`, the second null,
not the grating lobe. §10.2.1 then uses `u = sin θ` again.
Fix: in Example 10.5's lead-in and the paragraph after it, write
"`sin θ − sin θ₀ = λ/d = 2`", "at `sin θ − sin θ₀ = 0.9375`", "where
`sin θ − sin θ₀ = 2`, `ψ = 2π`", or say explicitly "write `u = sin θ − sin θ₀`
from here on".
Verified: read lines 155–176 and §10.2.1 line 299.

### B-8  [3 cross-ref convention] [severity: imprecise] [confidence: high]
File: 10-phased-arrays.md, lines ~499 and ~613
Text: "Chapter 1's 40 dBi gain at 3 GHz" (Example 10.16 lead-in); "compare with Chapter 6" (Exercise 10.15)
Problem: bare unlinked references to this book.
Fix: `[Chapter 1](01-radar-equation.md)'s`; `compare with [§6.3.2](06-pulse-compression.md#632-the-price-of-a-taper)`.
Verified: B-work/barerefs.py. (Line 9's "the Chapter 10 functions of `radar.py`" names a module section, fine.)

### B-9  [5 citations] [severity: imprecise] [confidence: high]
File: 10-phased-arrays.md, Further reading (lines ~971–974)
Text: "T. T. Taylor, *Design of line-source antennas for narrow beamwidth and low side lobes*, IRE Transactions on Antennas and Propagation, 1955." (also Capon, Reed–Mallett–Brennan, Carlson)
Problem: these four journal articles are in book-title form (title in italics,
no quotes, journal roman, no volume/pages), against the "same form as THEORY.md"
rule. (THEORY.md's Further reading is not merged when a course has chapters, so
these entries must stay; they only need the right form.)
Fix: use THEORY.md's form, e.g.
T. T. Taylor, "Design of line-source antennas for narrow beamwidth and low side
lobes", *IRE Transactions on Antennas and Propagation* AP-3, 16–28 (1955);
J. Capon, "High-resolution frequency-wavenumber spectrum analysis",
*Proceedings of the IEEE* 57, 1408–1418 (1969); I. S. Reed, J. D. Mallett and
L. E. Brennan, "Rapid convergence rate in adaptive arrays", *IEEE Transactions on
Aerospace and Electronic Systems* AES-10, 853–863 (1974); B. D. Carlson,
"Covariance matrix estimation errors and diagonal loading in adaptive arrays",
*IEEE Transactions on Aerospace and Electronic Systems* 24, 397–401 (1988).
Verified: compared with THEORY.md Further reading (lines 2504–2532) and
site/BOOKS.md; Carlson volume/pages from memory (confidence medium on pages).

Language (10-phased-arrays.md): none found.

## Note on the bibliography (after the coordinator's correction)

B-work/cites.py (joins paragraphs and wrapped Further-reading items) finds
every author–year mention in Chapters 00–12 matched by an entry with the same
year in some chapter's own Further reading. No orphan citations found.
(False positives ignored: "Its 2001", "Monte Carlo 2000"; "Harris's (1978)"
matches Ch 6/Ch 8's Harris 1978.)

## Chapter 9 (09-cfar-clutter.md)

Read in full. σ² convention (total complex power, Ch 4's 2σ² → σ²) stated in
the opening and used consistently, including the Rayleigh density of §9.1.1
and Exercise 9.1 (proof-known item: OK). Re-derived/recomputed: exponential
tail and 1 dB → ×17, Example 9.2 rows, false-alarm rates, gamma MGF and CA
`P_fa`, α for N = 4, 8, 16, 32, 64; large-N expansion and the `30/N` rule;
Swerling 1 known-noise and CA forms (21.14 dB, 23.15 dB), interferer and
clutter-edge formulas (0.3953, 0.1319, 5.876e-4), Rényi representation and
Σ1/(N−i) = 1.2974, strong-interferer limit, table line "safe once N − k + 1",
median gate → 2⁻¹⁶ (python-audio THEORY Ch 9 has `2⁻¹⁶ = 1.53·10⁻⁵`: OK),
clutter cell area and annular sector, rain V_c and η (5.708e-10 at 3 GHz),
SCR/CNR table, Weibull and K thresholds, ν = ½ ≡ Weibull c = 1 proof, fixed-
threshold leak 2.117e-3 (asymptotic K₁). All exercises 9.1–9.25 recomputed:
correct. Callback to Example 4.22 (2.55 dB) checks.

### B-10  [3 callback] [severity: imprecise] [confidence: medium]
File: 09-cfar-clutter.md, after Example 9.25 (line ~779)
Text: "far beyond the cancellers of [§8.2.2](…) (27 dB two-pulse and 51 dB three-pulse against a 0.15 m/s clutter spread)"
Problem: 27.05/51.10 dB are Chapter 8's figures at X band (Example 8.13:
σ_f = 10 Hz at 10 GHz = 0.15 m/s, 1 kHz PRF). Example 9.25's radar is the 3 GHz
S-band radar; there the same 0.15 m/s spread is σ_f = 3.0 Hz and the cancellers
give 37.5 dB (Exercise 8.11) and about 72 dB. The conclusion (both short of the
88 dB CNR) still holds, but the quoted figures belong to another radar and the
band is unstated.
Fix: "(at X band, 27 dB two-pulse and 51 dB three-pulse against a 0.15 m/s
clutter spread; at this radar's 3 GHz, 37.5 dB and about 72 dB)".
Verified: Ch 8 Example 8.13 and Exercise 8.11 (σ_f = 3.002 Hz, I₂ = 37.50 dB);
I₃ ≈ PRF⁴/(8π⁴σ_f⁴) = 10¹²/(8π⁴ · 3.002⁴) → 72.0 dB.

Language (09-cfar-clutter.md): none found.

## Chapter 8 (08-doppler-processing.md)

Read in full. Doppler sign (carrier e^{+i2πf₀t} mixed down by e^{−i2πf₀t},
phasor `a e^{−i4πR/λ}`, v > 0 closing, f_D > 0) stated and used throughout;
the forward note to §12.2.1 (tx·rx*, range rate positive receding, closing
target at negative slow-time frequency) agrees with Ch 12's opening and
§12.2.1 (proof-known item: OK). The module's `fmcw_*` velocity span is not
quoted here (OK). Staggered-PRF residues in [0, p) with the closing-target
assumption are stated (course-errors item: OK). Recomputed: Examples 8.1–8.26
and Exercises 8.1–8.21 by hand (folding table, blind speeds, R_u·v_u = cλ/8,
two-/three-pulse quadratic forms and expansions, Parseval mean, notch width
closed form, Gaussian correlation and correlation time, Hann sums, scalloping,
Dirichlet at 12.5 bins, CRT traces, 2 sin(π/15) → −7.62 dB, 2Q(·) column).
All correct except B-11.

### B-11  [2 numbers] [severity: imprecise] [confidence: high]
File: 08-doppler-processing.md, Example 8.2 output (line ~165) and examples/ch08.py lines 70–76
Text: "     30         2001.3846                       2001.3848   1.0001e-07"
Problem: the relative difference at 30 m/s is β/(1 − β) = 1.00069e-07, which
rounds to 1.0007e-07, not 1.0001e-07. The program computes
`F0*(C+v)/(C-v) - F0` in double precision, which cancels ~16 digits down to
~7 and leaves an error of ~6e-4 in the relative difference. The program's
`CHECK_CLOSE(rel, beta/(1-beta), 1e-6)` passes only because the tolerance
(apparently absolute) is ten times the quantity checked, so the check is vacuous.
The prose does not quote the wrong digit, but the printed table does.
Fix: compute the exact shift without cancellation, e.g.
`exact = first / (1 - v / C)` or `F0 * 2 * v / (C - v)`, and check `rel`
with a relative tolerance (≈1e-9). The row then prints 1.0007e-07.
Verified: exact rational arithmetic (fractions.Fraction): 1.0006924e-07,
1.0006933e-06, 2.5017933e-05 for 30, 300, 7500 m/s.

### B-12  [3 cross-ref convention] [severity: imprecise] [confidence: high]
File: 08-doppler-processing.md
Text: bare section references: "the subject of §8.1.3" (238), "Doppler
resolution of §8.3.1" (342), "(§8.2)" (417), "(§8.4)" (439), "the blind speeds
of §8.1.3" (533), "sidelobes of §8.3.2" (947), "in §8.1.2" (983), "folding of
§8.1.3" (1188), "the subject of §8.4" (1244), "and §8.3.3 showed" (1250).
Problem: unlinked references to this book.
Fix: link each, e.g. `[§8.1.3](#813-slow-time-aliasing-and-blind-speeds)`.
Verified: B-work/barerefs.py.

Language (08-doppler-processing.md): none found.

