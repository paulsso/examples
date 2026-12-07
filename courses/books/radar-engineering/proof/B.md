# Proofreader B: radar-engineering book (reading order 12 -> 01, then 00)

## Summary

All 13 files read in full (12 → 01, then the Introduction), every example and
exercise number recomputed by hand or script; all 12 programs run (exit 0).
Entries B-1 … B-30 (B-29 is a tally, not a finding).

Counts (primary category):
| category | error | imprecise | typo | total |
|---|---|---|---|---|
| 1 physics/engineering/maths | 1 | 2 | 0 | 3 |
| 2 numbers | 1 | 5 | 0 | 6 |
| 3 cross-references/callbacks | 1 | 9 | 0 | 10 |
| 4 consistency | 0 | 6 | 0 | 6 |
| 5 citations | 0 | 2 | 0 | 2 |
| 6 language | 0 | 0 | 3 | 3 |

Five most serious:
1. **B-23** Intro: "filters and the Z-transform in its [Chapter 7](07-ambiguity-function.md)" links
   the python-audio course's Chapter 7 to this book's ambiguity-function chapter
   (the known link-script failure; "its" is on the previous line).
2. **B-6** Ch 10: "halving that [3 dB SMI loss] takes 4N" — it takes about 3N
   (K ≈ 51); 4N leaves 1.14 dB.
3. **B-5** Ch 10: "In the near sidelobes, at 10° and 5°" — 5° is on the main
   lobe's skirt (first null 7.18°).
4. **B-24** Intro roadmap quotes the module's ±16.223 m/s as the FMCW Doppler
   axis; Ch 12 shows the true span is ±15.81 m/s (proof-known item).
5. **B-11 / B-30** Example 8.2 prints 1.0001e-07 for β/(1 − β) = 1.0007e-07
   (cancellation), and its check (absolute tol 1e-6 on 1e-7) is vacuous; six
   other programs have similar can't-fail checks.
Also notable: B-18/B-25/B-17 (two complex-envelope normalizations, √2 in Ch 5
only; `2E/N₀` quoted next to the `E/σ²` value 18.06 dB in the Intro), B-20
(Mie a/b labels reversed relative to Bohren–Huffman, never stated, though the
proof-known list says Ch 3 states it), B-1/B-12/B-22 (≈ 65 bare references,
mostly Ch 12, 2 and 8), B-28 (journal citations in two formats).

Word budget: Ch 1, 4, 7 and 10 are near 12,500 words; the fixes proposed for Ch 7
(B-13, B-14, B-17) and Ch 10 (B-5, B-6, B-7, B-8) add only a few words each but
need a matching trim.

Proof-known items checked: Intro sister links (B-23 found one); Doppler sign
(consistent in Ch 1, 6, 7, 8, 12, Intro; Ch 8's forward note matches Ch 12);
σ² conventions (stated in Ch 4, 5, 9 and Intro; Ch 3 uses per-quadrature σ
explicitly; formulas carried correctly); FMCW velocity span (Ch 8 does not
quote it; Intro does, B-24); ridge-peak bias (Ch 6 and Ch 7 agree: 3/(π²B²T),
1.52 ns/60.8 Hz and 30 ps/3 ns/3 Hz); brick-wall Bτ < 2.86 and Lambert W
(stated, not contradicted); author–year citations (all matched by chapter
Further-reading entries, B-work/cites.py); Mie labels (B-20).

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

## Chapter 7 (07-ambiguity-function.md)

Read in full. Sign convention (closing target multiplies the echo by
e^{+i2πf_D t}; χ with s*(t − τ) and e^{+i2πft}) stated and consistent with
Ch 8 and `ambiguity_function` (inverse DFT × length). Re-derived: Exercises
7.1, 7.2 (half-turn symmetry), 7.3, 7.6, the Cauchy–Schwarz ceiling, the
frequency-domain form, both Parseval steps of the volume theorem,
∫₀ˣ sinc² = [Si(2πx) − sin²(πx)/(πx)]/π (by differentiation), Dirichlet/
sinc ratio and its x⁴ term (7/360), Woodward constants, shear identity,
ridge height `T(1 − |f_d|/B)`, ΔR = vTf₀/B, the ridge-peak bias
3/(π²B²T) = 1.52 ns and the 60.8 Hz Doppler shortfall (proof-known item;
Ch 6 comparison in my Ch 6 notes), merit factors of all Barker codes,
Barker 7 autocorrelation, the code-search count 2¹⁸ − 2, pulse-train
pair sum and the τ_p < T_r/2 condition, Gaussian ambiguity, its −6 dB
ellipse (2 ln 2) and chirped narrowing √(1 + 16π²σ⁴k²) = 12.606, and every
row of Examples 7.1, 7.13, 7.17, 7.20, 7.22, 7.24, 7.25. All correct except
below. QM book §3.4.3 does contain Gabor's `Δt Δf ≥ 1/(4π)` (OK).

### B-13  [4 notation] [severity: imprecise] [confidence: high]
File: 07-ambiguity-function.md, Example 7.25 lead-in (line ~1397)
Text: "The SAR's Doppler is the edge of its beam, `±v/L = ±1.5 kHz` for a 5 m antenna on a satellite at 7.5 km/s ([§12.3.1](12-fmcw-sar.md#1231-real-and-synthetic-apertures))"
Problem: Chapter 12 calls the antenna length `D` and reserves `L` for the
synthetic aperture `λR₀/D`; the beam-edge Doppler there is `±v/D` (B_d = 2v/D).
`v/L` with L = 5 m contradicts that notation (with Ch 12's L it would be a few
Hz). Also the beam-edge Doppler is derived in §12.3.2 ("Doppler Bandwidth and
the D/2 Law"), not §12.3.1.
Fix: "`±v/D = ±1.5 kHz` for a `D = 5 m` antenna on a satellite at 7.5 km/s
([§12.3.2](12-fmcw-sar.md#1232-azimuth-compression))".
Verified: 12-fmcw-sar.md lines 592–598 (`B_d = 2v/D`, Doppler ±v/D);
7500/5 = 1500 Hz.

### B-14  [2 numbers] [severity: imprecise] [confidence: low]
File: 07-ambiguity-function.md, after Example 7.9 (line ~599)
Text: "At 128 MHz the excess at `2.5/T` is `6.3×10⁻⁴` of a sidelobe of height 0.127, about `8×10⁻⁵`: the `9.6×10⁻⁵T` of Example 7.8."
Problem: 6.3e-4 × 0.127 = 8.0e-5, which is not 9.6e-5; Example 7.8's maximum is
over all delays and |f| ≤ 3/T, where the excess (πf dt)²/6 at 3/T is 9.0e-4
and the sidelobes differ. "about 8e-5: the 9.6e-5" equates two numbers 20 %
apart.
Fix: "... about `8×10⁻⁵`, the size of the `9.6×10⁻⁵T` of Example 7.8 (whose
maximum runs out to `3/T` and over all delays)."
Verified: arithmetic; Example 7.8 caption "over |f| <= 3/T".

Language (07-ambiguity-function.md): none found. Note the link texts
"[Sections 7.2](…) and [7.3](…)" (lines 39, 1222) and "[Chapters 1](…)" are
linked, so not violations, but "Sections" is not the book's "§" style (optional:
"[§7.2](…) and [§7.3](…)").

## Chapter 6 (06-pulse-compression.md)

Read in full. Recomputed: Example 6.1 (SNR per watt −50.01 dB, 2.09 MW, by
hand), widths/ratios of Example 6.2, the stationary-phase spectrum and the
Fresnel form (x₂ = √(BT/2)), group delay −f/k of S*(f), exact cut and the
first-null expansion (1 + 1/(BT))/B, straddle losses, compression gain,
radar-equation bookkeeping (Example 6.10), sinc envelope 1/(π·10.5) → −30.4 dB,
Σw = 0.54N, Hamming W(ν), taper loss 1 + b²/(2a²) = 1.3628 (1.3444 dB),
transmit-taper loss 0.3974 (−4.0 dB), Taylor/Hann rows, NLFM rate ratio 12.5,
completing the square for up- and down-chirps, unmodulated best response
1/(πf_DT), every row of Example 6.19, Exercise 6.18 (40.03 kHz, 80.06 ns,
12.00 m, 0.15 ns), the ridge-tilt derivation δ ≈ 3/(π²B²T) (30 ps, 3.0 ns),
Examples 6.20–6.24 (RVP 0.1131 rad, 22.5π, widths 13.36/15.62 m), Exercises
6.22–6.24. Ridge-tilt bias: Ch 6 (§6.4.2, 3/(π²B²T), half-difference short by
δ → Doppler low by kδ) and Ch 7 (§7.2.2, Exercise 7.15: 1.52 ns, 60.8 Hz)
agree in formula and are numerically consistent (proof-known item: OK). The
stretch ADC statement (reference timed to the window centre, beats in
±B_beat/2) is the corrected version (course-errors item: OK). Cross-chapter
callbacks checked: Ch 10's "−42.68 dB that §6.3.1 found" (Example 6.12 quotes
it) and "1.34 dB as §6.3.2 found" are right; Ch 12's §6.4.3 rx·tx* claim is right.

### B-15  [2 numbers] [severity: imprecise] [confidence: high]
File: 06-pulse-compression.md, Exercise 6.4 answer (line ~160) and text after Example 6.3 (line ~127)
Text: "Example 6.3 measures `0.2499π`; the edge midpoint lies half a sample inside the band edge, a factor `1 − 1/N` with `N = 4000`."
Problem: the outermost midpoint is at t = (N/2 − 1)/f_s = 49.975 μs (Example 6.3
prints it), one sample interval (25 ns) inside T/2 = 50 μs, where the band edge
B/2 is reached; its frequency 4.9975 MHz is (1 − 2/N)·B/2, not (1 − 1/N)·B/2
(which would be 4.99875 MHz). The midpoint is half a sample inside the
*outermost sample*, not inside the band edge. (Line 127's "half a sample
inside the pulse" is right only if "pulse" means the outermost samples.)
Fix: "...the edge midpoint lies one sample interval inside the pulse end
`T/2` (half a sample inside the last sample), a factor `1 − 2/N` with `N = 4000`."
Verified: lfm_chirp t-grid `(n − (N−1)/2)/f_s`; Example 6.3 output
"first and last midpoints t = −49.97500 us, +49.97500 us"; k·49.975 μs = 4.9975 MHz.

### B-16  [3 callback] [severity: imprecise] [confidence: medium]
File: 06-pulse-compression.md, Example 6.1 lead-in (line ~35)
Text: "with the 13.2 dB that [§4.3.3](04-noise-detection.md#433-the-required-snr) found necessary"
Problem: §4.3.3 finds 13.183 dB (Ch 4 line ~1161, "now exact: 13.183 dB") and
notes that the 13.2 dB is Chapter 1's rounded figure. The program uses the
rounded 13.2 dB (Example 6.1 header), so attributing that value to §4.3.3 is
loose.
Fix: "with the 13.2 dB (13.18 dB exactly, [§4.3.3](…)) needed for a 90 %..."
or "with Chapter 1's rounded 13.2 dB (§4.3.3 finds 13.18 dB)".
Verified: grep of 04-noise-detection.md lines 1142–1170.

Language (06-pulse-compression.md): none found.

## Chapter 5 (05-matched-filter.md)

Read in full. σ² convention (total complex power, Ch 4's per-quadrature σ²
flagged as "the same symbol for a different quantity") stated at line ~31
(proof-known item: OK). Re-derived: noise through a filter, boxcar SNR, the
Cauchy–Schwarz proof and North's bound, the factor-2 bookkeeping (√2 RF
convention: complex SNR E/N₀; real crest 2E/N₀), Example 5.5 predictions,
autocorrelation symmetry and bound, Wiener–Khinchin for R_s, Gaussian-pair
efficiency 2r/(1 + r²) and the 1 dB roots (2.024, 0.494), RC response,
‖h‖² = RC/2, η_RC and its stationarity condition (x = 1.2564), brick-wall
y(0), ‖h‖² = 1/B, y″(0) = 2B sinc′(Bτ/2) and the Bτ < 2.86 validity (stated
here and in Example 5.18, matching course-errors), the 2 sin = Si condition,
triangle straddle worst/mean (closed form and small-a expansion), sinc
straddle, Dirichlet scalloping, loss budget (160.56/149.64/117.30 km) and
Exercise 5.20. All numbers check. The "algorithms course, Chapter 10"
citation (line ~305) is right (algorithms/THEORY.md §10 Rabin-Karp, FFT
wildcard matching); it is a sister course outside the book's parameter list
but cited in plain text as required. No bare references to this book.

### B-17  [4 consistency] [severity: imprecise] [confidence: medium]
File: 07-ambiguity-function.md, §7.1.1, "Reading the Surface" (line ~118)
Text: "`|χ(τ, f)|²/E²` is also the fraction of the peak SNR `2E/N₀` of [§5.1.2](…) that survives the mismatch"
Problem: §5.1.2 ends by fixing the book's convention as complex baseband,
"`E/σ² = E/N₀` is the SNR that enters Chapter 4's detection curves", and calls
`2E/N₀` the real-signal (crest) convention. Chapter 7 works at complex
baseband throughout, so quoting `2E/N₀` as "the peak SNR" contradicts the
convention just fixed (the fraction is the same either way).
Fix: "...the fraction of the matched filter's peak SNR (`E/N₀` at complex
baseband, [§5.1.2](…)) that survives the mismatch".
Verified: 05-matched-filter.md lines 165–192 (table: complex-baseband bound
`E/σ² = E/N₀`).

Language (05-matched-filter.md): none found.

## Chapter 4 (04-noise-detection.md)

Read in full. σ² here is per-quadrature (noise power 2σ²), stated in bold at
§4.2.1 with the warning that Chapters 5 and 9 use total power (proof-known
item: OK). Re-derived: the Nyquist transmission-line argument (2ℓB/v modes →
kTB), kT₀ in dBW/dBm, Planck factors, noise floors (all four rows), 4kTRB,
T_e/F conversions, cold-sky 3.83 dB, Friis by temperatures and both orders,
cable-first (3.185 dB), Exercise 4.9 (28.65 dB), attenuator F = L, Rayleigh
density/mean/median, Rice density and its large-A form (tilted Gaussian,
E r = A + σ²/(2A)), ncx2 moments (11, 40), Neyman–Pearson proof, phase-
averaged likelihood, all of Examples 4.14–4.31 (thresholds, Λ values,
Marcum rows, ROC table, 13.183 dB → 166.05 km, Albersheim by hand
(20.589 → 13.115 dB), the P_fa table and per-decade steps, approach-radar
false-alarm rate (2.084e-10, 6.677σ), Dirichlet coherent-sum losses,
R_max ×1.778/×1.577), and Exercises 4.1–4.32. All correct. Sister citations
check: QM §1.1.1/§1.1.2 (cavity modes, Planck), QM Example 1.2 (classical
oscillator energy exponential), comp-phys §1.1.1 and §10.4.1 (autocorrelation
and error bars), python-audio Ch 9 (4 × median, 0.9394).

### B-18  [4 consistency] [severity: imprecise] [confidence: medium]
File: 05-matched-filter.md §5.1.1 (line ~23) vs 01-radar-equation.md (line ~258), 04-noise-detection.md §4.2.1 (line ~502), 06-pulse-compression.md (line ~92), 07-ambiguity-function.md (line ~50), 00-introduction.md (line ~747)
Text: Ch 5: "The course uses the convention `real RF signal = √2 · Re{ s(t) e^{+i2πf_c t} }`, so that `|s(t)|²` is the RF power averaged over a carrier cycle"; Ch 1/4/6/7/Intro: "`x(t) = Re{ s(t) e^{i2πf_c t} }`" (Ch 4 also recovers z by mixing with `2cos`, `−2sin`).
Problem: the book states two normalizations of the complex envelope. With
Ch 4's `Re{z e^{iωt}}`, `|z|²` is twice the cycle-averaged power; Ch 5's
factor-2 argument (complex SNR = `E/N₀`, I and Q noise each `N₀/2`) and the
module's `rect_pulse` ("|s|² is power in W") rely on the √2 form. Detection
results (ratios) are unaffected, but "the course uses" in Ch 5 is contradicted
by four other chapters' formulas.
Fix: either add the √2 in Ch 1 (§1.1.2), Ch 4 (§4.2.1, mixing with `√2 cos`,
`−√2 sin`), Ch 6, Ch 7 and the Intro, or in Ch 5 write "This chapter, like
`rect_pulse`, normalizes the real signal as `√2·Re{…}` so that `|s|²` is the
cycle-averaged power; the other chapters drop the √2, which changes no ratio."
Verified: grep "Re{" over the book; radar.py rect_pulse docstring.

### B-19  [3 cross-ref convention] [severity: imprecise] [confidence: high]
File: 04-noise-detection.md, lines ~159 and ~521
Text: "Chapter 1's dB budget ([§1.3.3](…))"; "Chapters 5 and 9, like many texts, write `σ²` for the *total* power"
Problem: bare unlinked references to this book (the second is the key
warning about the σ² convention and should link to where the other
convention is stated).
Fix: "[Chapter 1](01-radar-equation.md)'s dB budget"; "[Chapters 5](05-matched-filter.md#511-signal-noise-and-a-linear-filter) and [9](09-cfar-clutter.md)".
Verified: B-work/barerefs.py (lines 1163 and 1554 are inside program output; fine).

Language (04-noise-detection.md):
- line ~662: "builds on this idea with ordered-statistic CFAR" → "with order-statistic CFAR" (Ch 9's term).

## Chapter 3 (03-radar-cross-section.md)

Read in full. Re-derived: σ definition and dBsm, the plate's A·G, R ∝ σ^{1/4}
table, scale law, j₁/y₁, circle property |a_n|² = Re a_n (and Exercise 3.6),
n_max counts (7, 66, 120), Rayleigh dipoles (p = 4πε₀a³E₀, m = −2πa³H₀,
(3/2)²·4 = 9, total (8π/3 + 2π/3)k⁴a⁶ → (10/3)(ka)⁴πa²), creeping-wave period
2π/(2 + π) = 1.222, geometrical-optics πa² derivation, ellipsoid πa²b²/c²
(0.785 and 201.06 m²), PO plate integral, first null λ/(2a), half-power
half-width 0.380° vs antenna 0.761°, road sign (50.31 dBsm, 0.186°, 45.69 dBsm
at 0.1°, 185 m), trihedral hexagon (a²/√3) and σ = 4πa⁴/(3λ²), Example 3.18
edge lengths, Exercise 3.14 (0.6806 m), N-scatterer variance 1 − 1/N, aspect
and frequency decorrelation λ/(2L), c/(2L_r), the Rice "dominant + rest"
variance and a = 1 + √2, chi-square-4 tail (1 + 2x)e^{−2x}, Swerling 1 and the
Swerling 3 Laplace-transform derivation step by step, Example 3.24 factors,
Example 3.25 ranges (×0.632, ×0.789), Exercises 3.1–3.23. All correct.
No bare references. Mie labels: see B-20.

### B-20  [4 consistency / 5 citation] [severity: imprecise] [confidence: medium]
File: 03-radar-cross-section.md, §3.2.1 "Multipoles on a Sphere" (lines ~316–335) and Example 3.9 discussion (line ~522)
Text: "`a_n = j_n(x)/h_n(x)`, `b_n = [x j_n(x)]′/[x h_n(x)]′`" … later "In the series `b₁ ≈ −2a₁` … so `a₁ − b₁ = 3a₁` adds them, with the electric twice the magnetic."
Problem: the chapter never says which family is electric and which magnetic;
the only hint (Example 3.9) makes `b₁` the electric dipole and `a₁` the
magnetic one. That is the reverse of Bohren and Huffman (1983), which the
chapter lists in Further reading (but never cites in the text), where `a_n`
is the electric (TM) coefficient `ψ_n′/ξ_n′` and `b_n = ψ_n/ξ_n`. The
proof-known list says Ch 3 notes this swap; the note is not in the chapter
(grep "Bohren": only the Further-reading entry). A reader checking against
Bohren and Huffman will find a and b exchanged without warning.
Fix: after the coefficient formulas add: "Here `a_n` (tangential field ∝ `z_n`)
is the magnetic multipole and `b_n` the electric one, the reverse of the
labels in Bohren and Huffman (1983); the backscatter sum and `Q_sca` are
symmetric under the swap, so no cross section changes." (This also gives the
Further-reading entry an in-text citation.)
Verified: boundary conditions as stated in the text (first family j_n + c h_n
= 0 is the TE/magnetic one); Example 3.9 output b₁/a₁ = −2.0045 with the
electric dipole twice the magnetic in field.

### B-21  [6 language/clarity] [severity: typo] [confidence: medium]
File: 03-radar-cross-section.md
- line ~503–505: "a factor `|K|²`, `K = (ε − 1)/(ε + 2)` (about 0.93 for water at microwave frequencies)" → the 0.93 is `|K|²` (Ch 9 says `|K|² ≈ 0.93`; K itself ≈ 0.96): "(`|K|² ≈ 0.93` for water at microwave frequencies)".
- Example 3.21 lead-in (line ~1159): "A steady phasor of power `P_d` plus a circular Gaussian of power `P_r`" — `P_d` is the chapter's probability of detection two topics later; use `P_s` (or `P_dom`) and `a = P_s/P_r`.

## Chapter 2 (02-antennas-propagation.md)

Read in full. Re-derived: EIRP/density, sky in deg² (41 252.96), λ²/(4π)
from the blackbody argument, Airy Ω_A = (4/π)(λ/D)² (∫J₁²/x = ½), fixed-
aperture vs fixed-gain SNR scaling, Fresnel expansion and 2D²/λ (λ/16), the
midpoint-rule error h²πu sin(πu)/6, sinc metrics and the quadratic
estimate (0.3898; next term +2(πu)⁴/45), J₀ angular integral, Airy metrics
(0.5145, 1.2197, −17.57 dB), circle-vs-line ratios, Ω_A = 1.2025θ₃² and
G = 34 306/θ°², cosine pattern and π/4 limit, Hamming three-sinc
factorization and extra null u² = a₀/(2a₀ − 1) (2.598; 2.5 for 25/46),
parabolic disc 8J₂/x² and η = 3/4, line parabola 5/6, Parseval equivalent
width 1/η_t, Ruze, refraction k = 1/(1 + R_e dn/dh) (−39.2 and −157 ×10⁻⁶/km),
horizons and line of sight, two-ray F, nulls/peaks, slope −40(1 + x cot x),
elevation lobes, Γ = −0.5, attenuated range and Lambert W (W(0.19099) =
0.16236 → 141.02 km), the W series. Every example and exercise (2.1–2.26):
correct. Constant-α closed form via Lambert W stated (proof-known: OK). The
e^{−ikℓ} vs `two_ray_propagation_factor`'s e^{+ikΔ} note is present and
right. Sister citations check: QM §3.3 (uncertainty), comp-phys §5.3.2
(spectral rectangle rule and Gauss–Legendre), python-audio Ch 8.

### B-22  [3 cross-ref convention] [severity: imprecise] [confidence: high]
File: 02-antennas-propagation.md
Text / lines: "returns in Chapter 6" (39); "(§2.1.1)" (278); "derived in §2.2.2" (291); "also in §2.3.2" (321); "comes in §2.2.2" (344); "move Chapter 1's radar" (378–379, split over a line break); "taper `1 − ρ²` of §2.3.1" (653); "(§2.3.1)" (709); "The Hankel transform of §2.2.2" (888); "In pulse compression (Chapter 6)" (991); "from Chapter 6's" (1000); "the reciprocity relation of §2.1.2" (1055); "every other loss of Chapter 1" (1423–1424, split).
Problem: thirteen bare references to this book.
Fix: link each, e.g. `[§2.2.2](#222-the-circular-aperture)`,
`[Chapter 6](06-pulse-compression.md#632-the-price-of-a-taper)`.
Verified: B-work/barerefs.py plus a grep for "Chapter" at line end.

Language (02-antennas-propagation.md): none found.

## Chapter 1 (01-radar-equation.md)

Read in full. Recomputed: all delays (Example 1.1–1.2, radar mile 12.3552 μs,
n − 1 error), duty/average power/energy, Example 1.4 (4002.769 samples,
+3.46 m), the λ/8 and λ/4 phase steps, folded ranges at 1 and 1.1 kHz, the
second-time-around peak (1.406, −17.04 dB), the ladder/gcd unfolding
(1498.96 km), two-triangle sums (flat 2N − d, dip 0.5 at d = 15) and the
anti-phase case, straddle losses, sinc half-power x = 0.443 and the FFT
bin (238 Hz), Example 1.12, energy equivalence, the chirp's ±499.0 kHz
(one sample interval inside, consistent with B-15), power density
(7.9577 μW/m², ×17 000 below sunlight), echo density (6.3326e-13), A_e and
received power (−82.98 dBm, 172.98 dB), kT₀ figures, the budget column
(sums to 21.99), the FMCW energy-form example (7.75 dB, +21.07 → 28.82 dB,
by hand), SNR vs range table, R_max three ways (165.89 km; 13.18 vs 13.2 dB
stated correctly), parameter trades (×1.189, ×1.414, ×1.122, ×0.562, ×1.778),
frequency at fixed dish/gain (95.78/287.33/302.87/90.86 km), apparent RCS
(1.590e-5 m², 903.6 Hz), Example 1.28 and Exercises 1.1–1.32. All correct.
"About 17 orders of magnitude weaker" (5.0e-12 W from 1 MW) checks. QM §3.3.2
(Robertson's inequality) and §3.3.3 citations exist. No bare references
(the python-audio/comp-phys mentions are plain sister citations).
No findings beyond B-18 (the `Re{…}` normalization, shared with Ch 4/5/6/7).

Language (01-radar-equation.md): none found.

## Introduction (00-introduction.md)

Read in full. Every roadmap and "Where intuition fails" figure compared
with its chapter: Ch 1 (149.9 km, 21.99 dB, 12.04 dB, 165.89 km with 13.2 dB,
10.103 km, −47.99 dBsm), Ch 2 (7.947 m², 0.886λ/D, 1.22λ/D, 4.12√h, 141.03 km,
0.850), Ch 3 (3.6550 at 1.028, 41.46/36.68 dBsm, 13.18/21.14/17.30 dB, 7.96 dB,
10.20 vs 10.30 dB), Ch 4 (−173.98, 2.185/9.591 dB, 7.92 dB, 2.55 dB), Ch 5
(18.06 dB, 0.89 dB, 6.02 dB), Ch 6 (1000, 14.99 m, −42.7 dB, 1.34 dB, ×1.47,
75 m, 250 kHz), Ch 7, Ch 8 (14.99 m/s, 41 dB, 51.10 dB, −29.90 m/s, 839.4 m/s),
Ch 9 (2.01/9.45 dB, 0.93→0.40, 0.91, 25.94 dBsm, 2117, ×17.1), Ch 10 (6.359°,
12.993°, −46.18°, −124.9 dB, 12.006 dB), Ch 11 (0.36/0.08, 6 m, 0.972, 3e-6,
466/40 m), Ch 12 (2.6060 MHz, 0.886 m, 4.3 cells, 8.24 dB): all match except
B-24. Doppler sign and FMCW exception stated consistently with Ch 1, 8, 12.
σ² paragraph matches Ch 4/5/9 (proof-known: OK). The bibliography sentence
should be revisited in light of the coordinator's note (THEORY.md not merged)
but as written ("the lists are merged") is about chapter lists, so fine.

### B-23  [3 cross-ref] [severity: error] [confidence: high]
File: 00-introduction.md, "What you need to know beforehand" (lines ~463–464)
Text: "filters and the Z-transform in its [Chapter 7](07-ambiguity-function.md);"
Problem: this is the python-audio course's Chapter 7 (filters, Z-transform), but
the link-everything script turned it into a link to this book's Chapter 7, the
ambiguity function (exactly the failure proof-known warned about: "its Chapter N"
skipped only when on one line; here "its" ends line 463).
Fix: "filters and the Z-transform in its Chapter 7;" (plain text, no link).
Verified: python-audio/THEORY.md line 918 "## 7. Filters: Z-transform, poles,
stability, phase"; grep of every "its [Chapter" / "course, [Chapter" in the
Intro — this is the only one (lines 463, 465, 466 otherwise plain).

### B-24  [2 numbers / 4 consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md, roadmap for Chapter 12 (line ~320)
Text: "and 128 chirps add a Doppler axis of ±16.223 m/s."
Problem: ±16.223 m/s is the module's span, computed with the 77 GHz sweep-
start wavelength. Chapter 12 (§12.2.2, "Which Wavelength?", Example 12.15 and
Exercise 12.15) shows the range-FFT phase follows the 79 GHz centre, so the
true unambiguous interval is ±15.81 m/s "not ±16.22 m/s". proof-known asks that
the Intro not quote the module's span as the true one.
Fix: "and 128 chirps add a range-rate axis of about ±16 m/s (±15.81 m/s once
the sweep's centre wavelength is used)" — or simply "±15.81 m/s".
Verified: 12-fmcw-sar.md lines 425–438 and 458–463; Example 12.15 output.

### B-25  [4 consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md, roadmap for Chapter 5 (lines ~254–257)
Text: "The filter matched to the pulse maximizes the output SNR at `2E/N₀` (North 1963), and the Cauchy–Schwarz proof shows that only the energy `E` matters: four pulses of energy 64, … all reach 18.06 dB."
Problem: 18.06 dB = 10 log₁₀ 64 is `E/σ² = E/N₀`, the complex-baseband bound;
with `2E/N₀` the same pulses would reach 21.07 dB. The sentence mixes the two
conventions, which the Intro's own conventions section (line ~735) says "the
book never mixes ... in one calculation", and Ch 5 adopts `E/σ²`. (Same issue
as B-17 in Ch 7.)
Fix: "maximizes the output SNR at `E/N₀` (North's `2E/N₀` in the real-signal
convention; North 1963)".
Verified: Ch 5 Example 5.6 ("E/sigma^2 = 64 -> 18.06 dB") and the Ch 5 table.

### B-26  [3 consistency] [severity: imprecise] [confidence: low]
File: 00-introduction.md, line ~854 vs 07-ambiguity-function.md line ~1367
Text (Intro): "as when the ambiguity function's volume theorem meets the uncertainty relation of the quantum mechanics book, §3.3."
Problem: Chapter 7 cites the QM book's §3.4.3 (where Gabor's `Δt Δf ≥ 1/(4π)`
is) for this comparison; §3.3 is the general Robertson inequality. Not wrong,
but the two places cite different sections for the same analogy.
Fix: "…of the quantum mechanics book, §3.4.3" (or §3.3 and §3.4.3).
Verified: quantum-mechanics/book/03-uncertainty.md headings (§3.4.3 "What the
Uncertainty Principle Says", "Gabor's Limit").

### B-27  [3 consistency] [severity: imprecise] [confidence: low]
File: 00-introduction.md, dependency table (lines ~395–408)
Text: "| 10 Phased arrays | 2, (6) | (none) |"
Problem: Chapter 11 uses §10.3.2 (monopulse) and Chapter 10's revisit
scheduling, and Chapter 12 uses Chapter 10's array beamwidth (Exercise 12.21);
Chapter 10 itself leans on Ch 4 (§4.4.1), Ch 5 (§5.1.2) and Ch 8 (§8.3.1)
callbacks. "Used by (none)" understates; light dependences only.
Fix: "| 10 Phased arrays | 2, (4), (5), (6) | (11), (12) |".
Verified: links in 11-tracking.md lines 21, 39 and 12-fmcw-sar.md line 635.

Language (00-introduction.md): none found.

## Cross-book items

### B-28  [5 citations / 4 consistency] [severity: imprecise] [confidence: high]
Files: Further reading of 01, 02, 03, 04, 06, 07, 09, 10 (journal articles) vs 05, 11, 12
Text: e.g. Ch 4 "S. O. Rice, *Mathematical analysis of random noise*, Bell System Technical Journal, 1945."; Ch 11 "R. E. Kalman, \"A new approach to linear filtering and prediction problems\", *Journal of Basic Engineering* 82, 35–45 (1960)."
Problem: eight chapters give journal articles in book form (title italic, no
quotes, journal roman, no volume/pages); Chapters 5, 11 and 12 (and THEORY.md)
use the article form `"Title", *Journal* vol, pages (year)`. BOOKS.md asks for
THEORY.md's form. Since the merged bibliography de-duplicates (presumably) by
text, the same paper in two forms may appear twice: e.g. Johnson 1928,
Nyquist 1928, Friis 1944 (Ch 1 and Ch 4, same form, fine), but Taylor 1955
(Ch 2, Ch 6, Ch 10 book-form) and Marcum/Swerling 1960 (Ch 3 Title Case vs
Ch 4 sentence case: "*A Statistical Theory of Target Detection by Pulsed
Radar*" vs "*A statistical theory of target detection by pulsed radar*"),
Cumming and Wong (Ch 6 short title vs full title in Ch 0/12), Richards et al.
"SciTech" vs "SciTech Publishing" (Ch 0/1 vs others).
Fix: rewrite the journal entries in THEORY.md's form (volume/pages are in
THEORY.md for Albersheim, Friis, Johnson, Nyquist, Marcum, Rice, Neyman–
Pearson, Swerling, Taylor, Capon, RMB, Finn–Johnson, Rohling, Mie, Wiscombe),
and make repeated books identical (Cumming and Wong with its subtitle;
"SciTech Publishing" or "SciTech" throughout).
Verified: B-work/cites.py dump of every Further-reading entry (see Ch 0–12
lists printed in my session); site/BOOKS.md "Further reading" rule.

### B-29  [3 cross-ref convention] — summary of bare references
Chapters with bare (unlinked) references to this book: 12 (B-1, ~38), 8 (B-12,
10), 2 (B-22, 13), 10 (B-8, 2), 4 (B-19, 2). Chapters 1, 3, 5, 6, 7, 9, 11 and the
Intro have none (outside program output and sister-book citations).

### B-30  [2 numbers / program checks] [severity: imprecise] [confidence: high]
Files: examples/ch01.py:396, ch02.py:166, ch06.py:468, ch07.py:685, ch08.py:76, ch09.py:217, ch11.py:730–731
Problem: `CHECK_CLOSE` uses an *absolute* tolerance when |want| ≤ 1
(book_check.py line 57), and these checks pass a tolerance at least half the
size of the value checked, so they cannot fail:
- ch01:396 received power 5.035e-12 W, tol 1e-3;
- ch02:166 midpoint error 5.9e-7, tol 1e-2;
- ch06:468 ridge height −0.00434 dB, tol 0.003 (70 %);
- ch07:685 −6 dB widths 4.71e-6 s and 3.74e-7 s, tol 2e-3 (the Gaussian-chirp check of Example 7.24);
- ch08:76 β/(1 − β) = 1.0e-7 and 1.0e-6, tol 1e-6 (and the printed 1.0001e-07 is wrong, B-11);
- ch09:217 fixed-threshold count at unit noise, want 1e-3, tol 3√(0.25/n) = 2.4e-3 (the p = 0.5 standard error used at p = 1e-3);
- ch11:730–731 α ≈ √(2Λ) (0.0141) and β ≈ Λ (1e-4), tol 0.01.
I recomputed every printed value these guard (all correct except the 30 m/s
row of Example 8.2), so no prose is wrong; but the "every number is asserted"
claim of the Intro is weaker than it reads for these.
Fix: pass relative tolerances (`tol * abs(want)`), e.g. `CHECK_CLOSE(w6, wpred, 2e-3 * wpred, …)`,
`CHECK_CLOSE(rel, beta/(1-beta), 1e-6 * beta, …)`; for ch09 use `3*sqrt(p(1-p)/n)` with the expected p.
Verified: B-work/vacuous.py (instruments CHECK_CLOSE and runs each program;
output in B-work/vacuous.out).

