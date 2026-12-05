# Review A: radar-engineering THEORY.md (front to back, including Further reading)

Reviewer A. I read THEORY.md (2510 lines) in full and ran `theory_examples.py` (290/290 PASS; output saved in
`theory_out.txt`). I checked the numbers independently with `check1.py` (Mie series, Swerling 3, Marcum vs.
Albersheim, Hamming, MTI, CFAR/OS-CFAR, K-clutter, FMCW Doppler), and checked the sibling links with `anchors.py`.
All in this folder.

## Summary

Counts (category, severity):
- [1] physics/maths: 5 (error 2, imprecise 3)
- [2] numbers: 4 (imprecise 2, typo 2)
- [3] code vs text: 0 (not my part)
- [4] cross-references: 1 (imprecise 1)
- [5] citations: 1 (imprecise 1, medium confidence)
- [6] language: 2 grouped entries
Total: 13 entries.

The five most serious findings:
1. A-1: Ch 12, FMCW. "set by the 60 μs chirp period, not by the carrier" is wrong: v_max = λ/(4T_r) depends on the carrier wavelength.
2. A-2: Ch 12, FMCW. "at kHz against MHz bins": the range bins are 1/T = 19.5 kHz, not MHz. At v_max the Doppler coupling is 0.43 of a range bin.
3. A-3: Ch 4. "Albersheim's formula stays within 0.07 dB … in every row" is false. The worst row (P_fa = 1e-4) is off by 0.075 dB, and the printed table shows 11.75 against 11.67.
4. A-4: Ch 1 → Ch 8. The callback says Ch 8 covers breaking the *range* ambiguity by changing the PRF. Ch 8 only unfolds *Doppler*.
5. A-5: Ch 10, MVDR. The null response `aᴴv/((1+JN) aᴴR⁻¹a)` is missing a factor σ². It is right only for unit noise.

Verified correct, with no finding: all derivations in Ch 1–12 that I re-did. They include the radar equation and budget, the Hankel and Airy pattern,
the cosine and Hamming taper, two-ray lobing and the slope −40(1 + x cot x), the PEC Mie series (an independent implementation matches the table),
Swerling 1/3 closed forms (Sw3 requires 17.30 dB, against the integral of Marcum Q over chi-square(4)), the Rice/Marcum threshold, Friis, the RC and brick-wall mismatch optima,
the straddle closed form, the LFM cut and shear, the Barker/train ambiguity, MTI I₂/I₃ (series expansion redone), CA/OS-CFAR, the interferer P_d,
K/Weibull tails (ν = 1/2 identity redone), monopulse, Sherman–Morrison SINR, RMB, the Kalata formulas, Benedict–Bordner α⁴/32
(series redone), the α–β lag, M-of-N, the FMCW beat, the SAR B_d = 2v/D, migration and the RDA. All internal anchors and all sibling-course
anchors (python-audio §6/8/9/10/13, algorithms §10) resolve, and the sibling text supports each callback (the python-audio §13
"Carson's rule as stationary phase", the §9 4×median CFAR, the §8 Hamming ENBW 1.363, and the algorithms §10 FFT wildcard matching as a matched filter).
The only broken link is `DOCUMENTATION.md`, which does not exist yet. Someone else is writing it, so this is not a finding.

Further reading: I checked every entry. The five flagged entries are correct as written, as far as I know with confidence:
Finn & Johnson, RCA Review 29, 414–464 (1968); Benedict & Bordner, IRE Trans. AC-7, 27–32 (1962); North, Proc. IEEE 51,
1016–1027 (1963, a reprint of the 1943 RCA report); Ruck, Barrick, Stuart & Krichbaum, Radar Cross Section Handbook, Plenum 1970;
Mie, Ann. Phys. 330, 377–445 (1908). The others are also correct (Marcum/Swerling IT-6 59–267/269–308, Albersheim 69, 839, etc.).
The one issue is Rice (A-11). Every in-text citation has a list entry, and the list has no orphans.

---

### A-1  [1] [severity: error] [confidence: high]
File: THEORY.md, Chapter 12, Worked example, prose after the FMCW block (line ~2391)
Text: "and the ±16.2 m/s Doppler span is set by the 60 μs chirp period, not by the carrier."
Problem: The theory section's own formula is v_max = λ/(4T_r), and λ is the carrier wavelength (3.893 mm at 77 GHz). At 24 GHz the
same 60 μs period would give ±52 m/s. The span is set by the carrier and the chirp period together. What it does *not* depend on is
the sweep bandwidth or the chirp duration.
Fix: "and the ±16.2 m/s Doppler span, λ/(4T_r), is set by the carrier wavelength and the 60 μs chirp period, not by the sweep bandwidth."
Verified: 0.0038934/(4·60e-6) = 16.22 m/s; with λ = c/24 GHz the result is 52.0 m/s.

### A-2  [1] [severity: error] [confidence: high]
File: THEORY.md, Chapter 12, Theory, "Chirp sequences" (line ~2308)
Text: "The beat also carries the Doppler shift `2v/λ` (range–Doppler coupling), but at kHz against MHz bins it is negligible here."
Problem: The beat *frequencies* are MHz, but the range *bins* are 1/T = 1/51.2 μs = 19.53 kHz wide. The Doppler at 77 GHz is
1.03 kHz (2 m/s) and 2.31 kHz (4.5 m/s), that is 0.05 and 0.12 bin. That is small for the example targets, but not for the
reason given. At v_max = 16.2 m/s it is 8.33 kHz = 0.43 bin, which is not negligible.
Fix: "The beat also carries the Doppler shift `2v/λ` (range–Doppler coupling). Against range bins `1/T` = 19.5 kHz wide, the
1–2 kHz of the example targets shifts them by about a tenth of a bin, but near `v_max` the shift approaches half a bin."
Verified: check1.py prints fd·T = 0.053, 0.118 and 0.427 for v = 2, 4.5 and 16.22 m/s.

### A-3  [2] [severity: imprecise] [confidence: high]
File: THEORY.md, Chapter 4, Worked example prose (line ~881); also the program output line "Albersheim within 0.07 dB of Marcum in every row"
Text: "Albersheim's formula stays within 0.07 dB of the exact values, even outside its stated range."
Problem: The largest deviation is 0.0748 dB, at P_fa = 1e-4, which lies *inside* the stated range. The quoted table itself shows
11.75 against 11.67 (0.08). The program prints `worst` with `:.2f`, and that rounds 0.0748 to "0.07". The check only asserts < 0.1.
Fix: "Albersheim's formula stays within 0.08 dB of the exact values (0.075 dB at P_fa = 10⁻⁴), even outside its stated range."
Also print `worst` with 3 decimals in theory_examples.py line ~507 (reviewer B's file).
Verified: check1.py prints Marcum 11.7491 and Albersheim 11.6743, a difference of −0.0748. The other rows differ by 0.036, 0.069, 0.034, 0.006 and 0.044.

### A-4  [4] [severity: imprecise] [confidence: high]
File: THEORY.md, Chapter 1, Worked example prose (line ~209)
Text: "Real radars break the ambiguity by changing the PRF from dwell to dwell ([Chapter 8](#chapter-8--doppler-processing))."
Problem: The ambiguity here is the *range* ambiguity (the second-time-around echo). Chapter 8's "Resolving ambiguities" covers only
Doppler residues, blind speeds and the CRT on f_d. It never says that the same staggering resolves range.
Fix: Either add a sentence to Ch 8 "Resolving ambiguities": "The same residue arithmetic resolves range: each PRF gives the
apparent range modulo `c/(2 PRF)`, and the CRT unfolds it, so a second-time-around echo moves when the PRF changes while a true
one stays put." Or reword Ch 1: "… by changing the PRF from dwell to dwell, so that a folded echo moves while a true one stays
put; Chapter 8 applies the same residue arithmetic to Doppler."
Verified: I read Ch 8, lines 1565–1573 and 1640–1650. They contain only Doppler.

### A-5  [1] [severity: imprecise] [confidence: high]
File: THEORY.md, Chapter 10, Theory, "Adaptive beamforming" (line ~1977)
Text: "The response toward it, `aᴴv / ((1 + JN) aᴴR⁻¹a)`, is a null …"
Problem: With R⁻¹ = (I − J vvᴴ/(1+JN))/σ², we have aᴴR⁻¹v = aᴴv/(σ²(1+JN)). So wᴴv = aᴴv/(σ²(1 + JN) aᴴR⁻¹a). The
expression as written is dimensionally wrong (aᴴR⁻¹a carries 1/σ²) and is right only for σ² = 1, the worked example's unit noise.
Fix: "`aᴴv / (σ²(1 + JN) aᴴR⁻¹a)`"
Verified: algebra redone with Sherman–Morrison. The worked example uses unit noise, so the printed −124.92 dB is unaffected.

### A-6  [1] [severity: imprecise] [confidence: high]
File: THEORY.md, Chapter 6, Theory, "Weighting: no free lunch" (line ~1169)
Text: "A −13 dB sidelobe hides a weak target 1/B away from a strong one."
Problem: At 1/B the sinc has its first *null*. The −13.26 dB sidelobe peak is at 1.43/B (Ch 2: u = 1.4303).
Fix: "A −13 dB sidelobe hides a weak target about 1.4/B away from a strong one."
Verified: tan(πu) = πu gives u = 1.4303, the same as Ch 2's output.

### A-7  [1] [severity: imprecise] [confidence: medium]
File: THEORY.md, Chapter 10, Theory, grating lobes (line ~1944)
Text: "Half-wavelength spacing is safe to endfire, and it is the spatial Nyquist rate."
Problem: At θ₀ = 90° with d = λ/2, the m = −1 grating lobe sits at sin θ_g = 1 − 2 = −1, the opposite endfire direction. It is
inside visible space, |sin θ| ≤ 1, with |AF| = 1. The condition d ≤ λ/(1 + |sin θ₀|) is met with equality, so the grating lobe peak
is on the boundary, not outside it. Half-wavelength spacing is grating-lobe free for every scan short of endfire.
Fix: "Half-wavelength spacing keeps grating lobes out for every scan short of endfire, and it is the spatial Nyquist rate."
Verified: substitution into sin θ_g = sin θ₀ + mλ/d.

### A-8  [2] [severity: imprecise] [confidence: high]
File: THEORY.md, Chapter 9, Worked example prose (line ~1842)
Text: "the threshold must sit 8.40 dB higher in Weibull (`c = 1`) clutter and 6.35 dB higher in K (`ν = 1`) clutter than in Rayleigh."
Problem: These are differences of the rounded table values (19.80 − 11.40, 17.75 − 11.40). The exact differences are
19.797 − 11.404 = 8.393 dB and 17.748 − 11.404 = 6.345 dB, which round to 8.39 and 6.34.
Fix: "8.39 dB higher … and 6.34 dB higher". Alternatively, the program can print the differences.
Verified: check1.py: 10 log₁₀(ln 10⁶) = 11.4037, 10 log₁₀((ln 10⁶)²/2) = 19.7970, K(ν = 1) threshold 59.5452 → 17.7485 dB.

### A-9  [2] [severity: typo] [confidence: high]
File: THEORY.md, Chapter 2, Worked example table (line ~381), against Chapter 6, Theory (line ~1177) and the Ch 6 output
Text: Ch 2 "hamming … −42.67 dB"; Ch 6 "whose highest sidelobe is `−42.68 dB`" and "(continuous Hamming −42.68 dB)"
Problem: The two numbers are the same quantity, the peak sidelobe of the continuous Hamming transform 0.54 sinc ν + 0.23[sinc(ν∓1)]. The
exact value is −42.6750 dB, which rounds to −42.68. Ch 2's root finder lands a hair inside and prints −42.67.
Fix: Quote −42.68 dB in both places, or add a remark in Ch 2. Optionally, tighten beam_metrics.
Verified: a dense evaluation over ν ∈ [2, 10] gives −42.675031 dB, equal to the program's own "expected" value in Ch 6.

### A-10  [2] [severity: typo] [confidence: high]
File: THEORY.md, Chapter 8, Theory, "Where intuition fails" (line ~1576)
Text: "a car at 30 m/s is within 0.02 m/s of the second blind speed"
Problem: The second blind speed is λ·PRF = 29.9792 m/s, so the gap is 0.0208 m/s, slightly more than 0.02.
Fix: "within 0.021 m/s of the second blind speed" (or "about 0.02 m/s").
Verified: 30 − 0.0299792458·1000 = 0.02075.

### A-11  [5] [severity: imprecise] [confidence: medium]
File: THEORY.md, Chapter 4, Theory (line ~760), and Further reading (line ~2503)
Text: "gives the Rice density (Rice 1944)"; list: "S. O. Rice, … *Bell System Technical Journal* 23, 282–332 (1944)."
Problem: Rice's paper appeared in two parts. Parts I–II are in BSTJ 23, 282–332 (1944). The envelope of a sine wave plus noise
(§3.10, the Rice density) is in Part III, BSTJ 24, 46–156 (1945). The citation as given points to the part that does not
contain the result it is cited for.
Fix: In the list, "S. O. Rice, "Mathematical analysis of random noise", *Bell System Technical Journal* 23, 282–332 (1944); 24,
46–156 (1945)." In the text, "(Rice 1944, 1945)" or "(Rice 1945)".
Verified: memory, plus a web search. The January 1945 BSTJ table of contents lists "Mathematical Analysis of Random Noise (Concluded)" at p. 46, and its introduction
places the sine wave plus noise in §3.10.

### A-12  [6] [severity: typo] [confidence: high]  (language, grouped: THEORY.md)
- Line ~12: "The reader: a third-year undergraduate in electrical engineering or physics: signals and systems …". The double
  colon is awkward. Use "The reader is a third-year undergraduate in electrical engineering or physics who knows signals and systems …".
- Ch 6, line ~1165: "The SNR is still 2E/N₀ with E = P·T, so a long, low-power pulse resolves like a short, high-power one." The
  conclusion does not follow from the SNR statement, which is about detection. Use "… so a long, low-power pulse detects like a
  short, high-power pulse of the same energy, and resolves like a pulse of width 1/B."
- Ch 12, line ~2301: "advances the term `f_c τ` by `4πvT_r/λ`". `f_c τ` is in cycles and `4πvT_r/λ` is in radians. Use "advances the
  phase `2π f_c τ` by `4πvT_r/λ` per chirp".
- Ch 9, line ~1746: "Ordered-statistic CFAR". The standard name is "Order-statistic CFAR" (OS-CFAR).
- Ch 11, line ~2133: "the tracking index `Λ = σ_w T²/σ_v` (process noise over measurement noise, in metres)". Λ is dimensionless.
  Use "(the process-noise displacement σ_w T² over the measurement noise, both in metres)".
- Ch 4, line ~875: "worse than the mixer alone because its loss amplifies the following stages' noise". A loss does not amplify.
  Use "because its 8 dB loss raises the following stages' noise, referred to the input, by a factor 1/G₁".

### A-13  [6] [severity: typo] [confidence: low]  (language, minor)
- Ch 8, line ~1532: "Both are FIR comb filters, the feed-forward comb of python-audio §10 with gain −1". Only the two-pulse
  canceller is that comb. The three-pulse canceller is two of them in cascade. Use "… the feed-forward comb … with gain −1, and its
  square".

(No `$…$` LaTeX found; code fences balanced (94); all internal anchors resolve.)
