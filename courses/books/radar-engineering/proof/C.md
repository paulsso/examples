# Proofreader C — radar-engineering book

(Summary to be added at the top when all files are read.)

Reading order: 06, 07, 08, 09, 10, 11, 12, 00, 01, 02, 03, 04, 05.
Scripts: C-work/ (links.py = cross-reference checker; outNN.txt = program outputs).

Global check (links.py): every `[§N.k](file#anchor)` link resolves and its
number matches the target heading; no "Chapter N" link text points at the
wrong file. Bare (unlinked) references are reported per chapter below.

## Chapter 6

### C-1  [1 math] [severity: imprecise] [confidence: high]
File: 06-pulse-compression.md, §6.1.2, Example 6.3 discussion (line ~127) and Exercise 6.4 answer (line ~160)
Text: "because the outermost midpoints lie half a sample inside the pulse" / "the edge midpoint lies half a sample inside the band edge, a factor `1 − 1/N` with `N = 4000`"
Problem: The pulse ends are ±T/2 = ±50 μs; the samples sit at ±(N−1)/(2f_s) = ±49.9875 μs, and the outermost midpoints at ±49.975 μs, i.e. one full sample interval (25 ns) inside ±T/2 (half a sample inside the outermost samples). The frequency factor is 4.9975/5 = 0.9995 = 1 − 2/N, not 1 − 1/N (1 − 1/4000 = 0.99975 would give 4.99875 MHz). Same at 12 MHz: 4.9917/5 = 1 − 2/1200.
Fix: "because the outermost midpoints lie one sample interval (25 ns) inside the pulse ends ±T/2" and "the edge midpoint lies one sample inside the pulse end, a factor `1 − 2/N` with `N = 4000`".
Verified: t_mid,max = (N−2)/(2 f_s) = 3998/(80 MHz) = 49.975 μs (Example 6.3 prints it); f = k t = 4.9975 MHz; ratio 0.9995.

### C-2  [2 numbers] [severity: typo] [confidence: high]
File: 06-pulse-compression.md, §6.1.1, after Example 6.2 (line ~66)
Text: "a factor of 661, `0.5858 BT/0.8859` with `BT = 1000`"
Problem: 0.5858 × 1000/0.8859 = 661.2; the printed ratio 661.4 uses the measured chirp width 0.8857/B (0.5858 × 1000/0.8857 = 661.4).
Fix: "`0.5858 BT/0.8857`".
Verified: python (C-work/hamm.py prints both).

### C-3  [1 math] [severity: imprecise] [confidence: medium]
File: 06-pulse-compression.md, §6.3.2, after Example 6.13 (line ~485)
Text: "the first ones are cancelled so well that the fourth is the largest"
Problem: The Hamming transform's nulls are at ν = 2, 3, 4, 5, …; the sidelobes lie in (2,3), (3,4), (4,5), … with peaks −44.04, −43.57, −42.68, −43.23 dB. The peak at ν = 4.498 is the *third* sidelobe. (It is the fourth only if one counts the uniform sinc's lobes, which the text does not.)
Fix: "the first two are cancelled so well that the third, at ν ≈ 4.5, is the largest".
Verified: C-work/hamm.py scans |W(ν)| on each interval (n, n+1).

### C-4  [6 language / convention] [severity: imprecise] [confidence: low]
File: 06-pulse-compression.md, Exercise 6.24 answer (line ~865)
Text: "the mixer output is the dechirped beat `−kτ`"
Problem: Chapter 12's FMCW mixer is tx·rx* (beat +kτ, positive frequency for positive range; see the Ch 12 intro); with the chapter's own rx·tx* stretch mixer the beat is −kτ. Not wrong for the mixer Ch 6 defines, but the answer says "mixes the echo with the transmitted signal" as the FMCW radar does and gives the opposite sign to Chapter 12 without saying so.
Fix: add "(Chapter 12 mixes the other way round, tx·rx*, and so sees the beat at +kτ)" or drop the sign: "a beat tone of frequency |k|τ".
Verified: Ch 6 §6.4.3 formula s(t−τ)s*(t); Ch 12 states tx·rx* (to be cross-checked when Ch 12 is read).

**Ch 6 checked, no finding:**
Further reading of Ch 6 lists Levanon & Mozeson 2004, Caputi 1971, Taylor 1955, Cumming & Wong 2005 — every author–year mention in the text has an entry. Caputi, "Stretch: a time-transformation technique", IEEE Trans. AES, 1971 — correct. Taylor 1955 IRE Trans. AP — correct. Klauder, Price, Darlington, Albersheim, BSTJ 1960 — correct. Harris 1978 Proc. IEEE — correct. Cook & Bernfeld, Academic Press 1967 — correct.
Other checks that passed: stationary-phase spectrum and group delay sign; Fresnel x₂ = √(BT/2); first-null expansion (Ex 6.7); straddle losses (Ex 6.8: −0.224, −3.92 dB); Hamming loss 1.3628 = 1.3444 dB; Ex 6.12 mean(w²) = 0.3974 → 4.0 dB; ridge-tilt bias derivation δ = 3/(π²B²T) (30 ps / 3.0 ns; Ex 6.18 0.15 ns; Ex 6.21 kδ = 3 Hz); Ex 6.18, 6.19, 6.22, 6.23 (RVP 7.865 rad = 450.6°), 6.24 numbers; python-audio Chapter 6 (glide f + t f′) and Chapter 13 (Carson's rule as stationary phase) citations correct.

## Chapter 7

### C-5  [2 numbers] [severity: imprecise] [confidence: high]
File: 07-ambiguity-function.md, §7.2.1, after Example 7.9 (line ~599)
Text: "At 128 MHz the excess at `2.5/T` is `6.3×10⁻⁴` of a sidelobe of height 0.127, about `8×10⁻⁵`: the `9.6×10⁻⁵T` of Example 7.8."
Problem: 8×10⁻⁵ is not the 9.6×10⁻⁵ of Example 7.8, and the zero-delay sidelobe is not where that maximum occurs. Comparing the Dirichlet rows with the closed form over all lags and |f| ≤ 3/T at 128 MHz, the maximum difference 9.59×10⁻⁵ T is at τ = T/2, f = 3/T: there the row (T − |τ|)sinc(f(T − |τ|)) is wider, so f = 3/T sits on a sidelobe (0.5 × 0.212) and the relative excess is (π·3/128)²/6 = 9.0×10⁻⁴.
Fix: "… about `8×10⁻⁵`. The largest difference in Example 7.8, `9.6×10⁻⁵T`, comes from a row off zero delay (`τ = T/2`, where the row's sinc is twice as wide and `f = 3/T` falls on a sidelobe) and has the same origin."
Verified: C-work/e78.py (Dirichlet kernel of each lag's overlap vs closed form; max 9.593e-5 at τ = 0.5T, f = ±3/T).

### C-6  [6 language] [severity: typo] [confidence: high]
File: 07-ambiguity-function.md
- Exercise 7.20 (line ~1057): "wants 130 μs of pulse energy from a Barker 13 code" → "wants a 130 μs pulse from a Barker 13 code" (energy is not measured in μs).
- §7.4.2, after Example 7.25 (line ~1410): "The ridge shifts sparse targets by a third of a cell" — the table gives 0.300 and Exercise 7.27's hint says "a 30 % range bias"; "by 30 % of a cell" would be consistent (Example 7.13 also says "30 % of a resolution cell").

**Ch 7 checked, no finding:** χ(−τ,−f) = e^{i2πfτ}χ*(τ,f) and the grid index map; Levanon's χ_L = χ(−τ, f) (Levanon & Mozeson do define χ with u*(t+τ)); frequency-domain form; Exercise 7.6 (time reversal reflects in Doppler); volume theorem and strip share 1 − (1 − δ/T)²; ∫sinc⁴ = 2/3; Dirichlet ratio x/sin x = 1 + x²/6 + 7x⁴/360; Woodward constants (2T/3, 1/T; 53.53 km/s); shear (k = 3.125e12, two bins per lag); ΔR = vTf₀/B; ridge bias 3/(π²B²T) = 1.52 ns and the up/down Doppler shortfall 3/(π²BT²) = 60.8 Hz — **consistent with Ch 6** (same formula; Ch 6's 30 ps, 3.0 ns, 0.15 ns, 3 Hz all follow from it); Barker autocorrelations and merit factors (2, 4.5, 4, 6.25, 8.17, 12.1, 14.08); 262142 codes; v = λ/(4T) = 1921.7/576.5/57.65 m/s; bed-of-nails derivation, duty-cycle condition, 408960 grid points (639 lags × 640); 0.9355/0.7568; airport blind speed 53.53 m/s, 5.353 m/s; Example 7.22 strip shares; random-code pedestal (N − m)/N² and the factor 12; Gaussian ellipse area 2 ln 2, narrowing √(1 + 16π²σ⁴k²) = 12.606, Δf = 79,577 Hz; Example 7.25 ratios. Citations: Woodward 1953 (Pergamon), Gabor 1946 J. IEE, Barker 1953 in *Communication Theory* (Butterworths) correct. The quantum mechanics book, §3.4.3, does contain "Gabor's Limit" (correct citation); python-audio Chapter 9 (STFT, uncertainty) correct; python-audio Chapter 8 for scalloping correct.

## Chapter 8

### C-7  [3 cross-references] [severity: imprecise] [confidence: high]
File: 08-doppler-processing.md — bare, unlinked "§8.x" references to this book (the reference convention requires links):
- line ~238: "the subject of §8.1.3." → `[§8.1.3](#813-slow-time-aliasing-and-blind-speeds)`
- line ~342 (Exercise 8.4 answer): "the Doppler resolution of §8.3.1" → `[§8.3.1](#831-the-doppler-filter-bank)`
- line ~417: "A canceller built to reject stationary clutter (§8.2)" → `[§8.2](#82-mti-cancellers)`
- line ~439: "which is why airport radars vary their PRF (§8.4)." → `[§8.4](#84-resolving-ambiguities-with-staggered-prfs)`
- line ~533: "the blind speeds of §8.1.3 are exactly this filter's nulls" → link
- line ~947: "the lower sidelobes of §8.3.2." → `[§8.3.2](#832-tapers-leakage-and-the-clutter-ridge)`
- line ~983: "useless for Doppler in §8.1.2." → `[§8.1.2](#812-fast-time-and-slow-time)`
- line ~1188: "the folding of §8.1.3 seen from the waveform's side" → link
- line ~1244 (Exercise 8.17 answer): "the subject of §8.4." → link
- line ~1250: "and §8.3.3 showed that no processing within a CPI" → `[§8.3.3](#833-reading-a-rangedoppler-map)`
Verified: C-work/links.py (strips links and code, lists remaining §N.k); anchors from the chapter's headings (check the exact slug of §8.3.3 — "Reading a Range–Doppler Map" slugs to `833-reading-a-rangedoppler-map`).

**Ch 8 checked, no finding:** Doppler sign convention (closing positive, phasor e^{−i4πR/λ}) stated and consistent with Ch 6 and Ch 7; the forward note on Ch 12's tx·rx* / range-rate-positive-receding (to be checked against Ch 12); Ch 8 does not quote the FMCW ±16.22 m/s span (only the Intro does — see the Intro section). Exact two-way Doppler (2v/λ)/(1 − β) and Example 8.2; Ex 8.1 (868.8 Hz), 8.2 (−10273.8 Hz), Example 8.3 (0.72°, −5.72e−5 dB, 36.025°, 0.498°); range walk (0.192 m, 25 ms); folding and blind speeds (74.95, −69.90, −29.90 m/s; 14.99, 53.53 m/s; 1.385 Hz = 0.0208 m/s); R_u v_u = cλ/8; Ex 8.5 (46.12 m/s), 8.6 (51.37 kHz, 2918 m); |H| = 2|sin(πf/PRF)|; binomial weights, Σw² = C(2n−2, n−1), notch-width closed form 2 arcsin(√s)/π (0.1436); Ex 8.7 (−47.2 dB); clutter correlation exp(−2π²σ_f²τ²), 1/e time 22.51 ms; wᵀRw for 2 and 3 pulses and the expansion to 12a²; I₂, I₃ (27.05, 51.10 dB); Monte Carlo tolerance (0.2236 %, √2, 0.041 dB); Ex 8.9 (126.7 → 21.03 dB, 8021 → 39.04 dB); Ex 8.10 series Σ(−a)^k(2·4^k − 8)/k! = 12a² − 20a³ and 171.08 dB; Ex 8.11 (3.002 Hz, 37.50 dB); Hann Σw = N/2, Σw² = 3N/8, 1.76 dB; bin 156.25 Hz = 2.342 m/s; Harris 0.89/1.44 bins; scalloping 3.92/1.42 dB; Ex 8.14; Example 8.20 bins (30.45, −49.18, −30.45 m/s); Ex 8.16 Hann loss at 0.35 bin = 0.69 dB; Ex 8.17; CRT steps (40, 33, 47, 32, 48, 83, 74; 49 ≡ −7 mod 56; 81 ≡ −9 mod 90); lcm 56 kHz = 839.4 m/s; 2 sin(π/15) = −7.62 dB at 7 + 7/15 kHz (both combs equal); 504 kHz = 7554.8 m/s; 2Q(500/(√2σ)) = 0.0004, 0.0771. Citations: Stimson 2nd ed. SciTech 1998, Schleher Artech 1991, Harris 1978 correct. Sister citations correct: python-audio Chapter 1 (aliasing), Chapter 8 (windows), Chapter 10 (FIR comb y[n] = x[n] + g x[n−d], extremes 1 ± g); computational-physics §1.2.1 (Catastrophic Cancellation), §2.2.1 (Norms and the Condition Number).

## Chapter 9

### C-8  [4 consistency / 2 numbers] [severity: imprecise] [confidence: high]
File: 09-cfar-clutter.md, §9.4.1, after Example 9.25 (line ~779)
Text: "far beyond the cancellers of [§8.2.2](…) (27 dB two-pulse and 51 dB three-pulse against a 0.15 m/s clutter spread)"
Problem: Example 9.25 is the 3 GHz radar. The 27.05/51.10 dB of §8.2.2 are for σ_f = 10 Hz at 10 GHz (0.15 m/s) and a 1 kHz PRF. At 3 GHz the same 0.15 m/s spread is σ_f = 3.0 Hz and the two-pulse canceller gives 37.50 dB (Exercise 8.11 computes exactly this); the three-pulse ≈ 72 dB. The parenthesis attaches X-band figures to the S-band radar, and the conclusion "far beyond" still holds for two pulses (88 vs 37.5 dB) but not so clearly for three.
Fix: "(at a 1 kHz PRF, 27 dB two-pulse and 51 dB three-pulse at X band against a 0.15 m/s clutter spread; at this radar's 3 GHz the same spread allows 37.5 dB two-pulse, Exercise 8.11)" — or quote only the S-band two-pulse value.
Verified: I₂ = 1/(1 − exp(−2π²σ_f²/PRF²)) with σ_f = 2 × 0.15/0.09993 = 3.002 Hz → 37.50 dB; I₃ ≈ PRF⁴/(8π⁴σ_f⁴) = 1e12/(8 × 97.41 × 81.2) = 1.58e7 → 72.0 dB.

### C-9  [1 statistics] [severity: imprecise] [confidence: medium]
File: 09-cfar-clutter.md, §9.3.3, after Example 9.22 (line ~685)
Text: "a 16-cell median is as noisy as a 16-cell mean"
Problem: For unit exponentials the 16-cell median (x_(8) of 16) has mean 0.663 and standard deviation 0.239 (relative 0.36, from Rényi's representation used two pages earlier), against 0.25 for the 16-cell mean: the median is noisier, which is the reason its multiplier must grow even more.
Fix: "a 16-cell median is noisier than a 16-cell mean (relative spread 0.36 against 0.25)".
Verified: var x_(8) = Σ_{i=0}^{7} 1/(16 − i)² = 0.0569, mean = H₁₆ − H₈ = 0.6628.

**Ch 9 checked, no finding:** σ² convention stated (total complex power, Ch 4's 2σ² mapped correctly; 5.257σ ↔ 13.8155); Rayleigh/exponential densities; Examples 9.1–9.5 (1.714e−5, 2.795e−8, 0.5004, 399.8 ± 14.1, 0.69); Ex 9.3 (1.526e−6, 13.393σ², 11.27 dB); Ex 9.4 (68 cells); Ex 9.6 (C = 2); window 21 cells, Ex 9.7/9.8 arithmetic; gamma MGF and P_fa = (1 + α/N)^−N; α values (21.942, 8.6388, 122.49, 17.278); expansion α/η ≈ 1 + η/(2N) = 30/N dB; Ex 9.11 (2²¹, 1.24 s.e.); Example 9.12 window cell numbers (603–610, 596–603, five clutter cells for 1194); Ex 9.13 (21.78 dB); Swerling 1 1 + S = 131.13 (21.14 dB), 7.96 dB fluctuation loss; 1 − e^{−0.1}; CA-CFAR Swerling 1 formula; 10^{−2.01/40} = 0.891; Ex 9.15 (2.00 dB, 0.0443 vs 0.0433); Example 9.16 closed form 0.1429, "17 times", 0.083 expected; interferer and edge formulas; Rényi representation and OS product; mean x_(12) = 1.2974; Example 9.21 margins (1.36, 0.93, 0.16 dB); median gate 2^−16 and the factor 80 (python-audio Chapter 9 does use |X| > 4·median); Ex 9.19 (1.6e7 = 72.0 dB); clutter cell area 39243 vs 39537 m² (0.75 %), 25.94 dBsm; V_c = 3.2276e7 m³, η = 5.708e−10 at 3 GHz, (10/3)⁴ = 20.9 dB; Probert-Jones 1/(2 ln 2); SCR ∝ 1/R, rain 1/R²; Weibull threshold 95.43 (19.80 dB, +8.39 dB); K tail formula and the ν = ½ ↔ Weibull c = 1 identity; (1/a)e^{1/a}E₁(1/a); Ex 9.24 (5.213e−3), Ex 9.25 (7.38 dB). Example 4.22's 2.55 dB exists in Ch 4. Citations: Finn & Johnson RCA Review 1968; Rohling IEEE TAES 1983; Jakeman & Pusey IEEE TAP 1976; Marshall & Palmer J. Meteorology 1948; Nathanson 2nd ed. 1991; Ward, Tough & Watts IET 2006 — all correct.
Pending (checked when Ch 1 is read): Examples 9.3 and 9.25 attribute to "the S-band radar of Chapter 1" a 1 μs pulse, 1 kHz PRF, 1 MW, 40 dBi, 3 GHz, 1 MHz, F = 3 dB, L = 6 dB.

## Chapter 10

### C-10  [2 numbers] [severity: error] [confidence: high]
File: 10-phased-arrays.md, §10.4.3, after Example 10.29 (line ~943)
Text: "at `K = 29` exactly 3.01 dB; halving that takes `4N`, and `10N` still leaves 0.42 dB"
Problem: Halving the 3.01 dB loss means a mean ρ of 10^−0.1505 = 0.7071, i.e. (K − 14)/(K + 1) = 0.7071 → K = 50.2, about 3N. At 4N = 64 the loss is already 1.14 dB (the table), well below half of 3.01 dB; Exercise 10.24 itself finds 1 dB needs 4.5N.
Fix: "halving that takes about `3N` (`K ≈ 51`), and `10N` still leaves 0.42 dB".
Verified: solved (K + 2 − N)/(K + 1) = 10^{−0.1505} for N = 16; table row K = 48 gives 1.59 dB, K = 64 gives 1.14 dB.

### C-11  [3 cross-references] [severity: imprecise] [confidence: high]
File: 10-phased-arrays.md — bare references to this book:
- Example 10.16 (line ~499): "Chapter 1's 40 dBi gain" → "[Chapter 1](01-radar-equation.md)'s 40 dBi gain" (or link §1.4.1 as Example 10.13 does).
- Exercise 10.15 (line ~613): "compare with Chapter 6" → "compare with [Chapter 6](06-pulse-compression.md#632-the-price-of-a-taper)".
- (low) Opening, line ~9: "the Chapter 10 functions of `radar.py`" names the module's section; acceptable, but "this chapter's functions of `radar.py`" avoids an unlinked "Chapter N".
Verified: C-work/links.py.

**Ch 10 checked, no finding:** steering-vector sign (carrier e^{+i2πft}, earlier arrival → +k x sin θ) consistent with Ch 8; Example 10.1 phases (−675° → +45°, 83.33 ps); Example 10.2 (four turns at ψ = −π/2); array gain and 3 s.e. 0.34; Dirichlet derivation, end-numbering phase e^{i(N−1)ψ/2}, limit cos(Nψ/2)/cos(ψ/2); Example 10.5 (48 % larger, AF = −1 at u = 2 — correctly says only |AF| = 1 matters, which fixes THEORY's claim); 16-element Hamming −39.37 dB vs continuous −42.68 dB (§6.3.1 does quote −42.68); Ex 10.4 (16 nulls, 14 sidelobes); squint formulas and Example 10.7 (31.757°, 28.437°, ±1.654°, −0.58 dB); B_3dB = 0.886/T_fill (400 ps → 2.215 GHz; 2 m at 45° → 4.7173 ns, 187.8 MHz); 1 dB rule B·T_fill ≈ 0.53; Ex 10.5 (42.333°), 10.6 (375 ps, 270°); 0.886 from x = 1.39156; Example 10.10 (2.3 % narrow / 2.4 % wider, consistent with course-errors); Example 10.11 edges 54.151/67.144°, 22 %, 70.83°; Ex 10.7, 10.8; scan loss and √cos θ₀ ratios, 165.89 km at 13.2 dB → 154.38/139.50/117.30 km; Ex 10.9 (98.6 km), 10.10 (35.90°); grating lobe −46.18°, limits 25.38/54.90/14.48°; element counts 3183/2771/2319/1790; Ex 10.11 (41.81°), 10.12 (2.086 mm); −13.26 dB, 2.35 m² ship; Taylor weights, −30.01 dB, 26.6 % wider, 0.68 dB; η = |Σw|²/(NΣw²) consistent with Ch 6's window_snr_loss_db; Ex 10.14 (0.00100 m², 0.48 m²); Ex 10.15 (0.7338, 1.34 dB); monopulse Δ/Σ = i tan(Nψ/4), slope 4π, 7.181° = 1.129 HPBW, 15 % low; σ_θ = 4/(Nkd√(2SNR)) = θ_3dB/(1.392√(2SNR)), 0.3224°; Ex 10.16 (0.2229), 10.17 (1039.4 = 30.17 dB); covariance eigenvalues 160001 (52.04 dB); Example 10.24 (−20.91 dB, 81.05, −19.09 dB); MVDR derivation; Sherman–Morrison SINR 15.870 = 12.0059 dB; null AF/(1 + JN); Example 10.26 (−104.08 dB, 0.07 dB = 2 × 0.035); Example 10.27 (40 dB per 20 dB, N/(1 + JN) = −40 dB); RMB Beta(K + 2 − N, N − 1), 18/33, K = 2N − 3, Example 10.29 rows; Ex 10.24 (71.9 → 72), 10.25. Sister citations: computational-physics §1.1 and §2.2.1 correct; the quantum mechanics book §1.3.2 does treat a crystal surface as a grating, d sin θ = nλ (Davisson–Germer) — correct; python-audio Chapter 8 correct. Citations Mailloux 2nd ed. 2005, Balanis 4th ed. 2016, Taylor 1955, Capon 1969, RMB 1974, Carlson 1988, Van Trees 2002, Sherman 1984 correct (but see C-12 on Sherman).

## Global: bibliography and autocite (per the coordinator's correction: only chapters' own Further-reading lists form the bibliography)

Method: C-work/bib.py builds the merged bibliography from all 13 Further-reading lists (59 distinct works), reproduces site/ssg/book.py's autocite rule (a surname that is first author of exactly one entry, ≥ 4 letters, not in _COMMON_WORDS, is cited at its first bare mention in each chapter; otherwise only "Surname … year" within 80 characters with no "." or ";" in between), and lists every first mention and every author–year mention. Every author–year mention in the prose has a matching entry somewhere (none missing). Problems are false or lost citations:

### C-12  [5 citations] [severity: error] [confidence: high]
File: 10-phased-arrays.md, §10.4.2 "Why the Null Forms: Sherman–Morrison" (line ~819), and 00-introduction.md (line ~458)
Text: "The *Sherman–Morrison formula*" / "Sherman–Morrison formula and the Riccati equation"
Problem: "Sherman" is unique in the bibliography (S. M. Sherman, *Monopulse Principles and Techniques*, 1984), so the PDF attaches that monopulse book's number to the Sherman–Morrison formula in both places. Sherman 1984 is never actually cited in the prose.
Fix: add the formula's source to Ch 10's Further reading, which also makes "Sherman" non-unique so only a year-matched mention cites it: "J. Sherman and W. J. Morrison, *Adjustment of an inverse matrix corresponding to a change in one element of a given matrix*, Annals of Mathematical Statistics, 1950." and write "Sherman–Morrison formula (Sherman and Morrison 1950)" in Ch 10; then cite the monopulse book where monopulse is introduced, e.g. "*Monopulse* (Sherman 1984) compares …" in §10.3.2. (Alternatively drop Sherman 1984 from Further reading.)
Verified: site/ssg/book.py autocite(): bare pattern `\bSherman(?:['’]s)?\b` for unique surnames; bib.py lists Sherman as unique.

### C-13  [5 citations] [severity: error] [confidence: high]
File: 09-cfar-clutter.md, §9.2 opening (line ~173) and 00-introduction.md (line ~292)
Text: "The cell-averaging CFAR (CA-CFAR) of Finn and Johnson (1968)" / "(Finn and Johnson 1968)"
Problem: "Johnson" is unique as a first surname (J. B. Johnson, *Thermal agitation of electricity in conductors*, 1928, Ch 1's list), so the bare-surname rule fires on the co-author "Johnson" and attaches the 1928 thermal-noise paper's number after "Johnson", next to the correct Finn–Johnson number. In Ch 9 this is the only "Johnson" mention, so Ch 9 gets a spurious thermal-noise citation.
Fix (book side): avoid the bare co-author surname, e.g. "of Finn and his co-author (Finn and Johnson 1968)" is awkward; cleaner is a site fix (skip a bare-surname match that is immediately followed within the sentence by a year differing from the entry's year, or that is preceded by "and "). Flag to the coordinator; if a text-only fix is required, write "Finn and R. S. Johnson (1968)" — still matches. So: site fix recommended.
Verified: same rule as C-12; Johnson 1928 is the only entry with first surname Johnson.

### C-14  [5 citations] [severity: error] [confidence: high]
File: 05-matched-filter.md (line ~768, "complex Nyquist rate"), 08-doppler-processing.md (line ~350, "the Nyquist range"), 10-phased-arrays.md (line ~474, "*spatial Nyquist rate*"), 12-fmcw-sar.md (line ~623, "the Nyquist criterion")
Problem: "Nyquist" is unique (H. Nyquist, *Thermal agitation of electric charge in conductors*, Phys. Rev., 1928, Ch 1's list), so in each of these chapters the first sampling-theorem mention of "Nyquist" is cited to the thermal-noise paper. (In Ch 4 the first mention is "H. Nyquist explained it", correct.)
Fix: either rephrase those first mentions to avoid the capitalized surname where it means sampling ("the complex sampling rate B", "the unambiguous interval", "the spatial sampling rate"), or add Nyquist's sampling paper so that "Nyquist" is no longer unique: "H. Nyquist, *Certain topics in telegraph transmission theory*, Transactions of the AIEE, 1928." (then neither is bare-cited; the Ch 1 "Nyquist (1928)" mention would match both by year — check the result).
Verified: bib.py first-mention list.

### C-15  [5 citations] [severity: imprecise] [confidence: high]
File: 11-tracking.md, §11.1.1 after Example 11.2 (line ~62) and §11.3.3 after Example 11.22 (line ~791)
Text: "(Bar-Shalom et al. 2001)" / "(Blom and Bar-Shalom 1988; Bar-Shalom et al. 2001)"
Problem: "Bar-Shalom" is first author of two entries (2001 book, 1975 PDA paper), so only the year pattern can cite the 2001 book, and that pattern forbids a "." between surname and year: "et al." contains one. The 2001 book is therefore never cited in Ch 11 (nor anywhere in the prose).
Fix: "(Bar-Shalom, Li and Kirubarajan 2001)" in both places.
Verified: regex `\bBar-Shalom\b[^.;<>\[\]]{0,80}?\b2001\b` fails on "et al. 2001".

### C-16  [6 format / consistency] [severity: imprecise] [confidence: high]
File: 05-matched-filter.md, 11-tracking.md, 12-fmcw-sar.md — Further reading
Problem: these lists use a journal style ("Title" in quotes, *Journal* in italics, volume, pages, "(1960)") while the other ten chapters and site/BOOKS.md use "Initials Surname, *Title*, Publisher/Journal, Year." The PDF merges all lists into one bibliography, so the styles will sit side by side; e.g. Ch 5 "G. L. Turin, "An introduction to matched filters", *IRE Transactions on Information Theory* IT-6, 311–329, 1960." vs Ch 3's Swerling entry.
Fix: rewrite those entries in the BOOKS.md form, e.g. "G. L. Turin, *An introduction to matched filters*, IRE Transactions on Information Theory, 1960."
Verified: read all Further-reading lists (bib.py output).

## Chapter 11

No errors found in Ch 11 beyond C-15 (the "et al." citation).

### C-17  [6 language] [severity: typo] [confidence: medium]
File: 11-tracking.md, after Example 11.23 (line ~845)
Text: "Example 11.20 showed a mistuned filter's leaving it."
Problem: the possessive with an elided noun reads as a slip; also Example 11.20 is about a sustained manoeuvre exceeding the modelled acceleration rather than a "mistuned" filter.
Fix: "Example 11.20 showed how a manoeuvre larger than the model allows drives the innovations out of it."

**Ch 11 checked, no finding:** Example 11.1 (5 s, 1466 m, 8.3 cells); Jacobian covariance entries (1068.75, −1461.42, 2756.25, ρ = −0.8515, trace 3825); range-rate sign dR/dt = −v_r consistent with Ch 8's closing-positive v_r; Q and det Q = 0, continuous-noise det q²T⁴/12; Var x_k = σ_w²T⁴(k³/3 − k/12) (checked k = 1, 2) and 204.1 m, 18.23 m; scalar blend (0.8, 8.944 m); Example 11.6 by hand; Joseph-form reduction; Example 11.8 step-1 (no predict before the first update, consistent with β₁ = 0); DARE hand solution: P⁻₁₁ = αS, P⁻₁₂ = βS/T, β²S = σ_w²T⁴, (α + β/2)² = 2β, β²/(1 − α) = Λ², steady P (36, 8, 4; S = 156.25); closed-loop matrix, det 1 − α, poles 0.78 ± 0.1778j, 4.48 steps, 14-step period, 48-step estimate; Ex 11.10–11.12 (P₁₁ = K₁σ_v² at every step — the course-errors point is handled correctly); 3√(2/4000) = 6.7 %, NEES band 0.095; Ex 11.13 (180,000); Kalata derivation and closed forms (u = 0.8, 0.5); Example 11.15 (48 m/4 m/s, 6 cm/0.4 m/s; velocity factor 0.2); Ex 11.16 limits (√(2Λ), β → 2, pole at −1), 11.17 (Λ = 0.025, α = 0.2003, β = 0.02236, 4.48 cm); Benedict–Bordner expansion, α⁴/32, 0.079024; Jury triangle 0 < α < 2, 0 < β < 4 − 2α (python-audio Chapter 7 does give these conditions); Example 11.17 poles; VRR closed forms (0.28889, 1.111) and Ex 11.20 (0.6667, 0.816 vs 0.537); lag r = aT²/β, b = aT²β/Λ², velocity lag aT(α/β − ½) (derivation checked), Λ = 0.01 gains (0.1319, 0.00932, 536.63, 465.87, 68.25); r/√S = a/σ_w; Example 11.21 Rayleigh means 6.74/3.99 m; Ex 11.21 (Λ = 0.1847, lag 20.0 m), 11.23 (11.42 m/s²); χ² gates (6.6349, 9.2103, 11.3449), 3 s.e. 0.00094; gate area πγ√det S = 578.7 m², 0.0562, factor 1.5; Ex 11.25 (0.9801); Examples 11.25, 11.26 d² tables; M-of-N table entries (0.972, 2.998e−6, 0.99144, 0.94208); deletion time (1 − q^K)/(pq^K) = 1110, 155, 110, 14; 1.54 h; Ex 11.30 (334 scans, factor 300). Citations Kalman 1960, Benedict & Bordner 1962, Kalata 1984, Bar-Shalom & Tse 1975, Blom & Bar-Shalom 1988, Reid 1979, Kuhn 1955, Blackman & Popoli 1999 — volumes/pages/years correct. computational-physics §2.1.1 (factorization) correct.
