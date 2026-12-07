# Proofreader C — radar-engineering book

## Summary

All 13 files read in full (order 06–12, 00, 01–05), plus site/BOOKS.md, the relevant parts of THEORY.md, radar.py, python-audio/THEORY.md, computational-physics/book and quantum-mechanics/book for citations. Every proof-known.md item was checked (results inline; the one that is not as described: Ch 3 does *not* contain the Bohren & Huffman labelling warning, see C-30).

35 findings (C-3 withdrawn after reading Ch 2):

| category | count | error | imprecise | typo |
|---|---|---|---|---|
| 1 physics/math | 4 | 1 (C-26) | 3 | 0 |
| 2 numbers | 4 | 2 (C-10, C-23) | 1 | 1 |
| 3 cross-references | 6 | 1 (C-21) | 5 | 0 |
| 4 consistency | 8 | 2 (C-22, C-35) | 6 | 0 |
| 5 citations / autocite | 5 | 3 (C-12, C-13, C-14) | 2 | 0 |
| 6 language / Markdown / scope | 8 | 0 | 3 | 5 |
| total | 35 | 9 | 20 | 6 |

Five most serious:
1. **C-35**: two passband conventions. Ch 5 says the course uses `√2 Re{s e^{i2πf_c t}}` (so `|s|²` is cycle-averaged power, as `rect_pulse` and the Intro's code conventions say), while the Intro, Ch 1 (incl. Example 1.5), Ch 4, Ch 6 and Ch 7 write `Re{s e^{i2πf_c t}}`: a factor-2 discrepancy exactly where the book warns about factors of 2 (C-27 is the Ch 1 symptom).
2. **C-21**: the Intro links "filters and the Z-transform in its [Chapter 7]" to this book's ambiguity-function chapter; it is the python-audio course's Chapter 7 (the script slip proof-known.md warned about).
3. **C-26**: Ch 1 Example 1.28 says the attenuated range "has no closed form", contradicting Ch 2's Lambert-W closed form (R = W(cR_f)/c reproduces 141.03 km).
4. **C-22 / C-23**: the Intro roadmap quotes the module's ±16.223 m/s FMCW span (true ±15.81, Ch 12) and "4.3 range cells" of SAR migration (4.3 samples, 3.6 cells).
5. **C-12 / C-13 / C-14** (with C-15): PDF autocite misfires (site/ssg/book.py rules): "Sherman–Morrison" gets Sherman's *Monopulse* book; "Finn and Johnson (1968)" also gets J. B. Johnson's 1928 thermal-noise paper; the first "Nyquist rate/range/criterion" in Ch 5, 8, 10, 12 gets Nyquist's 1928 thermal-noise paper; "Bar-Shalom et al. 2001" is never cited (the "." of "al." blocks the year pattern). Also notable: **C-10**, Ch 10 says halving the 3 dB SMI loss "takes 4N"; it takes about 3N (K ≈ 51), and 4N gives 1.14 dB.

Word-count caution (proof-known): C-26 and C-35 add a few words to Ch 1, Ch 4 and Ch 7, which are at the limit; pair them with trims.

Reading order: 06, 07, 08, 09, 10, 11, 12, 00, 01, 02, 03, 04, 05.
Scripts: C-work/ (links.py = cross-reference checker; bib.py = bibliography/autocite simulator; md.py = Markdown scan; outNN.txt = program outputs; hamm.py, e78.py = spot checks).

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

### C-3  WITHDRAWN (not an error)
File: 06-pulse-compression.md, §6.3.2, after Example 6.13 (line ~485): "the fourth is the largest".
I first counted the Hamming sidelobes between the integer nulls only. Ch 2 (§2.3.1, Example 2.13) shows the Hamming pattern has an extra null at u = √6.75 = 2.598, so the lobes are (2, 2.598), (2.598, 3), (3, 4), (4, 5): the peak at ν = 4.498 is indeed the fourth. The text is right. (C-work/hamm.py: lobe (2,3) scan max −44.04 dB at 2.21, i.e. inside (2, 2.598).)

### C-4  [4 consistency] [severity: imprecise] [confidence: high]
File: 06-pulse-compression.md, Exercise 6.24 answer (line ~865)
Text: "The transmitted signal *is* the reference chirp, so the mixer output is the dechirped beat `−kτ`"
Problem: Chapter 12 (§12.1.1, "The order of the product sets the sign") states that the FMCW radar forms `tx·rx*`, whose beat is `+kτ`, and that it is the stretch processor of §6.4.3 that uses `rx·tx*` and `−kτ`. The Ch 6 answer attributes the stretch sign to the FMCW radar, contradicting Ch 12 and Ch 8's forward note ("the FMCW beat signal of §12.2.1 is formed as tx·rx*").
Fix: "… so the mixer output is the dechirped beat, a tone at `kτ` in magnitude whose frequency is proportional to range (Chapter 12 forms it as `tx·rx*`, which puts it at `+kτ`; the conjugate order used here gives `−kτ`)".
Verified: read §12.1.1 lines ~46–62 and Ch 8 lines ~99–103.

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
Fix: no clean wording avoids the co-author's surname, so this needs a site fix: in `autocite`, do not apply a bare-surname pattern where the surname is preceded by "and " / "& " (a co-author) or is followed within the sentence by a year different from the entry's year. Flag to the coordinator.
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

## Chapter 12

### C-18  [3 cross-references] [severity: imprecise] [confidence: high]
File: 12-fmcw-sar.md — the chapter refers to the rest of this book with plain "Chapter N", "Section 12.x.y" and "Sub chapter 12.x" throughout; the convention requires Markdown links. Unlinked references (line numbers approximate):
- l.3 "(Chapter 6)", "(Chapter 5)", "(Chapter 8)"
- l.9 "the book's convention of Chapter 8", "Chapter 8's baseband echo", "keep Chapter 8's form", "Sections 12.1.1, 12.2.1 and 12.3.2 derive each case"
- l.31 "Chapter 6 used this waveform"; l.46 "the round trip of Chapter 1"; l.79 "Sub chapter 12.2 uses its chirp-to-chirp change"
- l.100 (Ex 12.1) "Chapter 6's `stretch_range_profile`"; l.108 (Ex 12.2) "(Section 12.1.3)"
- l.172 "the aperture tapers of Chapter 2 and the range tapers of Chapter 6"; l.180 (Ex 12.4) "(Section 12.1.3)"
- l.267 "the pulse-Doppler processing of Chapter 8"; l.347 (Ex 12.10) "Section 12.2.2 refines this"
- l.411 "in Sub chapter 12.4"; l.468 "(Chapter 2)"; l.490 "Section 12.3.3 asks"
- l.540 (Ex 12.16) "(Section 12.4.2)"; l.548 (Ex 12.17) "(Section 12.3.2)"; l.552 (Ex 12.18) "Chapter 2 gives the −3 dB beamwidth"
- l.570 "Chapter 8's slow-time samples"; l.578 "the passing siren of Chapter 8"; l.590 "Section 12.4.2 shows"
- l.600 "(Chapter 6)"; l.615 "(Chapter 6)"; l.702 "the radar equation of Chapter 1"; l.718 (Ex 12.23) "(Chapter 2)"
- l.732 "the resolution of Sub chapter 12.3"; l.751 "as in Chapter 8"; l.764 "the mechanism of Section 12.3.3"
- l.779 "the matched filter's gain of Chapter 5"; l.783 "the hyperbola of Section 12.3.2"; l.881 "the linear-FM model of Section 12.3.2"
Fix: link each, e.g. `[Chapter 8](08-doppler-processing.md#811-the-doppler-shift-of-a-moving-target)`, `[§12.1.3](#1213-stretch-processing-and-the-cheap-adc)`, `[§12.3.2](#1232-azimuth-compression)`, `[§12.4](#124-forming-the-image-the-rangedoppler-algorithm)`; write "§12.x.y" rather than "Section 12.x.y" and "§12.4" rather than "Sub chapter 12.4".
Verified: C-work/links.py.

### C-19  [4 consistency] [severity: imprecise] [confidence: medium]
File: 12-fmcw-sar.md, §12.2.1 after Example 12.10 (line ~317)
Text: "The span is ±16.2 m/s (±58 km/h), the bins a quarter of a metre per second."
Problem: §12.2.2 (Example 12.15) shows the true unambiguous span is ±15.81 m/s, the module's ±16.22 using the 77 GHz start wavelength; the earlier sentence states the module's figure as fact with no pointer, and the Intro repeats it (see Intro section). (Exercise 12.10 already carries a forward pointer; this sentence does not.)
Fix: "On the module's axis, which uses the 77 GHz wavelength, the span is ±16.2 m/s (±58 km/h) and the bins a quarter of a metre per second; [§12.2.2](#1222-coupling-and-migration) shows that the true span is 2.5 % smaller, ±15.8 m/s."
Verified: Example 12.15 output (±15.812 m/s); λ(79 GHz)/(4T_r).

### C-20  [6 scope] [severity: imprecise] [confidence: medium]
File: 12-fmcw-sar.md, opening (line ~9)
Text: "it is what the module's `fmcw_*` functions call `rates`, and THEORY.md lists the 12.3 m target, which approaches at 4.5 m/s, at −4.5 m/s"
Problem: the textbook replaces THEORY.md in the PDF; pointing the reader at THEORY.md's listing is a course-internal note that the reader of the book cannot follow. The target is introduced properly in Example 12.11.
Fix: "…call `rates`; the worked example's 12.3 m target, which approaches at 4.5 m/s, has `ṙ = −4.5 m/s` (Example 12.11)."

**Ch 12 checked, no finding:** sign conventions (ṙ positive receding; tx·rx*; closing target at negative slow-time frequency; SAR echoes exp(−i4πR/λ), positive Doppler before closest approach) — consistent with Ch 8's forward note and with Ch 1/7/8's f_D = 2v_r/λ; Example 12.1 (k = 78.125 MHz/μs, 10 MHz, 85.3 %, 7.68 ms, 2.6 MHz in 33 ns); beat-phase derivation; f_b = 2.605969 MHz, 133.426 cycles; three phase terms (2568.444, 0.043463 cycles = 0.2731 rad); Ex 12.1–12.3 (6.4107, 52.119 MHz; RVP πkτ² = πf_b²/k); bin 19.53 kHz = 3.7474 cm; 3.75 cm ↔ 0.25 ns ↔ 1/T; Hann −31.47 dB, 1.441 bins, 63 %, 1.76 dB; Ex 12.6 envelopes (−36.18, −88.63 dB, 48 dB); 204800 vs 512 samples, R_max = 19.187 m, Ex 12.7–12.9 (9.593 m; 614.0 MHz, 24.41 cm; cT/2 = 15 km); 1.536 mm per chirp; Δφ = 4πṙT_r/λ = 0.3873 rad; v_max = 16.2225, Δv = 0.2535 m/s; Example 12.11 (f_D = −1.03/+2.31 kHz; 1.5 cm motion); Ex 12.10 (−7.445 and −6.796 m/s), 12.11 (19.47 μs, 30.9 MHz), 12.12 (0.1267 m/s, 15.36 ms); coupling δR = ṙTf_c/B (1.971 mm; 0.427 bin = T/(2T_r)); range walk 2ṙB/c (432.9 Hz, sum 8766.2 Hz, 0.013 %); |ṙ| < 4.88 m/s; Example 12.15 and Ex 12.13–12.15 (5.137 kHz, 9.856 mm, 0.263 bin; 4.879 m/s; 15.812 m/s, 2.53 %) — the module's velocity-axis error is corrected exactly as course-errors describes; SAR geometry (λ = 0.2398 m, 0.5 m/pulse, 1.2491 m samples, 639.6 m); footprints; 2R₀ tan φ = 360.39 m; migration 5.388/1.348 m (exact √ form); Ex 12.16 (4.81 km, 5 m, 3.40 m), 12.17 (719.5 m), 12.18 (λ/D = half the null-to-null width 2λ/D); hyperbola/parabola (3005.3877 vs 3005.3925 m, 282.3 rad, K_a = 27.797 Hz/s); B_d = 2v/D, δ_az = D/2, Example 12.20; Ex 12.19–12.21 (2338.4 Hz/s, 0.6415 s, 962); Example 12.21 ratios 2λR/D²; PRF window (99.93 km, 749.5 km); A_min = 2.044 m², 52.3/20.4 km, 7340 Hz; Ex 12.22 (1.330 m², 0.277 m), 12.23 (74.948 km, 0.999 km, 3 GHz), 12.24; migration curve (4.319 samples at pulse 152); Ex 12.25–12.27 (1.08 samples, 0.90 cells, ×4); R(f) = R₀/D(f), Example 12.28 (D = 0.998201, 5.4071 m = 4.329 samples, residuals −3.61/+5.39 cm); azimuth filter quadratic term −πf²/K_a and quartic πR₀x⁴/(2λ) = πλ³R₀/(32D⁴) (0.254, 0.0015 rad; beams 21× apart); Ex 12.28, 12.29 (0.541 m); Examples 12.30–12.32 (0.8 %, 6.04 dB, 35 %); Ex 12.31–12.33 (0.443 m, 406×, 67 m → 37 % → −8.6 dB). "4.3 range samples" (not cells) is used correctly. Citations Cumming & Wong 2005, Curlander & McDonough 1991, Carrara et al. 1995, Moreira et al. 2013 (IEEE GRSM 1, 6–43), Stove 1992 (IEE Proc. F 139, 343–350) correct. python-audio Chapter 6 and Chapter 8 citations correct.

## Introduction (00-introduction.md)

### C-21  [3 cross-references] [severity: error] [confidence: high]
File: 00-introduction.md, "What you need to know beforehand" (line ~463–464)
Text: "filters and the Z-transform in its [Chapter 7](07-ambiguity-function.md);"
Problem: this is the python-audio course's Chapter 7 (Filters: Z-transform, poles, stability, phase), but it was linked to this book's Chapter 7, the ambiguity function — exactly the script slip proof-known.md warns about. In the PDF it becomes a page reference to the wrong chapter.
Fix: "filters and the Z-transform in its Chapter 7;" (plain text, no link).
Verified: python-audio/THEORY.md line 918 "## 7. Filters: Z-transform, poles, stability, phase"; the other sister mentions in the paragraph (Chapter 8, 9, 6) are unlinked.

### C-22  [4 consistency] [severity: error] [confidence: high]
File: 00-introduction.md, roadmap for Chapter 12 (line ~320)
Text: "and 128 chirps add a Doppler axis of ±16.223 m/s."
Problem: ±16.223 m/s is the module's span with the 77 GHz start wavelength; Chapter 12 (Example 12.15, Exercise 12.15) shows the true unambiguous span is ±15.81 m/s (79 GHz centre wavelength). proof-known.md asks that the Intro not quote the module's span as the true one.
Fix: "and 128 chirps add a Doppler axis of ±15.81 m/s (±16.22 m/s on the module's axis, which uses the 77 GHz start wavelength)" — or simply "±15.81 m/s".
Verified: Ch 12 Example 12.15 output "lambda(79 GHz)/(4 T_r) = +-15.812 m/s".

### C-23  [2 numbers / 4 consistency] [severity: error] [confidence: high]
File: 00-introduction.md, roadmap for Chapter 12 (line ~324–325)
Text: "Their echoes migrate through 4.3 range cells"
Problem: 5.39 m of migration is 4.3 range *samples* (1.2491 m apart); the range resolution cell is c/(2B) = 1.499 m, so it is 3.6 cells. Ch 12 says "5.39 m or 4.3 range samples" (§12.4.1) and "4.31 range samples" (Example 12.32); course-errors.md records THEORY's "4.3 range bins" as this very slip.
Fix: "Their echoes migrate through 4.3 range samples (5.39 m)".
Verified: 5.388/1.2491 = 4.31; 5.388/1.499 = 3.59.

### C-24  [5 citations / 3 cross-ref] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, "References" (line ~854)
Text: "as when the ambiguity function's volume theorem meets the uncertainty relation of the quantum mechanics book, §3.3."
Problem: the place where the volume theorem meets the uncertainty relation is Ch 7 §7.4.2, which cites "the quantum mechanics book, §3.4.3" — the QM section with "Gabor's Limit", the time–frequency form. §3.3 is Robertson's inequality for x and p. Ch 1 and Ch 2 cite §3.3.2/§3.3 for other analogies, so the Intro's example should match Ch 7.
Fix: "…the uncertainty relation of the quantum mechanics book, §3.4.3."
Verified: quantum-mechanics/book/03-uncertainty.md headings; §3.4.3 contains "#### Gabor's Limit".

### C-25  [4 consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md, notation table (line ~815)
Text: "| `v` | target radial velocity (8); range rate (12, FMCW); platform speed (12, SAR) |"
Problem: Chapter 12 writes the FMCW range rate as `ṙ = dR/dt` throughout (and `v_r = −ṙ` for the closing speed); `v` in Ch 12 is only the SAR platform speed. The table invites the reader to look for a `v` that is not there.
Fix: "| `v` | target radial velocity (8, 11); platform speed (12, SAR); the FMCW range rate is `ṙ` (12) |".
Verified: grep of 12-fmcw-sar.md §12.2 (ṙ in every formula, e.g. Δφ = 4πṙT_r/λ, v_max, δR = ṙTf_c/B).

**Intro checked, no finding:** every roadmap figure against its chapter: 149.9 km, 21.99 dB, 12.04 dB, 13.2 dB → 165.89 km (Ch 10 Example 10.13 uses the same pair); 7.947 m²; 0.886 λ/D, −13.26 dB, 1.22 λ/D; 4.12√h km; 141.03 km; 3.6550 at ka = 1.028; 41.46 and 36.68 dBsm (4πA²/λ², 4πa⁴/(3λ²)); 13.18/21.14/17.30 dB; −173.98 dBm/Hz (= −203.98 dBW/Hz); 18.06 dB for energy 64; 6.02 dB straddle at one sample per width; Ch 6 figures (1000, 14.99 m, −13.27 → −42.7 dB, 1.34 dB, ×1.47, 75 m, 250 kHz); Ch 7 −22.28 dB → within 3 dB; Ch 8 14.99 m/s, 41 dB, 51.10 dB, −29.90 m/s, 839.4 m/s; Ch 9 2.01/9.45 dB, 0.93 → 0.40 vs 0.91, 25.94 dBsm, 2117; Ch 10 6.359°/12.993°/−46.18°/−124.9 dB/12.006 dB; Ch 11 0.36/0.08/6 m/0.972/3e−6/466 vs 40 m; Ch 12 2.6060 MHz, 0.886 m, 8.24 dB; "the radars" bullet (3.181 m dish, 1.852° beam = 1.029λ/D; 2001.38 Hz; 359.8 m; 5 m); 1 μs → 149.9 m, 100 km → 667.13 μs; 2.82 dB → 0.850; 5.27 dB per pulse noncoherent consistent with 13.18 − 7.92 (rounding); λ² at 3 GHz −20.01 dB m²; the 2E/N₀ vs E/σ² paragraph; Doppler and FMCW sign statements match Ch 8 and Ch 12; complex_noise default rng = default_rng(0) on every call (as stated); cosine-taper efficiency 8/π²; computational-physics §1.1, §2.2, §2.3, §10.4 (10.4 is "Statistical Errors and Critical Slowing Down") exist as described; versions Python 3.11, NumPy 2.4, SciPy 1.17 match the venv. Pending (Ch 1): the "10.103 km" and "−47.99 dBsm" for a 160 km target (160 − 149.896 = 10.104 km by rounding; 40 log₁₀(10.1038/160) = −47.985 dB).

## Chapter 1

### C-26  [1 math / 4 consistency] [severity: error] [confidence: high]
File: 01-radar-equation.md, §1.4.3, Example 1.28 statement (line ~1516–1518)
Text: "and with a one-way attenuation of 0.01 dB/km, which has no closed form and which the module's `max_detection_range_attenuated` ([Chapter 2](…)) solves"
Problem: For constant one-way attenuation α the equation 40 log₁₀(R_f/R) = 2αR has the closed form R = W(cR_f)/c with c = α ln10/20000 per m (Lambert W); Chapter 2 states and checks exactly this (course-errors.md, Ch 2 entry; proof-known.md asks that no chapter contradict it). Ch 1 repeats THEORY.md's "no closed form".
Fix: "…0.01 dB/km, which the module's `max_detection_range_attenuated` ([Chapter 2](02-antennas-propagation.md)) solves numerically (for a constant attenuation [Chapter 2](…) also gives a closed form with the Lambert W function); the program checks it by bisection".
Verified: W-function form: with x = R, 40 log₁₀(R_f/x) = 2αx/1000 ⇔ x e^{cx} = R_f with c = α ln 10/20000 m⁻¹; R_f = 165.89 km, α = 0.01 → c = 1.1513e−6, W(0.19099) = 0.16237 → R = 141.03 km, matching Example 1.28.

### C-27  [1 convention] [severity: imprecise] [confidence: medium]
File: 01-radar-equation.md, §1.3.2 "Noise Figure, Losses and the SNR" (line ~1026–1028)
Text: "`S` is the echo's power averaged over carrier cycles (which `|s|²` at complex baseband gives automatically)"
Problem: with the chapter's own convention x(t) = Re{s(t) e^{i2πf_c t}} (and Example 1.5's demodulation by 2e^{−i2πf_c t}, which returns |z| = 1 for a cos of unit amplitude), a carrier of envelope |s| has cycle-averaged power |s|²/2; |s|² is its instantaneous peak, twice the average — exactly the factor the Intro (Noise section, "One factor of 2 needs care") attributes to the real-signal convention. The SNR is unaffected because the complex noise is doubled the same way, but the parenthetical is wrong as stated.
Fix: "`S` is the echo's power averaged over carrier cycles, and `kT₀BF` the average noise power; at complex baseband both `|s|²` and `E|n|²` are scaled by the same factor, so their ratio is this SNR."
Verified: Example 1.5 (cos amplitude 1 → |z| = 1; mean of cos² = ½).

### C-28  [4 consistency] [severity: imprecise] [confidence: medium]
File: 00-introduction.md line ~71 vs 01-radar-equation.md line ~850
Text (Intro): "and its dish, 3.181 m across, has a 1.852° beam" / (Ch 1): "40 dBi at 3 GHz is a dish about 4 m across (Example 1.26)"
Problem: the same radar's dish is 3.181 m in the Intro (a uniformly lit dish, aperture efficiency 1, Ch 2 Example 2.3) and about 4 m (4.107 m at efficiency 0.6) in Ch 1. Ch 2 reconciles the two (line ~358), but the Intro gives the 3.181 m figure without the qualifier.
Fix (Intro): "and a uniformly lit dish giving it, 3.181 m across, has a 1.852° beam" — or "its dish, 3.181 m across if uniformly lit (4.1 m at a realistic 60 % efficiency), …".
Verified: grep of 3.181/4.107 across the book.

**Ch 1 checked, no finding:** delays (667.1282 μs, 741.3128 μs, 4.6699 ms), 149.896 m/μs, 12.3552 μs per nmi, 30 m air error; Example 1.3 (1 J, 0.150/14.990 km blind zones); Example 1.4 (4002.769 samples, +3.46 m); baseband sign e^{−i4πR/λ}, λ/8 → −π/2; Ex 1.1–1.7 (2.5644 s; 6.671 ns; ellipsoid; d = 0.04, 0.50 J; 1798.8 m; 29.98 MHz; +1.2575 rad); apparent ranges (10.104, 23.731, 113.731 km); Example 1.7 (1067.4 μs, 67.4 μs, −17.04 dB, 10.103 km within half a bin of 10.104); gcd PRF 100 Hz → 1498.96 km; Ex 1.8–1.11 (499.65 Hz; 1349.0 Hz; 6004.2 Hz → 12.01 kHz, 12.48 km; 23.35 PRIs, 10.477 km); two-triangle analysis (2N − d, 1.5/1.0/0.5); straddle 20 log₁₀(1 − Δt/(2τ)) (−0.45/−2.50/−6.02 dB, 29 % range); Ex 1.12 (0.586N), Ex 1.13 (anti-phase max 5, zero midway); rect spectrum, 238 Hz bin, 0.886/τ; c/(2B) table; Example 1.14 (±499 kHz, 0.885 μs = 132.6 m); Ex 1.14 (999.3 MHz), 1.16 (14.99 km); power densities (7.9577 μW/m², 79.58 mW/m², ×17,000 below sunlight); 6.3326e−13 W/m²; A_e = 7.9467 m², −82.98 dBm, 172.98 dB ≈ 2 × 10¹⁷; Ex 1.18 (0.5642 m, ka = 35.5); Ex 1.20 (−91.15 dBm); kT₀ (−203.98 dBW/Hz), 0.447 μV, 31 dB; T_e = 288.6 K; budget column 21.99 dB; (4π)³ = 32.98 dB; Example 1.22 (7.75 dB recomputed by hand; 2 × 10¹¹ in R⁴); Ex 1.23 (14.95 dB); R_max = 165.89 km at 13.2 dB, 13.18 dB exact, P_d = 0.9021 (matches course-errors); Ex 1.26 (354.7, 185.68 km, 12 %); fourth-root table (1.1892, 2.0, 1.4142, 1.1220, 0.5623, 1.7783); Example 1.26 (D = 4.107 m, 95.78/287.33/302.87/90.86 km, 1.2 m); Example 1.27 (−47.99 dBsm from R_app = 10.103 km, 903.6 Hz, 524.59 km) — resolves the Intro "pending" item: the Intro's 10.103 km and −47.99 dBsm are Example 1.27's; Example 1.28 (295.00, 524.59, 141.03 km, 2.82 dB, 15 %); Ex 1.31 (10.70 → 11 pulses). Also resolves the Ch 9 "pending" item: Ch 1's S-band radar is 1 MW, 40 dBi, 3 GHz, 1 μs, 1 MHz, F 3 dB, L 6 dB, PRF 1 kHz, exactly as Examples 9.3 and 9.25 and Example 10.13 state. Citations: Mahafza 3rd ed. CRC 2013, Johnson 1928 and Nyquist 1928 (Phys. Rev.), Friis 1944 (Proc. IRE) correct. Sister citations: python-audio Chapter 1 has the 6.02 dB per bit rule; Chapter 8 for FFT padding; computational-physics §1.1.1 (number representation) fine; QM §3.3.2 (Robertson, Cauchy–Schwarz) and §3.3.3 (spreading Gaussian) plausible as cited.

## Chapter 2

### C-29  [3 cross-references] [severity: imprecise] [confidence: high]
File: 02-antennas-propagation.md — bare references to this book:
- l.39 "the taper loss returns in Chapter 6 as the cost of a window" → `[Chapter 6](06-pulse-compression.md#632-the-price-of-a-taper)`
- l.278 "which is 4π for a lossless antenna (§2.1.1)" → `[§2.1.1](#211-directivity-and-gain)`
- l.291 "is derived in §2.2.2" and l.344 "comes in §2.2.2" and l.888 "The Hankel transform of §2.2.2" → `[§2.2.2](#222-the-circular-aperture)`
- l.321 "(*surface error*, also in §2.3.2)" → `[§2.3.2](#232-what-a-taper-costs)`
- l.378–379 (Ex 2.6) "move Chapter 1's radar" → link
- l.653 (Ex 2.9) "the parabolic taper `1 − ρ²` of §2.3.1" and l.709 "(§2.3.1)" → `[§2.3.1](#231-tapered-illuminations)`
- l.991 "In pulse compression (Chapter 6)" and l.1000 "from Chapter 6's `radar.window_snr_loss_db`" → link
- l.1055 "the reciprocity relation of §2.1.2" → `[§2.1.2](#212-effective-aperture-and-reciprocity)`
- l.1423–1424 "Unlike every other loss of Chapter 1" → link
Verified: C-work/links.py (plus a manual read for the two references split across lines, which the line-based script misses).

**Ch 2 checked, no finding:** EIRP 100 dBW; 41252.96 deg², 4.1253 deg², 2.031°; Ex 2.1 (3.162 W, 2.516e−5 W/m², 35.0 dB), 2.2 (6.42°), 2.3 (0.7943); thermodynamic λ²/(4π) argument (kT/λ² per polarization); ∫₀^∞ J₁²/x dx = ½ → Ω_A = λ²/A, tail 4/(πX); A_e = 7.947 m², D = 3.181 m, λ/D = π/100; Example 2.5 (50.46 dBi, 0.556°, 3.8146 cm², 19.53 mm); fixed-area form P_tA_e²σ/(4πλ²R⁴…); Ex 2.4 (4.107 m), 2.5 (0.1305 λ², 13.03 cm²), 2.6; far-field expansion, λ/16 → 2D²/λ (202.52 m, 1601.11 m, 1.28 m); midpoint-rule error h²πu sin(πu)/6 (sign and size), ratio 16; sinc metrics (0.4429, 1.4303, −13.26 dB, 26.5 dB two-way); Ex 2.7 (467 m), 2.8 (0.3898; next term +2(πu)⁴/45), 2.9; Hankel transform and 2J₁(x)/x; Airy metrics (1.0290, 1.2197, −17.57 dB at x = 5.1356); circle vs line ×1.162/×1.220/−4.31 dB; chord taper √(1 − 4ξ²); Ω_A = 1.2025θ₃², 34306/θ_deg²; Example 2.11 (32.33 mrad, 3.233 km); Ex 2.10 (1.880 m), 2.11, 2.12 (1.616 km, 10.8 cells); cosine-taper derivation and limit π/4 at u = ½, −23.00 dB, ×1.342; Hamming closed form (sin πu/π)(0.08u² − 0.54)/(u(u² − 1)) and the extra null √6.75; −42.675 dB and the 10⁻⁴ dB print rounding; parabolic disc 8J₂/x², 1.6347, η = 3/4 (−1.249 dB), −24.64 dB, 1.2697; Ex 2.13, 2.14 (u = 2.5 at 25/46), 2.15 (5/6); efficiencies 0.8106/0.7338 and the dB differences 9.74/29.41; Parseval equivalent widths (π²/8, 1.3628; python-audio Chapter 8 does list ENBW 1.363 for Hamming, 1.500 for Hann, and the 6(m+1) dB/octave rule); Ruze (0.9388/0.8571/0.5396; 2 mm); Ex 2.16, 2.17 (2/3), 2.18 (1.145 mm); horizon 4.1218√h km, k = 4/3 ↔ −39.2e−6/km, duct at −157e−6/km; 27.65/430.6 km, 7.6 km; Ex 2.19 (29.83 km), 2.20 (55.78 m), 2.21; two-ray F, nulls/peaks (13.343, 6.671, 4.448 km), +9.55 dB at 20 km; the module's e^{+ikΔ} vs e^{−ikl} (course-errors) is correctly noted as irrelevant for real Γ; slope −40(1 + x cot x) and Example 2.21; elevation lobes (0.3747 mrad; 3.747/7.495/11.242/14.990 m); Ex 2.22–2.24 (−12.04/+7.04 dB); Example 2.23; Lambert W derivation c = α ln10/20000 and Example 2.24; Ex 2.25 (134.21, 143.28 km; radius 1/e), 2.26 (0.07259 dB/km, 82.945 km). Sister citations: computational-physics §5.3.2 (Spectral Accuracy of the Rectangle Rule) correct; QM §3.3 for Δx Δp correct. Citations Born & Wolf 7th ed. 1999, Ruze 1966 (Proc. IEEE), Balanis 2016, Taylor 1955 correct.

## Chapter 3

### C-30  [4 consistency / 5 citations] [severity: imprecise] [confidence: high]
File: 03-radar-cross-section.md, §3.2.1 "Multipoles on a Sphere" (line ~316–324) and Further reading
Text: "The scattered amplitudes, up to sign, are the *Mie coefficients* `a_n = j_n(x)/h_n(x)`, `b_n = [x j_n(x)]′/[x h_n(x)]′`."
Problem: proof-known.md says Ch 3 warns that the module and THEORY.md label the two coefficients the other way round from Bohren and Huffman; the chapter in fact contains no such warning — Bohren & Huffman (1983) appear only in Further reading and are never cited in the text (so the PDF never numbers them in the prose). A reader who opens B&H, the standard reference the chapter lists, finds `a_n` for the electric (TM) family (`ψ_n′/ξ_n′`-type) and `b_n` for the magnetic one. The chapter's own usage is internally consistent (Example 3.9: `b₁/a₁ ≈ −2`, "the electric twice the magnetic", so its `b_n` is the electric family), and the backscatter sum and Q_sca are symmetric under the swap, so no number is affected.
Fix: after the coefficient formulas add: "Here `a_n` belongs to the magnetic (TE) multipoles and `b_n` to the electric (TM) ones, the labelling of the course module; Bohren and Huffman (1983) use the opposite labels. The backscatter sum and the total cross section are unchanged by the swap." This also cites B&H in the text.
Verified: grep (no "Bohren" outside Further reading); Example 3.9 output b_1/a_1 = −2.0045; PEC multipole boundary conditions (tangential E ∝ z_n for TE, ∝ (1/r)d[r z_n]/dr for TM).

### C-31  [6 language / precision] [severity: typo] [confidence: medium]
File: 03-radar-cross-section.md, §3.2.2 "The Rayleigh Region" (line ~503–505)
Text: "a factor `|K|²`, `K = (ε − 1)/(ε + 2)` (about 0.93 for water at microwave frequencies)"
Problem: the parenthesis attaches 0.93 to `K`; it is `|K|²` that is about 0.93 (`|K|` ≈ 0.96). Ch 9 writes "`|K|² ≈ 0.93` for water", correctly.
Fix: "a factor `|K|²` (about 0.93 for water at microwave frequencies), with `K = (ε − 1)/(ε + 2)`".

**Ch 3 checked, no finding:** σ definition and field/power dB statement; Example 3.1 (−90.99 dB, 13982 = 41.46 dBi, 66.7 m); Example 3.2 table (52.46 km, 524.59 km); Ex 3.1 (π m² = 4.97 dBsm), 3.2; Example 3.3 (31.00/41.46/59.19 dBsm, 28.19 dB, ×659); scale law s²; Example 3.4 (ka = 6.2875); Example 3.5 (0.859° null; 42 dB span); Ex 3.3 (+6.02 dBsm); spherical Bessel/Hankel forms; circle property a_n = cos φ e^{−iφ}; e^{−iωt} vs e^{+iωt} remark; Example 3.6 (n_max = 7; ratios 12 → 190); backscatter sum (matches B&H's form); Wiscombe n_max (66 at 50, 120 at 100); Q_sca/Q_ext and Example 3.8 (1.0006); Ex 3.6; Rayleigh dipoles p = 4πε₀a³E₀, m = −2πa³H₀, 9(ka)⁴ and (10/3)(ka)⁴; −0.185(ka)²; creeping-wave period 2π/(2 + π) = 1.222, Example 3.10 (λ = 6.111a, +5.63 dB); optical πa² by the solid-angle argument, πρ₁ρ₂; Ex 3.7 (4.4067e−10 m², −93.56 dBsm, 0.07 %), 3.8 (0.637 mm, 1.63 cm), 3.9 (0.7854 and 201.06 m², 24 dB); Example 3.12/3.13; Ex 3.10 (20.92 dB), 3.11 (ka = 18.86, 9.5 dB); PO tilted-plate integral and σ(θ) (35.92/24.06/22.84 dBsm recomputed), null λ/(2a), half-widths 0.380 vs 0.761°; Example 3.15 (1.2286°, 50.31/45.69 dBsm, 0.186°, 185 m); Ex 3.12, 3.13 (0.0823°, ×4.6); trihedral reversal, hexagon 2/3, a²/√3, 4πa⁴/(3λ²), −4.77 dB; Examples 3.16–3.18 (63× wider; 38.27 cm; 54.41 dBsm, +17.73 dB); Ex 3.14 (0.6806 m), 3.15, 3.16; phasor-sum statistics, 2k = 126 rad/m; Example 3.19 spans; decorrelation sinc, λ/(2L) = 0.191°, c/(2L) = 9.99 MHz, 0.0248°; χ²-4 density; a = 1 + √2; Ex 3.17 (2N² − N fourth moment), 3.18 (0.87 cm); square-law P_fa, Rice density, Marcum Q; Swerling 1 closed form (21.14 dB); Swerling 3 Laplace-transform derivation (checked step by step), Example 3.24 factors (27.827, 0.6087, 1.4786); Ex 3.19 (12.77 dB), 3.21; Example 3.25 (R_max 166.0/105.0/131.0 km from 13.18 dB — note this is 166.05 km, not the 165.89 km of 13.2 dB, and the text says so); crossovers 0.3130/0.3490; Example 3.27 and Ex 3.22, 3.23 (6.29 vs 5.27 dB). Sister citations: computational-physics §1.2.2 (stable rewriting) and §10.4.1 (autocorrelation and error bars) correct. Citations Knott et al. 2nd ed. 1993, Ruck et al. 1970, B&H 1983, Mie 1908, Wiscombe 1980, Swerling 1960, Marcum 1960 correct.

## Chapter 4

### C-32  [3 cross-references] [severity: imprecise] [confidence: high]
File: 04-noise-detection.md — bare references to this book:
- l.159 (Exercise 4.1 answer): "Chapter 1's dB budget" → "[Chapter 1](01-radar-equation.md)'s dB budget"
- l.521: "Chapters 5 and 9, like many texts, write `σ²` for the *total* power" → "[Chapter 5](05-matched-filter.md) and [Chapter 9](09-cfar-clutter.md), like many texts, …" (this is the key σ² cross-chapter warning, worth linking).
Verified: C-work/links.py (rerun with a word-boundary fix; the first run skipped l.521 because "units " contains "its ").

### C-33  [6 scope] [severity: imprecise] [confidence: medium]
File: 04-noise-detection.md, §4.4.2 "Linear and Square-Law Detectors" (line ~1478–1479)
Text: "which the program computes by FFT on a fine grid (a direct numerical method, as in THEORY.md's worked example)"
Problem: as in Ch 12 (C-20), the book points its reader at THEORY.md, which the book replaces and the PDF does not contain.
Fix: "… computes by FFT on a fine grid, a direct numerical method."

### C-34  [6 language] [severity: typo] [confidence: medium]
File: 04-noise-detection.md, Exercise 4.13 answer (line ~662)
Text: "[Chapter 9](…) builds on this idea with ordered-statistic CFAR."
Problem: Chapter 9 and the literature call it the *order-statistic* CFAR (OS-CFAR, Rohling 1983).
Fix: "order-statistic CFAR".

**Ch 4 checked, no finding:** Nyquist's line argument (2ℓB/v modes, P = kTB); Johnson and Nyquist in the same issue of Phys. Rev. (vol. 32, 1928) — correct; Planck factor (x = 0.00050, 0.01274; −0.0277 dB); Example 4.2 (30.25 dB = 38.75 − 8.5); Ex 4.2 (121 GHz), 4.3 (0.8949/0.4474 μV); T_e table (35.4, 119.6, 288.6, 1539.8 K); cold-sky 3.83 dB (×2.42); Ex 4.4–4.6; Friis derivation and Example 4.5 (189.6 K, 2.185 dB, 54.55 K behind 15.85); Example 4.6 (9.591 dB, ×1.53 range, cable 3.185 dB); Monte Carlo 3 s.e. 0.47 %; Ex 4.7–4.9; I/Q convention and the σ² (per-quadrature) statement, consistent with Ch 5/9 and complex_noise as proof-known requires; Rayleigh moments (1.2533, 1.1774, √2); exponential power, e^{−10} = 4.54e−5; 4×median gate 2^{−16} (python-audio Chapter 9; 0.9394 median/mean); Rice density and SNR = A²/(2σ²); Example 4.11/4.12 (6.53/12.55 dB, σ²/(2A), tilt √(r/A)); ncx2 moments 11 and 40; Neyman–Pearson proof; Λ(r) values, Λ = 1 at 2.1063σ, Ex 4.18 (0.1088, one in nine); phase-averaged likelihood; T = 5.2565σ, 11.40 dB; Marcum code; Example 4.18 (7.4 dB); ROC table reading; Ex 4.19 (3.717/6.438σ, 4.8 dB), 4.20, 4.21 (6.452σ, 0.9977); 13.183 dB, 1.20σ = 1.28σ − 0.08σ, 166.05 km (matches proof-known's 166.05 vs 165.89); Albersheim formula and its stated validity (N ≤ 8096), Example 4.21 (13.3375, 2.1972, 20.5894, 13.115 dB); Example 4.22 steps (0.99 dB/decade → 0.34); Example 4.23 (1333 cells, 2.084e−10, 6.677σ, +1.75 dB); Ex 4.22–4.24; 17 ms dwell; coherent gain N; Dirichlet loss (half bin −3.89 dB = 2.50 m/s at S band); Ex 4.25, 4.26; gamma/Poisson tail, η = 32.7103 (5.15 dB) — same threshold as Ch 3's Example 3.27; noncentral χ²(2N, 2N·SNR); integration table (7.92 dB gain, 2.08 dB loss; 5.56 dB at N = 100); Example 4.28; Ex 4.27–4.29; Example 4.29 (295.3, 261.9 km); Example 4.30; Example 4.31 (same numbers as Ch 9 Example 9.2; 6.648e−4); Ex 4.30–4.32. Sister citations: QM §1.1.1 (cavity modes, equipartition), §1.1.2 (Planck), Example 1.2 (classical oscillator energy exponential) — all correct; computational-physics §1.1.1 and §10.4.1 correct. Citations Rice 1945 (BSTJ), Neyman & Pearson 1933 (Phil. Trans. A), Marcum 1960, Albersheim 1981 (Proc. IEEE), Swerling 1960, Johnson/Nyquist 1928, Friis 1944 correct.

## Chapter 5

### C-35  [4 consistency of conventions] [severity: error] [confidence: high]
Files: 05-matched-filter.md §5.1.1 (line ~23) against 00-introduction.md (line ~746–747), 01-radar-equation.md §1.1.2 (lines ~258, 267; Example 1.5), 04-noise-detection.md §4.2.1 (line ~502), 06-pulse-compression.md §6.1.2 (line ~92), 07-ambiguity-function.md §7.1.1 (line ~50)
Text (Ch 5): "The course uses the convention `real RF signal = √2 · Re{ s(t) e^{+i2πf_c t} }`, so that `|s(t)|²` is the RF power averaged over a carrier cycle"
Text (Intro, Ch 1, 4, 6, 7): "A real radar signal … is `Re{s(t) e^{i2πf_c t}}`" (no √2); Ch 1 Example 1.5 demodulates with `2e^{−i2πf_c t}` and gets `|z| = 1` for a unit cosine.
Problem: two different passband normalizations are each presented as "the course's/book's" convention. They differ by exactly the factor 2 (3.01 dB) that the Intro and Ch 5 take pains to explain. Without the √2, `|s|²` is twice the cycle-averaged power (the instantaneous crest power), which contradicts Ch 1's own statement that `|s|²` "gives automatically" the carrier-averaged power (C-27), the Intro's "`|s|²` is power in watts at a 1 Ω reference" (line ~831) and `rect_pulse`'s docstring ("|s|² is power in W"). Ch 5's √2 is the one consistent with the module; the other five chapters should adopt it, or Ch 5 should say that the √2 makes `|s|²` the average power and that the other chapters' formula without it is the same up to that scale. (SNRs are unaffected, since signal and complex noise scale together.)
Fix: in the Intro (Signals section), Ch 1 (eqs. at l.258/267 and the Example 1.5 text, demodulating with `√2 e^{−i2πf_c t}`), Ch 4 (l.502, with `√2cos`, `−√2 sin` mixers), Ch 6 (l.92) and Ch 7 (l.50), write the passband signal as `√2 Re{s(t) e^{i2πf_c t}}`, "so that `|s|²` is the power averaged over a carrier cycle (Chapter 5)". If Example 1.5's printed `|z| = 1.000000` is to stay, state that its echo is `√2 cos(…)` (a cosine of cycle-averaged power 1), or keep the unit cosine and note that `|z|² = 1` is then twice its cycle-averaged power.
Verified: grep of "Re{" in all chapters; radar.py rect_pulse docstring; mean of cos² = ½.

(C-27 is the Ch 1 instance of this; resolve both together.)

**Ch 5 checked, no finding:** σ² convention (total complex power) stated and contrasted with Ch 4 — matches proof-known; noise through a filter σ²Σ|h|²; Example 5.2 (min(L,N)²/L); Ex 5.1 (4.54e−5 vs 4.35e−5, s.e. 3.4e−6), 5.2 (1.25 dB); Cauchy–Schwarz proof; E cos² = 1/N (Example 5.3, Ex 5.3); North's bound and h = K s*(t₀ − t) (North 1943/1963 statement correct); Example 5.4; the factor-2 discussion (σ_r² = N₀/(2Δt), 2E/N₀ vs E/N₀) and Example 5.5 (1.92 s.e.); four pulses one energy (1.6 % = 0.07 dB); Example 5.7 (1 J → 21.99 dB/165.89 km; 10 J → 31.99 dB/295.00 km); Example 5.8; Ex 5.5 (11.14 dB), 5.6; fft_correlate description (zero lag at len(h) − 1; padding to the next power of two ≥ len x + len h − 1); autocorrelation properties and Example 5.10 (−0.56, −2.50, −22.28 dB); Ex 5.7, 5.8; R ↔ |S|² and Example 5.11; widths 0.5858τ, 0.8859/B, null ratio 16; Example 5.13 (plateau, half-peak dip at 96); Ex 5.9, 5.10 (9.993 MHz, 1.499 GHz); efficiency and Example 5.14; Gaussian pair 2ab/(a² + b²), 1 − ε²/2, Ex 5.11 (2.024, 0.494); RC model (RC = 1/(πB), η = 2(1 − e^{−x})²/x; 0.891 dB at Bτ = 0.4), Newton root 1.256431, 0.796 μs, 0.70 dB; Ex 5.13, 5.14 (5.03/5.70 dB, 8.95 dB); brick wall Si formula, y″(0) = 2B sinc′(Bτ/2), validity Bτ < 2.86 and Example 5.18 (4.566 vs 4.423 dB at ±0.167τ) — exactly the corrected statement proof-known requires; optimum 2 sin z = Si(z) → 1.3709, 0.84 dB; straddle 20 log₁₀(1 − Δ/(2τ)), mean-loss closed form (−1.19, −2.67, −0.567, −0.277 dB recomputed), Ex 5.17 (0.2175τ, 4.598 MHz), 5.18 (−4.343a); sinc straddle −3.92/−0.91 dB; Dirichlet 1/(64 sin(π/128)) = 0.6367; Example 5.25 ranges (160.56/149.64/117.30 km; 1.510×); Ex 5.19 (−0.224 dB), 5.20. Sister citations: "the algorithms course, Chapter 10" (Rabin–Karp, FFT wildcard string matching as a matched filter) exists and is correct; python-audio Chapter 8 (FFT, scalloping) correct. Citations North 1963 (Proc. IEEE 51, 1016–1027), Turin 1960 (IRE Trans. IT-6, 311–329), Woodward 1953 correct.
Minor (not numbered): l.391 cites "the quantum mechanics book's uncertainty principle" without a section; the convention asks for "the quantum mechanics book, §N.k" — §3.4.3 (as Ch 7) would fit.

## Language and Markdown (collected)

### C-36  [6 language / Markdown] [severity: typo] [confidence: high]
- 05-matched-filter.md, table after Example 5.5 (line ~190): the cell "envelope power, `|y|²`" puts a `|` inside backticks in a table row, which breaks the table in many Markdown renderers (the brief lists this case). → "envelope power, the squared magnitude of `y`" (or escape as `\|y\|²` if the site's renderer supports it).
- 01-radar-equation.md, after the `radar_equation_snr` excerpt (line ~1045): "Gain, noise figure and losses go in in dB" → "Gain, noise figure and losses are passed in dB".
(Other "odd backtick" hits of C-work/md.py are inline code wrapped across two lines inside one paragraph, which is valid Markdown. No `$…$` LaTeX found.)
