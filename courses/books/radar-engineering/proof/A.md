# Proofreader A — radar-engineering book (front to back)

Summary: (to be written when all files are read)

Progress: Intro, Ch 1–7 done (entries A-1 … A-24). Next: Ch 8.

## 00-introduction.md

### A-1  [cross-reference] [severity: error] [confidence: high]
File: 00-introduction.md, "What you need to know beforehand" (line ~464)
Text: "filters and the Z-transform in its [Chapter 7](07-ambiguity-function.md)"
Problem: a python-audio course chapter number was linked to this book's Chapter 7 (the known link-script slip: "its Chapter 7" was linked). The python-audio course's Chapter 7 is "Filters: Z-transform, poles, stability, phase"; this book's Chapter 7 is the ambiguity function.
Fix: "filters and the Z-transform in its Chapter 7;" (plain text, no link).
Verified: python-audio/THEORY.md heading "## 7. Filters: Z-transform, poles, stability, phase"; all other "its Chapter N"/"the python-audio course, Chapter N" in the Intro are plain.

### A-2  [citations] [severity: imprecise] [confidence: medium]
File: 06-pulse-compression.md, Further reading (affects the merged PDF bibliography)
Text: "I. G. Cumming and F. H. Wong, *Digital Processing of Synthetic Aperture Radar Data*, Artech House, 2005."
Problem: the Intro and Ch 12 list the same book with its full title "…Radar Data: Algorithms and Implementation". The PDF's de-duplication (site/ssg/book.py work_keys: first 80 normalized characters, or first-author|year|italic title) does not match the shortened title, so the merged bibliography prints Cumming and Wong twice. (Revised after the coordinator's correction that THEORY.md's list is not merged when chapters exist: with THEORY excluded, this is the only duplicate among the 60 chapter entries.)
Fix: give Ch 6's entry the full title, as in the Intro and Ch 12.
Verified: ran the real Bibliography.add_work over the 13 chapter Further-reading lists (A-work/bibdup.py, markdown *x* → <em>x</em>): 60 entries, one duplicate pair (Intro/Ch 12 vs Ch 6 Cumming & Wong). Also ran A-work/authyear.py: every "Surname … year" mention in the text of all 13 files has a chapter entry with that first author and year (Mozeson 2004 is the second author of Levanon and Mozeson; Harris's (1978) matches Harris 1978), so no author–year citation is left unnumbered.

### A-3  [consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "The radars in this book" (line ~71) vs 01-radar-equation.md §1.3.1 (line ~850) and Example 1.26
Text: Intro "its dish, 3.181 m across, has a 1.852° beam"; Ch 1 "40 dBi at 3 GHz is a dish about 4 m across (Example 1.26)" (D = 4.107 m at η = 0.6).
Problem: the same S-band radar's dish is given two sizes. 3.181 m is the diameter of a uniformly illuminated (η = 1) circular aperture of A_e = 7.947 m²; Ch 1 assumes η = 0.6. A reader meets "3.181 m" as a fact in the Intro, then "about 4 m" in Ch 1.
Fix: Intro: "and a uniformly illuminated dish 3.181 m across would give it a 1.852° beam ([Chapter 2]…)" — or mention the efficiency assumption.
Verified: sqrt(4·7.9467/π) = 3.181 m; 1.029·0.099931/3.181 rad = 1.852°; Ch 1 Example 1.26 prints D = 4.107 m.

### A-4  [numbers] [severity: imprecise] [confidence: high]
File: 00-introduction.md, roadmap Ch 12 (line ~325)
Text: "Their echoes migrate through 4.3 range cells"
Problem: course-errors.md: THEORY's "4.3 range bins of 1.25 m" counts samples; the resolution cell is c/(2B) = 1.5 m (≈ 3.6 cells). "range cells" usually means resolution cells. (Check against Ch 12's wording; see Ch 12 entries.)
Fix: "migrate through 4.3 range samples (5.4 m)" or whatever Ch 12 settles on.
Verified: 5.388 m / 1.25 m = 4.31; 5.388/1.5 = 3.59.

## 01-radar-equation.md

### A-5  [consistency] [severity: error] [confidence: high]
File: 01-radar-equation.md, Example 1.28 (line ~1517)
Text: "with a one-way attenuation of 0.01 dB/km, which has no closed form and which the module's `max_detection_range_attenuated` ([Chapter 2]…) solves"
Problem: contradicts Ch 2 (known item / course-errors): for constant α the attenuated range has the closed form R = W(cR_f)/c, c = α ln10/20000 per m (Lambert W); only height-dependent α needs a numerical root.
Fix: "with a one-way attenuation of 0.01 dB/km, which the module's `max_detection_range_attenuated` ([Chapter 2](02-antennas-propagation.md)) solves by root finding (for constant α a closed form in the Lambert W function exists, [Chapter 2]); the program checks it by bisection:"
Verified: R_f = 165.89 km, c = 0.01·ln10/20000 = 1.1513e-6 /m, W(0.19099)/c = 141.03 km (scipy.special.lambertw) — matches the printed 141.03 km.

### A-6  [physics] [severity: imprecise] [confidence: high]
File: 01-radar-equation.md, §1.4.2 "The Tyranny of the Fourth Root" (line ~1374)
Text: "A factor of ten in any parameter changes the range by only 1.78."
Problem: false for the gain (and the wavelength at fixed gain), which the previous sentences say enter squared: ten times the gain gives 10^{1/2} = 3.16 times the range.
Fix: "A factor of ten in any parameter that enters the equation once (power, cross section, noise figure, bandwidth, losses) changes the range by only 1.78."
Verified: R_max ∝ (G²)^{1/4} = G^{1/2}; 10^{0.25} = 1.778.

### A-7  [mathematics] [severity: imprecise] [confidence: high]
File: 01-radar-equation.md, Exercise 1.13 answer (line ~625)
Text: "Between the peaks the triangles now have equal slopes of opposite sign, so the sum falls linearly from `+d` to `−d`"
Problem: with amplitudes +1 and −1, between the peaks the positive triangle falls (slope −1) and the negated rising triangle also falls (slope −1): the two contributions have the *same* slope, which is why the sum falls (slope −2) from +d to −d. In the in-phase case the slopes are of opposite sign and cancel (the flat top). The stated reason is reversed.
Fix: "Between the peaks the falling positive triangle and the negated rising one now have the same slope, −1, so the sum falls linearly from `+d` to `−d`…"
Verified: y[k] = (N − |k|) − (N − |k − d|); for 0 ≤ k ≤ d, y = d − 2k.

### A-8  [numbers] [severity: imprecise] [confidence: high]
File: 00-introduction.md roadmap Ch 1 (line ~220) and "Where intuition fails" (line ~338); 01-radar-equation.md Example 1.27
Text: "a target at 160 km appears at 10.103 km"
Problem: R mod R_u = 160 − 149.896 = 10.104 km (Example 1.6 prints 10.104 km); 10.103 km is the simulated matched-filter peak of Example 1.7, rounded to the 14.99 m bin. The Intro states 10.103 km as the apparent range. Not wrong within a bin, but the Intro and Example 1.6 disagree in the last digit.
Fix: Intro: "appears at 10.104 km" (or "about 10.1 km").
Verified: 160 − 299792.458/2 = 10.1038 km; Example 1.6 output.

### A-9  [language] [severity: typo] [confidence: high]
File: 01-radar-equation.md
- line ~580: "a peak a fraction `u/τ` of the half-width from the nearest sample is down by" → "a peak a time `u` from the nearest sample (a fraction `u/τ` of the triangle's half-width `τ`) is down by" (as written, u/τ is called a fraction of the half-width, which makes the offset u²/τ).
- line ~428: very long line "…the `R⁻⁴` law. The far target is *missing* …" fine in output, no action; (no other language slips found).

## 02-antennas-propagation.md

(Checked: every closed form in §2.1–2.4 re-derived — far-field 2D²/λ, midpoint-rule error h²πu sin(πu)/6, sinc/Airy/cosine/Hamming/parabolic nulls and sidelobes, Hamming three-sinc closed form and extra-null formula, η for cosine, Hamming, Hann, parabolic disc (3/4) and parabolic line (5/6), Parseval equivalent width, Ruze, k-factor, horizons, two-ray nulls/peaks, slope −40(1 + x cot x), Lambert W and its series; all numbers agree. Intro's 141.03 km, 3.181 m, 1.852°, 4.12√h and 1.344 dB confirmed.)

### A-10  [cross-reference] [severity: error] [confidence: high]
File: 02-antennas-propagation.md, several places
Problem: references to this book that are not links (book rule: every reference to this book is a Markdown link).
- line ~39: "the taper loss returns in Chapter 6 as the cost of a window" → "[Chapter 6](06-pulse-compression.md)"
- line ~278: "which is 4π for a lossless antenna (§2.1.1)" → "([§2.1.1](#211-directivity-and-gain))"
- line ~292: "is derived in §2.2.2" → "[§2.2.2](#222-the-circular-aperture)"
- line ~321: "(*surface error*, also in §2.3.2)" → "[§2.3.2](#232-what-a-taper-costs)"
- line ~344: "comes in §2.2.2" → linked
- line ~378: "move Chapter\n1's radar" (Exercise 2.6) → "[Chapter 1](01-radar-equation.md)'s radar"
- line ~653: "the parabolic taper `1 − ρ²` of §2.3.1" → "[§2.3.1](#231-tapered-illuminations)"
- line ~709: "a taper widens the beam and lowers the sidelobes (§2.3.1)" → linked
- line ~888: "The Hankel transform of §2.2.2" → linked
- line ~991: "In pulse compression (Chapter 6)" → linked
- line ~1000: "from Chapter 6's `radar.window_snr_loss_db(…)`" → linked
- line ~1055: "the reciprocity relation of §2.1.2" → "[§2.1.2](#212-effective-aperture-and-reciprocity)"
- line ~1423: "Unlike every other loss of Chapter\n1" → "[Chapter 1](01-radar-equation.md)"
Verified: grep of the chapter; headings confirm the anchors' targets.

### A-11  [physics] [severity: imprecise] [confidence: high]
File: 02-antennas-propagation.md, §2.4.2 "The R⁻⁸ Tail", after Example 2.21 (line ~1343)
Text: "Beyond its 12 dB peak at 13.3 km the sea skimmer's echo falls twice as fast as the radar equation predicts"
Problem: the example just printed shows the slope going from −40 dB/decade at the peak through −64 (20 km) and −72 (27.65 km) to −79 (100 km): the echo falls "twice as fast" (−80) only asymptotically, not right beyond the peak.
Fix: "Beyond its 12 dB peak at 13.3 km the sea skimmer's echo falls ever faster than the radar equation predicts, approaching twice as fast,"
Verified: Example 2.21 output; −40(1 + x cot x) at x = π/3 is −64.18.

(Sister citations in Ch 2 verified: python-audio Ch 8 ENBW 1.363 Hamming / 1.5 Hann, sidelobe decay rule; computational-physics §5.3.2 covers both the periodic rectangle rule and Gauss–Legendre; quantum mechanics §3.3.)

## 03-radar-cross-section.md

(Checked: σ definition, plate 4πA²/λ², tilted-plate PO integral and first null λ/(2a), half-widths 0.380°/0.0823°, Mie circle property, Rayleigh dipole arithmetic 9(ka)⁴ and (10/3)(ka)⁴, creeping-wave period 2π/(2+π), optical πa² ray argument, ellipsoid πa²b²/c², trihedral hexagon and 4πa⁴/(3λ²), edge lengths, decorrelation λ/(2L) and c/(2L_r), N-scatterer variance 1 − 1/N, Rice-power variance (2a+1)/(a+1)², Swerling 1 and the Swerling 3 Laplace-transform derivation step by step, gamma threshold 32.710 for N = 10 (scipy gammaincc), Ex 3.19/3.21/3.23 numbers, R_max 166.0/105.0/131.0 km. Intro numbers 3.6550 at 1.028, 41.46, 36.68, 13.18/21.14/17.30, 7.96, 10.20 vs 10.30 confirmed.)

### A-12  [consistency] [severity: imprecise] [confidence: high]
File: 03-radar-cross-section.md, §3.2.1 "Multipoles on a Sphere" (line ~316–335) and Further reading
Text: "a_n = j_n(x)/h_n(x),     b_n = [x j_n(x)]′/[x h_n(x)]′."
Problem: (known item) the chapter follows the module/THEORY labels, in which a_n = j_n/h_n is the *magnetic* (TE) multipole and b_n the *electric* one (the chapter's own Rayleigh section confirms it: "b₁ ≈ −2a₁ … with the electric twice the magnetic", line ~522). Bohren and Huffman (1983), listed in this chapter's Further reading, use the opposite labels (their a_n = ψ_n′/ξ_n′ is electric). The chapter is internally consistent, but it never says which coefficient is electric where they are defined, and never warns of the swap, so a reader checking against Bohren and Huffman will find a_n and b_n exchanged (the proof-known note says Ch 3 states this; it does not, at least not in the text: grep for "Bohren" finds only the bibliography entry).
Fix: after the coefficient formulas add: "Here `a_n` belongs to the magnetic (TE) multipoles and `b_n` to the electric ones; Bohren and Huffman (1983) label them the other way round. The backscatter sum and `Q_sca` are symmetric under the swap, so no cross section changes."
Verified: radar._sphere_mie_terms; TE family has E_tan ∝ z_n(kr) → boundary j_n + c h_n = 0; Example 3.9 b₁/a₁ = −2.0045.

### A-13  [physics] [severity: imprecise] [confidence: medium]
File: 03-radar-cross-section.md, §3.2.2 "The Rayleigh Region" (line ~503)
Text: "Raindrops are dielectric, with no magnetic dipole and a factor `|K|²`, `K = (ε − 1)/(ε + 2)` (about 0.93 for water at microwave frequencies)"
Problem: the value 0.93 is that of |K|², not of K (|K| ≈ 0.96). As placed, the parenthesis attaches to K.
Fix: "and a factor `|K|²` ≈ 0.93 for water at microwave frequencies, with `K = (ε − 1)/(ε + 2)`,"
Verified: standard weather-radar value |K_w|² = 0.93 (e.g. Doviak and Zrnić); confidence medium only because the sentence could be read either way.

### A-14  [cross-reference] [severity: imprecise] [confidence: medium]
File: 03-radar-cross-section.md, lines ~3, 19, 28, 29, 960, 1040, 1213, 1227, 1249, 1384, 1404
Text: e.g. "[Chapter 4](04-noise-detection.md#43-the-neymanpearson-threshold) derives the detector and threshold in full"; "[Chapter 1](01-radar-equation.md#141-the-fourth-power-law-of-range)'s 165.89 km"
Problem: link text "Chapter N" but the target is a numbered section; in the PDF the reference becomes a page reference into the middle of the chapter, and the wording does not match the target. Every other chapter writes "§N.k" for a section target and "Chapter N" for the chapter file.
Fix: either drop the anchor (link to the chapter file) or name the section: e.g. "[§4.3](04-noise-detection.md#43-the-neymanpearson-threshold)", "[§1.4.1](01-radar-equation.md#141-…)'s 165.89 km", "the matched filter of [§5.1](05-matched-filter.md#51-the-optimum-linear-filter)".
Verified: grep of the chapter (11 such links).

## 04-noise-detection.md

(Checked: Nyquist line argument, kT₀, Planck factor and 121.3 GHz, noise floors, 4kTRB, T_e table, cold-sky 3.83 dB, Friis by hand (2.185 / 9.591 / 3.185 dB), attenuator F = L, Ex 4.9 G = 28.65 dB (brentq), Rayleigh moments and median/mean 0.9394 (python-audio quotes it), Rice/ncx2 moments, Λ(r) values, Ex 4.18, thresholds 5.2565σ/3.717σ/6.438σ, Albersheim by hand (13.115 dB; row 1e-4 differs by 0.0748 dB, so "within 0.075 dB" holds), Example 4.23 rates, dwell 17 ms, Dirichlet loss −3.89 dB at half a bin = 2.50 m/s, gamma threshold 32.7103, R_max 166.0/295.3/261.9 km, wrong-noise P_fa table, Ex 4.32 0.737. Intro numbers 2.185/9.591, 13.18, 7.92, 5.27, 3.18, 2.55 dB, 5.257σ, 17.1 confirmed. σ² convention stated clearly in §4.2.1. Sister refs: quantum mechanics §1.1.1, §1.1.2, Example 1.2; python-audio Ch 9 median gate; computational-physics §1.1.1, §10.4.1 — all verified.)

### A-15  [cross-reference] [severity: error] [confidence: high]
File: 04-noise-detection.md
- line ~159 (Exercise 4.1 answer): "the first row of Example 4.2. Chapter 1's dB budget" → "[Chapter 1](01-radar-equation.md)'s dB budget"
- line ~521: "Chapters 5 and 9, like many texts, write `σ²` for the *total* power" → "[Chapter 5](05-matched-filter.md) and [Chapter 9](09-cfar-clutter.md), like many texts, …"
Problem: unlinked references to this book.
Verified: grep.

### A-16  [language] [severity: imprecise] [confidence: high]
File: 04-noise-detection.md, §4.4.2 "Linear and Square-Law Detectors" (line ~1478)
Text: "which the program computes by FFT on a fine grid (a direct numerical method, as in THEORY.md's worked example)."
Problem: the book replaces THEORY.md (the PDF does not print it) and elsewhere calls it "the course's theory companion"; a reader of the book cannot follow "THEORY.md's worked example". (Ch 12 line ~9 also names THEORY.md.)
Fix: "(a direct numerical method, the one the course's theory companion uses in its worked example)" or simply drop the parenthesis.
Verified: grep "THEORY" in book/*.md: Ch 4 line 1479 and Ch 12 line 9 only.

### A-17  [language] [severity: typo] [confidence: high]
File: 04-noise-detection.md
- line ~662: "[Chapter 9] builds on this idea with ordered-statistic CFAR" → "order-statistic CFAR" (the term used in the Intro, Ch 9 and the literature).

## 05-matched-filter.md

(Checked: noise-through-filter power, Cauchy–Schwarz proof, North bound and the real/complex factor 2 (σ_r² = (N₀/2)/Δt), Example 5.5 predictions, boxcar and Gaussian efficiencies (incl. Ex 5.11 roots 2.024/0.494), RC efficiency 2(1 − e^{−x})²/x, its optimum 2xe^{−x} = 1 − e^{−x} (x = 1.2564, 0.891 dB), asymptotes, brick-wall Si formula, y″(0) = 2B sinc′(Bτ/2) and the Bτ < 2.86 bound (course-errors item correctly carried), stationarity 2 sin(πb/2) = Si(πb/2), mean straddle closed form and its small-a series, Ex 5.17 0.2175τ, sinc straddle −3.92/−0.91/−0.224 dB, Dirichlet scalloping 0.6367, loss-budget ranges 160.56/149.64/117.30 km and 1.510. Sister ref "the algorithms course, Chapter 10" verified (Rabin–Karp chapter has the FFT wildcard matcher). σ² convention stated clearly. Intro's 0.89 dB, 18.06 dB, 6.02 dB confirmed.)

### A-18  [consistency] [severity: imprecise] [confidence: high]
File: 05-matched-filter.md §5.1.1 (line ~23) against 00-introduction.md "Signals, phase and the Doppler sign" (line ~747), 01-radar-equation.md §1.1.2 (line ~258) and 04-noise-detection.md §4.2.1 (line ~502)
Text: Ch 5: "real RF signal = √2 · Re{ s(t) e^{+i2πf_c t} }, so that `|s(t)|²` is the RF power averaged over a carrier cycle"; Intro/Ch 1/Ch 4: "x(t) = Re{ s(t) e^{i2πf_c t} }" (no √2), with Ch 1 demodulating by `2e^{−i2πf_c t}` so that the baseband amplitude equals s.
Problem: two normalisations of the complex envelope. With the Intro/Ch 1/Ch 4 form the cycle-averaged RF power is |s|²/2, yet Ch 1 (line ~1027) says the radar equation's S is "the echo's power averaged over carrier cycles (which `|s|²` at complex baseband gives automatically)", which holds only with Ch 5's √2. SNRs are unaffected (signal and noise scale alike), but a reader comparing chapters meets the same envelope defined two ways, and the Intro's conventions section, which promises the convention, gives the one Ch 5 does not use.
Fix: state the √2 normalisation once in the Intro ("A real radar signal is `√2 Re{s(t) e^{i2πf_c t}}`, so that `|s|²` is the power averaged over a carrier cycle; the √2 does not affect any SNR") and in Ch 1 §1.1.2 / Ch 4 §4.2.1 either add the √2 or add "up to a constant factor √2 that cancels in every SNR".
Verified: read the four passages; cycle average of (Re{s e^{iωt}})² = |s|²/2.

### A-19  [cross-reference] [severity: imprecise] [confidence: medium]
File: 05-matched-filter.md lines ~3, 25, 31 (twice), 33, 51, 171, 391, 413, 652, 799
Text: e.g. "[Chapter 4](04-noise-detection.md#432-the-threshold-and-the-marcum-q-function) showed how to decide…", "[Chapter 9](09-cfar-clutter.md#921-the-sliding-window)'s CFAR detectors"
Problem: as A-14 (Ch 3): link text "Chapter N" with a section anchor as target; the wording names the chapter while the link (and the PDF page reference) points at a section.
Fix: write "§4.3.2", "§9.2.1", "§1.3.2", "§2.2", "§7.4.2", "§1.2.2", "§6.3.1", "§1.4.1" etc. as link text, or drop the anchors.
Verified: grep of the chapter.

### A-20  [language] [severity: typo] [confidence: high]
File: 05-matched-filter.md
- line ~200 (Exercise 5.3 answer): "For `N = 13`, the mean is `1/13 = 0.0769`; for `N = 1000`…" — the exercise asks about 1000 samples only; the N = 13 clause is a stray leftover. Delete it, or say "(for the 13-chip Barker code, 1/13 = 0.0769)".
- line ~233: "the number of samples it spans, 64 here" — true for three of the four pulses; the 16-sample pulse's processing gain is 16. → "the number of samples it spans (64 for the long pulses, 16 for the short one)".

## 06-pulse-compression.md

(Checked: chirp instantaneous frequency, aliasing fraction 0.198, stationary-phase spectrum and group delay −f/k, Fresnel form and √(BT/2), exact zero-Doppler cut and its null (Ex 6.7 expansion), compression gain, Ex 6.10, Hamming three-sinc W(ν), W(1)/W(0) = 0.4259, 4th sidelobe largest, L = 1 + b²/(2a²) = 1.3628 (1.3444 dB), Ex 6.12 0.3974 (−4.0 dB), Ex 6.15 range factors, NLFM rate ratio 12.5 and absolute rates (0.54B/T, /0.08), range–Doppler shift −f_D/k by completing the square (sign agrees with the Intro's χ convention), Doppler-tolerance 1/(πf_D T) for f_D T ≥ ½, Ex 6.18/6.19 numbers, ridge-tilt derivation δ = 3/(π²B²T) (30 ps / 3.0 ns, Ex 6.20 −0.4973 μs, Ex 6.21 kδ = 3 Hz), dechirp algebra, Ex 6.22/6.23 beat and bin values, RVP 0.1131 rad / 22.5π, widths 13.36/15.62 m, Ex 6.23 RVP 450.6°. Intro numbers −13.27 → −42.7 dB, 1.34 dB, 1.47, 75 m, 250 kHz, 14.99 m confirmed. Sister refs python-audio Ch 6 (glide), Ch 8 (ENBW), Ch 13 (Carson) verified.)

### A-21  [engineering] [severity: imprecise] [confidence: high]
File: 06-pulse-compression.md, Exercise 6.22 (line ~845)
Text: "covers a range window of 300 m, with the reference timed to the window's near edge. What beat bandwidth must the ADC handle? … `B_beat = … = 1.0007 MHz`."
Problem: §6.4.3 just explained (correctly) that a complex ADC of rate ≈ B_beat suffices only "with the reference timed to the window's centre", where beats span ±B_beat/2. With the reference at the near edge, as this exercise sets it, every beat is negative (0 … −1.0007 MHz, since f = −kτ); a complex ADC sampling at 1.0007 MHz covers only [−0.5, +0.5) MHz and aliases the outer half of the window. The answer gives the right bandwidth but leaves the reader to infer the wrong ADC rate (this is the course-errors Ch 6 stretch-processing item, now inside the book).
Fix: append to the answer: "With the reference at the near edge all beats are negative, from 0 to −1.0007 MHz, so a complex ADC must either sample at 2.0 MHz or have its local oscillator offset by B_beat/2 = 0.50 MHz; timing the reference to the window's centre, as in Example 6.23, halves the rate."
Verified: f = −kτ with τ ∈ [0, 2·300/c] gives f ∈ [−1.0007, 0] MHz; complex Nyquist band at rate f_s is [−f_s/2, f_s/2).

## 07-ambiguity-function.md

(Checked: definition and its match to the Intro's convention, Ex 7.1 Dopplers, Ex 7.2 half-turn symmetry, Ex 7.3 χ_L = χ(−τ, f), Cauchy–Schwarz peak and triangle ceiling, zero-delay/zero-Doppler cuts and the frequency-domain form, Ex 7.6 time reversal, volume theorem and delay marginal, Ex 7.8 ∫sinc⁴ = 2/3, Ex 7.9 strip share 3/4, simple-pulse closed form, Dirichlet excess x/sin x (next term 7x⁴/360), Woodward constants 2T/3 and 1/T, Ex 7.10/7.11/7.12 numbers, shear property, ΔR = c f_d/(2k) = vTf₀/B, ridge bias 3/(π²B²T) = 1.52 ns and the Doppler shortfall 3/(π²BT²) = 60.8 Hz (agrees with Ch 6's formula and its 30 ps / 3 Hz case — known item OK), Barker parity rule, merit factors, search count 262142, Ex 7.17/7.18 algebra, v = λ/(4T) values, pulse-train Dirichlet formula, 1/N strip share, Ex 7.20 blind speed and 5.353 m/s, strip shares 0.0615/0.1479, random-code pedestal (N − m)/N² and "twelve times", Ex 7.24 TB ≥ 2500, Gaussian ambiguity, ellipse area 2 ln 2, chirp narrowing 12.606, Δf = 1/(4πσ), Example 7.25 shifts. Intro's −22.28 dB and "within 3 dB at half a cycle" confirmed. QM §3.4.3 does contain Gabor's limit.)

### A-22  [consistency] [severity: imprecise] [confidence: medium]
File: 07-ambiguity-function.md, §7.1.1 "Reading the Surface" (line ~118)
Text: "`|χ(τ, f)|²/E²` is also the fraction of the peak SNR `2E/N₀` of [§5.1.2] that survives the mismatch"
Problem: Ch 5 (§5.1.2, table and Example 5.5) establishes that the book uses the complex-baseband convention, peak SNR `E/σ² = E/N₀`, and the Intro says the book "never mixes the two" conventions; here, at complex baseband (χ is computed from complex envelopes), the real-signal 2E/N₀ is quoted. The fraction is convention-free, so no number is wrong, but the wrong bound is named.
Fix: "the fraction of the matched filter's peak SNR (`E/N₀` at complex baseband, [§5.1.2](05-matched-filter.md#512-the-cauchyschwarz-bound)) that survives the mismatch".
Verified: Ch 5 lines ~167–192.

### A-23  [consistency] [severity: typo] [confidence: high]
File: 07-ambiguity-function.md, Example 7.25 lead-in (line ~1398)
Text: "The SAR's Doppler is the edge of its beam, `±v/L = ±1.5 kHz` for a 5 m antenna"
Problem: the book's notation table (Intro) and Ch 12 use `D` for the antenna length and `L` for the synthetic aperture length; here `L` is the 5 m antenna. (The value v/D = 7500/5 = 1.5 kHz is right: half the Doppler bandwidth 2v/D.)
Fix: "`±v/D = ±1.5 kHz` for a 5 m antenna (`D`)".
Verified: Intro notation table "`L`, `D` | loss factor (1) and synthetic aperture length (12); antenna size (2, 12)".

### A-24  [cross-reference] [severity: typo] [confidence: medium]
File: 07-ambiguity-function.md, lines ~39 and ~1222
Text: "[Sections 7.2](#72-…) and [7.3](#73-…)"
Problem: the book refers to its sub chapters with the sign §, by its own convention (Intro, "References"); "Sections 7.2 and 7.3" is the only such wording.
Fix: "[§7.2](#72-…) and [§7.3](#73-…)".
Verified: grep "Sections [0-9]" over book/*.md: also Ch 12 line 9 ("Sections 12.1.1, 12.2.1 and 12.3.2", unlinked — see Ch 12).

