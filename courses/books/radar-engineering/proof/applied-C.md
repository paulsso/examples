# Applied fixes, proofreader C (files 09–12, ch09–ch12.py)

## Chapter 9
- A-26 = B-10 = C-8 → 09-cfar-clutter.md l.779 → canceller figures for this 3 GHz radar: "(at this radar's 3 GHz, a 0.15 m/s spread is `σ_f = 3.0` Hz, for which the two- and three-pulse cancellers give about 37.5 and 72 dB, Exercise 8.11)" (A's fix). ch09.py prints and CHECKs σ_f = 3.0 Hz, I₂ = 37.5 dB, I₃ ≈ 72 dB via `mti_improvement_factor`.
- A-27 → l.755 → "Long-range surveillance radars therefore use S or L band; weather radars, which must see rain yet cross storms with little attenuation, use S band or C band."
- C-9 → l.685 → "a 16-cell median is noisier than a 16-cell mean (relative spread 0.36 against 0.25)". ch09.py prints and CHECKs 0.36 (Rényi sums) and > 0.25.
- B-30 (ch09:217) → ch09.py → fixed-threshold count's tolerance now 3√(p(1−p)/n) with the expected p (was the p = 0.5 standard error).
- C-13: no text edit (site/ssg/book.py fix, per decisions).

## Chapter 10
- A-30 → 10-phased-arrays.md l.7 → "Sub chapter [10.k](…)" ×4 → "[§10.k](…)".
- B-7 → l.163, l.176 → `u = λ/d = 2`, `u = 0.9375`, "At `u = 2`" → `sin θ − sin θ₀ = …` (u keeps its §2.2.1 meaning `(D/λ) sin θ`).
- A-28 = B-8 = C-11 → l.499 "[Chapter 1](01-radar-equation.md)'s 40 dBi gain"; l.613 "compare with [§6.3.2](06-pulse-compression.md#632-the-price-of-a-taper)". Line 9's "the Chapter 10 functions of `radar.py`" left as is (A and B: names a module section).
- B-5 → l.868 → "In the first sidelobe, at 10°, and on the main lobe's skirt, at 5°, the loss stays under 1 dB."
- A-29 = B-6 = C-10 → l.943 → "halving that takes about `3N` (`K ≈ 50`), `4N` leaves 1.14 dB and `10N` still 0.42 dB." ch10.py: after Example 10.29, root-finds K = 50.2 for a 1.505 dB mean loss and prints/CHECKs it and the 1.14 dB at 4N.
- Word count: added prose pushed the checker to 12528; trimmed the forward-pointer sentence after Example 10.3 ("§10.2.3 counts how many such elements fill the 7.947 m² aperture…", repeated in Example 10.16) and "confirmed by a central difference," after Example 10.21. Now 12485.
- B-9: no change; decisions.md keeps the short book form, and Ch 10's entries already use it. Taylor 1955 is word-for-word identical in Ch 2, 6, 10.
- C-12, C-14: no text edit (site fix).

## Chapter 11
- B-3 → 11-tracking.md l.140 → "must allow 625 times the position variance per look (25 times the standard deviation)." ch11.py prints and CHECKs the 625× and 25× ratios after Example 11.3.
- B-4 = C-17 → l.845 → "Examples 11.20 and 11.21 showed a manoeuvre driving the innovations out of it." (B's wording).
- B-28 / C-16 (decided form) → Further reading l.1014–1021 → Kalman 1960, Benedict & Bordner 1962, Kalata 1984, Bar-Shalom & Tse 1975, Blom & Bar-Shalom 1988, Reid 1979, Kuhn 1955 converted to `Initials Surname, *Title*, Journal, Year.` (quotes, volume and pages removed).
- B-30 (ch11:730–731) → ch11.py → Exercise 11.16's small-Λ checks now relative (1 % of the expected value); added CHECKs of the quoted α = 0.01404 and β = 9.93e-5. (Both still pass: deviations from √(2Λ) and Λ are 0.70 %.)
- C-15: no text edit (site fix, per decisions).

## Chapter 12
- A-31 = B-1 = C-18 → 12-fmcw-sar.md, throughout → all 36 bare references linked: "Chapter N" → `[Chapter N](0N-….md)` (1, 2, 5, 6, 8); "Section/Sub chapter 12.x(.y)" and "Sections 12.1.1, 12.2.1 and 12.3.2" → `[§12.x.y](#anchor)` (§12.1.1, §12.1.3, §12.2, §12.2.1, §12.2.2, §12.3, §12.3.2, §12.3.3, §12.4, §12.4.2). python-audio mentions (l.27, 126, 172) left plain. links.py now finds no bare reference in Ch 12; site build resolves every anchor.
- C-20 (= A-16, Ch 12 part) → l.9 → "call `rates`; the worked example's 12.3 m target, which approaches at 4.5 m/s, has `ṙ = −4.5 m/s` (Example 12.11)." (no THEORY.md reference).
- A-32 / C-19 (FMCW span, Ch 12 half) → l.317 → "With the 77 GHz start wavelength, which the course's first version of this axis used, the span is ±16.2 m/s; the chirp-to-chirp phase actually follows the 79 GHz sweep centre ([§12.2.2](…)), so the true span is ±15.81 m/s (±57 km/h). The bins are a quarter of a metre per second." Phrased to stay true after the module fix. ch12.py prints and CHECKs ±15.81 m/s and ±57 km/h after Example 12.10.
- B-2 → l.950 → "…would restore the image peak and, with the course's azimuth filter over the whole PRF band, its SNR (a processor that keeps only the Doppler band `2v/D` halves the noise for the 4 m antenna and ends 3 dB better); only the resolution would suffer." (B's fix, kept true for the course code as A's review notes). ch12.py prints and CHECKs the 3.01 dB band ratio after Example 12.31.
- B-28 / C-16 (decided form) → Further reading → Moreira et al. 2013 and Stove 1992 converted to `Initials Surname, *Title*, Journal, Year.`
- C-14: no text edit (site fix; "Nyquist" mentions unchanged).
- Word count: checker 12648 (was 12422); without link URLs the prose is 12366 (was 12308), inside the target. The overage is link-URL text, which decisions.md allows.

## Verification
- `make -C radar-engineering book-check CH=9/10/11/12`: ok, 0 failed (ch09 172, ch10 191, ch11 209, ch12 177 checks passed).
- `python3 site/build.py --out …/proof/site-fix-C`: built 394 pages, no warnings.

## Not applied / notes
- SKIPPED: C-11's low item (Ch 10 l.9 "the Chapter 10 functions of `radar.py`"). It names a section of the module, not this book (review-A and B-8 agree it is acceptable); links.py still lists it.
- SKIPPED: C-12, C-13, C-14, C-15 — decisions.md assigns them to the site/ssg/book.py fix; no text edits.
- B-9: no edit needed; Ch 10 already uses the decided short form.
- No clause of decisions.md that touches 09–12 was found to be wrong.
