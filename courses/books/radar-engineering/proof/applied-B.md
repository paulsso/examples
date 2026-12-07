# Applied by B (chapters 05–08 and ch05–ch08.py)

## 05-matched-filter.md / ch05.py
- A-20a → 05 line ~200 (Exercise 5.3 answer): deleted the stray "For `N = 13`, the mean is `1/13 = 0.0769`;" clause; the sentence now begins "For `N = 1000` a random filter loses…". (ch05.py still prints the N = 13 value in an unquoted exercise line; harmless.)
- A-20b → 05 line ~233: "the number of samples it spans, 64 here" → "…, 64 for the long pulses and 16 for the short one".
- C-36a → 05 line ~190 (table): "envelope power, `|y|²`" → "envelope power, `y y*`" (no `|` inside backticks in a table cell).
- B-28/C-16 (format) → 05 Further reading: North 1963 and Turin 1960 converted to `Initials Surname, *Title*, Journal, Year.` (volume/pages dropped). The other Ch 5 entries were already in this form; Richards, Scheer and Holm reads "SciTech, 2010" as in Ch 2, 3, 6–10 (the Intro and Ch 1 say "SciTech Publishing"; that is A's file to align).
- Carrier convention (A-18 = B-18 = C-35): Ch 5 unchanged, as decided.

## 06-pulse-compression.md / ch06.py
- B-16 → 06 line ~35 (Example 6.1 lead-in): "the 13.2 dB that [§4.3.3] found necessary" → "the 13.2 dB (13.18 dB exactly, [§4.3.3]) needed". ch06.py: new CHECK that required_snr_db(0.9, 1e-6) = 13.18 dB.
- C-2 → 06 line ~66: "`0.5858 BT/0.8859`" → "`0.5858 BT/0.8857`". ch06.py: new CHECK that the width ratio equals 0.5858·BT/0.8857 (relative 2e-4).
- C-1 = B-15 → 06 line ~127: "half a sample inside the pulse" → "one sample interval (25 ns) inside the pulse ends ±T/2"; line ~160 (Ex 6.4 answer): "half a sample inside the band edge, a factor `1 − 1/N`" → "one sample inside the pulse end, a factor `1 − 2/N`". ch06.py: corrected the CHECK message "(1 - 1/N)" → "(1 - 2/N)" (its value 0.249875 was already the 1 − 2/N one) and added two CHECKs (phase step = 0.25(1 − 2/N) π; last midpoint = T/2 − 1/f_s).
- A-21 (with B's AMEND) → 06 line ~849 (Ex 6.22 answer): added "With the reference at the near edge every beat is negative (0 to −1.0007 MHz), so a complex ADC at about 1 MHz needs an anti-aliasing filter centred on −0.5 MHz or a 0.5 MHz oscillator offset; behind a symmetric low-pass it must sample at 2 MHz." ch06.py: prints these values and CHECKs f < 0, B_beat/2 = 0.5 MHz, 2B_beat = 2.0 MHz.
- C-4 → 06 line ~865 (Ex 6.24 answer): "the dechirped beat `−kτ`, a tone whose…" → "the dechirped beat, a tone at `−kτ` in this chapter's order `rx·tx*` (at `+kτ` in the `tx·rx*` order of [§12.1.1](12-fmcw-sar.md#1211-the-dechirped-signal)), whose…".
- A-2 (+ B-28) → 06 Further reading: Cumming and Wong now has the full title "…Radar Data: Algorithms and Implementation" (as in the Intro and Ch 12). Taylor 1955 already identical in Ch 2, 6, 10.
- Carrier convention → 06 line ~92: "`Re{s(t) e^{i2πf_c t}}`" → "`√2 Re{s(t) e^{i2πf_c t}}`".
- B-30 (ch06.py:468) → the ridge-height check `CHECK_CLOSE(h_c, 20 log10(1 − f_D/B), 3e-3)` (absolute, values −0.004…−1.9 dB) is now relative: `CHECK_CLOSE(h_c / ref, 1.0, 1e-9)`. Measured agreement is ~1e-15, so it passes.
- Word count: the additions pushed Ch 6 to 12,523; trimmed the "two buckets" sentence (§6.2.2) to one shorter sentence and dropped the tail "; the matched filter undoes each sample's phase before adding, which is what makes the sum coherent" (§6.2.2). Now 12,481.

## 07-ambiguity-function.md / ch07.py
- A-24 → 07 lines ~38–39 and ~1222: "[Sections 7.2](…) and [7.3](…)" → "[§7.2](…) and [§7.3](…)" (both places).
- Carrier convention → 07 line ~49: "`Re{s(t) e^{i2πf₀t}}`" → "`√2 Re{s(t) e^{i2πf₀t}}`".
- A-22 = B-17 → 07 line ~118: "the fraction of the peak SNR `2E/N₀` of [§5.1.2](…) that survives" → "the fraction of the matched filter's peak SNR (`E/N₀` at complex baseband, [§5.1.2](…)) that survives".
- C-5 (over B-14) → 07 line ~600: "about `8×10⁻⁵`: the `9.6×10⁻⁵T` of Example 7.8." → "about `8×10⁻⁵`. Example 7.8's `9.6×10⁻⁵T` has the same origin, in the row `τ = T/2`, whose wider sinc puts `f = 3/T` on a sidelobe." (C's wording, shortened.) ch07.py: new CHECKs that the largest Example 7.8 difference sits at |τ| = T/2, |f| = 3/T and equals ½|sinc(1.5)|(x/sin x − 1), x = 3π/128, within 2 %.
- C-6a → 07 Exercise 7.20 (line ~1057): "wants 130 μs of pulse energy from a Barker" → "wants a 130 μs pulse from a Barker".
- C-6b → 07 after Example 7.25 (line ~1410): "by a third of a cell" → "by 30 % of a cell".
- B-13 (over A-23) → 07 Example 7.25 lead-in (line ~1398): "`±v/L = ±1.5 kHz` for a 5 m antenna … ([§12.3.1](…#1231-real-and-synthetic-apertures))" → "`±v/D = ±1.5 kHz` for a `D = 5 m` antenna … ([§12.3.2](12-fmcw-sar.md#1232-azimuth-compression))".
- B-30 (ch07.py:685, now line 692) → `CHECK_CLOSE(w6, wpred, 2e-3, …)` (absolute, values 4.7e-6 s and 3.7e-7 s) → `CHECK_CLOSE(w6 / wpred, 1.0, 2e-3, …)`. Passes.
- Word count (Ch 7 at the limit): trimmed the redundant "The program finds `|χ(T_r, 28.57 kHz)| < 10⁻¹²E`." from Exercise 7.23's answer (Example 7.19 already prints it) and shortened the C-5 sentence. Ch 7: 12,428 → 12,438; the +10 are link text (§ signs, the §12.3.2 anchor).

## 08-doppler-processing.md / ch08.py
- B-11 = B-30 → ch08.py Example 8.2: `exact = F0 * (C + v) / (C - v) - F0` (cancels ~16 digits) → `exact = F0 * 2 * v / (C - v)`, the same quantity without cancellation; the CHECK `CHECK_CLOSE(rel, beta/(1 - beta), 1e-6)` (absolute, vacuous for 1e-7) → `CHECK_CLOSE(rel / (beta/(1 - beta)), 1.0, 1e-6)`. The program now prints 1.0007e-07 for 30 m/s (300 and 7500 m/s rows unchanged); re-pasted that row in 08 line ~165.
- A-25 = B-12 = C-7 → 08 lines ~238, 342, 417, 439, 533, 947, 983, 1188, 1244, 1250: the ten bare §8.x references are now links ([§8.1.2](#812-fast-time-and-slow-time), [§8.1.3](#813-slow-time-aliasing-and-blind-speeds), [§8.2](#82-mti-cancellers), [§8.3.1](#831-the-doppler-filter-bank), [§8.3.2](#832-tapers-leakage-and-the-clutter-ridge), [§8.3.3](#833-reading-a-rangedoppler-map), [§8.4](#84-resolving-ambiguities-with-staggered-prfs)). Remaining plain mentions in 05–08 are sister-course/book citations only (B-work/barerefs.py).
- Word count: 12,479 → 12,538, all from the ten link URLs (no prose added), which decisions.md allows.

## Not applied / notes
- C-14 (Nyquist autocite) in Ch 5, 8: no text edit, as decided (fixed in site/ssg/book.py).
- C's unnumbered note on Ch 5 line ~391 ("the quantum mechanics book's uncertainty principle" without a section): not a numbered finding; left unchanged.
- "Make repeated works identical": in my files Richards, Scheer and Holm already read "SciTech, 2010" (as in Ch 2, 3, 9, 10); the Intro and Ch 1 read "SciTech Publishing" (A's files). Taylor 1955 is identical in Ch 2, 6, 10. Marcum and Swerling 1960 are only in Ch 3 and 4 (A's files).

## Verification
- `make -C radar-engineering book-check CH=5/6/7/8`: all ok, 0 failed (words 12,400 / 12,481 / 12,438 / 12,538; Ch 8's excess is link URLs only).
- All links in 05–08 resolve and their § numbers match their targets (B-work/links.py).
- `python3 site/build.py --out …/proof/site-fix-B`: built 394 pages, no errors.
- New and tightened CHECKs (ch06: ridge height relative, 13.18 dB, 661.4 ratio, 1 − 2/N, Ex 6.22 values; ch07: width relative, Example 7.8 maximum location and size; ch08: β/(1 − β) relative) all pass; none of the tightened checks revealed a wrong number.
- Nothing committed.
