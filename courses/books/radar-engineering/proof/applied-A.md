# Applied fixes, proofreader A (files 00-introduction.md, 01–04, ch01–ch04.py)

Verification: `make -C radar-engineering book-check CH=1..4` gives ok, 0 failed, for every chapter (word counts: Ch 1 12,496; Ch 2 12,532; Ch 3 12,493; Ch 4 12,631. The rises in Ch 2 and Ch 4 are link-URL text from the new references; the prose did not grow). `python3 site/build.py --out …/proof/site-fix-A` built 394 pages with no warnings. A slug check over every `#anchor` link in 00–04 found 0 broken. Nothing is committed.

## 00-introduction.md
- A-1 = B-23 = C-21 → l.466: "its [Chapter 7](07-ambiguity-function.md)" → "its Chapter 7" (plain text, a python-audio chapter).
- A-3 = C-28 → l.71: "and its dish, 3.181 m across" → "and a uniformly lit dish for it, 3.181 m across".
- A-33 → l.81–83: "it resolves 0.886 m … resolves 5 m" → "resolves `D/2` = 1 m (a −3 dB width of 0.886 m) … resolves `D/2` = 5 m".
- A-8 (C's AMEND) → l.221 and l.340: "10.103 km" → "about 10.1 km" (Intro only).
- B-25 → l.256: "maximizes the output SNR at `2E/N₀` (North 1963)" → "at `E/N₀` (North's `2E/N₀` in the real-signal convention; North 1963)".
- A-32 = B-24 = C-22 → l.322: "±16.223 m/s" → "±15.81 m/s". (The one-time remark about the module's ±16.22 m/s axis belongs to Ch 12, which C edits.)
- A-4 = C-23 → l.326–327: "4.3 range cells" → "4.3 range samples (5.39 m)".
- B-27 → l.408: dependency row "| 10 Phased arrays | 2, (6) | (none) |" → "| 2, (4), (5), (6) | (11), (12) |".
- A-18 = B-18 = C-35 (√2 convention) → l.748–750: "`Re{s(t) e^{i2πf_c t}}`" → "`√2 Re{s(t) e^{i2πf_c t}}`, so that `|s|²` is the power averaged over a carrier cycle (the `√2` changes no SNR)".
- C-25 → l.818: notation row `v` → "target radial velocity (8, 11); platform speed (12, SAR); the FMCW range rate is `ṙ` (12)".
- B-26 = C-24 → l.857: "quantum mechanics book, §3.3." → "§3.4.3."
- B-28 (repeated works identical) → l.868–869: Richards, Scheer and Holm "SciTech Publishing" → "SciTech", to match Ch 2–10.
- Bare references: none left. The remaining "§1.1 … §10.4", "§3.4.3" and "its Chapter 6/8/9" are sister-book citations, which stay plain text.
- C-12, C-13 (autocite of "Sherman–Morrison" and "Finn and Johnson" in the Intro): no text edit, per decisions (site fix).

## 01-radar-equation.md
- A-18 = C-35 → l.258–261: `x(t) = √2 Re{ s(t) e^{i2πf_c t} }`, plus "where the `√2` makes `|s|²` the power averaged over a carrier cycle"; the demodulator is now `√2 e^{−i2πf_c t}`. l.267: `x(t − τ) = √2 Re{…}`.
- A-18 (Example 1.5) → l.284–285: the echo is now `√2 cos(2πf_c(t − 2R/c))`, multiplied by `√2 e^{−i2πf_c t}`. The product is the `2 cos(…) exp(−i2πf_c t)` that ch01.py averages and its printed label names, so the program and its output are unchanged.
- C-27: no separate edit. With the √2, l.~1027's "`|s|²` … gives automatically" is now true.
- A-7 → l.625–626: "the triangles now have equal slopes of opposite sign" → "the falling triangle and the negated rising one now have the same slope, −1".
- C-36 (second item) → l.1045: "go in in dB" → "are passed in dB".
- A-6 → l.1372–1373: "A factor of ten in any parameter changes the range" → "… any parameter that enters the equation once changes the range …".
- A-5 = C-26 → l.1514–1517: dropped "which has no closed form"; the text now reads "which the module's `max_detection_range_attenuated` solves by root finding (for constant attenuation [Chapter 2](02-antennas-propagation.md#243-atmospheric-attenuation) also gives a closed form)".
- B-28 → l.1564: Richards, Scheer and Holm "SciTech Publishing" → "SciTech".
- Word-budget trims to offset the additions: l.~1162 dropped "(the notebook draws the column as a waterfall)"; l.~1283 dropped "the notebook plots the line with the 13.2 dB requirement crossing it". Total: 12,482 → 12,496 words.
- A-9: not applied (rejected in decisions).
- B-30 → ch01.py l.396: the `dbm_to_watts(-82.98)` check had tolerance 1e-3 against a 5.035e-12 value, an absolute tolerance that could not fail. It is now `1e-4 * 5.0350e-12` and passes (relative difference 2e-6).

## 02-antennas-propagation.md
- A-10 = B-22 = C-29 (13 bare references linked):
  - l.39 "returns in [Chapter 6](06-pulse-compression.md#632-the-price-of-a-taper)"
  - l.278 "[§2.1.1](#211-directivity-and-gain)"
  - l.291 "derived in [§2.2.2](#222-the-circular-aperture)"
  - l.321 "also in [§2.3.2](#232-what-a-taper-costs)"
  - l.344 "comes in [§2.2.2](…)"
  - l.378 "move [Chapter 1](01-radar-equation.md)'s radar" (the reference was split across two lines)
  - l.653 and l.709 "[§2.3.1](#231-tapered-illuminations)"
  - l.888 "The Hankel transform of [§2.2.2](…)"
  - l.991 "(Chapter 6)" → link
  - l.1000 "Chapter 6's" → link
  - l.1055 "[§2.1.2](#212-effective-aperture-and-reciprocity)"
  - l.1423 "of [Chapter 1](01-radar-equation.md#132-noise-and-the-signal-to-noise-ratio)" (also split across a line)
- A-11 → l.1344–1345: "falls twice as fast as the radar equation predicts" → "falls ever faster than the radar equation predicts, approaching twice as fast".
- B-30 → ch02.py l.166: the midpoint-error check now uses a relative tolerance, `0.01 * pred / 2000**2` (it was an absolute 0.01 against 5.9e-7). It passes.

## 03-radar-cross-section.md
- A-12 = B-20 = C-30 → after the Mie-coefficient display (l.326–329), added: "Here `a_n` belongs to the magnetic (TE) multipoles and `b_n` to the electric (TM) ones, the labelling of the course module; Bohren and Huffman (1983) use the opposite labels. The backscatter sum and the total cross section are unchanged by the swap."
- A-13 = B-21 (first item) = C-31 → l.508–509: "(about 0.93 for water …)" now follows `|K|²`, then "with `K = (ε − 1)/(ε + 2)`".
- B-21 (second item) → l.1164 and l.1166: the steady-phasor power `P_d` → `P_s`, including `a = P_s/P_r`, to avoid the clash with P_d, the probability of detection.
- B-28 → Further reading l.1519 and l.1521: Swerling and Marcum titles changed from Title Case to sentence case, word for word as in Ch 4.
- A-14: not applied (rejected).

## 04-noise-detection.md
- A-18 = C-35 → l.502: `x(t) = √2 Re{ z(t) e^{i2πf_c t} } = √2 [I cos − Q sin]`; l.505: the mixers are `√2 cos(2πf_c t)` and `−√2 sin(2πf_c t)`.
- A-15 = B-19 = C-32 → l.159: "Chapter 1's dB budget" → "[Chapter 1](01-radar-equation.md)'s". l.521: "Chapters 5 and 9" → "[Chapter 5](05-matched-filter.md#511-signal-noise-and-a-linear-filter) and [Chapter 9](09-cfar-clutter.md)".
- A-17 = C-34 → l.662: "ordered-statistic CFAR" → "order-statistic CFAR".
- A-16 = C-33 → l.1478: "(a direct numerical method, as in THEORY.md's worked example)" → ", a direct numerical method." (6 fewer words, which also offsets the added link text.)
- Further reading: Johnson, Nyquist, Friis, Marcum and Swerling are now word-for-word identical with Ch 1 and Ch 3 (no change needed here).

## Not applied in my files (by decision)
- C-12, C-13, C-14, C-15: the coordinator is fixing these in `site/ssg/book.py`; no text edits.
- A-9, A-14, A-19, A-34: rejected or withdrawn.
- No clause of decisions.md that concerns my files turned out to be wrong.
