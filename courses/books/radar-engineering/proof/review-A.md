# Cross-review by proofreader A (radar-engineering)

Scope: B.md (B-1 … B-30) and C.md (C-1 … C-36, C-3 withdrawn) read in full; the items I was not already sure of were re-checked (scripts and arithmetic in A-work/). No repository file was edited.

Counts: CONFIRM 61 (28 of B, 33 of C incl. C-36 first item and the unnumbered Ch 5 note), AMEND 5 (B-28, C-14, C-16, C-27, C-36 second item), REJECT 0. Own: A-14, A-19, A-34 withdrawn. (C-3 withdrawn by C; B-29 is a tally.)

## Carrier convention: decision (A-18 = B-18 = C-35, with C-27)

Adopt **one convention: `x(t) = √2 · Re{s(t) e^{+i2πf_c t}}`**, so that `|s|²` is the power averaged over a carrier cycle. This is what `rect_pulse`'s docstring and Ch 5 use, what the Intro's code conventions assume ("`|s|²` is power in watts at a 1 Ω reference"), and what Ch 1 line ~1027 already claims ("which `|s|²` at complex baseband gives automatically"). With it, the receiver demodulates by multiplying by `√2 e^{−i2πf_c t}` (or by `√2 cos`, `−√2 sin`) and low-pass filtering, which returns `s` exactly.

Chapters that change (prose only; no program or printed output changes):
- **Intro**, "Signals, phase and the Doppler sign" (line ~747): "is `√2 Re{s(t) e^{i2πf_c t}}`, so that `|s|²` is the power averaged over a carrier cycle; the √2 changes no SNR".
- **Ch 1** §1.1.2: line ~258 `x(t) = √2 Re{ s(t) e^{i2πf_c t} }`; line ~261 "multiplies the incoming signal by `√2 e^{−i2πf_c t}`"; line ~267 `x(t − τ) = √2 Re{…}`. In Example 1.5's lead-in, write the echo as `√2 cos(2πf_c(t − 2R/c))` (a cosine of cycle-averaged power 1) multiplied by `√2 e^{−i2πf_c t}`. Their product is exactly the `2 cos(…) exp(−i2πf_c t)` that the program averages, so the printed output, including `|z| = 1.000000`, stays valid. Once the √2 is adopted, the parenthesis at line ~1027 becomes true, so C-27 needs no separate edit.
- **Ch 4** §4.2.1, line ~502: `x(t) = √2 Re{ z(t) e^{i2πf_c t} } = √2 [I cos(2πf_c t) − Q sin(2πf_c t)]`, recovered by mixing with `√2 cos` and `−√2 sin`.
- **Ch 6** line ~92 and **Ch 7** line ~50: "`√2 Re{s(t) e^{i2πf_c t}}`".
- Ch 5: no change. Ch 8 line ~64–71 ("up to an amplitude") may stay.
Not chosen: keeping plain `Re{…}` would contradict the module docstring, Ch 5 and the Intro's statement about `|s|²`.

## Verdicts on B

- **B-1:** CONFIRM (= A-31, = C-18). I recounted the same lines in Ch 12.
- **B-2:** CONFIRM, as an optional fix (low). The course's azimuth filter is a pure phase over the whole PRF band, so the image noise does not depend on D and the text holds for the course code; B's added clause is correct in general.
- **B-3:** CONFIRM. I missed this. Q₁₁ is a variance (0.25 against 156.25 m²), so the standard deviation grows only 25 times.
- **B-4:** CONFIRM (= C-17). Use B's fix: "Examples 11.20 and 11.21 showed a manoeuvre driving the innovations out of it." Example 11.21 is the one that shows gate exits.
- **B-5:** CONFIRM. I missed this. The nulls are at sin θ = 1/8 (7.18°) and 2/8 (14.48°), so 5° lies on the main lobe's skirt (−8.57 dB uniform response) and only 10° is in a sidelobe.
- **B-6:** CONFIRM (= A-29, = C-10). Solving (K − 14)/(K + 1) = 10^{−0.1505} gives K = 50.2.
- **B-7:** CONFIRM. I missed this. Lines ~157–176 define `u = (D/λ) sin θ`, then use `u` for `sin θ − sin θ₀`.
- **B-8:** CONFIRM (= A-28, = C-11).
- **B-9:** CONFIRM (with B-28). See C-16 for the choice of form. I believe Carlson's volume and pages are 24, 397–401 (1988).
- **B-10:** CONFIRM (= A-26, = C-8). Apply one fix; B's wording is fine.
- **B-11:** CONFIRM. I missed this. Re-run of the program's arithmetic: (exact − first)/first = 1.000098e-07, against β/(1 − β) = 1.000692e-07. The check uses tol 1e-6 with an absolute scale (book_check.py: the tolerance is absolute when |want| ≤ 1), so it cannot fail. B's fix (`F0*2*v/(C − v)`, with a relative tolerance) is right; the printed row becomes 1.0007e-07, so the quoted output in the chapter must be updated too.
- **B-12:** CONFIRM (= A-25, = C-7).
- **B-13:** CONFIRM (= A-23). B's fix is better than mine because it also moves the link to §12.3.2, where B_d = 2v/D is derived. Apply B-13 and drop A-23's separate fix.
- **B-14:** CONFIRM (= C-5). Apply C-5's wording, which locates the maximum (τ = T/2, f = 3/T).
- **B-15:** CONFIRM (= C-1). I missed this. The samples sit at ±49.9875 μs and the outermost midpoints at ±49.975 μs, one sample interval (25 ns) inside T/2, so the factor is 0.9995 = 1 − 2/N.
- **B-16:** CONFIRM (low). §4.3.3 finds 13.183 dB; 13.2 dB is Chapter 1's rounding.
- **B-17:** CONFIRM (= A-22).
- **B-18:** CONFIRM (= A-18, = C-35). Resolved by the single √2 convention above, not by B's alternative note in Ch 5.
- **B-19:** CONFIRM (= A-15, = C-32). The ordered-statistic slip in B's Ch 4 language list is = A-17 = C-34.
- **B-20:** CONFIRM (= A-12, = C-30). Fixes are equivalent; apply one.
- **B-21:** first item CONFIRM (= A-13, = C-31). Second item CONFIRM, which I missed: "a steady phasor of power `P_d`" clashes with P_d, the detection probability in the same sub chapter.
- **B-22:** CONFIRM (= A-10, = C-29).
- **B-23:** CONFIRM (= A-1, = C-21).
- **B-24:** CONFIRM (= A-32, = C-22).
- **B-25:** CONFIRM. I noticed this sentence and wrongly let it pass. 18.06 dB = 10 log₁₀ 64 is E/σ² = E/N₀; with 2E/N₀ the four pulses would reach 21.07 dB.
- **B-26:** CONFIRM (= C-24). The QM book's §3.4.3 contains "Gabor's Limit", which is what Ch 7 cites.
- **B-27:** CONFIRM (low, optional). Ch 11 links §10.3.2 and Ch 12's Exercise 12.21 links Chapter 10, so the "(none)" in the Used by column understates.
- **B-28:** AMEND. Consistency is right, and the Cumming & Wong subtitle is = A-2. For the form, adopt THEORY.md's article form for journal papers (`"Title", *Journal* vol, pages (year)`) and keep the `*Title*` form for books (the form BOOKS.md's "same form as THEORY.md" points to). That is the opposite direction from C-16. "SciTech" against "SciTech Publishing" is cosmetic: both entries share the key (Richards|2010|same italic title), so they do not duplicate.
- **B-30:** CONFIRM. I spot-checked ch08.py:76 and book_check.CHECK_CLOSE (absolute tolerance when |want| ≤ 1). The printed values these checks guard are right except Example 8.2's 30 m/s row (B-11).

## Verdicts on C

- **C-1:** CONFIRM (= B-15).
- **C-2:** CONFIRM, optional typo. "661" is correct with either constant (661.2 or 661.4); using 0.8857 ties it to the printed ratio.
- **C-4:** CONFIRM. I missed this. Ch 12 §12.1.1 says the FMCW radar forms tx·rx* (beat +kτ) and that rx·tx* (beat −kτ) is the stretch processor's order; the Ch 6 answer gives the FMCW beat as −kτ.
- **C-5:** CONFIRM (= B-14). Use this wording.
- **C-6:** CONFIRM. "130 μs of pulse energy" is a unit slip. The "third of a cell" item is optional (0.300 ≈ a third).
- **C-7:** CONFIRM (= A-25, = B-12).
- **C-8:** CONFIRM (= A-26, = B-10).
- **C-9:** CONFIRM. I missed this. x_(8) of 16 unit exponentials has mean H₁₆ − H₈ = 0.6628 and variance Σ_{i=0}^{7} 1/(16 − i)² = 0.05692, so sd 0.2386 and relative spread 0.360, against 0.25 for the mean. The median is noisier.
- **C-10:** CONFIRM (= A-29, = B-6).
- **C-11:** CONFIRM (= A-28, = B-8). Line 9's "Chapter 10 functions of `radar.py`" is acceptable as written.
- **C-12:** CONFIRM. I missed this. Under the site/ssg/book.py rule, "Sherman" is a unique first surname of 4 or more letters, and `\bSherman\b` matches inside "Sherman–Morrison" in Ch 10 and in the Intro. The added entry is right as I remember it: J. Sherman and W. J. Morrison, Annals of Mathematical Statistics 21, 124–127 (1950). Once it is added, "Sherman" is no longer unique.
- **C-13:** CONFIRM. I missed this. In Ch 9 and the Intro, the co-author "Johnson" triggers the bare-surname rule and cites J. B. Johnson 1928. The site-side fix is the right one.
- **C-14:** AMEND. The diagnosis is right: "Nyquist" is a unique first surname, so a "Nyquist rate/criterion" mention gets the 1928 thermal-noise paper. Do not use C's second option, adding Nyquist's 1928 telegraph paper:
  - Both entries would have year 1928, so Ch 1's "Nyquist (1928)" would cite both.
  - Ch 4's bare "H. Nyquist explained it" (year earlier in the sentence) would lose its citation once the surname is no longer unique.
  - Fix instead in site/ssg/book.py, together with C-13: do not bare-cite a surname directly followed by an ordinary noun (rate, criterion, range, frequency), a hyphenated compound (Sherman–Morrison), or a surname preceded by "and"/"&". Or reword the four sampling mentions.
- **C-15:** CONFIRM. I missed this. Checked with grep: "Bar-Shalom et al. 2001" (Ch 11 lines 62 and 791) are the only "et al." mentions whose first surname is not unique. Ruck and Knott are unique, so they are bare-cited and fine. Fix as given.
- **C-16:** AMEND. The inconsistency is real (= B-28/B-9), but the direction should be THEORY.md's article form for journal papers. It carries volume and pages, and BOOKS.md asks for "the same form as THEORY.md"; rewriting Ch 5, 11 and 12 into the shorter form would discard information.
- **C-17:** CONFIRM (= B-4); use B's wording.
- **C-18:** CONFIRM (= A-31, = B-1).
- **C-19:** CONFIRM (= second half of A-32). C's wording is fine.
- **C-20:** CONFIRM (= A-16, Ch 12 part). C's replacement text is good.
- **C-21:** CONFIRM (= A-1, = B-23).
- **C-22:** CONFIRM (= A-32, = B-24).
- **C-23:** CONFIRM (= A-4).
- **C-24:** CONFIRM (= B-26).
- **C-25:** CONFIRM. I missed this. Ch 12 uses ṙ for the FMCW range rate throughout and v only for the SAR platform speed.
- **C-26:** CONFIRM (= A-5).
- **C-27:** AMEND. Correct as stated under the current Re{…} text, but with the single √2 convention adopted (above) the parenthesis becomes true and needs no edit. Use C's rewording only if the book keeps plain Re{…}.
- **C-28:** CONFIRM (= A-3). Prefer A-3's or C's second wording; C's first wording ("giving it") reads awkwardly.
- **C-29:** CONFIRM (= A-10, = B-22).
- **C-30:** CONFIRM (= A-12, = B-20).
- **C-31:** CONFIRM (= A-13, = B-21 first item).
- **C-32:** CONFIRM (= A-15, = B-19).
- **C-33:** CONFIRM (= A-16, Ch 4 part).
- **C-34:** CONFIRM (= A-17).
- **C-35:** CONFIRM (= A-18, = B-18). Resolved by the √2 decision above.
- **C-36:** first item CONFIRM. I missed this: in Ch 5's table, `|y|²` puts a `|` inside backticks in a cell, a case the brief names explicitly. Second item AMEND: "go in in dB" is grammatical (the verb "go in" followed by "in dB") but reads like a doubled word, so the rewording is optional.
- Unnumbered C note (Ch 5 line ~391, "the quantum mechanics book's uncertainty principle" with no section): CONFIRM. Add "§3.4.3".

## My own findings

Withdrawn:
- **A-14 and A-19** ("Chapter N" link text pointing at a section anchor). Neither B's nor C's link checker treats this as a mismatch, the target lies inside the named chapter, and B's and C's own fixes use the same form. It is style, not an error.
- **A-34** (Ex 12.18, "half the null-to-null width"). C read the phrase as referring to the beam's full width λ/D, which is correct. My objection was to an ambiguity, not an error.

Kept, and the others agree:
- A-1, A-3, A-4, A-5, A-10, A-12, A-13, A-15, A-16, A-17, A-18, A-22, A-23 (superseded by B-13's fix), A-25, A-26, A-28, A-29, A-31, A-32.

Kept, not raised by B or C:
- **A-2:** the Cumming & Wong duplicate; B-28 also mentions it.
- **A-6:** "factor of ten in any parameter" ignores the squared gain.
- **A-7:** Ex 1.13's slope reasoning is reversed. Rechecked: for 0 < k < d the sum is (N − k) − (N − d + k) = d − 2k, so both contributions have slope −1. C and B checked the numbers (max 5, zero midway), not the wording.
- **A-8:** 10.103 vs 10.104 km. C notes that 10.103 is Example 1.27's simulated peak; low, optional.
- **A-9:** "a fraction u/τ of the half-width".
- **A-11:** "falls twice as fast" holds only asymptotically.
- **A-20:** stray "N = 13" in the Ex 5.3 answer; "64 here".
- **A-21:** Ex 6.22's near-edge reference makes a complex ADC at the beat bandwidth alias half the window. B and C checked the main text, which is correct, but not this exercise.
- **A-24 and A-30:** "Sections 7.2" and "Sub chapter [10.1]". B notes the same as optional.
- **A-27:** weather-radar bands in Ch 9 vs Ch 3.
- **A-33:** 0.886 m vs D/2 = 5 m in the Intro.

Found by B or C and missed by me:
- B-3, B-5, B-7, B-11, B-15/C-1, B-16, B-21 (P_d symbol), B-25, B-26/C-24, B-27, B-30
- C-2, C-4, C-6, C-9, C-12, C-13, C-14, C-15, C-25, C-36, the Ch 5 §-less QM citation
- B-2 (optional)
