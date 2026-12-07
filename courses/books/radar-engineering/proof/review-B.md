# Cross-review by B (radar-engineering)

I read A.md and C.md in full. For the citation items I re-checked the
autocite rules in site/ssg/book.py, lines 156–182. Under those rules, a first
surname that heads exactly one entry gets a bare-name pattern (provided it is
at least 4 letters long and not a common word). Every entry also gets a
"Surname … year" pattern, which may span no "." or ";". Scripts are in
B-work/.

Tally over A and C (69 findings, C-3 withdrawn): CONFIRM 64, AMEND 4 (A-21, A-29, C-16, C-35), REJECT 1 (A-9). Duplicates are marked with "=".

## Convention decision: √2·Re{…} vs Re{…} (A-18 = B-18 = C-35, with C-27 and B-25)

The book should adopt **one** convention: the real RF signal is
**`√2·Re{s(t) e^{+i2πf_c t}}`**, so that `|s|²` is the power averaged over a
carrier cycle. Four things already assume it:
- `radar.rect_pulse`'s docstring ("|s|² is power in W");
- Ch 5 §5.1.1, whose factor-2 argument (complex SNR `E/N₀`, with I and Q each at `N₀/2`) depends on it;
- the Intro's code conventions (line ~831, "|s|² is power in watts at a 1 Ω reference");
- Ch 1's own claim (line ~1027) that `|s|²` gives the cycle-averaged power.

No SNR changes. Chapters that would change:
- **Intro** "Signals, phase and the Doppler sign" (line ~747): write
  `√2 Re{s(t) e^{i2πf_c t}}` and add "so that `|s|²` is the cycle-averaged
  power". Also fix B-25 here: write `E/N₀`, not `2E/N₀`, in the Ch 5 roadmap.
- **Ch 1** §1.1.2:
  - lines ~258 and 267: add the √2;
  - line ~261: the receiver multiplies by `√2 e^{−i2πf_c t}`;
  - Example 1.5: the program echo should become `√2 cos(…)` and the demodulation `√2 e^{…}`. That changes the printed line "z = mean of 2 cos(…) exp(…)", so ch01.py and the quoted block must change together. The printed |z| = 1 stays.
  - C-27's parenthetical (line ~1027) then becomes true as written, so no separate edit is needed.
- **Ch 4** §4.2.1 (line ~502): `x(t) = √2 Re{z e^{i2πf_c t}} = √2[I cos − Q sin]`, recovered by mixing with `√2 cos` and `−√2 sin`.
- **Ch 6** line ~92 and **Ch 7** line ~50: insert the √2.
- **Ch 5**: no change.

Watch the word count: Ch 1, 4 and 7 are near their limit, so trim elsewhere in the same paragraph.

## Verdicts on A

- A-1: CONFIRM (= B-23 = C-21).
- A-2: CONFIRM. Cumming and Wong appears twice: Ch 6 uses the short title, while the Intro and Ch 12 give the subtitle. This also falls under B-28.
- A-3: CONFIRM (= C-28). Use A's wording; C-28's proposed sentence is garbled.
- A-4: CONFIRM (= C-23). I missed this. 5.388/1.2491 = 4.31 samples, and 5.388/1.499 = 3.59 cells.
- A-5: CONFIRM (= C-26). I missed this. Ch 1 Example 1.28 says "has no closed form". The Lambert W form, W(0.19099)/c, gives 141.03 km.
- A-6: CONFIRM. I missed this. The gain enters squared, so ×10 in gain gives ×3.16 in range.
- A-7: CONFIRM. I missed this. y = (N − |k|) − (N − |k − d|) = d − 2k on [0, d]. Both terms have slope −1, the same slope, not opposite.
- A-8: CONFIRM (optional). 10.103 km is the simulated peak of Example 1.27; 10.104 km is R mod R_u. "About 10.1 km" in the Intro avoids the clash.
- A-9: REJECT. "A fraction u/τ of the half-width" means (u/τ)·τ = u, which is the right offset; A's reading as u²/τ is mistaken. A clearer phrase is optional.
- A-10: CONFIRM (= B-22 = C-29).
- A-11: CONFIRM. I missed this. The slope is −40, −64, −72 and −79 dB/decade at 13.3, 20, 27.65 and 100 km, so "twice as fast" holds only asymptotically.
- A-12: CONFIRM (= B-20 = C-30).
- A-13: CONFIRM (= B-21a = C-31).
- A-14: CONFIRM, low priority and optional (= A-19). The link targets are inside the named chapter, so nothing is wrong; it is a matter of wording.
- A-15: CONFIRM (= B-19 = C-32).
- A-16: CONFIRM (= C-33; and C-20 is the Ch 12 instance). I missed this. The book should not point its reader to THEORY.md.
- A-17: CONFIRM (= B's Ch 4 language item = C-34).
- A-18: CONFIRM (= B-18 = C-35). See the decision above.
- A-19: CONFIRM, low priority and optional (same as A-14).
- A-20: CONFIRM. I missed this. In the 16-sample pulse of amplitude 2, the per-sample SNR is 4 and the output SNR 64, so the gain is 16, not 64.
- A-21: AMEND. The arithmetic is right, but "aliases the outer half" overstates it. A complex sampler at rate f_s is unambiguous for any band f_s wide, so beats from 0 to −1.0007 MHz occupy distinct bins at f_s ≈ 1.0 MHz. What fails is an ordinary symmetric ±f_s/2 anti-alias low-pass, which would cut the outer half. Better addition to the answer: "With the reference at the near edge all beats are negative (0 to −1.0007 MHz). A complex ADC at about 1 MHz then needs an anti-aliasing filter centred on −0.5 MHz, or an LO offset of 0.5 MHz; with a symmetric low-pass it must sample at 2 MHz. Timing the reference to the window's centre, as in Example 6.23, avoids this."
- A-22: CONFIRM (= B-17).
- A-23: CONFIRM (= part of B-13). B-13 also moves the link to §12.3.2, which is where ±v/D is derived.
- A-24: CONFIRM, typo level. I noted this too, without a number.
- A-25: CONFIRM (= B-12 = C-7).
- A-26: CONFIRM (= B-10 = C-8). Use A's fix.
- A-27: CONFIRM. I missed this. Ch 9 puts weather radars at "S or L band"; they use S, C and X band.
- A-28: CONFIRM (= B-8 = C-11).
- A-29: AMEND (= B-6 = C-10). A's verification says "1.5 dB is reached at K ≈ 45", but it is K ≈ 51: K = 50 gives 1.513 dB and K = 51 gives 1.478 dB (B-work/ch10_check.py). The fix text itself (about 3N; 1.59 dB at K = 48) is fine.
- A-30: CONFIRM, typo level.
- A-31: CONFIRM (= B-1 = C-18).
- A-32: CONFIRM (= B-24 = C-22, plus C-19 for the Ch 12 line ~317 half).
- A-33: CONFIRM. I missed this. D/2 and the −3 dB width 0.886·D/2 are mixed in one sentence pair.
- A-34: CONFIRM, typo level. I had read the passage as acceptable; A's wording is clearer.

## Verdicts on C

- C-1: CONFIRM (= B-15).
- C-2: CONFIRM. I missed this. 0.5858·1000/0.8859 = 661.2, but the printed 661.4 uses 0.8857.
- C-4: CONFIRM. I missed this. Ex 6.24's "−kτ" is right only for rx·tx*, while Ch 12's FMCW forms tx·rx* (+kτ). C's fix is fine.
- C-5: CONFIRM (= B-14). C's explanation is better than mine: the maximum is at τ = T/2, f = 3/T. I adopt C's fix.
- C-6: CONFIRM, both items. I missed these. "130 μs of pulse energy" mixes units; "a third of a cell" should be 30 %.
- C-7: CONFIRM (= B-12 = A-25).
- C-8: CONFIRM (= B-10 = A-26).
- C-9: CONFIRM. I missed this. var x_(8:16) = Σ_{i=0}^{7} 1/(16−i)² = 0.0569, so the relative spread is 0.239/0.663 = 0.36, against 0.25 for the mean.
- C-10: CONFIRM (= B-6). K ≈ 51 is right.
- C-11: CONFIRM (= B-8 = A-28).
- C-12: CONFIRM. I missed this. "Sherman" heads only one entry, so the bare pattern `\bSherman\b` matches "Sherman–Morrison" (book.py line 168). C's fix of adding Sherman and Morrison (1950) is good.
- C-13: CONFIRM. I missed this. "Johnson" heads only the 1928 entry, so the bare pattern fires on "Finn and Johnson". It needs a site-side fix, as C says.
- C-14: CONFIRM. I missed this. "Nyquist" is unique after de-duplication, so the first "Nyquist rate" in Ch 5, 8, 10 and 12 is cited to the 1928 thermal-noise paper.
- C-15: CONFIRM. I missed this. The year pattern excludes "." (line 166), so "et al. 2001" never matches, and Bar-Shalom heads two entries, so there is no bare-name fallback. The fix "(Bar-Shalom, Li and Kirubarajan 2001)" works.
- C-16: AMEND (= B-28; I withdraw my direction). Ten chapters use the short book form and three (Ch 5, 11, 12) use the quoted-article form, so converting the three is the smaller edit, as C proposes. Whichever form is chosen, make repeated works identical: Taylor 1955 appears in Ch 2, 6 and 10; Marcum and Swerling 1960 appear in Title Case in Ch 3 and sentence case in Ch 4; Cumming and Wong as in A-2; "SciTech" vs "SciTech Publishing".
- C-17: CONFIRM (= B-4).
- C-18: CONFIRM (= B-1 = A-31).
- C-19: CONFIRM (the Ch 12 half of A-32).
- C-20: CONFIRM (as A-16, Ch 12 instance).
- C-21: CONFIRM (= B-23 = A-1).
- C-22: CONFIRM (= B-24 = A-32). C labels it "error"; I would call it imprecise. Same fix.
- C-23: CONFIRM (= A-4).
- C-24: CONFIRM (= B-26).
- C-25: CONFIRM. I missed this. Ch 12 writes the FMCW range rate as ṙ, never v.
- C-26: CONFIRM (= A-5).
- C-27: CONFIRM. Resolved by adopting √2 (see the decision above), after which Ch 1's sentence is correct as written.
- C-28: CONFIRM (= A-3); use A-3's wording.
- C-29: CONFIRM (= B-22 = A-10).
- C-30: CONFIRM (= B-20 = A-12).
- C-31: CONFIRM (= B-21a = A-13).
- C-32: CONFIRM (= B-19 = A-15).
- C-33: CONFIRM (= A-16).
- C-34: CONFIRM (= A-17 = B's Ch 4 language item).
- C-35: AMEND (= B-18 = A-18). The fix is right in substance; adopt √2 everywhere as specified in the decision above. One addition: the Example 1.5 change touches ch01.py and the quoted output, not only the prose.
- C-36: CONFIRM, both items. I missed these. `|y|²` inside backticks in a table cell breaks the table, and "go in in dB" should be reworded.
- C-3 (withdrawn): agreed. The Hamming null at √6.75 makes ν = 4.498 the fourth sidelobe.

## My own findings

Withdrawn: none.

Amended:
- B-14: use C-5's fix.
- B-28: use C-16's direction (convert Ch 5, 11 and 12 to the short form), keeping my list of repeated works to make identical.
- B-6: the correct K is ≈ 51, as already stated in B-6; this corrects A-29's verification note.

Not found by A or C, still standing (each re-read; no change):
- B-2: Ch 12, gain restoring the SNR (low).
- B-3: Ch 11, "625 times … position wander" means variance.
- B-7: Ch 10, the meaning of `u` changes.
- B-9: Ch 10's Further-reading form; now part of C-16.
- B-11 / B-30: Example 8.2 prints 1.0001e-07, and several program checks cannot fail.
- B-16: Ch 6 attributes 13.2 dB to §4.3.3, which finds 13.18 dB.
- B-21b: Ch 3 uses `P_d` as a power.
- B-25: the Intro's `2E/N₀` next to 18.06 dB.
- B-27: the Intro's dependency table for Ch 10 (low).

Found by others that I missed: A-2, A-3/C-28, A-4/C-23, A-5/C-26, A-6, A-7, A-8, A-11, A-16/C-20/C-33, A-20, A-21, A-27, A-33, A-34, C-2, C-4, C-6, C-9, C-12, C-13, C-14, C-15, C-25, C-36.
