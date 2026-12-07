# Cross-review by C (radar-engineering)

Re-checks used C-work/ (links.py, bib.py, md.py, hamm.py, e78.py) plus a new
recomputation of Example 8.2 (shown under B-11). Verdicts are one line per id.

## Carrier convention (A-18, B-18, C-35, and C-27)

Adopt ONE convention, Ch 5's: the real RF signal is `√2 · Re{ s(t) e^{+i2πf_c t} }`.
It is the only one consistent with `rect_pulse` ("|s|² is power in W"), with the
Intro's code conventions ("`|s|²` is power in watts at a 1 Ω reference", l.~831),
with Ch 1's own claim that `|s|²` is the carrier-averaged power (l.~1027, C-27),
and with Ch 5's factor-2 argument (I and Q noise each N₀/2, complex SNR E/N₀).
Chapters that change (Ch 5 stays as is):
- Intro, "Signals, phase and the Doppler sign" (l.~746–747): "`√2 Re{s(t) e^{i2πf_c t}}`, so that `|s|²` is the power averaged over a carrier cycle".
- Ch 1 §1.1.2: eqs at l.~258 and ~267 gain the √2; the receiver "multiplies by `√2 e^{−i2πf_c t}`" (l.~261); Example 1.5's lead-in (l.~283–285) should describe the echo as `√2 cos(2πf_c(t − 2R/c))` (cycle-averaged power 1) demodulated by `√2 e^{−i2πf_c t}`. The product is still `2 cos(…) e^{−i2πf_c t}`, so the program and its quoted output ("z = mean of 2 cos(…) exp(…)", |z| = 1) need no change. With this, C-27's sentence at l.~1027 becomes correct as written.
- Ch 4 §4.2.1 (l.~502): `x(t) = √2 Re{z(t) e^{i2πf_c t}} = √2[I cos(2πf_c t) − Q sin(2πf_c t)]`, recovered by mixing with `√2 cos` and `−√2 sin`.
- Ch 6 §6.1.2 (l.~92) and Ch 7 §7.1.1 (l.~50): add the √2 (one symbol each).
No number anywhere changes (every SNR is a ratio). Ch 1, 4, 7 are at the word limit; the additions are a few symbols/words.

## A's findings

- A-1: CONFIRM (= B-23 = C-21).
- A-2: CONFIRM (A ran the real `add_work`; also part of B-28). Missed by me.
- A-3: CONFIRM (= C-28).
- A-4: CONFIRM (= C-23).
- A-5: CONFIRM (= C-26; W(0.19099)/c = 141.03 km re-run).
- A-6: CONFIRM. R_max ∝ G^{1/2}, so ×10 gain → ×3.16. Missed by me.
- A-7: CONFIRM. For 0 ≤ k ≤ d, y = (N − k) − (N − (d − k)) = d − 2k: both terms have slope −1, the same sign; the book's "equal slopes of opposite sign" is the in-phase case. Missed by me.
- A-8: AMEND (low). Example 1.27 deliberately uses the simulated peak 10.103 km, and Ch 1 explains the 10.103/10.104 difference (Example 1.7). Change only the Intro (l.~220 and ~338) to "about 10.1 km", leaving Ch 1 as is.
- A-9: REJECT. "a peak a fraction `u/τ` of the half-width from the nearest sample": the half-width is τ, and a fraction u/τ of τ is u, so the offset is u, not u²/τ. The sentence is correct.
- A-10: CONFIRM (= B-22 = C-29).
- A-11: CONFIRM. Example 2.21: slope −64 at 20 km, −72 at 27.65 km, → −80 only asymptotically. Missed by me.
- A-12: CONFIRM (= B-20 = C-30).
- A-13: CONFIRM (= B-21 first item = C-31).
- A-14: REJECT. site/BOOKS.md ("Links") gives exactly this form as the model: "Refer to other chapters with Markdown links to their files (`[Chapter 5](05-pendulum.md#52-…)`)". A "Chapter N" link with a section anchor is the endorsed style, and the anchors resolve (links.py).
- A-15: CONFIRM (= B-19 = C-32).
- A-16: CONFIRM (= C-33; together with C-20 for the Ch 12 THEORY.md mention).
- A-17: CONFIRM (= B Ch 4 language item = C-34).
- A-18: CONFIRM, AMEND fix: adopt √2 everywhere as above (= B-18 = C-35); not "up to a constant factor" wording.
- A-19: REJECT, same reason as A-14 (BOOKS.md's own example).
- A-20: CONFIRM both items. Re-checked: the 16-sample amplitude-2 pulse has per-sample SNR 4 and output 64, ratio 16. Missed by me.
- A-21: CONFIRM. Detail: with beats in [−B_beat, 0] the band is one-to-one at a complex rate B_beat only if the processor knows the sign and the anti-alias filter is one-sided; a symmetric baseband filter of width ±B_beat/2 would cut the outer half, one of ±B_beat would let in twice the noise. A's fix text is right. Missed by me (I judged it acceptable).
- A-22: CONFIRM (= B-17). Ch 5 fixes the complex convention E/N₀; Ch 7 names 2E/N₀. Missed by me.
- A-23: CONFIRM (= B-13; take B-13's fix, which also corrects the section to §12.3.2). Missed by me.
- A-24: CONFIRM (optional style).
- A-25: CONFIRM (= B-12 = C-7).
- A-26: CONFIRM (= B-10 = C-8).
- A-27: CONFIRM. Ch 9 l.~755 puts weather radars at "S or L band"; Ch 3 says S and C. Missed by me.
- A-28: CONFIRM (= B-8 = C-11).
- A-29: CONFIRM (= B-6 = C-10). One correction to A's "Verified" note: 1.5 dB is reached at K ≈ 50–51 (K = 50 → 1.513 dB), not K ≈ 45 (K = 45 → 1.71 dB). The fix text is right.
- A-30: CONFIRM (optional style).
- A-31: CONFIRM (= B-1 = C-18).
- A-32: CONFIRM (= B-24 = C-22 for the Intro; = C-19 for Ch 12 l.~317). Take A's Ch 12 wording.
- A-33: CONFIRM. Intro gives 0.886 m (−3 dB) for one SAR and D/2 = 5 m for the other. Missed by me.
- A-34: CONFIRM. ±λ/(2D) spans λ/D, half of 2λ/D. Missed by me.

## B's findings

- B-1: CONFIRM (= A-31 = C-18).
- B-2: CONFIRM (optional, low). The course's azimuth filter keeps the whole PRF band, so the text holds for the code; the general statement needs B's qualifier.
- B-3: CONFIRM. Q₁₁ is a variance: 625 in variance, 25 in standard deviation. Missed by me.
- B-4: CONFIRM (= C-17); B's fix is better: "Examples 11.20 and 11.21 showed a manoeuvre driving the innovations out of it."
- B-5: CONFIRM. Ch 10 nulls at sin θ = q/8 → 7.18°, 14.48°; 5° is inside the main lobe (−8.57 dB), not a sidelobe. Missed by me.
- B-6: CONFIRM (= A-29 = C-10).
- B-7: CONFIRM. Ch 10 l.~157 defines u = (D/λ) sin θ, then l.~163–176 use u for sin θ − sin θ₀ (u = λ/d = 2). Missed by me.
- B-8: CONFIRM (= A-28 = C-11).
- B-9: CONFIRM, merge into B-28 (same issue for Ch 10).
- B-10: CONFIRM (= A-26 = C-8).
- B-11: CONFIRM. Re-run: (F0(c+v)/(c−v) − F0 − 2vF0/c)/(2vF0/c) = 1.000098e−07 at 30 m/s against β/(1−β) = 1.000692e−07; book_check.py CHECK_CLOSE uses an absolute tolerance for |want| ≤ 1, so tol 1e−6 cannot fail. Fix as B says (program change, then re-quote the output line). Missed by me.
- B-12: CONFIRM (= A-25 = C-7).
- B-13: CONFIRM (= A-23); use B's fix with §12.3.2 (the Doppler ±v/D is derived in "Doppler Bandwidth and the D/2 Law", §12.3.2).
- B-14: CONFIRM (= C-5).
- B-15: CONFIRM (= C-1).
- B-16: CONFIRM. §4.3.3 finds 13.183 dB; 13.2 is Ch 1's rounding. Missed by me.
- B-17: CONFIRM (= A-22).
- B-18: CONFIRM (= A-18 = C-35); resolved by the √2 adoption above.
- B-19: CONFIRM (= A-15 = C-32).
- B-20: CONFIRM (= A-12 = C-30).
- B-21: CONFIRM both: first item = A-13 = C-31; second item (`P_d` reused for a scatterer power in Example 3.21, l.~1159; rename `P_s`) is new. Missed by me.
- B-22: CONFIRM (= A-10 = C-29).
- B-23: CONFIRM (= A-1 = C-21).
- B-24: CONFIRM (= A-32 = C-22).
- B-25: CONFIRM. Intro roadmap Ch 5: "maximizes the output SNR at `2E/N₀`" then "all reach 18.06 dB" = 10 log₁₀ 64 = E/σ²; mixes conventions. Missed by me.
- B-26: CONFIRM (= C-24).
- B-27: CONFIRM (optional, low).
- B-28: CONFIRM, and it supersedes my C-16. THEORY.md's Further reading (l.2504 on) uses the article form `"Title", *Journal* vol, pages (year)`; Ch 5, 11, 12 follow it and Ch 1–4, 6, 7, 9, 10 do not. My C-16 had the direction reversed.
- B-29: tally, no verdict.
- B-30: CONFIRM for ch08:76 (re-checked, see B-11) and the tolerance rule in book_check.py; the other six I did not re-run (B's instrumented script is evidence enough). Program-only change; no prose affected.

## My own findings

- WITHDRAW C-16: reversed (see B-28). Use B-28's fix (journal entries in THEORY.md's article form in Ch 1–4, 6, 7, 9, 10; identical titles for repeated works).
- AMEND C-17: use B-4's fix text.
- C-27: merge into C-35 (resolved by the √2 adoption).
- C-3: already withdrawn in my notes (the Hamming extra null at √6.75 makes ν = 4.5 the fourth sidelobe).
- Found only by me (no duplicate in A or B): C-4 (Ch 6 Ex 6.24 FMCW beat sign vs Ch 12), C-6 (Ch 7 "130 μs of pulse energy"; "a third of a cell" vs 30 %), C-9 (Ch 9 "16-cell median is as noisy as a 16-cell mean": median rel. spread 0.36 vs 0.25), C-12 (Sherman–Morrison autocited to Sherman's *Monopulse*), C-13 (Finn and Johnson autocites Johnson 1928), C-14 (first "Nyquist rate/range/criterion" in Ch 5, 8, 10, 12 autocites Nyquist's thermal-noise paper), C-15 ("Bar-Shalom et al. 2001" never cited), C-20 (Ch 12 points to THEORY.md; A-16 notes it in passing), C-25 (Intro notation table: FMCW range rate is ṙ, not v), C-36 (Ch 5 table cell "`|y|²`" with a pipe inside backticks; Ch 1 "go in in dB"). A and B both say every author–year mention has an entry, which agrees with my bib.py; neither simulated the bare-surname autocite rule, which is where C-12–C-15 come from.
- Missed by me (found by A or B): A-2, A-6, A-7, A-11, A-20, A-21, A-22/B-17, A-23/B-13, A-24, A-27, A-30, A-33, A-34, B-2, B-3, B-5, B-7, B-11, B-16, B-21 (second item), B-25, B-27, B-28 (I had it backwards), B-30.

## Counts

A (34): CONFIRM 30, AMEND 1 (A-8; A-18's fix is folded into the √2 decision and counted as CONFIRM), REJECT 3 (A-9, A-14, A-19).
B (29 findings + B-29 tally): CONFIRM 29, AMEND 0, REJECT 0 (B-4 is confirmed and used as the fix for my C-17).
Own: WITHDRAW C-16 (and C-3 earlier); AMEND C-17; C-27 merged into C-35.
