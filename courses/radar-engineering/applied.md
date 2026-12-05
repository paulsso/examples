# radar-engineering — findings applied

A-1: applied (THEORY.md Ch 12 worked-example prose: the span λ/(4T_r) is set by the carrier wavelength and the chirp period, not by the sweep bandwidth)
A-2: applied (THEORY.md Ch 12 "Chirp sequences"; theory_examples.py now prints the coupling, 0.05/0.12/0.43 bin against 1/T = 19.53 kHz, and checks the simulated beat shift at v_max. That check showed the simulated shift is 2v/λ + 2vB/c, because the range also walks within the chirp. The check uses that value, and the worked-example prose mentions it)
A-3: applied (THEORY.md Ch 4 prose "within 0.075 dB (the worst row is P_fa = 10⁻⁴)"; theory_examples.py prints worst with :.3f; block re-pasted)
A-4: applied, per the coordinator (THEORY.md Ch 1: a folded echo moves while a true one stays put, and staggered PRFs are unfolded with the residue (Chinese-remainder) arithmetic that Ch 8 develops for Doppler; same wording in the ch01 notebook)
A-5: applied (THEORY.md Ch 10: aᴴv / (σ²(1 + JN) aᴴR⁻¹a))
A-6: applied (THEORY.md Ch 6: "about 1.4/B")
A-7: applied (THEORY.md Ch 10: "keeps grating lobes out for every scan short of endfire")
A-8: applied (THEORY.md Ch 9: 8.39 and 6.34 dB; theory_examples.py now prints the differences "+8.39 dB, +6.34 dB")
A-9: applied differently. A default of 20000 points in line_aperture_pattern would build a 6001×20000 matrix (about 1 GB) inside beam_metrics, so the computation is unchanged. Instead theory_examples.py Ch 2 prints the closed-form sidelobe (−42.6750 dB) next to the integral's (−42.6749) and checks them against each other. THEORY.md Ch 2 explains why the table shows −42.67 while Ch 6 quotes −42.68. The DOC table and the ch02 notebook say the same.
A-10: applied (THEORY.md Ch 8 "0.021 m/s"; the program prints "0.021 m/s above the second"; ch08 notebook)
A-11: applied, per the coordinator (in-text "Rice 1945"; the list entry is now BSTJ 24, 46–156 (1945), Part III, §3.10. Part I–II is no longer cited anywhere, so it is dropped)
A-12: applied, all six items (preamble reader sentence; Ch 6 detects/resolves; Ch 12 "phase 2π f_c τ"; Ch 9 "Order-statistic" plus radar.py, DOC and ch09 notebook; Ch 11 Λ dimensionless; Ch 4 "raises … referred to the input, by 1/G₁")
A-13: applied (THEORY.md Ch 8: "…with gain −1, and its square")
B-1: applied (radar.array_beamwidth steps outward in sin θ in 0.05λ/(Nd) steps to the first point below half power, then runs brentq, and raises ValueError if the beam reaches endfire first. I did not copy the reviewer's fixed 401-point grid, which can index u[-1] near endfire. Uniform and Taylor results are unchanged to 1e-6; Hamming 9.739° is now printed and checked in Ch 10; DOC updated)
B-2: applied (taylor_weights docstring and DOC: norm=False, unit mean, peak 1.545; theory_examples.py checks the unit mean and prints the peak)
B-3: applied (taper_efficiency now goes through array_taper_efficiency for names and arrays of any length; np.hanning(16) gives 0.625; DOC updated)
B-4: applied (THEORY.md Ch 11 prose as suggested; comment in theory_examples.py; the printed label "fraction of summed innovation pairs inside" is re-pasted)
B-5: applied (the ch11 notebook prints the error before the turn; prose: 4.2 m against 6.2 m before the turn, 14.6 m against 6.3 m on the last leg. My slice, steps 10–49, gives slightly different numbers from the reviewer's 3.6/6.0)
B-6: applied (ch09 notebook "Try this" wording as suggested)
B-7: applied (THEORY.md Ch 5 sketch: rng = np.random.default_rng(5)); the preamble now says the sketches assume `import numpy as np` and `import radar`. All 12 sketches run.
B-8: applied (module-level checks replace the circular ones: apparent RCS through radar_equation_snr; Hamming loss = window_snr_loss_db of the Ch 6 compression taper; lobe elevation by maximizing flat_earth_propagation_factor; ex 4 energies by energy(rect_pulse(...)); v_amb by doppler_shift = PRF/2; the 1 dB noise rise by weibull_exceedance(c = 2); Ch 12 ex 3 by fmcw_beat_frequency(R_max) = fs. The header claim stands.)
B-9: applied (tolerance is now half a lag sample, 0.125 μs)
B-10: applied (THEORY.md Ch 12: bulk RCMC at a 3 km reference range. The reviewer wrote "a 50 m swath", but the image spans 640 m and the targets spread over 50 m, so the text says "targets spread over 50 m")
B-11: applied (max_scan_without_grating_lobes returns NaN for d > λ and 0 at d = λ. That is the arcsin boundary, consistent with A-7's convention, so the reviewer's ">= 1" became "> 1". grating_lobe_directions uses |m| ≤ ceil(2d/λ) + 1. range_doppler_map accepts None, "rect" or "hann" and raises on any other name. DOC updated)
B-12: applied in part. Outputs are identical apart from the edits listed here. taper_efficiency and window_snr_loss_db now go through array_taper_efficiency. compression_taper's Hamming now comes from aperture_taper. fmcw_range_resolution is now pulse_range_resolution(1/B). The SAR functions use wavelength(). sar_range_compress is new and is used by sar_range_doppler_image, theory_examples.py and the ch12 notebook. Kept: sar_lfm_replica, which uses a half-sample-shifted grid (the docstring and DOC now say so), and range_doppler_map's Hann, which is the periodic 0.5 − 0.5cos(2πm/N) and differs from compression_taper's symmetric form by half a sample, so it is not a duplicate. Replacing either would change the outputs.
B-13: applied (= A-4, ch01 notebook)
B-14: applied (A-9: the DOC table and ch02 notebook explain −42.67 against exact −42.675 (−42.68). A-10: ch08 notebook says 0.021)
B-15: applied (ch10 notebook, A-7 wording)
B-16: applied (order-statistic in radar.py, DOC and ch09 notebook; DOC "prints the M-of-N probabilities"; DOC and ch05 notebook "within Monte Carlo error of 18.06 dB"; ch01 notebook "the unambiguous interval (0 to R_u)"; worst printed :.3f; DOC "about 2²¹")
N-1: applied (the scipy imports are now one block: `from scipy import linalg, optimize, special, stats`, `signal as sps`, `scipy.signal.windows`; the _optimize/_special/_stats/_ch10_windows aliases are gone)
N-2: applied (documented, as the note suggested first) (module docstring and DOC conventions: rng=None reseeds with 0 on every call). There is no module-level generator, so the printed outputs stay identical.
N-3: applied (documented) (ambiguity_function docstring and DOC: the default grid misses PRF multiples; choose fs/n_doppler to divide the PRF)
N-4: applied (db10/db20 use np.errstate(divide="ignore"): zero gives −inf with no warning; no floor, so the outputs are unchanged; DOC updated)
N-5: applied (new radar.weibull_exceedance, checked in theory_examples.py Ch 9 and used in the 1 dB noise-rise check; the ch09 notebook uses it instead of the inline tail; DOC updated)

Counts: 34 findings. 32 applied (some with small, logged departures from the suggested fix: A-2, B-1, B-5, B-10, B-11). 2 applied differently (A-9, B-12 in part). 0 rejected.
Verification: make theory 295/295 PASS (was 290/290); site/theory_check.py ok (12 chapters, 34 checked outputs); make run: all 12 notebooks execute with no errors, and their text output matches the baseline except the new ch11 "before the turn" column; the 12 test sketches pass; strict site build: 289 pages, no broken links.
