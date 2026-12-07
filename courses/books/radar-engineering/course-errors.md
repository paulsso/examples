# radar-engineering: errors book writers found in the course files (not fixed; for the user)
- (Intro) THEORY.md/`fmcw_chirp_sequence` (Ch 12) use range rate (positive receding, tx·rx* mixing) while Ch 8 uses radial velocity positive closing; THEORY never says so (12.3 m target listed at −4.5 m/s). σ² means per-quadrature variance in THEORY Ch 4 (noise power 2σ²) but total complex-sample power in Ch 5, Ch 9 and `complex_noise`. DOCUMENTATION says the Ch 11 notebook uses 2000 trajectories, THEORY 4,000.

## Chapter 2 (ch02 writer)
- THEORY.md Ch. 2 "Atmospheric attenuation" (and DOCUMENTATION.md `max_detection_range_attenuated`): "the maximum range has no closed form". Imprecise: for constant alpha, 40 log10(R_f/R) = 2 alpha R gives R = W(c R_f)/c with c = alpha ln10/20000 per m (Lambert W). The book states this and checks brentq against scipy.special.lambertw to 1e-9. Numerical root is still needed for height-dependent alpha.
- Minor: `two_ray_propagation_factor` uses |1 + Gamma e^{+ik Delta}| while the course's path-phase convention is e^{-ik l} (slow_time_samples). Same modulus for real Gamma, so no numerical effect; would matter only for complex Gamma.

## Chapter 5
- THEORY.md brick-wall efficiency η = (2/π)² Si(πBτ/2)²/(Bτ) assumes the peak at the pulse centre; valid only for Bτ < 2.86 (at Bτ = 3 it gives 4.57 dB loss, true 4.42 dB with the peak at ±0.167τ). THEORY uses it only at 1.371, so no quoted number is wrong.
- DOCUMENTATION.md `matched_filter_output_snr` calls E/σ² "the discrete 2E/N₀"; with the module's complex-noise convention it is E/N₀.
- THEORY.md RC derivation writes ∫h² = 1/(2RC) for h = (1/RC)e^{−t/RC}; the module uses h = e^{−t/RC} (same efficiency).

## Chapter 11
- THEORY.md gives P₁₁ = ασ_v² as a steady-state fact; P₁₁ = K₁σ_v² holds at every step (minor).

- ch01: THEORY.md Ch. 1 quotes SNR_min "about 13.2 dB" for P_d = 0.9, P_fa = 1e-6; the module's required_snr_db gives 13.18 dB (13.2 dB gives P_d = 0.9021). Rounding only, not an error.

## Chapter 9
- DOCUMENTATION.md `cfar_threshold`: "about 2²¹ noise cells" is exactly 2²¹ (2,097,132 tested). THEORY OS-CFAR "with interferer" 0.9058 is a Monte Carlo estimate checked with a loose 3 s.e. + 0.01 tolerance (minor).

## Chapter 8
- **MODULE (minor):** `mti_improvement_factor` computes wᵀRw directly and loses precision for very narrow clutter (3 pulses, 1 kHz PRF: 0.5 dB off at σ_f = 0.03 Hz; at 0.01 Hz returns 159.55 dB vs true 171.08 dB). A series expansion fixes it; irrelevant for realistic clutter.
- THEORY.md staggered PRFs: "unambiguous to 56 kHz" holds only with residues in [0, PRF) (target assumed closing); not stated.
- THEORY.md calls I "the signal-to-clutter gain averaged over all target Dopplers"; strictly average signal gain / clutter gain (equal here).

## Chapter 12
- **Velocity axis wavelength:** `fmcw_max_velocity`, `fmcw_velocity_resolution` and the `fmcw_range_doppler_map` axis use λ at the sweep start (77 GHz); after the range FFT the chirp-to-chirp phase follows the sweep centre (79 GHz), so rates read 2.583 % high (2.0517 m/s for 2 m/s) and the true unambiguous span is ±15.81 m/s, not ±16.22. THEORY Ex 1 (25 m/s folds to −7.445 m/s) holds only for the first-sample phase; on the map axis it folds to ≈ −6.80 m/s.
- Range-rate sign (positive receding, tx·rx*) opposite to Ch 8, unstated (see Intro entry).
- `sar_aperture_length` / `sar_range_migration` use small-angle L = λR/D (359.75 m, 5.388 m); the flat-beam `sar_raw_data` gives 2R₀ tan φ = 360.39 m and 5.407 m (minor).
- THEORY "4.3 range bins of 1.25 m" counts samples; the resolution cell is c/(2B) = 1.5 m (≈ 3.6 cells).
- `impulse_response_width` is not valid on an FFT spectrum such as a range profile (its spectral zero-padding assumes a band-limited cut); notebook caution.
- Ch 6 (THEORY.md, stretch processing): "The ADC needs only the beat bandwidth k·2ΔR/c" holds for a complex ADC only if the reference chirp is timed to the window centre (beats in ±B_beat/2). With the reference at the near edge (as stretch_beat_signal and THEORY exercise 3 assume, delays measured from the reference), all beats are negative (0 … −B_beat), and a complex ADC at rate B_beat aliases the outer half; it needs ≥ 2B_beat or a frequency offset. Imprecision, not a wrong number.

## Chapter 1
- THEORY "about 13.2 dB" for P_d = 0.9 at P_fa = 1e-6 is 13.18 dB (13.2 dB gives P_d = 0.9021); rounding only.

## Chapter 7
- **MODULE:** `ambiguity_function` with `n_doppler` < N: `np.fft.ifft(prod, n_doppler)` silently truncates each lag product and returns a wrong surface; the docstring says n_doppler ≥ N but the code doesn't enforce it.
- THEORY Ch 6/7: Δτ = −f_d/k is the ridge position at fixed delay; along a fixed Doppler the output peak is pulled ≈ 3/(π²B²T) toward zero delay by the T − |τ| factor (S-band example: 1.5 ns, 1 %; an up/down-chirp Doppler estimate reads 60.8 Hz low of 6004 Hz).

## Chapter 10
- THEORY "Wherever ψ = 2πm the array factor equals 1": with the module's centred phase reference and even N it is −1 at odd m; only |AF| = 1.
- THEORY "0.886λ/(Nd cos θ₀) is 2.4 % narrow at 60°": the rule is 2.3 % narrow (ratio 0.9767); the exact beam is 2.4 % wider (ambiguous).

## Chapter 3 (book writer for ch03)
- Naming only, not a numerical error: THEORY.md Ch. 3 and `radar._sphere_mie_terms` call `a_n = j_n/h_n` and `b_n = [x j_n]'/[x h_n]'`. In the usual convention (Bohren & Huffman) the PEC-sphere coefficients are labelled the other way round (a_n is the electric/TM one, `ψ_n'/ξ_n'`). The backscatter sum `|Σ(−1)ⁿ(2n+1)(a_n − b_n)|²` and Q_sca are symmetric under the swap, so every number is right.
- No numerical errors found in THEORY.md, DOCUMENTATION.md or radar.py for Chapter 3; all quoted values reproduced.
