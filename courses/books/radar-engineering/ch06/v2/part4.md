## 6.4 Doppler and Stretch Processing

The matched filter of Sub chapter 6.2 is matched to an echo with no Doppler shift. Real targets move. This sub chapter asks what a moving target does to the compressed chirp, how radars live with the answer, and then turns the chirp's peculiar time–frequency structure to advantage in stretch processing.

### 6.4.1 Range–Doppler Coupling

A Doppler shift moves the chirp's compressed peak. This section derives by how much and compares the chirp's tolerance of Doppler with that of an unmodulated pulse.

#### The Shifted Peak

A target closing at radial speed `v_r` returns its echo with the Doppler shift `f_D = 2v_r/λ`, positive for a closing target. Like the pitch of a passing siren, the frequency is higher while the source approaches. At complex baseband with the carrier `e^{+i2πf_c t}`, the echo of the chirp is

    s(t) e^{i2πf_D t} = exp(iπkt² + i2πf_D t).

Complete the square:

    πkt² + 2πf_D t = πk(t + f_D/k)² − πf_D²/k.

Apart from the constant phase `−πf_D²/k`, the Doppler-shifted echo *is the chirp advanced in time by* `f_D/k`. In the time–frequency picture this is obvious: the echo's instantaneous frequency is `kt + f_D = k(t + f_D/k)`, the same straight line moved to the left by `f_D/k`. A line can be shifted up or sideways with the same result. The matched filter cannot tell an echo that arrived early from an echo that arrived on time but higher in frequency, so it puts the compressed peak at

    Δt = −f_D/k,

earlier than the true delay for a closing target on an up-chirp. In range that is an error of `−c f_D/(2k)`.

The shift is not perfect, because the echo's *envelope* has not moved: it still occupies `|t| ≤ T/2`, while the frequencies it carries now run from `−B/2 + f_D` to `B/2 + f_D`. Only the overlap of this band with the reference's band, `B − |f_D|`, takes part in the compression. The peak height falls to `1 − |f_D|/B` and the mainlobe widens by `1/(1 − |f_D|/B)`. Chapter 7 obtains all three facts at once from the chirp's ambiguity function, `|χ(τ, f)| = (T − |τ|)|sinc((f + kτ)(T − |τ|))|`, whose ridge runs along `f = −kτ`: setting `τ = −f_D/k` makes the sinc's argument zero and leaves a height of `T − |f_D|/k = T(1 − |f_D|/B)`.

**Example 6.18** (A 50 kHz Doppler shift). The worked example's chirp returns from a target with `f_D = 50 kHz`, a fast jet closing at about Mach 2 on an X-band radar:

@@OUT 6.18@@

The peak moves 0.5000 μs earlier, putting the target 74.94 m closer than it is, five resolution cells. Its height falls by only 0.044 dB, the predicted `20 log₁₀(1 − 0.005)`, and its width and sidelobes hardly change. The compression is undisturbed; only the range is wrong.

#### Doppler Tolerance

A waveform whose compressed peak survives a Doppler shift is called *Doppler tolerant*. The chirp is the textbook example: its peak holds up to Doppler shifts that are a sizeable fraction of `B`. The unmodulated pulse of the same length is the opposite. Its matched-filter output at zero lag is `T sinc(f_D T)`, which vanishes at `f_D = 1/T`, and no other lag recovers much: the best response over all lags is `(T − |τ|)|sinc(f_D(T − |τ|))|` maximized over the overlap `u = T − |τ|`, which is `|sin(πf_D u)|/(πf_D)`, at most `1/(πf_D)`. Relative to the peak `T`, the best an unmodulated pulse can do is

    1/(π f_D T),   f_D T ≥ ½.

**Example 6.19** (Doppler tolerance). The program compresses the chirp and an unmodulated pulse of the same 100 μs, each with Doppler-shifted echoes, and records the best response over all lags:

@@OUT 6.19@@

At 50 kHz the chirp has lost 0.044 dB and the unmodulated pulse 23.92 dB: the echo has all but vanished from its matched filter, exactly as `1/(πf_D T)` predicts. Even at 2 MHz, a fifth of the band, the chirp loses under 2 dB, though its peak has wandered 20 μs. The unmodulated 100 μs pulse is not a fair competitor in practice, since nobody would use it for resolution, but it makes the point. A long pulse has a Doppler resolution of `1/T`; any pulse of that length can be *made* Doppler-sensitive or Doppler-tolerant by its modulation. The chirp buys its tolerance by converting Doppler into a delay error. Chapter 7 shows that this is a choice about where to put a fixed volume under the ambiguity surface, and that no waveform escapes it.

#### Exercises

**Exercise 6.18.** A chirp of 10 MHz in 20 μs (`k = 5 × 10¹¹ Hz/s`) at 10 GHz sees a target closing at 600 m/s. Find the Doppler shift, the delay error and the range error.

<details><summary>Answer</summary>

`f_D = 2v/λ = 2 × 600 × 10¹⁰/c = 40.03 kHz`. The delay error is `f_D/k = 80.06 ns`, a range error of `c f_D/(2k) = 12.00 m`, with the target placed too close. The simulated compression of this `BT = 200` chirp puts the peak 79.92 ns early (11.98 m). The 0.14 ns gap is the tilt of the ridge's `(T − |τ|)` factor, which [§6.4.2](#642-living-with-the-coupling) computes as `3/(π²B²T) = 0.15 ns`.

</details>

**Exercise 6.19.** What closing speed gives a 50 kHz Doppler shift at 77 GHz? Is range–Doppler coupling a concern for an automotive radar using chirps of a few gigahertz in tens of microseconds?

<details><summary>Answer</summary>

`v = f_D λ/2 = 97.335 m/s`, or 350.4 km/h, faster than any car. The coupling is `f_D/k`: with, say, 1 GHz in 50 μs, `k = 2 × 10¹³ Hz/s` and the 50 kHz target's error is 2.5 ns, or 0.37 m: more than two 15 cm resolution cells, though small in absolute terms. FMCW radars of this kind handle the coupling with several chirps and a second FFT over them, as Chapter 12 describes.

</details>

### 6.4.2 Living with the Coupling

The chirp is Doppler tolerant but puts a moving target at the wrong range. This section shows the two standard remedies: subtract the error using a measured Doppler, or cancel it with a second chirp of the opposite slope.

#### Correcting from the Measured Doppler

A pulse-Doppler radar measures each target's Doppler frequency from the phase change of its echo over a train of pulses, as Chapter 8 describes. With `f_D` known, the range error `−c f_D/(2k)` can be added back:

    R = R_measured + c f_D/(2k).

The correction is only as good as the Doppler measurement, and Doppler measured over a pulse train may be ambiguous (Chapter 8's blind speeds and folding), so the correction must use the unfolded value.

A small bias remains even with a perfect `f_D`. Along the ridge the response is `(T − |τ|) sinc((f_D + kτ)(T − |τ|))`. The factor `T − |τ|` is not flat: it grows towards zero delay, and it tilts the peak slightly towards `τ = 0`. Write `τ = −f_D/k + δ`, with `T′ = T − f_D/k` the overlap at the ridge's centre, and expand the sinc for small `δ`: `sinc x ≈ 1 − π²x²/6` with `x = kδT′`. The response is then about `(T′ + δ)(1 − π²k²T′²δ²/6)`, whose derivative vanishes at

    δ ≈ 3/(π²k²T′³) ≈ 3/(π²B²T).

The bias shrinks as `1/(B²T)`. It is 30 ps for the worked example's chirp (10 MHz in 100 μs), far below anything that matters, but 3.0 ns for a 1 MHz sweep in 100 μs, 0.3 % of a resolution cell and enough to show in a simulation.

**Example 6.20** (Correcting the range from the measured Doppler). An S-band surveillance radar sweeps 1 MHz in 100 μs (`BT = 100`), and an airliner closes at 250 m/s. The program simulates the echo at a known delay, compresses it, converts the peak to range, and applies the correction:

@@OUT 6.20@@

The Doppler shift of 5.0 kHz moves the target 75.00 m closer, half a resolution cell: enough to confuse a tracker that combines this radar with another. The simulated shift agrees with `−f_D/k` corrected by the ridge tilt `3/(π²B²T) = 3.0 ns`. After the correction the range is right to 0.48 m, which is the tilt itself (`c × 3.0 ns/2 = 0.46 m`); the program checks it to 3 cm.

#### Up and Down Chirps

An up-chirp and a down-chirp couple range and Doppler with opposite signs. For the down-chirp `k` is negative, so its peak moves by `−f_D/k = +f_D/|k|`, later rather than earlier. A radar that transmits one of each and compresses each with its own replica measures

    t_up = τ − f_D/|k|,    t_down = τ + f_D/|k|.

Their mean is the true delay and their half-difference gives the Doppler shift:

    τ = (t_up + t_down)/2,    f_D = |k|(t_down − t_up)/2.

Two crooked rulers, bent in opposite directions, give the right length on average, and the disagreement between them measures the bend. This is the idea behind the triangular modulation of many FMCW radars (Chapter 12).

**Example 6.21** (Up and down chirps). An echo at a delay of 3.0 μs with a Doppler shift of 50 kHz is compressed with the up-chirp and, separately, with the down-chirp `s*`:

@@OUT 6.21@@

The up-chirp places the target 0.5 μs early, the down-chirp 0.5 μs late. The mean returns the true 3.0000 μs (449.69 m), and the half-difference times `k` returns 50.00 kHz: range and Doppler from one pair of pulses. The ridge-tilt bias pulls both peaks towards the true delay, so it cancels in the mean. It shortens the half-difference by 30 ps, which lowers the Doppler estimate by `kδ = 3 Hz`, invisible at this precision.

The method has a weakness. With two targets, each chirp produces two peaks, and the processor must decide which up-chirp peak belongs to which down-chirp peak. The wrong pairing gives two *ghost* targets at plausible ranges and speeds. A third chirp of a different slope, or a tracker, is needed to reject them.

#### Exercises

**Exercise 6.20.** Derive the down-chirp's peak shift `+f_D/|k|` by completing the square in `−π|k|t² + 2πf_D t`.

<details><summary>Answer</summary>

`−π|k|t² + 2πf_D t = −π|k|(t − f_D/|k|)² + πf_D²/|k|`. The Doppler-shifted down-chirp is the down-chirp *delayed* by `f_D/|k|`, so its compressed peak appears `f_D/|k|` late. Example 6.21 measures 3.5000 μs for a true 3.0000 μs and `f_D/|k| = 0.5 μs`.

</details>

**Exercise 6.21.** Two targets give up-chirp peaks at `t₁, t₂` and down-chirp peaks at `t₃, t₄`. How many target hypotheses are there, and which are physically suspicious?

<details><summary>Answer</summary>

Each up-chirp peak can pair with either down-chirp peak: four combinations, of which two are real and two are ghosts. A pairing is suspicious if it implies an implausible speed (`f_D` beyond the fastest expected target) or a negative delay. Otherwise a third waveform or the track history must decide, because a single up/down pair cannot.

</details>

### 6.4.3 Stretch Processing

A chirp of 1 GHz gives 15 cm of range resolution, and its matched filter needs complex samples at more than 1 GHz. For targets confined to a short range window, such as a ship being imaged, a missile's warhead region or a SAR scene, there is a cheaper way. Stretch processing (Caputi 1971) mixes the echo with a copy of the chirp *before* the ADC, and range becomes frequency.

#### Dechirp on Receive

Multiply the echo `s(t − τ)` by the conjugate of the reference chirp `s(t)` in the analogue mixer:

    s(t − τ) s*(t) = exp(iπk[(t − τ)² − t²]) = exp(−i2πkτ t + iπkτ²).

The quadratic phases cancel and leave a pure tone, the *beat*, at frequency `−kτ`. An echo that lags the reference by `τ` is always `kτ` lower in frequency than the reference, so their difference is a constant. This is the same cancellation as in the zero-Doppler cut of [§6.2.1](#621-the-compressed-pulse), now done before sampling instead of inside the correlator. The beat frequency is proportional to the delay, and an FFT of the beat signal is a range profile, with the frequency `f` mapped to range by `R = −cf/(2k)`.

The course function `stretch_beat_signal(delays, amplitudes, bandwidth, duration, sample_rate)` produces the mixer output for echoes at given delays, sampled at the low ADC rate, and `stretch_range_profile(beat, sample_rate, chirp_rate)` takes the FFT and converts frequency to range.

A musical picture: two singers perform the same rising glissando, one starting a beat late. At every instant the late singer is a fixed interval below the early one, and the listener hears a steady difference tone whose pitch tells how late the second singer started.

**Example 6.22** (Stretch processing of two echoes). The worked example's chirp returns echoes from 200 and 600 ns (amplitudes 1 and 0.5). The beat signal is sampled at only 250 kHz, 25 samples over the 100 μs pulse:

@@OUT 6.22@@

The beats are −20 and −60 kHz. The FFT's bins are `1/T = 10 kHz` apart, which in range is `c/(2kT) = c/(2B) = 14.99 m`: exactly the matched filter's resolution. Both tones fall on bins, so the peaks are at `cτ/2` to the micrometre, with heights equal to amplitude times the number of samples. The matched filter for this chirp needed 4000 samples at 40 MHz; the stretch processor needs 25 at 250 kHz, a rate 1/40 of the bandwidth.

#### Resolution and ADC Rate

Why is the resolution unchanged? A tone that lasts `T` can be told apart from another tone only if their frequencies differ by about `1/T`. Two echoes `Δτ` apart give beats `kΔτ` apart, so they are resolved when `kΔτ ≥ 1/T`, that is `Δτ ≥ 1/(kT) = 1/B`: the same `c/(2B)` in range. The bandwidth was not lost; it was transformed. The matched filter resolved delays in the time domain over a band `B`; the stretch processor resolves the same delays in the frequency domain over a time `T`. Time and frequency have traded places, which is why the technique is also called a time-transformation.

The ADC rate is what changes. A range window of depth `ΔR` spans delays `2ΔR/c`, and so beats over a band

    B_beat = k · 2ΔR/c,

which for a short window is far less than `B`. In practice the reference chirp is timed to the window's centre `R_c`, so that the beats run from `−B_beat/2` to `+B_beat/2` and a complex ADC slightly faster than `B_beat` holds them all. The price is the window: echoes from outside it produce beats beyond the ADC's band and are aliased or filtered away. Stretch processing is a zoom lens, not a wide-angle one.

**Example 6.23** (A 1 GHz sweep through a 12.5 MHz ADC). A high-resolution radar sweeps 1 GHz in 100 μs and images a window 150 m deep, with the reference timed to the window's centre. The program checks the beat at the window's far edge and resolves two echoes two range bins apart:

@@OUT 6.23@@

The beats span ±5.0035 MHz, a band of 10.0069 MHz, so a 12.5 MHz complex ADC suffices, with 1250 samples per pulse. The matched filter would need more than 1 GHz and 100,000 samples. The range bins are 14.99 cm, and two echoes 30 cm apart appear as two clean peaks on their own bins, with the bin between them 48 dB down. The same chirp, the same resolution, an ADC 80 times slower.

#### Residual Video Phase and the Window Edges

The dechirp formula has two features the simple picture ignores.

The first is the term `iπkτ²`, the *residual video phase* (RVP). Each beat tone carries a phase that depends on the square of its delay. A range profile that keeps only magnitudes does not see it. Coherent processing does: in SAR or in Doppler processing the phase of each range bin is followed from pulse to pulse, and a range-dependent phase error that changes as the target's range changes corrupts it. Since the beat frequency is `f = −kτ`, the RVP is `πkτ² = πf²/k`, a known function of frequency, and it can be removed after the FFT by multiplying each bin by `exp(−iπf²/k)`. SAR processors do this routinely (Cumming and Wong 2005).

The second is the overlap. The echo at delay `τ` overlaps the reference only for `T − τ` (for `0 < τ < T`), so its tone is shorter than `T`, and its frequency resolution coarsens to `1/(T − τ)`. Echoes near the edges of a deep window are resolved less well than those near the reference. The fix is to make the reference longer than the transmitted pulse by the window's delay spread, so that every echo lies wholly inside it.

**Example 6.24** (Residual video phase and the shortened tone). Two echoes of the worked example's chirp, at 0.6 μs and 15 μs, are dechirped with a 5 MHz ADC. The program measures the phase of each tone after removing its frequency, and the 3-dB width of each range peak from a finely zero-padded FFT:

@@OUT 6.24@@

The measured phases are `πkτ²`, reduced modulo `2π`: 0.1131 rad at 0.6 μs, and 70.69 rad, or `22.5π`, at 15 μs. A small change of delay changes the second by many radians, which is why the RVP must be removed before coherent processing. The widths follow `0.886 c/(2k(T − τ))`: 13.36 m for the near echo, 15.62 m for the far one, whose tone lasts only 85 μs. Their ratio, 1.169, is `(T − 0.6 μs)/(T − 15 μs)`.

#### Exercises

**Exercise 6.22.** Stretch processing with `k = 5 × 10¹¹ Hz/s` covers a range window of 300 m, with the reference timed to the window's near edge. What beat bandwidth must the ADC handle?

<details><summary>Answer</summary>

`B_beat = k · 2ΔR/c = 5 × 10¹¹ × 600/c = 1.0007 MHz`. The program dechirps an echo from 300 m and measures exactly this frequency. A matched filter for this 10 MHz chirp would need ten times the sample rate.

</details>

**Exercise 6.23.** In Example 6.23, what is the residual video phase of an echo at the window's edge, 75 m from the reference? At 7.5 m? Must it be corrected?

<details><summary>Answer</summary>

`τ = 2 × 75/c = 0.5 μs` and `πkτ² = 7.8649 rad = 450.6°`. At 7.5 m it is `4.51°`, a hundred times smaller since it grows as the square of the offset. Across the window the RVP varies by more than a full turn, so for coherent processing (Doppler or SAR) it must be removed, by multiplying each range bin by `exp(−iπf²/k)`. For a magnitude-only range profile it does no harm.

</details>

**Exercise 6.24.** An FMCW radar transmits a chirp continuously and mixes the echo with the transmitted signal. Explain how this is stretch processing, and what plays the role of the range window.

<details><summary>Answer</summary>

The transmitted signal *is* the reference chirp, so the mixer output is the dechirped beat `−kτ`, a tone whose frequency is proportional to range: exactly stretch processing with the reference timed to zero range. The window is set by the ADC: beats up to its bandwidth `B_ADC` correspond to ranges up to `c B_ADC/(2k)`, and the anti-aliasing filter before the ADC rejects echoes from farther away. Chapter 12 develops this radar.

</details>

## Further reading

- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill, 2001.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., McGraw-Hill, 2014.
- M. A. Richards, J. A. Scheer and W. A. Holm (eds.), *Principles of Modern Radar: Basic Principles*, SciTech, 2010.
- N. Levanon and E. Mozeson, *Radar Signals*, Wiley, 2004.
- C. E. Cook and M. Bernfeld, *Radar Signals: An Introduction to Theory and Application*, Academic Press, 1967.
- J. R. Klauder, A. C. Price, S. Darlington and W. J. Albersheim, *The theory and design of chirp radars*, Bell System Technical Journal, 1960.
- W. J. Caputi, *Stretch: a time-transformation technique*, IEEE Transactions on Aerospace and Electronic Systems, 1971.
- T. T. Taylor, *Design of line-source antennas for narrow beamwidth and low side lobes*, IRE Transactions on Antennas and Propagation, 1955.
- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proceedings of the IEEE, 1978.
- I. G. Cumming and F. H. Wong, *Digital Processing of Synthetic Aperture Radar Data*, Artech House, 2005.
