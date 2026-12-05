# Course spec: radar-engineering

## The course
- **Directory:** `radar-engineering`
- **Title:** Radar Engineering: From the Radar Equation to Synthetic Aperture Radar (THEORY.md: "Radar Engineering: From the Radar Equation to Synthetic Aperture Radar — Theory Companion")
- **Summary:** A course in radar engineering, from the radar equation to synthetic aperture imaging: antennas and propagation, radar cross section, noise and detection theory, the matched filter and pulse compression, the ambiguity function, Doppler processing, CFAR, phased arrays, tracking, FMCW and SAR, each chapter with an illustrative Python notebook and every quoted number checked by a program.
- **Language and tooling:** Python 3.10+, NumPy, SciPy (theory); matplotlib + Jupyter (notebooks). Notebook course: shared module `radar.py`, notebooks `notebooks/chNN-<slug>.ipynb`.
- **Platform the numbers come from:** x86-64 Linux, Python 3.11, NumPy 2.4, SciPy 1.17 (CODATA 2022 constants via scipy.constants).
- **Reader:** A third-year undergraduate in electrical engineering or physics: signals and systems (Fourier transforms, convolution, sampling), probability (Gaussian and Rayleigh densities), basic electromagnetics, and Python with NumPy.
- **Site track:** Physics & signals; short = "Radar engineering", lang = "Python · Jupyter"
- **Sibling courses to cross-reference:** python-audio (FFT, windows and leakage, filters, the STFT: the same signal processing at audio rates), computational-physics (numerical methods), algorithms (where useful)
- **The thread through the course:** One transmitted waveform followed from antenna to track: the radar equation sets the signal-to-noise budget, detection theory turns it into probabilities, the matched filter and pulse compression trade bandwidth for resolution, Doppler and array processing separate targets in velocity and angle, CFAR keeps the false-alarm rate constant, and tracking and SAR turn detections into trajectories and images. The module simulates each stage at complex baseband and checks it against the closed form.
- **Course-specific rules:** Engineering units: SI and dB, with the dB convention stated (10 log₁₀ for power, 20 log₁₀ for amplitude). Reference temperature T₀ = 290 K. Simulations are at complex baseband, seeded, and small enough that the whole `make theory` runs in under 30 s.

## Chapters

### Chapter 1 — Radar Fundamentals: Echoes, Range and the Radar Equation
- Anchor: `#chapter-1--radar-fundamentals-echoes-range-and-the-radar-equation`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Two-way delay R = cτ/2; unambiguous range c/(2·PRF) (1 kHz → 149.9 km); range resolution cτ/2 for a simple pulse (1 μs → 150 m); the monostatic radar equation SNR = P_t G² λ² σ / ((4π)³ R⁴ k T₀ B F L) derived from power density, effective aperture and noise; the R⁴ law (doubling range costs 12 dB); a worked link budget in dB checked against the linear form; maximum detection range for a required SNR. Where intuition fails: the echo falls as R⁻⁴, not R⁻²; and a longer pulse improves detection without hurting resolution only with pulse compression (Chapter 6).

### Chapter 2 — Antennas and Propagation
- Anchor: `#chapter-2--antennas-and-propagation`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Gain, directivity and effective aperture G = 4πA_e/λ²; the far-field pattern of a uniform line aperture as a Fourier transform: half-power beamwidth 0.886 λ/D, first sidelobe −13.26 dB; circular aperture 1.029 λ/D and −17.57 dB; tapering trades beamwidth for sidelobes; propagation: the 4/3-Earth radar horizon d ≈ √(2kR_e h) (≈ 4.12√h km for h in m), multipath lobing over a flat earth F = 2|sin(2π h_t h_r/(λR))| with nulls and the R⁻⁸ regime below the first lobe, atmospheric attenuation as a two-way loss. Where intuition fails: a ground-based radar sees low targets through lobes and nulls, not uniformly.

### Chapter 3 — Targets and Radar Cross Section
- Anchor: `#chapter-3--targets-and-radar-cross-section`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Definition of RCS; the conducting sphere computed exactly by the Mie series (spherical Bessel functions) across the Rayleigh (σ/πa² ≈ 9(ka)⁴), resonance and optical (σ → πa²) regions; flat plate at normal incidence 4πA²/λ², trihedral corner reflector 4πa⁴/(3λ²), dBsm; fluctuating targets: Swerling 0–4 models (exponential and chi-square with 4 degrees of freedom) and the extra SNR they demand. Where intuition fails: in the resonance region a sphere's RCS oscillates around and exceeds πa²; tiny targets vanish as λ⁻⁴.

### Chapter 4 — Noise and Detection
- Anchor: `#chapter-4--noise-and-detection`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Thermal noise k T₀ B (−173.98 dBm/Hz at 290 K), noise figure and cascaded noise (Friis), the envelope of noise (Rayleigh) and of signal plus noise (Rician); the Neyman–Pearson threshold: P_fa = exp(−T²/(2σ²)) for the envelope; P_d via the Marcum Q function; the single-pulse SNR for P_d = 0.9, P_fa = 10⁻⁶ (≈ 13.2 dB, Marcum) against Albersheim's approximation (A + 0.12AB + 1.7B with A = ln(0.62/P_fa), B = ln(P_d/(1−P_d))); coherent vs noncoherent integration gain. Check P_fa and P_d by seeded Monte Carlo. Where intuition fails: lowering P_fa by orders of magnitude costs only a few dB of SNR.

### Chapter 5 — The Matched Filter
- Anchor: `#chapter-5--the-matched-filter`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Derivation via Cauchy–Schwarz: the filter h(t) = s*(−t) maximizes output SNR to 2E/N₀ regardless of waveform shape; the output is the waveform's autocorrelation; mismatch loss of practical filters (rectangular pulse with an ideal low-pass or RC filter: the optimum Bτ and its loss, ~0.9 dB for RC), sampling and straddle loss; range resolution set by bandwidth, not pulse length. Where intuition fails: detection depends on pulse energy, not peak power or shape.

### Chapter 6 — Pulse Compression with Linear FM
- Anchor: `#chapter-6--pulse-compression-with-linear-fm`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Linear FM (chirp) s(t) = exp(iπ k t²), instantaneous frequency, time–bandwidth product and compression ratio BT; compressed pulse width ~1/B and the sinc-like response with first sidelobe ≈ −13.2 dB for large BT; windowing (Hamming ≈ −42.7 dB peak sidelobe with a mainlobe widening and an SNR loss of ~1.34 dB); range–Doppler coupling Δt = f_d/k; stretch processing. Check by FFT-based compression. Where intuition fails: windowing lowers sidelobes but costs SNR and resolution — there is no free lunch.

### Chapter 7 — The Ambiguity Function
- Anchor: `#chapter-7--the-ambiguity-function`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Definition χ(τ, f_d) = ∫ s(t) s*(t − τ) e^{i2π f_d t} dt; properties: peak at the origin |χ(0,0)| = E, the volume theorem (total volume fixed: ambiguity can be moved, not removed); the simple pulse (triangle in delay, sinc in Doppler), the LFM ridge (shear), phase codes: Barker 13 with peak sidelobe 1/13 (−22.28 dB) and its Doppler sensitivity; pulse trains and their ambiguity (range–Doppler ambiguities at multiples of PRI and PRF). Check the volume theorem numerically. Where intuition fails: no waveform can be sharp in both delay and Doppler everywhere.

### Chapter 8 — Doppler Processing
- Anchor: `#chapter-8--doppler-processing`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Doppler shift f_d = 2v/λ (10 GHz, 30 m/s → 2.0 kHz); slow-time sampling and Doppler ambiguity (blind speeds v_b = nλ·PRF/2); MTI: the two-pulse canceller |H(f)| = 2|sin(π f/PRF)| and the three-pulse canceller, improvement factor; pulse-Doppler processing: range–Doppler maps by FFT over slow time, Doppler resolution PRF/N; staggered PRFs and the Chinese-remainder idea for resolving ambiguities. Where intuition fails: a fast target can appear stationary (blind speed) and a slow PRF folds high speeds.

### Chapter 9 — CFAR Detection and Clutter
- Anchor: `#chapter-9--cfar-detection-and-clutter`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Why fixed thresholds fail in varying noise and clutter; cell-averaging CFAR for square-law detection in exponential noise: P_fa = (1 + α/N)^(−N), so α = N(P_fa^{−1/N} − 1) (N = 16, P_fa = 10⁻⁶: α ≈ 21.94, i.e. 13.41 dB) — check by Monte Carlo; CFAR loss vs N; guard cells; ordered-statistic CFAR robustness to interfering targets; clutter: area and volume clutter, σ⁰, Weibull and K-distributed sea clutter with heavier tails than Rayleigh. Where intuition fails: a CFAR with few reference cells loses several dB; neighbouring targets mask each other in CA-CFAR.

### Chapter 10 — Phased Arrays and Beamforming
- Anchor: `#chapter-10--phased-arrays-and-beamforming`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Array factor of a uniform linear array AF(θ) = sin(Nψ/2)/(N sin(ψ/2)), ψ = kd(sin θ − sin θ₀); steering by phase shifts; beamwidth ≈ 0.886λ/(Nd cos θ₀) (scan broadening); grating lobes and the condition d ≤ λ/(1 + |sin θ₀|); sidelobes and amplitude tapers (Taylor); element pattern and scan loss; monopulse angle estimation (sum and difference beams); adaptive beamforming: MVDR (Capon) weights w ∝ R⁻¹a and nulling a jammer, checked by simulation. Where intuition fails: element spacing above λ/2 creates copies of the main beam.

### Chapter 11 — Tracking
- Anchor: `#chapter-11--tracking`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): From detections to tracks: the α–β filter and its steady-state relation to the Kalman filter (Kalata: β = α²/(2 − α) for the optimal pair), the constant-velocity Kalman filter (predict/update, innovation covariance), steady-state gain from the Riccati equation, gating with a chi-square threshold (2 dof, 99 %: 9.21), nearest-neighbour association, track initiation (M-of-N); check the filter's error covariance against Monte Carlo with a seeded trajectory. Where intuition fails: a filter tuned for a smooth target lags a manoeuvre; too-small process noise makes it ignore measurements.

### Chapter 12 — FMCW Radar and Synthetic Aperture Radar
- Anchor: `#chapter-12--fmcw-radar-and-synthetic-aperture-radar`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): FMCW: beat frequency f_b = 2RB/(cT), range resolution c/(2B) (77 GHz automotive, 4 GHz sweep: 3.75 cm), range–Doppler FFT processing of a chirp sequence, maximum unambiguous velocity; SAR: synthetic aperture length, azimuth resolution D/2 independent of range and wavelength (derived from the Doppler bandwidth), the range–Doppler image formation algorithm on a simulated point-target scene, range migration. Where intuition fails: a SAR image gets sharper with a smaller antenna.

