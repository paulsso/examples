# Book parameters: radar-engineering (module `radar`)

- **Repository for this book:** `~/Projects/examples-wt/books-radar/` (branch
  `book-radar-engineering`). **Use this path everywhere the brief says
  `~/Projects/examples-wt/books`.**
- **Course:** `radar-engineering`, *Radar Engineering: From the Radar
  Equation to Synthetic Aperture Radar*. Module `radar.py`; notebooks in
  `radar-engineering/notebooks/`.
- **Book files:** `radar-engineering/book/NN-<slug>.md` and
  `radar-engineering/book/examples/chNN.py`.
- **Reader:** a third-year undergraduate in electrical engineering or
  physics.
  - They know signals and systems: Fourier transforms, convolution and
    sampling.
  - They know probability, including the Gaussian and Rayleigh densities,
    basic electromagnetics, and Python with NumPy.
  - They have not met radar before.
  - THEORY.md is written for an expert. Derive the steps it skips, and
    tie each result to a concrete radar: an S-band surveillance radar, a
    77 GHz automotive FMCW sensor, an X-band SAR satellite, an airport
    approach radar.
- **Units and conventions:**
  - Use SI units throughout, and give engineering figures in dB as the
    course does: dBi, dBsm, dBW, dBm, dB Hz.
  - Every dB is 10 log₁₀ of a power ratio; say so where a field or voltage
    ratio appears.
  - The reference temperature is T₀ = 290 K. Complex baseband signals use
    the sign convention THEORY.md and `radar.py` use; state it in the
    chapter where it first matters.
  - The Doppler sign is positive for a closing target, f_D = 2v_r/λ. State
    it wherever it matters.
  - SNR conventions: say whether SNR is per pulse or after integration,
    and whether it is peak or average.
  - Noise is white with two-sided spectral density N₀/2 where THEORY.md
    uses it.
- **Sister books and courses** (cite in plain text, never linked). These
  are in the same repository; read the relevant part and cite it exactly:
  - "the computational-physics book, §N.k" (`computational-physics/book/`),
    for numerical methods, floating point (Chapter 1) and linear algebra
    (Chapter 2);
  - "the python-audio course, Chapter N" (`python-audio/THEORY.md`; it has
    no book). It covers the FFT, windows and leakage (its Chapter 8),
    filters and the Z-transform (Chapter 7), and the STFT and detection
    (Chapter 9): the same signal processing at audio rates;
  - "the quantum mechanics book, §N.k" only where an analogy really helps,
    e.g. the uncertainty principle against the ambiguity function's volume
    theorem.
- **Analogies to draw on** (invent your own as well):
  - radar as shouting in a canyon and timing the echo;
  - the R⁴ law as light from a torch reflected by a mirror ball;
  - the antenna pattern as the Fourier transform of the aperture, like
    diffraction through a slit;
  - noise as hiss under a whisper;
  - the matched filter as a template, or a key fitting a lock;
  - pulse compression as a chirping bird whose song is squeezed into a
    click;
  - the ambiguity function as a bump of fixed volume that can only be
    reshaped;
  - Doppler as a passing siren's pitch;
  - blind speeds as a strobe-lit wagon wheel;
  - CFAR as judging a voice against the loudness of the room;
  - phased arrays as a stadium wave that steers by timing;
  - the Kalman filter as blending a forecast with a noisy observation;
  - SAR as a long lens synthesized by walking with a short one.
- **Canonical references** (cite only what you are sure of):
  - M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill,
    2001;
  - M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed.,
    McGraw-Hill, 2014;
  - M. A. Richards, J. A. Scheer and W. A. Holm (eds.), *Principles of
    Modern Radar: Basic Principles*, SciTech, 2010;
  - N. Levanon and E. Mozeson, *Radar Signals*, Wiley, 2004;
  - B. R. Mahafza, *Radar Systems Analysis and Design Using MATLAB*, CRC
    Press;
  - C. A. Balanis, *Antenna Theory: Analysis and Design*, 4th ed., Wiley,
    2016;
  - R. J. Mailloux, *Phased Array Antenna Handbook*, Artech House;
  - Y. Bar-Shalom, X. R. Li and T. Kirubarajan, *Estimation with
    Applications to Tracking and Navigation*, Wiley, 2001;
  - I. G. Cumming and F. H. Wong, *Digital Processing of Synthetic Aperture
    Radar Data*, Artech House, 2005;
  - the original papers in THEORY.md's Further reading.

## Chapters (exact titles; file names)
- 00-introduction.md: Introduction
- 01-radar-equation.md: Chapter 1 — Radar Fundamentals: Echoes, Range and the Radar Equation
- 02-antennas-propagation.md: Chapter 2 — Antennas and Propagation
- 03-radar-cross-section.md: Chapter 3 — Targets and Radar Cross Section
- 04-noise-detection.md: Chapter 4 — Noise and Detection
- 05-matched-filter.md: Chapter 5 — The Matched Filter
- 06-pulse-compression.md: Chapter 6 — Pulse Compression with Linear FM
- 07-ambiguity-function.md: Chapter 7 — The Ambiguity Function
- 08-doppler-processing.md: Chapter 8 — Doppler Processing
- 09-cfar-clutter.md: Chapter 9 — CFAR Detection and Clutter
- 10-phased-arrays.md: Chapter 10 — Phased Arrays and Beamforming
- 11-tracking.md: Chapter 11 — Tracking
- 12-fmcw-sar.md: Chapter 12 — FMCW Radar and Synthetic Aperture Radar
