# Radar Engineering: From the Radar Equation to Synthetic Aperture Radar

A course in radar engineering, from the radar equation to synthetic aperture imaging: antennas and propagation, radar cross section, noise and detection theory, the matched filter and pulse compression, the ambiguity function, Doppler processing, CFAR, phased arrays, tracking, FMCW and SAR, each chapter with an illustrative Python notebook and every quoted number checked by a program.

The course follows one transmitted waveform from antenna to track. The
radar equation sets the signal-to-noise budget, detection theory turns it
into probabilities, the matched filter and pulse compression trade
bandwidth for resolution, Doppler and array processing separate targets in
velocity and angle, CFAR keeps the false-alarm rate constant, and tracking
and SAR turn detections into trajectories and images. One module,
`radar.py`, simulates each stage at complex baseband and checks it against
the closed form; the chapter notebooks import it and turn it into plots and
experiments.

## Chapters

1. **Radar Fundamentals: Echoes, Range and the Radar Equation** — delay and range, unambiguous range, the R⁴ law, dB link budgets, second-time-around echoes
2. **Antennas and Propagation** — aperture patterns as Fourier transforms, tapers, the radar horizon, multipath lobing, attenuation
3. **Targets and Radar Cross Section** — the Mie series of a sphere, plates and corner reflectors, Swerling fluctuating targets
4. **Noise and Detection** — kTB and Friis, Rayleigh and Rice, Neyman–Pearson, Marcum Q, Albersheim, integration gain
5. **The Matched Filter** — Cauchy–Schwarz and 2E/N₀, autocorrelation, mismatch and straddle loss
6. **Pulse Compression with Linear FM** — chirps, compression ratio, weighting and its price, range–Doppler coupling, stretch processing
7. **The Ambiguity Function** — the volume theorem, pulses, chirps, Barker codes and pulse trains
8. **Doppler Processing** — slow time, blind speeds, MTI cancellers, range–Doppler maps, staggered PRFs
9. **CFAR Detection and Clutter** — CA- and OS-CFAR, CFAR loss, masking, surface clutter, Weibull and K tails
10. **Phased Arrays and Beamforming** — array factors, scan broadening, grating lobes, Taylor tapers, monopulse, MVDR nulling
11. **Tracking** — Kalman and α–β filters, Kalata's tracking index, gating, association, M-of-N confirmation
12. **FMCW Radar and Synthetic Aperture Radar** — beat frequencies, chirp-sequence range–Doppler maps, SAR resolution D/2, range migration, the range–Doppler algorithm

[DOCUMENTATION.md](DOCUMENTATION.md) describes what each notebook shows and
documents every function of `radar.py`, with its units and the numbers to
expect. [THEORY.md](THEORY.md) is the companion text: the derivations,
worked examples, exercises with answers and test sketches. The notebooks
are in [`notebooks/`](notebooks/).

## Running

Requires Python 3.10+ with NumPy, SciPy, matplotlib and Jupyter
(`make deps` installs them from `requirements.txt`).

```bash
make deps     # python3 -m pip install -r requirements.txt
make run      # execute all twelve notebooks into out/ (nbconvert)
make theory   # THEORY.md's worked examples and exercise answers, self-checking (no Jupyter)
make clean    # remove out/ and caches
```

To work interactively, start `jupyter lab` (or `jupyter notebook`) in
`notebooks/`; each notebook finds `radar.py` in its parent directory. Every
simulation is seeded, so a rerun gives the same figures.

## Layout

| File | Purpose |
|---|---|
| `radar.py` | The shared module: constants, dB and noise helpers, then one block of functions per chapter |
| `notebooks/chNN-*.ipynb` | One notebook per chapter: plots, parameter sweeps and small simulations (committed without outputs) |
| `THEORY.md` | Companion: theory, worked examples, exercises with answers, test sketches |
| `theory_examples.py` | Checks every number THEORY.md quotes through `radar.py` (`make theory`) |
| `DOCUMENTATION.md` | What each notebook shows; every function of `radar.py` |
| `Makefile` | `run`, `theory`, `deps`, `clean` |
| `requirements.txt` | numpy, scipy, matplotlib, jupyter, nbconvert, ipykernel |

## Sibling courses

- [`python-audio/`](../python-audio/) does the same signal processing at
  audio rates: the FFT, windows and leakage (Chapters 2, 6 and 10 here),
  phase as the integral of frequency (the chirp), comb filters (the MTI
  canceller), the STFT and its uncertainty (the ambiguity function) and a
  median-based spectral gate (an OS-CFAR).
- [`computational-physics/`](../computational-physics/) covers the
  numerical methods underneath: floating point, linear algebra and
  eigenvalues, integrators and seeded Monte Carlo, each checked against an
  exact result, the same discipline as `theory_examples.py` here.
