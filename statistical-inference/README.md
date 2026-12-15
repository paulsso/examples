# Statistical Inference for Physics and Signals

A course in probability and statistical inference taught through the measurements of two sister courses: every idea meets a quantum measurement (photon counts, spin and qubit statistics, tomography, Bell tests) and a radar decision (detection, CFAR, range and Doppler estimation, tracking). Each chapter derives its results, checks them against closed forms and Monte Carlo, and shows where the naive estimator, interval or test misleads, with an illustrative Python notebook per chapter and every quoted number checked by a program.

Two data sets run through the course, regenerated from fixed seeds in every
chapter: a spin-½ experiment (shots in chosen bases, photon counts, a Rabi
scan) and a pulse-Doppler radar's returns (receiver noise, Swerling targets,
clutter, a tracked aircraft). The first chapters build the distributions
behind both, Born's rule and the Rayleigh envelope among them; the limit
theorems and Monte Carlo say how far averages and simulations can be
trusted, out to a false-alarm probability of 10⁻⁶. The middle chapters
estimate (maximum likelihood, the Cramér–Rao bound), decide (Neyman–Pearson,
CFAR, the significance of a Bell violation) and quantify uncertainty
(confidence intervals, the bootstrap, Bayesian posteriors). The last two fit
models and spectra and then do it all online: the Kalman filter and the
sequential probability ratio test. One module, `statkit.py`, implements each
method on four shared abstract base classes; the chapter notebooks import it
and turn it into plots and experiments.

## Chapters

1. **Probability, Random Variables and Born's Rule** — the axioms, conditioning and Bayes, change of variables; Born's rule as a distribution; I/Q Gaussians to the Rayleigh envelope and exponential power
2. **The Distributions of Counting and Noise** — binomial, Poisson, Bose–Einstein, χ², Rice, Gamma and Weibull; shot noise and sub- and super-Poissonian light; Swerling targets; M-of-N
3. **Limit Theorems** — the law of large numbers, the central limit theorem and Berry–Esseen; where the CLT fails in the tail; Chernoff and Bahadur–Rao bounds for detection
4. **Monte Carlo and Sampling** — inverse transform, rejection and Box–Muller; the 1/√N error; importance sampling for P_fa = 10⁻⁶; Markov-chain autocorrelation and effective sample size
5. **Descriptive Statistics, Order Statistics and the Empirical Distribution** — robust statistics, the ECDF and the DKW band, order statistics and OS-CFAR, kernel density estimates
6. **Point Estimation and Maximum Likelihood** — bias, variance and MSE; moments versus MLE for Rayleigh, Weibull and K clutter; qubit tomography and why linear inversion gives unphysical states
7. **Fisher Information and the Cramér–Rao Bound** — efficient estimators; time-delay and frequency bounds; the threshold effect; the standard quantum limit against the Heisenberg limit
8. **Hypothesis Testing and Detection** — Neyman–Pearson, ROC curves, p-values and power; Albersheim and Marcum Q; CA-CFAR; the significance of a CHSH violation and the look-elsewhere effect
9. **Confidence Intervals and Resampling** — pivots; Wald, Wilson and Clopper–Pearson coverage; profile-likelihood intervals for on–off counting; the bootstrap and when it fails
10. **Bayesian Inference** — conjugate priors, Jeffreys priors, credible versus confidence intervals; a Rabi frequency's posterior; Metropolis–Hastings and its diagnostics
11. **Least Squares, Model Fitting and Spectral Estimation** — Gauss–Markov, weighted least squares and χ² goodness of fit; fitting Rabi oscillations; the periodogram, Bartlett and Welch, the clutter Doppler spectrum
12. **Sequential Inference: The Kalman Filter and Sequential Tests** — the Kalman filter as recursive Bayes; NEES and NIS consistency; Wald's SPRT and its expected sample size; sequential updating of a qubit state

[DOCUMENTATION.md](DOCUMENTATION.md) describes what each notebook shows and
documents every function and class of `statkit.py`, with its conventions and
the numbers to expect. [THEORY.md](THEORY.md) is the companion text: the
derivations, worked examples, exercises with answers and test sketches. The
notebooks are in [`notebooks/`](notebooks/).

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
`notebooks/`; each notebook finds `statkit.py` in its parent directory.
Every simulation is seeded, so a rerun gives the same figures.

## Layout

| File | Purpose |
|---|---|
| `statkit.py` | The shared module: the `Distribution`, `Estimator`, `Test` and `IntervalMethod` base classes, then one block of functions and classes per chapter |
| `notebooks/chNN-*.ipynb` | One notebook per chapter: plots, parameter sweeps and small simulations (committed without outputs) |
| `THEORY.md` | Companion: theory, worked examples, exercises with answers, test sketches |
| `theory_examples.py` | Checks every number THEORY.md quotes through `statkit.py`, against independent reference implementations (`make theory`) |
| `DOCUMENTATION.md` | What each notebook shows; every function and class of `statkit.py` |
| `Makefile` | `run`, `theory`, `deps`, `book-check`, `clean` |
| `requirements.txt` | numpy, scipy, matplotlib, jupyter, nbconvert, ipykernel |

## Sibling courses

- [`quantum-mechanics/`](../quantum-mechanics/) supplies the quantum data:
  photons and the photoelectric effect (its Chapter 1), two-level systems and Rabi oscillations
  (Chapter 7), spin measurements (Chapter 8) and the CHSH inequality
  (Chapter 12). Here they become distributions to sample, parameters to
  estimate and hypotheses to test.
- [`radar-engineering/`](../radar-engineering/) supplies the radar data:
  Swerling targets (its Chapter 3), noise and detection (Chapter 4), the
  matched filter (Chapter 5), Doppler processing (Chapter 8), CFAR
  (Chapter 9) and tracking (Chapter 11). This course derives the statistics
  those chapters use.
- [`computational-physics/`](../computational-physics/) covers the
  numerical methods underneath: floating point, linear algebra and seeded
  Monte Carlo.
- [`python-audio/`](../python-audio/) does the FFT, windows and leakage at
  audio rates, the background to Chapter 11's spectral estimation.
- [`quantum-field-dynamics/`](../quantum-field-dynamics/) runs Metropolis
  Monte Carlo on lattice fields (its Chapter 12), where Chapter 4's autocorrelation times
  decide how many sweeps are worth keeping.
