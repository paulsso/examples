# Statistical Inference for Physics and Signals — Theory Companion

[DOCUMENTATION.md](DOCUMENTATION.md) explains what each chapter's notebook
explores and what every function of [`statkit.py`](statkit.py) computes. This
companion explains **why**: the derivations behind each result, the closed
forms and second methods the numerics are checked against, and the places
where a naive estimator, interval or test misleads. Each chapter has four
parts: *Theory*, *Worked example*, *Exercises* (with answers) and *Test
sketch*.

The reader knows calculus, linear algebra and Python with NumPy, and has met
(or is meeting) the [quantum-mechanics](../quantum-mechanics/THEORY.md) and
[radar-engineering](../radar-engineering/THEORY.md) courses. No statistics is
assumed. Two data sets run through the course, regenerated from fixed seeds
in every chapter: a spin-½ experiment (shots in chosen bases, photon counts,
a Rabi scan) and a pulse-Doppler radar's returns (receiver noise, Swerling
targets, clutter, a tracked aircraft). Each chapter asks a new question of
the same data.

Every number below is printed and checked by
[`theory_examples.py`](theory_examples.py), which uses the same module the
notebooks in [`notebooks/`](notebooks/) import:

```bash
make theory     # runs theory_examples.py: NumPy and SciPy only, no Jupyter
```

<!-- SCORECARD -->

Platform for every number: x86-64 Linux, Python 3.13, NumPy 2.x, SciPy 1.15+.
Every random number comes from a seeded `numpy.random.default_rng`. Monte
Carlo results are asserted against their closed forms within a stated
number of standard errors, never to their last digit, and results are
printed to at most about eight significant digits so they do not depend on
the linear-algebra library.

`statkit.py` is built on four abstract base classes that the chapters
share:

| Class | Interface | Used for |
|---|---|---|
| `Distribution` | `pdf`, `logpdf`, `cdf`, `sf`, `sample(rng, n)`, `mean`, `var` | noise and target laws, Born-rule outcomes, sampling distributions |
| `Estimator` | `fit(data)`, `fisher(theta, n)` | moments, maximum likelihood, posterior means |
| `Test` | `statistic(data)`, `threshold(p_fa)`, `decide(data, p_fa)` | Neyman–Pearson detectors, CFAR, Bell tests, sequential tests |
| `IntervalMethod` | `interval(data, level)` | Wald, Wilson, Clopper–Pearson, profile likelihood, bootstrap, credible intervals |

Each chapter's *Test sketch* is a set of assertions that runs as written,
from this directory, after

```python
import math
import numpy as np
from scipy import special, stats, optimize
import statkit as sk
```

## Table of Contents

1. [Probability, Random Variables and Born's Rule](#chapter-1--probability-random-variables-and-borns-rule)
2. [The Distributions of Counting and Noise](#chapter-2--the-distributions-of-counting-and-noise)
3. [Limit Theorems](#chapter-3--limit-theorems)
4. [Monte Carlo and Sampling](#chapter-4--monte-carlo-and-sampling)
5. [Descriptive Statistics, Order Statistics and the Empirical Distribution](#chapter-5--descriptive-statistics-order-statistics-and-the-empirical-distribution)
6. [Point Estimation and Maximum Likelihood](#chapter-6--point-estimation-and-maximum-likelihood)
7. [Fisher Information and the Cramér–Rao Bound](#chapter-7--fisher-information-and-the-cramérrao-bound)
8. [Hypothesis Testing and Detection](#chapter-8--hypothesis-testing-and-detection)
9. [Confidence Intervals and Resampling](#chapter-9--confidence-intervals-and-resampling)
10. [Bayesian Inference](#chapter-10--bayesian-inference)
11. [Least Squares, Model Fitting and Spectral Estimation](#chapter-11--least-squares-model-fitting-and-spectral-estimation)
12. [Sequential Inference: The Kalman Filter and Sequential Tests](#chapter-12--sequential-inference-the-kalman-filter-and-sequential-tests)
13. [Further reading](#further-reading)

---

## Chapter 1 — Probability, Random Variables and Born's Rule

<!-- chapter 1 -->

---

## Chapter 2 — The Distributions of Counting and Noise

<!-- chapter 2 -->

---

## Chapter 3 — Limit Theorems

<!-- chapter 3 -->

---

## Chapter 4 — Monte Carlo and Sampling

<!-- chapter 4 -->

---

## Chapter 5 — Descriptive Statistics, Order Statistics and the Empirical Distribution

<!-- chapter 5 -->

---

## Chapter 6 — Point Estimation and Maximum Likelihood

<!-- chapter 6 -->

---

## Chapter 7 — Fisher Information and the Cramér–Rao Bound

<!-- chapter 7 -->

---

## Chapter 8 — Hypothesis Testing and Detection

<!-- chapter 8 -->

---

## Chapter 9 — Confidence Intervals and Resampling

<!-- chapter 9 -->

---

## Chapter 10 — Bayesian Inference

<!-- chapter 10 -->

---

## Chapter 11 — Least Squares, Model Fitting and Spectral Estimation

<!-- chapter 11 -->

---

## Chapter 12 — Sequential Inference: The Kalman Filter and Sequential Tests

<!-- chapter 12 -->

---

## Further reading

<!-- further reading -->
