"""statkit — the shared code of the Statistical Inference for Physics and Signals course.

The notebooks import this module, and theory_examples.py checks every number
it produces against an independent value. Four abstract base classes are
reused across the chapters:

- ``Distribution``: a probability law (pdf/logpdf or pmf, cdf, sampling, moments);
- ``Estimator``: data -> estimate of a parameter, with the Fisher information;
- ``Test``: a test statistic, a threshold for a false-alarm probability, a decision;
- ``IntervalMethod``: data -> a confidence (or credible) interval at a level.

Concrete radar and quantum cases (Rayleigh noise, Swerling targets, Born-rule
outcomes, CFAR, CHSH, …) are subclasses. Every random function takes a
``numpy.random.Generator`` so results are reproducible.
"""

from __future__ import annotations

from abc import ABC, abstractmethod

import numpy as np


class Distribution(ABC):
    """A univariate probability law. Continuous laws implement ``pdf``;
    discrete ones implement ``pmf`` (and ``pdf`` returns the pmf)."""

    @abstractmethod
    def pdf(self, x):
        """Density (or mass) at x, vectorized."""

    def logpdf(self, x):
        with np.errstate(divide="ignore"):
            return np.log(self.pdf(x))

    @abstractmethod
    def cdf(self, x):
        """P(X <= x), vectorized."""

    def sf(self, x):
        """Survival function P(X > x); override where 1 - cdf loses digits."""
        return 1.0 - self.cdf(x)

    @abstractmethod
    def sample(self, rng: np.random.Generator, n: int) -> np.ndarray:
        """n independent draws."""

    @abstractmethod
    def mean(self) -> float: ...

    @abstractmethod
    def var(self) -> float: ...

    def std(self) -> float:
        return float(np.sqrt(self.var()))


class Estimator(ABC):
    """Maps a data set to an estimate of a (scalar or vector) parameter."""

    @abstractmethod
    def fit(self, data):
        """The estimate computed from ``data``."""

    def fisher(self, theta, n: int):
        """Fisher information of n observations at ``theta`` (if known)."""
        raise NotImplementedError


class Test(ABC):
    """A binary test: decide H1 when statistic(data) > threshold(p_fa)."""

    @abstractmethod
    def statistic(self, data) -> float: ...

    @abstractmethod
    def threshold(self, p_fa: float) -> float:
        """The threshold whose false-alarm (type I error) probability is p_fa."""

    def decide(self, data, p_fa: float) -> bool:
        return bool(self.statistic(data) > self.threshold(p_fa))


class IntervalMethod(ABC):
    """Maps data to an interval with nominal coverage ``level``."""

    @abstractmethod
    def interval(self, data, level: float = 0.95) -> tuple[float, float]: ...
