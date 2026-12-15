"""statkit — the shared code of the Statistical Inference for Physics and Signals course.

The chapter notebooks (notebooks/chNN-*.ipynb) import this module, and
theory_examples.py checks every number THEORY.md quotes through it, against
independent reference implementations. Four abstract base classes are reused
across the chapters:

- ``Distribution``: a probability law (pdf/logpdf or pmf, cdf, sf, sampling, moments);
- ``Estimator``: data -> estimate of a parameter, with the Fisher information;
- ``Test``: a test statistic, a threshold for a false-alarm probability, a decision;
- ``IntervalMethod``: data -> a confidence (or credible) interval at a level.

Concrete radar and quantum cases (Rayleigh noise, Swerling targets, Born-rule
outcomes, CFAR, CHSH, …) are subclasses, each defined once and reused by every
chapter that needs it. Every random function takes a ``numpy.random.Generator``
and documents the order in which it draws, so results are reproducible.

Conventions used throughout:

- Radar noise is circular complex Gaussian with total power 1: ``σ² = ½`` per
  quadrature, so the envelope is ``Rayleigh(1/√2)`` and the power is
  ``Exponential(1)``. SNRs are linear power ratios unless a name ends in ``_db``.
- A false-alarm probability is ``p_fa``; a detection probability ``p_d``.
- A qubit is described by its Bloch vector ``r`` (a 3-vector, ``|r| ≤ 1``); the
  probability of "up" (+1) along the unit vector ``n`` is ``(1 + r·n)/2``.
- Levels of intervals are two-sided coverages (0.95 for a 95 % interval).

NumPy and SciPy only.
"""

from __future__ import annotations

import math
from abc import ABC, abstractmethod

import numpy as np
from scipy import optimize, signal, special, stats


# ============================================================================
#  The four abstract base classes
# ============================================================================

class Distribution(ABC):
    """A univariate probability law. Continuous laws implement ``pdf`` as the
    density; discrete ones implement it as the mass function, which ``pmf``
    also returns."""

    @abstractmethod
    def pdf(self, x):
        """Density (or mass) at x, vectorized."""

    def pmf(self, k):
        """The mass function of a discrete law (the same as ``pdf``)."""
        return self.pdf(k)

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


def _scalar(x):
    """A 0-d array as a NumPy scalar; any other array unchanged."""
    return np.asarray(x)[()]


# ============================================================================
#  Chapter 1 — Probability, Random Variables and Born's Rule
# ============================================================================

PAULI = (np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]),
         np.array([[1, 0], [0, -1]], complex))
"""The Pauli matrices (σx, σy, σz)."""


def born_probability(bloch, axis) -> float:
    """P(+1) for a spin-½ with Bloch vector ``bloch`` measured along ``axis``
    (any non-zero 3-vector; it is normalized): ``(1 + r·n)/2``."""
    n = np.asarray(axis, float)
    return 0.5 * (1.0 + float(np.dot(bloch, n / np.linalg.norm(n))))


def density_matrix(bloch) -> np.ndarray:
    """The 2 × 2 density matrix ``ρ = (1 + r·σ)/2``. For ``|r| > 1`` (an
    unphysical estimate, THEORY.md §6) it has a negative eigenvalue."""
    return 0.5 * (np.eye(2) + sum(c * s for c, s in zip(bloch, PAULI)))


def projector(axis, sign=+1) -> np.ndarray:
    """``Π± = (1 ± n·σ)/2`` for the unit vector along ``axis``."""
    n = np.asarray(axis, float) / np.linalg.norm(axis)
    return 0.5 * (np.eye(2) + sign * sum(c * s for c, s in zip(n, PAULI)))


def measure_unread(rho, axis) -> np.ndarray:
    """The state after measuring along ``axis`` without reading the result
    (projection postulate): ``Σ_s Π_s ρ Π_s``."""
    return sum(projector(axis, s) @ rho @ projector(axis, s) for s in (+1, -1))


class BornOutcomes(Distribution):
    """The ±1 outcome of measuring a qubit with Bloch vector ``bloch`` along
    ``axis``: P(+1) = p = (1 + r·n)/2, mean r·n = 2p − 1, variance 1 − (r·n)².

    ``sample`` is the discrete inverse transform (THEORY.md §4): one uniform
    per shot, "up" when U < p."""

    def __init__(self, bloch, axis):
        self.p = born_probability(bloch, axis)

    def pdf(self, x):
        x = np.asarray(x, float)
        return np.where(x == 1, self.p, np.where(x == -1, 1.0 - self.p, 0.0))

    def cdf(self, x):
        x = np.asarray(x, float)
        return np.where(x < -1, 0.0, np.where(x < 1, 1.0 - self.p, 1.0))

    def sample(self, rng, n):
        return np.where(rng.random(n) < self.p, 1, -1)

    def mean(self):
        return 2.0 * self.p - 1.0

    def var(self):
        return 1.0 - (2.0 * self.p - 1.0) ** 2


class Rayleigh(Distribution):
    """The envelope ``|z|`` of circular complex Gaussian noise with variance
    ``sigma²`` per quadrature: ``p(r) = (r/σ²) e^{−r²/(2σ²)}``, ``r ≥ 0``.
    The course's receiver noise has ``sigma = 1/√2`` (unit total power).

    ``sample`` is the inverse transform ``σ√(−2 ln(1 − U))``, one uniform per
    draw (THEORY.md §4), so it shares its uniforms with ``Exponential.ppf``."""

    def __init__(self, sigma):
        self.sigma = float(sigma)

    def pdf(self, x):
        x = np.asarray(x, float)
        s = self.sigma
        return np.where(x >= 0, x / s**2 * np.exp(-np.maximum(x, 0) ** 2 / (2 * s**2)), 0.0)

    def cdf(self, x):
        return -np.expm1(-np.maximum(np.asarray(x, float), 0) ** 2 / (2 * self.sigma**2))

    def sf(self, x):
        x = np.asarray(x, float)
        return np.where(x >= 0, np.exp(-np.maximum(x, 0) ** 2 / (2 * self.sigma**2)), 1.0)

    def ppf(self, u):
        return self.sigma * np.sqrt(-2.0 * np.log1p(-np.asarray(u, float)))

    def isf(self, q):
        return self.sigma * np.sqrt(-2.0 * np.log(np.asarray(q, float)))

    def sample(self, rng, n):
        return self.ppf(rng.random(n))

    def mean(self):
        return self.sigma * math.sqrt(math.pi / 2)

    def var(self):
        return (2.0 - math.pi / 2) * self.sigma**2


class Exponential(Distribution):
    """Exponential law with the given ``mean``: the square-law power of
    complex Gaussian noise (mean = noise power). ``P(X > x) = e^{−x/mean}``.

    ``sample`` uses NumPy's ``rng.exponential``. Chapter 4 draws by explicit
    inverse transform instead: ``inverse_transform(Exponential(m).ppf, rng, n)``."""

    def __init__(self, mean=1.0):
        self.mu = float(mean)

    def pdf(self, x):
        x = np.asarray(x, float)
        return np.where(x >= 0, np.exp(-np.maximum(x, 0) / self.mu) / self.mu, 0.0)

    def cdf(self, x):
        return -np.expm1(-np.maximum(np.asarray(x, float), 0) / self.mu)

    def sf(self, x):
        return np.exp(-np.maximum(np.asarray(x, float), 0) / self.mu)

    def ppf(self, u):
        """``−mean · ln(1 − u)``: ``1 − U`` lies in (0, 1] for NumPy's U ∈ [0, 1)."""
        return -self.mu * np.log1p(-np.asarray(u, float))

    def isf(self, q):
        return -self.mu * np.log(np.asarray(q, float))

    def sample(self, rng, n):
        return rng.exponential(self.mu, n)

    def mean(self):
        return self.mu

    def var(self):
        return self.mu**2


def complex_noise(rng, n, power=1.0) -> np.ndarray:
    """n samples of circular complex Gaussian noise with ``E|z|² = power``
    (``power/2`` per quadrature). Draws the n real parts, then the n
    imaginary parts. Matches the radar course's ``complex_noise``."""
    return math.sqrt(power / 2) * (rng.standard_normal(n) + 1j * rng.standard_normal(n))


def bayes_posterior(prior, p_d, p_fa) -> float:
    """P(target | alarm) from the prior P(target), P(alarm | target) = p_d and
    P(alarm | no target) = p_fa (Bayes' theorem)."""
    return p_d * prior / (p_d * prior + p_fa * (1.0 - prior))


# ============================================================================
#  Chapter 2 — The Distributions of Counting and Noise
# ============================================================================

class Poisson(Distribution):
    """Poisson(mu): photon counts of coherent light, false-alarm counts."""

    def __init__(self, mu):
        self.mu = float(mu)

    def pdf(self, k):
        k = np.asarray(k, float)
        ok = (k >= 0) & (k == np.floor(k))
        return np.where(ok, np.exp(k * math.log(self.mu) - self.mu - special.gammaln(np.where(ok, k, 0) + 1)), 0.0)

    def cdf(self, k):
        return special.pdtr(np.floor(k), self.mu)

    def sf(self, k):
        return special.pdtrc(np.floor(k), self.mu)

    def sample(self, rng, n):
        return rng.poisson(self.mu, n)

    def mean(self):
        return self.mu

    def var(self):
        return self.mu


class BoseEinstein(Distribution):
    """Photon number of single-mode thermal light with mean ``mu``:
    ``P(k) = mu^k/(1 + mu)^(k+1)``, ``k ≥ 0`` (geometric); variance mu + mu²."""

    def __init__(self, mu):
        self.mu = float(mu)

    def pdf(self, k):
        k = np.asarray(k, float)
        return np.where((k >= 0) & (k == np.floor(k)), self.mu**k / (1 + self.mu) ** (k + 1), 0.0)

    def cdf(self, k):
        k = np.floor(np.asarray(k, float))
        return np.where(k >= 0, -np.expm1((np.maximum(k, 0) + 1) * -math.log1p(1 / self.mu)), 0.0)

    def sf(self, k):
        k = np.floor(np.asarray(k, float))
        return np.where(k >= 0, (self.mu / (1 + self.mu)) ** (k + 1), 1.0)

    def sample(self, rng, n):
        return rng.geometric(1 / (1 + self.mu), n) - 1

    def mean(self):
        return self.mu

    def var(self):
        return self.mu + self.mu**2


class Binomial(Distribution):
    """Binomial(n, p): spin-up counts in n shots, false alarms in n cells.
    The pmf evaluates ``(1 − p)^(n−k)`` as ``exp((n − k) log1p(−p))``:
    rounding ``1 − p`` first loses digits when p is small (THEORY.md §2)."""

    def __init__(self, n, p):
        self.n, self.p = int(n), float(p)

    def pdf(self, k):
        k = np.asarray(k, float)
        ok = (k >= 0) & (k <= self.n) & (k == np.floor(k))
        kk = np.where(ok, k, 0)
        with np.errstate(over="ignore", invalid="ignore"):
            direct = special.comb(self.n, kk) * self.p**kk * np.exp((self.n - kk) * np.log1p(-self.p))
        logc = special.gammaln(self.n + 1) - special.gammaln(kk + 1) - special.gammaln(self.n - kk + 1)
        via_log = np.exp(logc + special.xlogy(kk, self.p) + (self.n - kk) * np.log1p(-self.p))
        return np.where(ok, np.where(np.isfinite(direct), direct, via_log), 0.0)

    def cdf(self, k):
        return special.bdtr(np.clip(np.floor(k), -1, self.n), self.n, self.p)

    def sf(self, k):
        return special.bdtrc(np.clip(np.floor(k), -1, self.n), self.n, self.p)

    def sample(self, rng, n):
        return rng.binomial(self.n, self.p, n)

    def mean(self):
        return self.n * self.p

    def var(self):
        return self.n * self.p * (1 - self.p)


class Weibull(Distribution):
    """Weibull amplitude clutter: ``P(A > a) = exp(−(a/scale)^shape)``. Shape 2
    is the Rayleigh case; the course's spiky clutter has shape 1.5. ``sample``
    uses ``scale · rng.weibull(shape, n)``."""

    def __init__(self, shape, scale):
        self.c, self.b = float(shape), float(scale)

    def pdf(self, a):
        a = np.asarray(a, float)
        u = np.maximum(a, 0) / self.b
        return np.where(a >= 0, self.c / self.b * u ** (self.c - 1) * np.exp(-u**self.c), 0.0)

    def cdf(self, a):
        return -np.expm1(-(np.maximum(np.asarray(a, float), 0) / self.b) ** self.c)

    def sf(self, a):
        a = np.asarray(a, float)
        return np.where(a >= 0, np.exp(-(np.maximum(a, 0) / self.b) ** self.c), 1.0)

    def ppf(self, u):
        return self.b * (-np.log1p(-np.asarray(u, float))) ** (1 / self.c)

    def isf(self, q):
        return self.b * (-np.log(np.asarray(q, float))) ** (1 / self.c)

    def sample(self, rng, n):
        return self.b * rng.weibull(self.c, n)

    def mean(self):
        return self.b * math.gamma(1 + 1 / self.c)

    def var(self):
        return self.b**2 * math.gamma(1 + 2 / self.c) - self.mean() ** 2


def marcum_q(a, b):
    """First-order Marcum Q function ``Q₁(a, b)``: the probability that a Rice
    envelope over σ exceeds b when the signal amplitude over σ is a. Evaluated
    as the noncentral χ²₂(a²) survival function at b². Vectorized."""
    return stats.ncx2.sf(np.square(b), 2, np.square(a))


class Swerling(Distribution):
    """Per-scan SNR of a target of mean SNR ``mean_snr`` (linear), one pulse:
    case 0 steady (a point mass), cases 1 and 2 χ² with 2 degrees of freedom
    (exponential), cases 3 and 4 χ² with 4 (Gamma(2, s/2)). For a single
    pulse, case 2 has the law of case 1 and case 4 that of case 3."""

    def __init__(self, case, mean_snr):
        self.case, self.s = int(case), float(mean_snr)
        if self.case not in (0, 1, 2, 3, 4):
            raise ValueError("Swerling case must be 0, 1, 2, 3 or 4")
        self.k = {1: 1, 2: 1, 3: 2, 4: 2}.get(self.case)        # gamma shape; None for the steady target

    def pdf(self, x):
        if self.k is None:
            return np.where(np.asarray(x, float) == self.s, np.inf, 0.0)
        return stats.gamma.pdf(x, self.k, scale=self.s / self.k)

    def cdf(self, x):
        if self.k is None:
            return np.where(np.asarray(x, float) >= self.s, 1.0, 0.0)
        return special.gammainc(self.k, np.maximum(x, 0) * self.k / self.s)

    def sample(self, rng, n):
        if self.k is None:
            return np.full(n, self.s)
        return rng.gamma(self.k, self.s / self.k, n)

    def mean(self):
        return self.s

    def var(self):
        return 0.0 if self.k is None else self.s**2 / self.k

    def detection_probability(self, p_fa):
        """Single-pulse square-law P_d, noise power 1, threshold ``−ln p_fa``:
        Marcum ``Q₁(√(2S), √(2T))`` (case 0), ``p_fa^{1/(1+S)}`` (cases 1, 2),
        ``e^{−T/(1+S/2)}(1 + T(S/2)/(1 + S/2)²)`` (cases 3, 4)."""
        eta = -math.log(p_fa)
        if self.k is None:
            return float(marcum_q(math.sqrt(2 * self.s), math.sqrt(2 * eta)))
        if self.k == 1:
            return p_fa ** (1 / (1 + self.s))
        h = self.s / 2
        return math.exp(-eta / (1 + h)) * (1 + eta * h / (1 + h) ** 2)


class Rice(Distribution):
    """Envelope of a constant phasor of amplitude ``nu`` plus circular noise
    of ``sigma²`` per quadrature: ``p(r) = (r/σ²) e^{−(r² + ν²)/(2σ²)} I₀(rν/σ²)``.
    The survival function is the Marcum Q function. ``sample`` draws the n real
    and then the n imaginary noise parts."""

    def __init__(self, nu, sigma):
        self.nu, self.sg = float(nu), float(sigma)

    def pdf(self, r):
        r = np.maximum(np.asarray(r, float), 0)
        s2 = self.sg**2
        return r / s2 * np.exp(-(r - self.nu) ** 2 / (2 * s2)) * special.i0e(r * self.nu / s2)

    def cdf(self, r):
        return 1.0 - self.sf(r)

    def sf(self, r):
        return marcum_q(self.nu / self.sg, np.maximum(np.asarray(r, float), 0) / self.sg)

    def sample(self, rng, n):
        return np.abs(self.nu + self.sg * (rng.standard_normal(n) + 1j * rng.standard_normal(n)))

    def mean(self):
        x = -self.nu**2 / (2 * self.sg**2)            # σ √(π/2) L_½(x), a Laguerre function
        # e^{x/2} I_k(−x/2) = I_k e(−x/2) for x ≤ 0: the scaled Bessel functions do not overflow
        lag = (1 - x) * special.i0e(-x / 2) - x * special.i1e(-x / 2)
        return self.sg * math.sqrt(math.pi / 2) * lag

    def var(self):
        return 2 * self.sg**2 + self.nu**2 - self.mean() ** 2


def required_snr_db(p_d, p_fa, case=0) -> float:
    """Single-pulse SNR (dB) a Swerling ``case`` target needs for ``p_d`` at
    ``p_fa`` with a square-law detector (noise power 1): the root of
    ``Swerling(case, S).detection_probability(p_fa) = p_d`` in dB. Matches the
    radar course's ``required_snr_db`` (13.18 dB for 0.9 at 1e-6, case 0)."""
    return optimize.brentq(lambda d: Swerling(case, 10 ** (d / 10)).detection_probability(p_fa) - p_d,
                           -10.0, 40.0, xtol=1e-13)


def m_of_n_probability(p, m, n) -> float:
    """P(at least m of n independent trials succeed), each with probability p:
    the binomial tail of M-of-N confirmation."""
    return float(sum(math.comb(n, j) * p**j * (1 - p) ** (n - j) for j in range(m, n + 1)))


# ============================================================================
#  Chapter 3 — Limit Theorems
# ============================================================================

BERRY_ESSEEN_C = 0.4748
"""Best known Berry–Esseen constant for i.i.d. summands (Shevtsova 2011)."""


class Gamma(Distribution):
    """Gamma(shape k, scale s). With s = 1 and integer k, the sum of k
    unit-mean exponential powers (noncoherent integration of k pulses);
    ``Gamma(k, 1)`` at x is ``χ²(2k)`` at 2x. Tails use the regularized
    incomplete gamma functions directly, so ``sf`` and ``isf`` keep their
    digits at P_fa = 1e-6 and below."""

    def __init__(self, shape, scale=1.0):
        self.k, self.s = float(shape), float(scale)

    def pdf(self, x):
        return stats.gamma.pdf(x, self.k, scale=self.s)

    def cdf(self, x):
        return special.gammainc(self.k, np.maximum(np.asarray(x, float), 0) / self.s)

    def sf(self, x):
        return special.gammaincc(self.k, np.maximum(np.asarray(x, float), 0) / self.s)

    def ppf(self, q):
        return self.s * special.gammaincinv(self.k, q)

    def isf(self, q):
        return self.s * special.gammainccinv(self.k, q)

    def sample(self, rng, n):
        return rng.gamma(self.k, self.s, n)

    def mean(self):
        return self.k * self.s

    def var(self):
        return self.k * self.s**2


def kolmogorov_distance(cdf_a, cdf_b, x) -> float:
    """``max |F_a − F_b|`` over the grid x (the Kolmogorov distance, on a grid)."""
    return float(np.max(np.abs(cdf_a(x) - cdf_b(x))))


def berry_esseen_bound(rho, sigma, n, c=BERRY_ESSEEN_C) -> float:
    """Berry–Esseen bound ``sup |F_n − Φ| ≤ c ρ/(σ³ √n)`` for the standardized
    sum of n i.i.d. terms with sd sigma and ``ρ = E|X − μ|³``."""
    return c * rho / (sigma**3 * math.sqrt(n))


def chernoff_pfa(threshold, n_pulses) -> float:
    """Chernoff bound on P(sum of n_pulses Exp(1) > threshold):
    ``exp(−n I(a))`` with ``I(a) = a − 1 − ln a``, ``a = threshold/n > 1``."""
    a = threshold / n_pulses
    return math.exp(-n_pulses * (a - 1 - math.log(a)))


def bahadur_rao_pfa(threshold, n_pulses) -> float:
    """Bahadur–Rao exact asymptotic for the same tail: the Chernoff bound over
    ``θ* σ_θ √(2πn)`` with ``θ* = 1 − 1/a``, ``σ_θ = a``."""
    a = threshold / n_pulses
    return chernoff_pfa(threshold, n_pulses) / ((a - 1) * math.sqrt(2 * math.pi * n_pulses))


# ============================================================================
#  Chapter 4 — Monte Carlo and Sampling
# ============================================================================

def inverse_transform(ppf, rng, n) -> np.ndarray:
    """n draws ``ppf(U)`` from n uniforms ``U = rng.random(n)`` in [0, 1)."""
    return ppf(rng.random(n))


def box_muller(rng, n, sigma=1.0):
    """Box–Muller: two independent ``N(0, σ²)`` arrays (I, Q) from n uniforms
    U₁ (the radius ``σ√(−2 ln(1 − U₁))``) then n uniforms U₂ (the angle 2πU₂)."""
    u1, u2 = rng.random(n), rng.random(n)
    r = sigma * np.sqrt(-2 * np.log1p(-u1))
    return r * np.cos(2 * np.pi * u2), r * np.sin(2 * np.pi * u2)


def rejection_sample(pdf, propose, proposal_pdf, m, rng, n_proposals):
    """Von Neumann rejection with envelope ``m · proposal_pdf ≥ pdf``. Draws
    ``propose(rng, n_proposals)``, then n_proposals uniforms; keeps
    ``U m g(Y) < f(Y)``. Returns (accepted samples, acceptance rate ≈ 1/m).
    ``pdf`` need not be normalized (the acceptance rate is then ∫pdf/m)."""
    y = propose(rng, n_proposals)
    keep = rng.random(n_proposals) * m * proposal_pdf(y) < pdf(y)
    return y[keep], float(np.mean(keep))


def importance_weight_moment(k, scale, threshold) -> float:
    """``E_q[(w 1{X > T})^k]`` for P(Exp(1) > T) sampled from an exponential of
    mean ``scale``: ``s^(k−1) e^{−(k − (k−1)/s) T}/(k − (k−1)/s)``, finite for
    ``s > (k − 1)/k``. k = 2 gives the estimator's second moment m₂(s)."""
    a = k - (k - 1) / scale
    return scale ** (k - 1) * math.exp(-a * threshold) / a


def optimal_is_scale(threshold) -> float:
    """The proposal mean s* minimizing m₂(s) for P(Exp(1) > T): the root of
    ``T λ² − 2(T + 1)λ + 2 = 0``, ``λ = 1/s`` (14.3336 at T = ln 1e6)."""
    return threshold / ((threshold + 1) - math.sqrt(threshold**2 + 1))


def importance_sampling_pfa(threshold, n_samples, rng, scale=None):
    """Importance-sampling estimate of ``P(Exp(1) > threshold)`` from n_samples
    draws of an exponential of mean ``scale`` (a receiver ``scale`` times
    noisier; default ``optimal_is_scale(threshold)``), drawn by inverse
    transform. Returns (estimate, its standard error from the weights)."""
    if scale is None:
        scale = optimal_is_scale(threshold)
    x = inverse_transform(Exponential(scale).ppf, rng, n_samples)
    w = np.where(x > threshold, scale * np.exp(-x * (1 - 1 / scale)), 0.0)   # p(x)/q(x) on hits
    return float(w.mean()), float(w.std(ddof=1) / math.sqrt(n_samples))


def ar1_chain(rho, n, rng, n_chains=None) -> np.ndarray:
    """AR(1) chain ``x_{t+1} = ρ x_t + √(1 − ρ²) ε_t`` started in its stationary
    law N(0, 1): one chain of n (or ``n_chains`` × n). Draws all ε in one call.
    Exact ``τ_int = (1 + ρ)/(2(1 − ρ))``."""
    shape = (n,) if n_chains is None else (n_chains, n)
    e = rng.standard_normal(shape)
    e[..., 0] /= math.sqrt(1 - rho * rho)
    return signal.lfilter([math.sqrt(1 - rho * rho)], [1, -rho], e, axis=-1)


def autocorrelation(x) -> np.ndarray:
    """The empirical autocorrelation ``ρ(t)``, t = 0 … n − 1, of a series (by
    FFT, zero-padded to 2n, normalized by ``Σ(x − x̄)²``)."""
    x = np.asarray(x, float) - np.mean(x)
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    return np.fft.irfft(f * np.conj(f))[:n] / (x @ x)


def autocorr_time_window(x, c=6.0):
    """``(τ_int, W)``: ``τ_int(W) = ½ + Σ_{t=1}^{W} ρ(t)`` summed to the smallest
    window ``W ≥ c τ_int(W)`` (Madras and Sokal 1988, c = 6). If no window
    qualifies, the sum runs to n − 1."""
    acf = autocorrelation(x)
    n = len(acf)
    tau = 0.5 + np.cumsum(acf[1:])
    ok = np.arange(1, n) >= c * tau
    w = int(np.argmax(ok)) + 1 if ok.any() else n - 1
    return float(tau[w - 1]), w


def integrated_autocorr_time(x, c=6.0) -> float:
    """``τ_int`` of a series, in the course convention ``τ_int = ½ + Σ_{t≥1} ρ(t)``:
    ½ for independent draws, and ``Var(x̄) ≈ 2τ_int σ²/N``; see ``autocorr_time_window``."""
    return autocorr_time_window(x, c)[0]


def effective_sample_size(x) -> float:
    """``ESS = N/(2τ_int)``."""
    return len(x) / (2 * integrated_autocorr_time(x))


# ============================================================================
#  Chapter 5 — Descriptive Statistics, Order Statistics and the Empirical Distribution
# ============================================================================

def ecdf(x):
    """The empirical distribution function at its jumps: (sorted x, i/n)."""
    xs = np.sort(np.asarray(x, float))
    return xs, np.arange(1, len(xs) + 1) / len(xs)


def ks_statistic(x, cdf) -> float:
    """Kolmogorov–Smirnov distance ``sup |F_n − F|`` of the sample x from the
    continuous cdf (both sides of every jump)."""
    xs, f_hi = ecdf(x)
    f = cdf(xs)
    return float(max(np.max(f_hi - f), np.max(f - (f_hi - 1 / len(xs)))))


def dkw_epsilon(n, level=0.95) -> float:
    """Half-width of the Dvoretzky–Kiefer–Wolfowitz confidence band for the
    cdf, with Massart's (1990) constant: ``√(ln(2/(1 − level))/(2n))``."""
    return math.sqrt(math.log(2 / (1 - level)) / (2 * n))


def mad(x) -> float:
    """Median absolute deviation from the median, unscaled (multiply by
    1/Φ⁻¹(¾) = 1.4826 for the sd of Gaussian data; for Exp(1) it is asinh ½)."""
    x = np.asarray(x, float)
    return float(np.median(np.abs(x - np.median(x))))


def fano_factor(counts) -> float:
    """Sample variance (n − 1 divisor) over sample mean: 1 for Poisson light,
    1 + μ for single-mode thermal light, below 1 for sub-Poissonian light."""
    counts = np.asarray(counts, float)
    return float(counts.var(ddof=1) / counts.mean())


def exp_order_stat_mean(k, n) -> float:
    """``E X_(k)`` of n unit exponentials: ``Σ_{i=0}^{k−1} 1/(n − i)`` (Rényi)."""
    return float(sum(1 / (n - i) for i in range(k)))


def order_stat_pdf(x, k, n, pdf, cdf):
    """Density of the k-th smallest of n i.i.d. draws with the given pdf and cdf:
    ``n!/((k−1)!(n−k)!) F^(k−1) (1 − F)^(n−k) f``."""
    f, big_f = pdf(x), cdf(x)
    return (math.exp(special.gammaln(n + 1) - special.gammaln(k) - special.gammaln(n - k + 1))
            * big_f ** (k - 1) * (1 - big_f) ** (n - k) * f)


class OSCFAR(Test):
    """Ordered-statistic CFAR (Rohling 1983) as a ratio test on
    ``data = (cut, ref)``: statistic ``x_CUT / x_(k)`` of the ``n_ref``
    reference cells (vectorized over leading axes of ref). For exponential
    noise ``P_fa(α) = Π_{i=0}^{k−1} (N − i)/(N − i + α)``."""

    def __init__(self, n_ref=16, k=12):
        self.n, self.k = n_ref, k

    def pfa(self, alpha) -> float:
        return float(np.prod([(self.n - i) / (self.n - i + alpha) for i in range(self.k)]))

    def statistic(self, data):
        cut, ref = data
        return np.asarray(cut, float) / np.sort(np.asarray(ref, float), axis=-1)[..., self.k - 1]

    def threshold(self, p_fa):
        return optimize.brentq(lambda a: math.log(self.pfa(a)) - math.log(p_fa), 1e-9, 1e9, xtol=1e-13)


def silverman_bandwidth(x) -> float:
    """Silverman's rule of thumb for a Gaussian kernel: ``1.06 s n^(−1/5)``."""
    return 1.06 * float(np.std(x, ddof=1)) * len(x) ** (-0.2)


def kde(x, grid, h) -> np.ndarray:
    """Gaussian kernel density estimate of the sample x at the points ``grid``,
    bandwidth h. No boundary correction (THEORY.md §5 shows the bias at x = 0)."""
    u = (np.asarray(grid, float)[:, None] - np.asarray(x, float)[None, :]) / h
    return np.exp(-0.5 * u * u).sum(axis=1) / (len(x) * h * math.sqrt(2 * math.pi))


# ============================================================================
#  Chapter 6 — Point Estimation and Maximum Likelihood
# ============================================================================

class RayleighMLE(Estimator):
    """``σ̂ = √(Σ a²/(2n))``, the MLE of the Rayleigh scale (over the last axis).
    Fisher information ``4n/σ²``."""

    def fit(self, a):
        return np.sqrt(np.mean(np.asarray(a, float) ** 2, axis=-1) / 2)

    def fisher(self, sigma, n):
        return 4 * n / sigma**2


class RayleighMoM(Estimator):
    """``σ̂ = ā √(2/π)``: matches the first moment. Unbiased, asymptotic
    efficiency ``1/(4(4/π − 1)) = 0.915``."""

    def fit(self, a):
        return np.mean(np.asarray(a, float), axis=-1) * math.sqrt(2 / math.pi)


class WeibullMLE(Estimator):
    """(shape c, scale b) by maximum likelihood: the profile equation
    ``Σxᶜ ln x/Σxᶜ − 1/c − mean(ln x) = 0`` (root in [0.05, 50]), then
    ``b = (mean xᶜ)^(1/c)``."""

    def fit(self, x):
        x = np.asarray(x, float)
        lx = np.log(x)

        def g(c):
            xc = x**c
            return (xc @ lx) / xc.sum() - 1 / c - lx.mean()
        c = optimize.brentq(g, 0.05, 50, xtol=1e-12)
        return c, float(np.mean(x**c) ** (1 / c))

    def fisher(self, theta, n):
        """Fisher matrix of n observations at (c, b); ``[I⁻¹]_cc = 6c²/π²``."""
        c, b = theta
        g1 = 1 - np.euler_gamma                     # ψ(2) = 1 − γ
        return n * np.array([[(g1**2 + math.pi**2 / 6) / c**2, -g1 / b],
                             [-g1 / b, (c / b) ** 2]])


def weibull_moment_ratio(c) -> float:
    """``E[A²]/E[A]² = Γ(1 + 2/c)/Γ(1 + 1/c)²`` of a Weibull law of shape c."""
    return math.exp(special.gammaln(1 + 2 / c) - 2 * special.gammaln(1 + 1 / c))


class WeibullMoM(Estimator):
    """Shape from ``mean(x²)/mean(x)² = weibull_moment_ratio(c)``, then the
    scale from the mean: ``b = x̄/Γ(1 + 1/c)``."""

    def fit(self, x):
        x = np.asarray(x, float)
        ratio = np.mean(x * x) / np.mean(x) ** 2
        c = optimize.brentq(lambda c: weibull_moment_ratio(c) - ratio, 0.05, 50, xtol=1e-12)
        return c, float(np.mean(x) / special.gamma(1 + 1 / c))


class KClutter(Distribution):
    """K-distributed clutter intensity of shape ``nu`` and mean ``mean``:
    Exp(1) speckle times a Gamma(ν, mean/ν) texture,
    ``p(I) = (2/Γ(ν)) (ν/μ)^((ν+1)/2) I^((ν−1)/2) K_{ν−1}(2√(νI/μ))``.
    Small ν is spiky; ν → ∞ is exponential. ``sample`` draws the n texture
    values, then the n speckle values."""

    def __init__(self, nu, mean=1.0):
        self.nu, self.mu = float(nu), float(mean)

    def logpdf(self, i):
        i = np.asarray(i, float)
        z = 2 * np.sqrt(self.nu * i / self.mu)
        return (math.log(2) - special.gammaln(self.nu) + (self.nu + 1) / 2 * math.log(self.nu / self.mu)
                + (self.nu - 1) / 2 * np.log(i) + np.log(special.kve(self.nu - 1, z)) - z)

    def pdf(self, i):
        return np.exp(self.logpdf(i))

    def sf(self, i):
        """``P(I > i) = (2/Γ(ν)) (z/2)^ν K_ν(z)``, ``z = 2√(νi/μ)``, through the
        scaled Bessel function so that it stays accurate far in the tail."""
        z = 2 * np.sqrt(self.nu * np.maximum(np.asarray(i, float), 0) / self.mu)
        zz = np.where(z > 0, z, 1.0)
        with np.errstate(divide="ignore"):
            tail = np.exp(math.log(2) - special.gammaln(self.nu) + self.nu * np.log(zz / 2)
                          + np.log(special.kve(self.nu, zz)) - zz)
        return np.where(z > 0, tail, 1.0)

    def cdf(self, i):
        return 1.0 - self.sf(i)

    def sample(self, rng, n):
        return rng.gamma(self.nu, self.mu / self.nu, n) * rng.exponential(1.0, n)

    def moment(self, k):
        """``E[I^k] = μ^k k! Γ(ν + k)/(Γ(ν) ν^k)``."""
        return self.mu**k * math.factorial(k) * math.exp(special.gammaln(self.nu + k) - special.gammaln(self.nu)) / self.nu**k

    def mean(self):
        return self.mu

    def var(self):
        return self.moment(2) - self.mu**2


class KMoM(Estimator):
    """(ν, μ) of K clutter by moments: ``ν̂ = 1/(m₂/(2m₁²) − 1)`` and μ̂ = m₁,
    over the last axis. Negative or infinite whenever ``m₂ ≤ 2m₁²``, which
    happens often in short windows (THEORY.md §6); ``KMLE`` has no such failure."""

    def fit(self, i):
        i = np.asarray(i, float)
        m1, m2 = np.mean(i, axis=-1), np.mean(i * i, axis=-1)
        with np.errstate(divide="ignore"):
            return 1 / (m2 / (2 * m1 * m1) - 1), m1


class KMLE(Estimator):
    """(ν, μ) of K clutter by maximum likelihood: Nelder–Mead on (ln ν, ln μ),
    started from the moment estimate (or ν = 1 if that is outside (0.05, 50))."""

    def fit(self, i):
        i = np.asarray(i, float)
        nu0, mu0 = KMoM().fit(i)
        nu0 = nu0 if 0.05 < nu0 < 50 else 1.0
        res = optimize.minimize(lambda p: -np.sum(KClutter(math.exp(p[0]), math.exp(p[1])).logpdf(i)),
                                [math.log(nu0), math.log(mu0)], method="Nelder-Mead",
                                options={"xatol": 1e-8, "fatol": 1e-10})
        return float(math.exp(res.x[0])), float(math.exp(res.x[1]))


def linear_inversion_bloch(k_up, shots) -> np.ndarray:
    """Linear-inversion tomography: ``r_i = 2k_i/N − 1`` from the up-counts
    along x, y, z. Unbiased, but it can leave the Bloch ball (``|r| > 1``, a
    density matrix with a negative eigenvalue); the fix is ``bloch_mle``
    (THEORY.md §6, "qubit tomography")."""
    return 2 * np.asarray(k_up, float) / shots - 1


def bloch_mle(k_up, shots) -> np.ndarray:
    """Maximum-likelihood Bloch vector in the ball ``|r| ≤ 1`` from up-counts
    along x, y, z (``shots`` each). Equal to linear inversion inside the ball;
    otherwise the maximum on the sphere, by Nelder–Mead in (θ, φ) started at the
    radial projection."""
    k = np.asarray(k_up, float)
    r_li = linear_inversion_bloch(k, shots)
    if r_li @ r_li <= 1:
        return r_li

    def nll(a):
        v = np.clip([math.sin(a[0]) * math.cos(a[1]), math.sin(a[0]) * math.sin(a[1]), math.cos(a[0])],
                    -1 + 1e-15, 1 - 1e-15)
        return -float(k @ np.log1p(v) + (shots - k) @ np.log1p(-v))
    u = r_li / np.linalg.norm(r_li)
    a = optimize.minimize(nll, [math.acos(u[2]), math.atan2(u[1], u[0])], method="Nelder-Mead",
                          options={"xatol": 1e-10, "fatol": 1e-12}).x
    return np.array([math.sin(a[0]) * math.cos(a[1]), math.sin(a[0]) * math.sin(a[1]), math.cos(a[0])])


# ============================================================================
#  Chapter 7 — Fisher Information and the Cramér–Rao Bound
# ============================================================================

class BornAngleMLE(Estimator):
    """Polar angle θ of a qubit from k "up" results in n z-basis shots,
    ``p = cos²(θ/2)``: ``θ̂ = 2 arccos √(k/n)``; data = (k, n). The Fisher
    information is n for every θ in (0, π)."""

    def fit(self, data):
        k, n = data
        return 2.0 * np.arccos(np.sqrt(np.asarray(k) / n))

    def fisher(self, theta, n):
        return float(n)


def rect_pulse(duration, fs) -> np.ndarray:
    """Rectangular pulse of ``duration`` (s) sampled at fs (Hz), unit amplitude."""
    return np.ones(int(round(duration * fs)), dtype=complex)


def lfm_chirp(bandwidth, duration, fs) -> np.ndarray:
    """Linear FM chirp sweeping ``bandwidth`` (Hz) over ``duration`` (s), sampled
    at fs, centred in time (instantaneous frequency 0 at mid-pulse)."""
    n = int(round(duration * fs))
    t = (np.arange(n) - (n - 1) / 2) / fs
    return np.exp(1j * np.pi * (bandwidth / duration) * t**2)


def rms_bandwidth(s, fs, nfft=None) -> float:
    """rms bandwidth β (Hz) of the band-limited pulse s about its spectral
    centroid, from an ``nfft``-point FFT (default ``len(s)``)."""
    nfft = len(s) if nfft is None else nfft
    w = np.abs(np.fft.fft(s, nfft)) ** 2
    f = np.fft.fftfreq(nfft, 1 / fs)
    fbar = np.sum(f * w) / np.sum(w)
    return float(np.sqrt(np.sum((f - fbar) ** 2 * w) / np.sum(w)))


def crb_time_delay(beta_rms, snr) -> float:
    """Cramér–Rao bound (s²) on a delay, unknown amplitude and phase:
    ``1/(8π² β² SNR)`` with ``SNR = E/σ²`` (the matched-filter output SNR)."""
    return 1.0 / (8 * math.pi**2 * beta_rms**2 * snr)


def crb_frequency(n, snr, dt) -> float:
    """Cramér–Rao bound (Hz²) on the frequency of a complex tone of unknown
    amplitude and phase from n samples at spacing dt, per-sample ``SNR = A²/σ²``:
    ``3/(2π² dt² SNR n(n² − 1))`` (Rife and Boorstyn 1974)."""
    return 3.0 / (2 * math.pi**2 * dt**2 * snr * n * (n * n - 1))


def _newton_peak(g, w, x, iters=4):
    """Maximize ``|C(x)|²``, ``C(x) = Σ g e^{w x}``, by Newton steps from x
    (one problem per row of g)."""
    for _ in range(iters):
        e = np.exp(w * x[:, None])
        c0, c1, c2 = (g * e).sum(1), (g * w * e).sum(1), (g * w * w * e).sum(1)
        x = x - np.real(np.conj(c0) * c1) / (np.abs(c1) ** 2 + np.real(np.conj(c0) * c2))
    return x


def time_delay_mle(x, s, fs, upsample=4) -> np.ndarray:
    """Global MLE of the delay (s) of the replica s in each row of x (a
    circular FFT grid of ``x.shape[1]`` points, s placed at lag 0): correlate,
    take the peak on a ×``upsample`` grid, refine by Newton's method on the
    band-limited correlation."""
    x = np.atleast_2d(x)
    nfft = x.shape[1]
    g = np.fft.fft(x, axis=1) * np.conj(np.fft.fft(s, nfft)) / nfft
    big = upsample * nfft
    k = np.rint(np.fft.fftfreq(nfft) * nfft).astype(int)
    padded = np.zeros((x.shape[0], big), dtype=complex)
    padded[:, k % big] = g
    j = np.argmax(np.abs(np.fft.ifft(padded, axis=1)), axis=1)
    lag = (j / big + 0.5) % 1.0 - 0.5                    # in units of the window
    return _newton_peak(g, 2j * np.pi * np.fft.fftfreq(nfft, 1 / fs), lag * nfft / fs)


def tone_frequency_mle(x, dt, upsample=16) -> np.ndarray:
    """MLE of the frequency (Hz) of a complex tone in each row of x (samples
    at spacing dt): the peak of a ×``upsample`` zero-padded periodogram,
    refined by Newton's method. Unambiguous over one PRF band ``1/dt``."""
    x = np.atleast_2d(x)
    n = x.shape[1]
    j = np.argmax(np.abs(np.fft.fft(x, upsample * n, axis=1)), axis=1)
    return _newton_peak(x, -2j * np.pi * np.arange(n) * dt, np.fft.fftfreq(upsample * n, dt)[j])


class ToneFrequencyMLE(Estimator):
    """``tone_frequency_mle`` as an Estimator for one record; ``fisher`` is the
    inverse of ``crb_frequency(n, snr, dt)``."""

    def __init__(self, dt, snr):
        self.dt, self.snr = dt, snr

    def fit(self, data):
        return float(tone_frequency_mle(data, self.dt)[0])

    def fisher(self, theta, n):
        return 1.0 / crb_frequency(n, self.snr, self.dt)


def phase_fisher(n_qubits, state="product") -> float:
    """Classical Fisher information about a phase φ per repetition, at the
    optimal working point: N for N unentangled qubits ("product", the standard
    quantum limit), N² for a GHZ state ("ghz", the Heisenberg limit)."""
    if state not in ("product", "ghz"):
        raise ValueError('state must be "product" or "ghz"')
    return float(n_qubits if state == "product" else n_qubits**2)


# ============================================================================
#  Chapter 8 — Hypothesis Testing and Detection
# ============================================================================

def albersheim_snr_db(p_d, p_fa, n=1) -> float:
    """Albersheim's (1981) empirical SNR (dB per pulse) for a steady target,
    n noncoherently integrated pulses; within about 0.2 dB of the exact
    Marcum result for 0.1 ≤ p_d ≤ 0.9 and 1e-7 ≤ p_fa ≤ 1e-3."""
    a, b = math.log(0.62 / p_fa), math.log(p_d / (1 - p_d))
    return -5 * math.log10(n) + (6.2 + 4.54 / math.sqrt(n + 0.44)) * math.log10(a + 0.12 * a * b + 1.7 * b)


class SquareLawDetector(Test):
    """Neyman–Pearson test for a target of unknown phase in complex noise of
    power ``noise``: statistic ``|z|²``, threshold ``−noise · ln p_fa``."""

    def __init__(self, noise=1.0):
        self.noise = noise

    def statistic(self, data):
        return np.abs(data) ** 2

    def threshold(self, p_fa):
        return -self.noise * math.log(p_fa)


def ca_cfar_alpha(n_ref, p_fa) -> float:
    """CA-CFAR multiplier ``α = N(P_fa^{−1/N} − 1)`` (21.94 for N = 16, 1e-6)."""
    return n_ref * (p_fa ** (-1.0 / n_ref) - 1.0)


class CACFAR(Test):
    """Cell-averaging CFAR, the GLRT for an exponential cell under test with
    unknown noise power: ``data = (cut, ref)``, statistic ``cut/mean(ref)``
    (vectorized over leading axes), threshold ``ca_cfar_alpha``."""

    def __init__(self, n_ref):
        self.n_ref = n_ref

    def statistic(self, data):
        cut, ref = data
        return np.asarray(cut) / np.mean(ref, axis=-1)

    def threshold(self, p_fa):
        return ca_cfar_alpha(self.n_ref, p_fa)


class CHSHTest(Test):
    """Bell (CHSH) test robust to memory effects. ``data = (pair, product)``:
    per trial the settings pair index (0..3 for (a,b), (a,b'), (a',b), (a',b'),
    drawn uniformly) and the product AB = ±1. Statistic ``X̄ = mean(4 c·AB)``
    with signs c = (+, −, +, +), whose mean is S; threshold
    ``2 + √(32 ln(1/p_fa)/n)`` from Hoeffding's inequality, valid for every
    local model at once."""

    SIGNS = np.array([1.0, -1.0, 1.0, 1.0])

    def __init__(self, n_trials):
        self.n = n_trials

    def statistic(self, data):
        pair, product = data
        return float(np.mean(4 * self.SIGNS[pair] * product))

    def threshold(self, p_fa):
        return 2.0 + math.sqrt(32 * math.log(1 / p_fa) / self.n)

    def p_value(self, data):
        """Hoeffding bound on P(X̄ ≥ observed) under any local model."""
        t = self.statistic(data) - 2.0
        return 1.0 if t <= 0 else math.exp(-self.n * t * t / 32)


def chsh_estimate(data):
    """The naive CHSH analysis: ``Ŝ = Σ c_ij Ê_ij`` from the four per-setting
    mean products, and its Gaussian standard error ``√(Σ(1 − Ê²)/n_ij)``.
    Its z-score and p-value assume independent trials and a Gaussian tail;
    ``CHSHTest`` is the valid test (THEORY.md §8, "the significance of a CHSH
    violation"). ``data = (pair, product)`` as for ``CHSHTest``."""
    pair, prod = data
    e = np.array([prod[pair == k].mean() for k in range(4)])
    nk = np.array([(pair == k).sum() for k in range(4)])
    return float(CHSHTest.SIGNS @ e), float(math.sqrt(np.sum((1 - e * e) / nk)))


def look_elsewhere(p_local, m) -> float:
    """Global p-value of the most significant of m independent tests, each at
    local p: ``1 − (1 − p)^m``, evaluated with log1p/expm1."""
    return -math.expm1(m * math.log1p(-p_local))


# ============================================================================
#  Chapter 9 — Confidence Intervals and Resampling
# ============================================================================

def _z(level):
    return stats.norm.isf((1 - level) / 2)


class WaldInterval(IntervalMethod):
    """The naive binomial interval ``p̂ ± z √(p̂(1 − p̂)/n)``; data = (k, n),
    elementwise in k. Its coverage collapses near p = 0 or 1 and oscillates
    with n; the fixes are ``WilsonInterval`` and ``ClopperPearsonInterval``
    (THEORY.md §9)."""

    def interval(self, data, level=0.95):
        k, n = data
        p = np.asarray(k) / n
        h = _z(level) * np.sqrt(p * (1 - p) / n)
        return _scalar(p - h), _scalar(p + h)


class WilsonInterval(IntervalMethod):
    """Wilson's score interval: the p with ``|k/n − p| ≤ z√(p(1 − p)/n)``;
    data = (k, n), elementwise in k."""

    def interval(self, data, level=0.95):
        k, n = data
        p, z = np.asarray(k) / n, _z(level)
        centre = (p + z * z / (2 * n)) / (1 + z * z / n)
        h = z / (1 + z * z / n) * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
        # The ends are exactly 0 at k = 0 and 1 at k = n; centre ∓ h rounds.
        lo = np.where(p == 0, 0.0, centre - h)
        hi = np.where(p == 1, 1.0, centre + h)
        return _scalar(lo), _scalar(hi)


class ClopperPearsonInterval(IntervalMethod):
    """The exact (conservative) binomial interval from Beta quantiles:
    ``[B(α/2; k, n − k + 1), B(1 − α/2; k + 1, n − k)]``, ends 0 and 1 for
    k = 0 and k = n; data = (k, n), elementwise in k."""

    def interval(self, data, level=0.95):
        k, n = data
        k, a = np.asarray(k), (1 - level) / 2
        with np.errstate(invalid="ignore"):
            lo = np.where(k == 0, 0.0, stats.beta.ppf(a, k, n - k + 1))
            hi = np.where(k == n, 1.0, stats.beta.ppf(1 - a, k + 1, n - k))
        return _scalar(lo), _scalar(hi)


def binomial_coverage(method, n, p, level=0.95) -> np.ndarray:
    """Exact coverage of a binomial ``IntervalMethod`` at each p (an array):
    the binomial probability of the k whose interval contains p."""
    k = np.arange(n + 1)
    lo, hi = method.interval((k, n), level)
    p = np.atleast_1d(p)[:, None]
    pmf = stats.binom.pmf(k[None, :], n, p)
    return np.sum(pmf * ((lo <= p) & (p <= hi)), axis=1)


class ExponentialMeanInterval(IntervalMethod):
    """Exact pivot for the mean μ of exponential data (the noise power of
    reference cells): ``2nx̄/μ ~ χ²(2n)``. data: the sample, over the last axis."""

    def interval(self, data, level=0.95):
        x = np.asarray(data)
        n, a = x.shape[-1], (1 - level) / 2
        s = 2 * np.sum(x, axis=-1)
        return _scalar(s / stats.chi2.isf(a, 2 * n)), _scalar(s / stats.chi2.ppf(a, 2 * n))


class OnOffProfileInterval(IntervalMethod):
    """Profile-likelihood interval for a signal rate s ≥ 0 over a background
    b: ``n_on ~ Poisson(s + b)``, ``n_off ~ Poisson(τ b)``; data = (n_on, n_off),
    elementwise. The ends solve ``2(ℓ_p(ŝ) − ℓ_p(s)) = χ²₁(level)`` (Wilks),
    by 60 bisection steps; the lower end is 0 when s = 0 is inside. The upper
    bracket starts ten standard errors above ŝ and doubles until it is outside."""

    def __init__(self, tau):
        self.tau = tau

    def b_hat(self, s, n_on, n_off):
        """The background maximizing the likelihood at fixed s: the root of
        ``n_on/(s + b) + n_off/b = 1 + τ``."""
        t1 = 1 + self.tau
        bq = t1 * s - n_on - n_off
        return (-bq + np.sqrt(bq * bq + 4 * t1 * n_off * s)) / (2 * t1)

    def profile(self, s, n_on, n_off):
        """The profile log-likelihood ``ℓ_p(s) = ℓ(s, b̂(s))`` (up to constants)."""
        b = self.b_hat(s, n_on, n_off)
        mu, mo = s + b, self.tau * b
        with np.errstate(divide="ignore", invalid="ignore"):
            return (np.where(n_on > 0, n_on * np.log(np.maximum(mu, 1e-300)), 0.0) - mu
                    + np.where(n_off > 0, n_off * np.log(np.maximum(mo, 1e-300)), 0.0) - mo)

    def interval(self, data, level=0.95):
        n_on, n_off = (np.asarray(v, dtype=float) for v in data)
        cut = stats.chi2.ppf(level, 1) / 2
        s_hat = np.maximum(n_on - n_off / self.tau, 0.0)
        top = self.profile(s_hat, n_on, n_off)

        def inside(s):
            return cut - (top - self.profile(s, n_on, n_off))

        def bisect(f, lo, hi):              # f(lo) and f(hi) of opposite signs, elementwise
            sign = np.sign(f(lo))
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                move = np.sign(f(mid)) == sign
                lo, hi = np.where(move, mid, lo), np.where(move, hi, mid)
            return 0.5 * (lo + hi)

        zero = np.zeros_like(s_hat)
        lower = np.where(inside(zero) >= 0, 0.0, bisect(inside, zero, s_hat))
        width = 10.0 * np.sqrt(n_on + n_off / self.tau**2) + 10.0
        while np.any(inside(s_hat + width) > 0):
            width = np.where(inside(s_hat + width) > 0, 2.0 * width, width)
        upper = bisect(inside, s_hat, s_hat + width)
        return _scalar(lower), _scalar(upper)


class BootstrapInterval(IntervalMethod):
    """Percentile bootstrap of ``stat`` (default the mean) over the last axis,
    vectorized over leading axes: draws all resample indices in one
    ``rng.integers`` call of shape ``data.shape[:-1] + (n_boot, n)``. It
    undercovers for skewed data and fails for the sample maximum (THEORY.md §9)."""

    def __init__(self, rng, n_boot=1000, stat=np.mean):
        self.rng, self.n_boot, self.stat = rng, n_boot, stat

    def interval(self, data, level=0.95):
        x = np.asarray(data)
        idx = self.rng.integers(0, x.shape[-1], x.shape[:-1] + (self.n_boot, x.shape[-1]))
        reps = self.stat(np.take_along_axis(x[..., None, :], idx, axis=-1), axis=-1)
        a = (1 - level) / 2
        return _scalar(np.quantile(reps, a, axis=-1)), _scalar(np.quantile(reps, 1 - a, axis=-1))


# ============================================================================
#  Chapter 10 — Bayesian Inference
# ============================================================================

class Beta(Distribution):
    """Beta(a, b): the conjugate prior and posterior of a Bernoulli probability."""

    def __init__(self, a, b):
        self.a, self.b = float(a), float(b)

    def pdf(self, x):
        return stats.beta.pdf(x, self.a, self.b)

    def cdf(self, x):
        return special.betainc(self.a, self.b, np.clip(x, 0.0, 1.0))

    def sf(self, x):
        return special.betaincc(self.a, self.b, np.clip(x, 0.0, 1.0))

    def ppf(self, q):
        return special.betaincinv(self.a, self.b, q)

    def isf(self, q):
        return special.betainccinv(self.a, self.b, q)

    def sample(self, rng, n):
        return rng.beta(self.a, self.b, n)

    def mean(self):
        return self.a / (self.a + self.b)

    def var(self):
        s = self.a + self.b
        return self.a * self.b / (s * s * (s + 1.0))


def beta_binomial_update(a, b, k, n) -> tuple[float, float]:
    """Beta(a, b) prior, k successes in n Bernoulli trials -> Beta(a + k, b + n − k)."""
    return a + k, b + n - k


def gamma_poisson_update(alpha, beta, counts) -> tuple[float, float]:
    """Gamma(shape α, rate β) prior on a Poisson mean, then counts ->
    Gamma(α + S, β + n). ``Gamma(½, 0)`` is the (improper) Jeffreys prior.
    (The course's ``Gamma`` class takes a scale: use ``Gamma(α, 1/β)``.)"""
    counts = np.asarray(counts)
    return alpha + float(counts.sum()), beta + counts.size


class JeffreysInterval(IntervalMethod):
    """Equal-tailed credible interval of the Jeffreys posterior
    ``Beta(k + ½, n − k + ½)``; data = (k, n), elementwise in k."""

    def interval(self, data, level=0.95):
        k, n = data
        a, b = beta_binomial_update(0.5, 0.5, np.asarray(k, float), n)
        return (_scalar(special.betaincinv(a, b, (1 - level) / 2)),
                _scalar(special.betaincinv(a, b, (1 + level) / 2)))


def rabi_probability(t, f, a=0.95, b=0.02):
    """Rabi oscillation ``P_up(t) = a sin²(π f t) + b`` with ``f = Ω/2π``
    (t in μs, f in MHz; contrast a, offset b of the running scan)."""
    return a * np.sin(np.pi * f * np.asarray(t)) ** 2 + b


def metropolis_hastings(logpost, x0, step, n, rng):
    """Random-walk Metropolis on a scalar: N(0, step²) proposals, accept when
    ``ln U < ln π(y) − ln π(x)``. Per step it draws one normal, then one
    uniform. Returns (chain of n states, acceptance rate)."""
    chain = np.empty(n)
    x, lp = float(x0), logpost(x0)
    acc = 0
    for i in range(n):
        y = x + step * rng.standard_normal()
        lq = logpost(y)
        if math.log(rng.random()) < lq - lp:
            x, lp = y, lq
            acc += 1
        chain[i] = x
    return chain, acc / n


def gelman_rubin(chains) -> float:
    """Potential scale reduction R̂ of m chains of equal length (rows)
    (Gelman and Rubin 1992): ``√(((n − 1)/n W + B/n)/W)``."""
    c = np.asarray(chains, float)
    n = c.shape[1]
    w = c.var(axis=1, ddof=1).mean()
    b = n * c.mean(axis=1).var(ddof=1)
    return float(math.sqrt(((n - 1) / n * w + b / n) / w))


# ============================================================================
#  Chapter 11 — Least Squares, Model Fitting and Spectral Estimation
# ============================================================================

def linear_fit(X, y, sigma):
    """Weighted least squares by QR of the whitened design (sigma: a scalar or
    one per point). Returns ``(beta, cov = (XᵀWX)⁻¹, χ²_min)``, χ²_min being the
    sum of squared whitened residuals. QR avoids squaring the condition number
    as the normal equations do."""
    X = np.asarray(X, float)
    s = np.broadcast_to(np.asarray(sigma, float), (X.shape[0],))
    Xw, yw = X / s[:, None], np.asarray(y, float) / s
    q, r = np.linalg.qr(Xw)
    beta = np.linalg.solve(r, q.T @ yw)
    rinv = np.linalg.inv(r)
    return beta, rinv @ rinv.T, float(np.sum((yw - Xw @ beta) ** 2))


def rabi_model(t, theta):
    """``rabi_probability`` with the parameters as one vector θ = (f, A, B)."""
    f, a, b = theta
    return rabi_probability(t, f, a, b)


def rabi_jacobian(t, theta) -> np.ndarray:
    """∂P/∂(f, A, B) of ``rabi_model``, one row per time."""
    f, a, b = theta
    s = np.sin(np.pi * f * t)
    return np.column_stack([a * np.pi * t * np.sin(2 * np.pi * f * t), s * s, np.ones_like(t)])


def fit_rabi(t, k, n, theta0, iters=50):
    """Binomial MLE of (f, A, B) from k up-counts of n shots at times t, by
    iteratively reweighted least squares (Gauss–Newton with the model's
    weights ``n/(p(1 − p))``, i.e. Fisher scoring). Stops when every step is
    below 1e-13. Returns (θ̂, the inverse Fisher information at θ̂)."""
    th = np.array(theta0, float)
    y = np.asarray(k, float) / n
    for _ in range(iters):
        p = rabi_model(t, th)
        j = rabi_jacobian(t, th)
        w = n / (p * (1 - p))
        step = np.linalg.solve(j.T @ (w[:, None] * j), j.T @ (w * (y - p)))
        th = th + step
        if np.max(np.abs(step)) < 1e-13:
            break
    p = rabi_model(t, th)
    j = rabi_jacobian(t, th)
    return th, np.linalg.inv(j.T @ ((n / (p * (1 - p)))[:, None] * j))


def pearson_chi2(k, n, p) -> float:
    """Pearson's χ² of binomial counts k of n against model probabilities p."""
    k, p = np.asarray(k, float), np.asarray(p, float)
    return float(np.sum((k - n * p) ** 2 / (n * p * (1 - p))))


def periodogram(x, fs=1.0, window=None):
    """Two-sided periodogram of a complex record (over the last axis):
    ``|Σ w x e^{−i2πfn}|²/(fs Σw²)``, a density whose mean is the noise power
    over fs. Returns (frequencies, values) in FFT order."""
    x = np.asarray(x)
    nn = x.shape[-1]
    w = np.ones(nn) if window is None else np.asarray(window, float)
    return np.fft.fftfreq(nn, 1 / fs), np.abs(np.fft.fft(x * w, axis=-1)) ** 2 / (fs * np.sum(w * w))


def hann(nn) -> np.ndarray:
    """Periodic Hann window ``sin²(πn/N)`` (the one ``scipy.signal.welch`` uses)."""
    return np.sin(np.pi * np.arange(nn) / nn) ** 2


def welch_psd(x, nperseg, fs=1.0, window="hann", overlap=0.5):
    """Welch's (1967) estimate: the average of windowed periodograms of
    segments of length nperseg starting every ``nperseg(1 − overlap)``
    samples. ``window=None, overlap=0`` is Bartlett's method; "hann" with 50 %
    overlap equals ``scipy.signal.welch`` (two-sided, no detrending). ``window``
    is "hann", None (rectangular) or an array of nperseg weights."""
    x = np.asarray(x)
    if isinstance(window, str):
        if window != "hann":
            raise ValueError(f"unknown window {window!r}: use 'hann', None or an array")
        w = hann(nperseg)
    else:
        w = np.ones(nperseg) if window is None else np.asarray(window, dtype=float)
    hop = int(round(nperseg * (1 - overlap)))
    starts = range(0, x.shape[-1] - nperseg + 1, hop)
    segs = np.stack([x[..., s:s + nperseg] for s in starts], axis=-2)
    f, p = periodogram(segs, fs, w)
    return f, p.mean(axis=-2)


def gaussian_clutter_cov(n_pulses, prf, sigma_f, cnr) -> np.ndarray:
    """Pulse-to-pulse covariance of clutter with a Gaussian Doppler spectrum
    of sd sigma_f (Hz) and power ``cnr`` (re noise), plus unit white noise."""
    lag = np.arange(n_pulses)[:, None] - np.arange(n_pulses)[None, :]
    return cnr * np.exp(-2 * np.pi**2 * sigma_f**2 * (lag / prf) ** 2) + np.eye(n_pulses)


def expected_periodogram(cov, window=None) -> np.ndarray:
    """``E[periodogram]`` (fs = 1, FFT bin order) of a zero-mean complex
    Gaussian record with covariance ``cov``: the true spectrum smoothed by the
    window's kernel (leakage included)."""
    nn = cov.shape[0]
    w = np.ones(nn) if window is None else np.asarray(window, float)
    e = np.exp(-2j * np.pi * np.outer(np.arange(nn), np.arange(nn)) / nn) * w[None, :]
    return np.real(np.einsum("kj,jl,kl->k", e, cov, e.conj())) / np.sum(w * w)


# ============================================================================
#  Chapter 12 — Sequential Inference: The Kalman Filter and Sequential Tests
# ============================================================================

def cv_model(T, q, sigma_r):
    """1-D constant-velocity model, state (range m, range rate m/s), with
    continuous white-noise acceleration of spectral density q (m²/s³) and
    range measurements of sd sigma_r (m) every T (s). Returns (F, H, Q, R)."""
    F = np.array([[1.0, T], [0.0, 1.0]])
    H = np.array([[1.0, 0.0]])
    Q = q * np.array([[T**3 / 3, T**2 / 2], [T**2 / 2, T]])
    R = np.array([[sigma_r**2]])
    return F, H, Q, R


class KalmanFilter1D(Estimator):
    """Linear Kalman filter: recursive Bayes for a linear-Gaussian state-space
    model ``x_k = F x_{k−1} + w``, ``z_k = H x_k + v``. State mean ``x`` and
    covariance ``P``; the update uses the Joseph form, which keeps P symmetric
    and positive semidefinite."""

    def __init__(self, F, H, Q, R, x0, P0):
        self.F, self.H, self.Q, self.R = (np.asarray(a, float) for a in (F, H, Q, R))
        self.x, self.P = np.asarray(x0, float).copy(), np.asarray(P0, float).copy()

    def predict(self):
        self.x = self.F @ self.x
        self.P = self.F @ self.P @ self.F.T + self.Q

    def update(self, z):
        """Absorb measurement z; returns (innovation ν, its covariance S)."""
        H, R = self.H, self.R
        nu = np.atleast_1d(z) - H @ self.x
        S = H @ self.P @ H.T + R
        K = self.P @ H.T @ np.linalg.inv(S)
        self.x = self.x + K @ nu
        ikh = np.eye(self.P.shape[0]) - K @ H
        self.P = ikh @ self.P @ ikh.T + K @ R @ K.T
        return nu, S

    def fit(self, data):
        """Predict then update for each measurement; returns (states,
        covariances, NIS ``νᵀS⁻¹ν``), one per measurement."""
        xs, ps, nis = [], [], []
        for z in data:
            self.predict()
            nu, S = self.update(z)
            xs.append(self.x.copy())
            ps.append(self.P.copy())
            nis.append(float(nu @ np.linalg.solve(S, nu)))
        return np.array(xs), np.array(ps), np.array(nis)


def chi2_band(dof, runs, level=0.95) -> tuple[float, float]:
    """Two-sided acceptance band for the average of ``runs`` independent
    χ²(dof) values (NEES and NIS consistency tests)."""
    a = (1 - level) / 2
    return stats.chi2.ppf(a, dof * runs) / runs, stats.chi2.ppf(1 - a, dof * runs) / runs


class SPRT(Test):
    """Wald's sequential probability ratio test for a Bernoulli probability,
    H0: p = p0 against H1: p = p1 (> p0), nominal error rates alpha, beta.
    Log-likelihood ratio steps ``up = ln(p1/p0)``, ``down = ln((1 − p1)/(1 − p0))``;
    thresholds ``lower = ln(β/(1 − α))``, ``upper = ln((1 − β)/α)``."""

    def __init__(self, p0, p1, alpha, beta):
        self.p0, self.p1, self.alpha, self.beta = p0, p1, alpha, beta
        self.up, self.down = math.log(p1 / p0), math.log((1 - p1) / (1 - p0))
        self.lower = math.log(beta / (1 - alpha))
        self.upper = self.threshold(alpha)

    def statistic(self, data) -> float:
        """The log-likelihood ratio of the 0/1 outcomes in data."""
        k = int(np.sum(data))
        return k * self.up + (len(data) - k) * self.down

    def threshold(self, p_fa: float) -> float:
        return math.log((1 - self.beta) / p_fa)

    def decide(self, data, p_fa=None) -> bool:
        """The sequential decision: True when the test, run over the outcomes in
        order, stops by accepting H1. ``p_fa`` sets the upper threshold (default:
        the ``alpha`` given at construction)."""
        upper = self.upper if p_fa is None else self.threshold(p_fa)
        return self.run(data, upper)[0] == 1

    def run(self, data, upper=None):
        """(decision, n): 1 = accept H1, 0 = accept H0, None = no decision in
        the data given; n = outcomes used. ``upper`` overrides the upper threshold."""
        upper = self.upper if upper is None else upper
        s = 0.0
        for i, x in enumerate(data, 1):
            s += self.up if x else self.down
            if s >= upper:
                return 1, i
            if s <= self.lower:
                return 0, i
        return None, len(data)

    def wald_asn(self, p: float) -> float:
        """Wald's approximate expected sample size at p = p0 or p1 (overshoot neglected)."""
        ez = p * self.up + (1 - p) * self.down
        l_h1 = 1 - self.beta if p == self.p1 else self.alpha
        return (l_h1 * self.upper + (1 - l_h1) * self.lower) / ez

    def exact(self, p: float, nmax: int = 3000):
        """Exact (P(accept H1), E[N], P(N > nmax)) at p, by propagating the law
        of the up-count k shot by shot."""
        prob = np.array([1.0])
        p_h1 = en = 0.0
        for n in range(1, nmax + 1):
            new = np.zeros(n + 1)
            new[:-1] += prob * (1 - p)
            new[1:] += prob * p
            k = np.arange(n + 1)
            s = k * self.up + (n - k) * self.down
            hi, lo = s >= self.upper, s <= self.lower
            p_h1 += new[hi].sum()
            en += n * (new[hi].sum() + new[lo].sum())
            new[hi | lo] = 0.0
            prob = new
        return p_h1, en, prob.sum()


def repeated_test_size(n_max, z_crit) -> float:
    """Exact false-alarm probability of a one-sided z test on fair coin flips
    repeated after every flip up to n_max (optional stopping): P(some
    n ≤ n_max has (k − n/2)/√(n/4) > z_crit)."""
    prob, hit = np.array([1.0]), 0.0
    for n in range(1, n_max + 1):
        new = np.zeros(n + 1)
        new[:-1] += prob * 0.5
        new[1:] += prob * 0.5
        rej = (np.arange(n + 1) - n / 2) / math.sqrt(n / 4) > z_crit
        hit += new[rej].sum()
        new[rej] = 0.0
        prob = new
    return float(hit)


def bloch_log_likelihood(theta, phi, counts, shots):
    """Log-likelihood of pure states at polar angle theta, azimuth phi (arrays
    broadcast) for up-counts along x, y, z out of ``shots`` (three numbers)."""
    r = (np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta))
    out = 0.0
    for ri, k, n in zip(r, counts, shots):
        p = np.clip((1 + ri) / 2, 1e-300, 1.0)
        q = np.clip((1 - ri) / 2, 1e-300, 1.0)
        out = out + k * np.log(p) + (n - k) * np.log(q)
    return out
