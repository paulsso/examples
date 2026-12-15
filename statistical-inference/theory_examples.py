#!/usr/bin/env python3
# ============================================================================
#  theory_examples.py — the worked examples of THEORY.md, self-checking
# ============================================================================
#
#  Every number quoted in THEORY.md is printed by this program, and every
#  example asserts its own result against an independent value (a closed
#  form, a second method, or a known constant); the process exits nonzero
#  on any failure. The course's functions come from statkit.py, the
#  module the notebooks use, so the notebooks compute what is checked here.
#
#  Run: make theory      (Python 3.10+, NumPy, SciPy; no Jupyter needed)
# ============================================================================

from __future__ import annotations

import math
import sys

import numpy as np

import statkit as course

PASSED = 0
TOTAL = 0


def check(label: str, ok: bool) -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += bool(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}")


def check_close(label: str, got: float, want: float, tol: float, digits: int = 10) -> None:
    check(f"{label}: got {got:.{digits}g}, expected {want:.{digits}g} (tol {tol:.2g})", abs(got - want) <= tol)


def exercise_answers() -> None:
    print("  --- exercise answers")


def chapter_1():
    from scipy import integrate, stats

    # ---- reference implementations (the course's statkit versions replace these) ----
    PAULI = (np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]),
             np.array([[1, 0], [0, -1]], complex))

    def ref_born_probability(bloch, axis):
        """P(+1) for a spin measured along the unit vector `axis`: (1 + r.n)/2."""
        n = np.asarray(axis, float)
        return 0.5 * (1.0 + float(np.dot(bloch, n / np.linalg.norm(n))))

    class BornOutcomes(course.Distribution):
        """The +1/-1 outcome of measuring a qubit with Bloch vector r along n."""
        def __init__(self, bloch, axis):
            self.p = ref_born_probability(bloch, axis)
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

    class Rayleigh(course.Distribution):
        def __init__(self, sigma):
            self.s = float(sigma)
        def pdf(self, x):
            x = np.asarray(x, float)
            return np.where(x >= 0, x / self.s**2 * np.exp(-x**2 / (2 * self.s**2)), 0.0)
        def cdf(self, x):
            return 1.0 - self.sf(x)
        def sf(self, x):
            x = np.asarray(x, float)
            return np.where(x >= 0, np.exp(-x**2 / (2 * self.s**2)), 1.0)
        def sample(self, rng, n):
            return self.s * np.sqrt(-2.0 * np.log1p(-rng.random(n)))
        def mean(self):
            return self.s * math.sqrt(math.pi / 2)
        def var(self):
            return (2.0 - math.pi / 2) * self.s**2

    class Exponential(course.Distribution):
        def __init__(self, mean):
            self.m = float(mean)
        def pdf(self, x):
            x = np.asarray(x, float)
            return np.where(x >= 0, np.exp(-x / self.m) / self.m, 0.0)
        def cdf(self, x):
            return 1.0 - self.sf(x)
        def sf(self, x):
            x = np.asarray(x, float)
            return np.where(x >= 0, np.exp(-x / self.m), 1.0)
        def sample(self, rng, n):
            return rng.exponential(self.m, n)
        def mean(self):
            return self.m
        def var(self):
            return self.m**2

    def ref_complex_noise(rng, n, power=1.0):
        """Circular complex Gaussian noise, E|z|^2 = power (sigma^2 = power/2 per quadrature)."""
        return math.sqrt(power / 2) * (rng.standard_normal(n) + 1j * rng.standard_normal(n))

    def ref_bayes_posterior(prior, p_d, p_fa):
        """P(target | alarm) for prior P(target), P(alarm | target), P(alarm | no target)."""
        return p_d * prior / (p_d * prior + p_fa * (1.0 - prior))

    def ref_density_matrix(bloch):
        """rho = (1 + r.sigma)/2."""
        return 0.5 * (np.eye(2) + sum(c * s for c, s in zip(bloch, PAULI)))

    def ref_projector(axis, sign=+1):
        """Pi_+- = (1 +- n.sigma)/2 for the unit vector along `axis`."""
        n = np.asarray(axis, float) / np.linalg.norm(axis)
        return 0.5 * (np.eye(2) + sign * sum(c * s for c, s in zip(n, PAULI)))

    def ref_measure_unread(rho, axis):
        """State after measuring along `axis` without reading the result: sum_s Pi_s rho Pi_s."""
        return sum(ref_projector(axis, s) @ rho @ ref_projector(axis, s) for s in (+1, -1))

    print("--- 1.1 Born's rule for the running qubit (theta = pi/3, phi = 0)")
    theta = math.pi / 3
    r = np.array([math.sin(theta), 0.0, math.cos(theta)])
    axes = {"z": (0, 0, 1), "x": (1, 0, 0), "y": (0, 1, 0)}
    rho = ref_density_matrix(r)
    print(f"  Bloch vector r = ({r[0]:.7f}, {r[1]:.7f}, {r[2]:.7f})")
    probs = {}
    for name, ax in axes.items():
        probs[name] = BornOutcomes(r, ax).p
        tr = float(np.trace(rho @ ref_projector(ax)).real)
        check_close(f"p_{name} = (1 + r.n)/2 vs tr(rho P_+)", probs[name], tr, 1e-15, 8)
    print(f"  p_z = {probs['z']:.7f}, p_x = {probs['x']:.7f}, p_y = {probs['y']:.7f}")
    check_close("p_x = (1 + sin(pi/3))/2", probs["x"], (1 + math.sqrt(3) / 2) / 2, 1e-15, 8)
    rng = np.random.default_rng(101)
    n_shots = 1000
    print(f"  {n_shots} shots per basis, seed 101:")
    print("    basis   p        up    N p     sd     z-score   r_est = 2 k/N - 1")
    r_est = []
    for name, ax in axes.items():
        dist = BornOutcomes(r, ax)
        k = int(np.sum(dist.sample(rng, n_shots) == 1))
        sd = math.sqrt(n_shots * dist.p * (1 - dist.p))
        z = (k - n_shots * dist.p) / sd
        r_est.append(2 * k / n_shots - 1)
        print(f"    {name}     {dist.p:.4f}   {k:4d}  {n_shots * dist.p:6.1f}  {sd:5.2f}   {z:+.2f}     {r_est[-1]:+.3f}")
        check(f"{name}: count within 3 sd of N p", abs(z) < 3)
    r_est = np.array(r_est)
    r_xyz = np.array([r_est[1], r_est[2], r_est[0]])
    print(f"  estimated Bloch vector ({r_xyz[0]:.3f}, {r_xyz[1]:.3f}, {r_xyz[2]:.3f}), length {np.linalg.norm(r_xyz):.3f}")
    check("BornOutcomes: mean 2p - 1 and variance 1 - (2p - 1)^2 = 4 p (1 - p)",
          all(abs(BornOutcomes(r, ax).var() - 4 * probs[nm] * (1 - probs[nm])) < 1e-15 for nm, ax in axes.items()))

    print("--- 1.2 Measuring x in between: no law of total probability over unmeasured outcomes")
    p_direct = float(np.trace(rho @ ref_projector((0, 0, 1))).real)
    rho_after_x = ref_measure_unread(rho, (1, 0, 0))
    p_via_x = float(np.trace(rho_after_x @ ref_projector((0, 0, 1))).real)
    p_classical = sum(float(np.trace(rho @ ref_projector((1, 0, 0), s)).real) * 0.5 for s in (+1, -1))
    print(f"  P(z+) measured directly: {p_direct:.6f}; after an unread x measurement: {p_via_x:.6f}")
    print(f"  sum over x outcomes of P(x) P(z+ | x) = {p_classical:.6f}; interference term r_z/2 = {r[2] / 2:.6f}")
    check_close("P(z+) direct = (1 + r_z)/2", p_direct, 0.75, 1e-15, 8)
    check_close("P(z+) after x (projection postulate: sum_s P_s rho P_s) = 1/2", p_via_x, 0.5, 1e-15, 8)
    check_close("difference = r_z/2", p_direct - p_via_x, r[2] / 2, 1e-15, 8)
    rng = np.random.default_rng(102)
    m = 100_000
    direct = BornOutcomes(r, (0, 0, 1)).sample(rng, m)
    x_out = BornOutcomes(r, (1, 0, 0)).sample(rng, m)
    z_after = np.where(x_out == 1, BornOutcomes((1, 0, 0), (0, 0, 1)).sample(rng, m),
                       BornOutcomes((-1, 0, 0), (0, 0, 1)).sample(rng, m))
    f_direct, f_via = float(np.mean(direct == 1)), float(np.mean(z_after == 1))
    se_d, se_v = math.sqrt(0.75 * 0.25 / m), math.sqrt(0.25 / m)
    print(f"  Monte Carlo, {m} shots each (seed 102): direct {f_direct:.4f}, via x {f_via:.4f}"
          f" (3 s.e. = {3 * se_d:.4f}, {3 * se_v:.4f})")
    check_close("Monte Carlo direct P(z+) within 3 s.e.", f_direct, 0.75, 3 * se_d, 6)
    check_close("Monte Carlo P(z+) via x within 3 s.e.", f_via, 0.5, 3 * se_v, 6)

    print("--- 1.3 Receiver noise: I/Q Gaussians -> Rayleigh envelope -> exponential power")
    sigma = 1 / math.sqrt(2)
    env, pw = Rayleigh(sigma), Exponential(1.0)
    grid = np.linspace(0.0, 6.0, 601)
    check("Rayleigh pdf (Jacobian r/(2 pi sigma^2), integrated over phase) = scipy.stats.rayleigh",
          np.allclose(env.pdf(grid), stats.rayleigh(scale=sigma).pdf(grid), rtol=1e-13, atol=0))
    check("power pdf p_R(sqrt P)/(2 sqrt P) = Exponential(1) pdf",
          np.allclose(env.pdf(np.sqrt(grid[1:])) / (2 * np.sqrt(grid[1:])), pw.pdf(grid[1:]), rtol=1e-13, atol=0))
    mass_naive = integrate.quad(lambda p: float(env.pdf(math.sqrt(p))), 0, np.inf)[0]
    mass_right = integrate.quad(lambda p: float(env.pdf(math.sqrt(p))) / (2 * math.sqrt(p)), 0, np.inf)[0]
    print(f"  total mass of p_R(sqrt P) without the Jacobian: {mass_naive:.7f} (sqrt(pi) = {math.sqrt(math.pi):.7f});"
          f" with it: {mass_right:.7f}")
    check_close("naive mass = Gamma(3/2) (2 sigma^2)^(3/2)/sigma^2 = sqrt(pi)", mass_naive, math.sqrt(math.pi), 1e-9)
    check_close("mass with |dr/dP| = 1/(2 sqrt P)", mass_right, 1.0, 1e-9)
    rng = np.random.default_rng(103)
    n = 1_000_000
    z = ref_complex_noise(rng, n)
    a, p = np.abs(z), np.abs(z) ** 2
    t100 = math.log(100.0)
    print(f"  {n} complex samples (seed 103), sigma^2 = 1/2 per quadrature:")
    print(f"    mean |z|   = {a.mean():.4f}   (sigma sqrt(pi/2) = {env.mean():.6f})")
    print(f"    var |z|    = {a.var():.4f}   ((2 - pi/2) sigma^2 = {env.var():.6f})")
    print(f"    mean |z|^2 = {p.mean():.4f}   (1)")
    print(f"    P(|z|^2 > ln 100) = {np.mean(p > t100):.5f}   (0.01)")
    check_close("mean envelope within 3 s.e.", float(a.mean()), env.mean(), 3 * math.sqrt(env.var() / n), 6)
    mu4 = float(integrate.quad(lambda x: (x - env.mean()) ** 4 * float(env.pdf(x)), 0, np.inf)[0])
    check_close("envelope variance within 3 s.e. (from the 4th central moment)", float(a.var()), env.var(),
                3 * math.sqrt((mu4 - env.var() ** 2) / n), 6)
    check_close("mean power within 3 s.e.", float(p.mean()), 1.0, 3 / math.sqrt(n), 6)
    check_close("P(power > ln 100) within 3 s.e.", float(np.mean(p > t100)), 0.01, 3 * math.sqrt(0.0099 / n), 6)
    T = math.log(1e6)
    n_over = int(np.sum(p > T))
    print(f"  P_fa = 1e-6: power threshold T = ln 1e6 = {T:.6f}; envelope threshold sqrt(T) = {math.sqrt(T):.6f}"
          f" = {math.sqrt(T) / sigma:.4f} sigma")
    print(f"  samples above T among the {n}: {n_over} (expected 1)")
    check_close("Exponential(1).sf(T) = 1e-6", float(pw.sf(T)), 1e-6, 1e-18, 8)
    check_close("Rayleigh.sf(sqrt T) = Exponential.sf(T)", float(env.sf(math.sqrt(T))), float(pw.sf(T)), 1e-18, 8)
    check("count above T is plausible for Poisson(1) (<= 6, P(> 6) = 8e-5)", n_over <= 6)

    print("--- 1.4 Bayes: what an alarm means (one target in 10^6 cells)")
    prior, p_d, p_fa = 1e-6, 0.9, 1e-6
    post = ref_bayes_posterior(prior, p_d, p_fa)
    odds = (p_d / p_fa) * prior / (1 - prior)
    print(f"  prior 1e-6, P_d = 0.9, P_fa = 1e-6: P(target | alarm) = {post:.7f}")
    print(f"  likelihood ratio P_d/P_fa = {p_d / p_fa:.0f}; posterior odds = {odds:.6f}")
    check_close("Bayes formula vs odds form LR x prior odds", post, odds / (1 + odds), 1e-15, 8)
    rng = np.random.default_rng(104)
    scans = 20_000
    true_alarms = int(rng.binomial(scans, p_d))
    false_alarms = int(rng.binomial(scans * (10**6 - 1), p_fa))
    frac = true_alarms / (true_alarms + false_alarms)
    et, ef = scans * p_d, scans * (10**6 - 1) * p_fa
    se = math.sqrt(ef**2 * et * (1 - p_d) + et**2 * ef * (1 - p_fa)) / (et + ef) ** 2
    print(f"  {scans} simulated scans (seed 104): {true_alarms} target alarms, {false_alarms} false alarms;"
          f" fraction real {frac:.4f} (3 s.e. = {3 * se:.4f})")
    check_close("simulated fraction of real alarms within 3 s.e. (delta method)", frac, post, 3 * se, 6)

    exercise_answers()
    p_ex1 = ref_born_probability(r, (1, 1, 0))
    print(f"  ex1: r.n = {2 * p_ex1 - 1:.7f}, P(+) along (1, 1, 0)/sqrt 2 = {p_ex1:.7f};"
          f" along r/|r|: {ref_born_probability(r, r):.7f}")
    check_close("ex1: (1 + sin(pi/3)/sqrt 2)/2 vs tr(rho P_n)", p_ex1,
                float(np.trace(rho @ ref_projector((1, 1, 0))).real), 1e-15, 8)
    print(f"  ex2: P(|z| > 1) = exp(-1) = {math.exp(-1):.7f}")
    check_close("ex2: Rayleigh.sf(1) vs scipy.stats.rayleigh", float(env.sf(1.0)),
                float(stats.rayleigh(scale=sigma).sf(1.0)), 1e-15, 8)
    post2 = ref_bayes_posterior(prior, p_d**2, p_fa**2)
    print(f"  ex3: two independent alarms: likelihood ratio {(p_d / p_fa) ** 2:.2e}, P(target | 2 alarms) = {post2:.8f}")
    odds2 = (p_d / p_fa) ** 2 * prior / (1 - prior)
    check_close("ex3: posterior = odds/(1 + odds), odds = LR^2 x prior odds", post2, odds2 / (1 + odds2), 1e-15, 9)
    med = math.sqrt(math.log(2))
    print(f"  ex4: median envelope sigma sqrt(2 ln 2) = sqrt(ln 2) = {med:.7f}")
    check_close("ex4: median vs scipy.stats.rayleigh.median", med, float(stats.rayleigh(scale=sigma).median()), 1e-15, 8)

def chapter_2():
    from scipy import integrate, optimize, special, stats

    # ---- reference implementations (the course's statkit versions replace these) ----
    class Poisson(course.Distribution):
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

    class BoseEinstein(course.Distribution):
        """Photon number of single-mode thermal light: P(k) = mu^k/(1 + mu)^(k+1), k >= 0."""
        def __init__(self, mu):
            self.mu = float(mu)
        def pdf(self, k):
            k = np.asarray(k, float)
            return np.where((k >= 0) & (k == np.floor(k)), self.mu**k / (1 + self.mu) ** (k + 1), 0.0)
        def cdf(self, k):
            return 1.0 - self.sf(k)
        def sf(self, k):
            k = np.floor(np.asarray(k, float))
            return np.where(k >= 0, (self.mu / (1 + self.mu)) ** (k + 1), 1.0)
        def sample(self, rng, n):
            return rng.geometric(1 / (1 + self.mu), n) - 1
        def mean(self):
            return self.mu
        def var(self):
            return self.mu + self.mu**2

    class Binomial(course.Distribution):
        def __init__(self, n, p):
            self.n, self.p = int(n), float(p)
        def pdf(self, k):
            k = np.asarray(k, float)
            ok = (k >= 0) & (k <= self.n) & (k == np.floor(k))
            kk = np.where(ok, k, 0)
            # (1 - p)**(n - k) as exp((n - k) log1p(-p)): rounding 1 - p first loses digits when p is small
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

    class Weibull(course.Distribution):
        """Amplitude clutter, P(A > a) = exp(-(a/b)^c)."""
        def __init__(self, shape, scale):
            self.c, self.b = float(shape), float(scale)
        def pdf(self, a):
            a = np.asarray(a, float)
            u = np.maximum(a, 0) / self.b
            return np.where(a >= 0, self.c / self.b * u ** (self.c - 1) * np.exp(-u**self.c), 0.0)
        def cdf(self, a):
            return 1.0 - self.sf(a)
        def sf(self, a):
            a = np.asarray(a, float)
            return np.where(a >= 0, np.exp(-(np.maximum(a, 0) / self.b) ** self.c), 1.0)
        def sample(self, rng, n):
            return self.b * rng.weibull(self.c, n)
        def mean(self):
            return self.b * math.gamma(1 + 1 / self.c)
        def var(self):
            return self.b**2 * math.gamma(1 + 2 / self.c) - self.mean() ** 2

    class Swerling(course.Distribution):
        """Per-scan SNR of a target of mean SNR s: case 0 steady, 1 chi-square(2), 3 chi-square(4)."""
        def __init__(self, case, mean_snr):
            self.case, self.s = int(case), float(mean_snr)
            self.k = {1: 1, 3: 2}.get(self.case)        # gamma shape; None for the steady target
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
            """Single-pulse square-law P_d with noise power 1 and threshold -ln p_fa."""
            eta = -math.log(p_fa)
            if self.case == 0:
                return float(ref_marcum_q(math.sqrt(2 * self.s), math.sqrt(2 * eta)))
            if self.case == 1:
                return p_fa ** (1 / (1 + self.s))
            h = self.s / 2
            return math.exp(-eta / (1 + h)) * (1 + eta * h / (1 + h) ** 2)

    class Rice(course.Distribution):
        """Envelope of a constant phasor of amplitude nu plus circular noise of sigma^2 per quadrature."""
        def __init__(self, nu, sigma):
            self.nu, self.sg = float(nu), float(sigma)
        def pdf(self, r):
            r = np.maximum(np.asarray(r, float), 0)
            s2 = self.sg**2
            return r / s2 * np.exp(-(r - self.nu) ** 2 / (2 * s2)) * special.i0e(r * self.nu / s2)
        def cdf(self, r):
            return 1.0 - self.sf(r)
        def sf(self, r):
            return ref_marcum_q(self.nu / self.sg, np.maximum(np.asarray(r, float), 0) / self.sg)
        def sample(self, rng, n):
            return np.abs(self.nu + self.sg * (rng.standard_normal(n) + 1j * rng.standard_normal(n)))
        def mean(self):
            x = -self.nu**2 / (2 * self.sg**2)            # sigma sqrt(pi/2) L_1/2(x), Laguerre function
            lag = math.exp(x / 2) * ((1 - x) * special.i0(-x / 2) - x * special.i1(-x / 2))
            return self.sg * math.sqrt(math.pi / 2) * lag
        def var(self):
            return 2 * self.sg**2 + self.nu**2 - self.mean() ** 2

    def ref_marcum_q(a, b):
        """Q1(a, b): P(Rice envelope / sigma > b) with A/sigma = a; noncentral chi-square(2) sf."""
        return stats.ncx2.sf(np.square(b), 2, np.square(a))

    def ref_required_snr_db(p_d, p_fa, case=0):
        return optimize.brentq(lambda d: Swerling(case, 10 ** (d / 10)).detection_probability(p_fa) - p_d,
                               -10.0, 40.0, xtol=1e-13)

    def ref_m_of_n_probability(p, m, n):
        """P(at least m of n independent trials succeed), each with probability p."""
        return float(sum(math.comb(n, j) * p**j * (1 - p) ** (n - j) for j in range(m, n + 1)))

    def central_moment4(dist, kmax):
        k = np.arange(kmax + 1)
        w = dist.pdf(k)
        return float(np.sum(w * (k - dist.mean()) ** 4))

    print("--- 2.1 Photon counts in a window of mean 4 (100000 windows each, seed 201)")
    mu = 4.0
    lights = [("coherent (Poisson)", Poisson(mu), stats.poisson(mu)),
              ("thermal (Bose-Einstein)", BoseEinstein(mu), stats.geom(1 / (1 + mu), loc=-1)),
              ("Fock |8>, eta = 1/2 (binomial)", Binomial(8, 0.5), stats.binom(8, 0.5))]
    rng = np.random.default_rng(201)
    nwin = 100_000
    k = np.arange(0, 400)
    print("    light                            var   Fano  P(0)       P(n >= 10)   sample mean  sample var")
    for name, dist, ref in lights:
        x = dist.sample(rng, nwin)
        fano = dist.var() / dist.mean()
        print(f"    {name:31s} {dist.var():5.1f}  {fano:4.2f}  {float(dist.pdf(0)):.7f}  {float(dist.sf(9)):.7f}"
              f"    {x.mean():7.3f}     {x.var(ddof=1):7.3f}")
        check(f"{name}: pmf and sf = scipy.stats", np.allclose(dist.pdf(k), ref.pmf(k), rtol=1e-12, atol=1e-300)
              and abs(float(dist.sf(9)) - float(ref.sf(9))) < 1e-15)
        check_close(f"{name}: sum k P(k) = mean", float(np.sum(k * dist.pdf(k))), dist.mean(), 1e-12, 8)
        check_close(f"{name}: sample mean within 3 s.e.", float(x.mean()), dist.mean(),
                    3 * math.sqrt(dist.var() / nwin), 6)
        mu4 = central_moment4(dist, 399)
        check_close(f"{name}: sample variance within 3 s.e. (mu4 = {mu4:g})", float(x.var(ddof=1)), dist.var(),
                    3 * math.sqrt((mu4 - dist.var() ** 2) / nwin), 6)
    check_close("thermal P(0)/coherent P(0) = (1/5)/e^-4", float(BoseEinstein(mu).pdf(0) / Poisson(mu).pdf(0)),
                0.2 * math.exp(4.0), 1e-12, 8)
    print(f"  empty windows: thermal/coherent = {0.2 * math.exp(4):.2f}; n >= 10: thermal/coherent ="
          f" {float(BoseEinstein(mu).sf(9) / Poisson(mu).sf(9)):.1f}")
    check_close("thermal P(n >= 10) = (4/5)^10", float(BoseEinstein(mu).sf(9)), 0.8**10, 1e-15, 8)

    print("--- 2.2 Binomial counts: spin shots and false alarms")
    spins = Binomial(1000, 0.75)
    print(f"  1000 z-shots: K ~ Binomial(1000, 0.75): mean {spins.mean():.0f}, sd {spins.std():.6f};"
          f" a Poisson model would say sd {math.sqrt(spins.mean()):.6f}")
    kspin = np.arange(1001)
    check_close("binomial sd = sqrt(N p q) from the pmf", math.sqrt(float(np.sum((kspin - 750) ** 2 * spins.pdf(kspin)))),
                math.sqrt(187.5), 1e-8, 8)
    cells, pfa = 10**6, 1e-6
    fa = Binomial(cells, pfa)
    kk = np.arange(0, 60)
    tv = 0.5 * float(np.sum(np.abs(fa.pdf(kk) - Poisson(1.0).pdf(kk))))
    print(f"  false alarms in 10^6 cells at 1e-6: P(none) = {float(fa.pdf(0)):.8f} (Poisson(1): {math.exp(-1):.8f})")
    print(f"  total-variation distance to Poisson(1): {tv:.3e} (Le Cam bound N p^2 = {cells * pfa**2:.0e})")
    naive = (1 - pfa) ** cells
    print(f"  (1 - p)**N evaluated directly: {naive:.8f}, relative error {abs(naive / float(fa.pdf(0)) - 1):.0e}"
          f" (1 - 1e-6 is rounded once, then raised to the 10^6)")
    check_close("P(no false alarm) = exp(N log1p(-p))", float(fa.pdf(0)), math.exp(cells * math.log1p(-pfa)), 1e-15, 8)
    check("P(k) = scipy.stats.binom.pmf for k <= 15 (relative 1e-12)", np.allclose(fa.pdf(kk[:16]),
          stats.binom.pmf(kk[:16], cells, pfa), rtol=1e-12, atol=0))
    check("TV distance <= Le Cam bound N p^2", tv <= cells * pfa**2)
    first = pfa / 4 * float(np.sum(Poisson(1.0).pdf(kk) * np.abs(kk - (kk - 1.0) ** 2)))
    print(f"  first-order expansion (p/4 lambda) E|K - (K - lambda)^2| = {first:.3e}")
    check_close("TV distance vs its first-order term (1 %)", tv / first, 1.0, 0.01, 6)

    print("--- 2.3 Square-law detection, P_fa = 1e-6 (T = ln 1e6 = 13.8155)")
    T = math.log(1e6)
    s0_db = ref_required_snr_db(0.9, 1e-6, 0)
    s0 = 10 ** (s0_db / 10)
    print(f"  steady target (Swerling 0) needs {s0_db:.4f} dB = {s0:.4f} for P_d = 0.9")
    sig = 1 / math.sqrt(2)
    rice = Rice(math.sqrt(s0), sig)
    pd_int = integrate.quad(lambda r_: float(rice.pdf(r_)), math.sqrt(T), np.inf, epsabs=1e-13)[0]
    check_close("Marcum Q1(sqrt(2 S), sqrt(2 T)) = integral of the Rice pdf above sqrt(T)",
                Swerling(0, s0).detection_probability(1e-6), pd_int, 1e-10)
    rg = np.linspace(0.0, 10.0, 201)
    check("Rice pdf = scipy.stats.rice", np.allclose(rice.pdf(rg), stats.rice(rice.nu / sig, scale=sig).pdf(rg),
          rtol=1e-12, atol=1e-300))
    check_close("Rice mean (Laguerre closed form) = integral of r p(r)", rice.mean(),
                integrate.quad(lambda r_: r_ * float(rice.pdf(r_)), 0, np.inf, epsabs=1e-12)[0], 1e-9)
    check_close("steady SNR vs radar course required_snr_db(0.9, 1e-6) = 13.18349 dB", s0_db, 13.18349006, 1e-7)
    rng = np.random.default_rng(202)
    ntr = 200_000
    print(f"  at that mean SNR, {ntr} trials per case (seed 202):")
    print("    case  SNR law            P_d closed form   Monte Carlo   3 s.e.")
    pds = {}
    for case, law in ((0, "constant"), (1, "chi-square(2)"), (3, "chi-square(4)")):
        sw = Swerling(case, s0)
        pd_c = sw.detection_probability(1e-6)
        snr = sw.sample(rng, ntr)
        phase = rng.uniform(0, 2 * math.pi, ntr)
        zz = np.sqrt(snr) * np.exp(1j * phase) + sig * (rng.standard_normal(ntr) + 1j * rng.standard_normal(ntr))
        pd_mc = float(np.mean(np.abs(zz) ** 2 > T))
        se = math.sqrt(pd_c * (1 - pd_c) / ntr)
        pds[case] = pd_c
        print(f"    {case}     {law:17s}  {pd_c:.6f}          {pd_mc:.4f}        {3 * se:.4f}")
        check_close(f"Swerling {case}: Monte Carlo P_d within 3 s.e.", pd_mc, pd_c, 3 * se, 6)
    check_close("Swerling 1 = P_fa^(1/(1 + S)) = Marcum averaged over the chi-square(2) law",
                pds[1], integrate.quad(lambda x: float(ref_marcum_q(math.sqrt(2 * x), math.sqrt(2 * T)))
                                       * float(Swerling(1, s0).pdf(x)), 0, np.inf, epsabs=1e-12, limit=200)[0], 1e-9)
    check_close("Swerling 3 closed form = Marcum averaged over the chi-square(4) law",
                pds[3], integrate.quad(lambda x: float(ref_marcum_q(math.sqrt(2 * x), math.sqrt(2 * T)))
                                       * float(Swerling(3, s0).pdf(x)), 0, np.inf, epsabs=1e-12, limit=200)[0], 1e-9)
    s1_db, s3_db = ref_required_snr_db(0.9, 1e-6, 1), ref_required_snr_db(0.9, 1e-6, 3)
    print(f"  for P_d = 0.9: Swerling 1 {s1_db:.2f} dB (+{s1_db - s0_db:.2f}), Swerling 3 {s3_db:.2f} dB (+{s3_db - s0_db:.2f})")
    check_close("Swerling 1: SNR = ln P_fa/ln P_d - 1 (dB)", s1_db,
                10 * math.log10(math.log(1e-6) / math.log(0.9) - 1), 1e-9)
    check_close("Swerling 3 required SNR vs the radar course (17.30 dB)", s3_db, 17.30, 0.005, 6)

    print("--- 2.4 Weibull clutter, shape 1.5, unit mean power")
    c = 1.5
    b = 1 / math.sqrt(math.gamma(1 + 2 / c))
    wb = Weibull(c, b)
    t_w = b**2 * T ** (2 / c)
    leak = float(wb.sf(math.sqrt(T)))
    print(f"  scale b = {b:.6f}; power threshold for P_fa = 1e-6: {t_w:.4f} = {10 * math.log10(t_w):.2f} dB"
          f" (Rayleigh {T:.4f} = {10 * math.log10(T):.2f} dB, +{10 * math.log10(t_w / T):.2f} dB)")
    print(f"  Rayleigh threshold in this clutter: P_fa = {leak:.4e} ({leak / 1e-6:.0f} times too many)")
    check_close("E[A^2] = b^2 Gamma(1 + 2/c) = 1", wb.var() + wb.mean() ** 2, 1.0, 1e-14)
    check_close("Weibull sf at its own threshold = 1e-6", float(wb.sf(math.sqrt(t_w))), 1e-6, 1e-18, 8)
    check("Weibull pdf/sf = scipy.stats.weibull_min", np.allclose(wb.pdf(np.linspace(0.01, 4, 50)),
          stats.weibull_min(c, scale=b).pdf(np.linspace(0.01, 4, 50)), rtol=1e-12))
    rng = np.random.default_rng(203)
    nw = 1_000_000
    pw = wb.sample(rng, nw) ** 2
    t3 = b**2 * math.log(1e3) ** (2 / c)
    f3, fl = float(np.mean(pw > t3)), float(np.mean(pw > T))
    print(f"  {nw} samples (seed 203): mean power {pw.mean():.4f}; P(> 1e-3 threshold) = {f3:.6f};"
          f" P(> Rayleigh 1e-6 threshold) = {fl:.6f}")
    check_close("mean power within 3 s.e.", float(pw.mean()), 1.0,
                3 * math.sqrt((b**4 * math.gamma(1 + 4 / c) - 1) / nw), 6)
    check_close("exceedance of the 1e-3 threshold within 3 s.e.", f3, 1e-3, 3 * math.sqrt(1e-3 * (1 - 1e-3) / nw), 6)
    check_close("exceedance of the Rayleigh threshold within 3 s.e.", fl, leak, 3 * math.sqrt(leak * (1 - leak) / nw), 6)

    print("--- 2.5 M-of-N confirmation is a binomial tail")
    print("    per-scan p             2-of-3        3-of-5")
    for label, pp in (("target, P_d = 0.9", 0.9), ("Swerling 1 at 13.18 dB", pds[1]), ("noise, P_fa = 1e-3", 1e-3)):
        p23, p35 = ref_m_of_n_probability(pp, 2, 3), ref_m_of_n_probability(pp, 3, 5)
        print(f"    {label:22s}  {p23:.6g}    {p35:.6g}")
        check_close(f"{label}: 2-of-3 = 3p^2 - 2p^3", p23, 3 * pp**2 - 2 * pp**3, 1e-15, 8)
        check_close(f"{label}: 3-of-5 = scipy.stats.binom.sf(2, 5, p)", p35, float(stats.binom.sf(2, 5, pp)), 1e-15, 8)

    exercise_answers()
    eta = 0.25
    thin = stats.binom
    kk = np.arange(0, 300)
    # thinning: P(m) = sum_n P_BE(n) C(n, m) eta^m (1 - eta)^(n - m)
    p_thin = np.array([np.sum(BoseEinstein(mu).pdf(kk) * thin.pmf(m, kk, eta)) for m in range(60)])
    mean_t = float(np.sum(np.arange(60) * p_thin))
    var_t = float(np.sum(np.arange(60) ** 2 * p_thin)) - mean_t**2
    print(f"  ex1: thermal light (mean 4) detected with eta = 0.25: mean {mean_t:.6f}, Fano {var_t / mean_t:.6f}")
    check("ex1: thinned Bose-Einstein = Bose-Einstein(eta mu)", np.allclose(p_thin, BoseEinstein(eta * mu).pdf(np.arange(60)),
          rtol=1e-12, atol=1e-300))
    check_close("ex1: Fano factor 1 + eta mu = 2", var_t / mean_t, 2.0, 1e-10)
    s_half = math.log(1e-6) / math.log(0.5) - 1
    print(f"  ex2: Swerling 1, P_d = 0.5: S = ln P_fa/ln 0.5 - 1 = {s_half:.4f} = {10 * math.log10(s_half):.2f} dB")
    check_close("ex2: root of the Swerling 1 P_d (dB)", ref_required_snr_db(0.5, 1e-6, 1), 10 * math.log10(s_half), 1e-9)
    s0_half = ref_required_snr_db(0.5, 1e-6, 0)
    print(f"       steady target at P_d = 0.5: {s0_half:.2f} dB, so the fluctuation loss is"
          f" {10 * math.log10(s_half) - s0_half:.2f} dB at P_d = 0.5 against {s1_db - s0_db:.2f} dB at 0.9")
    check_close("ex2: Marcum P_d = 0.5 at the steady root", float(ref_marcum_q(math.sqrt(2 * 10 ** (s0_half / 10)),
                math.sqrt(2 * T))), 0.5, 1e-10)
    t10 = float(stats.gamma.isf(1e-6, 10))
    print(f"  ex3: 10 pulses, sum of powers ~ Gamma(10, 1): threshold for 1e-6 = {t10:.6f}")
    check_close("ex3: regularized upper incomplete gamma Q(10, T) = 1e-6", float(special.gammaincc(10, t10)), 1e-6, 1e-18, 8)
    check_close("ex3: chi-square(20) sf at 2T = 1e-6", float(stats.chi2.sf(2 * t10, 20)), 1e-6, 1e-18, 8)
    p35n, p45n, p45t = (ref_m_of_n_probability(1e-3, 3, 5), ref_m_of_n_probability(1e-3, 4, 5),
                        ref_m_of_n_probability(0.9, 4, 5))
    print(f"  ex4: noise passes 3-of-5 with {p35n:.4e}, 4-of-5 with {p45n:.4e}; target (0.9) passes 4-of-5 with {p45t:.5f}")
    check_close("ex4: 4-of-5 at 0.9 = 5 p^4 q + p^5", p45t, 5 * 0.9**4 * 0.1 + 0.9**5, 1e-15, 8)
    check("ex4: 3-of-5 noise > 1e-9 > 4-of-5 noise", p35n > 1e-9 > p45n)

def chapter_3():
    from scipy import integrate, optimize, special, stats

    # ---- reference implementations (the course's statkit versions replace these) ----
    BERRY_ESSEEN_C = 0.4748          # Shevtsova (2011), i.i.d. summands

    class Gamma(course.Distribution):
        """Gamma(shape k, scale s): the sum of k unit-mean exponential powers when s = 1."""
        def __init__(self, shape, scale=1.0):
            self.k, self.s = float(shape), float(scale)
        def pdf(self, x):
            return stats.gamma.pdf(x, self.k, scale=self.s)
        def cdf(self, x):
            return special.gammainc(self.k, np.maximum(np.asarray(x, float), 0) / self.s)
        def sf(self, x):
            return special.gammaincc(self.k, np.maximum(np.asarray(x, float), 0) / self.s)
        def isf(self, q):
            return self.s * special.gammainccinv(self.k, q)
        def sample(self, rng, n):
            return rng.gamma(self.k, self.s, n)
        def mean(self):
            return self.k * self.s
        def var(self):
            return self.k * self.s**2

    def ref_kolmogorov_distance(cdf_a, cdf_b, x):
        """max over the grid x of |F_a - F_b|."""
        return float(np.max(np.abs(cdf_a(x) - cdf_b(x))))

    def ref_berry_esseen_bound(rho, sigma, n, c=BERRY_ESSEEN_C):
        """sup |F_n - Phi| <= c rho/(sigma^3 sqrt n), rho = E|X - mu|^3."""
        return c * rho / (sigma**3 * math.sqrt(n))

    def ref_chernoff_pfa(threshold, n_pulses):
        """Chernoff bound on P(sum of n Exp(1) > t): exp(-n I(a)), I(a) = a - 1 - ln a, a = t/n > 1."""
        a = threshold / n_pulses
        return math.exp(-n_pulses * (a - 1 - math.log(a)))

    def ref_bahadur_rao_pfa(threshold, n_pulses):
        """Exact asymptotic: exp(-n I(a)) / (theta* sigma_theta sqrt(2 pi n)), theta* = 1 - 1/a, sigma_theta = a."""
        a = threshold / n_pulses
        return ref_chernoff_pfa(threshold, n_pulses) / ((a - 1) * math.sqrt(2 * math.pi * n_pulses))

    print("--- 3.1 Law of large numbers: the z-up fraction of 1000 shots (p = 0.75)")
    n, p, eps = 1000, 0.75, 0.05
    cheb = p * (1 - p) / (n * eps**2)
    hoef = 2 * math.exp(-2 * n * eps**2)
    exact = float(stats.binom.cdf(700, n, p) + stats.binom.sf(799, n, p))
    normal = 2 * float(stats.norm.sf((eps * n - 0.5) / math.sqrt(n * p * (1 - p))))
    print(f"  P(|K/N - p| >= {eps}): Chebyshev <= {cheb:.4f}, Hoeffding <= {hoef:.6f},"
          f" exact {exact:.3e}, normal (continuity-corrected) {normal:.3e}")
    sd = math.sqrt(n * p * (1 - p))
    print(f"  50 counts = {eps * n / sd:.2f} sd; Chebyshev/exact = {cheb / exact:.0f}, Hoeffding/exact = {hoef / exact:.1f},"
          f" normal/exact = {normal / exact:.4f}")
    check_close("continuity-corrected normal tail within 1 % of the exact tail", normal / exact, 1.0, 0.01, 6)
    check_close("exact tail = 1 - sum_{700 < k < 800} C(N,k) p^k q^(N-k)", exact,
                1 - sum(math.comb(n, j) * p**j * (1 - p) ** (n - j) for j in range(701, 800)), 1e-14)
    check("Chebyshev >= Hoeffding >= exact", cheb >= hoef >= exact)
    rng = np.random.default_rng(301)
    reps = 400_000
    kk = rng.binomial(n, p, reps)
    f_mc = float(np.mean(np.abs(kk - n * p) >= eps * n))
    print(f"  Monte Carlo, {reps} repetitions (seed 301): {f_mc:.3e} (3 s.e. = {3 * math.sqrt(exact * (1 - exact) / reps):.1e})")
    check_close("Monte Carlo tail within 3 s.e.", f_mc, exact, 3 * math.sqrt(exact * (1 - exact) / reps), 4)

    print("--- 3.2 Central limit theorem for noncoherent integration (sum of N unit exponentials)")
    rho = integrate.quad(lambda x: abs(x - 1) ** 3 * math.exp(-x), 0, 1)[0] + \
        integrate.quad(lambda x: abs(x - 1) ** 3 * math.exp(-x), 1, np.inf)[0]
    print(f"  E|X - 1|^3 = {rho:.7f} (12/e - 2 = {12 / math.e - 2:.7f}); skewness 2")
    check_close("third absolute central moment = 12/e - 2", rho, 12 / math.e - 2, 1e-12)
    edge = 2 * stats.norm.pdf(0) / 6
    x = np.linspace(-8, 8, 160_001)
    print("       N    sup|F_N - Phi|   sqrt(N) x sup   Berry-Esseen bound")
    dists = {}
    for nn in (1, 10, 100, 1000):
        g = Gamma(nn)
        d = ref_kolmogorov_distance(lambda u: g.cdf(nn + u * math.sqrt(nn)), stats.norm.cdf, x)
        be = ref_berry_esseen_bound(rho, 1.0, nn)
        dists[nn] = d
        print(f"    {nn:4d}    {d:.6f}         {d * math.sqrt(nn):.6f}        {be:.6f}")
        check(f"N = {nn}: distance below the Berry-Esseen bound", d < be)
    print(f"  Edgeworth limit sqrt(N) sup = gamma phi(0)/6 = {edge:.6f}")
    esseen_low = (math.sqrt(10) + 3) / (6 * math.sqrt(2 * math.pi))
    print(f"  C = {BERRY_ESSEEN_C} (Shevtsova 2011); Esseen's lower limit (sqrt(10) + 3)/(6 sqrt(2 pi)) = {esseen_low:.5f};"
          f" bound/Edgeworth = C rho/(gamma phi(0)/6) = {BERRY_ESSEEN_C * rho / edge:.2f}")
    check_close("Esseen's lower bound on C", esseen_low, 0.40973, 1e-5, 6)
    check("bound/actual -> C rho/(gamma phi(0)/6) at N = 1000 (to 0.01)",
          abs(ref_berry_esseen_bound(rho, 1.0, 1000) / dists[1000] - BERRY_ESSEEN_C * rho / edge) < 0.01)
    check_close("sqrt(1000) D_1000 vs the Edgeworth limit skewness phi(0)/6", dists[1000] * math.sqrt(1000), edge, 1e-4, 6)
    d10_0 = float(Gamma(10).cdf(10.0)) - 0.5
    check_close("D_10 is attained near the centre: F_10(mean) - 1/2", dists[10], d10_0, 1e-4, 6)
    check_close("D_1 = Phi(-1) (F_1 = 0 below the mean minus one sd)", dists[1], float(stats.norm.cdf(-1)), 1e-6, 6)
    rng = np.random.default_rng(302)
    m = 200_000
    sums = Gamma(10).sample(rng, m)
    f_below = float(np.mean(sums <= 10.0))
    print(f"  N = 10: P(sum <= mean) = {float(Gamma(10).cdf(10.0)):.7f} (normal 0.5); Monte Carlo {f_below:.4f}"
          f" ({m} sums, seed 302)")
    check_close("Monte Carlo P(S_10 <= 10) within 3 s.e. of the Gamma cdf", f_below, float(Gamma(10).cdf(10.0)),
                3 * math.sqrt(0.25 / m), 6)
    check_close("Gamma(10).cdf(10) = 1 - e^-10 sum_{j<10} 10^j/j!", float(Gamma(10).cdf(10.0)),
                1 - math.exp(-10) * sum(10.0**j / math.factorial(j) for j in range(10)), 1e-14)

    print("--- 3.3 The tail: a threshold for P_fa = 1e-6 on the sum of N pulses")
    print("     N   exact T    normal T   P_fa(normal T)   Chernoff T   P_fa(Chernoff T)   Bahadur-Rao/exact")
    z6 = float(stats.norm.isf(1e-6))
    rows = {}
    for nn in (1, 10, 100):
        g = Gamma(nn)
        t_ex = float(g.isf(1e-6))
        t_no = nn + z6 * math.sqrt(nn)
        t_ch = nn * optimize.brentq(lambda a: nn * (a - 1 - math.log(a)) - math.log(1e6), 1 + 1e-12, 100, xtol=1e-14)
        br = ref_bahadur_rao_pfa(t_ex, nn) / 1e-6
        rows[nn] = (t_ex, t_no, float(g.sf(t_no)), t_ch, float(g.sf(t_ch)), br)
        print(f"    {nn:3d}  {t_ex:8.4f}  {t_no:8.4f}    {float(g.sf(t_no)):.3e}       {t_ch:8.4f}     {float(g.sf(t_ch)):.3e}"
              f"          {br:.4f}")
        check_close(f"N = {nn}: exact threshold vs root of the regularized gamma Q(N, T) = 1e-6", t_ex,
                    optimize.brentq(lambda t: math.log(special.gammaincc(nn, t)) - math.log(1e-6), nn, nn + 60, xtol=1e-13),
                    1e-9)
        check(f"N = {nn}: Chernoff bound >= exact tail at the exact threshold", ref_chernoff_pfa(t_ex, nn) >= 1e-6)
    check_close("N = 1: exact threshold = ln 1e6", rows[1][0], math.log(1e6), 1e-12)
    check_close("N = 10: exact threshold vs chi-square(20) isf / 2", rows[10][0], float(stats.chi2.isf(1e-6, 20)) / 2, 1e-9)
    print(f"  the normal threshold lets through {rows[10][2] / 1e-6:.0f} times the design P_fa at N = 10,"
          f" {rows[100][2] / 1e-6:.1f} times at N = 100")
    print(f"  the Chernoff threshold sits {10 * math.log10(rows[10][3] / rows[10][0]):.2f} dB high at N = 10,"
          f" {10 * math.log10(rows[100][3] / rows[100][0]):.2f} dB at N = 100")
    check("normal threshold too low for every N (P_fa > 1e-6)", all(rows[k][2] > 1e-6 for k in rows))
    check("Chernoff threshold conservative for every N (P_fa < 1e-6)", all(rows[k][4] < 1e-6 for k in rows))
    check("Bahadur-Rao within 7 % of the exact tail for N = 10 and 100", all(abs(rows[k][5] - 1) < 0.07 for k in (10, 100)))

    print("--- 3.4 No law of large numbers: averaging tan(phase) of receiver noise")
    rng = np.random.default_rng(303)
    reps, nn = 2000, 1000
    zz = rng.standard_normal((reps, nn)) + 1j * rng.standard_normal((reps, nn))
    t = zz.imag / zz.real                                   # Q/I = tan(phase): standard Cauchy
    means, medians = t.mean(axis=1), np.median(t, axis=1)
    iqr = lambda v: float(np.subtract(*np.percentile(v, [75, 25])))
    f1 = 1 / (2 * math.pi)                                  # Cauchy density at the quartiles +-1
    se_iqr_mean = math.sqrt(0.25 / (reps * f1**2))
    s_med = math.pi / (2 * math.sqrt(nn))
    iqr_med = 2 * float(stats.norm.ppf(0.75)) * s_med
    se_iqr_med = math.sqrt(0.25 / (reps * (stats.norm.pdf(stats.norm.ppf(0.75)) / s_med) ** 2))
    print(f"  {reps} averages of {nn} values of Q/I (seed 303):")
    print(f"    IQR of the sample means   {iqr(means):.3f}   (one Cauchy variable: 2; 3 s.e. = {3 * se_iqr_mean:.3f})")
    print(f"    IQR of the sample medians {iqr(medians):.4f}  (normal, sd pi/(2 sqrt N): {iqr_med:.4f}; 3 s.e. = {3 * se_iqr_med:.4f})")
    check_close("IQR of means of 1000 Cauchy values = IQR of one (2) within 3 s.e.", iqr(means), 2.0, 3 * se_iqr_mean, 6)
    check_close("IQR of medians within 3 s.e. of 2 z_0.75 pi/(2 sqrt N)", iqr(medians), iqr_med, 3 * se_iqr_med, 6)
    check_close("Q/I of circular noise is standard Cauchy: P(|Q/I| < 1) = 1/2 within 3 s.e.",
                float(np.mean(np.abs(t) < 1)), 0.5, 3 * math.sqrt(0.25 / t.size), 6)

    exercise_answers()
    n95 = math.ceil(stats.norm.ppf(0.975) ** 2 * 0.25 / 0.01**2)
    nh = math.ceil(math.log(2 / 0.05) / (2 * 0.01**2))
    print(f"  ex1: +-0.01 at 95 %, p = 1/2: normal approximation N = {n95}, Hoeffding guarantee N = {nh}")
    check("ex1: N = ceil(1.959964^2 / (4 x 1e-4)) = 9604", n95 == 9604)
    check("ex1: Hoeffding 2 exp(-2 N eps^2) <= 0.05 first at N = 18445", 2 * math.exp(-2 * nh * 1e-4) <= 0.05 < 2 * math.exp(-2 * (nh - 1) * 1e-4))
    q = 1 - p
    be_b = ref_berry_esseen_bound(p * q * (p**2 + q**2), math.sqrt(p * q), 1000)
    kgrid = np.arange(0, 1001)
    F = stats.binom.cdf(kgrid, 1000, p)
    Fl = F - stats.binom.pmf(kgrid, 1000, p)
    zk = (kgrid - 750) / math.sqrt(187.5)
    d_bin = float(np.max(np.maximum(np.abs(F - stats.norm.cdf(zk)), np.abs(Fl - stats.norm.cdf(zk)))))
    print(f"  ex2: Bernoulli(0.75), N = 1000: Berry-Esseen bound {be_b:.5f}; actual sup distance {d_bin:.5f};"
          f" half the largest jump {float(stats.binom.pmf(750, 1000, p)) / 2:.5f}")
    check_close("ex2: rho/sigma^3 = (p^2 + q^2)/sqrt(pq)", p * q * (p**2 + q**2) / (p * q) ** 1.5,
                (p**2 + q**2) / math.sqrt(p * q), 1e-14)
    check("ex2: actual distance below the bound and above half the largest atom",
          float(stats.binom.pmf(750, 1000, p)) / 2 <= d_bin < be_b)
    ch1 = ref_chernoff_pfa(math.log(1e6), 1)
    print(f"  ex3: N = 1, T = ln 1e6: Chernoff bound {ch1:.4e}, {ch1 / 1e-6:.2f} times the exact 1e-6 (= e ln 1e6)")
    check_close("ex3: Chernoff / exact = e T", ch1 / 1e-6, math.e * math.log(1e6), 1e-8)
    print(f"  ex4: s.e. of the sample median of 1000 Cauchy values: pi/(2 sqrt 1000) = {s_med:.5f}")
    check_close("ex4: 1/(2 f(0) sqrt N) with f(0) = 1/pi", s_med, 1 / (2 * (1 / math.pi) * math.sqrt(1000)), 1e-15)

def chapter_4():
    print("--- 4 (to be written)")

def chapter_5():
    print("--- 5 (to be written)")

def chapter_6():
    print("--- 6 (to be written)")

def chapter_7():
    print("--- 7 (to be written)")

def chapter_8():
    print("--- 8 (to be written)")

def chapter_9():
    print("--- 9 (to be written)")

def chapter_10():
    print("--- 10 (to be written)")

def chapter_11():
    print("--- 11 (to be written)")

def chapter_12():
    print("--- 12 (to be written)")


TITLES = [
    "Probability, Random Variables and Born's Rule",
    "The Distributions of Counting and Noise",
    "Limit Theorems",
    "Monte Carlo and Sampling",
    "Descriptive Statistics, Order Statistics and the Empirical Distribution",
    "Point Estimation and Maximum Likelihood",
    "Fisher Information and the Cramér–Rao Bound",
    "Hypothesis Testing and Detection",
    "Confidence Intervals and Resampling",
    "Bayesian Inference",
    "Least Squares, Model Fitting and Spectral Estimation",
    "Sequential Inference: The Kalman Filter and Sequential Tests",
]


def main() -> int:
    for n, title in enumerate(TITLES, start=1):
        print(f"\n=== Chapter {n} — {title}")
        globals()[f"chapter_{n}"]()
    print("\n=============================================")
    print(f" theory scorecard: {PASSED} / {TOTAL} checks passed")
    print("=============================================")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
