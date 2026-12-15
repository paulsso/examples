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


def course_vs_reference() -> None:
    print("  --- statkit against the reference implementations")


def agree(label: str, got, want, rtol: float = 0.0, atol: float = 0.0) -> None:
    """statkit's result against the chapter's reference implementation, on the
    worked example's inputs: identical (the default; NaN equals NaN) or within
    rtol/atol, elementwise. Lists and tuples are compared leaf by leaf."""
    def leaves(v):
        return [u for item in v for u in leaves(item)] if isinstance(v, (tuple, list)) else [v]
    a, b = leaves(got), leaves(want)
    ok = len(a) == len(b)
    for x, y in zip(a, b):
        x, y = np.asarray(x), np.asarray(y)
        if x.shape != y.shape:
            ok = False
        elif rtol == 0 and atol == 0:
            ok &= bool(np.array_equal(x, y, equal_nan=x.dtype.kind in "fc" and y.dtype.kind in "fc"))
        else:
            ok &= bool(np.allclose(x, y, rtol=rtol, atol=atol, equal_nan=True))
    how = "identical" if rtol == 0 and atol == 0 else ", ".join(
        f"{k} {v:.0e}" for k, v in (("rel", rtol), ("abs", atol)) if v)
    check(f"statkit {label} = reference ({how})", ok)


def chapter_1():
    from scipy import integrate, stats

    # ---- reference implementations: the chapter uses statkit's versions and checks them against these at its end ----
    PAULI = (np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]),
             np.array([[1, 0], [0, -1]], complex))

    def ref_born_probability(bloch, axis):
        """P(+1) for a spin measured along the unit vector `axis`: (1 + r.n)/2."""
        n = np.asarray(axis, float)
        return 0.5 * (1.0 + float(np.dot(bloch, n / np.linalg.norm(n))))

    class RefBornOutcomes(course.Distribution):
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

    class RefRayleigh(course.Distribution):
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

    class RefExponential(course.Distribution):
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
    rho = course.density_matrix(r)
    print(f"  Bloch vector r = ({r[0]:.7f}, {r[1]:.7f}, {r[2]:.7f})")
    probs = {}
    for name, ax in axes.items():
        probs[name] = course.BornOutcomes(r, ax).p
        tr = float(np.trace(rho @ course.projector(ax)).real)
        check_close(f"p_{name} = (1 + r.n)/2 vs tr(rho P_+)", probs[name], tr, 1e-15, 8)
    print(f"  p_z = {probs['z']:.7f}, p_x = {probs['x']:.7f}, p_y = {probs['y']:.7f}")
    check_close("p_x = (1 + sin(pi/3))/2", probs["x"], (1 + math.sqrt(3) / 2) / 2, 1e-15, 8)
    rng = np.random.default_rng(101)
    n_shots = 1000
    print(f"  {n_shots} shots per basis, seed 101:")
    print("    basis   p        up    N p     sd     z-score   r_est = 2 k/N - 1")
    r_est = []
    for name, ax in axes.items():
        dist = course.BornOutcomes(r, ax)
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
          all(abs(course.BornOutcomes(r, ax).var() - 4 * probs[nm] * (1 - probs[nm])) < 1e-15 for nm, ax in axes.items()))

    print("--- 1.2 Measuring x in between: no law of total probability over unmeasured outcomes")
    p_direct = float(np.trace(rho @ course.projector((0, 0, 1))).real)
    rho_after_x = course.measure_unread(rho, (1, 0, 0))
    p_via_x = float(np.trace(rho_after_x @ course.projector((0, 0, 1))).real)
    p_classical = sum(float(np.trace(rho @ course.projector((1, 0, 0), s)).real) * 0.5 for s in (+1, -1))
    print(f"  P(z+) measured directly: {p_direct:.6f}; after an unread x measurement: {p_via_x:.6f}")
    print(f"  sum over x outcomes of P(x) P(z+ | x) = {p_classical:.6f}; interference term r_z/2 = {r[2] / 2:.6f}")
    check_close("P(z+) direct = (1 + r_z)/2", p_direct, 0.75, 1e-15, 8)
    check_close("P(z+) after x (projection postulate: sum_s P_s rho P_s) = 1/2", p_via_x, 0.5, 1e-15, 8)
    check_close("difference = r_z/2", p_direct - p_via_x, r[2] / 2, 1e-15, 8)
    rng = np.random.default_rng(102)
    m = 100_000
    direct = course.BornOutcomes(r, (0, 0, 1)).sample(rng, m)
    x_out = course.BornOutcomes(r, (1, 0, 0)).sample(rng, m)
    z_after = np.where(x_out == 1, course.BornOutcomes((1, 0, 0), (0, 0, 1)).sample(rng, m),
                       course.BornOutcomes((-1, 0, 0), (0, 0, 1)).sample(rng, m))
    f_direct, f_via = float(np.mean(direct == 1)), float(np.mean(z_after == 1))
    se_d, se_v = math.sqrt(0.75 * 0.25 / m), math.sqrt(0.25 / m)
    print(f"  Monte Carlo, {m} shots each (seed 102): direct {f_direct:.4f}, via x {f_via:.4f}"
          f" (3 s.e. = {3 * se_d:.4f}, {3 * se_v:.4f})")
    check_close("Monte Carlo direct P(z+) within 3 s.e.", f_direct, 0.75, 3 * se_d, 6)
    check_close("Monte Carlo P(z+) via x within 3 s.e.", f_via, 0.5, 3 * se_v, 6)

    print("--- 1.3 Receiver noise: I/Q Gaussians -> Rayleigh envelope -> exponential power")
    sigma = 1 / math.sqrt(2)
    env, pw = course.Rayleigh(sigma), course.Exponential(1.0)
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
    z = course.complex_noise(rng, n)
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
    post = course.bayes_posterior(prior, p_d, p_fa)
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
    p_ex1 = course.born_probability(r, (1, 1, 0))
    print(f"  ex1: r.n = {2 * p_ex1 - 1:.7f}, P(+) along (1, 1, 0)/sqrt 2 = {p_ex1:.7f};"
          f" along r/|r|: {course.born_probability(r, r):.7f}")
    check_close("ex1: (1 + sin(pi/3)/sqrt 2)/2 vs tr(rho P_n)", p_ex1,
                float(np.trace(rho @ course.projector((1, 1, 0))).real), 1e-15, 8)
    print(f"  ex2: P(|z| > 1) = exp(-1) = {math.exp(-1):.7f}")
    check_close("ex2: Rayleigh.sf(1) vs scipy.stats.rayleigh", float(env.sf(1.0)),
                float(stats.rayleigh(scale=sigma).sf(1.0)), 1e-15, 8)
    post2 = course.bayes_posterior(prior, p_d**2, p_fa**2)
    print(f"  ex3: two independent alarms: likelihood ratio {(p_d / p_fa) ** 2:.2e}, P(target | 2 alarms) = {post2:.8f}")
    odds2 = (p_d / p_fa) ** 2 * prior / (1 - prior)
    check_close("ex3: posterior = odds/(1 + odds), odds = LR^2 x prior odds", post2, odds2 / (1 + odds2), 1e-15, 9)
    med = math.sqrt(math.log(2))
    print(f"  ex4: median envelope sigma sqrt(2 ln 2) = sqrt(ln 2) = {med:.7f}")
    check_close("ex4: median vs scipy.stats.rayleigh.median", med, float(stats.rayleigh(scale=sigma).median()), 1e-15, 8)

    course_vs_reference()
    agree("born_probability (x, y, z, (1, 1, 0), r)", [course.born_probability(r, ax) for ax in (*axes.values(), (1, 1, 0), r)],
          [ref_born_probability(r, ax) for ax in (*axes.values(), (1, 1, 0), r)])
    pts = np.array([-2.0, -1.0, 0.0, 0.5, 1.0, 2.0])
    for name, ax in axes.items():
        cb, rb = course.BornOutcomes(r, ax), RefBornOutcomes(r, ax)
        agree(f"BornOutcomes(r, {name}): p, pmf, cdf, mean, var",
              (cb.p, cb.pdf(pts), cb.cdf(pts), cb.mean(), cb.var()), (rb.p, rb.pdf(pts), rb.cdf(pts), rb.mean(), rb.var()))
    agree("BornOutcomes.sample: 1000 shots per basis, seed 101",
          [course.BornOutcomes(r, ax).sample(rng_, 1000) for rng_ in [np.random.default_rng(101)] for ax in axes.values()],
          [RefBornOutcomes(r, ax).sample(rng_, 1000) for rng_ in [np.random.default_rng(101)] for ax in axes.values()])
    agree("density_matrix, projector(z, +-), measure_unread(rho, x)",
          (course.density_matrix(r), course.projector((0, 0, 1)), course.projector((0, 0, 1), -1),
           course.measure_unread(rho, (1, 0, 0))),
          (ref_density_matrix(r), ref_projector((0, 0, 1)), ref_projector((0, 0, 1), -1), ref_measure_unread(rho, (1, 0, 0))))
    ce, re_ = course.Rayleigh(sigma), RefRayleigh(sigma)
    agree("Rayleigh(1/sqrt 2): pdf, sf on [0, 6], mean, var", (ce.pdf(grid), ce.sf(grid), ce.mean(), ce.var()),
          (re_.pdf(grid), re_.sf(grid), re_.mean(), re_.var()))
    agree("Rayleigh.cdf = 1 - sf (statkit uses -expm1)", ce.cdf(grid), re_.cdf(grid), atol=1e-15)
    agree("Rayleigh.sample, seed 103", ce.sample(np.random.default_rng(103), 1000), re_.sample(np.random.default_rng(103), 1000))
    cx, rx = course.Exponential(1.0), RefExponential(1.0)
    agree("Exponential(1): pdf, sf on [0, 6], mean, var", (cx.pdf(grid), cx.sf(grid), cx.mean(), cx.var()),
          (rx.pdf(grid), rx.sf(grid), rx.mean(), rx.var()))
    agree("Exponential.cdf = 1 - sf (statkit uses -expm1)", cx.cdf(grid), rx.cdf(grid), atol=1e-15)
    agree("Exponential.sample (rng.exponential), seed 103", cx.sample(np.random.default_rng(103), 1000),
          rx.sample(np.random.default_rng(103), 1000))
    agree("complex_noise, seed 103", course.complex_noise(np.random.default_rng(103), n),
          ref_complex_noise(np.random.default_rng(103), n))
    agree("bayes_posterior (one and two alarms)", (course.bayes_posterior(prior, p_d, p_fa), course.bayes_posterior(prior, p_d**2, p_fa**2)),
          (ref_bayes_posterior(prior, p_d, p_fa), ref_bayes_posterior(prior, p_d**2, p_fa**2)))

def chapter_2():
    from scipy import integrate, optimize, special, stats

    # ---- reference implementations: the chapter uses statkit's versions and checks them against these at its end ----
    class RefPoisson(course.Distribution):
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

    class RefBoseEinstein(course.Distribution):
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

    class RefBinomial(course.Distribution):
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

    class RefWeibull(course.Distribution):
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

    class RefSwerling(course.Distribution):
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

    class RefRice(course.Distribution):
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
        return optimize.brentq(lambda d: RefSwerling(case, 10 ** (d / 10)).detection_probability(p_fa) - p_d,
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
    lights = [("coherent (Poisson)", course.Poisson(mu), stats.poisson(mu)),
              ("thermal (Bose-Einstein)", course.BoseEinstein(mu), stats.geom(1 / (1 + mu), loc=-1)),
              ("Fock |8>, eta = 1/2 (binomial)", course.Binomial(8, 0.5), stats.binom(8, 0.5))]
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
    check_close("thermal P(0)/coherent P(0) = (1/5)/e^-4", float(course.BoseEinstein(mu).pdf(0) / course.Poisson(mu).pdf(0)),
                0.2 * math.exp(4.0), 1e-12, 8)
    print(f"  empty windows: thermal/coherent = {0.2 * math.exp(4):.2f}; n >= 10: thermal/coherent ="
          f" {float(course.BoseEinstein(mu).sf(9) / course.Poisson(mu).sf(9)):.1f}")
    check_close("thermal P(n >= 10) = (4/5)^10", float(course.BoseEinstein(mu).sf(9)), 0.8**10, 1e-15, 8)

    print("--- 2.2 Binomial counts: spin shots and false alarms")
    spins = course.Binomial(1000, 0.75)
    print(f"  1000 z-shots: K ~ Binomial(1000, 0.75): mean {spins.mean():.0f}, sd {spins.std():.6f};"
          f" a Poisson model would say sd {math.sqrt(spins.mean()):.6f}")
    kspin = np.arange(1001)
    check_close("binomial sd = sqrt(N p q) from the pmf", math.sqrt(float(np.sum((kspin - 750) ** 2 * spins.pdf(kspin)))),
                math.sqrt(187.5), 1e-8, 8)
    cells, pfa = 10**6, 1e-6
    fa = course.Binomial(cells, pfa)
    kk = np.arange(0, 60)
    tv = 0.5 * float(np.sum(np.abs(fa.pdf(kk) - course.Poisson(1.0).pdf(kk))))
    print(f"  false alarms in 10^6 cells at 1e-6: P(none) = {float(fa.pdf(0)):.8f} (Poisson(1): {math.exp(-1):.8f})")
    print(f"  total-variation distance to Poisson(1): {tv:.3e} (Le Cam bound N p^2 = {cells * pfa**2:.0e})")
    naive = (1 - pfa) ** cells
    print(f"  (1 - p)**N evaluated directly: {naive:.8f}, relative error {abs(naive / float(fa.pdf(0)) - 1):.0e}"
          f" (1 - 1e-6 is rounded once, then raised to the 10^6)")
    check_close("P(no false alarm) = exp(N log1p(-p))", float(fa.pdf(0)), math.exp(cells * math.log1p(-pfa)), 1e-15, 8)
    check("P(k) = scipy.stats.binom.pmf for k <= 15 (relative 1e-12)", np.allclose(fa.pdf(kk[:16]),
          stats.binom.pmf(kk[:16], cells, pfa), rtol=1e-12, atol=0))
    check("TV distance <= Le Cam bound N p^2", tv <= cells * pfa**2)
    first = pfa / 4 * float(np.sum(course.Poisson(1.0).pdf(kk) * np.abs(kk - (kk - 1.0) ** 2)))
    print(f"  first-order expansion (p/4 lambda) E|K - (K - lambda)^2| = {first:.3e}")
    check_close("TV distance vs its first-order term (1 %)", tv / first, 1.0, 0.01, 6)

    print("--- 2.3 Square-law detection, P_fa = 1e-6 (T = ln 1e6 = 13.8155)")
    T = math.log(1e6)
    s0_db = course.required_snr_db(0.9, 1e-6, 0)
    s0 = 10 ** (s0_db / 10)
    print(f"  steady target (Swerling 0) needs {s0_db:.4f} dB = {s0:.4f} for P_d = 0.9")
    sig = 1 / math.sqrt(2)
    rice = course.Rice(math.sqrt(s0), sig)
    pd_int = integrate.quad(lambda r_: float(rice.pdf(r_)), math.sqrt(T), np.inf, epsabs=1e-13)[0]
    check_close("Marcum Q1(sqrt(2 S), sqrt(2 T)) = integral of the Rice pdf above sqrt(T)",
                course.Swerling(0, s0).detection_probability(1e-6), pd_int, 1e-10)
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
        sw = course.Swerling(case, s0)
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
                pds[1], integrate.quad(lambda x: float(course.marcum_q(math.sqrt(2 * x), math.sqrt(2 * T)))
                                       * float(course.Swerling(1, s0).pdf(x)), 0, np.inf, epsabs=1e-12, limit=200)[0], 1e-9)
    check_close("Swerling 3 closed form = Marcum averaged over the chi-square(4) law",
                pds[3], integrate.quad(lambda x: float(course.marcum_q(math.sqrt(2 * x), math.sqrt(2 * T)))
                                       * float(course.Swerling(3, s0).pdf(x)), 0, np.inf, epsabs=1e-12, limit=200)[0], 1e-9)
    s1_db, s3_db = course.required_snr_db(0.9, 1e-6, 1), course.required_snr_db(0.9, 1e-6, 3)
    print(f"  for P_d = 0.9: Swerling 1 {s1_db:.2f} dB (+{s1_db - s0_db:.2f}), Swerling 3 {s3_db:.2f} dB (+{s3_db - s0_db:.2f})")
    check_close("Swerling 1: SNR = ln P_fa/ln P_d - 1 (dB)", s1_db,
                10 * math.log10(math.log(1e-6) / math.log(0.9) - 1), 1e-9)
    check_close("Swerling 3 required SNR vs the radar course (17.30 dB)", s3_db, 17.30, 0.005, 6)

    print("--- 2.4 Weibull clutter, shape 1.5, unit mean power")
    c = 1.5
    b = 1 / math.sqrt(math.gamma(1 + 2 / c))
    wb = course.Weibull(c, b)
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
        p23, p35 = course.m_of_n_probability(pp, 2, 3), course.m_of_n_probability(pp, 3, 5)
        print(f"    {label:22s}  {p23:.6g}    {p35:.6g}")
        check_close(f"{label}: 2-of-3 = 3p^2 - 2p^3", p23, 3 * pp**2 - 2 * pp**3, 1e-15, 8)
        check_close(f"{label}: 3-of-5 = scipy.stats.binom.sf(2, 5, p)", p35, float(stats.binom.sf(2, 5, pp)), 1e-15, 8)

    exercise_answers()
    eta = 0.25
    thin = stats.binom
    kk = np.arange(0, 300)
    # thinning: P(m) = sum_n P_BE(n) C(n, m) eta^m (1 - eta)^(n - m)
    p_thin = np.array([np.sum(course.BoseEinstein(mu).pdf(kk) * thin.pmf(m, kk, eta)) for m in range(60)])
    mean_t = float(np.sum(np.arange(60) * p_thin))
    var_t = float(np.sum(np.arange(60) ** 2 * p_thin)) - mean_t**2
    print(f"  ex1: thermal light (mean 4) detected with eta = 0.25: mean {mean_t:.6f}, Fano {var_t / mean_t:.6f}")
    check("ex1: thinned Bose-Einstein = Bose-Einstein(eta mu)", np.allclose(p_thin, course.BoseEinstein(eta * mu).pdf(np.arange(60)),
          rtol=1e-12, atol=1e-300))
    check_close("ex1: Fano factor 1 + eta mu = 2", var_t / mean_t, 2.0, 1e-10)
    s_half = math.log(1e-6) / math.log(0.5) - 1
    print(f"  ex2: Swerling 1, P_d = 0.5: S = ln P_fa/ln 0.5 - 1 = {s_half:.4f} = {10 * math.log10(s_half):.2f} dB")
    check_close("ex2: root of the Swerling 1 P_d (dB)", course.required_snr_db(0.5, 1e-6, 1), 10 * math.log10(s_half), 1e-9)
    s0_half = course.required_snr_db(0.5, 1e-6, 0)
    print(f"       steady target at P_d = 0.5: {s0_half:.2f} dB, so the fluctuation loss is"
          f" {10 * math.log10(s_half) - s0_half:.2f} dB at P_d = 0.5 against {s1_db - s0_db:.2f} dB at 0.9")
    check_close("ex2: Marcum P_d = 0.5 at the steady root", float(course.marcum_q(math.sqrt(2 * 10 ** (s0_half / 10)),
                math.sqrt(2 * T))), 0.5, 1e-10)
    t10 = float(stats.gamma.isf(1e-6, 10))
    print(f"  ex3: 10 pulses, sum of powers ~ Gamma(10, 1): threshold for 1e-6 = {t10:.6f}")
    check_close("ex3: regularized upper incomplete gamma Q(10, T) = 1e-6", float(special.gammaincc(10, t10)), 1e-6, 1e-18, 8)
    check_close("ex3: chi-square(20) sf at 2T = 1e-6", float(stats.chi2.sf(2 * t10, 20)), 1e-6, 1e-18, 8)
    p35n, p45n, p45t = (course.m_of_n_probability(1e-3, 3, 5), course.m_of_n_probability(1e-3, 4, 5),
                        course.m_of_n_probability(0.9, 4, 5))
    print(f"  ex4: noise passes 3-of-5 with {p35n:.4e}, 4-of-5 with {p45n:.4e}; target (0.9) passes 4-of-5 with {p45t:.5f}")
    check_close("ex4: 4-of-5 at 0.9 = 5 p^4 q + p^5", p45t, 5 * 0.9**4 * 0.1 + 0.9**5, 1e-15, 8)
    check("ex4: 3-of-5 noise > 1e-9 > 4-of-5 noise", p35n > 1e-9 > p45n)

    course_vs_reference()
    k = np.arange(0, 400)
    refs = {"Poisson": RefPoisson(mu), "BoseEinstein": RefBoseEinstein(mu), "Binomial": RefBinomial(8, 0.5)}
    for (name, dist, _), rd in zip(lights, refs.values()):
        agree(f"{type(dist).__name__}: pmf, sf, mean, var ({name})", (dist.pdf(k), dist.sf(k), dist.mean(), dist.var()),
              (rd.pdf(k), rd.sf(k), rd.mean(), rd.var()))
        agree(f"{type(dist).__name__}.cdf", dist.cdf(k), rd.cdf(k), rtol=1e-14, atol=1e-16)
    rng_c, rng_r = np.random.default_rng(201), np.random.default_rng(201)
    agree("Poisson, BoseEinstein, Binomial samples in turn, seed 201",
          [d.sample(rng_c, nwin) for _, d, _ in lights], [d.sample(rng_r, nwin) for d in refs.values()])
    agree("Binomial(1e6, 1e-6) pmf, k < 60", fa.pdf(np.arange(60)), RefBinomial(cells, pfa).pdf(np.arange(60)))
    xg = np.linspace(0.0, 60.0, 241)
    for case in (0, 1, 3):
        cs, rs = course.Swerling(case, s0), RefSwerling(case, s0)
        agree(f"Swerling({case}): detection_probability, pdf, cdf, mean, var",
              (cs.detection_probability(1e-6), cs.pdf(xg), cs.cdf(xg), cs.mean(), cs.var()),
              (rs.detection_probability(1e-6), rs.pdf(xg), rs.cdf(xg), rs.mean(), rs.var()))
        agree(f"Swerling({case}).sample, seed 202", cs.sample(np.random.default_rng(202), 1000),
              rs.sample(np.random.default_rng(202), 1000))
    rr = RefRice(math.sqrt(s0), sig)
    agree("Rice: pdf, sf, mean, var", (rice.pdf(rg), rice.sf(rg), rice.mean(), rice.var()), (rr.pdf(rg), rr.sf(rg), rr.mean(), rr.var()))
    nu35 = 10 ** (35 / 20)                       # 35 dB, where unscaled I0, I1 overflow in the mean
    r35 = lambda x: x / sig**2 * np.exp(-(x - nu35) ** 2 / (2 * sig**2)) * special.i0e(x * nu35 / sig**2)
    m35 = integrate.quad(lambda x: x * r35(x), nu35 - 40 * sig, nu35 + 40 * sig, epsabs=1e-12, epsrel=1e-13)[0]
    check_close("statkit Rice.mean at 35 dB vs the integral of x p(x)", course.Rice(nu35, sig).mean(), m35, 1e-9)
    agree("Rice.sample", rice.sample(np.random.default_rng(202), 1000), rr.sample(np.random.default_rng(202), 1000))
    wr, ag = RefWeibull(c, b), np.linspace(0.0, 6.0, 241)
    agree("Weibull(1.5): pdf, sf, mean, var", (wb.pdf(ag), wb.sf(ag), wb.mean(), wb.var()), (wr.pdf(ag), wr.sf(ag), wr.mean(), wr.var()))
    agree("Weibull.cdf = 1 - sf (statkit uses -expm1)", wb.cdf(ag), wr.cdf(ag), atol=1e-15)
    agree("Weibull.sample, seed 203", wb.sample(np.random.default_rng(203), nw), wr.sample(np.random.default_rng(203), nw))
    ab = np.linspace(0.0, 8.0, 33)
    agree("marcum_q on a grid of (a, b)", course.marcum_q(ab[:, None], ab[None, :]), ref_marcum_q(ab[:, None], ab[None, :]))
    agree("required_snr_db (0.9 and 0.5; cases 0, 1, 3)",
          [course.required_snr_db(pd_, 1e-6, cs_) for pd_ in (0.9, 0.5) for cs_ in (0, 1, 3)],
          [ref_required_snr_db(pd_, 1e-6, cs_) for pd_ in (0.9, 0.5) for cs_ in (0, 1, 3)])
    agree("m_of_n_probability (2-of-3, 3-of-5, 4-of-5)",
          [course.m_of_n_probability(pp, m_, n_) for pp in (0.9, pds[1], 1e-3) for m_, n_ in ((2, 3), (3, 5), (4, 5))],
          [ref_m_of_n_probability(pp, m_, n_) for pp in (0.9, pds[1], 1e-3) for m_, n_ in ((2, 3), (3, 5), (4, 5))])

def chapter_3():
    from scipy import integrate, optimize, special, stats

    # ---- reference implementations: the chapter uses statkit's versions and checks them against these at its end ----
    BERRY_ESSEEN_C = 0.4748          # Shevtsova (2011), i.i.d. summands

    class RefGamma(course.Distribution):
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
        g = course.Gamma(nn)
        d = course.kolmogorov_distance(lambda u: g.cdf(nn + u * math.sqrt(nn)), stats.norm.cdf, x)
        be = course.berry_esseen_bound(rho, 1.0, nn)
        dists[nn] = d
        print(f"    {nn:4d}    {d:.6f}         {d * math.sqrt(nn):.6f}        {be:.6f}")
        check(f"N = {nn}: distance below the Berry-Esseen bound", d < be)
    print(f"  Edgeworth limit sqrt(N) sup = gamma phi(0)/6 = {edge:.6f}")
    esseen_low = (math.sqrt(10) + 3) / (6 * math.sqrt(2 * math.pi))
    print(f"  C = {course.BERRY_ESSEEN_C} (Shevtsova 2011); Esseen's lower limit (sqrt(10) + 3)/(6 sqrt(2 pi)) = {esseen_low:.5f};"
          f" bound/Edgeworth = C rho/(gamma phi(0)/6) = {course.BERRY_ESSEEN_C * rho / edge:.2f}")
    check_close("Esseen's lower bound on C", esseen_low, 0.40973, 1e-5, 6)
    check("bound/actual -> C rho/(gamma phi(0)/6) at N = 1000 (to 0.01)",
          abs(course.berry_esseen_bound(rho, 1.0, 1000) / dists[1000] - course.BERRY_ESSEEN_C * rho / edge) < 0.01)
    check_close("sqrt(1000) D_1000 vs the Edgeworth limit skewness phi(0)/6", dists[1000] * math.sqrt(1000), edge, 1e-4, 6)
    d10_0 = float(course.Gamma(10).cdf(10.0)) - 0.5
    check_close("D_10 is attained near the centre: F_10(mean) - 1/2", dists[10], d10_0, 1e-4, 6)
    check_close("D_1 = Phi(-1) (F_1 = 0 below the mean minus one sd)", dists[1], float(stats.norm.cdf(-1)), 1e-6, 6)
    rng = np.random.default_rng(302)
    m = 200_000
    sums = course.Gamma(10).sample(rng, m)
    f_below = float(np.mean(sums <= 10.0))
    print(f"  N = 10: P(sum <= mean) = {float(course.Gamma(10).cdf(10.0)):.7f} (normal 0.5); Monte Carlo {f_below:.4f}"
          f" ({m} sums, seed 302)")
    check_close("Monte Carlo P(S_10 <= 10) within 3 s.e. of the Gamma cdf", f_below, float(course.Gamma(10).cdf(10.0)),
                3 * math.sqrt(0.25 / m), 6)
    check_close("Gamma(10).cdf(10) = 1 - e^-10 sum_{j<10} 10^j/j!", float(course.Gamma(10).cdf(10.0)),
                1 - math.exp(-10) * sum(10.0**j / math.factorial(j) for j in range(10)), 1e-14)

    print("--- 3.3 The tail: a threshold for P_fa = 1e-6 on the sum of N pulses")
    print("     N   exact T    normal T   P_fa(normal T)   Chernoff T   P_fa(Chernoff T)   Bahadur-Rao/exact")
    z6 = float(stats.norm.isf(1e-6))
    rows = {}
    for nn in (1, 10, 100):
        g = course.Gamma(nn)
        t_ex = float(g.isf(1e-6))
        t_no = nn + z6 * math.sqrt(nn)
        t_ch = nn * optimize.brentq(lambda a: nn * (a - 1 - math.log(a)) - math.log(1e6), 1 + 1e-12, 100, xtol=1e-14)
        br = course.bahadur_rao_pfa(t_ex, nn) / 1e-6
        rows[nn] = (t_ex, t_no, float(g.sf(t_no)), t_ch, float(g.sf(t_ch)), br)
        print(f"    {nn:3d}  {t_ex:8.4f}  {t_no:8.4f}    {float(g.sf(t_no)):.3e}       {t_ch:8.4f}     {float(g.sf(t_ch)):.3e}"
              f"          {br:.4f}")
        check_close(f"N = {nn}: exact threshold vs root of the regularized gamma Q(N, T) = 1e-6", t_ex,
                    optimize.brentq(lambda t: math.log(special.gammaincc(nn, t)) - math.log(1e-6), nn, nn + 60, xtol=1e-13),
                    1e-9)
        check(f"N = {nn}: Chernoff bound >= exact tail at the exact threshold", course.chernoff_pfa(t_ex, nn) >= 1e-6)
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
    be_b = course.berry_esseen_bound(p * q * (p**2 + q**2), math.sqrt(p * q), 1000)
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
    ch1 = course.chernoff_pfa(math.log(1e6), 1)
    print(f"  ex3: N = 1, T = ln 1e6: Chernoff bound {ch1:.4e}, {ch1 / 1e-6:.2f} times the exact 1e-6 (= e ln 1e6)")
    check_close("ex3: Chernoff / exact = e T", ch1 / 1e-6, math.e * math.log(1e6), 1e-8)
    print(f"  ex4: s.e. of the sample median of 1000 Cauchy values: pi/(2 sqrt 1000) = {s_med:.5f}")
    check_close("ex4: 1/(2 f(0) sqrt N) with f(0) = 1/pi", s_med, 1 / (2 * (1 / math.pi) * math.sqrt(1000)), 1e-15)

    course_vs_reference()
    agree("BERRY_ESSEEN_C", course.BERRY_ESSEEN_C, BERRY_ESSEEN_C)
    xs = np.linspace(0.0, 1200.0, 2401)
    for nn in (1, 10, 100, 1000):
        cg, rg_ = course.Gamma(nn), RefGamma(nn)
        agree(f"Gamma({nn}): pdf, cdf, sf, isf(1e-6), mean, var",
              (cg.pdf(xs), cg.cdf(xs), cg.sf(xs), cg.isf(1e-6), cg.mean(), cg.var()),
              (rg_.pdf(xs), rg_.cdf(xs), rg_.sf(xs), rg_.isf(1e-6), rg_.mean(), rg_.var()))
    agree("Gamma(10).sample, seed 302", course.Gamma(10).sample(np.random.default_rng(302), m),
          RefGamma(10).sample(np.random.default_rng(302), m))
    g10 = course.Gamma(10)
    agree("kolmogorov_distance (N = 10, 160001-point grid)",
          course.kolmogorov_distance(lambda u: g10.cdf(10 + u * math.sqrt(10)), stats.norm.cdf, x),
          ref_kolmogorov_distance(lambda u: g10.cdf(10 + u * math.sqrt(10)), stats.norm.cdf, x))
    agree("berry_esseen_bound (exponential, N = 1 .. 1000; Bernoulli)",
          [course.berry_esseen_bound(rho, 1.0, nn) for nn in (1, 10, 100, 1000)] + [be_b],
          [ref_berry_esseen_bound(rho, 1.0, nn) for nn in (1, 10, 100, 1000)]
          + [ref_berry_esseen_bound(p * q * (p**2 + q**2), math.sqrt(p * q), 1000)])
    agree("chernoff_pfa and bahadur_rao_pfa at the exact thresholds",
          [(course.chernoff_pfa(rows[nn][0], nn), course.bahadur_rao_pfa(rows[nn][0], nn)) for nn in rows],
          [(ref_chernoff_pfa(rows[nn][0], nn), ref_bahadur_rao_pfa(rows[nn][0], nn)) for nn in rows])

def chapter_4():
        from scipy import integrate, optimize, signal, stats

        # Reference implementations of the statkit functions this chapter uses.
        # They subclass the module's abstract base classes; the chapter computes
        # with statkit's versions and checks them against these at its end.
        class RefExponential(course.Distribution):
            """Exponential law with the given mean: the square-law noise power."""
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
                return -self.mu * np.log1p(-np.asarray(u, float))
            def sample(self, rng, n):
                return self.ppf(rng.random(n))          # inverse transform
            def mean(self):
                return self.mu
            def var(self):
                return self.mu ** 2

        class RefRayleigh(course.Distribution):
            """Rayleigh envelope with per-quadrature standard deviation sigma."""
            def __init__(self, sigma):
                self.s = float(sigma)
            def pdf(self, a):
                a = np.maximum(np.asarray(a, float), 0)
                return a / self.s ** 2 * np.exp(-a * a / (2 * self.s ** 2))
            def cdf(self, a):
                return -np.expm1(-np.maximum(np.asarray(a, float), 0) ** 2 / (2 * self.s ** 2))
            def ppf(self, u):
                return self.s * np.sqrt(-2 * np.log1p(-np.asarray(u, float)))
            def sample(self, rng, n):
                return self.ppf(rng.random(n))
            def mean(self):
                return self.s * math.sqrt(math.pi / 2)
            def var(self):
                return (4 - math.pi) / 2 * self.s ** 2

        class RefBornOutcomes(course.Distribution):
            """The +1/-1 outcome of measuring a qubit with Bloch vector r along n (as in Chapter 1)."""
            def __init__(self, bloch, axis):
                n_ = np.asarray(axis, float)
                self.p = 0.5 * (1 + float(np.dot(bloch, n_ / np.linalg.norm(n_))))
            def pdf(self, x):
                x = np.asarray(x, float)
                return np.where(x == 1, self.p, np.where(x == -1, 1 - self.p, 0.0))
            def cdf(self, x):
                x = np.asarray(x, float)
                return np.where(x < -1, 0.0, np.where(x < 1, 1 - self.p, 1.0))
            def sample(self, rng, n):                     # discrete inverse transform: up when U < p
                return np.where(rng.random(n) < self.p, 1, -1)
            def mean(self):
                return 2 * self.p - 1
            def var(self):
                return 1 - (2 * self.p - 1) ** 2

        def ref_inverse_transform(ppf, rng, n):
            return ppf(rng.random(n))

        def ref_box_muller(rng, n, sigma=1.0):
            u1, u2 = rng.random(n), rng.random(n)
            r = sigma * np.sqrt(-2 * np.log1p(-u1))
            return r * np.cos(2 * np.pi * u2), r * np.sin(2 * np.pi * u2)

        def ref_rejection_sample(pdf, propose, proposal_pdf, m, rng, n_proposals):
            y = propose(rng, n_proposals)
            keep = rng.random(n_proposals) * m * proposal_pdf(y) < pdf(y)
            return y[keep], float(np.mean(keep))

        def ref_optimal_is_scale(threshold):
            # minimizes the second moment s e^{-(2-1/s)T}/(2-1/s): T l^2 - 2(T+1) l + 2 = 0 with l = 1/s
            return threshold / ((threshold + 1) - math.sqrt(threshold ** 2 + 1))

        def ref_importance_sampling_pfa(threshold, n_samples, rng, scale):
            x = ref_inverse_transform(RefExponential(scale).ppf, rng, n_samples)   # a receiver `scale` times noisier
            w = np.where(x > threshold, scale * np.exp(-x * (1 - 1 / scale)), 0.0)   # p(x)/q(x) on hits
            return float(w.mean()), float(w.std(ddof=1) / math.sqrt(n_samples))

        def is_moment(k, s, t):
            # E_q[(w 1{x>t})^k] = s^(k-1) e^{-(k-(k-1)/s) t} / (k - (k-1)/s), finite for s > (k-1)/k
            a = k - (k - 1) / s
            return s ** (k - 1) * math.exp(-a * t) / a

        def ref_ar1_chain(rho, n, rng, n_chains=None):
            shape = (n,) if n_chains is None else (n_chains, n)
            e = rng.standard_normal(shape)
            e[..., 0] /= math.sqrt(1 - rho * rho)                  # start in the stationary law
            return signal.lfilter([math.sqrt(1 - rho * rho)], [1, -rho], e, axis=-1)

        def tau_and_window(x, c=6.0):
            # tau_int(W) = 1/2 + sum_{t=1}^{W} rho(t), summed to the smallest W >= c tau_int(W) (Madras and Sokal)
            x = np.asarray(x, float) - np.mean(x)
            n = len(x)
            f = np.fft.rfft(x, 2 * n)
            acf = np.fft.irfft(f * np.conj(f))[:n] / (x @ x)
            tau = 0.5 + np.cumsum(acf[1:])
            w = int(np.argmax(np.arange(1, n) >= c * tau)) + 1
            return float(tau[w - 1]), w

        def ref_integrated_autocorr_time(x):
            return tau_and_window(x)[0]

        def ref_effective_sample_size(x):
            return len(x) / (2 * ref_integrated_autocorr_time(x))     # ESS = N/(2 tau_int)

        T = math.log(1e6)
        noise_power = course.Exponential(1.0)

        print("--- 4.1 inverse transform: noise power, envelope and Born outcomes (seeds 401, 402)")
        rng = np.random.default_rng(401)
        n = 100_000
        u = rng.random(n)
        pw, env = noise_power.ppf(u), course.Rayleigh(1 / math.sqrt(2)).ppf(u)     # one set of uniforms for both
        print(f"  {n} uniforms -> power -ln(1-U): mean {pw.mean():.4f}, var {pw.var(ddof=1):.4f};"
              f" envelope sqrt(-ln(1-U)): mean {env.mean():.4f}")
        check_close("power mean = 1 (3 standard errors 1/sqrt(n))", pw.mean(), 1.0, 3 / math.sqrt(n), 6)
        check_close("power variance = 1 (3 s.e., Var s^2 = (mu4 - 1)/n = 8/n)", pw.var(ddof=1), 1.0,
                    3 * math.sqrt(8 / n), 6)
        check_close("envelope mean = sqrt(pi)/2 (3 s.e.)", env.mean(), math.sqrt(math.pi) / 2,
                    3 * math.sqrt((4 - math.pi) / 4 / n), 6)
        check("envelope = sqrt(power) from the same uniforms, to 1e-12",
              np.max(np.abs(env - np.sqrt(pw))) < 1e-12)
        rng = np.random.default_rng(402)
        shots = 1000
        print(f"  Born outcomes, {shots} shots per basis, Bloch vector (sin 60°, 0, cos 60°):")
        r_bloch = [math.sin(math.pi / 3), 0.0, math.cos(math.pi / 3)]
        for axis, vec, p_up in (("z", [0, 0, 1], 0.75), ("x", [1, 0, 0], (1 + math.sqrt(3) / 2) / 2), ("y", [0, 1, 0], 0.5)):
            born = course.BornOutcomes(r_bloch, vec)
            k_up = int(np.sum(born.sample(rng, shots) == 1))
            se = math.sqrt(p_up * (1 - p_up) / shots)
            print(f"    {axis}: p_up = {born.p:.7f}, {k_up} up, fraction {k_up / shots:.3f} +- {se:.4f}")
            check_close(f"{axis}: Born p_up = (1 + r.n)/2", born.p, p_up, 1e-15)
            check_close(f"{axis}: up fraction = p_up (3 binomial s.e.)", k_up / shots, p_up, 3 * se, 6)
        print("--- 4.2 Box-Muller: complex receiver noise, sigma^2 = 1/2 per quadrature (seed 403)")
        rng = np.random.default_rng(403)
        i_, q_ = course.box_muller(rng, n, sigma=1 / math.sqrt(2))
        p_bm = i_ ** 2 + q_ ** 2
        d_ks = stats.kstest(p_bm, noise_power.cdf).statistic
        eps = math.sqrt(math.log(2 / 1e-3) / (2 * n))
        print(f"  var I {i_.var():.4f}, var Q {q_.var():.4f}, corr(I, Q) {np.corrcoef(i_, q_)[0, 1]:+.4f},"
              f" mean |z|^2 {p_bm.mean():.4f}")
        print(f"  KS distance of |z|^2 from Exp(1): {d_ks:.4f} (DKW radius at 99.9 %: {eps:.4f})")
        check_close("var I = 1/2 (3 s.e. = 3 sqrt(2 sigma^4/n))", i_.var(), 0.5, 3 * math.sqrt(2 * 0.25 / n), 6)
        check_close("var Q = 1/2 (3 s.e.)", q_.var(), 0.5, 3 * math.sqrt(2 * 0.25 / n), 6)
        check_close("corr(I, Q) = 0 (3 s.e. = 3/sqrt(n))", np.corrcoef(i_, q_)[0, 1], 0.0, 3 / math.sqrt(n), 6)
        check("KS distance of |z|^2 from Exp(1) inside the DKW 99.9 % radius", d_ks < eps)
        rng = np.random.default_rng(403)
        u1 = rng.random(n)
        check("|z|^2 = -ln(1 - U1) exactly: Box-Muller's radius is the inverse-transform power",
              np.max(np.abs(p_bm - noise_power.ppf(u1)) / p_bm) < 1e-12)

        print("--- 4.3 rejection sampling of |psi_1|^2 = 2 sin^2(pi x) in the infinite well, L = 1 (seed 404)")
        rng = np.random.default_rng(404)
        born_density = lambda x: 2 * np.sin(np.pi * x) ** 2
        n_prop = 200_000
        xs, acc = course.rejection_sample(born_density, lambda r, m: r.random(m), lambda x: np.ones_like(x),
                                       2.0, rng, n_prop)
        mom = [integrate.quad(lambda x, k=k: x ** k * born_density(x), 0, 1, epsabs=1e-14)[0] for k in range(5)]
        x2_exact = 1 / 3 - 1 / (2 * math.pi ** 2)
        var_exact = 1 / 12 - 1 / (2 * math.pi ** 2)
        mu4c = integrate.quad(lambda x: (x - 0.5) ** 4 * born_density(x), 0, 1, epsabs=1e-14)[0]
        na = len(xs)
        print(f"  {n_prop} uniform proposals, envelope M = 2: accepted {na}, acceptance {acc:.4f}")
        print(f"  <x> = {xs.mean():.4f}, <x^2> = {np.mean(xs ** 2):.5f} (exact {x2_exact:.5f}),"
              f" Delta x = {xs.std(ddof=1):.4f} (exact {math.sqrt(var_exact):.4f})")
        check_close("acceptance = 1/M = 1/2 (3 s.e.)", acc, 0.5, 3 * math.sqrt(0.25 / n_prop), 6)
        check_close("<x> = 1/2 (3 s.e.)", xs.mean(), 0.5, 3 * math.sqrt(var_exact / na), 6)
        check_close("<x^2> = 1/3 - 1/(2 pi^2) (3 s.e. from the exact 4th moment)", np.mean(xs ** 2), x2_exact,
                    3 * math.sqrt((mom[4] - mom[2] ** 2) / na), 6)
        check_close("closed form <x^2> vs quadrature of x^2 |psi|^2", x2_exact, mom[2], 1e-13, 8)
        check_close("(Delta x)^2 = 1/12 - 1/(2 pi^2) (3 s.e. from the exact central 4th moment)",
                    xs.var(ddof=1), var_exact, 3 * math.sqrt((mu4c - var_exact ** 2) / na), 6)

        print("--- 4.4 naive Monte Carlo of P_fa = 1e-6 at T = ln 1e6 (seed 405)")
        rng = np.random.default_rng(405)
        n_mc, runs = 1_000_000, 20
        hits = [int(np.count_nonzero(course.inverse_transform(noise_power.ppf, rng, n_mc) > T)) for _ in range(runs)]
        p0 = (1 - 1e-6) ** n_mc
        n_needed = (1 - 1e-6) / (1e-6 * 0.1 ** 2)
        print(f"  T = {T:.4f}; {runs} runs of {n_mc} noise samples, threshold crossings: {' '.join(map(str, hits))}")
        print(f"  runs with no crossing: {hits.count(0)} of {runs} (P = (1 - 1e-6)^1e6 = {p0:.4f});"
              f" estimates range {min(hits) / n_mc:.0e} .. {max(hits) / n_mc:.0e}")
        print(f"  trials for 10 % relative error: (1 - p)/(p 0.1^2) = {n_needed:.4g}")
        check_close("total crossings in 2e7 trials = 20 (3 Poisson s.e.)", sum(hits), 20.0, 3 * math.sqrt(20), 6)
        check_close("P(no crossing in 1e6) = (1 - p)^N vs e^-1", p0, math.exp(-1), 1e-6)
        check_close("zero-crossing runs: 20 e^-1 = 7.4 (3 binomial s.e.)", hits.count(0), runs * p0,
                    3 * math.sqrt(runs * p0 * (1 - p0)), 6)
        check_close("N for 10 % relative error = 1e8 (1 - p)", n_needed, 1e8 * (1 - 1e-6), 1e-6)

        print("--- 4.5 importance sampling by variance scaling: Exp(mean s) proposals (seed 406)")
        s_opt = course.optimal_is_scale(T)
        # second method: root of d/dl log m2 = T - 1/l + 1/(2 - l), l = 1/s
        s_num = 1 / optimize.brentq(lambda l: T - 1 / l + 1 / (2 - l), 1e-3, 1.0, xtol=1e-15)
        rel_var = course.importance_weight_moment(2, s_opt, T) / 1e-12 - 1
        vrf = 1e-6 * (1 - 1e-6) / (course.importance_weight_moment(2, s_opt, T) - 1e-12)
        print(f"  optimal scale s* = {s_opt:.4f} (root of d log m2/ds = 0: {s_num:.4f}); relative variance per sample"
              f" {rel_var:.3f}; variance reduction vs naive {vrf:.4g}")
        check_close("s* from the quadratic vs root of the derivative of log m2", s_opt, s_num, 1e-9)
        check_close("second moment by quadrature at s*", course.importance_weight_moment(2, s_opt, T),
                    integrate.quad(lambda x: math.exp(-2 * x) / (math.exp(-x / s_opt) / s_opt), T, np.inf,
                                   epsabs=0, epsrel=1e-12)[0], 1e-21, 8)
        n_is = 10_000
        print(f"     s    rel. s.e. (closed form, N = {n_is})    estimate +- s.e. (one run)")
        for s in (1.0, 2.0, 5.0, T, s_opt, 50.0, 200.0):
            m2 = course.importance_weight_moment(2, s, T)
            se_cf = math.sqrt((m2 - 1e-12) / n_is)
            est, se = course.importance_sampling_pfa(T, n_is, rng, s)
            print(f"  {s:7.2f}   {se_cf / 1e-6:10.5f}                         {est:.3e} +- {se:.1e}")
            check_close(f"s = {s:.2f}: estimate = 1e-6 (3 closed-form s.e.)", est, 1e-6, 3 * se_cf, 6)
            if s == s_opt:
                m2_hat = (se ** 2 * n_is) * (n_is - 1) / n_is + est ** 2
                se_m2 = math.sqrt((course.importance_weight_moment(4, s, T) - m2 ** 2) / n_is)
                check_close("s*: sample second moment of the weights (3 s.e. from the 4th moment)", m2_hat, m2,
                            3 * se_m2, 6)
                check_close("s*: relative s.e. = sqrt(rel. var / N)", se_cf / 1e-6, math.sqrt(rel_var / n_is), 1e-6)
        rv_t = course.importance_weight_moment(2, T, T) / 1e-12 - 1
        print(f"  Chernoff tilt of Chapter 3 (theta = 1 - 1/T, i.e. s = T): relative variance {rv_t:.3f} vs {rel_var:.3f} at s*")
        check_close("s = T: relative variance by quadrature", rv_t,
                    integrate.quad(lambda x: math.exp(-2 * x) * T * math.exp(x / T), T, np.inf, epsabs=0, epsrel=1e-12)[0]
                    / 1e-12 - 1, 1e-6, 8)
        check("s* beats the Chernoff tilt, by less than 1 %", rel_var < rv_t < 1.01 * rel_var)
        check_close("trials at s* for 10 % relative error = rel. var / 0.01", rel_var / 0.01, 1846.9, 0.1)

        print("--- 4.6 Markov-chain correlation: AR(1) chain, rho = 0.9 (seeds 407, 408)")
        rho = 0.9
        tau_exact = (1 + rho) / (2 * (1 - rho))
        rng = np.random.default_rng(407)
        chain = course.ar1_chain(rho, 100_000, rng)
        tau_hat, w = course.autocorr_time_window(chain)
        check_close("integrated_autocorr_time(x) returns the windowed tau_int", course.integrated_autocorr_time(chain), tau_hat, 0.0)
        se_tau = tau_exact * math.sqrt(2 * (2 * w + 1) / len(chain))
        ess = course.effective_sample_size(chain)
        print(f"  one chain of {len(chain)}: tau_int = {tau_hat:.2f} +- {se_tau:.2f} (window W = {w}; exact (1+rho)/(2(1-rho))"
              f" = {tau_exact:.2f}), ESS = {ess:.0f}")
        check_close("tau_int (3 s.e., Sokal: tau sqrt(2(2W+1)/n))", tau_hat, tau_exact, 3 * se_tau, 6)
        check_close("ESS = n/(2 tau_int) vs exact n/19 (3 s.e., propagated from tau_int)", ess, len(chain) / (2 * tau_exact),
                    3 * (len(chain) / (2 * tau_exact)) * se_tau / tau_exact, 6)
        n_c, r_c = 1000, 400
        means = course.ar1_chain(rho, n_c, rng, n_chains=r_c).mean(axis=1)
        k = np.arange(1, n_c)
        var_exact = (1 + 2 * np.sum((1 - k / n_c) * rho ** k)) / n_c
        var_obs = means.var(ddof=1)
        print(f"  {r_c} chains of {n_c}: sd of the chain means {math.sqrt(var_obs):.4f};"
              f" exact {math.sqrt(var_exact):.4f}; naive 1/sqrt(n) {1 / math.sqrt(n_c):.4f}"
              f" (ratio {math.sqrt(var_exact * n_c):.3f})")
        check_close("variance of chain means vs exact finite-n sum (3 s.e. = 3 sqrt(2/(R-1)) var)", var_obs,
                    var_exact, 3 * var_exact * math.sqrt(2 / (r_c - 1)), 6)
        closed = 1 + 2 * (rho / (1 - rho) - rho * (1 - rho ** n_c) / (n_c * (1 - rho) ** 2))
        check_close("n var(mean) = 2 tau_int - 2 rho (1 - rho^n)/(n (1 - rho)^2), summed in closed form",
                    var_exact * n_c, closed, 1e-11)
        check_close("sd ratio vs its n -> infinity limit sqrt(2 tau_int) = sqrt(19) (1/n correction)",
                    math.sqrt(var_exact * n_c), math.sqrt(2 * tau_exact), 0.03)
        # 32 pulses of clutter with a Gaussian Doppler spectrum: sigma_f = 10 Hz at PRF 1 kHz
        n_p, sig_f, prf = 32, 10.0, 1000.0
        lag = np.arange(n_p)
        rho_c = np.exp(-2 * np.pi ** 2 * sig_f ** 2 * lag ** 2 / prf ** 2)
        ess_c = n_p / (1 + 2 * np.sum((1 - lag[1:] / n_p) * rho_c[1:] ** 2))
        cov = rho_c[np.abs(lag[:, None] - lag[None, :])]
        ev, vec = np.linalg.eigh(cov)
        root = vec * np.sqrt(np.clip(ev, 0, None))
        rng = np.random.default_rng(408)
        dwells = 20_000
        z = (rng.standard_normal((dwells, n_p)) + 1j * rng.standard_normal((dwells, n_p))) / math.sqrt(2)
        pmean = np.mean(np.abs(z @ root.T) ** 2, axis=1)
        v_hat = pmean.var(ddof=1)
        se_v = math.sqrt(np.mean((pmean - pmean.mean()) ** 4) - v_hat ** 2) / math.sqrt(dwells)
        print(f"  clutter, 32 pulses: pulse-to-pulse correlation {rho_c[1]:.4f}; ESS of the mean power"
              f" {ess_c:.2f}; Monte Carlo 1/var {1 / v_hat:.2f} ({dwells} dwells)")
        tau_c = 1 / (2 * np.pi * sig_f)
        print(f"  dwell length {n_p / prf * 1e3:.0f} ms; correlation time 1/(2 pi sigma_f) = {tau_c * 1e3:.1f} ms"
              f" (rho(t) = exp(-t^2/(2 tau_c^2)))")
        check_close("rho(1 PRI) = exp(-(1 ms)^2/(2 tau_c^2))", rho_c[1], math.exp(-(1 / prf) ** 2 / (2 * tau_c ** 2)), 1e-15)
        check_close("var of the dwell's mean power = 1/ESS: Monte Carlo (3 s.e.)", v_hat, 1 / ess_c, 3 * se_v, 6)
        check_close("ESS = N^2 / sum_ij |rho_ij|^2 (quadratic form)", ess_c, n_p ** 2 / np.sum(cov ** 2), 1e-10)

        exercise_answers()
        up3 = -math.log(0.05) / 1e6
        print(f"  1. no crossing in 1e6 trials: 95 % upper limit -ln(0.05)/N = {up3:.4e}")
        check_close("1. (1 - p)^N = 0.05 solved exactly", up3, 1 - 0.05 ** (1e-6), 1e-11)
        m_cauchy = math.sqrt(2 * math.pi / math.e)
        m_num = -optimize.minimize_scalar(lambda x: -stats.norm.pdf(x) / stats.cauchy.pdf(x), bounds=(0, 3),
                                          method="bounded", options={"xatol": 1e-12}).fun
        print(f"  2. normal from Cauchy proposals: M = sqrt(2 pi/e) = {m_cauchy:.4f}, acceptance {1 / m_cauchy:.4f}")
        check_close("2. M vs numerical max of phi/Cauchy (attained at x = 1)", m_cauchy, m_num, 1e-9, 8)
        rng = np.random.default_rng(409)
        ys, acc2 = course.rejection_sample(stats.norm.pdf, lambda r, m: r.standard_cauchy(m), stats.cauchy.pdf,
                                        m_cauchy, rng, 100_000)
        check_close("2. Monte Carlo acceptance (3 s.e.)", acc2, 1 / m_cauchy,
                    3 * math.sqrt((1 / m_cauchy) * (1 - 1 / m_cauchy) / 100_000), 6)
        print(f"  3. 10 % error at P_fa = 1e-6: s* needs {math.ceil(rel_var / 0.01)} samples, naive {n_needed:.4g};"
              f" ratio {n_needed / (rel_var / 0.01):.3g}")
        check_close("3. ratio of sample sizes = variance reduction factor", n_needed / (rel_var / 0.01), vrf, 1e-6 * vrf)
        tau99 = (1 + 0.99) / (2 * (1 - 0.99))
        print(f"  4. rho = 0.99: tau_int = {tau99:.1f}; s.e. 0.01 on the mean needs n = 2 tau / 1e-4 = {2 * tau99 / 1e-4:.4g}")
        check_close("4. tau_int(0.99) vs 1/2 + sum rho^t", tau99, 0.5 + sum(0.99 ** t for t in range(1, 5000)), 1e-9)

        course_vs_reference()
        xg = np.linspace(-1.0, 40.0, 411)
        rx = RefExponential(1.0)
        agree("Exponential(1): pdf, cdf, sf, ppf (seed 401 uniforms)",
              (noise_power.pdf(xg), noise_power.cdf(xg), noise_power.sf(xg), noise_power.ppf(u)),
              (rx.pdf(xg), rx.cdf(xg), rx.sf(xg), rx.ppf(u)))
        agree("inverse_transform(Exponential.ppf) = the reference's inverse-transform sample, seed 405",
              course.inverse_transform(noise_power.ppf, np.random.default_rng(405), n_mc),
              rx.sample(np.random.default_rng(405), n_mc))
        cr, rr = course.Rayleigh(1 / math.sqrt(2)), RefRayleigh(1 / math.sqrt(2))
        agree("Rayleigh(1/sqrt 2): pdf, cdf, ppf, mean", (cr.pdf(xg), cr.cdf(xg), cr.ppf(u), cr.mean()),
              (rr.pdf(xg), rr.cdf(xg), rr.ppf(u), rr.mean()))
        agree("Rayleigh.var: (2 - pi/2) s^2 vs (4 - pi)/2 s^2", cr.var(), rr.var(), rtol=1e-15)
        agree("Rayleigh.sample, seed 401", cr.sample(np.random.default_rng(401), n), rr.sample(np.random.default_rng(401), n))
        rng_c, rng_r = np.random.default_rng(402), np.random.default_rng(402)
        agree("BornOutcomes.sample: 1000 shots along z, x, y, seed 402",
              [course.BornOutcomes(r_bloch, v).sample(rng_c, shots) for v in ([0, 0, 1], [1, 0, 0], [0, 1, 0])],
              [RefBornOutcomes(r_bloch, v).sample(rng_r, shots) for v in ([0, 0, 1], [1, 0, 0], [0, 1, 0])])
        agree("box_muller, seed 403", course.box_muller(np.random.default_rng(403), n, sigma=1 / math.sqrt(2)),
              ref_box_muller(np.random.default_rng(403), n, sigma=1 / math.sqrt(2)))
        agree("rejection_sample: |psi_1|^2 under a uniform envelope, seed 404",
              course.rejection_sample(born_density, lambda r, m: r.random(m), lambda x: np.ones_like(x), 2.0,
                                      np.random.default_rng(404), n_prop),
              ref_rejection_sample(born_density, lambda r, m: r.random(m), lambda x: np.ones_like(x), 2.0,
                                   np.random.default_rng(404), n_prop))
        agree("rejection_sample: normal from Cauchy proposals, seed 409",
              course.rejection_sample(stats.norm.pdf, lambda r, m: r.standard_cauchy(m), stats.cauchy.pdf, m_cauchy,
                                      np.random.default_rng(409), 100_000),
              ref_rejection_sample(stats.norm.pdf, lambda r, m: r.standard_cauchy(m), stats.cauchy.pdf, m_cauchy,
                                   np.random.default_rng(409), 100_000))
        agree("optimal_is_scale(ln 1e6)", course.optimal_is_scale(T), ref_optimal_is_scale(T))
        scales = (1.0, 2.0, 5.0, T, s_opt, 50.0, 200.0)
        agree("importance_weight_moment (k = 2, 4; seven scales)",
              [course.importance_weight_moment(k_, s, T) for k_ in (2, 4) for s in scales],
              [is_moment(k_, s, T) for k_ in (2, 4) for s in scales])
        rng_c, rng_r = np.random.default_rng(406), np.random.default_rng(406)
        agree("importance_sampling_pfa: the seven runs of seed 406 in turn",
              [course.importance_sampling_pfa(T, n_is, rng_c, s) for s in scales],
              [ref_importance_sampling_pfa(T, n_is, rng_r, s) for s in scales])
        rng_c, rng_r = np.random.default_rng(407), np.random.default_rng(407)
        agree("ar1_chain: one chain of 1e5, then 400 chains of 1000, seed 407",
              (course.ar1_chain(rho, 100_000, rng_c), course.ar1_chain(rho, n_c, rng_c, n_chains=r_c)),
              (ref_ar1_chain(rho, 100_000, rng_r), ref_ar1_chain(rho, n_c, rng_r, n_chains=r_c)))
        agree("autocorr_time_window, integrated_autocorr_time, effective_sample_size (AR(1) chain)",
              (*course.autocorr_time_window(chain), course.integrated_autocorr_time(chain), course.effective_sample_size(chain)),
              (*tau_and_window(chain), ref_integrated_autocorr_time(chain), ref_effective_sample_size(chain)))


def chapter_5():
        from scipy import integrate, optimize, special, stats

        # Reference implementations of the statkit functions this chapter uses.
        def ref_ecdf(x):
            xs = np.sort(np.asarray(x, float))
            return xs, np.arange(1, len(xs) + 1) / len(xs)

        def ref_ks_statistic(x, cdf):
            xs, f_hi = ref_ecdf(x)
            f = cdf(xs)
            return float(max(np.max(f_hi - f), np.max(f - (f_hi - 1 / len(xs)))))

        def ref_dkw_epsilon(n, level=0.95):
            return math.sqrt(math.log(2 / (1 - level)) / (2 * n))      # Massart (1990) constant

        def ref_mad(x):
            x = np.asarray(x, float)
            return float(np.median(np.abs(x - np.median(x))))

        def ref_fano_factor(counts):
            counts = np.asarray(counts, float)
            return float(counts.var(ddof=1) / counts.mean())

        def ref_exp_order_stat_mean(k, n):
            # Renyi: X_(k) = sum_{i=1}^{k} E_i/(n - i + 1) for unit exponentials
            return float(sum(1 / (n - i) for i in range(k)))

        def ref_order_stat_pdf(x, k, n, pdf, cdf):
            f, big_f = pdf(x), cdf(x)
            return (math.exp(special.gammaln(n + 1) - special.gammaln(k) - special.gammaln(n - k + 1))
                    * big_f ** (k - 1) * (1 - big_f) ** (n - k) * f)

        class RefOSCFAR(course.Test):
            """OS-CFAR as a ratio test: statistic = x_CUT / x_(k) of the reference cells."""
            def __init__(self, n_ref=16, k=12):
                self.n, self.k = n_ref, k
            def pfa(self, alpha):
                return float(np.prod([(self.n - i) / (self.n - i + alpha) for i in range(self.k)]))
            def statistic(self, data):
                cut, ref = data
                return float(cut / np.sort(ref)[self.k - 1])
            def threshold(self, p_fa):
                return optimize.brentq(lambda a: math.log(self.pfa(a)) - math.log(p_fa), 1e-9, 1e9, xtol=1e-13)

        def ref_silverman_bandwidth(x):
            return 1.06 * float(np.std(x, ddof=1)) * len(x) ** (-0.2)

        def ref_kde(x, grid, h):
            u = (np.asarray(grid, float)[:, None] - np.asarray(x, float)[None, :]) / h
            return np.exp(-0.5 * u * u).sum(axis=1) / (len(x) * h * math.sqrt(2 * math.pi))

        def order_stat_mean_with_interferer(k, n_clean, mean_i):
            # E X_(k) = int_0^inf P(X_(k) > t) dt, with n_clean unit exponentials and one exponential of mean mean_i
            def surv(t):
                f, g = -math.expm1(-t), -math.expm1(-t / mean_i)
                return (1 - g) * stats.binom.cdf(k - 1, n_clean, f) + g * stats.binom.cdf(k - 2, n_clean, f)
            return integrate.quad(surv, 0, np.inf, limit=200, epsabs=1e-12)[0]

        n = 1000
        T = math.log(1e6)

        print("--- 5.1 location and scale of the noise power, n = 1000 (seeds 501, 502)")
        rng = np.random.default_rng(501)
        x = rng.exponential(1.0, n)
        med, mad = float(np.median(x)), course.mad(x)
        mad_exact = math.asinh(0.5)
        reps = np.random.default_rng(502).exponential(1.0, (2000, n))
        reps_mad = np.median(np.abs(reps - np.median(reps, axis=1, keepdims=True)), axis=1)
        print(f"  mean {x.mean():.4f}, variance {x.var(ddof=1):.4f}, median {med:.4f} (ln 2 = {math.log(2):.4f}),"
              f" MAD {mad:.4f} (asinh(1/2) = {mad_exact:.4f})")
        print(f"  s.e.: mean 1/sqrt(n) = {1 / math.sqrt(n):.4f}; median 1/(2 f(ln 2) sqrt(n)) = {1 / math.sqrt(n):.4f};"
              f" MAD {reps_mad.std(ddof=1):.4f} (2000 replicate samples)")
        check_close("mean = 1 (3 s.e.)", x.mean(), 1.0, 3 / math.sqrt(n), 6)
        check_close("variance = 1 (3 s.e., sqrt((mu4 - 1)/n) = sqrt(8/n))", x.var(ddof=1), 1.0, 3 * math.sqrt(8 / n), 6)
        check_close("median = ln 2 (3 s.e., 1/(2 f(m) sqrt n) with f(ln 2) = 1/2)", med, math.log(2), 3 / math.sqrt(n), 6)
        print(f"  Gaussian MAD consistency factor 1/Phi^-1(3/4) = {1 / stats.norm.ppf(0.75):.4f}")
        check_close("1/Phi^-1(3/4): MAD of N(0,1) by root of Phi(d) - Phi(-d) = 1/2", 1 / stats.norm.ppf(0.75),
                    1 / optimize.brentq(lambda d: stats.norm.cdf(d) - stats.norm.cdf(-d) - 0.5, 0.1, 2, xtol=1e-14), 1e-12)
        check_close("MAD = asinh(1/2) (3 replicate s.e.)", mad, mad_exact, 3 * reps_mad.std(ddof=1), 6)
        check_close("asinh(1/2) solves F(ln2 + d) - F(ln2 - d) = 1/2", mad_exact,
                    optimize.brentq(lambda d: math.exp(-(math.log(2) - d)) - math.exp(-(math.log(2) + d)) - 0.5, 0, 0.69),
                    1e-12)

        print("--- 5.2 one 25 dB interferer in a 16-cell reference window (seed 503)")
        big = 10 ** 2.5                                  # interferer mean power 1 + 316.2 (Swerling 1 plus noise)
        w = np.random.default_rng(503).exponential(1.0, (100_000, 16))
        w_int = w.copy()
        w_int[:, 0] *= 1 + big
        ws, wis = np.sort(w, axis=1), np.sort(w_int, axis=1)
        rows = [
            ("mean", lambda s: s.mean(axis=1), 1.0, 1 + big / 16),
            ("median", lambda s: 0.5 * (s[:, 7] + s[:, 8]),
             0.5 * (course.exp_order_stat_mean(8, 16) + course.exp_order_stat_mean(9, 16)),
             0.5 * (order_stat_mean_with_interferer(8, 15, 1 + big) + order_stat_mean_with_interferer(9, 15, 1 + big))),
            ("x_(12)", lambda s: s[:, 11], course.exp_order_stat_mean(12, 16), order_stat_mean_with_interferer(12, 15, 1 + big)),
        ]
        print("  estimator   E[clean]  E[with interferer]  ratio   Monte Carlo (1e5 windows)")
        for name, est, e0, e1 in rows:
            m0, m1 = float(est(ws).mean()), float(est(wis).mean())
            s0, s1 = est(ws).std(ddof=1) / math.sqrt(len(w)), est(wis).std(ddof=1) / math.sqrt(len(w))
            print(f"  {name:9s}  {e0:8.4f}  {e1:12.4f}       {e1 / e0:6.3f}   {m0:.4f} / {m1:.4f}")
            check_close(f"{name}: clean window, Monte Carlo vs exact (3 s.e.)", m0, e0, 3 * s0, 6)
            check_close(f"{name}: with interferer, Monte Carlo vs exact (3 s.e.)", m1, e1, 3 * s1, 6)
        rise_db = 10 * math.log10(rows[0][3])
        print(f"  CA-CFAR threshold (alpha x mean) rises by {rise_db:.2f} dB with the interferer")
        check_close("rise = 10 log10(1 + 10^2.5/16)", rise_db, 10 * math.log10(1 + 10 ** 2.5 / 16), 1e-12)
        check_close("median, exact with interferer vs strong-interferer limit (order stats of 15 cells)",
                    rows[1][3], 0.5 * (course.exp_order_stat_mean(8, 15) + course.exp_order_stat_mean(9, 15)), 2e-3, 8)

        print("--- 5.3 photon counts: Fano factor of coherent and thermal light, mean 4, 1000 windows (seed 504)")
        rng = np.random.default_rng(504)
        mu = 4.0
        coh = rng.poisson(mu, n)
        th = rng.geometric(1 / (1 + mu), n) - 1           # Bose-Einstein: P(k) = mu^k/(1 + mu)^(k+1)
        k2, k3, k4 = mu * (1 + mu), mu * (1 + mu) * (1 + 2 * mu), mu * (1 + mu) * (1 + 6 * mu + 6 * mu * mu)
        kk = np.arange(2000)
        pmf = stats.nbinom.pmf(kk, 1, 1 / (1 + mu))
        mu4_sum = float(np.sum((kk - mu) ** 4 * pmf))

        def fano_var(m, s2, m3, m4):                       # delta method for s^2/xbar, per observation
            return (m4 - s2 * s2 - 2 * (s2 / m) * m3 + (s2 / m) ** 2 * s2) / (m * m)
        se_coh = math.sqrt(fano_var(mu, mu, mu, mu + 3 * mu * mu) / n)
        se_th = math.sqrt(fano_var(mu, k2, k3, k4 + 3 * k2 * k2) / n)
        f_coh, f_th = course.fano_factor(coh), course.fano_factor(th)
        print(f"  coherent: mean {coh.mean():.3f}, var {coh.var(ddof=1):.3f}, Fano {f_coh:.3f} +- {se_coh:.4f} (exact 1)")
        print(f"  thermal:  mean {th.mean():.3f}, var {th.var(ddof=1):.3f}, Fano {f_th:.3f} +- {se_th:.4f}"
              f" (exact 1 + mu = 5); mu4 = {k4 + 3 * k2 * k2:.0f}")
        print(f"  thermal/coherent s.e. ratio sqrt(120/2) = {se_th / se_coh:.3f}")
        check_close("s.e. ratio = sqrt(60)", se_th / se_coh, math.sqrt(60), 1e-12)
        check_close("coherent Fano = 1 (3 s.e.)", f_coh, 1.0, 3 * se_coh, 6)
        check_close("thermal Fano = 5 (3 s.e.)", f_th, 5.0, 3 * se_th, 6)
        check_close("Poisson: delta-method s.e. of the Fano factor = sqrt(2/n)", se_coh, math.sqrt(2 / n), 1e-12)
        check_close("thermal mu4 from cumulants vs direct sum over the pmf", k4 + 3 * k2 * k2, mu4_sum, 1e-6)
        check_close("thermal: n Var(F) = 120", se_th ** 2 * n, 120.0, 1e-9)

        print("--- 5.4 the empirical distribution function and the DKW band (seeds 501, 505, 506)")
        eps = course.dkw_epsilon(n, 0.95)
        d_n = course.ks_statistic(x, lambda t: -np.expm1(-t))
        cov_exact = stats.kstwo.cdf(eps, n)
        reps = np.sort(np.random.default_rng(505).exponential(1.0, (2000, n)), axis=1)
        fx = -np.expm1(-reps)
        i = np.arange(1, n + 1)
        d_reps = np.maximum(np.max(i / n - fx, axis=1), np.max(fx - (i - 1) / n, axis=1))
        cov_mc = float(np.mean(d_reps <= eps))
        print(f"  n = {n}: DKW 95 % half-width eps = {eps:.6f}; noise sample KS distance D = {d_n:.4f}")
        print(f"  coverage of the band: exact (Kolmogorov, finite n) {cov_exact:.4f}, Monte Carlo {cov_mc:.4f} (2000 samples)")
        check_close("D_n vs scipy.stats.kstest", d_n, stats.kstest(x, "expon").statistic, 1e-12)
        check("noise sample: D_n < eps (Exp(1) inside the band)", d_n < eps)
        check("DKW band is conservative: exact coverage >= 0.95", cov_exact >= 0.95)
        check_close("Monte Carlo coverage vs exact (3 binomial s.e.)", cov_mc, cov_exact,
                    3 * math.sqrt(cov_exact * (1 - cov_exact) / 2000), 6)
        # a contaminated background: 1 % of cells carry clutter 10 dB above the noise
        mix_cdf = lambda t: 1 - 0.99 * np.exp(-t) - 0.01 * np.exp(-t / 10)
        x_star = math.log(10) / 0.9
        sup_exact = 0.01 * (math.exp(-x_star / 10) - math.exp(-x_star))
        grid = np.linspace(0, 50, 500_001)
        sup_grid = float(np.max(np.abs(mix_cdf(grid) + np.expm1(-grid))))
        rng = np.random.default_rng(506)
        y = np.where(rng.random(n) < 0.01, 10.0, 1.0) * rng.exponential(1.0, n)
        d_mix = course.ks_statistic(y, lambda t: -np.expm1(-t))
        pfa_mix = 0.99e-6 + 0.01 * math.exp(-T / 10)
        print(f"  1 % clutter 10 dB up: sup |F_mix - F_exp| = {sup_exact:.6f} at x = {x_star:.4f}; sample D = {d_mix:.4f} < eps;"
              f" KS p-value {stats.kstest(y, 'expon').pvalue:.2f}")
        print(f"  but P(X > ln 1e6) = {pfa_mix:.4e}, {pfa_mix / 1e-6:.0f} times the design 1e-6;"
              f" a band of half-width 1e-7 needs n = {math.log(40) / (2 * 1e-14):.3g}")
        check_close("sup distance: closed form vs grid search", sup_exact, sup_grid, 1e-9)
        check("contaminated sample passes the KS test at 5 % (D < eps)", d_mix < eps)
        check_close("contaminated P_fa = 0.99e-6 + 0.01 e^{-T/10} vs 1 - F_mix(T)", pfa_mix, 1 - mix_cdf(T), 1e-15)

        print("--- 5.5 order statistics and OS-CFAR, k = 12 of N = 16 (seed 503 windows)")
        os_cfar = course.OSCFAR(16, 12)
        alpha = os_cfar.threshold(1e-6)
        e12 = course.exp_order_stat_mean(12, 16)
        e12_quad = integrate.quad(lambda t: t * course.order_stat_pdf(t, 12, 16, lambda s: np.exp(-s),
                                                                   lambda s: -np.expm1(-s)), 0, np.inf, epsabs=1e-13)[0]
        mgf = integrate.quad(lambda t: np.exp(-alpha * t) * course.order_stat_pdf(t, 12, 16, lambda s: np.exp(-s),
                                                                             lambda s: -np.expm1(-s)), 0, np.inf,
                             epsabs=1e-17, epsrel=1e-12)[0]
        u12 = -np.expm1(-ws[:, 11])
        print(f"  E x_(12) = H_16 - H_4 = {e12:.6f}; alpha(P_fa = 1e-6) = {alpha:.4f} = {10 * math.log10(alpha):.2f} dB;"
              f" mean threshold alpha E x_(12) = {alpha * e12:.2f} (CA-CFAR: 21.94)")
        print(f"  F(x_(12)) ~ Beta(12, 5): mean {u12.mean():.4f} (12/17 = {12 / 17:.4f})")
        alpha_ca = 16 * (1e-6 ** (-1 / 16) - 1)
        check_close("CA-CFAR alpha = N(P_fa^(-1/N) - 1) gives (1 + alpha/N)^(-N) = 1e-6", (1 + alpha_ca / 16) ** -16, 1e-6, 1e-18)
        check_close("CA-CFAR alpha = 21.94 (radar-engineering Ch 9)", alpha_ca, 21.942, 5e-4)
        check_close("E x_(12): Renyi sum vs integral of the order-statistic density", e12, e12_quad, 1e-10, 8)
        check_close("P_fa = E exp(-alpha x_(12)): product formula vs integral", mgf, 1e-6, 1e-15)
        check_close("alpha agrees with radar-engineering Ch 9 (20.9542)", alpha, 20.9542, 5e-5)
        check_close("F(x_(12)) Beta(12, 5) mean (3 s.e.)", u12.mean(), 12 / 17,
                    3 * math.sqrt(12 * 5 / (17 ** 2 * 18) / len(u12)), 6)
        # the 16-cell median: exact finite-n mean and variance by the Renyi representation
        med16 = 0.5 * (ws[:, 7] + ws[:, 8])
        m_med = course.exp_order_stat_mean(8, 16) + 1 / 16
        v_med = sum(1 / j ** 2 for j in range(9, 17)) + 1 / 256
        eff16 = (1 / 16) / (v_med / m_med ** 2)

        print("--- 5.6 kernel density estimate of the noise power (seed 501 sample)")
        h = course.silverman_bandwidth(x)
        c_opt = optimize.minimize_scalar(lambda c: 1 / (2 * math.sqrt(math.pi) * c)
                                         + c ** 4 / 4 * integrate.quad(lambda t: (stats.norm.pdf(t) * (t * t - 1)) ** 2,
                                                                       -np.inf, np.inf)[0],
                                         bounds=(0.1, 3), method="bounded", options={"xatol": 1e-12}).x
        mean_kde = lambda t: math.exp(h * h / 2 - t) * stats.norm.cdf(t / h - h)
        fhat = course.kde(x, [0.0, 1.0], h)
        ek2 = integrate.quad(lambda t: (stats.norm.pdf(t / h) / h) ** 2 * math.exp(-t), 0, np.inf)[0]
        se0 = math.sqrt((ek2 - mean_kde(0.0) ** 2) / n)
        print(f"  Silverman h = 1.06 s n^(-1/5) = {h:.4f}; AMISE optimum for Gaussian data c n^(-1/5), c = {c_opt:.4f}"
              f" ((4/3)^(1/5) = {(4 / 3) ** 0.2:.4f})")
        print(f"  f(0) = 1: KDE {fhat[0]:.4f}, expected e^(h^2/2) Q(h) = {mean_kde(0.0):.4f}; reflected 2 f_hat(0) = {2 * fhat[0]:.4f}")
        print(f"  f(1) = {math.exp(-1):.4f}: KDE {fhat[1]:.4f}, expected {mean_kde(1.0):.4f}")
        check_close("Gaussian-reference AMISE constant (4/3)^(1/5) vs numerical minimum", c_opt, (4 / 3) ** 0.2, 1e-6, 8)
        check_close("E f_hat(0) closed form vs quadrature of the kernel against e^-x", mean_kde(0.0),
                    integrate.quad(lambda t: stats.norm.pdf(t / h) / h * math.exp(-t), 0, np.inf)[0], 1e-10, 8)
        check_close("KDE at the boundary x = 0 vs its expectation (3 s.e.)", fhat[0], mean_kde(0.0), 3 * se0, 6)
        check_close("KDE at x = 1 vs its expectation (3 s.e., var ~ f R(K)/(n h))", fhat[1], mean_kde(1.0),
                    3 * math.sqrt(math.exp(-1) / (2 * math.sqrt(math.pi)) / (n * h)), 6)

        exercise_answers()
        print(f"  1. robust noise power: sigma^2 = median/ln 2 = MAD/asinh(1/2) = MAD/{mad_exact:.4f}")
        check_close("1. asinh(1/2) = ln((1 + sqrt 5)/2)", mad_exact, math.log((1 + math.sqrt(5)) / 2), 1e-15)
        print(f"  2. 16-cell median: E = {m_med:.4f}, Var = {v_med:.5f}; efficiency vs the mean {eff16:.3f}"
              f" (large n: (ln 2)^2 = {math.log(2) ** 2:.3f})")
        check_close("2. E median (Renyi) vs Monte Carlo over 1e5 windows (3 s.e.)", med16.mean(), m_med,
                    3 * math.sqrt(v_med / len(med16)), 6)
        se_v = math.sqrt(np.mean((med16 - med16.mean()) ** 4) - med16.var() ** 2) / math.sqrt(len(med16))
        check_close("2. Var median (Renyi) vs Monte Carlo (3 s.e., from the sample 4th moment)", med16.var(ddof=1),
                    v_med, 3 * se_v, 6)
        n_dkw = math.ceil(math.log(2 / 0.05) / (2 * 0.01 ** 2))
        print(f"  3. DKW half-width 0.01 at 95 %: n = {n_dkw}")
        check("3. eps(n) <= 0.01 < eps(n - 1)", course.dkw_epsilon(n_dkw) <= 0.01 < course.dkw_epsilon(n_dkw - 1))
        print(f"  4. thermal Fano factor to +-0.1 (one s.e.): n = 120/0.01 = {120 / 0.01:.0f} windows")
        check_close("4. 120/0.1^2", 120 / 0.1 ** 2, 12000.0, 1e-9)

        course_vs_reference()
        expcdf = lambda t: -np.expm1(-t)
        agree("ecdf (seed 501 noise sample)", course.ecdf(x), ref_ecdf(x))
        agree("ks_statistic (noise sample, contaminated sample)", (course.ks_statistic(x, expcdf), course.ks_statistic(y, expcdf)),
              (ref_ks_statistic(x, expcdf), ref_ks_statistic(y, expcdf)))
        agree("dkw_epsilon (n = 1000 at 0.95 and 0.999; n = 18445)",
              [course.dkw_epsilon(n, 0.95), course.dkw_epsilon(n, 0.999), course.dkw_epsilon(n_dkw)],
              [ref_dkw_epsilon(n, 0.95), ref_dkw_epsilon(n, 0.999), ref_dkw_epsilon(n_dkw)])
        agree("mad, silverman_bandwidth (noise sample)", (course.mad(x), course.silverman_bandwidth(x)),
              (ref_mad(x), ref_silverman_bandwidth(x)))
        agree("fano_factor (coherent, thermal)", (course.fano_factor(coh), course.fano_factor(th)),
              (ref_fano_factor(coh), ref_fano_factor(th)))
        pairs = ((8, 16), (9, 16), (12, 16), (8, 15), (9, 15))
        agree("exp_order_stat_mean (k, n) in (8, 16), (9, 16), (12, 16), (8, 15), (9, 15)",
              [course.exp_order_stat_mean(k_, n_) for k_, n_ in pairs], [ref_exp_order_stat_mean(k_, n_) for k_, n_ in pairs])
        tg = np.linspace(0.0, 8.0, 161)
        agree("order_stat_pdf (k = 12 of 16, exponential)",
              course.order_stat_pdf(tg, 12, 16, lambda s: np.exp(-s), expcdf),
              ref_order_stat_pdf(tg, 12, 16, lambda s: np.exp(-s), expcdf))
        ro = RefOSCFAR(16, 12)
        agree("OSCFAR(16, 12): pfa(alpha), threshold(1e-6)", (os_cfar.pfa(alpha), os_cfar.threshold(1e-6)),
              (ro.pfa(alpha), ro.threshold(1e-6)))
        cut_cells = np.random.default_rng(503).exponential(1.0, 1000)
        agree("OSCFAR.statistic, vectorized over 1000 seed-503 windows vs one at a time",
              os_cfar.statistic((cut_cells, w[:1000])), np.array([ro.statistic((c_, r_)) for c_, r_ in zip(cut_cells, w[:1000])]))
        agree("OSCFAR.decide at 1e-6, 1000 windows",
              [os_cfar.decide((c_ * alpha, r_), 1e-6) for c_, r_ in zip(cut_cells, w[:1000])],
              [ro.decide((c_ * alpha, r_), 1e-6) for c_, r_ in zip(cut_cells, w[:1000])])
        kg = np.linspace(-1.0, 8.0, 91)
        agree("kde (noise sample, Silverman h)", course.kde(x, kg, h), ref_kde(x, kg, h))

def chapter_6():
        from scipy import integrate, optimize, special, stats

        # Reference implementations of the statkit estimators this chapter uses.
        class RefRayleighMLE(course.Estimator):
            """sigma_hat = sqrt(sum a^2 / 2n): the MLE of the Rayleigh scale."""
            def fit(self, a):
                return np.sqrt(np.mean(np.asarray(a, float) ** 2, axis=-1) / 2)
            def fisher(self, sigma, n):
                return 4 * n / sigma ** 2

        class RefRayleighMoM(course.Estimator):
            """sigma_hat = mean(a) sqrt(2/pi): matches the first moment."""
            def fit(self, a):
                return np.mean(np.asarray(a, float), axis=-1) * math.sqrt(2 / math.pi)

        class RefWeibullMLE(course.Estimator):
            """(shape c, scale b) by the profile likelihood equation in c."""
            def fit(self, x):
                x = np.asarray(x, float)
                lx = np.log(x)
                def g(c):
                    xc = x ** c
                    return (xc @ lx) / xc.sum() - 1 / c - lx.mean()
                c = optimize.brentq(g, 0.05, 50, xtol=1e-12)
                return c, float(np.mean(x ** c) ** (1 / c))
            def fisher(self, theta, n):
                c, b = theta
                g1 = 1 - np.euler_gamma                     # psi(2) = 1 - gamma
                return n * np.array([[((g1) ** 2 + math.pi ** 2 / 6) / c ** 2, -g1 / b],
                                     [-g1 / b, (c / b) ** 2]])

        def weibull_moment_ratio(c):
            return math.exp(special.gammaln(1 + 2 / c) - 2 * special.gammaln(1 + 1 / c))

        class RefWeibullMoM(course.Estimator):
            """shape from E[x^2]/E[x]^2 = Gamma(1 + 2/c)/Gamma(1 + 1/c)^2, then scale from the mean."""
            def fit(self, x):
                x = np.asarray(x, float)
                ratio = np.mean(x * x) / np.mean(x) ** 2
                c = optimize.brentq(lambda c: weibull_moment_ratio(c) - ratio, 0.05, 50, xtol=1e-12)
                return c, float(np.mean(x) / special.gamma(1 + 1 / c))

        class RefKClutter(course.Distribution):
            """K-distributed intensity: Exp(1) speckle times Gamma(nu, mean/nu) texture."""
            def __init__(self, nu, mean=1.0):
                self.nu, self.mu = float(nu), float(mean)
            def logpdf(self, i):
                i = np.asarray(i, float)
                z = 2 * np.sqrt(self.nu * i / self.mu)
                return (math.log(2) - special.gammaln(self.nu) + (self.nu + 1) / 2 * math.log(self.nu / self.mu)
                        + (self.nu - 1) / 2 * np.log(i) + np.log(special.kve(self.nu - 1, z)) - z)
            def pdf(self, i):
                return np.exp(self.logpdf(i))
            def cdf(self, i):
                z = 2 * np.sqrt(self.nu * np.asarray(i, float) / self.mu)
                return 1 - 2 / special.gamma(self.nu) * (z / 2) ** self.nu * special.kv(self.nu, z)
            def sample(self, rng, n):
                return rng.gamma(self.nu, self.mu / self.nu, n) * rng.exponential(1.0, n)
            def moment(self, k):
                return self.mu ** k * math.factorial(k) * math.exp(special.gammaln(self.nu + k) - special.gammaln(self.nu)) / self.nu ** k
            def mean(self):
                return self.mu
            def var(self):
                return self.moment(2) - self.mu ** 2

        class RefKMoM(course.Estimator):
            """nu from E[I^2] = 2 mu^2 (1 + 1/nu): nu_hat = 1/(m2/(2 m1^2) - 1); negative or infinite when m2 <= 2 m1^2."""
            def fit(self, i):
                i = np.asarray(i, float)
                m1, m2 = np.mean(i, axis=-1), np.mean(i * i, axis=-1)
                with np.errstate(divide="ignore"):
                    return 1 / (m2 / (2 * m1 * m1) - 1), m1

        class RefKMLE(course.Estimator):
            def fit(self, i):
                i = np.asarray(i, float)
                nu0, mu0 = RefKMoM().fit(i)
                nu0 = nu0 if 0.05 < nu0 < 50 else 1.0
                res = optimize.minimize(lambda p: -np.sum(RefKClutter(math.exp(p[0]), math.exp(p[1])).logpdf(i)),
                                        [math.log(nu0), math.log(mu0)], method="Nelder-Mead",
                                        options={"xatol": 1e-8, "fatol": 1e-10})
                return float(math.exp(res.x[0])), float(math.exp(res.x[1]))

        def ref_linear_inversion_bloch(k_up, shots):
            return 2 * np.asarray(k_up, float) / shots - 1

        def ref_density_matrix(r):
            sx = np.array([[0, 1], [1, 0]], complex)
            sy = np.array([[0, -1j], [1j, 0]])
            sz = np.diag([1.0, -1.0]).astype(complex)
            return 0.5 * (np.eye(2) + r[0] * sx + r[1] * sy + r[2] * sz)

        def ref_bloch_mle(k_up, shots):
            """Maximum-likelihood Bloch vector in the ball |r| <= 1 from up-counts along x, y, z."""
            k = np.asarray(k_up, float)
            r_li = ref_linear_inversion_bloch(k, shots)
            if r_li @ r_li <= 1:
                return r_li                                   # interior: the unconstrained maximum is in the ball
            def nll(a):
                v = np.clip([math.sin(a[0]) * math.cos(a[1]), math.sin(a[0]) * math.sin(a[1]), math.cos(a[0])],
                            -1 + 1e-15, 1 - 1e-15)
                return -float(k @ np.log1p(v) + (shots - k) @ np.log1p(-v))
            u = r_li / np.linalg.norm(r_li)
            a = optimize.minimize(nll, [math.acos(u[2]), math.atan2(u[1], u[0])], method="Nelder-Mead",
                                  options={"xatol": 1e-10, "fatol": 1e-12}).x
            return np.array([math.sin(a[0]) * math.cos(a[1]), math.sin(a[0]) * math.sin(a[1]), math.cos(a[0])])

        def mc_sd_tol(sd, x):
            # 3 standard errors of a sample standard deviation, from the sample kurtosis
            k = np.mean((x - x.mean()) ** 4) / x.var() ** 2
            return 3 * sd * math.sqrt((k - 1) / (4 * len(x)))

        print("--- 6.1 bias, variance and MSE: the quadrature variance from n = 16 samples, sigma^2 = 1/2 (seed 601)")
        n, s2 = 16, 0.5
        iq = np.random.default_rng(601).normal(0, math.sqrt(s2), (100_000, n))
        ss = np.sum((iq - iq.mean(axis=1, keepdims=True)) ** 2, axis=1)
        print("  divisor   bias (exact)   MSE (exact)   MSE (Monte Carlo, 1e5 samples)")
        for d in (n - 1, n, n + 1):
            bias = s2 * ((n - 1) / d - 1)
            mse = s2 ** 2 * (2 * (n - 1) / d ** 2 + ((n - 1) / d - 1) ** 2)
            err2 = (ss / d - s2) ** 2
            print(f"  n {d - n:+d}     {bias:+.5f}      {mse:.6f}      {err2.mean():.6f}")
            check_close(f"divisor {d}: Monte Carlo MSE vs (sigma^4)(2(n-1)/d^2 + ((n-1)/d - 1)^2) (3 s.e.)", err2.mean(), mse,
                        3 * err2.std(ddof=1) / math.sqrt(len(err2)), 6)
        check_close("divisor n + 1 MSE = 2 sigma^4/(n + 1)", s2 ** 2 * (2 * (n - 1) / (n + 1) ** 2 + (4 / (n + 1) ** 2)),
                    2 * s2 ** 2 / (n + 1), 1e-15)

        print("--- 6.2 Rayleigh envelope: method of moments vs maximum likelihood, n = 100 (seed 602)")
        sig, n = 1 / math.sqrt(2), 100
        a = np.random.default_rng(602).rayleigh(sig, (20_000, n))
        mle, mom = course.RayleighMLE().fit(a), course.RayleighMoM().fit(a)
        # exact finite-n: sum a^2 / sigma^2 is chi^2 with 2n d.o.f.; the MoM estimator is linear in the mean
        e_mle = sig * math.exp(special.gammaln(n + 0.5) - special.gammaln(n)) / math.sqrt(n)
        v_mle = sig ** 2 - e_mle ** 2
        v_mom = sig ** 2 * (4 / math.pi - 1) / n
        print(f"  n Var: MLE {n * mle.var(ddof=1):.5f} (exact {n * v_mle:.5f}, CRB sigma^2/4 = {sig ** 2 / 4:.5f}),"
              f" MoM {n * mom.var(ddof=1):.5f} (exact sigma^2 (4/pi - 1) = {n * v_mom:.5f})")
        print(f"  bias: MLE {mle.mean() - sig:+.5f} (exact {e_mle - sig:+.5f}), MoM {mom.mean() - sig:+.5f} (exact 0);"
              f" asymptotic efficiency of MoM 1/(4(4/pi - 1)) = {1 / (4 * (4 / math.pi - 1)):.4f}")
        check_close("MLE variance, Monte Carlo vs exact chi^2 result (3 s.e.)", n * mle.var(ddof=1), n * v_mle,
                    2 * n * mc_sd_tol(math.sqrt(v_mle), mle) * math.sqrt(v_mle), 6)
        check_close("MoM variance, Monte Carlo vs sigma^2 (4/pi - 1)/n (3 s.e.)", n * mom.var(ddof=1), n * v_mom,
                    2 * n * mc_sd_tol(math.sqrt(v_mom), mom) * math.sqrt(v_mom), 6)
        check_close("MLE bias, Monte Carlo vs exact (3 s.e.)", mle.mean() - sig, e_mle - sig, 3 * math.sqrt(v_mle / len(mle)), 6)
        check_close("MoM bias = 0 (3 s.e.)", mom.mean() - sig, 0.0, 3 * math.sqrt(v_mom / len(mom)), 6)
        check_close("exact MLE variance -> CRB sigma^2/(4n) (within 1/n)", n * v_mle, sig ** 2 / 4, sig ** 2 / 4 / n)

        c0, n, reps = 1.5, 500, 400
        b0 = 1 / math.sqrt(special.gamma(1 + 2 / c0))       # unit mean power, as in Chapter 2
        print(f"--- 6.3 Weibull clutter amplitude, shape c = 1.5, unit mean power (b = {b0:.4f}): n = {n} cells,"
              f" {reps} data sets (seed 603)")
        rng = np.random.default_rng(603)
        fits = np.array([[*course.WeibullMLE().fit(xx), *course.WeibullMoM().fit(xx)] for xx in b0 * rng.weibull(c0, (reps, n))])
        c_mle, c_mom = fits[:, 0], fits[:, 2]
        v_cf = np.linalg.inv(course.WeibullMLE().fisher((c0, b0), 1))[0, 0]

        def wb_score(x):
            z = (x / b0) ** c0
            return np.array([1 / c0 + np.log(x / b0) * (1 - z), (c0 / b0) * (z - 1)])
        wpdf = lambda x: stats.weibull_min.pdf(x, c0, scale=b0)
        fi_quad = np.array([[integrate.quad(lambda x: wb_score(x)[i] * wb_score(x)[j] * wpdf(x), 0, np.inf, limit=200)[0]
                             for j in range(2)] for i in range(2)])
        m = [b0 ** k * special.gamma(1 + k / c0) for k in range(5)]
        cov_m = np.array([[m[2] - m[1] ** 2, m[3] - m[1] * m[2]], [m[3] - m[1] * m[2], m[4] - m[2] ** 2]])
        grad = np.array([-2 * m[2] / m[1] ** 3, 1 / m[1] ** 2])
        dh = (course.weibull_moment_ratio(c0 + 1e-5) - course.weibull_moment_ratio(c0 - 1e-5)) / 2e-5
        v_mom_c = grad @ cov_m @ grad / dh ** 2
        print(f"  sd of c_hat: MLE {c_mle.std(ddof=1):.4f} (asymptotic sqrt(6/pi^2) c/sqrt(n) = {math.sqrt(v_cf / n):.4f}),"
              f" MoM {c_mom.std(ddof=1):.4f} (delta method {math.sqrt(v_mom_c / n):.4f})")
        print(f"  mean c_hat: MLE {c_mle.mean():.4f}, MoM {c_mom.mean():.4f}; asymptotic efficiency of MoM {v_cf / v_mom_c:.3f}")
        check_close("Var c_hat x n: inverse Fisher (closed form) vs 6 c^2/pi^2", v_cf, 6 * c0 ** 2 / math.pi ** 2, 1e-12)
        check("Fisher matrix: closed form vs quadrature of the score outer product, all entries to 1e-7",
              bool(np.max(np.abs(course.WeibullMLE().fisher((c0, b0), 1) - fi_quad)) < 1e-7))
        check_close("MLE sd of c_hat vs asymptotic (3 s.e.)", c_mle.std(ddof=1), math.sqrt(v_cf / n),
                    mc_sd_tol(math.sqrt(v_cf / n), c_mle), 6)
        check_close("MoM sd of c_hat vs delta method (3 s.e.)", c_mom.std(ddof=1), math.sqrt(v_mom_c / n),
                    mc_sd_tol(math.sqrt(v_mom_c / n), c_mom), 6)
        check_close("MLE mean c_hat = 1.5 (3 s.e.)", c_mle.mean(), c0, 3 * c_mle.std(ddof=1) / math.sqrt(reps), 6)
        check_close("MoM mean c_hat = 1.5 (3 s.e.)", c_mom.mean(), c0, 3 * c_mom.std(ddof=1) / math.sqrt(reps), 6)

        print("--- 6.4 K-distributed clutter intensity, nu = 1, mean 1 (seeds 604, 605, 606)")
        kd = course.KClutter(1.0, 1.0)
        kd_n = 1000
        data = kd.sample(np.random.default_rng(604), kd_n)
        nu_mom, mu_mom = course.KMoM().fit(data)
        nu_mle, mu_mle = course.KMLE().fit(data)
        # Fisher information per sample by quadrature, two ways: E[score score^T] and -E[Hessian]
        h = 1e-4
        def lp(nu, mu, i):
            return course.KClutter(nu, mu).logpdf(i)
        def score(i):
            return np.array([(lp(1 + h, 1, i) - lp(1 - h, 1, i)) / (2 * h), (lp(1, 1 + h, i) - lp(1, 1 - h, i)) / (2 * h)])
        def neg_hess(i):
            h2 = 1e-3
            f = lambda dn, dm: lp(1 + dn, 1 + dm, i)
            return -np.array([[(f(h2, 0) - 2 * f(0, 0) + f(-h2, 0)) / h2 ** 2,
                               (f(h2, h2) - f(h2, -h2) - f(-h2, h2) + f(-h2, -h2)) / (4 * h2 ** 2)],
                              [0, (f(0, h2) - 2 * f(0, 0) + f(0, -h2)) / h2 ** 2]])
        def quad_mat(fn):
            out = np.zeros((2, 2))
            for (i, j) in ((0, 0), (0, 1), (1, 1)):
                out[i, j] = out[j, i] = sum(integrate.quad(lambda t: fn(t)[i, j] * kd.pdf(t), lo, hi, limit=200)[0]
                                            for lo, hi in ((0, 1e-6), (1e-6, 1), (1, 60)))
            return out
        fi_k = quad_mat(lambda t: np.outer(score(t), score(t)))
        fi_k2 = quad_mat(neg_hess)
        v_nu_mle = np.linalg.inv(fi_k)[0, 0]
        mk = [kd.moment(k) for k in range(5)]
        cov_k = np.array([[mk[2] - mk[1] ** 2, mk[3] - mk[1] * mk[2]], [mk[3] - mk[1] * mk[2], mk[4] - mk[2] ** 2]])
        # nu = 1/(m2/(2 m1^2) - 1): gradient at the true moments (m1, m2) = (1, 4)
        gq = 1 / (mk[2] / (2 * mk[1] ** 2) - 1) ** 2
        grad_k = np.array([gq * mk[2] / mk[1] ** 3, -gq / (2 * mk[1] ** 2)])
        v_nu_mom = grad_k @ cov_k @ grad_k
        print(f"  one data set of {kd_n} cells: MoM nu = {nu_mom:.3f}, MLE nu = {nu_mle:.3f}, MLE mean = {mu_mle:.3f}")
        print(f"  asymptotic sd of nu_hat at n = {kd_n}: MLE {math.sqrt(v_nu_mle / kd_n):.4f}, MoM (delta method)"
              f" {math.sqrt(v_nu_mom / kd_n):.4f}; MoM efficiency {v_nu_mle / v_nu_mom:.3f} (1/{v_nu_mom / v_nu_mle:.1f})")
        print(f"  errors in standard errors: MLE {(nu_mle - 1) / math.sqrt(v_nu_mle / kd_n):+.2f},"
              f" MoM {(nu_mom - 1) / math.sqrt(v_nu_mom / kd_n):+.2f}")
        check_close("K pdf integrates to 1 (quadrature)", sum(integrate.quad(kd.pdf, lo, hi, limit=200)[0]
                                                             for lo, hi in ((0, 1), (1, np.inf))), 1.0, 1e-9)
        check_close("E[I^2] = 2 mu^2 (1 + 1/nu) = 4 vs quadrature", mk[2],
                    sum(integrate.quad(lambda t: t * t * kd.pdf(t), lo, hi, limit=200)[0] for lo, hi in ((0, 1), (1, np.inf))),
                    1e-8)
        check_close("Fisher info (nu, nu): E[score^2] vs -E[d^2 log p]", fi_k[0, 0], fi_k2[0, 0], 1e-4, 6)
        check_close("Fisher info (nu, mu): E[score score] vs -E[d^2 log p]", fi_k[0, 1], fi_k2[0, 1], 1e-4, 6)
        check_close("MLE nu on the data set = 1 (3 asymptotic s.e.)", nu_mle, 1.0, 3 * math.sqrt(v_nu_mle / kd_n), 6)
        check_close("MLE mean on the data set = 1 (3 asymptotic s.e.)", mu_mle, 1.0,
                    3 * math.sqrt(np.linalg.inv(fi_k)[1, 1] / kd_n), 6)
        check_close("MoM nu on the data set = 1 (3 asymptotic s.e.)", nu_mom, 1.0, 3 * math.sqrt(v_nu_mom / kd_n), 6)
        nu_of = lambda m1, m2: 1 / (m2 / (2 * m1 * m1) - 1)
        d = 1e-6
        grad_num = np.array([(nu_of(1 + d, 4) - nu_of(1 - d, 4)) / (2 * d), (nu_of(1, 4 + d) - nu_of(1, 4 - d)) / (2 * d)])
        print(f"  n Var(nu_hat): MLE {v_nu_mle:.3f} (inverse Fisher), MoM {v_nu_mom:.3f}"
              f" (16 Var I - 4 Cov(I, I^2) + Var(I^2)/4 = 48 - 128 + 140)")
        check_close("MoM n Var = 60 from the moments 1, 4, 36, 576", v_nu_mom, 60.0, 1e-9)
        check_close("MoM delta-method variance: analytic vs numerical gradient", v_nu_mom, grad_num @ cov_k @ grad_num, 1e-6, 8)
        fail = []
        for seed, windows in ((605, 20_000), (606, 200_000)):
            r_ = np.random.default_rng(seed)
            nu32 = course.KMoM().fit(kd.sample(r_, 32 * windows).reshape(windows, 32))[0]
            fail.append((float(np.mean(~(nu32 > 0))), windows))
        print(f"  32-cell windows: MoM nu_hat < 0 or infinite in {fail[0][0]:.3f} of {fail[0][1]} windows"
              f" ({fail[1][0]:.4f} of {fail[1][1]})")
        check_close("MoM failure rate: two independent runs agree (3 combined s.e.)", fail[0][0], fail[1][0],
                    3 * math.sqrt(fail[1][0] * (1 - fail[1][0]) * (1 / fail[0][1] + 1 / fail[1][1])), 6)

        print("--- 6.5 qubit tomography: linear inversion vs maximum likelihood, 1000 shots per axis (seeds 607, 608)")
        shots = 1000
        r_true = np.array([math.sin(math.pi / 3), 0.0, math.cos(math.pi / 3)])
        p_up = (1 + r_true) / 2
        k_up = np.random.default_rng(607).binomial(shots, p_up)
        r_li = course.linear_inversion_bloch(k_up, shots)
        ev = np.linalg.eigvalsh(course.density_matrix(r_li))
        r_ml = course.bloch_mle(k_up, shots)
        print(f"  counts up (x, y, z) = {tuple(int(v) for v in k_up)}; linear inversion r = ({r_li[0]:.3f}, {r_li[1]:.3f},"
              f" {r_li[2]:.3f}), |r| = {np.linalg.norm(r_li):.4f}")
        print(f"  rho eigenvalues {ev[0]:+.4f}, {ev[1]:+.4f}; MLE r = ({r_ml[0]:.3f}, {r_ml[1]:.3f}, {r_ml[2]:.3f}),"
              f" |r| = {np.linalg.norm(r_ml):.4f}")
        r_proj = r_li / np.linalg.norm(r_li)
        loglik = lambda v: float(k_up @ np.log1p(v) + (shots - k_up) @ np.log1p(-v))
        print(f"  radial projection r/|r| = ({r_proj[0]:.3f}, {r_proj[1]:.3f}, {r_proj[2]:.3f}):"
              f" log-likelihood {loglik(r_proj) - loglik(r_ml):+.3f} relative to the MLE")
        check("MLE log-likelihood exceeds the radial projection's (both on the sphere)", loglik(r_ml) > loglik(r_proj))
        se_r = np.sqrt((1 - r_true ** 2) / shots)
        zs = (r_li - r_true) / se_r
        print(f"  count errors in standard deviations (x, y, z): ({zs[0]:+.2f}, {zs[1]:+.2f}, {zs[2]:+.2f})")
        check("linear inversion within 3 s.e. of the true Bloch vector, each axis", bool(np.all(np.abs(r_li - r_true) <= 3 * se_r)))
        check_close("rho eigenvalues = (1 -+ |r|)/2: smallest", ev[0], (1 - np.linalg.norm(r_li)) / 2, 1e-14)
        check_close("MLE lies on the Bloch sphere when |r_LI| > 1", np.linalg.norm(r_ml), 1.0, 1e-12)
        # exact probability that linear inversion is unphysical: sum over (k_x, k_z), binomial tail in k_y
        kk = np.arange(shots + 1)
        px, pz = stats.binom.pmf(kk, shots, p_up[0]), stats.binom.pmf(kk, shots, p_up[2])
        rest = 1 - (2 * kk[:, None] / shots - 1) ** 2 - (2 * kk[None, :] / shots - 1) ** 2
        lim = np.sqrt(np.clip(rest, 0, None))                 # need |2 k_y/N - 1| > lim
        lo, hi = np.ceil(shots * (1 - lim) / 2 - 1e-9) - 1, np.floor(shots * (1 + lim) / 2 + 1e-9)
        p_in = stats.binom.cdf(hi, shots, 0.5) - stats.binom.cdf(lo, shots, 0.5)
        p_out = np.where(rest < 0, 1.0, 1 - p_in)
        p_unphys = float(px @ p_out @ pz)
        rng = np.random.default_rng(608)
        reps = 500
        ks = rng.binomial(shots, p_up, (reps, 3))
        lis = course.linear_inversion_bloch(ks, shots)
        outside = np.sum(lis ** 2, axis=1) > 1
        mls = np.array([course.bloch_mle(k, shots) for k in ks])
        mse_li = np.sum((lis - r_true) ** 2, axis=1)
        mse_ml = np.sum((mls - r_true) ** 2, axis=1)
        print(f"  P(|r_LI| > 1): exact {p_unphys:.4f}, Monte Carlo {outside.mean():.3f} ({reps} experiments)")
        print(f"  mean squared error x N: linear inversion {shots * mse_li.mean():.3f} (exact sum(1 - r_i^2) = 2),"
              f" MLE {shots * mse_ml.mean():.3f}")
        check_close("P(unphysical): Monte Carlo vs exact sum (3 s.e.)", outside.mean(), p_unphys,
                    3 * math.sqrt(p_unphys * (1 - p_unphys) / reps), 6)
        check_close("LI MSE x N = 2 (3 s.e.)", shots * mse_li.mean(), 2.0, 3 * shots * mse_li.std(ddof=1) / math.sqrt(reps), 6)
        check("MLE MSE below linear inversion on the same data (paired, 3 s.e. of the difference)",
              (mse_li - mse_ml).mean() > 3 * (mse_li - mse_ml).std(ddof=1) / math.sqrt(reps))

        exercise_answers()
        t, n = 3.0, 16
        p = math.exp(-t)
        g = stats.gamma(n)
        e_umvue = integrate.quad(lambda s: (1 - t / s) ** (n - 1) * g.pdf(s), t, np.inf)[0]
        v_umvue = integrate.quad(lambda s: (1 - t / s) ** (2 * n - 2) * g.pdf(s), t, np.inf)[0] - p * p
        e_plug = integrate.quad(lambda s: math.exp(-t * n / s) * g.pdf(s), 0, np.inf)[0]
        print(f"  1. P(X > 3) = e^-3 = {p:.6f} from 16 cells: fraction above, var {p * (1 - p) / n:.6f};"
              f" UMVUE (1 - t/S)^15, mean {e_umvue:.6f}, var {v_umvue:.6f}; plug-in e^(-t/xbar), mean {e_plug:.6f}")
        check_close("1. UMVUE is unbiased (quadrature over S ~ Gamma(16))", e_umvue, p, 1e-10, 8)
        s_mc = np.random.default_rng(609).gamma(n, 1.0, 200_000)
        um = np.where(s_mc > t, (1 - t / np.maximum(s_mc, t)) ** (n - 1), 0.0)
        check_close("1. UMVUE variance: quadrature vs Monte Carlo (3 s.e.)", um.var(ddof=1), v_umvue,
                    3 * math.sqrt((np.mean((um - um.mean()) ** 4) - um.var() ** 2) / len(um)), 6)
        plug = np.exp(-t * n / s_mc)
        check_close("1. plug-in e^(-t/xbar) mean: quadrature vs Monte Carlo (3 s.e.)", plug.mean(), e_plug,
                    3 * plug.std(ddof=1) / math.sqrt(len(plug)), 6)
        check("1. UMVUE variance below the indicator average's p(1 - p)/n", v_umvue < p * (1 - p) / n)
        print(f"  2. Rayleigh MoM efficiency 1/(4(4/pi - 1)) = {1 / (4 * (4 / math.pi - 1)):.4f}")
        check_close("2. efficiency = (CRB sigma^2/4)/(sigma^2 (4/pi - 1))", 1 / (4 * (4 / math.pi - 1)),
                    (sig ** 2 / 4) / (sig ** 2 * (4 / math.pi - 1)), 1e-15)
        n_c = math.ceil(6 * c0 ** 2 / (math.pi ** 2 * 0.05 ** 2))
        print(f"  3. Weibull shape to +-0.05 (one s.e.): n = 6 c^2/(pi^2 0.05^2) -> {n_c} cells")
        check("3. sd(n) <= 0.05 < sd(n - 1)", math.sqrt(v_cf / n_c) <= 0.05 < math.sqrt(v_cf / (n_c - 1)))
        p500 = stats.binom.pmf(500, 1000, 0.5)
        print(f"  4. pure state along z: P(|r_LI| > 1) = 1 - P(k_x = 500)^2 = {1 - p500 ** 2:.5f} (P(k = 500) = {p500:.5f})")
        check_close("4. P(k = 500) vs Stirling sqrt(2/(pi N))", p500, math.sqrt(2 / (math.pi * 1000)), 2e-5)

        course_vs_reference()
        agree("RayleighMLE.fit, RayleighMoM.fit (20000 data sets, seed 602), RayleighMLE.fisher",
              (mle, mom, course.RayleighMLE().fisher(sig, 100)), (RefRayleighMLE().fit(a), RefRayleighMoM().fit(a),
                                                                  RefRayleighMLE().fisher(sig, 100)))
        wsets = b0 * np.random.default_rng(603).weibull(c0, (400, 500))[:20]
        agree("WeibullMLE.fit, WeibullMoM.fit (the first 20 data sets of seed 603)",
              [(*course.WeibullMLE().fit(xx), *course.WeibullMoM().fit(xx)) for xx in wsets],
              [(*RefWeibullMLE().fit(xx), *RefWeibullMoM().fit(xx)) for xx in wsets])
        agree("WeibullMLE.fisher((1.5, b), 500)", course.WeibullMLE().fisher((c0, b0), 500), RefWeibullMLE().fisher((c0, b0), 500))
        agree("weibull_moment_ratio (c = 0.5 .. 5)", [course.weibull_moment_ratio(cc) for cc in np.linspace(0.5, 5, 10)],
              [weibull_moment_ratio(cc) for cc in np.linspace(0.5, 5, 10)])
        rk, ig = RefKClutter(1.0, 1.0), np.linspace(0.01, 40.0, 400)
        agree("KClutter(1, 1): logpdf, pdf, moment(0..4), mean, var",
              (kd.logpdf(ig), kd.pdf(ig), [kd.moment(j) for j in range(5)], kd.mean(), kd.var()),
              (rk.logpdf(ig), rk.pdf(ig), [rk.moment(j) for j in range(5)], rk.mean(), rk.var()))
        agree("KClutter.cdf: 1 - sf (statkit, scaled Bessel) vs 1 - 2/Gamma(nu) (z/2)^nu K_nu(z)", kd.cdf(ig), rk.cdf(ig), atol=1e-15)
        agree("KClutter.sample, seed 604", kd.sample(np.random.default_rng(604), kd_n), rk.sample(np.random.default_rng(604), kd_n))
        w32 = kd.sample(np.random.default_rng(605), 32 * 20_000).reshape(20_000, 32)
        agree("KMoM.fit (the seed 604 data set; 20000 windows of 32, seed 605)", (course.KMoM().fit(data), course.KMoM().fit(w32)),
              (RefKMoM().fit(data), RefKMoM().fit(w32)))
        agree("KMLE.fit (the seed 604 data set)", course.KMLE().fit(data), RefKMLE().fit(data))
        agree("linear_inversion_bloch, density_matrix, bloch_mle (seed 607 counts)",
              (r_li, course.density_matrix(r_li), r_ml),
              (ref_linear_inversion_bloch(k_up, shots), ref_density_matrix(ref_linear_inversion_bloch(k_up, shots)),
               ref_bloch_mle(k_up, shots)))
        agree("linear_inversion_bloch, bloch_mle (the first 50 experiments of seed 608)",
              (lis[:50], mls[:50]), (ref_linear_inversion_bloch(ks[:50], shots), np.array([ref_bloch_mle(k, shots) for k in ks[:50]])))


def chapter_7():
        # Chapter 7 — Fisher information and the Cramér–Rao bound.
        # Reference implementations (ref_*) of the statkit names the chapter uses;
        # the chapter computes with statkit's versions and checks them against these at its end.
        from scipy import stats

        class ref_BornAngleMLE(course.Estimator):
            """Polar angle θ of a qubit from k "up" results in n z-basis shots, p = cos²(θ/2)."""

            def fit(self, data):
                k, n = data
                return 2.0 * np.arccos(np.sqrt(np.asarray(k) / n))

            def fisher(self, theta, n):
                return float(n)          # (dp/dθ)² / (p(1 − p)) = 1 for every θ in (0, π)

        def ref_rect_pulse(duration, fs):
            return np.ones(int(round(duration * fs)), dtype=complex)

        def ref_lfm_chirp(bandwidth, duration, fs):
            n = int(round(duration * fs))
            t = (np.arange(n) - (n - 1) / 2) / fs
            return np.exp(1j * np.pi * (bandwidth / duration) * t**2)

        def ref_rms_bandwidth(s, fs, nfft=255):
            """rms bandwidth about the spectral centroid of the band-limited pulse s (Hz)."""
            w = np.abs(np.fft.fft(s, nfft)) ** 2
            f = np.fft.fftfreq(nfft, 1 / fs)
            fbar = np.sum(f * w) / np.sum(w)
            return float(np.sqrt(np.sum((f - fbar) ** 2 * w) / np.sum(w)))

        def ref_crb_time_delay(beta_rms, snr):
            """Variance bound (s²) for a delay, unknown amplitude and phase; snr = E/σ² (matched-filter output)."""
            return 1.0 / (8 * math.pi**2 * beta_rms**2 * snr)

        def ref_crb_frequency(n, snr, dt):
            """Variance bound (Hz²) for the frequency of a complex tone, n samples, per-sample snr = A²/σ²."""
            return 3.0 / (2 * math.pi**2 * dt**2 * snr * n * (n * n - 1))

        def _newton_peak(g, w, x, iters=4):
            # maximize |C(x)|², C(x) = Σ g e^{w x} (rows of g are independent problems)
            for _ in range(iters):
                e = np.exp(w * x[:, None])
                c0, c1, c2 = (g * e).sum(1), (g * w * e).sum(1), (g * w * w * e).sum(1)
                x = x - np.real(np.conj(c0) * c1) / (np.abs(c1) ** 2 + np.real(np.conj(c0) * c2))
            return x

        def ref_time_delay_mle(x, s, fs, upsample=4):
            """Delay (s) of the replica s in each row of x (FFT grid of len(x[0]) points; s at lag 0)."""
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

        def ref_tone_frequency_mle(x, dt, upsample=16):
            """Frequency (Hz) of a complex tone in each row of x: the periodogram peak, refined."""
            x = np.atleast_2d(x)
            n = x.shape[1]
            j = np.argmax(np.abs(np.fft.fft(x, upsample * n, axis=1)), axis=1)
            return _newton_peak(x, -2j * np.pi * np.arange(n) * dt, np.fft.fftfreq(upsample * n, dt)[j])

        class ref_ToneFrequencyMLE(course.Estimator):
            def __init__(self, dt, snr):
                self.dt, self.snr = dt, snr

            def fit(self, data):
                return float(ref_tone_frequency_mle(data, self.dt)[0])

            def fisher(self, theta, n):
                return 1.0 / ref_crb_frequency(n, self.snr, self.dt)

        def ref_phase_fisher(n_qubits, state="product"):
            """Classical Fisher information about φ per repetition, at the optimal working point."""
            return float(n_qubits if state == "product" else n_qubits**2)

        def bernoulli_fisher(p_of, theta, h=1e-6):
            # second method: (dp/dθ)²/(p(1−p)) with a central difference
            p, dp = p_of(theta), (p_of(theta + h) - p_of(theta - h)) / (2 * h)
            return dp * dp / (p * (1 - p))

        def binomial_moments(n, p, estimate):
            # exact E and MSE of estimate(k) under Binomial(n, p): sums over the pmf
            k = np.arange(n + 1)
            pmf = stats.binom.pmf(k, n, p)
            e = estimate(k)
            return float(np.sum(pmf * e)), pmf, e

        # --- (a) the running qubit: θ = π/3 from N = 1000 z-basis shots
        print("--- 7.1 qubit polar angle from z-basis shots (theta = pi/3, N = 1000)")
        th, n_shots = math.pi / 3, 1000
        est = course.BornAngleMLE()
        i_num = bernoulli_fisher(lambda t: math.cos(t / 2) ** 2, th)
        print(f"  Fisher information per shot: closed form 1, central difference {i_num:.8f}")
        check_close("I(theta) per shot = 1 (numerical (dp/dθ)²/(p(1−p)))", i_num, 1.0, 1e-7, 6)
        check("BornAngleMLE.fisher(θ, N) = N", est.fisher(th, n_shots) == n_shots)
        mean_t, pmf, e = binomial_moments(n_shots, 0.75, lambda k: est.fit((k, n_shots)))
        mse_t = float(np.sum(pmf * (e - th) ** 2))
        print(f"  CRB sd = 1/sqrt(N) = {1 / math.sqrt(n_shots):.5f} rad; exact sd of the MLE (sum over the binomial) "
              f"= {math.sqrt(mse_t):.5f} rad, bias = {mean_t - th:+.1e} rad, MSE/CRB = {mse_t * n_shots:.4f}")
        check("exact MSE of θ̂ within 1% of the CRB 1/N", abs(mse_t * n_shots - 1) < 0.01)
        p_hat_var = float(np.sum(pmf * (np.arange(n_shots + 1) / n_shots - 0.75) ** 2))
        check_close("p̂ = k/N is efficient: Var = p(1−p)/N exactly", p_hat_var, 0.75 * 0.25 / n_shots, 1e-15)

        # --- (b) time-delay CRB: rectangular pulse vs LFM chirp
        print("--- 7.2 time delay: rectangular pulse vs LFM chirp (tau = 10 us, B = 1 MHz, fs = 4 MHz, 255-point grid)")
        fs, tau, bw, nfft = 4e6, 10e-6, 1e6, 255
        rect, chirp = course.rect_pulse(tau, fs), course.lfm_chirp(bw, tau, fs)

        def beta_sinc(s, fs_):
            # second method: ∫|s'|² dt of the sinc interpolant, from -R''(m) = (π²/3, 2(−1)^m/m²)
            m = np.subtract.outer(np.arange(len(s)), np.arange(len(s)))
            kern = np.where(m == 0, math.pi**2 / 3, 2.0 * (-1.0) ** m / np.where(m == 0, 1, m) ** 2)
            return fs_ / (2 * math.pi) * math.sqrt(np.real(np.conj(s) @ kern @ s) / np.vdot(s, s).real)

        b_rect, b_chirp = course.rms_bandwidth(rect, fs, nfft), course.rms_bandwidth(chirp, fs, nfft)
        b_rect8 = course.rms_bandwidth(course.rect_pulse(tau, 2 * fs), 2 * fs, 2 * nfft + 1)
        b_edge = math.sqrt(fs * math.log(2) / (math.pi**2 * tau))
        print(f"  beta_rms: rectangular {b_rect / 1e3:.2f} kHz (sqrt(fs ln2/(pi^2 tau)) = {b_edge / 1e3:.2f} kHz); "
              f"at fs = 8 MHz {b_rect8 / 1e3:.2f} kHz")
        print(f"  beta_rms: chirp {b_chirp / 1e3:.2f} kHz; sqrt(beta_chirp^2 - beta_rect^2) = "
              f"{math.sqrt(b_chirp**2 - b_rect**2) / 1e3:.2f} kHz vs B/sqrt(12) = {bw / math.sqrt(12) / 1e3:.2f} kHz")
        check_close("rect β (FFT grid) = β of the sinc interpolant (time domain), relative",
                    b_rect / beta_sinc(rect, fs), 1.0, 1e-5, 6)
        check_close("chirp β (FFT grid) = β of the sinc interpolant (time domain), relative",
                    b_chirp / beta_sinc(chirp, fs), 1.0, 1e-5, 6)
        check("rect β within 0.1% of the edge formula sqrt(fs ln2/(π²τ))", abs(b_rect / b_edge - 1) < 1e-3)
        check("rect β grows as sqrt(fs): ratio at 8 and 4 MHz within 0.1% of sqrt 2",
              abs(b_rect8 / b_rect / math.sqrt(2) - 1) < 1e-3)
        check("chirp: β² − β_rect² within 3% of the FM term B²/12",
              abs(math.sqrt(b_chirp**2 - b_rect**2) / (bw / math.sqrt(12)) - 1) < 0.03)

        rng = np.random.default_rng(701)
        trials, tau0 = 2000, 0.3 / fs
        f_grid = np.fft.fftfreq(nfft, 1 / fs)
        se_ratio = math.sqrt(2 / trials)
        print(f"  global delay MLE, {trials} trials per cell (seed 701), true delay 0.3 samples; "
              f"CRB sd and MSE/CRB (3 s.e. of MSE/CRB = {3 * se_ratio:.3f}):")
        print("    SNR (dB)    rect: CRB sd    MSE/CRB     chirp: CRB sd    MSE/CRB")
        ratios = {}
        for snr_db in (13.18, 20.0, 30.0):
            snr = 10 ** (snr_db / 10)
            row = []
            for name, s in (("rect", rect), ("chirp", chirp)):
                s_pad = np.zeros(nfft, dtype=complex)
                s_pad[: len(s)] = s
                shifted = np.fft.ifft(np.fft.fft(s_pad) * np.exp(-2j * np.pi * f_grid * tau0))
                amp = math.sqrt(snr / np.vdot(s_pad, s_pad).real) * np.exp(2j * np.pi * rng.random(trials))
                noise = (rng.standard_normal((trials, nfft)) + 1j * rng.standard_normal((trials, nfft))) / math.sqrt(2)
                x = amp[:, None] * shifted[None, :] + noise
                err = course.time_delay_mle(x, s_pad, fs) - tau0
                crb = course.crb_time_delay(course.rms_bandwidth(s_pad, fs, nfft), snr)
                ratios[name, snr_db] = float(np.mean(err**2) / crb)
                row.append(f"{math.sqrt(crb) * 1e9:8.1f} ns  {ratios[name, snr_db]:9.2f}")
            print(f"    {snr_db:7.2f}     {row[0]}        {row[1]}")
        check("13.18 dB: both global MLEs have outliers, MSE > 10 × CRB",
              ratios["rect", 13.18] > 10 and ratios["chirp", 13.18] > 10)
        check("20 dB: the rectangular pulse is still above its bound (MSE > 1.5 × CRB)", ratios["rect", 20.0] > 1.5)
        check_close("20 dB: chirp MSE/CRB = 1 (3 s.e.)", ratios["chirp", 20.0], 1.0, 3 * se_ratio, 3)
        check_close("30 dB: rect MSE/CRB = 1 (3 s.e.)", ratios["rect", 30.0], 1.0, 3 * se_ratio, 3)
        check_close("30 dB: chirp MSE/CRB = 1 (3 s.e.)", ratios["chirp", 30.0], 1.0, 3 * se_ratio, 3)
        sig_r = 3e8 / 2 * math.sqrt(course.crb_time_delay(b_chirp, 100.0))
        print(f"  chirp at 20 dB: range accuracy c sigma_tau/2 = {sig_r:.2f} m (range resolution c/2B = 150 m)")
        check_close("range sd = (c/2)/(2π β sqrt(2 SNR))", sig_r, 1.5e8 / (2 * math.pi * b_chirp * math.sqrt(200)), 1e-9)

        # --- (c) Doppler: single-tone frequency over 32 pulses, PRF 1 kHz
        print("--- 7.3 Doppler: tone frequency from 32 pulses at PRF 1 kHz (f_d = 230 Hz), seed 702")
        rng = np.random.default_rng(702)
        n_p, t_p, f_d, trials = 32, 1e-3, 230.0, 3000
        se_ratio = math.sqrt(2 / trials)
        print("    SNR/pulse  total SNR   CRB sd     rms error   MSE/CRB   errors > 1 bin (31.25 Hz)")
        mse_ratio, outl, rms_err = {}, {}, {}
        for snr_db in (-20.0, -15.0, -10.0, -5.0, -2.5, 0.0, 5.0):
            snr = 10 ** (snr_db / 10)
            tone = np.exp(2j * np.pi * f_d * np.arange(n_p) * t_p)
            amp = math.sqrt(snr) * np.exp(2j * np.pi * rng.random(trials))
            noise = (rng.standard_normal((trials, n_p)) + 1j * rng.standard_normal((trials, n_p))) / math.sqrt(2)
            err = (course.tone_frequency_mle(amp[:, None] * tone + noise, t_p) - f_d + 500.0) % 1000.0 - 500.0
            crb = course.crb_frequency(n_p, snr, t_p)
            mse_ratio[snr_db] = float(np.mean(err**2) / crb)
            rms_err[snr_db] = float(np.sqrt(np.mean(err**2)))
            outl[snr_db] = float(np.mean(np.abs(err) > 1 / (n_p * t_p)))
            print(f"    {snr_db:6.1f} dB  {snr_db + 10 * math.log10(n_p):6.1f} dB  {math.sqrt(crb):6.2f} Hz  "
                  f"{math.sqrt(np.mean(err**2)):7.1f} Hz  {mse_ratio[snr_db]:8.1f}   {100 * outl[snr_db]:5.1f} %")
        print(f"  a uniform guess over the PRF band has rms error PRF/sqrt(12) = {1 / t_p / math.sqrt(12):.1f} Hz")
        check("−20 dB/pulse: rms error within 5% of PRF/√12", abs(rms_err[-20.0] * math.sqrt(12) * t_p - 1) < 0.05)
        est_f = course.ToneFrequencyMLE(t_p, 1.0)
        check_close("Rife–Boorstyn CRB = 1/(8π² T_rms² N SNR), T_rms² = T²(N²−1)/12",
                    1 / est_f.fisher(f_d, n_p), 1 / (8 * math.pi**2 * t_p**2 * (n_p**2 - 1) / 12 * n_p), 1e-12)
        check_close("0 dB/pulse: MSE/CRB = 1 (3 s.e.)", mse_ratio[0.0], 1.0, 3 * se_ratio, 3)
        check_close("5 dB/pulse: MSE/CRB = 1 (3 s.e.)", mse_ratio[5.0], 1.0, 3 * se_ratio, 3)
        check("below threshold (≤ −10 dB/pulse): MSE > 100 × CRB, > 50% outliers",
              all(mse_ratio[s] > 100 and outl[s] > 0.5 for s in (-20.0, -15.0, -10.0)))
        check("no outliers at 0 and 5 dB/pulse", outl[0.0] == 0.0 and outl[5.0] == 0.0)
        check("ToneFrequencyMLE.fit on one noiseless record returns 230 Hz to 1e-9",
              abs(est_f.fit(np.exp(2j * np.pi * f_d * np.arange(n_p) * t_p)) - f_d) < 1e-9)

        # --- (d) phase estimation: standard quantum limit vs Heisenberg limit
        print("--- 7.4 phase estimation with N = 10 qubits, nu = 100 repetitions (exact binomial sums)")
        nq, nu, phi = 10, 100, 0.05
        _, pmf_p, e_p = binomial_moments(nq * nu, (1 - math.sin(phi)) / 2, lambda k: np.arcsin(1 - 2 * k / (nq * nu)))
        _, pmf_g, e_g = binomial_moments(nu, (1 - math.sin(nq * phi)) / 2, lambda k: np.arcsin(1 - 2 * k / nu) / nq)
        rmse_p = math.sqrt(np.sum(pmf_p * (e_p - phi) ** 2))
        rmse_g = math.sqrt(np.sum(pmf_g * (e_g - phi) ** 2))
        crb_p = 1 / math.sqrt(nu * course.phase_fisher(nq, "product"))
        crb_g = 1 / math.sqrt(nu * course.phase_fisher(nq, "ghz"))
        print(f"  product state: CRB 1/sqrt(N nu) = {crb_p:.5f} rad, MLE rms error {rmse_p:.5f} rad")
        print(f"  GHZ state:     CRB 1/(N sqrt nu) = {crb_g:.5f} rad, MLE rms error {rmse_g:.5f} rad; "
              f"gain {rmse_p / rmse_g:.3f} (sqrt N = {math.sqrt(nq):.3f})")
        i_ghz = bernoulli_fisher(lambda f: (1 - math.sin(nq * f)) / 2, phi)
        check_close("GHZ: Fisher information per repetition = N² (numerical)", i_ghz, nq**2, 1e-5, 6)
        check_close("product: Fisher information per qubit = 1 (numerical)",
                    bernoulli_fisher(lambda f: (1 - math.sin(f)) / 2, phi), 1.0, 1e-7, 6)
        check("product MLE within 2% of its CRB", abs(rmse_p / crb_p - 1) < 0.02)
        check("GHZ MLE within 2% of its CRB", abs(rmse_g / crb_g - 1) < 0.02)
        phi_far = 0.2
        p_far = (1 - math.sin(nq * phi_far)) / 2          # noiseless outcome probability
        wrapped = math.asin(1 - 2 * p_far) / nq             # what the GHZ estimator returns
        print(f"  GHZ ambiguity: true phi = {phi_far} (N phi = {nq * phi_far:.1f} > pi/2); the noiseless estimate is "
              f"{wrapped:.4f} rad = (pi - N phi)/N")
        check_close("GHZ estimate folds to (π − Nφ)/N", wrapped, (math.pi - nq * phi_far) / nq, 1e-12)

        exercise_answers()
        i_x = bernoulli_fisher(lambda t: (1 + math.cos(t - math.pi / 2)) / 2, th)
        i_y = 0.0     # p = 1/2 for every θ: dp/dθ = 0
        print(f"  1. per-shot Fisher information about theta: x axis {i_x:.6f}, y axis {i_y:.1f}")
        check_close("1. any axis in the xz plane gives I = 1", i_x, 1.0, 1e-7, 6)
        gap_db = 20 * math.log10(b_chirp / b_rect)
        print(f"  2. rect pulse needs 20 log10(beta_chirp/beta_rect) = {gap_db:.2f} dB more SNR: {20 + gap_db:.2f} dB")
        check_close("2. SNR gap from the CRB ratio (dB)", 20 + gap_db,
                    10 * math.log10(course.crb_time_delay(b_rect, 1) / course.crb_time_delay(b_chirp, 100)), 1e-9)
        rng = np.random.default_rng(704)
        snr_x = 10 ** ((20 + gap_db) / 10)
        s_pad = np.zeros(nfft, dtype=complex)
        s_pad[: len(rect)] = rect
        shifted = np.fft.ifft(np.fft.fft(s_pad) * np.exp(-2j * np.pi * f_grid * tau0))
        amp = math.sqrt(snr_x / np.vdot(s_pad, s_pad).real) * np.exp(2j * np.pi * rng.random(trials))
        noise = (rng.standard_normal((trials, nfft)) + 1j * rng.standard_normal((trials, nfft))) / math.sqrt(2)
        err = course.time_delay_mle(amp[:, None] * shifted[None, :] + noise, s_pad, fs) - tau0
        ratio_x = float(np.mean(err**2) / course.crb_time_delay(b_rect, snr_x))
        print(f"     rect MLE at {20 + gap_db:.2f} dB, {trials} trials (seed 704): MSE/CRB = {ratio_x:.2f}")
        check("2. the rect MLE is nearly efficient there: 1 ≤ MSE/CRB < 1.2", 1.0 <= ratio_x < 1.2)
        sig_v = 0.1 * math.sqrt(course.crb_frequency(32, 1.0, 1e-3)) / 2
        print(f"  3. 32 pulses at 0 dB/pulse: sigma_f = {math.sqrt(course.crb_frequency(32, 1.0, 1e-3)):.3f} Hz, "
              f"sigma_v = lambda sigma_f/2 = {sig_v:.4f} m/s")
        check_close("3. σ_v from the Rife–Boorstyn bound", sig_v, 0.05 * math.sqrt(6 / (4 * math.pi**2 * 1e-6 * 32 * 1023)), 1e-12)
        ratio_q = course.phase_fisher(100, "ghz") / course.phase_fisher(100, "product")
        print(f"  4. a 100-qubit GHZ state is worth {ratio_q:.0f} product-state repetitions of 100 qubits")
        check_close("4. N²/N = N for N = 100", ratio_q, 100.0, 0)
        var16 = stats.gamma(16, scale=1 / 16).var()       # the mean of 16 Exp(1) cells is Gamma(16, 1/16)
        print(f"  5. noise power from 16 cells: CRB relative sd 1/sqrt(16) = {1 / math.sqrt(16):.2f}; "
              f"sd of the sample mean (Gamma(16, 1/16)) = {math.sqrt(var16):.2f}")
        check_close("5. the 16-cell mean attains the CRB μ²/n", var16, 1 / 16, 1e-15)

        course_vs_reference()
        kq = np.arange(n_shots + 1)
        ref_est = ref_BornAngleMLE()
        agree("BornAngleMLE.fit (k = 0 .. 1000 of 1000), fisher", (est.fit((kq, n_shots)), est.fisher(th, n_shots)),
              (ref_est.fit((kq, n_shots)), ref_est.fisher(th, n_shots)))
        agree("rect_pulse, lfm_chirp (10 us, 1 MHz, 4 MHz)", (rect, chirp), (ref_rect_pulse(tau, fs), ref_lfm_chirp(bw, tau, fs)))
        agree("rms_bandwidth (rect and chirp at 4 MHz, rect at 8 MHz)", (b_rect, b_chirp, b_rect8),
              (ref_rms_bandwidth(ref_rect_pulse(tau, fs), fs, nfft), ref_rms_bandwidth(ref_lfm_chirp(bw, tau, fs), fs, nfft),
               ref_rms_bandwidth(ref_rect_pulse(tau, 2 * fs), 2 * fs, 2 * nfft + 1)))
        agree("crb_time_delay, crb_frequency (the table's SNRs)",
              [(course.crb_time_delay(b_chirp, 10 ** (sd / 10)), course.crb_frequency(n_p, 10 ** (sd / 10), t_p))
               for sd in (-20.0, -10.0, 0.0, 13.18, 20.0, 30.0)],
              [(ref_crb_time_delay(b_chirp, 10 ** (sd / 10)), ref_crb_frequency(n_p, 10 ** (sd / 10), t_p))
               for sd in (-20.0, -10.0, 0.0, 13.18, 20.0, 30.0)])
        rng = np.random.default_rng(701)
        s_pad = np.zeros(nfft, dtype=complex)
        s_pad[: len(chirp)] = chirp
        shifted = np.fft.ifft(np.fft.fft(s_pad) * np.exp(-2j * np.pi * f_grid * tau0))
        amp = math.sqrt(100.0 / np.vdot(s_pad, s_pad).real) * np.exp(2j * np.pi * rng.random(200))
        x = amp[:, None] * shifted[None, :] + (rng.standard_normal((200, nfft)) + 1j * rng.standard_normal((200, nfft))) / math.sqrt(2)
        agree("time_delay_mle (200 chirp echoes at 20 dB, seed 701)", course.time_delay_mle(x, s_pad, fs),
              ref_time_delay_mle(x, s_pad, fs))
        rng = np.random.default_rng(702)
        tone = np.exp(2j * np.pi * f_d * np.arange(n_p) * t_p)
        x = np.exp(2j * np.pi * rng.random(500))[:, None] * tone + (rng.standard_normal((500, n_p))
                                                                    + 1j * rng.standard_normal((500, n_p))) / math.sqrt(2)
        agree("tone_frequency_mle (500 records at 0 dB/pulse, seed 702)", course.tone_frequency_mle(x, t_p),
              ref_tone_frequency_mle(x, t_p))
        ref_f = ref_ToneFrequencyMLE(t_p, 1.0)
        agree("ToneFrequencyMLE.fit (first record), fisher", (est_f.fit(x[:1]), est_f.fisher(f_d, n_p)),
              (ref_f.fit(x[:1]), ref_f.fisher(f_d, n_p)))
        agree("phase_fisher (N = 10, 100; product, ghz)",
              [course.phase_fisher(nn, st) for nn in (10, 100) for st in ("product", "ghz")],
              [ref_phase_fisher(nn, st) for nn in (10, 100) for st in ("product", "ghz")])

def chapter_8():
        # Chapter 8 — Hypothesis testing and detection.
        # Reference implementations (ref_*) of the statkit names the chapter uses.
        from scipy import integrate, optimize, stats

        def ref_marcum_q(a, b):
            """First-order Marcum Q function Q₁(a, b) = P(noncentral χ²₂(a²) > b²)."""
            return stats.ncx2.sf(np.square(b), 2, np.square(a))

        def ref_required_snr_db(p_d, p_fa):
            """Single-pulse SNR (dB) of a steady target for p_d at p_fa, square-law detector, noise power 1."""
            t = -math.log(p_fa)
            return 10 * math.log10(optimize.brentq(lambda s: ref_marcum_q(math.sqrt(2 * s), math.sqrt(2 * t)) - p_d,
                                                   1e-3, 1e4, xtol=1e-14, rtol=1e-14))

        def ref_albersheim_snr_db(p_d, p_fa, n=1):
            a, b = math.log(0.62 / p_fa), math.log(p_d / (1 - p_d))
            return -5 * math.log10(n) + (6.2 + 4.54 / math.sqrt(n + 0.44)) * math.log10(a + 0.12 * a * b + 1.7 * b)

        class ref_SquareLawDetector(course.Test):
            """Neyman–Pearson test for a target of unknown phase in complex noise of power `noise`."""

            def __init__(self, noise=1.0):
                self.noise = noise

            def statistic(self, data):
                return np.abs(data) ** 2

            def threshold(self, p_fa):
                return -self.noise * math.log(p_fa)

        def ref_ca_cfar_alpha(n_ref, p_fa):
            return n_ref * (p_fa ** (-1.0 / n_ref) - 1.0)

        class ref_CACFAR(course.Test):
            """Cell-averaging CFAR = the GLRT for an exponential cell under test with unknown noise power."""

            def __init__(self, n_ref):
                self.n_ref = n_ref

            def statistic(self, data):
                cut, ref = data                      # cut: (...,), ref: (..., n_ref)
                return np.asarray(cut) / np.mean(ref, axis=-1)

            def threshold(self, p_fa):
                return ref_ca_cfar_alpha(self.n_ref, p_fa)

        class ref_CHSHTest(course.Test):
            """Bell test robust to memory: X = 4 c·AB per trial (settings drawn uniformly), Hoeffding threshold."""
            SIGNS = np.array([1.0, -1.0, 1.0, 1.0])  # (a,b), (a,b'), (a',b), (a',b')

            def __init__(self, n_trials):
                self.n = n_trials

            def statistic(self, data):
                pair, product = data
                return float(np.mean(4 * self.SIGNS[pair] * product))

            def threshold(self, p_fa):
                return 2.0 + math.sqrt(32 * math.log(1 / p_fa) / self.n)

            def p_value(self, data):
                t = self.statistic(data) - 2.0
                return 1.0 if t <= 0 else math.exp(-self.n * t * t / 32)

        def ref_look_elsewhere(p_local, m):
            """Global p-value of the most significant of m independent tests."""
            return -math.expm1(m * math.log1p(-p_local))

        # --- (a) the Neyman–Pearson threshold and the steady target
        print("--- 8.1 square-law detection in unit-power complex noise, P_fa = 1e-6")
        det = course.SquareLawDetector()
        t_6 = det.threshold(1e-6)
        print(f"  threshold T = ln(1e6) = {t_6:.4f} (noise power 1)")
        check_close("P_fa = exp(−T)", math.exp(-t_6), 1e-6, 1e-20)
        rice = lambda r, a: r * 2 * np.exp(-(r * r + a * a)) * np.i0(2 * r * a)  # envelope pdf, σ² = 1/2 per quadrature
        a_test, b_test = 3.0, 4.0
        q_quad = integrate.quad(rice, b_test / math.sqrt(2), 20, args=(a_test / math.sqrt(2),), epsabs=1e-13)[0]
        check_close("Marcum Q₁(3, 4) = ∫ Rice pdf above the threshold", float(course.marcum_q(a_test, b_test)), q_quad, 1e-10)
        snr_req = course.required_snr_db(0.9, 1e-6)
        s_lin = 10 ** (snr_req / 10)
        alb = course.albersheim_snr_db(0.9, 1e-6)
        print(f"  P_d = 0.9 needs SNR = {snr_req:.3f} dB (Marcum); Albersheim {alb:.3f} dB")
        check_close("P_d = Q₁(√(2 SNR), √(2T)) = 0.9 at that SNR",
                    float(course.marcum_q(math.sqrt(2 * s_lin), math.sqrt(2 * t_6))), 0.9, 1e-10)
        check_close("required SNR = radar course's required_snr_db(0.9, 1e-6) = 13.183 dB", snr_req, 13.183, 1e-3)
        check("Albersheim within its stated 0.2 dB", abs(alb - snr_req) < 0.2)

        rng = np.random.default_rng(801)
        m = 20000
        noise = (rng.standard_normal(m) + 1j * rng.standard_normal(m)) / math.sqrt(2)
        phase = np.exp(2j * np.pi * rng.random(m))
        pd0_mc = float(np.mean(det.statistic(math.sqrt(s_lin) * phase + noise) > t_6))
        sw1_amp = (rng.standard_normal(m) + 1j * rng.standard_normal(m)) * math.sqrt(s_lin / 2)  # E|a|² = SNR
        noise = (rng.standard_normal(m) + 1j * rng.standard_normal(m)) / math.sqrt(2)
        pd1_mc = float(np.mean(det.statistic(sw1_amp + noise) > t_6))
        pd1 = 1e-6 ** (1 / (1 + s_lin))
        se0, se1 = math.sqrt(0.09 / m), math.sqrt(pd1 * (1 - pd1) / m)
        print(f"  Monte Carlo, {m} trials at {snr_req:.2f} dB (seed 801): steady P_d = {pd0_mc:.4f}; "
              f"Swerling 1 P_d = {pd1_mc:.4f} (closed form P_fa^(1/(1+SNR)) = {pd1:.4f})")
        check_close("steady target: Monte Carlo P_d = 0.9 (3 s.e.)", pd0_mc, 0.9, 3 * se0, 4)
        check_close("Swerling 1: Monte Carlo P_d = P_fa^(1/(1+SNR)) (3 s.e.)", pd1_mc, pd1, 3 * se1, 4)
        s1_req = math.log(1e-6) / math.log(0.9) - 1
        pd_avg = integrate.quad(lambda s: course.marcum_q(math.sqrt(2 * s), math.sqrt(2 * t_6)) * math.exp(-s / s1_req) / s1_req,
                                0, 60 * s1_req, epsabs=1e-12, limit=200)[0]
        print(f"  Swerling 1 needs {10 * math.log10(s1_req):.2f} dB for P_d = 0.9: fluctuation loss "
              f"{10 * math.log10(s1_req) - snr_req:.2f} dB")
        check_close("Swerling 1 at that SNR: Marcum P_d averaged over the exponential SNR = 0.9", pd_avg, 0.9, 1e-8)

        # --- (b) ROC area: a misleading figure of merit for radar
        print(f"--- 8.2 area under the ROC curve at SNR = {snr_req:.2f} dB")
        auc0 = 1 - 0.5 * math.exp(-s_lin / 2)
        auc1 = (1 + s_lin) / (2 + s_lin)
        auc0_int = integrate.quad(lambda t: course.marcum_q(math.sqrt(2 * s_lin), math.sqrt(2 * t)) * math.exp(-t),
                                  0, 80, epsabs=1e-13, limit=200)[0]
        rng = np.random.default_rng(802)
        m = 200000
        x0 = rng.exponential(1.0, m)
        z1 = math.sqrt(s_lin) + (rng.standard_normal(m) + 1j * rng.standard_normal(m)) / math.sqrt(2)
        x1 = rng.exponential(1 + s_lin, m)
        mw1 = float(np.mean(x1 > x0))
        mw0 = float(np.mean(np.abs(z1) ** 2 > x0))
        print(f"  steady:     AUC = 1 - exp(-SNR/2)/2 = {auc0:.6f}   P_d at 1e-6 = 0.9000")
        print(f"  Swerling 1: AUC = (1+SNR)/(2+SNR)   = {auc1:.4f}     P_d at 1e-6 = {pd1:.4f}")
        print(f"  Mann-Whitney P(X1 > X0), {m} pairs (seed 802): steady {mw0:.5f}, Swerling 1 {mw1:.4f}")
        check_close("steady AUC: ∫ P_d dP_fa (quadrature) = closed form", auc0_int, auc0, 1e-9)
        check_close("Swerling 1 AUC: Mann–Whitney (3 s.e.)", mw1, auc1, 3 * math.sqrt(auc1 * (1 - auc1) / m), 4)
        check_close("steady AUC: Mann–Whitney (3 s.e.)", mw0, auc0, 3 * math.sqrt(auc0 * (1 - auc0) / m) + 1e-6, 6)

        # --- (c) what a detection means: the base rate
        prior = 1e-6
        post = 0.9 * prior / (0.9 * prior + 1e-6 * (1 - prior))
        print(f"--- 8.3 P(target | alarm) with P_d = 0.9, P_fa = 1e-6 and a prior of {prior:g} per cell: {post:.4f}")
        check_close("Bayes: 0.9/(0.9 + (1 − π)) with π = P_fa", post, 0.9 / (0.9 + 1 - prior), 1e-12)

        # --- (d) unknown noise power: the GLRT is CA-CFAR
        print("--- 8.4 CA-CFAR, N = 16 reference cells (the GLRT for unknown noise power)")
        cfar = course.CACFAR(16)
        alpha6 = cfar.threshold(1e-6)
        print(f"  alpha(1e-6) = 16 (P_fa^(-1/16) - 1) = {alpha6:.4f}  (known noise: ln 1e6 = {t_6:.4f})")
        check_close("(1 + α/N)^(−N) = 1e-6", (1 + alpha6 / 16) ** -16, 1e-6, 1e-18)
        rng = np.random.default_rng(803)
        m = 200000
        sigma2 = 10 ** (rng.uniform(-2, 2, m))               # the noise power varies by 40 dB from cell to cell
        cut = sigma2 * rng.exponential(1.0, m)
        refs = sigma2[:, None] * rng.exponential(1.0, (m, 16))
        pfa3 = float(np.mean(cfar.statistic((cut, refs)) > cfar.threshold(1e-3)))
        z = rng.gamma(16, 1.0, 100000)
        pfa6 = np.exp(-alpha6 * z / 16)
        print(f"  direct Monte Carlo, {m} cells with noise power spread over 40 dB (seed 803): P_fa = {pfa3:.5f} (design 1e-3)")
        print(f"  conditional Monte Carlo E[exp(-alpha Z/N)], 1e5 gamma draws: P_fa = {pfa6.mean():.3e} (design 1e-6)")
        check_close("CA-CFAR P_fa = 1e-3 whatever the noise power (3 s.e.)", pfa3, 1e-3, 3 * math.sqrt(1e-3 / m), 5)
        check_close("conditional MC P_fa = 1e-6 (3 s.e.)", float(pfa6.mean()), 1e-6,
                    3 * float(pfa6.std()) / math.sqrt(len(pfa6)), 4)
        s_cfar = (1e-6 ** (-1 / 16) - 1) / (0.9 ** (-1 / 16) - 1) - 1
        print(f"  Swerling 1, P_d = 0.9: CA-CFAR needs {10 * math.log10(s_cfar):.2f} dB, known noise "
              f"{10 * math.log10(s1_req):.2f} dB: CFAR loss {10 * math.log10(s_cfar / s1_req):.2f} dB")
        check_close("CA-CFAR P_d = (1 + α/(N(1+S)))^(−N) = 0.9 at that SNR",
                    (1 + alpha6 / (16 * (1 + s_cfar))) ** -16, 0.9, 1e-12)

        # --- (e) the significance of a CHSH violation
        print("--- 8.5 CHSH test: singlet with visibility V = 0.9, 1000 trials, settings drawn at random (seed 804)")
        vis, n_t = 0.9, 1000
        e_true = vis / math.sqrt(2)                          # each signed correlation c_ij E_ij
        s_true = 4 * e_true

        def chsh_run(rng, n):
            pair = rng.integers(0, 4, n)
            prod = np.where(rng.random(n) < (1 + course.CHSHTest.SIGNS[pair] * e_true) / 2, 1.0, -1.0)
            return pair, prod

        def s_naive(pair, prod):
            e = np.array([prod[pair == k].mean() for k in range(4)])
            nk = np.array([(pair == k).sum() for k in range(4)])
            return float(ref_CHSHTest.SIGNS @ e), float(math.sqrt(np.sum((1 - e * e) / nk)))

        rng = np.random.default_rng(804)
        data = chsh_run(rng, n_t)
        s_hat, se_hat = course.chsh_estimate(data)
        z_naive = (s_hat - 2) / se_hat
        test = course.CHSHTest(n_t)
        print(f"  S_hat = {s_hat:.3f} +- {se_hat:.3f} (2 sqrt2 V = {s_true:.3f}); naive z = {z_naive:.2f}, "
              f"Gaussian p = {stats.norm.sf(z_naive):.1e}")
        print(f"  memory-robust statistic X_bar = {test.statistic(data):.3f}; Hoeffding p <= {test.p_value(data):.1e}; "
              f"threshold at p = 1e-3: {test.threshold(1e-3):.3f}, at 5 sigma (2.87e-7): {test.threshold(2.87e-7):.3f}")
        reps = np.array([course.chsh_estimate(chsh_run(rng, n_t))[0] for _ in range(2000)])
        se_formula = math.sqrt(16 * (1 - e_true**2) / n_t)
        print(f"  2000 repeated experiments: mean S_hat = {reps.mean():.3f}, sd = {reps.std():.4f} "
              f"(sqrt(16 (1 - V^2/2)/n) = {se_formula:.4f})")
        check_close("mean Ŝ = 2√2 V (3 s.e.)", float(reps.mean()), s_true, 3 * se_formula / math.sqrt(2000), 4)
        check_close("sd of Ŝ = √(16(1 − V²/2)/n) (3 s.e. of an sd, plus 1% for random n_ij)", float(reps.std()),
                    se_formula, 3 * se_formula / math.sqrt(4000) + 0.01 * se_formula, 4)
        check("same data: the Hoeffding p-value is over 1000 times the Gaussian one",
              test.p_value(data) > 1000 * stats.norm.sf(z_naive))
        check("decide(p_fa = 1e-3) rejects local realism; decide(p_fa = 2.87e-7) does not",
              test.decide(data, 1e-3) and not test.decide(data, 2.87e-7))
        k_max = math.floor(n_t * (1 - test.threshold(1e-3) / 4) / 2)
        p_local = stats.binom.cdf(k_max, n_t, 0.25)
        print(f"  local strategy A = B = +1 (S = 2): exact P(X_bar > {test.threshold(1e-3):.3f}) = {p_local:.1e} <= 1e-3")
        check("Hoeffding threshold is valid for a local model at the bound (exact binomial)", p_local <= 1e-3)

        # --- (f) the look-elsewhere effect
        print("--- 8.6 look-elsewhere: a 32 Doppler x 1000 range-cell map (32000 tests)")
        m_cells = 32000
        p_any = course.look_elsewhere(1e-6, m_cells)
        p5 = stats.norm.sf(5)
        g5 = course.look_elsewhere(p5, m_cells)
        print(f"  P(at least one false alarm per dwell) at P_fa = 1e-6: {p_any:.4f}")
        print(f"  a local 5-sigma excess (p = {p5:.3e}) has global p = {g5:.4f} = {stats.norm.isf(g5):.2f} sigma")
        check_close("1 − (1 − p)^m vs Poisson 1 − e^(−mp) (to O(p))", p_any, -math.expm1(-m_cells * 1e-6), 1e-6)
        check("Bonferroni m·p bounds the global p from above", g5 <= m_cells * p5 and p_any <= m_cells * 1e-6)

        exercise_answers()
        d = stats.norm.isf(1e-6) + stats.norm.isf(0.1)
        snr_coh = 10 * math.log10(d * d / 2)
        print(f"  2. known phase: d = Q^-1(1e-6) + Q^-1(0.1) = {d:.4f}, SNR = d^2/2 = {snr_coh:.2f} dB; "
              f"unknown phase costs {snr_req - snr_coh:.2f} dB")
        check_close("2. P_d of the coherent test at that SNR", stats.norm.sf(stats.norm.isf(1e-6) - math.sqrt(2 * 10 ** (snr_coh / 10))),
                    0.9, 1e-12)
        n_need = math.ceil(32 * math.log(1 / 2.87e-7) / (s_true - 2) ** 2)
        print(f"  3. trials for a Hoeffding p <= 2.87e-7 at S = {s_true:.3f}: n >= {n_need}")
        check("3. exp(−n t²/32) crosses 2.87e-7 between n − 1 and n",
              math.exp(-n_need * (s_true - 2) ** 2 / 32) <= 2.87e-7 < math.exp(-(n_need - 1) * (s_true - 2) ** 2 / 32))
        n_naive = math.ceil((5 * math.sqrt(16 * (1 - e_true**2)) / (s_true - 2)) ** 2)
        print(f"     the naive z = (S - 2)/sqrt(16 (1 - V^2/2)/n) reaches 5 at n = {n_naive}")
        check("3. naive z crosses 5 between n − 1 and n",
              (s_true - 2) / math.sqrt(16 * (1 - e_true**2) / (n_naive - 1)) < 5 <= (s_true - 2) / math.sqrt(16 * (1 - e_true**2) / n_naive))
        post4 = 0.9e-5 / (0.9e-5 + 1e-6 * (1 - 1e-5))
        print(f"  4. prior 1e-5 per cell: P(target | alarm) = {post4:.4f}")
        check_close("4. Bayes", post4, 0.9 / (0.9 + 0.1 * (1 - 1e-5)), 1e-12)
        p_cell = -math.expm1(math.log1p(-0.01) / m_cells)
        print(f"  5. P(any false alarm per dwell) = 0.01 over 32000 cells: P_fa = {p_cell:.3e}, threshold "
              f"{-math.log(p_cell):.2f} (+{10 * math.log10(-math.log(p_cell) / t_6):.2f} dB over ln 1e6)")
        check_close("5. look-elsewhere inverted", course.look_elsewhere(p_cell, m_cells), 0.01, 1e-12)

        course_vs_reference()
        ab = np.linspace(0.0, 8.0, 33)
        agree("marcum_q on a grid of (a, b)", course.marcum_q(ab[:, None], ab[None, :]), ref_marcum_q(ab[:, None], ab[None, :]))
        # two root finders for the same SNR: statkit's (in dB, through Swerling 0) and this chapter's (linear SNR)
        agree("required_snr_db(0.9, 1e-6) and (0.5, 1e-6)", (snr_req, course.required_snr_db(0.5, 1e-6)),
              (ref_required_snr_db(0.9, 1e-6), ref_required_snr_db(0.5, 1e-6)), rtol=1e-12)
        cases = [(pd_, pf_, nn) for pd_ in (0.5, 0.9) for pf_ in (1e-3, 1e-6) for nn in (1, 10)]
        agree("albersheim_snr_db (P_d 0.5, 0.9; P_fa 1e-3, 1e-6; 1 and 10 pulses)",
              [course.albersheim_snr_db(*cs) for cs in cases], [ref_albersheim_snr_db(*cs) for cs in cases])
        zt = np.random.default_rng(801).standard_normal(64) * 3 + 1j * np.random.default_rng(805).standard_normal(64) * 3
        rdet = ref_SquareLawDetector()
        agree("SquareLawDetector: statistic, threshold(1e-6), decide", (det.statistic(zt), det.threshold(1e-6),
              [det.decide(v, 1e-6) for v in zt]), (rdet.statistic(zt), rdet.threshold(1e-6), [rdet.decide(v, 1e-6) for v in zt]))
        agree("ca_cfar_alpha (N = 8, 16, 32; 1e-3, 1e-6)",
              [course.ca_cfar_alpha(nn, pf_) for nn in (8, 16, 32) for pf_ in (1e-3, 1e-6)],
              [ref_ca_cfar_alpha(nn, pf_) for nn in (8, 16, 32) for pf_ in (1e-3, 1e-6)])
        rcf = ref_CACFAR(16)
        agree("CACFAR: statistic on the seed-803 cells, threshold(1e-3), threshold(1e-6)",
              (cfar.statistic((cut, refs)), cfar.threshold(1e-3), cfar.threshold(1e-6)),
              (rcf.statistic((cut, refs)), rcf.threshold(1e-3), rcf.threshold(1e-6)))
        rch = ref_CHSHTest(n_t)
        agree("CHSHTest (seed 804 run): statistic, p_value, thresholds, decide",
              (test.statistic(data), test.p_value(data), test.threshold(1e-3), test.threshold(2.87e-7),
               test.decide(data, 1e-3), test.decide(data, 2.87e-7)),
              (rch.statistic(data), rch.p_value(data), rch.threshold(1e-3), rch.threshold(2.87e-7),
               rch.decide(data, 1e-3), rch.decide(data, 2.87e-7)))
        runs = [chsh_run(np.random.default_rng(seed), n_t) for seed in range(806, 826)]
        agree("chsh_estimate = the naive analysis (seed 804 run and 20 more)",
              [course.chsh_estimate(dd) for dd in [data] + runs], [s_naive(*dd) for dd in [data] + runs])
        agree("look_elsewhere (1e-6, 5 sigma, the inverted P_fa)",
              [course.look_elsewhere(pp, m_cells) for pp in (1e-6, p5, p_cell)],
              [ref_look_elsewhere(pp, m_cells) for pp in (1e-6, p5, p_cell)])


def chapter_9():
        # Chapter 9 — Confidence intervals and resampling.
        # Reference implementations (ref_*) of the statkit names the chapter uses. The binomial
        # interval classes take data = (k, n) and work elementwise on arrays of k.
        from scipy import stats

        def z_of(level):
            return stats.norm.isf((1 - level) / 2)

        class ref_WaldInterval(course.IntervalMethod):
            def interval(self, data, level=0.95):
                k, n = data
                p = np.asarray(k) / n
                h = z_of(level) * np.sqrt(p * (1 - p) / n)
                return p - h, p + h

        class ref_WilsonInterval(course.IntervalMethod):
            def interval(self, data, level=0.95):
                k, n = data
                p, z = np.asarray(k) / n, z_of(level)
                centre = (p + z * z / (2 * n)) / (1 + z * z / n)
                h = z / (1 + z * z / n) * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
                return centre - h, centre + h

        class ref_ClopperPearsonInterval(course.IntervalMethod):
            def interval(self, data, level=0.95):
                k, n = data
                k, a = np.asarray(k), (1 - level) / 2
                with np.errstate(invalid="ignore"):
                    lo = np.where(k == 0, 0.0, stats.beta.ppf(a, k, n - k + 1))
                    hi = np.where(k == n, 1.0, stats.beta.ppf(1 - a, k + 1, n - k))
                return lo, hi

        def ref_binomial_coverage(method, n, p, level=0.95):
            """Exact coverage: the binomial probability of the k whose interval contains p (p may be an array)."""
            k = np.arange(n + 1)
            lo, hi = method.interval((k, n), level)
            p = np.atleast_1d(p)[:, None]
            pmf = stats.binom.pmf(k[None, :], n, p)
            return np.sum(pmf * ((lo <= p) & (p <= hi)), axis=1)

        class ref_ExponentialMeanInterval(course.IntervalMethod):
            """Exact pivot for exponential data (noise power): 2 n x̄ / μ ~ χ²(2n)."""

            def interval(self, data, level=0.95):
                x = np.asarray(data)
                n, a = x.shape[-1], (1 - level) / 2
                s = 2 * np.sum(x, axis=-1)
                return s / stats.chi2.isf(a, 2 * n), s / stats.chi2.ppf(a, 2 * n)

        class ref_OnOffProfileInterval(course.IntervalMethod):
            """Profile-likelihood interval for a signal rate s ≥ 0: n_on ~ Poisson(s + b), n_off ~ Poisson(τ b)."""

            def __init__(self, tau):
                self.tau = tau

            def b_hat(self, s, n_on, n_off):        # root of n_on/(s + b) + n_off/b = 1 + τ
                t1 = 1 + self.tau
                bq = t1 * s - n_on - n_off
                return (-bq + np.sqrt(bq * bq + 4 * t1 * n_off * s)) / (2 * t1)

            def profile(self, s, n_on, n_off):
                b = self.b_hat(s, n_on, n_off)
                mu, mo = s + b, self.tau * b
                with np.errstate(divide="ignore", invalid="ignore"):
                    return (np.where(n_on > 0, n_on * np.log(np.maximum(mu, 1e-300)), 0.0) - mu
                            + np.where(n_off > 0, n_off * np.log(np.maximum(mo, 1e-300)), 0.0) - mo)

            def interval(self, data, level=0.95):
                # One count pair at a time, by Brent's method on a bracket doubled until
                # it holds the end: independent of statkit's vectorized bisection.
                from scipy import optimize
                cut = stats.chi2.ppf(level, 1) / 2

                def ends(n_on, n_off):
                    s_hat = max(n_on - n_off / self.tau, 0.0)
                    top = float(self.profile(s_hat, n_on, n_off))
                    f = lambda s: cut - (top - float(self.profile(s, n_on, n_off)))
                    lo = 0.0 if f(0.0) >= 0 else optimize.brentq(f, 0.0, s_hat, xtol=1e-13, rtol=1e-14)
                    hi = s_hat + 1.0
                    while f(hi) > 0:
                        hi = s_hat + 2.0 * (hi - s_hat)
                    return lo, optimize.brentq(f, s_hat, hi, xtol=1e-13, rtol=1e-14)

                n_on, n_off = np.broadcast_arrays(*(np.asarray(v, dtype=float) for v in data))
                out = np.array([ends(a, b) for a, b in zip(n_on.ravel(), n_off.ravel())]).reshape(n_on.shape + (2,))
                return out[..., 0], out[..., 1]

        class ref_BootstrapInterval(course.IntervalMethod):
            """Percentile bootstrap of the mean (or of `stat`), vectorized over leading axes."""

            def __init__(self, rng, n_boot=1000, stat=np.mean):
                self.rng, self.n_boot, self.stat = rng, n_boot, stat

            def interval(self, data, level=0.95):
                x = np.asarray(data)
                idx = self.rng.integers(0, x.shape[-1], x.shape[:-1] + (self.n_boot, x.shape[-1]))
                reps = self.stat(np.take_along_axis(x[..., None, :], idx, axis=-1), axis=-1)
                a = (1 - level) / 2
                return np.quantile(reps, a, axis=-1), np.quantile(reps, 1 - a, axis=-1)

        wald, wilson, cp = course.WaldInterval(), course.WilsonInterval(), course.ClopperPearsonInterval()

        # --- (a) a pivot: the noise power from N = 16 CFAR reference cells
        print("--- 9.1 exact pivot: noise power from 16 exponential reference cells, 2 n xbar / mu ~ chi2(32)")
        f_lo, f_hi = 32 / stats.chi2.isf(0.025, 32), 32 / stats.chi2.ppf(0.025, 32)
        print(f"  95% interval = xbar x [{f_lo:.4f}, {f_hi:.4f}] = xbar {10 * math.log10(f_lo):+.2f} dB to "
              f"{10 * math.log10(f_hi):+.2f} dB")
        check_close("lower factor: P(χ²₃₂ > 32/f_lo) = 0.025", stats.chi2.sf(32 / f_lo, 32), 0.025, 1e-12)
        check_close("upper factor via the gamma law of x̄: P(x̄ < 1/f_hi) = 0.025", stats.gamma.cdf(1 / f_hi, 16, scale=1 / 16),
                    0.025, 1e-12)

        rng = np.random.default_rng(901)
        m_sets = 1000
        x = rng.exponential(1.0, (m_sets, 16))
        lo, hi = course.ExponentialMeanInterval().interval(x)
        cov_pivot = float(np.mean((lo <= 1) & (1 <= hi)))
        xbar = x.mean(axis=1)
        wl = z_of(0.95) * xbar / 4
        cov_wald = float(np.mean((xbar - wl <= 1) & (1 <= xbar + wl)))
        blo, bhi = course.BootstrapInterval(rng, 1000).interval(x)
        cov_boot = float(np.mean((blo <= 1) & (1 <= bhi)))
        se_cov = math.sqrt(0.95 * 0.05 / m_sets)
        print(f"  coverage over {m_sets} data sets (seed 901; s.e. {se_cov:.4f}): pivot {cov_pivot:.3f}, "
              f"Wald xbar(1 +- 1.96/4) {cov_wald:.3f}, percentile bootstrap (1000 resamples) {cov_boot:.3f}")
        print(f"  bootstrap misses: mu below the interval {np.mean(1 < blo):.3f}, above it {np.mean(1 > bhi):.3f}")
        check_close("pivot coverage = 0.95 (3 s.e.)", cov_pivot, 0.95, 3 * se_cov, 3)
        check("percentile bootstrap undercovers: coverage < 0.95 − 3 s.e.", cov_boot < 0.95 - 3 * se_cov)
        check("bootstrap misses mostly on the high side (skewed data)", np.mean(1 > bhi) > 3 * np.mean(1 < blo))

        # --- (b) a proportion: Wald, Wilson and Clopper–Pearson, exact coverage
        print("--- 9.2 binomial intervals for the spin-up fraction along x, p_x = 0.9330127")
        p_x = (1 + math.sqrt(3) / 2) / 2
        rng = np.random.default_rng(902)
        k = int(rng.binomial(1000, p_x))
        for name, meth in (("Wald", wald), ("Wilson", wilson), ("Clopper-Pearson", cp)):
            lo, hi = meth.interval((k, 1000))
            print(f"  k = {k} of 1000 (seed 902), {name:16s} [{float(lo):.4f}, {float(hi):.4f}]")
        wl_lo, wl_hi = wilson.interval((k, 1000))
        z = z_of(0.95)
        check("Wilson ends solve |k/n − p| = z √(p(1−p)/n) (score-test inversion)",
              all(abs(abs(k / 1000 - p) - z * math.sqrt(p * (1 - p) / 1000)) < 1e-12 for p in (float(wl_lo), float(wl_hi))))
        cp_lo, cp_hi = cp.interval((k, 1000))
        check_close("Clopper–Pearson upper end: P(Bin(n, p_hi) ≤ k) = 0.025", stats.binom.cdf(k, 1000, float(cp_hi)), 0.025, 1e-10)
        check_close("Clopper–Pearson lower end: P(Bin(n, p_lo) ≥ k) = 0.025", stats.binom.sf(k - 1, 1000, float(cp_lo)), 0.025, 1e-10)
        print("  exact coverage at p_x:      n     Wald    Wilson   Clopper-Pearson")
        cov = {}
        for n in (20, 43, 44, 50, 1000):
            cov[n] = [float(course.binomial_coverage(mt, n, p_x)[0]) for mt in (wald, wilson, cp)]
            print(f"                          {n:5d}   {cov[n][0]:.4f}   {cov[n][1]:.4f}   {cov[n][2]:.4f}")
        l43, h43 = wald.interval((43, 44))
        pm43 = stats.binom.pmf(43, 44, p_x)
        print(f"  n = 44, k = 43 (probability {pm43:.3f}): Wald [{float(l43):.5f}, {float(h43):.5f}] just misses p_x = {p_x:.5f}")
        check("k = 43 of 44 is excluded by Wald and holds the lost coverage (> 0.14)", float(l43) > p_x and pm43 > 0.14)
        p_grid = np.linspace(0.001, 0.999, 999)
        mins = [float(course.binomial_coverage(mt, 50, p_grid).min()) for mt in (wald, wilson, cp)]
        print(f"  n = 50, minimum coverage over p in [0.001, 0.999]: Wald {mins[0]:.4f}, Wilson {mins[1]:.4f}, "
              f"Clopper-Pearson {mins[2]:.4f}")
        k20 = np.arange(21)
        lo20, hi20 = wald.interval((k20, 20))
        pm20 = stats.binom.pmf(k20, 20, p_x)
        check_close("coverage by a second method (loop over k), Wald n = 20",
                    sum(pm20[i] for i in range(21) if lo20[i] <= p_x <= hi20[i]), cov[20][0], 1e-14)
        check("Wald: one more shot (43 → 44) drops its coverage by more than 10 points", cov[43][0] - cov[44][0] > 0.10)
        check("Clopper–Pearson never below 0.95 (n = 50, 999 values of p)", mins[2] >= 0.95)
        check("n = 1000: all three within 1 point of 0.95", all(abs(c - 0.95) < 0.01 for c in cov[1000]))

        # --- (c) zero events: verifying a false-alarm probability
        n_cells = 10**6
        w0 = wald.interval((0, n_cells))
        s0 = wilson.interval((0, n_cells))
        c0 = cp.interval((0, n_cells))
        print(f"--- 9.3 no false alarm in {n_cells} noise cells: Wald [{float(w0[0]):.0f}, {float(w0[1]):.0f}], "
              f"Wilson upper {float(s0[1]):.3e}, Clopper-Pearson upper {float(c0[1]):.3e}")
        check_close("Clopper–Pearson upper for k = 0 is 1 − 0.025^(1/n)", float(c0[1]), -math.expm1(math.log(0.025) / n_cells), 1e-16)
        check_close("... ≈ ln(40)/n (to O(1/n))", float(c0[1]) * n_cells, math.log(40), 2e-5, 6)

        # --- (d) a nuisance parameter: photon counts over a dark-count background
        print("--- 9.4 signal photons s over dark counts b: n_on ~ Poisson(s + b), n_off ~ Poisson(5 b); s = 4, b = 1")
        prof = course.OnOffProfileInterval(5.0)
        rng = np.random.default_rng(903)
        n_on, n_off = int(rng.poisson(5.0)), int(rng.poisson(5.0))
        lo, hi = prof.interval((n_on, n_off))
        s_hat = n_on - n_off / 5
        w_h = z * math.sqrt(n_on + n_off / 25)
        print(f"  data (seed 903): n_on = {n_on}, n_off = {n_off}; s_hat = {s_hat:.1f}; profile [{float(lo):.3f}, "
              f"{float(hi):.3f}]; Wald [{s_hat - w_h:.3f}, {s_hat + w_h:.3f}]")
        check_close("profile end: 2(ℓ_p(ŝ) − ℓ_p(s_hi)) = χ²₁(0.95)",
                    float(2 * (prof.profile(np.array(s_hat), n_on, n_off) - prof.profile(hi, n_on, n_off))),
                    stats.chi2.ppf(0.95, 1), 1e-9)
        b_test = float(prof.b_hat(np.array(2.5), n_on, n_off))
        check_close("b̂(s) solves ∂ℓ/∂b = 0", n_on / (2.5 + b_test) + n_off / b_test, 6.0, 1e-12)
        grid = np.arange(80.0)
        g_on, g_off = (a.ravel() for a in np.meshgrid(grid, grid, indexing="ij"))
        p_lo, p_hi = prof.interval((g_on, g_off))
        sh = g_on - g_off / 5
        wh = z * np.sqrt(g_on + g_off / 25)
        print("  exact coverage (sum over n_on, n_off < 80):   s     profile   Wald")
        cov_on = {}
        for s_true in (1.0, 4.0, 10.0):
            pmf = stats.poisson.pmf(g_on, s_true + 1.0) * stats.poisson.pmf(g_off, 5.0)
            cov_on[s_true] = (float(np.sum(pmf * ((p_lo <= s_true) & (s_true <= p_hi)))),
                              float(np.sum(pmf * ((sh - wh <= s_true) & (s_true <= sh + wh)))))
            print(f"                                             {s_true:4.1f}    {cov_on[s_true][0]:.4f}    "
                  f"{cov_on[s_true][1]:.4f}")
        check("grid holds all but 1e-12 of the probability",
              1 - np.sum(stats.poisson.pmf(g_on, 11.0) * stats.poisson.pmf(g_off, 5.0)) < 1e-12)
        check("profile within 1.5 points of 0.95 for s = 4 and 10", all(abs(cov_on[s][0] - 0.95) < 0.015 for s in (4.0, 10.0)))
        check("Wald undercovers by more than 2 points at s = 1 and 4", all(cov_on[s][1] < 0.93 for s in (1.0, 4.0)))

        # --- (e) when the bootstrap fails: the sample maximum
        print("--- 9.5 bootstrap of the maximum of 50 Uniform(0, theta) draws (seed 904)")
        rng = np.random.default_rng(904)
        u = rng.uniform(0, 1, 50)
        bmax = u[rng.integers(0, 50, (20000, 50))].max(axis=1)
        p_atom = 1 - (1 - 1 / 50) ** 50
        frac = float(np.mean(bmax == u.max()))
        print(f"  P(bootstrap max = sample max): {frac:.4f} over 20000 resamples; 1 - (1 - 1/n)^n = {p_atom:.4f}")
        check_close("bootstrap atom at the sample maximum (3 s.e.)", frac, p_atom, 3 * math.sqrt(p_atom * (1 - p_atom) / 20000), 4)
        uu = rng.uniform(0, 1, (2000, 50))
        mx = uu.max(axis=1)
        b_lo, b_hi = course.BootstrapInterval(rng, 500, np.max).interval(uu)
        piv = ((mx <= 1) & (1 <= mx / 0.025 ** (1 / 50)) & (mx / 0.975 ** (1 / 50) <= 1))
        cov_piv = float(np.mean(piv))
        print(f"  coverage of theta = 1 over 2000 data sets: percentile bootstrap {np.mean((b_lo <= 1) & (1 <= b_hi)):.3f}; "
              f"pivot [M/0.975^(1/n), M/0.025^(1/n)] {cov_piv:.3f}")
        check("percentile bootstrap interval never contains θ (both ends ≤ the sample max < θ)",
              not np.any((b_lo <= 1) & (1 <= b_hi)))
        check_close("pivot coverage = 0.95 (3 s.e.)", cov_piv, 0.95, 3 * math.sqrt(0.95 * 0.05 / 2000), 3)

        exercise_answers()
        n3 = math.ceil(math.log(0.05) / math.log1p(-1e-6))
        print(f"  1. alarm-free cells to show P_fa < 1e-6 at 95% (one-sided): {n3} (rule of three: 3/1e-6)")
        check("1. (1 − 1e-6)^n ≤ 0.05 first at that n", (1 - 1e-6) ** n3 <= 0.05 < (1 - 1e-6) ** (n3 - 1))
        n_db = next(n for n in range(16, 2000) if 2 * n / stats.chi2.ppf(0.025, 2 * n) <= 10 ** 0.1)
        print(f"  3. reference cells for an upper 95% factor within +1 dB: N = {n_db}; lower factor then "
              f"{10 * math.log10(2 * n_db / stats.chi2.isf(0.025, 2 * n_db)):+.2f} dB")
        check("3. N − 1 cells are not enough", 2 * (n_db - 1) / stats.chi2.ppf(0.025, 2 * (n_db - 1)) > 10 ** 0.1)
        print(f"  4. P(bootstrap max = max) -> 1 - 1/e = {1 - math.exp(-1):.4f}; at n = 50 it is {p_atom:.4f}")
        check_close("4. limit of 1 − (1 − 1/n)^n at n = 10⁶", 1 - (1 - 1e-6) ** 10**6, 1 - math.exp(-1), 1e-6)
        cut_b = stats.chi2.ppf(0.90, 1)
        print(f"  5. boundary at s = 0: 2 delta l ~ (chi2_0 + chi2_1)/2, 95% cut chi2_1(0.90) = {cut_b:.3f} (not 3.841)")
        check_close("5. P(½χ²₀ + ½χ²₁ > c) = 0.05 at c = χ²₁(0.90)", 0.5 * stats.chi2.sf(cut_b, 1), 0.05, 1e-12)

        course_vs_reference()
        refs = (ref_WaldInterval(), ref_WilsonInterval(), ref_ClopperPearsonInterval())
        for meth, rmeth in zip((wald, wilson, cp), refs):
            name = type(meth).__name__
            agree(f"{name}: every k for n = 20, 43, 44, 50, 1000, and k = 0 of 1e6",
                  [meth.interval((np.arange(nn + 1), nn)) for nn in (20, 43, 44, 50, 1000)] + [meth.interval((0, n_cells))],
                  [rmeth.interval((np.arange(nn + 1), nn)) for nn in (20, 43, 44, 50, 1000)] + [rmeth.interval((0, n_cells))],
                  # statkit's Wilson ends are exactly 0 and 1 at k = 0 and k = n, where centre ∓ h rounds
                  atol=1e-14 if name == "WilsonInterval" else 0.0)
            agree(f"binomial_coverage({name}, 50, 999 values of p)", course.binomial_coverage(meth, 50, p_grid),
                  ref_binomial_coverage(rmeth, 50, p_grid))
        x = np.random.default_rng(901).exponential(1.0, (m_sets, 16))
        agree("ExponentialMeanInterval (the 1000 seed-901 data sets)", course.ExponentialMeanInterval().interval(x),
              ref_ExponentialMeanInterval().interval(x))
        agree("BootstrapInterval (mean, 1000 resamples, 200 data sets) with equal seeds",
              course.BootstrapInterval(np.random.default_rng(901), 1000).interval(x[:200]),
              ref_BootstrapInterval(np.random.default_rng(901), 1000).interval(x[:200]))
        agree("BootstrapInterval (max, 500 resamples, 200 uniform data sets) with equal seeds",
              course.BootstrapInterval(np.random.default_rng(904), 500, np.max).interval(uu[:200]),
              ref_BootstrapInterval(np.random.default_rng(904), 500, np.max).interval(uu[:200]))
        rprof = ref_OnOffProfileInterval(5.0)
        big = (np.array([1000.0, 3000.0]), np.array([0.0, 1000.0]))
        agree("OnOffProfileInterval: the seed-903 counts, the 80 x 80 grid, and (1000, 0), (3000, 1000)",
              (prof.interval((n_on, n_off)), (p_lo, p_hi), prof.interval(big)),
              (rprof.interval((n_on, n_off)), rprof.interval((g_on, g_off)), rprof.interval(big)), atol=1e-9)
        sg = np.linspace(0.0, 15.0, 31)
        agree("OnOffProfileInterval.b_hat, profile (s = 0 .. 15)", (prof.b_hat(sg, n_on, n_off), prof.profile(sg, n_on, n_off)),
              (rprof.b_hat(sg, n_on, n_off), rprof.profile(sg, n_on, n_off)))

# ---------------------------------------------------------------------------
# Chapter 10 reference code: chapter_10 uses statkit's versions and checks them against these
# ---------------------------------------------------------------------------

class Ref10Beta(course.Distribution):
    """Beta(a, b): the conjugate prior and posterior of a Bernoulli probability."""

    def __init__(self, a: float, b: float):
        self.a, self.b = float(a), float(b)

    def pdf(self, x):
        from scipy import stats
        return stats.beta.pdf(x, self.a, self.b)

    def cdf(self, x):
        from scipy import special
        return special.betainc(self.a, self.b, np.clip(x, 0.0, 1.0))

    def ppf(self, q):
        from scipy import special
        return special.betaincinv(self.a, self.b, q)

    def sample(self, rng, n):
        return rng.beta(self.a, self.b, n)

    def mean(self):
        return self.a / (self.a + self.b)

    def var(self):
        s = self.a + self.b
        return self.a * self.b / (s * s * (s + 1.0))


def ref10_beta_binomial_update(a: float, b: float, k: int, n: int) -> tuple[float, float]:
    """Beta(a, b) prior, k successes in n Bernoulli trials -> Beta(a + k, b + n - k)."""
    return a + k, b + n - k


def ref10_gamma_poisson_update(alpha: float, beta: float, counts) -> tuple[float, float]:
    """Gamma(shape alpha, rate beta) prior on a Poisson mean, counts -> Gamma(alpha + S, beta + n)."""
    counts = np.asarray(counts)
    return alpha + float(counts.sum()), beta + counts.size


class Ref10JeffreysInterval(course.IntervalMethod):
    """Equal-tailed credible interval of the Beta(k + 1/2, n - k + 1/2) posterior; data = (k, n)."""

    def interval(self, data, level=0.95):
        k, n = data
        post = Ref10Beta(*ref10_beta_binomial_update(0.5, 0.5, k, n))
        lo, hi = post.ppf([(1 - level) / 2, (1 + level) / 2])
        return float(lo), float(hi)


def ref10_rabi_probability(t, f, a=0.95, b=0.02):
    """P_up(t) = A sin^2(pi f t) + B, f = Omega/2pi (t in us, f in MHz)."""
    return a * np.sin(np.pi * f * np.asarray(t)) ** 2 + b


def ref10_metropolis_hastings(logpost, x0: float, step: float, n: int, rng) -> tuple[np.ndarray, float]:
    """Random-walk Metropolis with N(0, step^2) proposals; returns (chain, acceptance rate)."""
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


def ref10_integrated_autocorr_time(x) -> tuple[float, int]:
    """tau_int = 1/2 + sum_t rho(t), summed to the first window W >= 6 tau_int(W) (Madras-Sokal)."""
    x = np.asarray(x, float) - np.mean(x)
    n = x.size
    f = np.fft.rfft(x, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n]
    rho = acf / acf[0]
    tau = 0.5
    for w in range(1, n):
        tau += rho[w]
        if w >= 6 * tau:
            return float(tau), w
    return float(tau), n - 1


def ref10_effective_sample_size(x) -> float:
    """N / (2 tau_int)."""
    return len(x) / (2 * ref10_integrated_autocorr_time(x)[0])


def ref10_gelman_rubin(chains) -> float:
    """Potential scale reduction R-hat of m chains of equal length (Gelman & Rubin 1992)."""
    c = np.asarray(chains, float)
    m, n = c.shape
    w = c.var(axis=1, ddof=1).mean()
    b = n * c.mean(axis=1).var(ddof=1)
    return float(math.sqrt(((n - 1) / n * w + b / n) / w))


def chapter_10():
    from scipy import integrate, special, stats

    # --- (a) Beta-binomial: 1000 z-basis shots of the theta = pi/3 qubit (seed 1001)
    p_z, n = 0.75, 1000
    shots = np.random.default_rng(1001).random(n) < p_z
    k = int(shots.sum())
    a1, b1 = course.beta_binomial_update(0.5, 0.5, k, n)
    post = course.Beta(a1, b1)
    lo, hi = course.JeffreysInterval().interval((k, n), 0.95)
    print(f"  z basis, seed 1001: k = {k} up of n = {n}; Jeffreys prior Beta(1/2, 1/2) -> Beta({a1}, {b1})")
    print(f"  posterior mean {post.mean():.6f}, sd {post.std():.6f}, 95 % equal-tailed credible interval "
          f"[{lo:.4f}, {hi:.4f}]")
    # independent: quadrature of likelihood x prior
    logl = lambda p: k * math.log(p) + (n - k) * math.log1p(-p) - (k * math.log(k / n) + (n - k) * math.log1p(-k / n))
    dens = lambda p: math.exp(logl(p)) / math.sqrt(p * (1 - p))
    z0 = integrate.quad(dens, 0, 1, points=[k / n], epsabs=0, epsrel=1e-12, limit=200)[0]
    m1 = integrate.quad(lambda p: p * dens(p), 0, 1, points=[k / n], epsabs=0, epsrel=1e-12, limit=200)[0] / z0
    m2 = integrate.quad(lambda p: p * p * dens(p), 0, 1, points=[k / n], epsabs=0, epsrel=1e-12, limit=200)[0] / z0
    check_close("posterior mean (k + 1/2)/(n + 1) vs quadrature of likelihood x prior", post.mean(), m1, 1e-10)
    check_close("posterior sd vs quadrature", post.std(), math.sqrt(m2 - m1 * m1), 1e-9)
    tail = integrate.quad(dens, 0, lo, epsabs=0, epsrel=1e-12, limit=200)[0] / z0
    check_close("posterior mass below the lower limit (quadrature) = 0.025", tail, 0.025, 1e-9)
    check("the true p_z = 0.75 lies inside the credible interval", lo < p_z < hi)
    # sequential update on a grid, shot by shot, against the conjugate formula
    grid = (np.arange(20000) + 0.5) / 20000
    g = 1 / np.sqrt(grid * (1 - grid))
    for s in shots:
        g = g * (grid if s else 1 - grid)
        g /= g.max()
    grid_mean = float(np.sum(grid * g) / np.sum(g))
    check_close("1000 one-shot Bayes updates on a 20000-point grid = conjugate Beta mean", grid_mean, post.mean(), 1e-8)
    # Bernstein-von Mises: credible ~ Wilson at n = 1000
    zq = stats.norm.ppf(0.975)
    ph = k / n
    cen = (ph + zq**2 / (2 * n)) / (1 + zq**2 / n)
    half = zq / (1 + zq**2 / n) * math.sqrt(ph * (1 - ph) / n + zq**2 / (4 * n * n))
    print(f"  Wilson 95 % interval [{cen - half:.4f}, {cen + half:.4f}]; largest endpoint difference "
          f"{max(abs(lo - cen + half), abs(hi - cen - half)):.1e}")
    check("n = 1000: Jeffreys credible and Wilson confidence endpoints agree within 1e-3",
          max(abs(lo - cen + half), abs(hi - cen - half)) < 1e-3)

    # --- (b) small n: 10 up out of 10
    jl = course.JeffreysInterval().interval((10, 10), 0.95)[0]
    cpl = 0.025 ** (1 / 10)
    print(f"  k = n = 10: Jeffreys lower limit {jl:.4f}; Clopper-Pearson lower limit 0.025^(1/10) = {cpl:.4f}")
    jm = integrate.quad(lambda p: p**9.5 * (1 - p) ** -0.5, jl, 1)[0] / special.beta(10.5, 0.5)
    check_close("Jeffreys: posterior mass above the lower limit (quadrature)", jm, 0.975, 1e-9)
    check_close("Clopper-Pearson lower limit = Beta(10, 1) quantile", cpl, float(stats.beta.ppf(0.025, 10, 1)), 1e-12)
    # exact frequentist coverage at p = 0.75, n = 10
    ks = np.arange(11)
    pm = stats.binom.pmf(ks, 10, 0.75)
    ints = [course.JeffreysInterval().interval((int(j), 10)) for j in ks]
    cov_j = float(sum(pm[j] for j in ks if ints[j][0] <= 0.75 <= ints[j][1]))
    cp = [(0.0 if j == 0 else stats.beta.ppf(0.025, j, 11 - j), 1.0 if j == 10 else stats.beta.ppf(0.975, j + 1, 10 - j))
          for j in ks]
    cov_cp = float(sum(pm[j] for j in ks if cp[j][0] <= 0.75 <= cp[j][1]))
    miss = [int(j) for j in ks if not ints[j][0] <= 0.75 <= ints[j][1]]
    print(f"  exact coverage at p = 0.75, n = 10: Jeffreys {cov_j:.4f} (misses k = {miss}), "
          f"Clopper-Pearson {cov_cp:.4f}")
    check_close("Jeffreys coverage = 1 - P(k in missed set)", cov_j,
                1 - float(sum(stats.binom.pmf(miss, 10, 0.75))), 1e-12)
    check("Clopper-Pearson covers at least 95 %; Jeffreys covers less here", cov_cp >= 0.95 > cov_j)

    # --- (c) Jeffreys prior Beta(1/2, 1/2) = uniform in the Bloch polar angle
    th = np.random.default_rng(1005).uniform(0, np.pi, 100_000)
    ks_d = stats.kstest(np.cos(th / 2) ** 2, stats.beta(0.5, 0.5).cdf).statistic
    print(f"  theta uniform on [0, pi] -> p = cos^2(theta/2): KS distance to Beta(1/2, 1/2) {ks_d:.5f} "
          f"(99 % critical value {1.628 / math.sqrt(1e5):.5f})")
    check("p = cos^2(theta/2) of a uniform theta is Beta(1/2, 1/2) (KS, 99 %)", ks_d < 1.628 / math.sqrt(1e5))

    # --- (d) Gamma-Poisson: 50 counting windows of coherent light, mean 4.0 (seed 1002)
    counts = np.random.default_rng(1002).poisson(4.0, 50)
    al, be = course.gamma_poisson_update(0.5, 0.0, counts)
    gpost = course.Gamma(al, 1 / be)
    glo, ghi = gpost.ppf([0.025, 0.975])
    print(f"  photon counts, seed 1002: S = {int(counts.sum())} in n = 50 windows; Jeffreys prior "
          f"lambda^(-1/2) -> Gamma({al}, rate {be:.0f})")
    print(f"  posterior mean {al / be:.4f}, sd {math.sqrt(al) / be:.4f}, 95 % interval [{glo:.4f}, {ghi:.4f}]")
    lg = lambda lam: (al - 1) * math.log(lam) - be * lam
    lmax = lg((al - 1) / be)
    zg = integrate.quad(lambda x: math.exp(lg(x) - lmax), 0, 20, points=[4.0], epsabs=0, epsrel=1e-12)[0]
    mg = integrate.quad(lambda x: x * math.exp(lg(x) - lmax), 0, 20, points=[4.0], epsabs=0, epsrel=1e-12)[0] / zg
    check_close("Gamma posterior mean (S + 1/2)/n vs quadrature", al / be, mg, 1e-10)
    check("the true rate 4.0 lies inside the credible interval", glo < 4.0 < ghi)
    # predictive: negative binomial; and thermal light as a Gamma(1)-mixture of Poissons
    pred = stats.nbinom(al, be / (be + 1))
    lgam = math.lgamma(al)
    mix = [integrate.quad(lambda x: math.exp(j * math.log(x) - x - math.lgamma(j + 1) + al * math.log(be)
                                             + (al - 1) * math.log(x) - be * x - lgam), 0, 20,
                          points=[4.0], epsabs=1e-14)[0] for j in range(16)]
    check("posterior predictive = NegBin(S + 1/2, n/(n + 1)) for 0..15 counts (quadrature, 1e-10)",
          max(abs(mix[j] - pred.pmf(j)) for j in range(16)) < 1e-10)
    print(f"  predictive mean {pred.mean():.4f}, variance {pred.var():.4f} = E[lambda] + Var[lambda] "
          f"(Poisson {al / be:.4f} + posterior {al / be**2:.4f})")
    check_close("predictive variance = E[lambda] + Var[lambda]", float(pred.var()), al / be + al / be**2, 1e-10)
    therm = [integrate.quad(lambda x: math.exp(j * math.log(x) - x - math.lgamma(j + 1) - x / 4.0) / 4.0, 0, np.inf)[0]
             for j in range(31)]
    geo = [4.0**j / 5.0 ** (j + 1) for j in range(31)]
    check("Poisson mixed over an Exponential(mean 4) intensity = Bose-Einstein 4^n/5^(n+1), n = 0..30",
          max(abs(x - y) for x, y in zip(therm, geo)) < 1e-10)

    # --- (e) the Rabi frequency: grid posterior, Laplace, and Metropolis-Hastings (seeds 1003, 1004)
    t = np.round(np.arange(41) * 0.1, 10)
    nsh = 200
    kr = np.random.default_rng(1003).binomial(nsh, course.rabi_probability(t, 0.5))

    def loglik(f):
        f = np.atleast_1d(np.asarray(f, float))
        p = course.rabi_probability(t[None, :], f[:, None])
        return (kr * np.log(p) + (nsh - kr) * np.log1p(-p)).sum(axis=1)

    fg = np.linspace(0.0, 5.0, 50_001)
    llg = np.concatenate([loglik(c) for c in np.array_split(fg, 25)])
    i0 = int(np.argmax(llg))
    peaks = [i for i in range(1, fg.size - 1) if llg[i] >= llg[i - 1] and llg[i] >= llg[i + 1] and i != i0]
    second = max(llg[i] for i in peaks)
    print("  Rabi scan, seed 1003: 41 times x 200 shots; prior f uniform on [0, 5] MHz")
    print(f"  global grid (step 0.1 kHz): maximum at f = {fg[i0]:.4f} MHz; next local maximum is "
          f"{llg[i0] - second:.0f} nats lower")
    check("the likelihood is multimodal, but every other mode is > 100 nats down", llg[i0] - second > 100)
    fl = np.linspace(fg[i0] - 0.01, fg[i0] + 0.01, 4001)
    w = np.exp(loglik(fl) - loglik(fl).max())
    w /= w.sum()
    gm = float(np.sum(w * fl))
    gsd = float(math.sqrt(np.sum(w * (fl - gm) ** 2)))
    fmap = float(fl[np.argmax(w)])
    hstep = 1e-4
    d2 = (loglik(fmap + hstep)[0] - 2 * loglik(fmap)[0] + loglik(fmap - hstep)[0]) / hstep**2
    lap = 1 / math.sqrt(-d2)
    p0 = course.rabi_probability(t, 0.5)
    dp = 0.95 * np.pi * t * np.sin(2 * np.pi * 0.5 * t)
    fish = float(np.sum(nsh * dp**2 / (p0 * (1 - p0))))
    print(f"  grid posterior: mean {gm:.6f} MHz, sd {gsd * 1e3:.4f} kHz; Laplace sd {lap * 1e3:.4f} kHz; "
          f"CRB at the true f {1e3 / math.sqrt(fish):.4f} kHz")
    check_close("grid posterior sd vs Laplace (observed information) sd, kHz", gsd * 1e3, lap * 1e3, 0.01 * lap * 1e3, 6)
    check_close("grid posterior sd vs 1/sqrt(Fisher) at the true f (10 %), kHz", gsd * 1e3, 1e3 / math.sqrt(fish),
                0.1e3 / math.sqrt(fish), 6)
    check("|posterior mean - 0.5 MHz| < 3 posterior sd", abs(gm - 0.5) < 3 * gsd)

    def logpost(f):
        return -math.inf if not 0.0 < f < 5.0 else float(loglik(f)[0])

    step = 2.4 * lap
    rng = np.random.default_rng(1004)
    starts = fmap + np.array([-5.0, -2.0, 2.0, 5.0]) * lap
    runs = [course.metropolis_hastings(logpost, s, step, 5000, rng) for s in starts]
    chains = np.array([c[1000:] for c, _ in runs])
    acc = float(np.mean([r for _, r in runs]))
    draws = chains.ravel()
    taus = [course.integrated_autocorr_time(c) for c in chains]
    ess = float(sum(len(c) / (2 * tt) for c, tt in zip(chains, taus)))
    rhat = course.gelman_rubin(chains)
    mm, ms = float(draws.mean()), float(draws.std(ddof=1))
    mcse = ms / math.sqrt(ess)
    print(f"  Metropolis, 4 chains x 5000 (1000 burn-in), step 2.4 x Laplace sd: acceptance {acc:.3f} "
          f"(Gaussian target: (2/pi) arctan(2/2.4) = {2 / np.pi * math.atan(2 / 2.4):.3f})")
    print(f"  tau_int = {np.mean(taus):.2f}, ESS = {ess:.0f} of {draws.size}, R-hat = {rhat:.4f}")
    print(f"  MCMC mean {mm:.6f} MHz +- {mcse * 1e3:.4f} kHz (MCSE); naive sd/sqrt(N) = "
          f"{ms / math.sqrt(draws.size) * 1e3:.4f} kHz; sd {ms * 1e3:.4f} kHz")
    check_close("MCMC acceptance vs (2/pi) arctan(2 sigma/s) (4 binomial s.e. x sqrt(2 tau))", acc,
                2 / np.pi * math.atan(2 / 2.4),
                4 * math.sqrt(0.44 * 0.56 / 16000 * 2 * np.mean(taus)), 4)
    check("R-hat < 1.01", rhat < 1.01)
    check_close("MCMC posterior mean vs grid (4 MCSE), MHz", mm, gm, 4 * mcse, 8)
    check_close("MCMC posterior sd vs grid (4 s.e. = 4 sd/sqrt(2 ESS)), kHz", ms * 1e3, gsd * 1e3,
                4 * gsd * 1e3 / math.sqrt(2 * ess), 6)
    check("autocorrelation: ESS < N, so sd/sqrt(N) understates the error", ess < draws.size)
    # the tau_int estimator on an AR(1) series with a known answer
    from scipy import signal
    rho = 0.9
    ar = signal.lfilter([1.0], [1.0, -rho], np.random.default_rng(1006).standard_normal(200_000))
    tau_ar, win = course.autocorr_time_window(ar)
    tau_true = 0.5 + rho / (1 - rho)
    se_tau = tau_true * math.sqrt(2 * (2 * win + 1) / ar.size)
    print(f"  AR(1), rho = 0.9, N = 200000 (seed 1006): tau_int = {tau_ar:.2f} (exact 1/2 + rho/(1 - rho) = "
          f"{tau_true:.1f}), window W = {win}, s.e. {se_tau:.2f}")
    check_close("tau_int of AR(1) (3 s.e., Sokal's variance)", tau_ar, tau_true, 3 * se_tau, 6)

    # --- (f) where MCMC fails: the 10 MHz alias, prior f uniform on [0, 10] MHz
    fsym = np.linspace(0.0, 10.0, 100_001)
    lls = np.concatenate([loglik(c) for c in np.array_split(fsym, 50)])
    ws = np.exp(lls - lls.max())
    upper = float(ws[fsym > 5.0].sum() / ws.sum())
    print(f"  prior f on [0, 10] MHz: posterior mass above 5 MHz (grid) = {upper:.6f}; "
          f"L(10 MHz - f) = L(f) at t = 0.1 k us")
    check("likelihood symmetric under f -> 10 MHz - f (1e-6 nats)", np.max(np.abs(lls - lls[::-1])) < 1e-6)
    check_close("posterior mass of the alias mode = 1/2", upper, 0.5, 1e-6)

    def logpost10(f):
        return -math.inf if not 0.0 < f < 10.0 else float(loglik(f)[0])

    rng = np.random.default_rng(1007)
    ca = course.metropolis_hastings(logpost10, 0.4995, step, 5000, rng)[0][1000:]
    cb = course.metropolis_hastings(logpost10, 9.5005, step, 5000, rng)[0][1000:]
    r_one = course.gelman_rubin(np.array([ca[:2000], ca[2000:]]))
    r_two = course.gelman_rubin(np.array([ca, cb]))
    print(f"  chain started at 0.4995 MHz: fraction above 5 MHz {np.mean(ca > 5):.3f}, split R-hat {r_one:.4f}; "
          f"with a second chain started at 9.5005 MHz: R-hat {r_two:.1f}")
    check("one chain never visits the alias; its own split R-hat looks converged", np.mean(ca > 5) == 0 and r_one < 1.01)
    check("two dispersed chains expose the second mode: R-hat > 100", r_two > 100)

    exercise_answers()
    # 2. Bayes factor for p_y = 1/2 against a uniform prior, y basis (seed 1008)
    ky = int((np.random.default_rng(1008).random(1000) < 0.5).sum())
    bf = math.exp(special.gammaln(1001) - special.gammaln(ky + 1) - special.gammaln(1001 - ky) - 1000 * math.log(2)) * 1001
    bf_q = 0.5**1000 / integrate.quad(lambda p: math.exp(ky * math.log(p) + (1000 - ky) * math.log1p(-p)), 0, 1,
                                      points=[0.5], epsabs=0, epsrel=1e-12)[0]
    print(f"  2. y basis, seed 1008: k = {ky}; Bayes factor B01 = C(n,k) 2^-n (n + 1) = {bf:.2f}")
    check_close("2. B01 vs quadrature of the marginal likelihood", bf, bf_q, 1e-8 * bf)
    # 4. zero false alarms in 3000 noise cells: one-sided 95 % upper limits
    nfa = 3000
    up_cp = 1 - 0.05 ** (1 / nfa)
    up_j = float(course.Beta(0.5, nfa + 0.5).ppf(0.95))
    up_j_chi = stats.chi2.ppf(0.95, 1) / (2 * nfa + 1)
    print(f"  4. 0 of {nfa}: Clopper-Pearson {up_cp:.4e}, rule of three {3 / nfa:.4e}, Jeffreys {up_j:.4e}")
    check_close("4. Clopper-Pearson = Beta(1, n) 95 % quantile", up_cp, float(stats.beta.ppf(0.95, 1, nfa)), 1e-15)
    check_close("4. Jeffreys ~ chi2_1(0.95)/(2n + 1) (large n, 0.1 %)", up_j, up_j_chi, 1e-3 * up_j_chi, 6)
    # 5. acceptance at s = sigma for a Gaussian target, by direct integration
    # acceptance = 2 P(|x + e| < |x|), x ~ N(0, 1), e ~ N(0, s^2); for x > 0 the band -2x < e < 0
    a5 = 4 * integrate.quad(lambda x: math.exp(-x * x / 2) / math.sqrt(2 * math.pi) * (0.5 - special.ndtr(-2 * x)),
                            0, np.inf, epsabs=1e-13)[0]
    print(f"  5. Gaussian target, s = sigma: acceptance (2/pi) arctan 2 = {2 / np.pi * math.atan(2):.4f}")
    check_close("5. (2/pi) arctan(2) vs 2 P(|x + e| < |x|) by quadrature", 2 / np.pi * math.atan(2), a5, 1e-10)

    course_vs_reference()
    rb, pg = Ref10Beta(a1, b1), np.linspace(0.0, 1.0, 201)
    agree("Beta(751.5, 249.5): pdf, cdf, ppf, mean, var", (post.pdf(pg), post.cdf(pg), post.ppf(pg), post.mean(), post.var()),
          (rb.pdf(pg), rb.cdf(pg), rb.ppf(pg), rb.mean(), rb.var()))
    agree("Beta.sf, isf = scipy.stats.beta", (post.sf(pg), post.isf(pg)),
          (stats.beta.sf(pg, a1, b1), stats.beta.isf(pg, a1, b1)), rtol=1e-12, atol=1e-300)
    agree("Beta.sample, seed 1001", post.sample(np.random.default_rng(1001), 1000), rb.sample(np.random.default_rng(1001), 1000))
    agree("beta_binomial_update, gamma_poisson_update",
          (course.beta_binomial_update(0.5, 0.5, k, n), course.gamma_poisson_update(0.5, 0.0, counts)),
          (ref10_beta_binomial_update(0.5, 0.5, k, n), ref10_gamma_poisson_update(0.5, 0.0, counts)))
    agree("JeffreysInterval: (751, 1000) and every k of 10", [course.JeffreysInterval().interval((k, n))] + ints,
          [Ref10JeffreysInterval().interval((k, n))] + [Ref10JeffreysInterval().interval((int(j), 10)) for j in ks])
    agree("JeffreysInterval vectorized over k = 0 .. 10", course.JeffreysInterval().interval((ks, 10)),
          tuple(np.array(v) for v in zip(*ints)))
    agree("Gamma(S + 1/2, scale 1/n).ppf = scipy.stats.gamma.ppf (the posterior interval)", (glo, ghi),
          tuple(stats.gamma(al, scale=1 / be).ppf([0.025, 0.975])), rtol=1e-12)
    agree("rabi_probability (41 times x 50 frequencies)", course.rabi_probability(t[None, :], fg[:50000:1000, None]),
          ref10_rabi_probability(t[None, :], fg[:50000:1000, None]))
    agree("metropolis_hastings: the first Rabi chain, seed 1004",
          course.metropolis_hastings(logpost, starts[0], step, 5000, np.random.default_rng(1004)),
          ref10_metropolis_hastings(logpost, starts[0], step, 5000, np.random.default_rng(1004)))
    agree("integrated_autocorr_time (4 chains) and effective_sample_size, ref10 normalizes by acf[0]",
          (taus, [course.effective_sample_size(c) for c in chains]),
          ([ref10_integrated_autocorr_time(c)[0] for c in chains], [ref10_effective_sample_size(c) for c in chains]), rtol=1e-12)
    agree("autocorr_time_window (AR(1), seed 1006): window", win, ref10_integrated_autocorr_time(ar)[1])
    agree("autocorr_time_window (AR(1), seed 1006): tau_int", tau_ar, ref10_integrated_autocorr_time(ar)[0], rtol=1e-12)
    agree("gelman_rubin (4 Rabi chains; one chain split; the alias pair)", (rhat, r_one, r_two),
          (ref10_gelman_rubin(chains), ref10_gelman_rubin(np.array([ca[:2000], ca[2000:]])),
           ref10_gelman_rubin(np.array([ca, cb]))))

# ---------------------------------------------------------------------------
# Chapter 11 reference code: chapter_11 uses statkit's versions and checks them against these
# ---------------------------------------------------------------------------

def ref11_linear_fit(X, y, sigma):
    """Weighted least squares by QR of the whitened design. sigma: scalar or per-point.
    Returns (beta, cov = (X^T W X)^-1, chi2_min = sum of squared whitened residuals)."""
    X = np.asarray(X, float)
    s = np.broadcast_to(np.asarray(sigma, float), (X.shape[0],))
    Xw, yw = X / s[:, None], np.asarray(y, float) / s
    q, r = np.linalg.qr(Xw)
    beta = np.linalg.solve(r, q.T @ yw)
    rinv = np.linalg.inv(r)
    return beta, rinv @ rinv.T, float(np.sum((yw - Xw @ beta) ** 2))


def ref11_rabi_model(t, theta):
    f, a, b = theta
    return a * np.sin(np.pi * f * t) ** 2 + b


def ref11_rabi_jacobian(t, theta):
    f, a, b = theta
    s = np.sin(np.pi * f * t)
    return np.column_stack([a * np.pi * t * np.sin(2 * np.pi * f * t), s * s, np.ones_like(t)])


def ref11_fit_rabi(t, k, n, theta0, iters=50):
    """Binomial MLE of (f, A, B) by iteratively reweighted least squares (Gauss-Newton with
    the model's binomial weights n/(p(1-p))). Returns (theta, Fisher covariance)."""
    th = np.array(theta0, float)
    y = np.asarray(k, float) / n
    for _ in range(iters):
        p = ref11_rabi_model(t, th)
        j = ref11_rabi_jacobian(t, th)
        w = n / (p * (1 - p))
        step = np.linalg.solve(j.T @ (w[:, None] * j), j.T @ (w * (y - p)))
        th = th + step
        if np.max(np.abs(step)) < 1e-13:
            break
    p = ref11_rabi_model(t, th)
    j = ref11_rabi_jacobian(t, th)
    return th, np.linalg.inv(j.T @ ((n / (p * (1 - p)))[:, None] * j))


def ref11_pearson_chi2(k, n, p) -> float:
    k, p = np.asarray(k, float), np.asarray(p, float)
    return float(np.sum((k - n * p) ** 2 / (n * p * (1 - p))))


def ref11_periodogram(x, fs=1.0, window=None):
    """Two-sided periodogram of a complex record: |sum w x e^{-i2pi f n}|^2 / (fs sum w^2), FFT order."""
    x = np.asarray(x)
    nn = x.shape[-1]
    w = np.ones(nn) if window is None else np.asarray(window, float)
    return np.fft.fftfreq(nn, 1 / fs), np.abs(np.fft.fft(x * w, axis=-1)) ** 2 / (fs * np.sum(w * w))


def ref11_hann(nn):
    """Periodic Hann window sin^2(pi n / N)."""
    return np.sin(np.pi * np.arange(nn) / nn) ** 2


def ref11_welch_psd(x, nperseg, fs=1.0, window="hann", overlap=0.5):
    """Average of windowed periodograms of segments of length nperseg (Welch 1967);
    window=None and overlap=0 is Bartlett's method."""
    x = np.asarray(x)
    w = ref11_hann(nperseg) if window == "hann" else (np.ones(nperseg) if window is None else np.asarray(window))
    hop = int(round(nperseg * (1 - overlap)))
    starts = range(0, x.shape[-1] - nperseg + 1, hop)
    segs = np.stack([x[..., s:s + nperseg] for s in starts], axis=-2)
    f, p = ref11_periodogram(segs, fs, w)
    return f, p.mean(axis=-2)


def ref11_gaussian_clutter_cov(n_pulses, prf, sigma_f, cnr):
    """Covariance of clutter (Gaussian spectrum, power cnr) plus unit white noise over n pulses."""
    lag = np.arange(n_pulses)[:, None] - np.arange(n_pulses)[None, :]
    return cnr * np.exp(-2 * np.pi**2 * sigma_f**2 * (lag / prf) ** 2) + np.eye(n_pulses)


def ref11_expected_periodogram(cov, window=None):
    """E[periodogram] of a zero-mean complex Gaussian record with covariance cov (FFT bin order)."""
    nn = cov.shape[0]
    w = np.ones(nn) if window is None else np.asarray(window, float)
    e = np.exp(-2j * np.pi * np.outer(np.arange(nn), np.arange(nn)) / nn) * w[None, :]
    return np.real(np.einsum("kj,jl,kl->k", e, cov, e.conj())) / np.sum(w * w)


def chapter_11():
    from scipy import optimize, signal, stats

    # --- (a) linear least squares: a quadratic (Gaussian-beam) fit to an antenna pattern in dB
    u0, sig = 0.05, 0.2
    u = np.round(np.arange(-12, 13) * 0.05, 10)
    g = 20 * np.log10(np.abs(np.sinc(u - u0)))
    X = np.column_stack([np.ones_like(u), u, u * u])
    nd, npar = X.shape
    y = g + sig * np.random.default_rng(1101).standard_normal(nd)
    beta, cov, chi2 = course.linear_fit(X, y, sig)
    beta_ne = np.linalg.solve(X.T @ X, X.T @ y)
    hm = 10 * math.log10(2)
    bw = lambda c: 2 * math.sqrt(hm / -c[2])
    print(f"  antenna pattern: uniform aperture sinc^2(u - 0.05) in dB, 25 points u = -0.6..0.6, noise {sig} dB (seed 1101)")
    print(f"  quadratic fit: c = [{beta[0]:.4f}, {beta[1]:.4f}, {beta[2]:.4f}] +- "
          f"[{math.sqrt(cov[0, 0]):.4f}, {math.sqrt(cov[1, 1]):.4f}, {math.sqrt(cov[2, 2]):.4f}]")
    print(f"  chi2_min = {chi2:.2f} on {nd} - {npar} = {nd - npar} dof, p = {stats.chi2.sf(chi2, nd - npar):.3f}; "
          f"boresight {-beta[1] / (2 * beta[2]):.4f}, 3 dB beamwidth {bw(beta):.4f} (true 0.05, {2 * 0.442946:.4f})")
    check("QR solution = normal equations (1e-9)", np.max(np.abs(beta - beta_ne)) < 1e-9)
    xi = optimize.brentq(lambda v: np.sinc(v) ** 2 - 0.5, 0.3, 0.6)
    check_close("true half-power half-width of sinc^2 (root) = 0.442946", xi, 0.442946, 1e-6)
    # the model is wrong: its misfit is a noncentrality
    hat = X @ np.linalg.solve(X.T @ X, X.T)
    lam = float(np.sum(((np.eye(nd) - hat) @ g) ** 2) / sig**2)
    b0 = np.linalg.solve(X.T @ X, X.T @ g)
    print(f"  noise-free fit (the estimator's limit): boresight {-b0[1] / (2 * b0[2]):.4f}, beamwidth {bw(b0):.4f}; "
          f"misfit noncentrality lambda = {lam:.3f}")
    reps = 4000
    ym = g[None, :] + sig * np.random.default_rng(1102).standard_normal((reps, nd))
    bm = np.linalg.solve(X.T @ X, X.T @ ym.T).T
    chim = np.sum((ym - bm @ X.T) ** 2, axis=1) / sig**2
    bws = 2 * np.sqrt(hm / -bm[:, 2])
    vc = bm.var(axis=0, ddof=1)
    print(f"  {reps} noisy replicas (seed 1102): var(c1) = {vc[1]:.6f} (Gauss-Markov {cov[1, 1]:.6f}), "
          f"var(c2) = {vc[2]:.5f} ({cov[2, 2]:.5f}); mean chi2 = {chim.mean():.3f} (22 + lambda = {22 + lam:.3f})")
    print(f"  beamwidth: mean {bws.mean():.4f}, sd {bws.std(ddof=1):.4f}; bias vs truth = "
          f"{(bws.mean() - 2 * xi) / bws.std(ddof=1):.1f} sd; chi2 test rejects at 5 % in "
          f"{np.mean(chim > stats.chi2.ppf(0.95, 22)):.3f} of replicas (noncentral chi2: "
          f"{stats.ncx2.sf(stats.chi2.ppf(0.95, 22), 22, lam):.3f})")
    for i in range(3):
        zs = (vc[i] / cov[i, i] - 1) / math.sqrt(2 / reps)
        check_close(f"var(c{i}) vs sigma^2 (X^T X)^-1 [{i},{i}] ({zs:+.1f} s.e.; tol 4 s.e. = 4 sqrt(2/reps))", vc[i],
                    cov[i, i], 4 * cov[i, i] * math.sqrt(2 / reps), 6)
    check_close("mean chi2_min vs (n - p) + lambda (3 s.e. = 3 sqrt(2(22 + 2 lambda)/reps))", float(chim.mean()),
                22 + lam, 3 * math.sqrt(2 * (22 + 2 * lam) / reps), 6)
    pr = float(np.mean(chim > stats.chi2.ppf(0.95, 22)))
    pw = float(stats.ncx2.sf(stats.chi2.ppf(0.95, 22), 22, lam))
    check_close("chi2 test power vs the noncentral chi2 (3 binomial s.e.)", pr, pw, 3 * math.sqrt(pw * (1 - pw) / reps), 4)
    check("the beamwidth is biased by more than 3 sd, yet the chi2 test passes in most replicas",
          abs(bws.mean() - 2 * xi) > 3 * bws.std(ddof=1) and pr < 0.5)

    # --- (b) chi2 with the wrong variance: a constant fitted to Poisson(4) counts (seed 1103)
    mu, nw = 4.0, 20000
    kc = np.random.default_rng(1103).poisson(mu, nw).astype(float)
    m_mle = kc.mean()
    m_pear = math.sqrt(np.mean(kc * kc))
    wn = 1 / np.maximum(kc, 1)
    m_ney = float(np.sum(wn * kc) / np.sum(wn))
    kk = np.arange(200)
    pk = stats.poisson.pmf(kk, mu)
    ney_lim = float(np.sum(pk * (kk >= 1)) / np.sum(pk / np.maximum(kk, 1)))
    se_mle = math.sqrt(mu / nw)
    m2, m4 = mu + mu**2, mu**4 + 6 * mu**3 + 7 * mu**2 + mu
    se_pear = math.sqrt((m4 - m2**2) / nw) / (2 * math.sqrt(m2))
    a_ = (kc >= 1).astype(float)
    se_ney = float(np.std(a_ - m_ney * wn, ddof=1) / np.mean(wn) / math.sqrt(nw))
    print(f"  constant fitted to {nw} Poisson(4) counts (seed 1103):")
    print(f"    Poisson MLE (mean)            {m_mle:.4f}   limit 4")
    print(f"    Pearson chi2 (sigma^2 = mu)    {m_pear:.4f}   limit sqrt(mu^2 + mu) = {math.sqrt(m2):.4f}")
    print(f"    Neyman chi2 (sigma^2 = max(k,1)) {m_ney:.4f}   limit {ney_lim:.4f}")
    check_close("MLE vs 4 (3 s.e.)", m_mle, mu, 3 * se_mle, 6)
    check_close("Pearson estimate vs sqrt(mu^2 + mu) (3 s.e., delta method)", m_pear, math.sqrt(m2), 3 * se_pear, 6)
    check_close("Neyman estimate vs its series limit (3 s.e., delta method)", m_ney, ney_lim, 3 * se_ney, 6)

    # --- (c) the Rabi scan: binomial MLE = IRLS, Fisher errors, chi2 on 38 dof (seeds 1104, 1105)
    t = np.round(np.arange(41) * 0.1, 10)
    nsh, th_true = 200, np.array([0.5, 0.95, 0.02])
    kr = np.random.default_rng(1104).binomial(nsh, course.rabi_model(t, th_true))
    th, cf = course.fit_rabi(t, kr, nsh, [0.49, 0.9, 0.05])

    def nll(v):
        p = course.rabi_model(t, v)
        if np.any(p <= 0) or np.any(p >= 1):
            return 1e300
        return -float(np.sum(kr * np.log(p) + (nsh - kr) * np.log1p(-p)))

    th_nm = optimize.minimize(nll, [0.49, 0.9, 0.05], method="Nelder-Mead",
                              options={"xatol": 1e-11, "fatol": 1e-12, "maxiter": 20000, "maxfev": 40000}).x
    p_hat = course.rabi_model(t, th)
    x2 = course.pearson_chi2(kr, nsh, p_hat)
    se = np.sqrt(np.diag(cf))
    print(f"  Rabi scan (seed 1104), binomial MLE by IRLS: f = {th[0]:.5f} +- {se[0]:.5f} MHz, "
          f"A = {th[1]:.4f} +- {se[1]:.4f}, B = {th[2]:.4f} +- {se[2]:.4f}")
    print(f"  Pearson chi2 = {x2:.2f} on 41 - 3 = 38 dof, p = {stats.chi2.sf(x2, 38):.3f}")
    check("IRLS fixed point = direct maximization of the binomial likelihood (Nelder-Mead, 1e-6)",
          np.max(np.abs(th - th_nm)) < 1e-6)
    j = course.rabi_jacobian(t, th)
    v_mle = np.diag(p_hat * (1 - p_hat) / nsh)
    jj = np.linalg.inv(j.T @ j)
    c_ols = jj @ j.T @ v_mle @ j @ jj
    gm = np.linalg.eigvalsh(c_ols - cf).min()
    print(f"  unweighted least squares (sandwich covariance): sd(f) = {math.sqrt(c_ols[0, 0]):.5f} MHz, "
          f"efficiency of f {cf[0, 0] / c_ols[0, 0]:.3f}, of B {cf[2, 2] / c_ols[2, 2]:.3f}")
    check("Gauss-Markov: Cov(OLS) - Cov(weighted) is positive semidefinite", gm > -1e-15)
    reps = 400
    rng = np.random.default_rng(1105)
    fits, x2s = [], []
    for _ in range(reps):
        kk_ = rng.binomial(nsh, course.rabi_model(t, th_true))
        tt, _ = course.fit_rabi(t, kk_, nsh, th_true)
        fits.append(tt)
        x2s.append(course.pearson_chi2(kk_, nsh, course.rabi_model(t, tt)))
    fits, x2s = np.array(fits), np.array(x2s)
    _, cf_true = course.fit_rabi(t, nsh * course.rabi_model(t, th_true), nsh, th_true, iters=0)
    rej = float(np.mean(stats.chi2.sf(x2s, 38) < 0.05))
    print(f"  {reps} simulated scans (seed 1105): sd(f) = {fits[:, 0].std(ddof=1):.5f} MHz "
          f"(Fisher {math.sqrt(cf_true[0, 0]):.5f}); mean Pearson chi2 = {x2s.mean():.2f} (dof 38); "
          f"p < 0.05 in {rej:.3f} of scans")
    check_close("var(f) over replicas vs Fisher (3 s.e. = 3 sqrt(2/reps))", float(fits[:, 0].var(ddof=1)),
                float(cf_true[0, 0]), 3 * cf_true[0, 0] * math.sqrt(2 / reps), 6)
    check_close("mean Pearson chi2 vs n - p = 38 (3 s.e. = 3 sqrt(2 x 38/reps))", float(x2s.mean()), 38.0,
                3 * math.sqrt(76 / reps), 6)
    check_close("a correct model fails the 5 % test in 5 % of scans (3 binomial s.e.)", rej, 0.05,
                3 * math.sqrt(0.05 * 0.95 / reps), 4)

    # --- (d) the periodogram does not converge; Bartlett and Welch do (seed 1106)
    rng = np.random.default_rng(1106)
    cn = lambda shape: (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) / math.sqrt(2)
    for nn, rr in ((32, 2000), (1024, 64)):
        _, pp = course.periodogram(cn((rr, nn)))
        m_ = float(pp.mean())
        v_ = float(pp.var(ddof=1))
        print(f"  complex unit noise, N = {nn:4d}: periodogram mean {m_:.4f}, variance {v_:.4f} "
              f"({pp.size} ordinates; Exp(1): 1, 1)")
        check_close(f"N = {nn}: periodogram variance = mean^2 = 1 (3 s.e. = 3 sqrt(8/M))", v_, 1.0,
                    3 * math.sqrt(8 / pp.size), 6)
    rec = cn((100, 8192))
    _, pb = course.welch_psd(rec, 256, window=None, overlap=0.0)
    _, pw_ = course.welch_psd(rec, 256, window="hann", overlap=0.5)
    hw = course.hann(256)
    rho1 = float(np.sum(hw[:128] * hw[128:]) ** 2 / np.sum(hw * hw) ** 2)
    kseg = (8192 - 256) // 128 + 1
    vw = (1 + 2 * (1 - 1 / kseg) * rho1) / kseg
    vb_ = float(pb.var(ddof=1))
    vw_ = float(pw_[:, ::4].var(ddof=1))
    print(f"  8192-sample records, 256-sample segments: Bartlett (32 segments) variance {vb_:.5f} (1/32 = {1 / 32:.5f}); "
          f"Welch Hann 50 % ({kseg} segments) {vw_:.5f} (theory {vw:.5f}, rho1 = {rho1:.4f})")
    check_close("Hann, 50 % overlap: rho1 = (sum w_n w_n+L/2 / sum w^2)^2 = (1/6)^2", rho1, 1 / 36, 1e-12)
    check_close("Bartlett variance vs 1/K (3 s.e.)", vb_, 1 / 32, 3 / 32 * math.sqrt((2 + 6 / 32) / pb.size), 6)
    check_close("Welch variance vs (1 + 2(1 - 1/K) rho1)/K (3 s.e., every 4th bin)", vw_, vw,
                3 * vw * math.sqrt((2 + 6 / kseg) / pw_[:, ::4].size), 6)
    fs_, ps_ = signal.welch(rec[0], fs=1.0, window="hann", nperseg=256, noverlap=128, detrend=False,
                            return_onesided=False, scaling="density")
    check("welch_psd = scipy.signal.welch (Hann, 50 %, two-sided) to 1e-12", np.max(np.abs(ps_ - pw_[0])) < 1e-12)

    # --- (e) the clutter Doppler spectrum: 32 pulses, PRF 1 kHz, sigma_f = 10 Hz, CNR 40 dB (seed 1107)
    npul, prf, sf, cnr = 32, 1000.0, 10.0, 1e4
    cov_c = course.gaussian_clutter_cov(npul, prf, sf, cnr)
    lc = np.linalg.cholesky(cov_c)
    gates = 4000
    leak = {}
    rng = np.random.default_rng(1107)
    zc = ((rng.standard_normal((gates, npul)) + 1j * rng.standard_normal((gates, npul))) / math.sqrt(2)) @ lc.T
    print(f"  clutter: Gaussian spectrum sigma_f = {sf:.0f} Hz, CNR 40 dB, 32 pulses at 1 kHz (bins of 31.25 Hz), "
          f"{gates} range gates; bin 8 = 250 Hz = {250 * 0.1 / 2:.1f} m/s at lambda = 0.1 m")
    for name, win in (("rectangular", None), ("Hann", course.hann(npul))):
        ex = course.expected_periodogram(cov_c, win) / prf
        fq, pg = course.periodogram(zc, prf, win)
        av = pg.mean(axis=0)
        z = np.max(np.abs(av / ex - 1)) * math.sqrt(gates)
        b8 = 8
        print(f"    {name:11s}: one gate at 250 Hz: {10 * np.log10(pg[0, b8] * prf):6.1f} dB; average of {gates} gates "
              f"{10 * np.log10(av[b8] * prf):6.1f} dB; expected {10 * np.log10(ex[b8] * prf):6.1f} dB re noise; "
              f"peak {10 * np.log10(ex[0] * prf):5.1f} dB")
        check(f"{name}: gate-averaged periodogram = expected periodogram in all 32 bins (within 4.5 s.e.)", z < 4.5)
        leak[name] = 10 * np.log10(course.expected_periodogram(cov_c - np.eye(npul), win)[b8])
    print(f"    clutter leakage alone at 250 Hz, re noise: rectangular {leak['rectangular']:.1f} dB, "
          f"Hann {leak['Hann']:.1f} dB")
    check("rectangular: 250 Hz is clutter-limited (leakage > 20 dB above the noise)", leak["rectangular"] > 20)
    check("Hann: 250 Hz is noise-limited (leakage > 10 dB below the noise)", leak["Hann"] < -10)

    exercise_answers()
    # 2. Pearson chi2 bias for Poisson(mu): sqrt(mu^2 + mu) - mu -> 1/2
    for m_ in (4.0, 100.0):
        print(f"  2. mu = {m_:5.1f}: Pearson limit - mu = {math.sqrt(m_ * m_ + m_) - m_:.4f}")
    check_close("2. sqrt(mu^2 + mu) - mu at mu = 100 vs 1/2 - 1/(8 mu)", math.sqrt(1e4 + 100) - 100, 0.5 - 1 / 800, 1e-5)
    # 3. resolution: Welch with 256-sample Hann segments, 6 dB bandwidth
    print(f"  4. Hann 256: equivalent noise bandwidth {256 * np.sum(course.hann(256) ** 2) / np.sum(course.hann(256)) ** 2:.4f} bins")
    check_close("4. Hann ENBW = 1.5 bins", 256 * np.sum(course.hann(256) ** 2) / np.sum(course.hann(256)) ** 2, 1.5, 1e-12)
    # 4. dof of chi2 when the variance is estimated
    print("  5. 25 points, quadratic, sigma estimated: E[RSS/sigma^2] = 22, so sigma_hat^2 = RSS/22")
    check_close("5. mean RSS/sigma^2 of the misfit-free part: n - p (trace of I - H)", float(np.trace(np.eye(nd) - hat)), 22.0, 1e-10)

    course_vs_reference()
    sig_i = sig * (1 + np.abs(u))
    agree("linear_fit (antenna pattern; equal and unequal sigma)", (course.linear_fit(X, y, sig), course.linear_fit(X, y, sig_i)),
          (ref11_linear_fit(X, y, sig), ref11_linear_fit(X, y, sig_i)))
    agree("rabi_model, rabi_jacobian at the true and fitted parameters",
          [(course.rabi_model(t, v), course.rabi_jacobian(t, v)) for v in (th_true, th)],
          [(ref11_rabi_model(t, v), ref11_rabi_jacobian(t, v)) for v in (th_true, th)])
    agree("fit_rabi (seed 1104 scan; Fisher covariance at the truth)",
          (course.fit_rabi(t, kr, nsh, [0.49, 0.9, 0.05]), cf_true),
          (ref11_fit_rabi(t, kr, nsh, [0.49, 0.9, 0.05]), ref11_fit_rabi(t, nsh * ref11_rabi_model(t, th_true), nsh, th_true, iters=0)[1]))
    rng_c = np.random.default_rng(1105)
    reps_k = [rng_c.binomial(nsh, ref11_rabi_model(t, th_true)) for _ in range(20)]
    agree("fit_rabi, pearson_chi2 (the first 20 simulated scans of seed 1105)",
          [(tt := course.fit_rabi(t, kk_, nsh, th_true), course.pearson_chi2(kk_, nsh, course.rabi_model(t, tt[0])))
           for kk_ in reps_k],
          [(tt := ref11_fit_rabi(t, kk_, nsh, th_true), ref11_pearson_chi2(kk_, nsh, ref11_rabi_model(t, tt[0])))
           for kk_ in reps_k])
    agree("hann (32, 256)", (course.hann(32), course.hann(256)), (ref11_hann(32), ref11_hann(256)))
    agree("periodogram (10 records of 8192; rectangular and Hann; fs = 1 kHz)",
          (course.periodogram(rec[:10]), course.periodogram(rec[:10], 1000.0, course.hann(8192))),
          (ref11_periodogram(rec[:10]), ref11_periodogram(rec[:10], 1000.0, ref11_hann(8192))))
    agree("welch_psd (Bartlett, Welch-Hann 50 %, and Hann given as an array; 10 records)",
          (course.welch_psd(rec[:10], 256, window=None, overlap=0.0), course.welch_psd(rec[:10], 256),
           course.welch_psd(rec[:10], 256, window=course.hann(256))),
          (ref11_welch_psd(rec[:10], 256, window=None, overlap=0.0), ref11_welch_psd(rec[:10], 256),
           ref11_welch_psd(rec[:10], 256)))
    agree("gaussian_clutter_cov, expected_periodogram (rectangular, Hann)",
          (cov_c, course.expected_periodogram(cov_c), course.expected_periodogram(cov_c, course.hann(npul))),
          (ref11_gaussian_clutter_cov(npul, prf, sf, cnr), ref11_expected_periodogram(cov_c),
           ref11_expected_periodogram(cov_c, ref11_hann(npul))))

# ---------------------------------------------------------------------------
# Chapter 12 reference code: chapter_12 uses statkit's versions and checks them against these
# ---------------------------------------------------------------------------

def ref12_cv_model(T: float, q: float, sigma_r: float):
    """1-D constant velocity, continuous white-noise acceleration of spectral density q (m^2/s^3)."""
    F = np.array([[1.0, T], [0.0, 1.0]])
    H = np.array([[1.0, 0.0]])
    Q = q * np.array([[T**3 / 3, T**2 / 2], [T**2 / 2, T]])
    R = np.array([[sigma_r**2]])
    return F, H, Q, R


class Ref12KalmanFilter1D(course.Estimator):
    """Linear Kalman filter (recursive Bayes for a linear-Gaussian state-space model)."""

    def __init__(self, F, H, Q, R, x0, P0):
        self.F, self.H, self.Q, self.R = (np.asarray(a, float) for a in (F, H, Q, R))
        self.x, self.P = np.asarray(x0, float).copy(), np.asarray(P0, float).copy()

    def predict(self):
        self.x = self.F @ self.x
        self.P = self.F @ self.P @ self.F.T + self.Q

    def update(self, z):
        H, R = self.H, self.R
        nu = np.atleast_1d(z) - H @ self.x
        S = H @ self.P @ H.T + R
        K = self.P @ H.T @ np.linalg.inv(S)
        self.x = self.x + K @ nu
        ikh = np.eye(self.P.shape[0]) - K @ H
        self.P = ikh @ self.P @ ikh.T + K @ R @ K.T          # Joseph form
        return nu, S

    def fit(self, data):
        """Run predict/update over the measurements; returns (states, covariances, NIS)."""
        xs, ps, nis = [], [], []
        for z in data:
            self.predict()
            nu, S = self.update(z)
            xs.append(self.x.copy())
            ps.append(self.P.copy())
            nis.append(float(nu @ np.linalg.solve(S, nu)))
        return np.array(xs), np.array(ps), np.array(nis)


def ref12_chi2_band(dof: int, runs: int, level: float = 0.95) -> tuple[float, float]:
    """Two-sided acceptance band for the average of `runs` independent chi2(dof) values."""
    from scipy import stats
    a = (1 - level) / 2
    return stats.chi2.ppf(a, dof * runs) / runs, stats.chi2.ppf(1 - a, dof * runs) / runs


class Ref12SPRT(course.Test):
    """Wald's SPRT for a Bernoulli probability, H0: p = p0 against H1: p = p1 (> p0)."""

    def __init__(self, p0, p1, alpha, beta):
        self.p0, self.p1, self.alpha, self.beta = p0, p1, alpha, beta
        self.up, self.down = math.log(p1 / p0), math.log((1 - p1) / (1 - p0))
        self.lower = math.log(beta / (1 - alpha))
        self.upper = self.threshold(alpha)

    def statistic(self, data) -> float:
        k = int(np.sum(data))
        return k * self.up + (len(data) - k) * self.down

    def threshold(self, p_fa: float) -> float:
        return math.log((1 - self.beta) / p_fa)

    def run(self, data):
        """(decision, n): 1 = accept H1, 0 = accept H0, None = no decision in the data given."""
        s = 0.0
        for i, x in enumerate(data, 1):
            s += self.up if x else self.down
            if s >= self.upper:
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
        """Exact P(accept H1), E[N] and P(N > nmax), by propagating the law of the up-count k."""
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


def ref12_repeated_test_size(n_max: int, z_crit: float) -> float:
    """Exact P(some n <= n_max has (k - n/2)/sqrt(n/4) > z_crit) for fair coin flips."""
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


def ref12_bloch_log_likelihood(theta, phi, counts, shots):
    """Log-likelihood of pure states (theta, phi) for up-counts along x, y, z (Born: p = (1 + r.n)/2)."""
    r = (np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta))
    out = 0.0
    for ri, k, n in zip(r, counts, shots):
        p = np.clip((1 + ri) / 2, 1e-300, 1.0)
        q = np.clip((1 - ri) / 2, 1e-300, 1.0)
        out = out + k * np.log(p) + (n - k) * np.log(q)
    return out


def chapter_12():
    from scipy import linalg, stats

    # --- (a) the tracked aircraft: Kalman filter = batch Gaussian conditioning (seed 1201)
    T, q, sr, K = 1.0, 1.0, 50.0, 100
    F, H, Q, R = course.cv_model(T, q, sr)
    rng = np.random.default_rng(1201)
    P0 = np.diag([500.0**2, 50.0**2])
    x_true = np.array([50_000.0, -150.0])
    m0 = x_true + np.linalg.cholesky(P0) @ rng.standard_normal(2)
    lq = np.linalg.cholesky(Q)
    xs_true, zs = [], []
    x = x_true.copy()
    for _ in range(K):
        x = F @ x + lq @ rng.standard_normal(2)
        xs_true.append(x)
        zs.append(x[0] + sr * rng.standard_normal())
    xs_true, zs = np.array(xs_true), np.array(zs)
    kf = course.KalmanFilter1D(F, H, Q, R, m0, P0)
    xh, ph, nis = kf.fit(zs)
    print("  aircraft: x0 = (50 km, -150 m/s), T = 1 s, sigma_r = 50 m, q = 1 m^2/s^3, 100 scans (seed 1201)")
    print(f"  prior mean ({m0[0]:.1f} m, {m0[1]:.2f} m/s), sd (500 m, 50 m/s); after scan 100: "
          f"estimate ({xh[-1, 0]:.1f} m, {xh[-1, 1]:.2f} m/s), truth ({xs_true[-1, 0]:.1f} m, {xs_true[-1, 1]:.2f} m/s)")
    # batch: the joint Gaussian of (x_1..x_K, z_1..z_K), conditioned in one solve
    covs, means = [], []
    m, P = m0.copy(), P0.copy()
    for _ in range(K):
        m, P = F @ m, F @ P @ F.T + Q
        means.append(m)
        covs.append(P)
    fp = [np.eye(2)]
    for _ in range(K):
        fp.append(F @ fp[-1])
    czz = np.empty((K, K))
    cxz = np.empty((2, K))
    for i in range(K):
        for j in range(i, K):
            c = (fp[j - i] @ covs[i])[0, 0]              # Cov(x_j, x_i)[0, 0], j >= i
            czz[i, j] = czz[j, i] = c
        for i2 in range(K):
            cxz[:, i2] = (fp[K - 1 - i2] @ covs[i2])[:, 0]  # Cov(x_K, x_i2) H^T
    czz += sr**2 * np.eye(K)
    zm = np.array([mm[0] for mm in means])
    gain = np.linalg.solve(czz, cxz.T).T
    xb = means[-1] + gain @ (zs - zm)
    pb = covs[-1] - gain @ cxz.T
    print(f"  batch conditioning of the 102-dimensional joint Gaussian (x_100, z_1..z_100): ({xb[0]:.1f} m, {xb[1]:.2f} m/s)")
    check_close("Kalman position at scan 100 = batch posterior mean (1e-6 m)", float(xh[-1, 0]), float(xb[0]), 1e-6, 12)
    check_close("Kalman velocity at scan 100 = batch posterior mean (1e-8 m/s)", float(xh[-1, 1]), float(xb[1]), 1e-8, 12)
    check("Kalman P at scan 100 = batch posterior covariance (1e-9 relative)",
          np.max(np.abs(ph[-1] - pb) / np.abs(pb)) < 1e-9)
    # steady state
    pinf = linalg.solve_discrete_are(F.T, H.T, Q, R)
    kinf = pinf @ H.T / (pinf[0, 0] + sr**2)
    pupd = (np.eye(2) - kinf @ H) @ pinf
    print(f"  steady state (DARE): gains alpha = {kinf[0, 0]:.4f}, beta = T K2 = {kinf[1, 0]:.4f}; "
          f"filtered sd {math.sqrt(pupd[0, 0]):.2f} m, {math.sqrt(pupd[1, 1]):.3f} m/s (measurement 50 m)")
    check("P after 100 scans = DARE steady state (1e-6 relative)", np.max(np.abs(ph[-1] - pupd) / np.abs(pupd)) < 1e-6)
    check_close("steady filtered position variance = alpha sigma_r^2", float(pupd[0, 0]), kinf[0, 0] * sr**2,
                1e-6 * pupd[0, 0], 10)

    # --- (b) consistency: NEES and NIS over 500 Monte Carlo runs, right and wrong q (seed 1202)
    M = 500

    def monte_carlo(qf, seed):
        _, _, Qf, _ = course.cv_model(T, qf, sr)
        g = np.random.default_rng(seed)
        xt = np.tile(x_true, (M, 1))
        xe = xt + g.standard_normal((M, 2)) @ np.linalg.cholesky(P0).T
        Pf, Pt = P0.copy(), P0.copy()
        nis_sum = np.zeros(M)
        for _ in range(K):
            xt = xt @ F.T + g.standard_normal((M, 2)) @ lq.T
            z = xt[:, 0] + sr * g.standard_normal(M)
            xe, Pf = xe @ F.T, F @ Pf @ F.T + Qf
            Pt = F @ Pt @ F.T + Q
            S = Pf[0, 0] + sr**2
            Kg = Pf[:, 0] / S
            nu = z - xe[:, 0]
            nis_sum += nu**2 / S
            xe = xe + np.outer(nu, Kg)
            ikh = np.eye(2) - np.outer(Kg, [1.0, 0.0])
            Pf = ikh @ Pf @ ikh.T + sr**2 * np.outer(Kg, Kg)
            Pt = ikh @ Pt @ ikh.T + sr**2 * np.outer(Kg, Kg)
        e = xt - xe
        nees = np.einsum("ri,ij,rj->r", e, np.linalg.inv(Pf), e)
        return nees, nis_sum / K, Pf, Pt

    lo2, hi2 = course.chi2_band(2, M)
    lo1, hi1 = course.chi2_band(K, 1)
    lo1, hi1 = lo1 / K, hi1 / K
    print(f"  {M} runs: 95 % band for the run-averaged NEES (2 dof) [{lo2:.3f}, {hi2:.3f}]; "
          f"for one run's time-averaged NIS (100 scans) [{lo1:.3f}, {hi1:.3f}]")
    print("    filter q   mean NEES  expected  verdict   NIS rejected  filter sd(pos)  true sd(pos)")
    res = {}
    for qf, seed in ((1.0, 1202), (0.01, 1203), (100.0, 1204)):
        nees, nisr, Pf, Pt = monte_carlo(qf, seed)
        exp_nees = float(np.trace(np.linalg.solve(Pf, Pt)))
        rej = float(np.mean((nisr < lo1) | (nisr > hi1)))
        verdict = "pass" if lo2 <= nees.mean() <= hi2 else "FAIL"
        print(f"    {qf:8.2f}  {nees.mean():9.3f}  {exp_nees:8.3f}   {verdict:7s}  {rej:12.3f}  "
              f"{math.sqrt(Pf[0, 0]):12.2f} m  {math.sqrt(Pt[0, 0]):10.2f} m")
        res[qf] = (nees, exp_nees, rej, verdict)
        se = float(nees.std(ddof=1) / math.sqrt(M))
        check_close(f"q_f = {qf}: mean NEES vs tr(P_f^-1 P_true) (3 s.e.)", float(nees.mean()), exp_nees, 3 * se, 6)
    check("matched filter: E[NEES] = 2 exactly, and the NEES test passes",
          abs(res[1.0][1] - 2) < 1e-9 and res[1.0][3] == "pass")
    check_close("matched filter: NIS test rejects 5 % of runs (3 binomial s.e.)", res[1.0][2], 0.05,
                3 * math.sqrt(0.05 * 0.95 / M), 4)
    check("q_f = 0.01 (overconfident) and q_f = 100 (underconfident) both fail the NEES test",
          res[0.01][3] == "FAIL" and res[100.0][3] == "FAIL")

    # --- (c) Wald's SPRT: is the qubit p_z = 0.75 or a failed preparation p = 0.5? (seed 1205)
    sp = course.SPRT(0.5, 0.75, 0.01, 0.01)
    pa0, en0, left0 = sp.exact(0.5)
    pa1, en1, left1 = sp.exact(0.75)
    pam, enm, _ = sp.exact(0.625)
    print(f"  SPRT H0: p = 0.5, H1: p = 0.75, nominal alpha = beta = 0.01: log thresholds "
          f"[{sp.lower:.4f}, {sp.upper:.4f}], steps +{sp.up:.4f} / {sp.down:.4f}")
    print(f"  exact: alpha = {pa0:.5f}, beta = {1 - pa1:.5f}; E0[N] = {en0:.2f} (Wald {sp.wald_asn(0.5):.2f}), "
          f"E1[N] = {en1:.2f} (Wald {sp.wald_asn(0.75):.2f}); E[N] at p = 0.625: {enm:.2f}")
    nfix = next(n for n in range(10, 400)
                if any(stats.binom.sf(c - 1, n, 0.5) <= 0.01 and stats.binom.cdf(c - 1, n, 0.75) <= 0.01
                       for c in range(n + 1)))
    print(f"  smallest fixed-n test with alpha, beta <= 0.01: n = {nfix}")
    check("exact error rates are below Wald's nominal 0.01 (overshoot)", pa0 < 0.01 and 1 - pa1 < 0.01)
    check("Wald's inequalities: alpha' <= alpha/(1 - beta) and alpha' + beta' <= alpha + beta",
          pa0 <= 0.01 / 0.99 and pa0 + 1 - pa1 <= 0.02)
    check("truncation at n = 3000 leaves < 1e-15 undecided", left0 < 1e-15 and left1 < 1e-15)
    check("E[N] is largest between the hypotheses", enm > max(en0, en1))
    reps, nmax = 10000, 400
    g = np.random.default_rng(1205)
    for p_true, en_ex, pa_ex in ((0.75, en1, pa1), (0.5, en0, pa0)):
        x = g.random((reps, nmax)) < p_true
        kk = np.cumsum(x, axis=1)
        nn = np.arange(1, nmax + 1)
        s = kk * sp.up + (nn - kk) * sp.down
        cross = (s >= sp.upper) | (s <= sp.lower)
        first = np.argmax(cross, axis=1)
        dec = s[np.arange(reps), first] >= sp.upper
        nst = first + 1
        se_n = nst.std(ddof=1) / math.sqrt(reps)
        print(f"  {reps} runs at p = {p_true}: mean N = {nst.mean():.2f} +- {se_n:.2f} (exact {en_ex:.2f}), "
              f"P(accept H1) = {dec.mean():.4f} (exact {pa_ex:.4f}), max N {nst.max()}")
        check(f"p = {p_true}: every run stopped within {nmax} shots", bool(np.all(cross.any(axis=1))))
        check_close(f"p = {p_true}: mean N vs exact (3 s.e.)", float(nst.mean()), en_ex, 3 * se_n, 6)
        check_close(f"p = {p_true}: P(accept H1) vs exact (3 binomial s.e.)", float(dec.mean()), pa_ex,
                    3 * math.sqrt(pa_ex * (1 - pa_ex) / reps), 4)
    dec_q, n_q = sp.run(np.random.default_rng(1206).random(1000) < 0.75)
    print(f"  the qubit stream (seed 1206): decision {'H1 (p = 0.75)' if dec_q == 1 else 'H0'} after {n_q} shots")
    check("the qubit run decides H1 before the fixed-n test would", dec_q == 1 and n_q < nfix)

    # --- (d) peeking: a fixed-n z test repeated after every shot (exact law of k, and Monte Carlo)
    zc, nlim = stats.norm.isf(0.01), 1000
    hit = course.repeated_test_size(nlim, zc)
    xs_ = np.random.default_rng(1207).random((4000, nlim)) < 0.5
    zz = (np.cumsum(xs_, axis=1) - np.arange(1, nlim + 1) / 2) / np.sqrt(np.arange(1, nlim + 1) / 4)
    mc_hit = float(np.mean((zz > zc).any(axis=1)))
    print(f"  one-sided z test at alpha = 0.01, H0 true (p = 0.5), checked after every shot up to {nlim}: "
          f"P(reject) = {hit:.4f} exact, {mc_hit:.4f} Monte Carlo (4000 runs, seed 1207)")
    check_close("optional stopping: Monte Carlo vs exact (3 binomial s.e.)", mc_hit, hit,
                3 * math.sqrt(hit * (1 - hit) / 4000), 4)
    check("peeking multiplies the false-alarm rate by more than 5", hit > 0.05)

    # --- (e) sequential Bayes on the qubit: 300 shots each along x, y, z, cyclically (seed 1208)
    pr = {"x": (1 + math.sin(math.pi / 3)) / 2, "y": 0.5, "z": (1 + math.cos(math.pi / 3)) / 2}
    g = np.random.default_rng(1208)
    order = ["x", "y", "z"] * 300
    outs = [bool(g.random() < pr[a]) for a in order]
    counts = [sum(o for a, o in zip(order, outs) if a == ax) for ax in "xyz"]
    tc = (np.arange(60) + 0.5) * np.pi / 60
    pc = (np.arange(120) + 0.5) * 2 * np.pi / 120
    TT, PP = np.meshgrid(tc, pc, indexing="ij")
    rv = {"x": np.sin(TT) * np.cos(PP), "y": np.sin(TT) * np.sin(PP), "z": np.cos(TT)}
    post = np.sin(TT).copy()                               # uniform (Haar) prior on the Bloch sphere
    post /= post.sum()
    for a, o in zip(order, outs):
        post *= (1 + rv[a]) / 2 if o else (1 - rv[a]) / 2
        post /= post.sum()
    lb = course.bloch_log_likelihood(TT, PP, counts, [300] * 3) + np.log(np.sin(TT))
    batch = np.exp(lb - lb.max())
    batch /= batch.sum()
    check("900 one-shot updates on a 60 x 120 grid = one batch update from (k_x, k_y, k_z) (1e-12)",
          np.max(np.abs(post - batch)) < 1e-12)
    tf = (np.arange(900) + 0.5) * np.pi / 900
    pf = (np.arange(1800) + 0.5) * 2 * np.pi / 1800 - np.pi
    TF, PF = np.meshgrid(tf, pf, indexing="ij")
    lf = course.bloch_log_likelihood(TF, PF, counts, [300] * 3) + np.log(np.sin(TF))
    w = np.exp(lf - lf.max())
    w /= w.sum()
    rm = np.array([np.sum(w * np.sin(TF) * np.cos(PF)), np.sum(w * np.sin(TF) * np.sin(PF)), np.sum(w * np.cos(TF))])
    th_m, ph_m = float(np.sum(w * TF)), float(np.sum(w * PF))
    sd_t = math.sqrt(float(np.sum(w * (TF - th_m) ** 2)))
    sd_p = math.sqrt(float(np.sum(w * (PF - ph_m) ** 2)))
    r_li = np.array([2 * c / 300 - 1 for c in counts])
    print(f"  qubit, seed 1208: k = (x {counts[0]}, y {counts[1]}, z {counts[2]}) of 300 each")
    print(f"  posterior mean Bloch vector ({rm[0]:.4f}, {rm[1]:.4f}, {rm[2]:.4f}), |r| = {np.linalg.norm(rm):.4f}; "
          f"linear inversion |r| = {np.linalg.norm(r_li):.4f}")
    print(f"  posterior sd: theta {sd_t:.4f} rad (Fisher 1/sqrt(600) = {1 / math.sqrt(600):.4f}), "
          f"phi {sd_p:.4f} rad (1/sqrt(300 sin^2 theta) = {1 / math.sqrt(225):.4f})")
    check("the posterior mean is a physical state: |r| <= 1", np.linalg.norm(rm) <= 1.0)
    # exact probability that linear inversion of 3 x 300 shots of this pure state gives |r| > 1
    kv = np.arange(301)
    bx, by, bz = (stats.binom.pmf(kv, 300, pr[a]) for a in "xyz")
    r2 = (2 * kv / 300 - 1) ** 2
    p_unphys = float(sum(bx[i] * np.sum(np.outer(by, bz)[r2[i] + r2[:, None] + r2[None, :] > 1.0])
                         for i in range(301)))
    p_norm = float(stats.norm.sf(-(2 / 300) / (2 * math.sqrt(0.375 / 300))))
    print(f"  over all experiments, linear inversion is unphysical (|r| > 1) with probability {p_unphys:.4f} "
          f"(Gaussian approximation {p_norm:.4f})")
    check_close("P(|r_LI| > 1) exact vs Gaussian approximation (0.02)", p_unphys, p_norm, 0.02, 4)
    check("linear inversion is unphysical in more than half of all experiments", p_unphys > 0.5)
    check_close("posterior sd(theta) vs Fisher (10 %)", sd_t, 1 / math.sqrt(600), 0.1 / math.sqrt(600), 4)
    check_close("posterior sd(phi) vs Fisher (10 %)", sd_p, 1 / 15, 0.1 / 15, 4)
    check("the true Bloch vector is within 3 posterior sd in both angles",
          abs(th_m - math.pi / 3) < 3 * sd_t and abs(ph_m) < 3 * sd_p)

    exercise_answers()
    # 1. Kalman with one measurement: the posterior variance
    pp = 1 / (1 / 500.0**2 + 1 / 50.0**2)
    print(f"  1. prior sd 500 m, one 50 m measurement: posterior sd {math.sqrt(pp):.3f} m")
    k1 = course.KalmanFilter1D(np.eye(2), H, np.zeros((2, 2)), R, [0.0, 0.0], P0)
    k1.update(0.0)
    check_close("1. Kalman update = 1/(1/500^2 + 1/50^2)", float(k1.P[0, 0]), pp, 1e-6)
    # 2. Wald's ASN at p0 and p1 for alpha = beta = 0.001
    sp3 = course.SPRT(0.5, 0.75, 0.001, 0.001)
    ez0 = 0.5 * math.log(1.5) + 0.5 * math.log(0.5)
    print(f"  2. alpha = beta = 0.001: E0[z] = {ez0:.4f}, a = -b = ln 999 = {sp3.upper:.3f}; Wald E0[N] = "
          f"{sp3.wald_asn(0.5):.2f}, E1[N] = {sp3.wald_asn(0.75):.2f} (alpha = beta = 0.01: {sp.wald_asn(0.5):.2f}, "
          f"{sp.wald_asn(0.75):.2f})")
    check_close("2. E0[N] = ((1 - alpha) ln(beta/(1 - alpha)) + alpha ln((1 - beta)/alpha))/E0[z]", sp3.wald_asn(0.5),
                (0.999 * math.log(0.001 / 0.999) + 0.001 * math.log(0.999 / 0.001)) / ez0, 1e-10)
    # 4. the NIS band for one run of 100 scans, against the normal approximation
    print(f"  4. 95 % band for the 100-scan time-averaged NIS: [{lo1:.4f}, {hi1:.4f}]; "
          f"normal approximation 1 -+ 1.96 sqrt(2/100) = [{1 - 1.96 * math.sqrt(0.02):.4f}, {1 + 1.96 * math.sqrt(0.02):.4f}]")
    check_close("4. upper edge vs the normal approximation (0.02)", hi1, 1 + 1.96 * math.sqrt(0.02), 0.02, 4)
    # 5. peeking up to 100 shots
    h100 = course.repeated_test_size(100, zc)
    print(f"  5. checked after every shot up to 100: P(reject) = {h100:.4f}")
    check("5. P(reject) grows with the horizon: 0.01 < P(100) < P(1000)", 0.01 < h100 < hit)

    course_vs_reference()
    agree("cv_model (q = 1, 0.01, 100)", [course.cv_model(T, qq, sr) for qq in (1.0, 0.01, 100.0)],
          [ref12_cv_model(T, qq, sr) for qq in (1.0, 0.01, 100.0)])
    agree("KalmanFilter1D.fit: states, covariances, NIS over the 100 scans of seed 1201", (xh, ph, nis),
          Ref12KalmanFilter1D(F, H, Q, R, m0, P0).fit(zs))
    k1r = Ref12KalmanFilter1D(np.eye(2), H, np.zeros((2, 2)), R, [0.0, 0.0], P0)
    agree("KalmanFilter1D.update (one 50 m measurement): innovation, S, x, P",
          (course.KalmanFilter1D(np.eye(2), H, np.zeros((2, 2)), R, [0.0, 0.0], P0).update(0.0), k1.x, k1.P),
          (k1r.update(0.0), k1r.x, k1r.P))
    agree("chi2_band (2 dof x 500 runs; 100 dof x 1 run; level 0.99)",
          (course.chi2_band(2, M), course.chi2_band(K, 1), course.chi2_band(2, M, 0.99)),
          (ref12_chi2_band(2, M), ref12_chi2_band(K, 1), ref12_chi2_band(2, M, 0.99)))
    sr12 = Ref12SPRT(0.5, 0.75, 0.01, 0.01)
    stream = np.random.default_rng(1206).random(1000) < 0.75
    agree("SPRT: thresholds, steps, statistic, run (seed 1206), wald_asn",
          (sp.lower, sp.upper, sp.up, sp.down, sp.statistic(stream[:50]), sp.run(stream), sp.wald_asn(0.5), sp.wald_asn(0.75),
           sp3.wald_asn(0.5)),
          (sr12.lower, sr12.upper, sr12.up, sr12.down, sr12.statistic(stream[:50]), sr12.run(stream), sr12.wald_asn(0.5),
           sr12.wald_asn(0.75), Ref12SPRT(0.5, 0.75, 0.001, 0.001).wald_asn(0.5)))
    agree("SPRT.exact at p = 0.75", (pa1, en1, left1), sr12.exact(0.75))
    check("statkit SPRT.decide is the sequential decision (12 ups then 5 downs: H1 at shot 12)",
          sp.decide([1] * 12 + [0] * 5) and sp.run([1] * 12 + [0] * 5) == (1, 12) and not sp.decide([0] * 20))
    agree("repeated_test_size (horizons 100 and 1000)", (h100, hit),
          (ref12_repeated_test_size(100, zc), ref12_repeated_test_size(nlim, zc)))
    agree("bloch_log_likelihood (60 x 120 grid, seed 1208 counts)", course.bloch_log_likelihood(TT, PP, counts, [300] * 3),
          ref12_bloch_log_likelihood(TT, PP, counts, [300] * 3))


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
