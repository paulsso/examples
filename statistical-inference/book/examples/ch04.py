"""ch04.py - the worked examples of Chapter 4, Monte Carlo and Sampling.

Prints the output quoted in book/04-monte-carlo.md and checks every number
the chapter states against an independent value: a closed form, a
quadrature, a second algorithm, or a seeded Monte Carlo within a stated
number of standard errors. Seeds 401-409 are those of THEORY.md's worked
example; the chapter's own examples use seeds 410-419 and 430-439.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, BELOW, ABOVE, book_finish
import statkit

from scipy import integrate, optimize, stats

T = math.log(1e6)                      # the running threshold: P_fa = e^-T = 1e-6
P = 1e-6
NOISE = statkit.Exponential(1.0)       # square-law noise power, total power 1
ENV = statkit.Rayleigh(1 / math.sqrt(2))   # its envelope, sigma^2 = 1/2 per quadrature


def se_binom(p, n):
    return math.sqrt(p * (1 - p) / n)


def midpoint_1d(n):
    """Midpoint rule with n points for the integral of (pi/2) sin(pi x) on [0, 1]:
    (pi/(2n)) / sin(pi/(2n)) in closed form."""
    h = math.pi / (2 * n)
    return h / math.sin(h)


def rel_var_is(s):
    """Relative variance per sample m2/p^2 - 1 of variance-scaling importance sampling."""
    return statkit.importance_weight_moment(2, s, T) / P**2 - 1


# =============================================================================
# 4.1 The Monte Carlo estimator
# =============================================================================

example("4.1", "The mean envelope as a Monte Carlo average")
n = 10_000
a = statkit.inverse_transform(ENV.ppf, np.random.default_rng(410), n)
i_hat, s_hat = a.mean(), a.std(ddof=1)
i_true = math.sqrt(math.pi) / 2
s_true = math.sqrt(1 - math.pi / 4)
print(f"N = {n} envelopes: I_hat = {i_hat:.5f}, sample sd {s_hat:.5f}, standard error {s_hat / math.sqrt(n):.5f}")
print(f"exact I = sqrt(pi)/2 = {i_true:.5f}, sigma_f = sqrt(1 - pi/4) = {s_true:.5f}")
print(f"95 % interval: [{i_hat - 1.96 * s_hat / math.sqrt(n):.5f}, {i_hat + 1.96 * s_hat / math.sqrt(n):.5f}];"
      f" error in standard errors {(i_hat - i_true) / (s_hat / math.sqrt(n)):+.2f}")
quad_i = integrate.quad(lambda x: x * ENV.pdf(x), 0, np.inf)[0]
CHECK_CLOSE(i_true, quad_i, 1e-10, "E A = sqrt(pi)/2 by quadrature")
CHECK_CLOSE(s_true**2, ENV.var(), 1e-14, "Var A = 1 - pi/4 = (2 - pi/2) sigma^2")
CHECK_CLOSE(i_hat, i_true, 3 * s_true / math.sqrt(n), "MC mean within 3 s.e.")
CHECK_CLOSE(s_hat, s_true, 0.03 * s_true, "sample sd within 3 %")
CHECK(abs(i_hat - i_true) < 1.96 * s_hat / math.sqrt(n), "the 95 % interval covers the truth in this run")

example("4.2", "The error falls as N^(-1/2)")
rng = np.random.default_rng(411)
runs = 400
print(f"{runs} independent runs at each N; sigma_f/sqrt(N) with sigma_f = {s_true:.5f}")
print("      N     rms error   sigma_f/sqrt(N)   ratio   runs whose 95 % interval covers I")
for n in (100, 1000, 10_000, 100_000):
    est = np.empty(runs)
    se = np.empty(runs)
    for r in range(runs):
        x = ENV.ppf(rng.random(n))
        est[r], se[r] = x.mean(), x.std(ddof=1) / math.sqrt(n)
    rms = math.sqrt(np.mean((est - i_true) ** 2))
    cover = int(np.sum(np.abs(est - i_true) < 1.96 * se))
    print(f"{n:7d}    {rms:.6f}     {s_true / math.sqrt(n):.6f}       {rms / (s_true / math.sqrt(n)):.3f}   {cover} of {runs}")
    # rms^2 is a mean of 400 squared errors: relative s.e. of rms about sqrt(2/runs)/2 = 3.5 %
    CHECK_CLOSE(rms / (s_true / math.sqrt(n)), 1.0, 3 * math.sqrt(2 / runs) / 2, f"N = {n}: rms error = sigma/sqrt(N)")
    CHECK_CLOSE(cover / runs, 0.95, 3 * se_binom(0.95, runs) + 0.01, f"N = {n}: coverage 95 %")

example("4.3", "Monte Carlo against the midpoint rule as the dimension grows")
n_pts = 4096
rng = np.random.default_rng(412)
print(f"integral over [0,1]^d of prod (pi/2) sin(pi x_i) = 1, with N = {n_pts} points either way")
print("  d   grid n^d    midpoint error   MC error (one run)   MC sigma_f/sqrt(N)")
crossover = None
for d in (1, 2, 3, 4, 6, 12):
    k = round(n_pts ** (1 / d))
    assert k**d == n_pts
    mid_cf = midpoint_1d(k) ** d - 1
    g = (np.arange(k) + 0.5) / k
    idx = np.indices((k,) * d).reshape(d, -1)
    mid_grid = np.mean(np.prod((math.pi / 2) * np.sin(math.pi * g[idx]), axis=0)) - 1
    x = rng.random((n_pts, d))
    mc_err = np.mean(np.prod((math.pi / 2) * np.sin(math.pi * x), axis=1)) - 1
    sig = math.sqrt((math.pi**2 / 8) ** d - 1)
    print(f"{d:3d}   {k:3d}^{d:<3d}     {mid_cf:13.3e}     {mc_err:+.4f}             {sig / math.sqrt(n_pts):.4f}")
    CHECK_CLOSE(mid_grid, mid_cf, 1e-12 * max(1, abs(mid_cf)) + 1e-14, f"d = {d}: midpoint closed form vs explicit grid")
    CHECK(abs(mc_err) < 4 * sig / math.sqrt(n_pts), "d = %d: MC error within 4 sigma", d)
    if crossover is None and mid_cf > sig / math.sqrt(n_pts):
        crossover = d
print(f"first dimension where the midpoint error exceeds the MC standard error: d = {crossover}")
CHECK(crossover == 4, "crossover at d = 4, where N^(-2/d) = N^(-1/2)")
CHECK_CLOSE(midpoint_1d(4), 1.0261721, 1e-7, "4-point midpoint value")

example("4.4", "A false-alarm probability of 1 % by counting")
t2 = math.log(100.0)
n = 10_000
x = statkit.inverse_transform(NOISE.ppf, np.random.default_rng(413), n)
hits = int(np.count_nonzero(x > t2))
p_hat = hits / n
delta = math.sqrt((1 - 0.01) / (n * 0.01))
print(f"T = ln 100 = {t2:.4f}, N = {n}: {hits} crossings, P_hat = {p_hat:.4f} +- {se_binom(p_hat, n):.4f}")
print(f"exact P = e^-T = {math.exp(-t2):.4f}; relative error delta = sqrt((1 - p)/(N p)) = {delta:.4f}")
CHECK_CLOSE(math.exp(-t2), NOISE.sf(t2), 1e-15, "e^-T = sf(T)")
CHECK_CLOSE(p_hat, 0.01, 3 * se_binom(0.01, n), "P_hat within 3 s.e.")
CHECK_CLOSE(delta, math.sqrt(0.99) / 10, 1e-12, "delta = sqrt(0.99)/10")

example("4.5", "The cost of a rare event")
print("     p      N for 10 % (exact)   N for 1 % (exact)   1/(p delta^2) at 10 %")
for p in (1e-2, 1e-4, 1e-6, 1e-9):
    n10, n1 = (1 - p) / (p * 0.01), (1 - p) / (p * 1e-4)
    print(f"  {p:.0e}     {n10:15.0f}     {n1:15.0f}       {1 / (p * 0.01):.0e}")
    CHECK_CLOSE(n10, 1 / (p * 0.01) - 100, 1e-9, f"p = {p}: (1-p)/(p delta^2) = 1/(p delta^2) - 1/delta^2")
    # check by the binomial: relative s.e. at that N is exactly 10 %
    CHECK_CLOSE(se_binom(p, n10) / p, 0.1, 1e-12, f"p = {p}: binomial relative s.e. at N")

# =============================================================================
# 4.2 Making random numbers with a given law
# =============================================================================

example("4.6", "Noise power and envelope from one set of uniforms")
rng = np.random.default_rng(401)
n = 100_000
u = rng.random(n)
pw, env = NOISE.ppf(u), ENV.ppf(u)
print(f"{n} uniforms (seed 401) -> power -ln(1-U): mean {pw.mean():.4f}, var {pw.var(ddof=1):.4f}")
print(f"                          envelope sqrt(-ln(1-U)): mean {env.mean():.4f} (exact sqrt(pi)/2 = {i_true:.4f})")
print(f"max |envelope - sqrt(power)| {BELOW(np.max(np.abs(env - np.sqrt(pw))), 1e-14, 'envelope = sqrt(power)')}")
CHECK_CLOSE(pw.mean(), 1.0, 3 / math.sqrt(n), "power mean = 1 (3 s.e.)")
CHECK_CLOSE(pw.var(ddof=1), 1.0, 3 * math.sqrt(8 / n), "power variance = 1 (3 s.e., (mu4 - 1)/n = 8/n)")
CHECK_CLOSE(env.mean(), i_true, 3 * s_true / math.sqrt(n), "envelope mean (3 s.e.)")
CHECK(np.max(np.abs(env - np.sqrt(pw))) < 1e-12, "envelope = sqrt(power) to rounding")
CHECK(statkit.ks_statistic(pw, NOISE.cdf) < statkit.dkw_epsilon(n, 0.999), "KS of power inside DKW 99.9 %")

example("4.7", "Why -ln(1 - U) and not -ln U")
u_max = 1 - 2.0**-53
print(f"NumPy uniforms are k/2^53, k = 0 ... 2^53 - 1: smallest U = 0, largest U = 1 - 2^-53")
with np.errstate(divide="ignore"):
    print(f"U = 0:           -ln(1 - U) = {float(NOISE.ppf(0.0)):.4f}      -ln U = {float(-np.log(0.0))}")
xmax = float(NOISE.ppf(u_max))
print(f"U = 1 - 2^-53:   -ln(1 - U) = {xmax:.4f} = 53 ln 2;  P(X > {xmax:.4f}) = {math.exp(-xmax):.3e} = 2^-53")
print(f"largest envelope sqrt({xmax:.4f}) = {math.sqrt(xmax):.4f}, i.e. {10 * math.log10(xmax):.2f} dB above the mean power")
CHECK(float(NOISE.ppf(0.0)) == 0.0, "U = 0 maps to power 0")
CHECK_CLOSE(xmax, 53 * math.log(2), 1e-12, "largest power = 53 ln 2")
CHECK_CLOSE(math.exp(-xmax), 2.0**-53, 1e-28, "its tail probability = 2^-53")
CHECK(1 - u_max == 2.0**-53, "1 - U is exact for U = 1 - 2^-53")
uu = np.random.default_rng(401).random(1000)
CHECK(np.all(np.ldexp(np.floor(np.ldexp(uu, 53)), -53) == uu), "uniforms are multiples of 2^-53")
CHECK(np.all((1 - uu) + uu == 1.0) and np.all(np.ldexp(1 - uu, 53) == np.floor(np.ldexp(1 - uu, 53))),
      "1 - U is computed exactly for NumPy's uniforms")

example("4.8", "Weibull clutter by inverse transform")
c_w = 1.5
wb = statkit.Weibull(c_w, 1.0)
n = 100_000
amp = statkit.inverse_transform(wb.ppf, np.random.default_rng(414), n)
p3 = float(wb.sf(3.0))
f3 = float(np.mean(amp > 3.0))
ray_from_same = statkit.Weibull(2.0, 1.0).ppf(np.random.default_rng(414).random(n))
env_same = ENV.ppf(np.random.default_rng(414).random(n))
print(f"Weibull shape c = {c_w}, scale b = 1: A = b(-ln(1 - U))^(1/c), N = {n} (seed 414)")
print(f"mean {amp.mean():.4f} (exact b Gamma(1 + 1/c) = {wb.mean():.4f}); P(A > 3): {f3:.5f} (exact e^(-3^1.5) = {p3:.5f})")
print(f"Rayleigh envelope with the same uniforms (shape 2): mean difference {BELOW(np.mean(np.abs(ray_from_same - env_same)), 1e-14, 'Rayleigh = Weibull shape 2')}")
print(f"KS distance from the Weibull cdf {statkit.ks_statistic(amp, wb.cdf):.4f} (DKW 99.9 % radius {statkit.dkw_epsilon(n, 0.999):.4f})")
CHECK_CLOSE(wb.mean(), integrate.quad(lambda x: x * wb.pdf(x), 0, np.inf)[0], 1e-9, "Weibull mean by quadrature")
CHECK_CLOSE(amp.mean(), wb.mean(), 3 * math.sqrt(wb.var() / n), "sample mean (3 s.e.)")
CHECK_CLOSE(f3, p3, 3 * se_binom(p3, n), "P(A > 3) (3 s.e.)")
CHECK_CLOSE(p3, math.exp(-3**1.5), 1e-15, "e^(-3^1.5)")
CHECK(np.max(np.abs(ray_from_same - env_same)) < 1e-12, "Weibull(2, 1) = Rayleigh(1/sqrt 2), draw by draw")
CHECK(statkit.ks_statistic(amp, wb.cdf) < statkit.dkw_epsilon(n, 0.999), "KS inside DKW")
CHECK_CLOSE(p3 / math.exp(-9), 44.9, 0.05, "Weibull tail at 3 is 45 times the Rayleigh tail e^-9")

example("4.9", "Born outcomes by discrete inverse transform")
rng = np.random.default_rng(402)
shots = 1000
r_bloch = [math.sin(math.pi / 3), 0.0, math.cos(math.pi / 3)]
print(f"Bloch vector r = (sin 60 deg, 0, cos 60 deg); {shots} shots per axis (seed 402); up when U < p_up")
for axis, vec, p_up in (("z", [0, 0, 1], 0.75), ("x", [1, 0, 0], (1 + math.sqrt(3) / 2) / 2), ("y", [0, 1, 0], 0.5)):
    born = statkit.BornOutcomes(r_bloch, vec)
    k_up = int(np.sum(born.sample(rng, shots) == 1))
    se = se_binom(p_up, shots)
    print(f"  {axis}: p_up = {born.p:.7f}, {k_up} up, fraction {k_up / shots:.3f} +- {se:.4f}")
    CHECK_CLOSE(born.p, p_up, 1e-15, f"{axis}: p_up = (1 + r.n)/2")
    CHECK_CLOSE(k_up / shots, p_up, 2 * se, f"{axis}: fraction within 2 s.e.")

example("4.10", "Receiver noise by Box-Muller")
rng = np.random.default_rng(403)
n = 100_000
i_, q_ = statkit.box_muller(rng, n, sigma=1 / math.sqrt(2))
p_bm = i_**2 + q_**2
d_ks = statkit.ks_statistic(p_bm, NOISE.cdf)
eps = statkit.dkw_epsilon(n, 0.999)
print(f"N = {n} (seed 403), sigma^2 = 1/2 per quadrature")
print(f"var I {i_.var():.4f}, var Q {q_.var():.4f}, corr(I, Q) {np.corrcoef(i_, q_)[0, 1]:+.4f}, mean |z|^2 {p_bm.mean():.4f}")
print(f"KS distance of |z|^2 from Exp(1): {d_ks:.4f} (DKW radius at 99.9 %: {eps:.4f})")
print(f"KS distance of I from N(0, 1/2): {statkit.ks_statistic(i_, stats.norm(scale=math.sqrt(0.5)).cdf):.4f}")
CHECK_CLOSE(i_.var(), 0.5, 3 * math.sqrt(2 * 0.25 / n), "var I (3 s.e.)")
CHECK_CLOSE(q_.var(), 0.5, 3 * math.sqrt(2 * 0.25 / n), "var Q (3 s.e.)")
CHECK_CLOSE(np.corrcoef(i_, q_)[0, 1], 0.0, 3 / math.sqrt(n), "corr(I, Q) = 0 (3 s.e.)")
CHECK_CLOSE(p_bm.mean(), 1.0, 3 / math.sqrt(n), "mean power (3 s.e.)")
CHECK(d_ks < eps, "KS of |z|^2 inside DKW")
CHECK(statkit.ks_statistic(i_, stats.norm(scale=math.sqrt(0.5)).cdf) < eps, "KS of I inside DKW")
CHECK_CLOSE(stats.kstest(p_bm, NOISE.cdf).statistic, d_ks, 1e-12, "KS distance vs scipy.stats.kstest")

example("4.11", "The Box-Muller radius is the envelope")
u1 = np.random.default_rng(403).random(n)       # box_muller's first n uniforms
u2 = np.random.default_rng(403).random(2 * n)[n:]
rad = np.sqrt(p_bm)
ph = np.angle(i_ + 1j * q_)
quad_counts = np.histogram(ph, bins=[-math.pi, -math.pi / 2, 0, math.pi / 2, math.pi])[0]
print(f"max relative difference |z|^2 vs -ln(1 - U1):   {BELOW(np.max(np.abs(p_bm - NOISE.ppf(u1)) / p_bm), 1e-13, '|z|^2 = -ln(1-U1)')}")
print(f"max relative difference |z| vs Rayleigh ppf(U1): {BELOW(np.max(np.abs(rad - ENV.ppf(u1)) / rad), 1e-13, '|z| = Rayleigh ppf')}")
print(f"phase quadrant counts: {' '.join(map(str, quad_counts))} (expected {n // 4} +- {math.sqrt(n * 0.25 * 0.75):.0f})")
print(f"|mean of e^(i phase)| = {abs(np.mean(np.exp(1j * ph))):.4f} (s.e. {1 / math.sqrt(2 * n):.4f})")
CHECK(np.max(np.abs(p_bm - NOISE.ppf(u1)) / p_bm) < 1e-12, "|z|^2 = -ln(1 - U1)")
CHECK(np.max(np.abs(rad - ENV.ppf(u1)) / rad) < 1e-12, "|z| = Rayleigh envelope of U1")
CHECK(np.max(np.abs(np.mod(ph / (2 * math.pi), 1.0) - u2) % 1.0 * (1 - np.abs(np.mod(ph / (2 * math.pi), 1.0) - u2) % 1.0)) < 1e-9,
      "phase = 2 pi U2 (mod 2 pi)")
for c in quad_counts:
    CHECK_CLOSE(c, n / 4, 3.5 * math.sqrt(n * 0.25 * 0.75), "quadrant count (3.5 s.e.)")
CHECK(abs(np.mean(np.exp(1j * ph))) < 3 / math.sqrt(n), "mean phasor within 3 s.e. of 0")

example("4.12", "Positions in the infinite well by rejection")
rng = np.random.default_rng(404)
born_density = lambda x: 2 * np.sin(np.pi * x) ** 2
n_prop = 200_000
xs, acc = statkit.rejection_sample(born_density, lambda r, m: r.random(m), lambda x: np.ones_like(x), 2.0, rng, n_prop)
x2_exact = 1 / 3 - 1 / (2 * math.pi**2)
var_exact = 1 / 12 - 1 / (2 * math.pi**2)
na = len(xs)
mom4 = integrate.quad(lambda x: x**4 * born_density(x), 0, 1, epsabs=1e-14)[0]
mu4c = integrate.quad(lambda x: (x - 0.5) ** 4 * born_density(x), 0, 1, epsabs=1e-14)[0]
print(f"{n_prop} uniform proposals (seed 404), envelope M = 2: accepted {na}, acceptance {acc:.4f}")
print(f"<x> = {xs.mean():.4f}, <x^2> = {np.mean(xs**2):.5f} (exact {x2_exact:.5f})")
print(f"Delta x = {xs.std(ddof=1):.4f} (exact sqrt(1/12 - 1/(2 pi^2)) = {math.sqrt(var_exact):.4f}; uniform 1/sqrt(12) = {1 / math.sqrt(12):.4f})")
CHECK_CLOSE(acc, 0.5, 3 * se_binom(0.5, n_prop), "acceptance = 1/M (3 s.e.)")
CHECK_CLOSE(xs.mean(), 0.5, 3 * math.sqrt(var_exact / na), "<x> = 1/2 (3 s.e.)")
CHECK_CLOSE(x2_exact, integrate.quad(lambda x: x**2 * born_density(x), 0, 1, epsabs=1e-14)[0], 1e-13, "<x^2> closed form vs quadrature")
CHECK_CLOSE(np.mean(xs**2), x2_exact, 3 * math.sqrt((mom4 - x2_exact**2) / na), "<x^2> (3 s.e.)")
CHECK_CLOSE(xs.var(ddof=1), var_exact, 3 * math.sqrt((mu4c - var_exact**2) / na), "(Delta x)^2 (3 s.e.)")
CHECK(statkit.ks_statistic(xs, lambda x: x - np.sin(2 * np.pi * x) / (2 * np.pi)) < statkit.dkw_epsilon(na, 0.999),
      "accepted positions pass KS against F(x) = x - sin(2 pi x)/(2 pi)")

example("4.13", "A tighter envelope and an unnormalized density")
tri_pdf = lambda x: np.where(x < 0.5, 4 * x, 4 * (1 - x))
res = optimize.minimize_scalar(lambda x: -born_density(x) / (4 * x), bounds=(1e-9, 0.5), method="bounded",
                               options={"xatol": 1e-12})
m_tri, x_star = -res.fun, res.x
n_prop = 100_000
propose_tri = lambda r, m: (r.random(m) + r.random(m)) / 2
y1, acc1 = statkit.rejection_sample(born_density, propose_tri, tri_pdf, m_tri, np.random.default_rng(415), n_prop)
y2, acc2 = statkit.rejection_sample(lambda x: np.sin(np.pi * x) ** 2, propose_tri, tri_pdf, m_tri / 2,
                                    np.random.default_rng(415), n_prop)
print(f"triangular proposal (U1 + U2)/2, density 4 min(x, 1 - x): M = max f/g = {m_tri:.6f} at x = {x_star:.5f}")
print(f"{n_prop} proposals (seed 415): acceptance {acc1:.4f} (1/M = {1 / m_tri:.4f}; uniform envelope 0.5)")
print(f"Delta x of accepted = {y1.std(ddof=1):.4f} (exact {math.sqrt(var_exact):.4f})")
print(f"unnormalized f = sin^2(pi x) with m = M/2: acceptance {acc2:.4f}, same samples: {np.array_equal(y1, y2)}")
xx = np.linspace(1e-6, 0.5, 200_001)
CHECK_CLOSE(m_tri, np.max(born_density(xx) / (4 * xx)), 1e-8, "M by grid search")
CHECK(np.all(born_density(xx) <= m_tri * 4 * xx * (1 + 1e-12)), "envelope M g >= f on the grid")
CHECK_CLOSE(acc1, 1 / m_tri, 3 * se_binom(1 / m_tri, n_prop), "acceptance = 1/M (3 s.e.)")
CHECK_CLOSE(y1.var(ddof=1), var_exact, 3 * math.sqrt((mu4c - var_exact**2) / len(y1)), "(Delta x)^2 (3 s.e.)")
CHECK(np.array_equal(y1, y2) and acc1 == acc2, "unnormalized f with m/2 keeps exactly the same proposals")
CHECK_CLOSE(integrate.quad(lambda x: np.sin(np.pi * x) ** 2, 0, 1)[0] / (m_tri / 2), 1 / m_tri, 1e-12, "acceptance = integral f / m")

# =============================================================================
# 4.3 Importance sampling
# =============================================================================

example("4.14", "Twenty runs of a million at P_fa = 1e-6")
rng = np.random.default_rng(405)
n_mc, n_runs = 1_000_000, 20
hits20 = [int(np.count_nonzero(statkit.inverse_transform(NOISE.ppf, rng, n_mc) > T)) for _ in range(n_runs)]
p0 = (1 - P) ** n_mc
print(f"T = ln 1e6 = {T:.4f}; {n_runs} runs of {n_mc} noise samples (seed 405)")
print(f"threshold crossings: {' '.join(map(str, hits20))}")
print(f"runs with no crossing: {hits20.count(0)} of {n_runs} (P = (1 - 1e-6)^1e6 = {p0:.4f}; expected {n_runs * p0:.2f})")
print(f"total {sum(hits20)} crossings in {n_runs * n_mc:.0e} trials (expected 20); pooled estimate {sum(hits20) / (n_runs * n_mc):.2e}")
pois = statkit.Poisson(1.0)
CHECK_CLOSE(sum(hits20), 20.0, 3 * math.sqrt(20), "total crossings (3 Poisson s.e.)")
CHECK_CLOSE(p0, math.exp(-1), 1e-6, "(1 - p)^N vs e^-1")
CHECK_CLOSE(hits20.count(0), n_runs * p0, 3 * math.sqrt(n_runs * p0 * (1 - p0)), "zero-crossing runs (3 binomial s.e.)")
CHECK_CLOSE(float(pois.pdf(1)), math.exp(-1), 1e-15, "Poisson(1) P(1) = e^-1")

example("4.15", "How honest are the plug-in error bars?")
cover = 0
for k in hits20:
    ph_ = k / n_mc
    se_ = math.sqrt(ph_ * (1 - ph_) / n_mc)
    cover += abs(ph_ - P) <= 1.96 * se_
k_ = np.arange(0, 50)
miss = (k_ - 1.96 * np.sqrt(k_) > 1.0) | (k_ == 0)        # interval (k +- 1.96 sqrt k) 1e-6 misses 1e-6
cov_exact = 1 - float(np.sum(pois.pdf(k_)[miss]))
k_low = int(k_[(k_ - 1.96 * np.sqrt(k_) > 1.0)][0])
print(f"plug-in 95 % intervals P_hat +- 1.96 sqrt(P_hat(1 - P_hat)/N): {cover} of {n_runs} cover 1e-6")
print(f"exact coverage 1 - P(K = 0) - P(K >= {k_low}) = 1 - {math.exp(-1):.4f} - {float(pois.sf(k_low - 1)):.6f} = {cov_exact:.4f}")
zero_runs = hits20.count(0)
print(f"the {zero_runs} zero-hit runs report 0 +- 0; the rule of three bounds them by 3/N = 3e-06 instead")
CHECK(cover == n_runs - zero_runs, "every non-zero run covers, every zero run misses")
CHECK_CLOSE(cov_exact, 1 - math.exp(-1) - (1 - sum(math.exp(-1) / math.factorial(j) for j in range(k_low))), 1e-12,
            "coverage from the Poisson sum")
CHECK(k_low == 6, "first k whose interval lies above 1e-6 is 6")
CHECK_CLOSE(cover / n_runs, cov_exact, 3 * se_binom(cov_exact, n_runs), "observed coverage (3 binomial s.e.)")

example("4.16", "The zero-variance proposal")
x = T + statkit.inverse_transform(NOISE.ppf, np.random.default_rng(416), 10)
w = NOISE.pdf(x) / NOISE.pdf(x - T)
print(f"proposal: the conditional law of X given X > T, i.e. T + Exp(1); 10 draws (seed 416)")
print(f"draws: {' '.join(f'{v:.3f}' for v in x)}")
print(f"weights p(x)/q(x): min {w.min():.10e}, max {w.max():.10e}")
print(f"estimate {w.mean():.10e} with sample sd {BELOW(w.std(ddof=1), 1e-18, 'zero-variance weights')}; exact P = e^-T = {math.exp(-T):.10e}")
CHECK(np.all(x > T), "every draw is a hit")
CHECK(np.max(np.abs(w / P - 1)) < 1e-9, "every weight equals P")
CHECK_CLOSE(w.mean(), P, 1e-15, "estimate = P")

example("4.17", "The second moment of variance scaling")
print("     s      m2(s) closed form    m2(s) by quadrature   relative variance m2/p^2 - 1")
for s in (1.0, 2.0, 5.0, 14.0, 50.0):
    m2 = statkit.importance_weight_moment(2, s, T)
    # integrand p(x)^2/q(x) = e^(-2x) / ((1/s) e^(-x/s)), written as one exponential to avoid underflow
    m2q = integrate.quad(lambda x: s * math.exp(-x * (2 - 1 / s)), T, np.inf, epsabs=0, epsrel=1e-12)[0]
    print(f"  {s:5.1f}    {m2:.6e}         {m2q:.6e}          {m2 / P**2 - 1:.6g}")
    CHECK_CLOSE(m2, m2q, 1e-9 * m2, f"s = {s}: m2 by quadrature")
CHECK_CLOSE(statkit.importance_weight_moment(2, 1.0, T), P, 1e-18, "s = 1: m2 = p (plain sampling)")
theta = 1 - 1 / 5.0
xg = np.linspace(0, 40, 9)
CHECK(np.allclose(np.exp(theta * xg) * NOISE.pdf(xg) * (1 - theta), statkit.Exponential(5.0).pdf(xg), rtol=1e-13, atol=0),
      "Exp(mean s) = exponential tilt e^(theta x) p(x)/M(theta), theta = 1 - 1/s")

example("4.18", "The optimal scale and the Chernoff tilt")
s_opt = statkit.optimal_is_scale(T)
lam = optimize.brentq(lambda l: T - 1 / l + 1 / (2 - l), 1e-3, 1.0, xtol=1e-15)
s_min = optimize.minimize_scalar(lambda s: math.log(statkit.importance_weight_moment(2, s, T)), bounds=(1, 100),
                                 method="bounded", options={"xatol": 1e-10}).x
rv_opt, rv_t = rel_var_is(s_opt), rel_var_is(T)
vrf = P * (1 - P) / (statkit.importance_weight_moment(2, s_opt, T) - P**2)
print(f"T = {T:.6f}: s* = 1/lambda, T lambda^2 - 2(T + 1) lambda + 2 = 0: s* = {s_opt:.4f}")
print(f"root of d ln m2/d lambda = 0 by bisection: s* = {1 / lam:.4f}; direct minimization of m2: {s_min:.4f}")
print(f"relative variance per sample: s* {rv_opt:.3f}; Chernoff tilt s = T {rv_t:.3f}; plain s = 1 {rel_var_is(1.0):.6g}")
print(f"variance reduction factor p(1 - p)/(m2 - p^2) at s*: {vrf:.4g}")
CHECK_CLOSE(s_opt, 1 / lam, 1e-9, "s* quadratic vs root")
CHECK_CLOSE(s_opt, s_min, 1e-6, "s* vs direct minimization")
CHECK(rv_opt < rv_t < 1.01 * rv_opt, "s* beats s = T by less than 1 %")
CHECK_CLOSE(rv_t, math.e * T**2 / (2 * T - 1) - 1, 1e-9, "s = T: e T^2/(2T - 1) - 1")
CHECK_CLOSE(vrf, (1 - P) / P / rv_opt, 1e-9, "VRF = plain rel. var / IS rel. var")

example("4.19", "Scanning the proposal scale")
rng = np.random.default_rng(406)
n_is = 10_000
print(f"N = {n_is} samples per run (seed 406), one run per scale")
print("     s    rel. s.e. (closed form)    estimate +- s.e. (one run)    hits")
for s in (1.0, 2.0, 5.0, T, s_opt, 50.0, 200.0):
    m2 = statkit.importance_weight_moment(2, s, T)
    se_cf = math.sqrt((m2 - P**2) / n_is)
    est, se = statkit.importance_sampling_pfa(T, n_is, rng, s)
    print(f"  {s:7.2f}   {se_cf / P:10.5f}                {est:.3e} +- {se:.1e}         {math.exp(-T / s) * n_is:8.1f}")
    if s in (2.0, 200.0):
        CHECK_CLOSE(se_cf / P / math.sqrt(rv_opt / n_is), 8.5 if s == 2.0 else 2.4, 0.05, f"s = {s}: error ratio to s*")
    CHECK_CLOSE(est, P, 3 * se_cf, f"s = {s:.2f}: estimate within 3 closed-form s.e.")
    if s == s_opt:
        CHECK_CLOSE(se, se_cf, 0.15 * se_cf, "s*: reported s.e. within 15 % of closed form")
print(f"(last column: expected number of hits N e^(-T/s))")
CHECK_CLOSE(math.sqrt(rv_opt / n_is), 0.04297549988, 1e-9, "s*: relative s.e. 4.30 %")
CHECK_CLOSE(math.sqrt(rel_var_is(5.0) / n_is), 0.06559, 1e-5, "s = 5: 6.56 %")
CHECK_CLOSE(math.sqrt(rel_var_is(50.0) / n_is), 0.05682, 1e-5, "s = 50: 5.68 %")

example("4.20", "A proposal with too light a tail")
t3 = math.log(10.0)
p3_ = 0.1
rng = np.random.default_rng(417)
n_is, n_rep = 10_000, 500
print(f"P(X > ln 10) = 0.1, N = {n_is}, {n_rep} runs per scale (seed 417)")
print("     s    m2 finite?   median estimate   mean estimate   runs whose +-1.96 s.e. covers 0.1   one run")
for s in (0.3, 0.4, 0.6, 1.0, 3.0):
    r_ = np.array([statkit.importance_sampling_pfa(t3, n_is, rng, s) for _ in range(n_rep)])
    cov = float(np.mean(np.abs(r_[:, 0] - p3_) <= 1.96 * r_[:, 1]))
    fin = "yes" if s > 0.5 else "no"
    print(f"  {s:4.1f}      {fin:3s}        {np.median(r_[:, 0]):.4f}          {r_[:, 0].mean():.4f}            "
          f"{cov:.3f}                        {r_[0, 0]:.4f} +- {r_[0, 1]:.4f}")
    if s < 0.5:
        CHECK(cov < 0.95 - 4 * se_binom(0.95, n_rep), "s = %.1f: coverage far below 95 %%", s)
        CHECK(np.median(r_[:, 0]) < p3_, "s = %.1f: median below the truth", s)
        CHECK(np.all(np.isfinite(r_)), "s = %.1f: every run returns finite numbers", s)
    else:
        CHECK_CLOSE(cov, 0.95, 3 * se_binom(0.95, n_rep), f"s = {s}: coverage 95 %")
        CHECK_CLOSE(r_[:, 0].mean(), p3_, 3 * math.sqrt((statkit.importance_weight_moment(2, s, t3) - p3_**2) / n_is / n_rep),
                    f"s = {s}: mean of runs")
    if s == 0.3:
        cov03 = cov

example("4.21", "Reading the weights: Kish's effective sample size")
rng = np.random.default_rng(418)
n_is = 10_000
print(f"one run of N = {n_is} per scale (seed 418); ESS = (sum w)^2 / sum w^2, expected N p^2/m2")
print("  threshold     s      hits   largest weight / sum   ESS     expected ESS")
for tt, pp, s in ((t3, 0.1, 0.3), (t3, 0.1, 1.0), (t3, 0.1, statkit.optimal_is_scale(t3)),
                  (T, P, 1.0), (T, P, 5.0), (T, P, s_opt), (T, P, 200.0)):
    xq = statkit.inverse_transform(statkit.Exponential(s).ppf, rng, n_is)
    w = np.where(xq > tt, s * np.exp(-xq * (1 - 1 / s)), 0.0)
    ess = w.sum() ** 2 / np.sum(w**2) if w.sum() > 0 else 0.0
    exp_ess = n_is * pp**2 / statkit.importance_weight_moment(2, s, tt) if s > 0.5 else 0.0
    share = f"{w.max() / w.sum():.4f}" if w.sum() > 0 else "  -   "
    exp_s = f"{exp_ess:7.1f}" if s > 0.5 else " 0 (m2 infinite)"
    name = "ln 10" if tt == t3 else "ln 1e6"
    print(f"  {name:7s}  {s:7.2f}   {int(np.count_nonzero(w)):6d}     {share}           {ess:7.1f}   {exp_s}")
    if s > 0.5 and exp_ess > 5:
        # ESS = N/(1 + CV^2); compare with a generous tolerance from the spread of sum w^2
        CHECK_CLOSE(ess, exp_ess, 0.25 * exp_ess, f"s = {s:.2f}: ESS near N p^2/m2")
    if tt == T and s == 1.0:
        CHECK(ess == np.count_nonzero(w), "plain sampling: ESS = number of hits")
    if s == 0.3:
        CHECK(ess < 0.05 * n_is, "s = 0.3: ESS a few per cent of N")
CHECK_CLOSE(n_is / (1 + rv_opt), 513.6, 0.1, "expected ESS at s* = N/(1 + rel. var)")

# =============================================================================
# 4.4 Correlated samples
# =============================================================================

example("4.22", "The variance of a correlated mean, exactly")
rho = 0.9
tau_exact = (1 + rho) / (2 * (1 - rho))
print(f"AR(1), rho = {rho}: n Var(mean)/sigma^2 = 1 + 2 sum_(t<n) (1 - t/n) rho^t")
print("      n     direct sum   closed form   limit 2 tau_int")
for n in (10, 100, 1000, 10_000):
    t = np.arange(1, n)
    direct = 1 + 2 * np.sum((1 - t / n) * rho**t)
    closed = 1 + 2 * (rho / (1 - rho) - rho * (1 - rho**n) / (n * (1 - rho) ** 2))
    print(f"  {n:6d}    {direct:9.4f}     {closed:9.4f}     {2 * tau_exact:.4f}")
    CHECK_CLOSE(direct, closed, 1e-11, f"n = {n}: closed form of the sum")
print("tau_int = (1 + rho)/(2(1 - rho)) for several rho:")
for r_ in (-0.5, 0.0, 0.5, 0.9, 0.99):
    tau_r = (1 + r_) / (2 * (1 - r_))
    print(f"  rho = {r_:5.2f}: tau_int = {tau_r:8.4f}, ESS/N = 1/(2 tau_int) = {1 / (2 * tau_r):.4f}")
    CHECK_CLOSE(tau_r, 0.5 + sum(r_**k for k in range(1, 20000)), 1e-9, f"rho = {r_}: tau_int = 1/2 + sum rho^t")

example("4.23", "AR(1) is a Metropolis-Hastings chain that never rejects")
rng = np.random.default_rng(419)
xa = rng.standard_normal(100_000)
ya = rho * xa + math.sqrt(1 - rho**2) * rng.standard_normal(100_000)
log_pi = lambda z: -0.5 * z * z
log_q = lambda to, frm: -0.5 * (to - rho * frm) ** 2 / (1 - rho**2)     # proposal density, up to a constant
log_ratio = (log_pi(ya) + log_q(xa, ya)) - (log_pi(xa) + log_q(ya, xa))
ch = statkit.ar1_chain(rho, 100_000, np.random.default_rng(419))
print(f"proposal y = rho x + sqrt(1 - rho^2) xi, target N(0, 1); 100000 pairs (seed 419)")
print(f"max |log of the Metropolis-Hastings ratio| {BELOW(np.max(np.abs(log_ratio)), 1e-12, 'MH log ratio zero')}: every move accepted")
print(f"ar1_chain(0.9, 1e5): mean {ch.mean():+.4f}, variance {ch.var():.4f}, lag-1 correlation {np.corrcoef(ch[:-1], ch[1:])[0, 1]:.4f}")
CHECK(np.max(np.abs(log_ratio)) < 1e-9, "pCN acceptance ratio = 1")
CHECK_CLOSE(ch.var(), 1.0, 3 * math.sqrt(2 * 2 * tau_exact / 1e5), "chain variance = 1 (3 s.e., correlated)")
CHECK_CLOSE(ch.mean(), 0.0, 3 * math.sqrt(2 * tau_exact / 1e5), "chain mean = 0 (3 correlated s.e.)")
CHECK_CLOSE(np.corrcoef(ch[:-1], ch[1:])[0, 1], rho, 3 * math.sqrt((1 - rho**2) / 1e5), "lag-1 correlation (3 s.e.)")

example("4.24", "The empirical autocorrelation of one chain")
rng = np.random.default_rng(407)
chain = statkit.ar1_chain(rho, 100_000, rng)
n = len(chain)
acf = statkit.autocorrelation(chain)
xc = chain - chain.mean()
print(f"one chain of {n} (seed 407); Bartlett s.e. of rho_hat(t) for AR(1)")
print("   t    rho_hat(t)   0.9^t      Bartlett s.e.   direct sum (no FFT)")
for t in (1, 2, 5, 10, 20, 40, 80):
    bart = math.sqrt(((1 + rho**2) * (1 - rho ** (2 * t)) / (1 - rho**2) - 2 * t * rho ** (2 * t)) / n)
    direct = float(xc[:-t] @ xc[t:] / (xc @ xc))
    print(f"  {t:3d}    {acf[t]:.5f}     {rho**t:.5f}    {bart:.5f}         {direct:.5f}")
    CHECK_CLOSE(acf[t], direct, 1e-10, f"t = {t}: FFT vs direct sum")
    CHECK_CLOSE(acf[t], rho**t, 3.5 * bart, f"t = {t}: rho_hat within 3.5 Bartlett s.e.")
CHECK_CLOSE(acf[0], 1.0, 1e-12, "rho(0) = 1")

example("4.25", "The self-consistent window")
tau_hat, w_sel = statkit.autocorr_time_window(chain)
print("     W    tau_int(W) estimated   exact 1/2 + rho(1 - rho^W)/(1 - rho)")
cums = 0.5 + np.cumsum(acf[1:])
for wv in (5, 10, 20, 40, w_sel, 200, 1000, 10_000):
    ex_w = 0.5 + rho * (1 - rho**wv) / (1 - rho)
    print(f"  {wv:5d}       {cums[wv - 1]:8.3f}             {ex_w:8.3f}")
    CHECK_CLOSE(ex_w, 0.5 + sum(rho**k for k in range(1, wv + 1)), 1e-9, f"W = {wv}: truncated sum")
se_tau = tau_hat * math.sqrt(2 * (2 * w_sel + 1) / n)  # Madras-Sokal error of the estimate itself
ess = statkit.effective_sample_size(chain)
print(f"smallest W >= 6 tau_int(W): W = {w_sel}, tau_int = {tau_hat:.2f} +- {se_tau:.2f} (exact {tau_exact:.2f})")
print(f"effective sample size N/(2 tau_int) = {ess:.0f} of {n} (exact N/19 = {n / (2 * tau_exact):.0f})")
CHECK(w_sel >= 6 * tau_hat and (w_sel - 1) < 6 * cums[w_sel - 2], "W is the smallest window with W >= 6 tau(W)")
CHECK_CLOSE(statkit.integrated_autocorr_time(chain), tau_hat, 0.0, "integrated_autocorr_time = windowed tau")
CHECK_CLOSE(tau_hat, tau_exact, 3 * se_tau, "tau_int within 3 Sokal s.e.")
CHECK_CLOSE(ess, n / (2 * tau_hat), 1e-9, "ESS = N/(2 tau)")
CHECK_CLOSE(tau_hat, 9.907989048, 1e-8, "tau_int as THEORY quotes")

example("4.26", "Two checks of the error bar: many chains and binning")
n_c, r_c = 1000, 400
means = statkit.ar1_chain(rho, n_c, rng, n_chains=r_c).mean(axis=1)   # same generator, after the long chain
k = np.arange(1, n_c)
var_exact = (1 + 2 * np.sum((1 - k / n_c) * rho**k)) / n_c
var_obs = means.var(ddof=1)
print(f"{r_c} chains of {n_c} (seed 407, continued): sd of the chain means {math.sqrt(var_obs):.4f}")
print(f"exact sd {math.sqrt(var_exact):.4f}; naive 1/sqrt(n) {1 / math.sqrt(n_c):.4f} (ratio exact/naive {math.sqrt(var_exact * n_c):.3f};"
      f" sqrt(2 tau_int) = {math.sqrt(2 * tau_exact):.3f})")
CHECK_CLOSE(var_obs, var_exact, 3 * var_exact * math.sqrt(2 / (r_c - 1)), "variance of the chain means (3 s.e.)")
CHECK_CLOSE(math.sqrt(var_exact * n_c), math.sqrt(2 * tau_exact), 0.03, "ratio near sqrt(19)")
print("binning the long chain: B Var(block mean)/Var(x) -> 2 tau_int")
print("      B   blocks   estimate   exact for this B")
for bsz in (10, 100, 1000):
    nb = n // bsz
    bm = chain[: nb * bsz].reshape(nb, bsz).mean(axis=1)
    est_b = bsz * bm.var(ddof=1) / chain.var(ddof=1)
    tb = np.arange(1, bsz)
    ex_b = 1 + 2 * np.sum((1 - tb / bsz) * rho**tb)
    print(f"  {bsz:5d}   {nb:6d}    {est_b:7.3f}     {ex_b:7.3f}")
    CHECK_CLOSE(est_b, ex_b, 3.5 * ex_b * math.sqrt(2 / (nb - 1)), f"B = {bsz}: binned variance (3.5 s.e.)")

example("4.27", "The pulse-to-pulse correlation of clutter")
n_p, sig_f, prf = 32, 10.0, 1000.0
lag = np.arange(n_p)
rho_c = np.exp(-2 * np.pi**2 * sig_f**2 * lag**2 / prf**2)
tau_c = 1 / (2 * np.pi * sig_f)
print(f"Gaussian Doppler spectrum sigma_f = {sig_f:.0f} Hz, PRF = {prf:.0f} Hz: rho(k) = exp(-2 pi^2 sigma_f^2 k^2/PRF^2)")
print("   k    t (ms)   rho(k)    |rho(k)|^2 (power)")
for kk in (1, 2, 4, 8, 16, 31):
    print(f"  {kk:3d}   {kk / prf * 1e3:5.0f}    {rho_c[kk]:.4f}    {rho_c[kk] ** 2:.4f}")
print(f"correlation time tau_c = 1/(2 pi sigma_f) = {tau_c * 1e3:.1f} ms; dwell {n_p / prf * 1e3:.0f} ms = {n_p / prf / tau_c:.2f} tau_c")
spec_f = np.linspace(-200, 200, 40001)
S = np.exp(-spec_f**2 / (2 * sig_f**2))
for kk in (1, 16):
    rho_num = np.trapezoid(S * np.cos(2 * np.pi * spec_f * kk / prf), spec_f) / np.trapezoid(S, spec_f)
    CHECK_CLOSE(rho_c[kk], rho_num, 1e-10, f"k = {kk}: rho from the Fourier transform of the spectrum")
CHECK_CLOSE(rho_c[1], math.exp(-(1 / prf) ** 2 / (2 * tau_c**2)), 1e-15, "rho(1 PRI) = exp(-t^2/(2 tau_c^2))")

example("4.28", "How many independent samples is a dwell worth?")
ess_c = n_p / (1 + 2 * np.sum((1 - lag[1:] / n_p) * rho_c[1:] ** 2))
cov = rho_c[np.abs(lag[:, None] - lag[None, :])]
ess_q = n_p**2 / np.sum(cov**2)
ev, vec = np.linalg.eigh(cov)
root = vec * np.sqrt(np.clip(ev, 0, None))
rng = np.random.default_rng(408)
dwells = 20_000
z = (rng.standard_normal((dwells, n_p)) + 1j * rng.standard_normal((dwells, n_p))) / math.sqrt(2)
zc = z @ root.T
pmean = np.mean(np.abs(zc) ** 2, axis=1)
v_hat = pmean.var(ddof=1)
se_v = math.sqrt(np.mean((pmean - pmean.mean()) ** 4) - v_hat**2) / math.sqrt(dwells)
pc = np.mean(np.abs(zc[:, 0]) ** 2 * np.abs(zc[:, 4]) ** 2) - 1
print(f"ESS of the mean power = N/(1 + 2 sum (1 - k/N) |rho(k)|^2) = {ess_c:.2f}; N^2/sum_ij |rho_ij|^2 = {ess_q:.2f}")
print(f"Monte Carlo, {dwells} dwells (seed 408): var of the dwell's mean power {v_hat:.4f}, 1/var = {1 / v_hat:.2f}")
print(f"power covariance at lag 4: E|z0|^2|z4|^2 - 1 = {pc:.4f} (|rho(4)|^2 = {rho_c[4] ** 2:.4f})")
print(f"relative s.e. of one dwell's clutter power: {math.sqrt(1 / ess_c):.3f} (independent pulses: {math.sqrt(1 / n_p):.3f})")
CHECK_CLOSE(ess_c, ess_q, 1e-10, "ESS two ways")
CHECK_CLOSE(v_hat, 1 / ess_c, 3 * se_v, "MC variance = 1/ESS (3 s.e.)")
CHECK_CLOSE(pc, rho_c[4] ** 2, 0.05, "power covariance = |rho|^2")
CHECK_CLOSE(ess_c, 1.575429444, 1e-8, "ESS as THEORY quotes")
CHECK(ess_c < 2, "fewer than two independent samples")

# =============================================================================
# Exercise answers
# =============================================================================
print("\n--- Exercise answers")
# 4.3
n43 = (1 - math.pi / 4) / 5e-4**2
print(f"4.3  N for s.e. 5e-4 on the mean envelope: (1 - pi/4)/(5e-4)^2 = {n43:.0f}")
CHECK_CLOSE(n43, 858407.3, 0.1, "Ex 4.3")
# 4.4
d_up, d_dn = math.sqrt(0.25 / (1000 * 0.75)), math.sqrt(0.75 / (1000 * 0.25))
print(f"4.4  relative error of p_up = 0.75 from 1000 shots {d_up:.5f}; of p_down = 0.25: {d_dn:.5f}")
CHECK_CLOSE(d_up, 0.01826, 1e-5, "Ex 4.4 up")
CHECK_CLOSE(d_dn, 0.05477, 1e-5, "Ex 4.4 down")
# 4.5
n45 = (1 - 1e-4) / (1e-4 * 1e-4)
print(f"4.5  P_fa = 1e-4 to 1 %: N = {n45:.6g}")
CHECK_CLOSE(n45, 99_990_000, 1e-6, "Ex 4.5")
# 4.6
dT = math.log(1.1)
db = 10 * math.log10((T + dT) / T)
print(f"4.6  10 % error in P_fa moves T by ln 1.1 = {dT:.4f}, i.e. {db:.4f} dB at T = ln 1e6")
CHECK_CLOSE(NOISE.isf(P / 1.1) - T, dT, 1e-12, "Ex 4.6 threshold shift")
CHECK_CLOSE(db, 0.0299, 1e-4, "Ex 4.6 dB")
# 4.8
rng = np.random.default_rng(430)
xc_ = np.tan(np.pi * (rng.random(100_000) - 0.5))
f48 = float(np.mean(np.abs(xc_) <= 1))
print(f"4.8  Cauchy by tan(pi(U - 1/2)): P(|X| <= 1) = {f48:.4f} from 1e5 draws (exact 1/2); median |X| {np.median(np.abs(xc_)):.4f}")
CHECK_CLOSE(f48, 0.5, 3 * se_binom(0.5, 100_000), "Ex 4.8")
CHECK_CLOSE(stats.cauchy.cdf(1) - stats.cauchy.cdf(-1), 0.5, 1e-15, "Ex 4.8 exact")
# 4.9
mu = 4.0
rng = np.random.default_rng(431)
uu = rng.random(100_000)
cdfk = np.cumsum(statkit.Poisson(mu).pdf(np.arange(60)))
kk = np.searchsorted(cdfk, uu, side="right")
print(f"4.9  Poisson(4) by sequential search: mean comparisons {np.mean(kk + 1):.4f} (exact mu + 1 = 5); sample mean {kk.mean():.4f}")
CHECK_CLOSE(np.mean(kk + 1), mu + 1, 3 * math.sqrt(mu / 1e5), "Ex 4.9 comparisons")
freq = np.bincount(kk, minlength=15)[:15] / len(kk)
pmf = statkit.Poisson(mu).pdf(np.arange(15))
CHECK(np.all(np.abs(freq - pmf) < 4 * np.sqrt(pmf * (1 - pmf) / len(kk)) + 1e-12), "Ex 4.9 frequencies = Poisson pmf (4 s.e.)")
# 4.11
rng = np.random.default_rng(432)
vv = 2 * rng.random((100_000, 2)) - 1
acc_pol = float(np.mean(np.sum(vv**2, axis=1) < 1))
print(f"4.11 polar method: acceptance pi/4 = {math.pi / 4:.4f}; simulated {acc_pol:.4f}")
CHECK_CLOSE(acc_pol, math.pi / 4, 3 * se_binom(math.pi / 4, 100_000), "Ex 4.11")
# 4.12
m_cauchy = math.sqrt(2 * math.pi / math.e)
m_num = -optimize.minimize_scalar(lambda x: -stats.norm.pdf(x) / stats.cauchy.pdf(x), bounds=(0, 3),
                                  method="bounded", options={"xatol": 1e-12}).fun
ys, acc_c = statkit.rejection_sample(stats.norm.pdf, lambda r, m: r.standard_cauchy(m), stats.cauchy.pdf,
                                     m_cauchy, np.random.default_rng(409), 100_000)
print(f"4.12 normal from Cauchy: M = sqrt(2 pi/e) = {m_cauchy:.4f}, acceptance {1 / m_cauchy:.4f}; simulated (seed 409) {acc_c:.4f}")
CHECK_CLOSE(m_cauchy, m_num, 1e-9, "Ex 4.12 M")
CHECK_CLOSE(acc_c, 1 / m_cauchy, 3 * se_binom(1 / m_cauchy, 100_000), "Ex 4.12 acceptance")
CHECK(statkit.ks_statistic(ys, stats.norm.cdf) < statkit.dkw_epsilon(len(ys), 0.999), "Ex 4.12 KS")
# 4.13
rng = np.random.default_rng(433)
draws_per = []
for _ in range(20_000):
    cnt_ = 1
    while rng.random() * 2.0 >= 2 * math.sin(math.pi * rng.random()) ** 2:
        cnt_ += 1
    draws_per.append(cnt_)
print(f"4.13 proposals per accepted point (M = 2): mean {np.mean(draws_per):.4f} (exact M = 2), variance {np.var(draws_per, ddof=1):.3f} (exact (1 - a)/a^2 = 2)")
CHECK_CLOSE(np.mean(draws_per), 2.0, 3 * math.sqrt(2.0 / 20_000), "Ex 4.13 mean")
# 4.14
up3 = -math.log(0.05) / 1e6
print(f"4.14 no crossing in 1e6 trials: 95 % upper limit -ln(0.05)/N = {up3:.4e}; exact 1 - 0.05^(1/N) = {1 - 0.05 ** 1e-6:.4e}")
CHECK_CLOSE(up3, 1 - 0.05 ** 1e-6, 1e-11, "Ex 4.14")
# 4.15
n417 = math.log(100) / P
print(f"4.15 N with P(no hit) < 1 % at p = 1e-6: ln(100)/p = {n417:.4g}")
CHECK_CLOSE((1 - P) ** math.ceil(n417), 0.01, 1e-5, "Ex 4.15")
# 4.17
for pp in (1e-6, 1e-9):
    tt = math.log(1 / pp)
    rv = statkit.importance_weight_moment(2, tt, tt) / pp**2 - 1
    print(f"4.17 p = {pp:.0e}: T = {tt:.4f}, relative variance at s = T: e T^2/(2T - 1) - 1 = {rv:.3f}; plain {(1 - pp) / pp:.3g}")
    CHECK_CLOSE(rv, math.e * tt**2 / (2 * tt - 1) - 1, 1e-8, "Ex 4.17")
# 4.18
n_star = rv_opt / 0.01
n_plain = (1 - P) / (P * 0.01)
print(f"4.18 10 % at P_fa = 1e-6: s* needs {math.ceil(n_star)} samples, plain {n_plain:.4g}; ratio {n_plain / n_star:.4g}")
CHECK_CLOSE(n_plain / n_star, vrf, 1e-6 * vrf, "Ex 4.18 ratio = VRF")
CHECK_CLOSE(n_star, 1846.9, 0.1, "Ex 4.18 1847")
# 4.19
r422 = statkit.importance_weight_moment(2, 0.75, T) / statkit.importance_weight_moment(2, 1.0, T)
print(f"4.19 m2(0.75)/m2(1) = {r422:.4f}")
CHECK_CLOSE(r422, 112.5, 1e-6, "Ex 4.19")
# 4.21
tau99 = (1 + 0.99) / (2 * (1 - 0.99))
print(f"4.21 rho = 0.99: tau_int = {tau99:.1f}; s.e. 0.01 needs n = 2 tau/1e-4 = {2 * tau99 / 1e-4:.4g}")
CHECK_CLOSE(tau99, 0.5 + sum(0.99**t for t in range(1, 5000)), 1e-9, "Ex 4.21")
# 4.22
x426 = statkit.ar1_chain(-0.5, 200_000, np.random.default_rng(434))
t426 = statkit.integrated_autocorr_time(x426)
nv = 2000 * statkit.ar1_chain(-0.5, 2000, np.random.default_rng(435), n_chains=2000).mean(axis=1).var(ddof=1)
w426 = statkit.autocorr_time_window(x426)[1]
acf426 = statkit.autocorrelation(x426)
print(f"4.22 rho = -0.5: tau_int = 1/6 = {1 / 6:.4f}; n Var(mean) from 2000 chains of 2000 (seed 435): {nv:.4f} (2 tau_int = 1/3)")
print(f"     the self-consistent window on one chain of 2e5 (seed 434) stops at W = {w426}: tau_int = {t426:.4f},"
      f" ESS/N = {1 / (2 * t426):.0f}; summed to W = 20: {0.5 + acf426[1:21].sum():.4f}")
CHECK(w426 == 1 and t426 < 0.02, "Ex 4.22: the window rule stops at W = 1 for an alternating chain")
CHECK_CLOSE(0.5 + acf426[1:21].sum(), 1 / 6, 0.01, "Ex 4.22: tau_int summed to W = 20")
CHECK_CLOSE(nv, 1 / 3, 3 * (1 / 3) * math.sqrt(2 / 1999) + 0.001, "Ex 4.22 variance of means")
# 4.23
print(f"4.23 Sokal s.e. at W = 60: tau sqrt(2(2W + 1)/n) = {tau_exact * math.sqrt(2 * 121 / 1e5):.3f}")
CHECK_CLOSE(tau_exact * math.sqrt(242 / 1e5), 0.467, 1e-3, "Ex 4.23")
CHECK_CLOSE(242 / 0.01**2, 2.42e6, 1e-9, "Ex 4.23: N for 1 %")
# 4.24
print(f"4.24 emcee's tau = 1 + 2 sum rho = 2 tau_int = {2 * tau_hat:.2f}; its window M >= c' tau_emcee equals ours for c' = 3")
CHECK_CLOSE(2 * tau_hat, 19.82, 0.005, "Ex 4.24")
# 4.25
for sf in (10.0, 50.0):
    rc = np.exp(-2 * np.pi**2 * sf**2 * lag**2 / prf**2)
    e_ = n_p / (1 + 2 * np.sum((1 - lag[1:] / n_p) * rc[1:] ** 2))
    print(f"4.25 sigma_f = {sf:.0f} Hz: rho(1) = {rc[1]:.4f}, ESS of a 32-pulse dwell = {e_:.2f}")
    if sf == 50.0:
        ess50 = e_
        CHECK_CLOSE(e_, n_p**2 / np.sum(rc[np.abs(lag[:, None] - lag[None, :])] ** 2), 1e-10, "Ex 4.25")
# 4.26
d430 = 100 / ess_c
print(f"4.26 dwells for 10 % on the clutter power: 100/ESS = {d430:.1f}, so {math.ceil(d430)}; independent pulses: {math.ceil(100 / n_p)}")
CHECK(math.ceil(d430) == 64, "Ex 4.26")
# note after Example 4.8: the clutter's mean power is Gamma(1 + 2/c), not 1
pw_c = math.gamma(1 + 2 / 1.5)
b_eq = pw_c ** -0.5
ratio_raw = math.exp(-3 ** 1.5) / math.exp(-9)
ratio_eq = math.exp(-(3 / b_eq) ** 1.5) / math.exp(-9)
print(f"4.8 note: mean power of the c = 1.5, b = 1 clutter Gamma(1 + 2/c) = {pw_c:.2f}; P(A > 3) / e^-9 = {ratio_raw:.0f},"
      f" and {ratio_eq:.0f} at unit mean power (b = {b_eq:.4f})")
CHECK_CLOSE(pw_c, 1.19, 0.005, "Weibull c = 1.5, b = 1 mean power 1.19")
CHECK_CLOSE(ratio_raw, 45, 0.5, "tail ratio 45 at b = 1")
CHECK_CLOSE(ratio_eq, 22, 0.5, "tail ratio about 22 at unit mean power")

sys.exit(book_finish(4))
