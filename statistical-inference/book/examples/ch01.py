"""ch01.py - the worked examples of Chapter 1, Probability, Random Variables
and Born's Rule.

Prints the output quoted in book/01-probability-born-rule.md and checks every
number the chapter states against an independent value: a hand formula, a
closed form, a quadrature, a second method or a seeded Monte Carlo (within a
stated number of standard errors).
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import statkit

from itertools import product
from scipy import integrate, special, stats

THETA = math.pi / 3
R = np.array([math.sin(THETA), 0.0, math.cos(THETA)])       # the running qubit
AXES = {"z": (0, 0, 1), "x": (1, 0, 0), "y": (0, 1, 0)}
SIGMA = 1 / math.sqrt(2)                                     # per quadrature
ENV, PWR = statkit.Rayleigh(SIGMA), statkit.Exponential(1.0)
PRIOR, P_D, P_FA = 1e-6, 0.9, 1e-6


def se_p(p, n):
    """Standard error of a Monte Carlo frequency of probability p from n trials."""
    return math.sqrt(p * (1 - p) / n)


def trace_prob(rho, axis, sign=+1):
    """tr(rho Pi_sign) along axis: the Born probability from the matrices."""
    return float(np.trace(rho @ statkit.projector(axis, sign)).real)


# The receiver noise of sub chapter 1.3 (and Example 1.4): 10^6 samples, seed 103.
N_NOISE = 1_000_000
Z103 = statkit.complex_noise(np.random.default_rng(103), N_NOISE)
I103, Q103 = Z103.real, Z103.imag
A103, P103 = np.abs(Z103), np.abs(Z103) ** 2

# =============================================================================
# 1.1 Probability as bookkeeping
# =============================================================================

example("1.1", "Three shots of the running qubit")
p = statkit.born_probability(R, AXES["z"])
q = 1 - p
print(f"p = P(up along z) = {p:.4f}; three independent shots")
print("  outcome   ups   probability")
tot, at_least_two = 0.0, 0.0
for w in product((1, -1), repeat=3):
    k = w.count(1)
    pr = p**k * q ** (3 - k)
    tot += pr
    if k >= 2:
        at_least_two += pr
    print(f"  {''.join('+' if s == 1 else '-' for s in w)}        {k}    {pr:.6f}")
print(f"total {tot:.6f}; P(at least two ups) = {at_least_two:.6f}")
CHECK_CLOSE(tot, 1.0, 1e-15, "the eight outcome masses sum to 1")
CHECK_CLOSE(at_least_two, 3 * p**2 * q + p**3, 1e-15, "P(>= 2 ups) = 3p^2 q + p^3")
CHECK_CLOSE(at_least_two, float(stats.binom(3, p).sf(1)), 1e-15, "P(>= 2 ups) = binomial sf")
CHECK_CLOSE(at_least_two, 0.84375, 1e-15, "P(>= 2 ups) = 27/32")

example("1.2", "At least one false alarm in a scan")
print(f"P_fa = {P_FA:g} per cell, cells independent")
print("  cells N    P(at least one) = 1 - (1-p)^N   union bound N p   1 - e^(-N p)")
for n_cells in (10, 1000, 10**6, 3 * 10**6):
    exact = -math.expm1(n_cells * math.log1p(-P_FA))
    print(f"  {n_cells:9d}  {exact:<30.7g}  {n_cells * P_FA:<16g}  {-math.expm1(-n_cells * P_FA):.7g}")
    CHECK(exact <= n_cells * P_FA, "union bound holds for N = %d", n_cells)
    CHECK_CLOSE(exact, -math.expm1(-n_cells * P_FA), 2 * n_cells * P_FA**2, "Poisson limit, N = %d" % n_cells)
two = 2 * P_FA - P_FA**2
print(f"two cells by inclusion-exclusion: 2p - p^2 = {two:.12g}")
CHECK_CLOSE(two, -math.expm1(2 * math.log1p(-P_FA)), 1e-20, "inclusion-exclusion for two cells = 1 - (1-p)^2")
CHECK_CLOSE(-math.expm1(10**6 * math.log1p(-P_FA)), 0.6321207, 1e-7, "one scan: 0.6321207")

# continuity along decreasing events (section 1.1.1): P(no false alarm in n cells) -> 0
prev = 1.0
for n_cells in (10**5, 10**6, 10**7, 10**8):
    pb = math.exp(n_cells * math.log1p(-P_FA))
    CHECK(pb < prev, "P(B_n) decreases")
    CHECK_CLOSE(pb, math.exp(-n_cells * P_FA), pb * n_cells * P_FA**2, "e^(-np) approximation, n = %d" % n_cells)
    prev = pb
CHECK_CLOSE(math.exp(10**6 * math.log1p(-P_FA)), math.exp(-1), 1e-6, "P(B_1e6) ~ e^-1")
# mean of the geometric law: sum n p (1-p)^(n-1) = 1/p, by the series sum
nn = np.arange(1, 60_000_000, dtype=float)
CHECK_CLOSE(float(np.sum(nn * P_FA * np.exp((nn - 1) * math.log1p(-P_FA)))), 1 / P_FA, 1e-6,
            "mean wait = 1/p by direct summation")
del nn

example("1.3", "Conditioning on at least two ups")
first_and = sum(p ** w.count(1) * q ** (3 - w.count(1)) for w in product((1, -1), repeat=3)
                if w[0] == 1 and w.count(1) >= 2)
cond = first_and / at_least_two
print(f"P(first up and at least two ups) = {first_and:.6f}")
print(f"P(first up | at least two ups) = {first_and:.6f}/{at_least_two:.6f} = {cond:.7f}"
      f"  (unconditioned: {p:.4f})")
CHECK_CLOSE(first_and, p * (1 - q**2), 1e-15, "P(first up and >= 2) = p(1 - q^2)")
CHECK_CLOSE(cond, 5 / 6, 1e-15, "P(first up | >= 2 ups) = 5/6")

example("1.4", "Independent quadratures, dependent envelope")
f_pp = float(np.mean((I103 > 0) & (Q103 > 0)))
f_i0, f_q0 = float(np.mean(I103 > 0)), float(np.mean(Q103 > 0))
f_I1 = float(np.mean(np.abs(I103) > 1))
f_z1 = float(np.mean(A103 > 1))
f_both = float(np.mean((np.abs(I103) > 1) & (A103 > 1)))
pI1, pz1 = math.erfc(1.0), math.exp(-1.0)
print(f"{N_NOISE} samples of complex_noise (seed 103)")
print(f"  P(I > 0, Q > 0) = {f_pp:.4f}   P(I > 0) P(Q > 0) = {f_i0 * f_q0:.4f}   theory 1/4")
print(f"  P(|I| > 1) = {f_I1:.4f} (erfc 1 = {pI1:.4f})   P(|z| > 1) = {f_z1:.4f} (e^-1 = {pz1:.4f})")
print(f"  P(|I| > 1 and |z| > 1) = {f_both:.4f}   product of marginals {pI1 * pz1:.4f}")
CHECK_CLOSE(f_pp, 0.25, 3 * se_p(0.25, N_NOISE), "P(I>0, Q>0) within 3 s.e. of 1/4")
CHECK_CLOSE(f_I1, pI1, 3 * se_p(pI1, N_NOISE), "P(|I|>1) within 3 s.e. of erfc(1)")
CHECK_CLOSE(f_z1, pz1, 3 * se_p(pz1, N_NOISE), "P(|z|>1) within 3 s.e. of e^-1")
CHECK(f_both == f_I1, "|I| > 1 implies |z| > 1")
CHECK(abs(f_both - pI1 * pz1) > 50 * se_p(pI1, N_NOISE), "joint far from product: dependent")

example("1.5", "A source with two settings")
w_z = 0.3
p_x_given = {"+z": statkit.born_probability((0, 0, 1), AXES["x"]), "r": statkit.born_probability(R, AXES["x"])}
p_x_total = w_z * p_x_given["+z"] + (1 - w_z) * p_x_given["r"]
r_mix = w_z * np.array([0.0, 0.0, 1.0]) + (1 - w_z) * R
p_z_total = w_z * 1.0 + (1 - w_z) * p
print(f"setting +z with probability {w_z}, the running qubit with {1 - w_z:.1f}")
print(f"  P(+x | +z) = {p_x_given['+z']:.7f}   P(+x | r) = {p_x_given['r']:.7f}")
print(f"  total probability: P(+x) = {w_z} x {p_x_given['+z']:.4f} + {1 - w_z:.1f} x {p_x_given['r']:.7f}"
      f" = {p_x_total:.8f}")
print(f"  mixed Bloch vector ({r_mix[0]:.7f}, {r_mix[1]:.1f}, {r_mix[2]:.2f}):"
      f" (1 + r.x)/2 = {statkit.born_probability(r_mix, AXES['x']):.8f}")
print(f"  P(+z) = {p_z_total:.3f}")
CHECK_CLOSE(p_x_total, statkit.born_probability(r_mix, AXES["x"]), 1e-15, "total probability = Born rule of the mixture")
CHECK_CLOSE(p_z_total, statkit.born_probability(r_mix, AXES["z"]), 1e-15, "P(+z) of the mixture")
CHECK_CLOSE(p_x_total, 0.15 + 0.7 * (1 + math.sqrt(3) / 2) / 2, 1e-15, "P(+x) by hand")

example("1.6", "Which setting? Bayes and the odds")
post_z = w_z * p_x_given["+z"] / p_x_total
lr = p_x_given["+z"] / p_x_given["r"]
prior_odds = w_z / (1 - w_z)
post_odds = lr * prior_odds
print(f"P(setting +z | +x) = {w_z * p_x_given['+z']:.2f}/{p_x_total:.7f} = {post_z:.7f}")
print(f"likelihood ratio {lr:.7f} x prior odds {prior_odds:.7f} = posterior odds {post_odds:.7f}")
CHECK_CLOSE(post_z, post_odds / (1 + post_odds), 1e-15, "Bayes vs odds form")
CHECK_CLOSE(post_z, float(statkit.bayes_posterior(w_z, p_x_given["+z"], p_x_given["r"])), 1e-15,
            "Bayes vs statkit.bayes_posterior")
CHECK_CLOSE(lr, 0.5 / (0.5 + math.sqrt(3) / 4), 1e-15, "likelihood ratio by hand")

# =============================================================================
# 1.2 Random variables and their laws
# =============================================================================

example("1.7", "The outcome of one shot as a random variable")
bz = statkit.BornOutcomes(R, AXES["z"])
pts = np.array([-2.0, -1.0, 0.0, 0.5, 1.0, 2.0])
print("BornOutcomes(r, z):")
print("  x        " + "  ".join(f"{x:5.1f}" for x in pts))
print("  pmf      " + "  ".join(f"{v:5.2f}" for v in bz.pmf(pts)))
print("  cdf      " + "  ".join(f"{v:5.2f}" for v in bz.cdf(pts)))
CHECK_CLOSE(float(bz.cdf(1.0) - bz.cdf(0.999)), float(bz.pmf(1.0)), 1e-15, "jump at +1 = P(+1)")
CHECK_CLOSE(float(bz.cdf(-1.0) - bz.cdf(-1.001)), float(bz.pmf(-1.0)), 1e-15, "jump at -1 = P(-1)")
CHECK(np.allclose(bz.pmf(pts), [0, 0.25, 0, 0, 0.75, 0], atol=1e-15, rtol=0), "pmf by hand")
CHECK(np.all(np.diff(bz.cdf(pts)) >= 0), "cdf is non-decreasing")

example("1.8", "The Rayleigh distribution function and density")
prob = float(ENV.cdf(1.0) - ENV.cdf(0.5))
quad = integrate.quad(lambda x: float(ENV.pdf(x)), 0.5, 1.0)[0]
x0, h = 0.7, 1e-5
deriv = float(ENV.cdf(x0 + h) - ENV.cdf(x0 - h)) / (2 * h)
print(f"Rayleigh(sigma = 1/sqrt 2): F(r) = 1 - e^(-r^2)")
print(f"  P(0.5 < |z| <= 1) = F(1) - F(0.5) = {prob:.7f};  integral of p over (0.5, 1] = {quad:.7f}")
print(f"  dF/dr at 0.7 (central difference) = {deriv:.7f};  p(0.7) = {float(ENV.pdf(x0)):.7f}")
print(f"  mode at r = sigma = {SIGMA:.7f}, p(sigma) = {float(ENV.pdf(SIGMA)):.7f}")
CHECK_CLOSE(prob, math.exp(-0.25) - math.exp(-1), 1e-15, "F(1) - F(0.5) = e^-0.25 - e^-1")
CHECK_CLOSE(quad, prob, 1e-12, "quadrature of the density")
CHECK_CLOSE(deriv, 2 * x0 * math.exp(-x0**2), 1e-8, "dF/dr = 2 r e^(-r^2)")
CHECK_CLOSE(float(ENV.pdf(SIGMA)), math.exp(-0.5) / SIGMA, 1e-15, "p(sigma) = e^(-1/2)/sigma")
grid = np.linspace(0.0, 3.0, 3001)
CHECK(int(np.argmax(ENV.pdf(grid))) == 707, "mode on a grid at 0.707")

example("1.9", "Mean and variance of one shot")
print("basis   p          mean 2p-1   sum x p(x)   var 1-(r.n)^2   sum x^2 p(x) - mean^2")
for name, ax in AXES.items():
    b = statkit.BornOutcomes(R, ax)
    m_direct = (+1) * b.p + (-1) * (1 - b.p)
    v_direct = (1) * b.p + (1) * (1 - b.p) - m_direct**2
    print(f"  {name}     {b.p:.7f}  {b.mean():+.7f}  {m_direct:+.7f}   {b.var():.7f}       {v_direct:.7f}")
    CHECK_CLOSE(b.mean(), m_direct, 1e-15, "mean of %s shot" % name)
    CHECK_CLOSE(b.var(), v_direct, 1e-15, "variance of %s shot" % name)
    CHECK_CLOSE(b.var(), 4 * b.p * (1 - b.p), 1e-15, "variance = 4p(1-p), %s" % name)
    CHECK_CLOSE(b.mean(), float(np.dot(R, ax)), 1e-15, "mean = r.n, %s" % name)

# moments of the Rayleigh envelope (section 1.3.2): quadrature against Gamma(1 + k/2)
mom = [integrate.quad(lambda x, k=k: x**k * float(ENV.pdf(x)), 0, np.inf)[0] for k in range(5)]
mean_env = mom[1]
mu4_quad = integrate.quad(lambda x: (x - mean_env) ** 4 * float(ENV.pdf(x)), 0, np.inf)[0]
gam = [math.gamma(1 + k / 2) for k in range(5)]                  # E r^k with 2 sigma^2 = 1
mu4_closed = gam[4] - 4 * gam[1] * gam[3] + 6 * gam[1] ** 2 * gam[2] - 3 * gam[1] ** 4
for k in range(5):
    CHECK_CLOSE(mom[k], gam[k], 1e-9, "E r^%d" % k)
CHECK_CLOSE(ENV.mean(), SIGMA * math.sqrt(math.pi / 2), 1e-15, "Rayleigh.mean closed form")
CHECK_CLOSE(mom[2] - mom[1] ** 2, ENV.var(), 1e-9, "variance by quadrature")
CHECK_CLOSE(mu4_quad, mu4_closed, 1e-9, "fourth central moment two ways")
CHECK_CLOSE(mu4_quad, 0.149449, 5e-7, "quoted mu4 0.149449")
CHECK_CLOSE(ENV.var(), 0.214602, 5e-7, "quoted variance 0.214602")

example("1.10", "Counting ups: variances add")
runs, n_shots = 2000, 1000
rng = np.random.default_rng(105)
print(f"{runs} runs of {n_shots} shots per basis (seed 105)")
print("basis   N p      sd sqrt(N p (1-p))   mean count   sd of counts")
for name, ax in AXES.items():
    b = statkit.BornOutcomes(R, ax)
    counts = np.sum(b.sample(rng, runs * n_shots).reshape(runs, n_shots) == 1, axis=1)
    sd_th = math.sqrt(n_shots * b.p * (1 - b.p))
    print(f"  {name}     {n_shots * b.p:6.1f}   {sd_th:5.2f}                {counts.mean():7.2f}      {counts.std(ddof=1):5.2f}")
    CHECK_CLOSE(counts.mean(), n_shots * b.p, 3 * sd_th / math.sqrt(runs), "mean count, %s" % name)
    CHECK_CLOSE(counts.std(ddof=1), sd_th, 3 * sd_th / math.sqrt(2 * (runs - 1)), "sd of counts, %s" % name)

# the transformed density is Exponential(1) (section 1.2.3)
for P in (0.01, 0.5, 1.0, 2.0, 5.0):
    tr = float(ENV.pdf(math.sqrt(P))) / (2 * math.sqrt(P))
    CHECK_CLOSE(tr, float(PWR.pdf(P)), 1e-14, "transformed density at P = %g" % P)
gP = np.linspace(0.001, 20, 2000)
CHECK(np.allclose(ENV.pdf(np.sqrt(gP)) / (2 * np.sqrt(gP)), PWR.pdf(gP), rtol=1e-13, atol=0),
      "transformed density = Exponential(1) on a grid")
CHECK(np.allclose(ENV.sf(np.sqrt(gP)), PWR.sf(gP), rtol=1e-13, atol=0), "P(|z|^2 > P) = P(|z| > sqrt P)")

example("1.11", "The missing Jacobian")
mass_naive = integrate.quad(lambda P: float(ENV.pdf(math.sqrt(P))), 0, np.inf)[0]
mass_right = integrate.quad(lambda P: float(ENV.pdf(math.sqrt(P))) / (2 * math.sqrt(P)), 0, np.inf)[0]
print(f"total mass of p_R(sqrt P) without the Jacobian: {mass_naive:.7f} (sqrt(pi) = {math.sqrt(math.pi):.7f},"
      f" 2 E|z| = {2 * ENV.mean():.7f})")
print(f"with |dr/dP| = 1/(2 sqrt P): {mass_right:.7f}")
edges = np.linspace(0.0, 4.0, 81)
hist, _ = np.histogram(A103, bins=edges, density=False)
heights = hist / (N_NOISE * np.diff(edges))                   # density estimate in r
dP = np.diff(edges**2)
mass_hist_naive = float(np.sum(heights * dP))
mass_hist_right = float(np.sum(heights * np.diff(edges) / dP * dP))
print(f"histogram of the 10^6 envelopes (80 bins on [0, 4]) moved to P = r^2:")
print(f"  bin heights kept: mass {mass_hist_naive:.4f};  heights x dr/dP: mass {mass_hist_right:.4f}")
CHECK_CLOSE(mass_naive, math.sqrt(math.pi), 1e-9, "naive mass = sqrt(pi)")
CHECK_CLOSE(mass_naive, special.gamma(1.5) * (2 * SIGMA**2) ** 1.5 / SIGMA**2, 1e-9, "naive mass = Gamma(3/2)(2s^2)^(3/2)/s^2")
CHECK_CLOSE(mass_right, 1.0, 1e-9, "mass with the Jacobian")
centres = 0.5 * (edges[1:] + edges[:-1])
CHECK_CLOSE(mass_hist_naive, 2 * float(np.sum(hist * centres)) / N_NOISE, 1e-12, "histogram naive mass = 2 x binned mean")
CHECK_CLOSE(mass_hist_naive, math.sqrt(math.pi), 0.003, "histogram naive mass ~ sqrt(pi)")
CHECK_CLOSE(mass_hist_right, float(np.mean(A103 <= 4.0)), 1e-12, "histogram with Jacobian keeps mass")

example("1.12", "A map that is not one-to-one: one quadrature squared")
y = I103**2
pY = lambda t: math.exp(-t) / math.sqrt(math.pi * t)
print("Y = I^2, I ~ N(0, 1/2): two branches x = +-sqrt(y), p_Y(y) = e^(-y)/sqrt(pi y)")
print("  y     two-branch formula   chi-square(1 dof, scale 1/2)")
for t in (0.1, 0.5, 1.0, 2.0):
    ref = float(stats.chi2(1, scale=0.5).pdf(t))
    print(f"  {t:<4g}  {pY(t):.8f}           {ref:.8f}")
    CHECK_CLOSE(pY(t), ref, 1e-14, "two-branch density at %g" % t)
f_y1 = float(np.mean(y > 1))
print(f"  P(I^2 > 1) = erfc(1) = {math.erfc(1):.7f}; simulated (seed 103) {f_y1:.4f}")
conv = integrate.quad(lambda t: math.exp(-1.0) / (math.pi * math.sqrt(t * (1.0 - t))), 0, 1)[0]
print(f"  density of I^2 + Q^2 at 1 by convolution: {conv:.7f} (e^-1 = {math.exp(-1):.7f})")
CHECK_CLOSE(f_y1, math.erfc(1), 3 * se_p(math.erfc(1), N_NOISE), "P(I^2 > 1) within 3 s.e.")
CHECK_CLOSE(conv, math.exp(-1), 1e-8, "convolution of two chi-square(1)/2 at 1 = e^-1")
CHECK_CLOSE(integrate.quad(pY, 0, np.inf)[0], 1.0, 1e-8, "p_Y integrates to 1")

# =============================================================================
# 1.3 From I/Q noise to the Rayleigh envelope
# =============================================================================

example("1.13", "Circular complex Gaussian noise")
vI, vQ = float(I103.var()), float(Q103.var())
eIQ = float(np.mean(I103 * Q103))
ez2 = complex(np.mean(Z103**2))
print(f"{N_NOISE} samples of complex_noise (seed 103), power 1")
print(f"  mean I = {I103.mean():+.4f}  mean Q = {Q103.mean():+.4f}")
print(f"  var I = {vI:.4f}  var Q = {vQ:.4f}  (sigma^2 = 0.5)  E[IQ] = {eIQ:+.4f}")
print(f"  E|z|^2 = {P103.mean():.4f}  |E z^2| = {abs(ez2):.4f}")
se_var = math.sqrt(2 * 0.25 / N_NOISE)
CHECK_CLOSE(I103.mean(), 0.0, 3 * SIGMA / math.sqrt(N_NOISE), "mean I")
CHECK_CLOSE(Q103.mean(), 0.0, 3 * SIGMA / math.sqrt(N_NOISE), "mean Q")
CHECK_CLOSE(vI, 0.5, 3 * se_var, "var I within 3 s.e.")
CHECK_CLOSE(vQ, 0.5, 3 * se_var, "var Q within 3 s.e.")
CHECK_CLOSE(eIQ, 0.0, 3 * 0.5 / math.sqrt(N_NOISE), "E[IQ] within 3 s.e.")
CHECK(abs(ez2) < 4e-3, "|E z^2| consistent with 0 (each part has s.e. 1e-3)")
# rotation invariance: e^{i a} z has the same second moments
zr = Z103 * np.exp(1j * 0.9)
CHECK_CLOSE(float(zr.real.var()), 0.5, 3 * se_var, "rotated I variance")

example("1.14", "The polar Jacobian")
r0, f0, hh = 0.8, 1.1, 1e-6
jac = np.array([[(math.cos(f0) * (r0 + hh) - math.cos(f0) * (r0 - hh)) / (2 * hh),
                 (r0 * math.cos(f0 + hh) - r0 * math.cos(f0 - hh)) / (2 * hh)],
                [(math.sin(f0) * (r0 + hh) - math.sin(f0) * (r0 - hh)) / (2 * hh),
                 (r0 * math.sin(f0 + hh) - r0 * math.sin(f0 - hh)) / (2 * hh)]])
det = float(np.linalg.det(jac))
print(f"(r, phi) -> (r cos phi, r sin phi) at r = {r0}, phi = {f0}: |det J| = {abs(det):.8f}")
joint = lambda rr, ff: rr / (2 * math.pi * SIGMA**2) * math.exp(-rr**2 / (2 * SIGMA**2))
marg = integrate.quad(lambda ff: joint(0.7, ff), 0, 2 * math.pi)[0]
total = integrate.dblquad(lambda ff, rr: joint(rr, ff), 0, np.inf, 0, 2 * math.pi)[0]
print(f"integral of p(r, phi) over phi at r = 0.7: {marg:.8f};  Rayleigh p(0.7) = {float(ENV.pdf(0.7)):.8f}")
print(f"integral of p(r, phi) over both: {total:.8f}")
gr = np.linspace(0.0, 6.0, 601)
relerr = float(np.max(np.abs(ENV.pdf(gr[1:]) / stats.rayleigh(scale=SIGMA).pdf(gr[1:]) - 1)))
print(f"statkit.Rayleigh(1/sqrt 2).pdf vs scipy.stats.rayleigh on [0, 6]: max relative difference < 1e-13: {relerr < 1e-13}")
CHECK_CLOSE(abs(det), r0, 1e-8, "|det J| = r")
CHECK_CLOSE(marg, float(ENV.pdf(0.7)), 1e-12, "phase integral gives the Rayleigh density")
CHECK_CLOSE(total, 1.0, 1e-8, "joint density normalized")
CHECK(relerr < 1e-13, "Rayleigh = scipy.stats.rayleigh")

example("1.15", "The phase is uniform and independent of the envelope")
phase = np.angle(Z103)
sector = np.floor((phase + math.pi) / (math.pi / 4)).astype(int) % 8
print("sector (rad)        fraction   P(|z| > 1 | sector)")
for k in range(8):
    sel = sector == k
    frac = float(np.mean(sel))
    cnd = float(np.mean(A103[sel] > 1))
    lo = -math.pi + k * math.pi / 4
    print(f"  [{lo:+.3f}, {lo + math.pi / 4:+.3f})  {frac:.4f}     {cnd:.4f}")
    CHECK_CLOSE(frac, 0.125, 4 * se_p(0.125, N_NOISE), "sector %d fraction within 4 s.e." % k)
    CHECK_CLOSE(cnd, math.exp(-1), 4 * se_p(math.exp(-1), int(sel.sum())), "sector %d conditional within 4 s.e." % k)
    CHECK(abs(frac - 0.125) < 3 * se_p(0.125, N_NOISE) and abs(cnd - math.exp(-1)) < 3 * se_p(math.exp(-1), int(sel.sum())),
          "sector %d: both within 3 s.e. (the text's claim)" % k)
print(f"theory: 1/8 = 0.1250 and e^-1 = {math.exp(-1):.4f} in every sector")

example("1.16", "Envelope moments from a million samples")
n = N_NOISE
mu4 = mu4_quad
print(f"{n} complex samples (seed 103), sigma^2 = 1/2 per quadrature:")
print(f"  fourth central moment of the Rayleigh law (quadrature) mu4 = {mu4:.6f}")
print(f"  mean |z| = {A103.mean():.4f}   (sigma sqrt(pi/2) = {ENV.mean():.6f}; 3 s.e. = {3 * math.sqrt(ENV.var() / n):.4f})")
print(f"  var |z|  = {A103.var():.4f}   ((2 - pi/2) sigma^2 = {ENV.var():.6f}; 3 s.e. = {3 * math.sqrt((mu4 - ENV.var() ** 2) / n):.5f})")
print(f"  median |z| = {np.median(A103):.4f}   (sqrt(ln 2) = {math.sqrt(math.log(2)):.7f})")
CHECK_CLOSE(float(A103.mean()), ENV.mean(), 3 * math.sqrt(ENV.var() / n), "mean envelope within 3 s.e.")
CHECK_CLOSE(float(A103.var()), ENV.var(), 3 * math.sqrt((mu4 - ENV.var() ** 2) / n), "envelope variance within 3 s.e.")
se_med = 1 / (2 * float(ENV.pdf(math.sqrt(math.log(2)))) * math.sqrt(n))
CHECK_CLOSE(float(np.median(A103)), math.sqrt(math.log(2)), 3 * se_med, "median within 3 s.e.")
CHECK_CLOSE(float(A103.mean()), 0.8857, 5e-5, "quoted mean 0.8857")
CHECK_CLOSE(float(A103.var()), 0.2144, 5e-5, "quoted var 0.2144")

example("1.17", "Noise power is exponential")
t100 = math.log(100.0)
print(f"  mean |z|^2 = {P103.mean():.4f}   (1; 3 s.e. = {3 / math.sqrt(n):.4f})")
print(f"  var |z|^2  = {P103.var():.4f}   (1)")
print("  level x        P(|z|^2 > x) simulated   e^(-x)")
for xl, lab in ((1.0, "1 (mean)"), (t100, "ln 100"), (math.log(1e4), "ln 1e4")):
    print(f"  {lab:<12s}   {np.mean(P103 > xl):.6f}               {math.exp(-xl):.6f}")
    CHECK_CLOSE(float(np.mean(P103 > xl)), math.exp(-xl), 3 * se_p(math.exp(-xl), n), "tail at %s within 3 s.e." % lab)
    CHECK_CLOSE(float(np.mean(P103 > xl)), math.exp(-xl), 2 * se_p(math.exp(-xl), n), "tail at %s within 2 s.e. (the text's claim)" % lab)
CHECK_CLOSE(float(P103.mean()), 1.0, 3 / math.sqrt(n), "mean power within 3 s.e.")
CHECK_CLOSE(float(P103.var()), 1.0, 3 * math.sqrt(8 / n), "power variance within 3 s.e. (mu4 = 9, var of var = 8)")
CHECK_CLOSE(float(np.mean(P103 > t100)), 0.00987, 5e-6, "quoted P(> ln 100) = 0.00987")

example("1.18", "A threshold for P_fa = 1e-6")
T = math.log(1e6)
n_over = int(np.sum(P103 > T))
p_gt6 = 1 - sum(math.exp(-1) / math.factorial(k) for k in range(7))
p_ge2 = 1 - 2 * math.exp(-1)
print(f"power threshold T = ln 1e6 = {T:.6f};  Exponential(1).isf(1e-6) = {float(PWR.isf(1e-6)):.6f}")
print(f"envelope threshold sqrt(T) = {math.sqrt(T):.6f} = {math.sqrt(T) / SIGMA:.4f} sigma;"
      f"  Rayleigh.isf(1e-6) = {float(ENV.isf(1e-6)):.6f}")
print(f"samples above T among the {n}: {n_over} (expected 1)")
print(f"Poisson(1): P(count >= 2) = {p_ge2:.4f}, P(count > 6) = {p_gt6:.1e}")
CHECK_CLOSE(float(PWR.sf(T)), 1e-6, 1e-18, "Exponential(1).sf(T) = 1e-6")
CHECK_CLOSE(float(ENV.sf(math.sqrt(T))), float(PWR.sf(T)), 1e-18, "Rayleigh.sf(sqrt T) = Exponential.sf(T)")
CHECK_CLOSE(float(ENV.isf(1e-6)), math.sqrt(T), 1e-12, "Rayleigh.isf")
CHECK(n_over <= 6, "count above T plausible for Poisson(1)")
CHECK_CLOSE(p_gt6, float(stats.poisson(1).sf(6)), 1e-15, "P(> 6) vs scipy")
CHECK_CLOSE(p_ge2, float(stats.binom(n, 1e-6).sf(1)), 1e-6, "Poisson approximation of binomial P(>= 2)")

# =============================================================================
# 1.4 Born's rule and the limits of a single probability space
# =============================================================================

example("1.19", "Born probabilities for the running qubit")
rho = statkit.density_matrix(R)
print(f"r = ({R[0]:.7f}, {R[1]:.7f}, {R[2]:.7f}), |r| = {np.linalg.norm(R):.7f}")
print(f"rho = [[{rho[0, 0].real:.7f}, {rho[0, 1].real:.7f}], [{rho[1, 0].real:.7f}, {rho[1, 1].real:.7f}]]"
      f"  eigenvalues {round(np.linalg.eigvalsh(rho)[0], 7) + 0.0:.7f}, {np.linalg.eigvalsh(rho)[1]:.7f}")
print("axis   (1 + r.n)/2   tr(rho Pi_+)   tr(rho Pi_-)")
for name, ax in AXES.items():
    pb = statkit.born_probability(R, ax)
    print(f"  {name}    {pb:.7f}     {trace_prob(rho, ax):.7f}      {trace_prob(rho, ax, -1):.7f}")
    CHECK_CLOSE(pb, trace_prob(rho, ax), 1e-15, "Born vs trace, %s" % name)
    CHECK_CLOSE(trace_prob(rho, ax) + trace_prob(rho, ax, -1), 1.0, 1e-15, "Pi_+ + Pi_- = 1, %s" % name)
CHECK_CLOSE(statkit.born_probability(R, AXES["x"]), (1 + math.sqrt(3) / 2) / 2, 1e-15, "p_x by hand")
CHECK(np.allclose(np.linalg.eigvalsh(rho), [0, 1], atol=1e-15), "pure state: eigenvalues 0, 1")

example("1.20", "Sweeping the measurement axis")
print("axis angle from z (x-z plane)   P(+1) = born_probability   (1 + cos(alpha - 60 deg))/2")
for deg in range(0, 360, 30):
    a = math.radians(deg)
    pb = statkit.born_probability(R, (math.sin(a), 0, math.cos(a)))
    cf = (1 + math.cos(a - THETA)) / 2
    print(f"  {deg:3d} deg                       {pb:.7f}                  {cf:.7f}")
    CHECK_CLOSE(pb, cf, 1e-15, "sweep at %d deg" % deg)
print(f"  max at 60 deg: {statkit.born_probability(R, R):.7f};  min at 240 deg: "
      f"{statkit.born_probability(R, -R):.7f}")
CHECK_CLOSE(statkit.born_probability(R, -R), 0.0, 1e-15, "P(+1) along -r is 0")

example("1.21", "1000 shots per basis and the inverted Bloch vector")
rng = np.random.default_rng(101)
n_shots = 1000
print(f"{n_shots} shots per basis, seed 101:")
print("  basis   p        up    N p     sd     z-score   r_est = 2 k/N - 1")
r_est = {}
for name, ax in AXES.items():
    dist = statkit.BornOutcomes(R, ax)
    k = int(np.sum(dist.sample(rng, n_shots) == 1))
    sd = math.sqrt(n_shots * dist.p * (1 - dist.p))
    zsc = (k - n_shots * dist.p) / sd
    r_est[name] = 2 * k / n_shots - 1
    print(f"  {name}     {dist.p:.4f}   {k:4d}  {n_shots * dist.p:6.1f}  {sd:5.2f}   {zsc:+.2f}     {r_est[name]:+.3f}")
    CHECK(abs(zsc) < 3, "%s: count within 3 sd" % name)
rv = np.array([r_est["x"], r_est["y"], r_est["z"]])
lam = np.linalg.eigvalsh(statkit.density_matrix(rv))
print(f"estimated Bloch vector ({rv[0]:.3f}, {rv[1]:.3f}, {rv[2]:.3f}), length {np.linalg.norm(rv):.3f}")
print(f"density_matrix of the estimate: eigenvalues {lam[0]:+.4f}, {lam[1]:+.4f}")
CHECK_CLOSE(float(np.linalg.norm(rv)), 1.022, 5e-4, "length 1.022")
CHECK_CLOSE(float(lam[0]), (1 - np.linalg.norm(rv)) / 2, 1e-12, "eigenvalue (1 - |r|)/2")
CHECK(lam[0] < 0, "unphysical: negative eigenvalue")
CHECK([round((r_est[nm] + 1) * n_shots / 2) for nm in "zxy"] == [756, 942, 490], "counts 756, 942, 490")

example("1.22", "Summing over an x outcome that was not measured")
p_direct = trace_prob(rho, AXES["z"])
rho_x = statkit.measure_unread(rho, AXES["x"])
p_via_x = trace_prob(rho_x, AXES["z"])
p_classical = sum(trace_prob(rho, AXES["x"], s) * statkit.born_probability((s, 0, 0), AXES["z"]) for s in (+1, -1))
print(f"P(z+) measured directly: {p_direct:.6f}")
print(f"sum over x outcomes of P(x = s) P(z+ | x = s) = {p_classical:.6f}")
print(f"P(z+) after an unread x measurement: {p_via_x:.6f}")
print(f"difference = {p_direct - p_classical:.6f} = r_z/2 (interference)")
print(f"rho after the unread x measurement = [[{rho_x[0, 0].real:.7f}, {rho_x[0, 1].real:.7f}], "
      f"[{rho_x[1, 0].real:.7f}, {rho_x[1, 1].real:.7f}]]")
CHECK_CLOSE(p_direct, 0.75, 1e-15, "direct = (1 + r_z)/2")
CHECK_CLOSE(p_via_x, 0.5, 1e-15, "via x = 1/2")
CHECK_CLOSE(p_classical, 0.5, 1e-15, "total probability over x = 1/2")
CHECK_CLOSE(p_direct - p_via_x, R[2] / 2, 1e-15, "difference = r_z/2")
CHECK(np.allclose(rho_x, statkit.density_matrix((R[0], 0, 0)), atol=1e-15), "Bloch vector after unread x = (r_x, 0, 0)")

example("1.23", "Unread measurements, shot by shot and along other axes")
rng = np.random.default_rng(102)
m = 100_000
direct = statkit.BornOutcomes(R, (0, 0, 1)).sample(rng, m)
x_out = statkit.BornOutcomes(R, (1, 0, 0)).sample(rng, m)
z_after = np.where(x_out == 1, statkit.BornOutcomes((1, 0, 0), (0, 0, 1)).sample(rng, m),
                   statkit.BornOutcomes((-1, 0, 0), (0, 0, 1)).sample(rng, m))
f_direct, f_via = float(np.mean(direct == 1)), float(np.mean(z_after == 1))
se_d, se_v = math.sqrt(0.75 * 0.25 / m), math.sqrt(0.25 / m)
print(f"Monte Carlo, {m} shots each (seed 102): direct {f_direct:.4f}, via x {f_via:.4f}"
      f" (3 s.e. = {3 * se_d:.4f}, {3 * se_v:.4f})")
CHECK_CLOSE(f_direct, 0.75, 3 * se_d, "MC direct within 3 s.e.")
CHECK_CLOSE(f_via, 0.5, 3 * se_v, "MC via x within 3 s.e.")
print("intermediate axis beta (x-z plane)   P(z+) after it, unread   (1 + cos(beta - 60) cos beta)/2")
for deg in range(0, 181, 30):
    b = math.radians(deg)
    nb = (math.sin(b), 0, math.cos(b))
    pa = trace_prob(statkit.measure_unread(rho, nb), AXES["z"])
    cf = (1 + math.cos(b - THETA) * math.cos(b)) / 2
    print(f"  {deg:3d} deg                            {pa:.6f}                 {cf:.6f}")
    CHECK_CLOSE(pa, cf, 1e-15, "unread measurement along beta = %d" % deg)

example("1.24", "No joint model for the singlet")
psi = np.array([0, 1, -1, 0], complex) / math.sqrt(2)                # (|01> - |10>)/sqrt 2


def corr(a, b):
    na = math.sin(a) * statkit.PAULI[0] + math.cos(a) * statkit.PAULI[2]
    nb = math.sin(b) * statkit.PAULI[0] + math.cos(b) * statkit.PAULI[2]
    return float((psi.conj() @ np.kron(na, nb) @ psi).real)


a1, a2, b1, b2 = 0.0, math.pi / 2, math.pi / 4, 3 * math.pi / 4
S = corr(a1, b1) - corr(a1, b2) + corr(a2, b1) + corr(a2, b2)
vals = [A * B - A * B2 + A2 * B + A2 * B2 for A, A2, B, B2 in product((1, -1), repeat=4)]
rng = np.random.default_rng(106)
wts = rng.dirichlet(np.ones(16), 20000)
mix_max = float(np.max(np.abs(wts @ np.array(vals, float))))
print("singlet, a = 0, a' = pi/2, b = pi/4, b' = 3pi/4 (x-z plane):")
print(f"  E(a, b) = {corr(a1, b1):+.6f}  E(a, b') = {corr(a1, b2):+.6f}  E(a', b) = {corr(a2, b1):+.6f}"
      f"  E(a', b') = {corr(a2, b2):+.6f}")
print(f"  S = E(a,b) - E(a,b') + E(a',b) + E(a',b') = {S:+.6f}   (2 sqrt 2 = {2 * math.sqrt(2):.6f})")
print(f"16 deterministic assignments (A, A', B, B'): S takes only the values {' and '.join(f'{v:+d}' for v in sorted(set(vals)))}")
print(f"20000 random mixtures of them (seed 106): max |S| = {mix_max:.4f}")
CHECK_CLOSE(corr(a1, b1), -math.cos(a1 - b1), 1e-15, "E(a, b) = -cos(a - b)")
CHECK_CLOSE(S, -2 * math.sqrt(2), 1e-14, "S = -2 sqrt 2")
CHECK(sorted(set(vals)) == [-2, 2], "deterministic S = +-2")
CHECK(mix_max <= 2.0, "mixtures obey |S| <= 2")

example("1.25", "What an alarm means")
post = float(statkit.bayes_posterior(PRIOR, P_D, P_FA))
lr = P_D / P_FA
odds = lr * PRIOR / (1 - PRIOR)
p_alarm = P_D * PRIOR + P_FA * (1 - PRIOR)
print(f"prior 1e-6, P_d = 0.9, P_fa = 1e-6")
print(f"  P(alarm) = P_d prior + P_fa (1 - prior) = {p_alarm:.7e}")
print(f"  P(target | alarm) = {post:.7f}")
print(f"  likelihood ratio P_d/P_fa = {lr:.0f}; prior odds {PRIOR / (1 - PRIOR):.7e}; posterior odds = {odds:.6f}")
CHECK_CLOSE(post, odds / (1 + odds), 1e-15, "Bayes vs odds form")
CHECK_CLOSE(post, P_D * PRIOR / p_alarm, 1e-15, "Bayes from total probability")
CHECK_CLOSE(post, 0.9 / 1.899999, 1e-12, "0.9/1.899999")
CHECK_CLOSE(post, 0.4736845, 5e-8, "quoted 0.4736845")

example("1.26", "Twenty thousand simulated scans")
rng = np.random.default_rng(104)
scans = 20_000
true_alarms = int(rng.binomial(scans, P_D))
false_alarms = int(rng.binomial(scans * (10**6 - 1), P_FA))
frac = true_alarms / (true_alarms + false_alarms)
et, ef = scans * P_D, scans * (10**6 - 1) * P_FA
se = math.sqrt(ef**2 * et * (1 - P_D) + et**2 * ef * (1 - P_FA)) / (et + ef) ** 2
print(f"{scans} scans of 10^6 cells, one target (seed 104):")
print(f"  target alarms {true_alarms} (expected {et:.0f}), false alarms {false_alarms} (expected {ef:.0f})")
print(f"  fraction of alarms that are real {frac:.4f} (Bayes {post:.4f}; 3 s.e. = {3 * se:.4f})")
CHECK_CLOSE(frac, post, 3 * se, "simulated fraction within 3 s.e. (delta method)")
CHECK_CLOSE(true_alarms, et, 3 * math.sqrt(scans * P_D * (1 - P_D)), "target alarms within 3 s.e.")
CHECK_CLOSE(false_alarms, ef, 3 * math.sqrt(ef), "false alarms within 3 s.e.")

example("1.27", "Two looks, and the number of cells per target")
print("cells per target   P(target | 1 alarm)   P(target | 2 alarms)   [P_d = 0.9, P_fa = 1e-6]")
for cells in (1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9):
    one = float(statkit.bayes_posterior(1 / cells, P_D, P_FA))
    two = float(statkit.bayes_posterior(1 / cells, P_D**2, P_FA**2))
    print(f"  {cells:8.0e}         {one:.7f}             {two:.8f}")
    o1 = (P_D / P_FA) * (1 / cells) / (1 - 1 / cells)
    o2 = (P_D / P_FA) ** 2 * (1 / cells) / (1 - 1 / cells)
    CHECK_CLOSE(one, o1 / (1 + o1), 1e-14, "one alarm, %g cells" % cells)
    CHECK_CLOSE(two, o2 / (1 + o2), 1e-14, "two alarms, %g cells" % cells)
post2 = float(statkit.bayes_posterior(PRIOR, P_D**2, P_FA**2))
CHECK_CLOSE(post2, 0.99999877, 5e-9, "two alarms at 1e6 cells: 0.99999877")

# =============================================================================
# Exercise answers
# =============================================================================

print("\n--- Exercise answers")
# 1.1
ex1 = 3 * p * q**2
print(f"ex1.1: P(exactly one up in three z shots) = {ex1:.6f}")
CHECK_CLOSE(ex1, float(stats.binom(3, p).pmf(1)), 1e-15, "ex1.1")
CHECK_CLOSE(ex1 + q**3 + at_least_two, 1.0, 1e-15, "ex1.1 partition")
# 1.2 three cells by inclusion-exclusion
three = 3 * P_FA - 3 * P_FA**2 + P_FA**3
CHECK_CLOSE(three, -math.expm1(3 * math.log1p(-P_FA)), 1e-21, "ex1.2 three-cell inclusion-exclusion")
# 1.4 pairwise but not mutual independence, two y shots (p_y = 1/2), by enumeration
py = statkit.born_probability(R, AXES["y"])
outs = {(a, b): py ** ((a == 1) + (b == 1)) * (1 - py) ** ((a == -1) + (b == -1)) for a in (1, -1) for b in (1, -1)}
ev = {"A": lambda a, b: a == 1, "B": lambda a, b: b == 1, "C": lambda a, b: a == b}
P1 = {k: sum(v for w, v in outs.items() if f(*w)) for k, f in ev.items()}
P2 = {k1 + k2: sum(v for w, v in outs.items() if ev[k1](*w) and ev[k2](*w)) for k1, k2 in ("AB", "AC", "BC")}
PABC = sum(v for w, v in outs.items() if all(f(*w) for f in ev.values()))
print(f"ex1.4: P(A) = P(B) = P(C) = {P1['A']:.2f}; pairs {P2['AB']:.2f}; P(ABC) = {PABC:.2f} vs product {P1['A'] * P1['B'] * P1['C']:.3f}")
CHECK(all(abs(P2[k] - P1[k[0]] * P1[k[1]]) < 1e-15 for k in P2), "ex1.4 pairwise independent")
CHECK(abs(PABC - 0.25) < 1e-15 and abs(P1["A"] * P1["B"] * P1["C"] - 0.125) < 1e-15, "ex1.4 not mutually independent")
# 1.5
ex5 = math.erfc(1) / math.exp(-1)
print(f"ex1.5: P(|I| > 1 | |z| > 1) = erfc(1) e = {ex5:.7f}")
CHECK_CLOSE(ex5, float(np.mean(np.abs(I103[A103 > 1]) > 1)), 3 * se_p(ex5, int(np.sum(A103 > 1))), "ex1.5 vs simulation")
# 1.6
p_mx = 1 - p_x_total
lr6 = 0.5 / (1 - p_x_given["r"])
print(f"ex1.6: P(-x) = {p_mx:.8f}; P(setting +z | -x) = {w_z * 0.5 / p_mx:.7f}; LR = {lr6:.2f}")
CHECK_CLOSE(w_z * 0.5 / p_mx, float(statkit.bayes_posterior(w_z, 0.5, 1 - p_x_given["r"])), 1e-15, "ex1.6")
CHECK_CLOSE(1 - p_x_given["r"], 0.0669873, 1e-7, "ex1.6 P(-x | r)")
CHECK_CLOSE(lr6, 7.46, 0.005, "ex1.6 LR 7.46")
# 1.7 two +x outcomes
post2x = float(statkit.bayes_posterior(w_z, 0.25, p_x_given["r"] ** 2))
lr2 = 0.25 / p_x_given["r"] ** 2
print(f"ex1.7: two +x shots: LR = {lr2:.7f}, P(setting +z | ++) = {post2x:.7f}")
CHECK_CLOSE(post2x, lr2 * prior_odds / (1 + lr2 * prior_odds), 1e-15, "ex1.7")
# 1.7 (second part: the posterior of Example 1.6)
CHECK_CLOSE(post_z, 0.187, 5e-4, "ex1.7 0.187")
# 1.8
print(f"ex1.8: Exponential(1) median = ln 2 = {float(PWR.ppf(0.5)):.7f}; P(power > mean) = e^-1 = {float(PWR.sf(1.0)):.7f}")
CHECK_CLOSE(float(PWR.ppf(0.5)), math.log(2), 1e-15, "ex1.8 median")
# 1.9 cdf at the jump of the two-point law
CHECK(float(bz.cdf(np.nextafter(1.0, 0))) == 0.25 and float(bz.cdf(1.0)) == 1.0, "ex1.9 P(X < 1) = 0.25, P(X <= 1) = 1")
# 1.10 E|z|^2 by linearity
CHECK_CLOSE(2 * SIGMA**2, 1.0, 1e-15, "ex1.10")
# 1.11 count variance maximal at p = 1/2
print(f"ex1.11: sd of counts at p = 1/2: {math.sqrt(1000 * 0.25):.2f}")
CHECK_CLOSE(math.sqrt(1000 * 0.25), 15.81, 0.005, "ex1.11")
# 1.12 significance of the sd difference in Example 1.10 (x basis)
rng = np.random.default_rng(105)
sd_x = None
for name, ax in AXES.items():
    b = statkit.BornOutcomes(R, ax)
    counts = np.sum(b.sample(rng, runs * n_shots).reshape(runs, n_shots) == 1, axis=1)
    if name == "x":
        sd_x = float(counts.std(ddof=1))
sd_th_x = math.sqrt(1000 * p_x_given["r"] * (1 - p_x_given["r"]))
se_sd = sd_th_x / math.sqrt(2 * (runs - 1))
zz = (sd_th_x - sd_x) / se_sd
print(f"ex1.12: s.e. of sd = {se_sd:.3f}; difference {sd_th_x - sd_x:.2f} = {zz:.1f} s.e.; two-sided P = {math.erfc(zz / math.sqrt(2)):.2f}")
CHECK_CLOSE(se_sd, 0.125, 5e-4, "ex1.12 s.e. 0.125")
CHECK_CLOSE(zz, 1.4, 0.05, "ex1.12 1.4 s.e.")
CHECK_CLOSE(math.erfc(zz / math.sqrt(2)), 0.18, 0.005, "ex1.12 18 %")
# 1.13 dB density: L = 10 log10 P
cL = 10 / math.log(10)
pL = lambda L: math.exp(L / cL - math.exp(L / cL)) / cL
massL = integrate.quad(pL, -200, 30, limit=200)[0]
below30 = -math.expm1(-1e-3)
print(f"ex1.13: density of L = 10 log10 P: integral {massL:.7f}; P(L > 10 dB) = e^-10 = {math.exp(-10):.3e} (1 in {math.exp(10):.0f});"
      f" P(L < -30 dB) = {below30:.7f}")
CHECK_CLOSE(massL, 1.0, 1e-8, "ex1.13 mass")
CHECK_CLOSE(integrate.quad(pL, 10, 40)[0], math.exp(-10), 1e-12, "ex1.13 tail")
CHECK_CLOSE(integrate.quad(pL, -200, -30, epsabs=1e-14, epsrel=1e-12, limit=200)[0], below30, 1e-9, "ex1.13 lower tail")
grid_L = np.linspace(-5, 5, 10001)
CHECK(abs(grid_L[np.argmax([pL(v) for v in grid_L])]) < 1e-9, "ex1.13 mode at 0 dB")
# 1.14 naive mass for general sigma: sqrt(2 pi) sigma = 2 E r
for s in (0.5, 1.0, 2.0):
    mn = integrate.quad(lambda P, s=s: float(statkit.Rayleigh(s).pdf(math.sqrt(P))), 0, np.inf)[0]
    CHECK_CLOSE(mn, math.sqrt(2 * math.pi) * s, 1e-8, "ex1.14 naive mass, sigma = %g" % s)
print(f"ex1.14: naive mass sqrt(2 pi) sigma: sigma = 1 gives {math.sqrt(2 * math.pi):.7f}")
# 1.15 inverse transform: Rayleigh.sample = sqrt(-ln(1 - U)) on the same uniforms
u = np.random.default_rng(108).random(1000)
CHECK(np.allclose(ENV.sample(np.random.default_rng(108), 1000), np.sqrt(-np.log1p(-u)), rtol=1e-14, atol=0),
      "ex1.15 Rayleigh.sample = sqrt(-ln(1 - U))")
# 1.16 (THEORY ex 2)
print(f"ex1.16: P(|z| > 1) = exp(-1) = {math.exp(-1):.7f}")
CHECK_CLOSE(float(ENV.sf(1.0)), float(stats.rayleigh(scale=SIGMA).sf(1.0)), 1e-15, "ex1.16")
# 1.17 radar-book convention sigma = 1 per quadrature
e1 = statkit.Rayleigh(1.0)
print(f"ex1.17: sigma = 1: mean {e1.mean():.6f}, median {float(e1.ppf(0.5)):.6f}, threshold for 1e-6 {float(e1.isf(1e-6)):.4f}")
CHECK_CLOSE(float(e1.isf(1e-6)), math.sqrt(T) / SIGMA, 1e-12, "ex1.17 threshold in sigma units is convention-free")
CHECK_CLOSE(e1.mean(), 1.253314, 5e-7, "ex1.17 mean")
CHECK_CLOSE(float(e1.ppf(0.5)), 1.177410, 5e-7, "ex1.17 median")
# 1.18 faulty receiver: E z^2 = 0.6 - 0.4; phase concentrates near 0 and pi
rng = np.random.default_rng(109)
zf = math.sqrt(0.6) * rng.standard_normal(200_000) + 1j * math.sqrt(0.4) * rng.standard_normal(200_000)
near0 = float(np.mean(np.abs(np.cos(np.angle(zf))) > math.cos(math.pi / 4)))
print(f"ex1.18: faulty receiver: E z^2 = {complex(np.mean(zf**2)).real:.3f}; phase within 45 deg of 0 or pi: {near0:.3f} (uniform 0.5)")
CHECK_CLOSE(complex(np.mean(zf**2)).real, 0.2, 3 * math.sqrt(2 * (0.36 + 0.16) / 200_000), "ex1.18 E z^2")
CHECK(near0 > 0.55, "ex1.18 phase not uniform")
CHECK_CLOSE(near0, 0.565, 5e-4, "ex1.18 quoted 56.5 %")
# 1.19 (THEORY ex 4)
med = math.sqrt(math.log(2))
print(f"ex1.19: median envelope sigma sqrt(2 ln 2) = sqrt(ln 2) = {med:.7f}; ratio to mean {med / ENV.mean():.4f}")
CHECK_CLOSE(med, float(stats.rayleigh(scale=SIGMA).median()), 1e-15, "ex1.19")
CHECK_CLOSE(float(ENV.ppf(0.5)), med, 1e-15, "ex1.19 ppf")
# 1.20 thresholds for P_fa = 1e-4 and 1e-8
T4, T8 = math.log(1e4), math.log(1e8)
db46, db68 = 10 * math.log10(T / T4), 10 * math.log10(T8 / T)
print(f"ex1.20: P_fa = 1e-4: T = {T4:.7f}, sqrt T = {math.sqrt(T4):.7f}; P_fa = 1e-8: T = {T8:.7f};"
      f" steps {math.log(100):.2f}, {db46:.2f} dB, {db68:.2f} dB")
CHECK_CLOSE(float(PWR.isf(1e-4)), T4, 1e-12, "ex1.20")
CHECK_CLOSE(db46, 1.76, 0.005, "ex1.20 1.76 dB")
CHECK_CLOSE(db68, 1.25, 0.005, "ex1.20 1.25 dB")
# 1.21 relative s.e. of a MC estimate of 1e-6
for ns in (1e6, 1e8):
    print(f"ex1.21: N = {ns:.0e}: relative s.e. of the frequency = {math.sqrt((1 - 1e-6) / (ns * 1e-6)):.4f}")
# 1.22 (THEORY ex 1)
p_ex1 = statkit.born_probability(R, (1, 1, 0))
print(f"ex1.22: r.n = {2 * p_ex1 - 1:.7f}, P(+) along (1, 1, 0)/sqrt 2 = {p_ex1:.7f}; along r/|r|: {statkit.born_probability(R, R):.7f}")
CHECK_CLOSE(p_ex1, trace_prob(rho, (1, 1, 0)), 1e-15, "ex1.22")
CHECK_CLOSE(p_ex1, (1 + math.sin(THETA) / math.sqrt(2)) / 2, 1e-15, "ex1.22 by hand")
# 1.23 mixed state r/2
rh = R / 2
print(f"ex1.23: r/2: p_z = {statkit.born_probability(rh, AXES['z']):.4f}, p_x = {statkit.born_probability(rh, AXES['x']):.7f},"
      f" largest P(+1) = {statkit.born_probability(rh, rh):.4f}")
CHECK_CLOSE(statkit.born_probability(rh, rh), 0.75, 1e-15, "ex1.23 max")
CHECK_CLOSE(statkit.born_probability(rh, AXES["x"]), 0.7165064, 5e-8, "ex1.23 p_x")
# 1.24 sd of r_est and of |r_est|
sds = {nm: 2 * math.sqrt(statkit.born_probability(R, ax) * (1 - statkit.born_probability(R, ax)) / 1000) for nm, ax in AXES.items()}
sd_len = math.sqrt(R[0] ** 2 * sds["x"] ** 2 + R[2] ** 2 * sds["z"] ** 2)
print(f"ex1.24: sd of r_est: z {sds['z']:.4f}, x {sds['x']:.4f}, y {sds['y']:.4f}; first-order sd of |r_est| = {sd_len:.4f}")
rng = np.random.default_rng(107)
ks = {nm: rng.binomial(1000, statkit.born_probability(R, ax), 100_000) for nm, ax in AXES.items()}
lens = np.sqrt((2 * ks["x"] / 1000 - 1) ** 2 + (2 * ks["y"] / 1000 - 1) ** 2 + (2 * ks["z"] / 1000 - 1) ** 2)
f_out = float(np.mean(lens > 1))
print(f"ex1.24: simulated (seed 107, 100000 repetitions): P(|r_est| > 1) = {f_out:.3f}")
CHECK_CLOSE(f_out, 0.522, 5e-4, "ex1.24 0.522")
# exact: sum over the x and z counts, binomial tail of the y count (as in Example 6.26)
kk = np.arange(1001)
px, pz = (stats.binom.pmf(kk, 1000, statkit.born_probability(R, AXES[nm])) for nm in ("x", "z"))
rest = 1 - (2 * kk[:, None] / 1000 - 1) ** 2 - (2 * kk[None, :] / 1000 - 1) ** 2
lim = np.sqrt(np.clip(rest, 0, None))
lo_, hi_ = np.ceil(1000 * (1 - lim) / 2 - 1e-9) - 1, np.floor(1000 * (1 + lim) / 2 + 1e-9)
py = statkit.born_probability(R, AXES["y"])
p_in = stats.binom.cdf(hi_, 1000, py) - stats.binom.cdf(lo_, 1000, py)
p_out = float(px @ np.where(rest < 0, 1.0, 1 - p_in) @ pz)
print(f"ex1.24: exact (three binomial laws): P(|r_est| > 1) = {p_out:.4f}")
CHECK_CLOSE(p_out, 0.5189, 5e-5, "ex1.24 exact 0.5189")
CHECK_CLOSE(f_out, p_out, 3 * math.sqrt(p_out * (1 - p_out) / 100_000), "ex1.24 simulation within 3 s.e. of the exact value")
CHECK(f_out > 0.5, "ex1.24: more than half of inversions leave the ball")
CHECK_CLOSE(sd_len, 0.0194, 5e-5, "ex1.24 sd of length")
# 1.25 beta = 30 deg
b30 = math.radians(30)
print(f"ex1.25: beta = 30 deg: projected r_z = {math.cos(b30 - THETA) * math.cos(b30):.4f}, P(z+) = {(1 + math.cos(b30 - THETA) * math.cos(b30)) / 2:.6f}")
CHECK_CLOSE(math.cos(b30 - THETA) * math.cos(b30), 0.75, 1e-15, "ex1.25")
# 1.26 interference for r/2
rhoh = statkit.density_matrix(rh)
interf = trace_prob(rhoh, AXES["z"]) - trace_prob(statkit.measure_unread(rhoh, AXES["x"]), AXES["z"])
print(f"ex1.26: r/2: direct {trace_prob(rhoh, AXES['z']):.3f}, after unread x {trace_prob(statkit.measure_unread(rhoh, AXES['x']), AXES['z']):.3f},"
      f" interference {interf:.3f}")
CHECK_CLOSE(interf, 0.125, 1e-15, "ex1.26 interference")
# 1.28 (THEORY ex 3)
print(f"ex1.28: two independent alarms: likelihood ratio {(P_D / P_FA) ** 2:.2e}, P(target | 2 alarms) = {post2:.8f}")
odds2 = (P_D / P_FA) ** 2 * PRIOR / (1 - PRIOR)
CHECK_CLOSE(post2, odds2 / (1 + odds2), 1e-15, "ex1.28")
# 1.29 prior 1e-3
p30 = float(statkit.bayes_posterior(1e-3, P_D, P_FA))
print(f"ex1.29: prior 1e-3: P(target | alarm) = {p30:.7f}")
CHECK_CLOSE(p30, 0.9e-3 / (0.9e-3 + 1e-6 * 0.999), 1e-15, "ex1.29")
# 1.30 P_fa for posterior 0.99
pfa99 = P_D * PRIOR / (99 * (1 - PRIOR))
print(f"ex1.30: P_fa for P(target | alarm) = 0.99: {pfa99:.4e}; threshold ln(1/P_fa) = {math.log(1 / pfa99):.4f}")
CHECK_CLOSE(float(statkit.bayes_posterior(PRIOR, P_D, pfa99)), 0.99, 1e-12, "ex1.30")
# text claims checked here: one-alarm posterior crosses 1/2 at cells = LR; sd units in 1.19; 1.29 band
CHECK_CLOSE(float(statkit.bayes_posterior(1 / (P_D / P_FA + 1), P_D, P_FA)), 0.5, 1e-12, "posterior 1/2 at prior odds = 1/LR")
CHECK_CLOSE((ENV.mean() - float(A103.mean())) / math.sqrt(ENV.var() / n), 1.0, 0.1, "mean envelope about 1 s.e. low")
CHECK(abs(frac - post) < 0.15 * 3 * se, "simulated fraction well inside its 3 s.e. band")
CHECK_CLOSE(math.sqrt((mu4 - ENV.var() ** 2) / n), 0.00032, 5e-6, "s.e. of the envelope variance 0.00032")

sys.exit(book_finish(1))
