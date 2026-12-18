"""ch03.py - the worked examples of Chapter 3, Limit Theorems.

Prints the output quoted in book/03-limit-theorems.md and checks every
number the chapter states against an independent value: a hand formula, a
quadrature, a closed form, a second method or a seeded Monte Carlo judged
by its standard error.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import statkit

from scipy import integrate, optimize, special, stats

THETA = math.pi / 3
BLOCH = np.array([math.sin(THETA), 0.0, math.cos(THETA)])   # the course's qubit
PFA = 1e-6
Z6 = float(stats.norm.isf(PFA))                            # 4.753424
PHI0 = 1 / math.sqrt(2 * math.pi)
RHO_EXP = 12 / math.e - 2                                  # E|X - 1|^3, unit exponential
EDGE = 2 * PHI0 / 6                                        # gamma phi(0)/6 with gamma = 2
SD_K = math.sqrt(1000 * 0.75 * 0.25)                       # sd of the z-up count of 1000 shots


def mc_tol(p, n, k=3.0):
    """k standard errors of a Monte Carlo probability p from n trials."""
    return k * math.sqrt(p * (1.0 - p) / n)


def binom_tail_two_sided(n, p, d):
    """P(|K - np| >= d) for K ~ Binomial(n, p), np an integer, by summing the pmf."""
    m = round(n * p)
    inside = sum(math.comb(n, j) * p**j * (1 - p) ** (n - j) for j in range(m - d + 1, m + d))
    return 1.0 - inside


def std_gamma_cdf(n):
    """Distribution function of the standardized sum of n unit exponentials."""
    g = statkit.Gamma(n)
    return lambda u: g.cdf(n + u * math.sqrt(n))


GRID = np.linspace(-8, 8, 160_001)


def iqr(v):
    return float(np.subtract(*np.percentile(v, [75, 25])))


# =============================================================================
# 3.1 The law of large numbers
# =============================================================================

example("3.1", "The 1/sqrt(N) law for the z-up fraction")
p_z = statkit.born_probability(BLOCH, [0, 0, 1])
CHECK_CLOSE(p_z, (1 + math.cos(THETA)) / 2, 1e-15, "p_z = (1 + cos theta)/2")
rng = np.random.default_rng(311)
M = 2000
print(f"p_z = {p_z:.2f}; 2000 experiments of N shots each (seed 311)")
print("     N   mean fraction   sd observed   sqrt(pq/N)")
for n in (10, 100, 1000):
    shots = statkit.BornOutcomes(BLOCH, [0, 0, 1]).sample(rng, M * n).reshape(M, n)
    frac = ((shots + 1) / 2).mean(axis=1)
    sd_pred = math.sqrt(p_z * (1 - p_z) / n)
    sd_obs = float(frac.std(ddof=1))
    kurt = (1 - 6 * p_z * (1 - p_z)) / (n * p_z * (1 - p_z))  # excess kurtosis of the fraction
    print(f"  {n:4d}   {frac.mean():.5f}         {sd_obs:.5f}       {sd_pred:.5f}")
    CHECK_CLOSE(frac.mean(), p_z, 3 * sd_pred / math.sqrt(M), f"N = {n}: mean fraction within 3 s.e. of p")
    CHECK_CLOSE(sd_obs, sd_pred, 3 * sd_pred * math.sqrt((kurt + 2) / (4 * M)), f"N = {n}: sd within 3 s.e. of sqrt(pq/N)")
    CHECK_CLOSE(sd_obs, sd_pred, 2 * sd_pred * math.sqrt((kurt + 2) / (4 * M)), f"N = {n}: sd within 2 s.e. (the text's claim)")
CHECK_CLOSE(1000 * math.sqrt(p_z * (1 - p_z) / 1000), 13.693064, 1e-6, "sd of K at N = 1000 is 13.693")
print(f"K = 750 +- {math.sqrt(1000 * p_z * (1 - p_z)):.3f} counts at N = 1000")

example("3.2", "Markov and Chebyshev at a radar threshold")
T1 = math.log(1 / PFA)
markov = 1.0 / T1
cheb = 1.0 / (T1 - 1) ** 2
exact1 = float(statkit.Exponential(1.0).sf(T1))
print(f"unit-mean exponential power, threshold T = ln 1e6 = {T1:.4f}")
print(f"  Markov     P(X >= T) <= E X / T        = {markov:.6f}")
print(f"  Chebyshev  P(|X - 1| >= T - 1) <= 1/(T - 1)^2 = {cheb:.6f}")
print(f"  exact      e^-T                        = {exact1:.1e}")
t_cheb = 1 + 1 / math.sqrt(PFA)
print(f"  threshold Chebyshev needs for 1e-6: 1 + 1/sqrt(1e-6) = {t_cheb:.0f} ({10 * math.log10(t_cheb):.1f} dB);"
      f" exact {10 * math.log10(T1):.2f} dB")
CHECK_CLOSE(exact1, math.exp(-T1), 1e-20, "exponential tail e^-T")
CHECK_CLOSE(exact1, 1e-6, 1e-18, "T = ln 1e6 gives P_fa = 1e-6")
CHECK(markov > cheb > exact1, "Markov > Chebyshev > exact")
CHECK_CLOSE(markov, 0.072382, 1e-6, "Markov bound 1/ln 1e6")
CHECK_CLOSE(cheb, 0.0060887, 1e-7, "Chebyshev bound 1/(T - 1)^2")
CHECK_CLOSE(10 * math.log10(t_cheb), 30.0, 1e-3, "Chebyshev threshold 1001 = 30.0 dB")
CHECK_CLOSE(10 * math.log10(T1), 11.40, 0.005, "exact threshold 11.40 dB")

example("3.3", "The weak law along one record of shots")
rng = np.random.default_rng(312)
rec = statkit.BornOutcomes(BLOCH, [0, 0, 1]).sample(rng, 100_000)
k_run = np.cumsum((rec + 1) // 2)
print("one record of 100000 z shots (seed 312)")
print("       n     K_n/n     |K_n/n - p|   sqrt(pq/n)   Chebyshev 95 % radius")
for n in (10, 100, 1000, 10_000, 100_000):
    f = k_run[n - 1] / n
    sd = math.sqrt(p_z * (1 - p_z) / n)
    rad = math.sqrt(p_z * (1 - p_z) / (0.05 * n))
    print(f"  {n:6d}   {f:.5f}    {abs(f - p_z):.5f}       {sd:.5f}      {rad:.5f}")
    CHECK(abs(f - p_z) < rad, "n = %d: deviation inside the Chebyshev 95 %% radius", n)
    CHECK_CLOSE(rad, sd * math.sqrt(20), 1e-12, "Chebyshev radius = sqrt(20) sd")
print(f"Chebyshev radius / sd = sqrt(20) = {math.sqrt(20):.3f}; the normal 95 % radius is 1.960 sd")

example("3.4", "Hoeffding's lemma for one shot")
q_z = 1 - p_z
print("Bernoulli(0.75): K(theta) = ln E exp(theta (X - p)) against theta^2/8 and pq theta^2/2")
print("  theta   K(theta)    pq theta^2/2   theta^2/8")
for th in (0.5, 1.0, 2.0, 4.0, 8.0):
    kk = math.log(q_z + p_z * math.exp(th)) - th * p_z
    print(f"  {th:4.1f}    {kk:.6f}    {p_z * q_z * th**2 / 2:.6f}       {th**2 / 8:.6f}")
    CHECK(kk <= th**2 / 8, "Hoeffding's lemma at theta = %g", th)
ths = np.linspace(-30, 30, 60_001)
kks = np.log(q_z + p_z * np.exp(ths)) - ths * p_z
CHECK(bool(np.all(kks <= ths**2 / 8 + 1e-15)), "Hoeffding's lemma on a grid of theta in [-30, 30]")
h = 1e-4
k2 = (math.log(q_z + p_z * math.exp(h)) - 2 * 0 + math.log(q_z + p_z * math.exp(-h))) / h**2
CHECK_CLOSE(k2, p_z * q_z, 1e-6, "K''(0) = pq by central difference")
print(f"K''(0) = {k2:.5f} = pq; the lemma uses the largest Bernoulli variance, 1/4")

example("3.5", "Four answers to one question")
n, eps = 1000, 0.05
sd = math.sqrt(n * p_z * q_z)
cheb = p_z * q_z / (n * eps**2)
hoef = 2 * math.exp(-2 * n * eps**2)
exact = float(statkit.Binomial(n, p_z).cdf(700) + statkit.Binomial(n, p_z).sf(799))
normal = 2 * float(stats.norm.sf((eps * n - 0.5) / sd))
print(f"N = 1000 shots, p = 0.75: P(|K/N - p| >= 0.05)")
print(f"  Chebyshev  <= {cheb:.4f}")
print(f"  Hoeffding  <= {hoef:.6f}")
print(f"  exact         {exact:.3e}")
print(f"  normal        {normal:.3e}  (continuity-corrected)")
print(f"50 counts = {eps * n / sd:.2f} sd; Chebyshev/exact = {cheb / exact:.0f}, Hoeffding/exact = {hoef / exact:.1f},"
      f" normal/exact = {normal / exact:.4f}")
rng = np.random.default_rng(301)
reps = 400_000
kk = rng.binomial(n, p_z, reps)
f_mc = float(np.mean(np.abs(kk - n * p_z) >= eps * n))
print(f"Monte Carlo, {reps} repetitions (seed 301): {f_mc:.3e} (3 s.e. = {mc_tol(exact, reps):.1e})")
CHECK_CLOSE(exact, binom_tail_two_sided(n, p_z, 50), 1e-14, "exact tail by summing the pmf")
CHECK_CLOSE(exact, float(stats.binom.cdf(700, n, p_z) + stats.binom.sf(799, n, p_z)), 1e-15, "exact tail by scipy")
CHECK_CLOSE(normal / exact, 1.0, 0.01, "continuity-corrected normal within 1 %")
CHECK(cheb >= hoef >= exact, "Chebyshev >= Hoeffding >= exact")
CHECK_CLOSE(f_mc, exact, mc_tol(exact, reps), "Monte Carlo within 3 s.e.")
CHECK_CLOSE(cheb, 0.075, 1e-12, "Chebyshev pq/(N eps^2)")
CHECK_CLOSE(hoef, 2 * math.exp(-5), 1e-15, "Hoeffding 2e^-5")

example("3.6", "The continuity correction and the two tails")
lower = float(stats.binom.cdf(700, n, p_z))
upper = float(stats.binom.sf(799, n, p_z))
plain = 2 * float(stats.norm.sf(50 / sd))
one_cc = float(stats.norm.sf(49.5 / sd))
print(f"exact lower tail P(K <= 700) = {lower:.4e}")
print(f"exact upper tail P(K >= 800) = {upper:.4e}   (lower/upper = {lower / upper:.3f})")
print(f"normal, one tail, z = 49.5/13.693: {one_cc:.4e}")
print(f"normal two-sided without correction (z = 50/13.693 = {50 / sd:.4f}): {plain:.3e}, ratio to exact {plain / exact:.4f}")
print(f"normal two-sided with correction    (z = 49.5/13.693 = {49.5 / sd:.4f}): {normal:.3e}, ratio to exact {normal / exact:.4f}")
CHECK_CLOSE(lower, sum(math.comb(n, j) * p_z**j * q_z ** (n - j) for j in range(0, 701)), 1e-15, "lower tail by summation")
CHECK_CLOSE(upper, sum(math.comb(n, j) * p_z**j * q_z ** (n - j) for j in range(800, 1001)), 1e-15, "upper tail by summation")
CHECK(lower > one_cc > upper, "the normal tail lies between the two exact tails")
CHECK_CLOSE(2 * one_cc, normal, 1e-15, "two-sided = twice one tail")

example("3.7", "The strong law: does the fraction ever leave the band?")
rng = np.random.default_rng(313)
paths, length, band = 1000, 20_000, 0.03
n_idx = np.arange(1, length + 1)
starts = (1000, 2000, 4000, 8000, 16000)
left_at_1000 = 0
ever = {s: 0 for s in starts}
for _ in range(10):
    ups = (rng.random((paths // 10, length)) < p_z).cumsum(axis=1, dtype=np.int32)
    out = np.abs(ups - p_z * n_idx) >= band * n_idx
    left_at_1000 += int(out[:, 999].sum())
    for s in starts:
        ever[s] += int(out[:, s - 1:].any(axis=1).sum())
exact_1000 = binom_tail_two_sided(1000, p_z, 30)
print(f"1000 paths of 20000 shots (seed 313), band |K_n/n - 0.75| < {band}")
print(f"  outside at n = 1000:            {left_at_1000 / paths:.3f}   (exact binomial {exact_1000:.4f})")
print("  outside at some n in [n0, 20000]:")
for s in starts:
    d0 = round(band * s)
    pn = float(stats.binom.cdf(round(p_z * s) - d0, s, p_z) + stats.binom.sf(round(p_z * s) + d0 - 1, s, p_z))
    print(f"    n0 = {s:5d}   {ever[s] / paths:.3f}   (at n0 alone, exact {pn:.2e})")
CHECK_CLOSE(left_at_1000 / paths, exact_1000, mc_tol(exact_1000, paths), "fraction outside at n = 1000 within 3 s.e.")
CHECK(all(ever[a] >= ever[b] for a, b in zip(starts, starts[1:])), "the sup probability falls as n0 grows")
CHECK(ever[1000] >= left_at_1000, "ever outside after 1000 >= outside at 1000")
CHECK(ever[16000] == 0, "no path leaves the band after 16000 shots")

example("3.8", "Expectation values as long-run averages")
rng = np.random.default_rng(314)
print("1000 shots along each axis (seed 314); outcome +-1, estimate of r.n = mean outcome")
print("  axis   r.n (true)   estimate   sd sqrt(1 - (r.n)^2)/sqrt(1000)   error/sd")
for name, ax in (("x", [1, 0, 0]), ("y", [0, 1, 0]), ("z", [0, 0, 1])):
    law = statkit.BornOutcomes(BLOCH, ax)
    x = law.sample(rng, 1000)
    est = float(x.mean())
    sd = math.sqrt(law.var() / 1000)
    print(f"   {name}     {law.mean():+.5f}     {est:+.3f}       {sd:.5f}                     {(est - law.mean()) / sd:+.2f}")
    CHECK_CLOSE(law.mean(), float(np.dot(BLOCH, ax)), 1e-15, f"{name}: mean outcome = r.n")
    CHECK_CLOSE(law.var(), 1 - float(np.dot(BLOCH, ax)) ** 2, 1e-15, f"{name}: variance 1 - (r.n)^2")
    CHECK(abs(est - law.mean()) < 3 * sd, "%s: estimate within 3 sd", name)

# =============================================================================
# 3.2 The central limit theorem
# =============================================================================

example("3.9", "Standardizing the sum of ten pulse powers")
g10 = statkit.Gamma(10)
c10 = float(g10.cdf(10.0))
med10 = float(g10.ppf(0.5))
rng = np.random.default_rng(302)
m = 200_000
sums = g10.sample(rng, m)
f_below = float(np.mean(sums <= 10.0))
print(f"S_10 = sum of 10 unit exponentials: mean {g10.mean():.0f}, variance {g10.var():.0f}, sd {g10.std():.4f}")
print(f"P(S_10 <= 10) = {c10:.7f} (normal: 0.5); median {med10:.4f}")
print(f"Monte Carlo, {m} sums (seed 302): P(S_10 <= 10) = {f_below:.4f}, mean {sums.mean():.4f}, variance {sums.var(ddof=1):.3f}")
CHECK_CLOSE(c10, 1 - math.exp(-10) * sum(10.0**j / math.factorial(j) for j in range(10)), 1e-14,
            "Gamma(10).cdf(10) = 1 - e^-10 sum_{j<10} 10^j/j!")
CHECK_CLOSE(f_below, c10, 3 * math.sqrt(0.25 / m), "Monte Carlo P(S_10 <= 10) within 3 s.e.")
CHECK_CLOSE(sums.mean(), 10.0, 3 * math.sqrt(10 / m), "Monte Carlo mean within 3 s.e.")
CHECK_CLOSE(sums.var(ddof=1), 10.0, 3 * 10 * math.sqrt((2 + 6 / 10) / m), "Monte Carlo variance within 3 s.e.")
CHECK_CLOSE(med10, float(stats.chi2.ppf(0.5, 20)) / 2, 1e-10, "median = chi2(20) median / 2")

example("3.10", "Characteristic functions converge")
qv = integrate.quad(lambda x: math.cos(x) * math.exp(-x), 0, np.inf)[0]
qv2 = integrate.quad(lambda x: math.sin(x) * math.exp(-x), 0, np.inf)[0]
CHECK_CLOSE(complex(qv, qv2).real, (1 / (1 - 1j)).real, 1e-10, "E e^{iX} = 1/(1 - i), real part, by quadrature")
CHECK_CLOSE(complex(qv, qv2).imag, (1 / (1 - 1j)).imag, 1e-10, "E e^{iX} = 1/(1 - i), imaginary part, by quadrature")
print("standardized sum of N unit exponentials: phi_N(t) = [exp(-it/sqrt N)/(1 - it/sqrt N)]^N at t = 1")
print(f"target exp(-1/2) = {math.exp(-0.5):.6f}; Edgeworth: sqrt(N)|phi_N - exp(-1/2)| -> (gamma/6) e^-1/2 = {math.exp(-0.5) / 3:.6f}")
print("       N    Re phi_N     Im phi_N    |phi_N - e^-1/2|   sqrt(N) x")
for nn in (1, 10, 100, 1000, 10_000):
    s = math.sqrt(nn)
    ph = (np.exp(-1j / s) / (1 - 1j / s)) ** nn
    d = abs(ph - math.exp(-0.5))
    print(f"  {nn:6d}   {ph.real:.6f}   {ph.imag:+.6f}    {d:.6f}           {d * s:.6f}")
s = 100.0
ph = (np.exp(-1j / s) / (1 - 1j / s)) ** 10_000
CHECK_CLOSE(abs(ph - math.exp(-0.5)) * s, math.exp(-0.5) / 3, 2e-3, "sqrt(N)|phi_N(1) - e^-1/2| -> e^-1/2/3 at N = 1e4")
CHECK_CLOSE(ph.imag * s, -math.exp(-0.5) / 3, 2e-3, "the error is the imaginary skewness term -i gamma t^3/(6 sqrt N)")

example("3.11", "The CLT for the z-up count")
b = statkit.Binomial(1000, p_z)
rows = []
print("K ~ Binomial(1000, 0.75): exact window probabilities against the normal law (continuity-corrected)")
print("  window            exact      normal     normal/exact")
for lo, hi in ((736, 764), (723, 777), (709, 791), (700, 800)):
    ex = float(b.cdf(hi) - b.cdf(lo - 1))
    no = float(stats.norm.cdf((hi + 0.5 - 750) / SD_K) - stats.norm.cdf((lo - 0.5 - 750) / SD_K))
    print(f"  {lo} <= K <= {hi}   {ex:.6f}   {no:.6f}   {no / ex:.6f}")
    CHECK_CLOSE(ex, sum(math.comb(1000, j) * p_z**j * q_z ** (1000 - j) for j in range(lo, hi + 1)), 1e-12,
                f"window {lo}..{hi} by summation")
    CHECK_CLOSE(no / ex, 1.0, 3e-3, f"window {lo}..{hi}: normal within 0.3 %")
CHECK_CLOSE(float(b.mean()), 750.0, 1e-12, "mean Np")
CHECK_CLOSE(float(b.var()), 187.5, 1e-12, "variance Npq")

example("3.12", "The third absolute moment of a pulse power")
rho = integrate.quad(lambda x: abs(x - 1) ** 3 * math.exp(-x), 0, 1)[0] + \
    integrate.quad(lambda x: abs(x - 1) ** 3 * math.exp(-x), 1, np.inf)[0]
skew = integrate.quad(lambda x: (x - 1) ** 3 * math.exp(-x), 0, np.inf)[0]
d1 = statkit.kolmogorov_distance(std_gamma_cdf(1), stats.norm.cdf, GRID)
print(f"E|X - 1|^3 = {rho:.7f} (12/e - 2 = {RHO_EXP:.7f}); E(X - 1)^3 = {skew:.6f} (skewness 2)")
print(f"N = 1: sup|F_1 - Phi| = {d1:.6f}; Phi(-1) = {float(stats.norm.cdf(-1)):.6f}")
CHECK_CLOSE(rho, RHO_EXP, 1e-12, "third absolute central moment = 12/e - 2")
CHECK_CLOSE(skew, 2.0, 1e-10, "third central moment = 2")
CHECK_CLOSE(d1, float(stats.norm.cdf(-1)), 1e-6, "D_1 = Phi(-1)")
CHECK_CLOSE(float(statkit.Gamma(1).cdf(0.0)), 0.0, 1e-15, "F_1 = 0 at the mean minus one sd")

example("3.13", "Kolmogorov distance against the Berry-Esseen bound")
dists = {}
print("       N    sup|F_N - Phi|   sqrt(N) x sup   Berry-Esseen bound   bound/actual")
for nn in (1, 10, 100, 1000):
    d = statkit.kolmogorov_distance(std_gamma_cdf(nn), stats.norm.cdf, GRID)
    be = statkit.berry_esseen_bound(RHO_EXP, 1.0, nn)
    dists[nn] = d
    print(f"    {nn:4d}    {d:.6f}         {d * math.sqrt(nn):.6f}        {be:.6f}             {be / d:.2f}")
    CHECK(d < be, "N = %d: distance below the Berry-Esseen bound", nn)
    CHECK_CLOSE(be, 0.4748 * RHO_EXP / math.sqrt(nn), 1e-15, f"N = {nn}: bound = C rho/sqrt(N)")
esseen_low = (math.sqrt(10) + 3) / (6 * math.sqrt(2 * math.pi))
print(f"C = {statkit.BERRY_ESSEEN_C} (Shevtsova 2011); Esseen's lower limit (sqrt(10) + 3)/(6 sqrt(2 pi)) = {esseen_low:.5f}")
CHECK_CLOSE(esseen_low, 0.40973, 1e-5, "Esseen's lower bound on C")
CHECK_CLOSE(statkit.BERRY_ESSEEN_C, 0.4748, 1e-15, "BERRY_ESSEEN_C")
CHECK_CLOSE(dists[10], 0.042114, 1e-6, "D_10")
CHECK_CLOSE(dists[100], 0.013300, 1e-6, "D_100")
CHECK_CLOSE(dists[1000], 0.004205, 1e-6, "D_1000")

example("3.14", "A lattice law: the z-up count of 100 shots")
nb = 100
kg = np.arange(nb + 1)
F = stats.binom.cdf(kg, nb, p_z)
Fl = F - stats.binom.pmf(kg, nb, p_z)
zk = (kg - nb * p_z) / math.sqrt(nb * p_z * q_z)
d_up = np.abs(F - stats.norm.cdf(zk))
d_dn = np.abs(Fl - stats.norm.cdf(zk))
d_b = float(np.max(np.maximum(d_up, d_dn)))
kstar = int(kg[np.argmax(np.maximum(d_up, d_dn))])
be_b = statkit.berry_esseen_bound(p_z * q_z * (p_z**2 + q_z**2), math.sqrt(p_z * q_z), nb)
half_jump = float(stats.binom.pmf(75, nb, p_z)) / 2
print(f"Bernoulli(0.75), N = 100: rho/sigma^3 = (p^2 + q^2)/sqrt(pq) = {(p_z**2 + q_z**2) / math.sqrt(p_z * q_z):.6f}")
print(f"  Berry-Esseen bound {be_b:.5f}; actual sup distance {d_b:.5f} (at k = {kstar}); half the largest jump {half_jump:.5f}")
print(f"  the jump at k = 75 is P(K = 75) = {2 * half_jump:.5f}; normal density x 1/sd = {PHI0 / math.sqrt(nb * p_z * q_z):.5f}")
CHECK(half_jump <= d_b < be_b, "half the largest atom <= distance < bound")
CHECK_CLOSE(2 * half_jump, math.comb(100, 75) * 0.75**75 * 0.25**25, 1e-15, "P(K = 75) by the formula")
CHECK_CLOSE(2 * half_jump, PHI0 / math.sqrt(18.75), 0.02 * PHI0 / math.sqrt(18.75), "local CLT: atom ~ phi(0)/sd within 2 %")

example("3.15", "The Edgeworth term")
xs = (-1.0, 0.0, 1.0, 2.0, 3.0)
print("sqrt(N) (F_N(x) - Phi(x)) for the standardized sum of N unit exponentials")
print("       x    N = 10      N = 100     N = 1000    Edgeworth -(1/3)(x^2 - 1) phi(x)")
for x in xs:
    vals = [math.sqrt(nn) * (float(std_gamma_cdf(nn)(np.array(x))) - float(stats.norm.cdf(x))) for nn in (10, 100, 1000)]
    ed = -(2 / 6) * (x * x - 1) * float(stats.norm.pdf(x)) + 0.0   # + 0.0 turns -0.0 into 0.0
    print(f"    {x:+.0f}    {vals[0]:+.6f}   {vals[1]:+.6f}   {vals[2]:+.6f}   {ed:+.6f}")
    CHECK_CLOSE(vals[2], ed, 0.01, f"x = {x}: N = 1000 within 0.01 of the Edgeworth term")
    CHECK(abs(vals[2] - ed) < abs(vals[0] - ed) + 1e-12, "x = %g: N = 1000 closer than N = 10", x)
x0 = optimize.brentq(lambda u: float(std_gamma_cdf(1000)(np.array(u))) - float(stats.norm.cdf(u)), 0.5, 1.5)
print(f"the N = 1000 error changes sign at x = {x0:.4f} (Edgeworth: x = 1)")
CHECK_CLOSE(x0, 1.0, 0.02, "sign change near x = 1")

example("3.16", "Where the distance sits, and the bound's overstatement")
d10_0 = c10 - 0.5
print(f"N = 10: F_10(mean) - 1/2 = {d10_0:.7f}; sup distance {dists[10]:.6f}; Edgeworth gamma phi(0)/(6 sqrt 10) = {EDGE / math.sqrt(10):.6f}")
print(f"Edgeworth limit sqrt(N) sup = gamma phi(0)/6 = {EDGE:.6f}; sqrt(1000) D_1000 = {dists[1000] * math.sqrt(1000):.6f}")
print(f"bound/Edgeworth = C rho/(gamma phi(0)/6) = {statkit.BERRY_ESSEEN_C * RHO_EXP / EDGE:.2f};"
      f" bound/actual at N = 1000: {statkit.berry_esseen_bound(RHO_EXP, 1, 1000) / dists[1000]:.2f}")
CHECK_CLOSE(dists[10], d10_0, 1e-4, "D_10 is attained near the centre")
CHECK_CLOSE(dists[1000] * math.sqrt(1000), EDGE, 1e-4, "sqrt(1000) D_1000 vs the Edgeworth limit")
CHECK_CLOSE(EDGE, 1 / (3 * math.sqrt(2 * math.pi)), 1e-15, "gamma phi(0)/6 = 1/(3 sqrt(2 pi))")
CHECK(abs(statkit.berry_esseen_bound(RHO_EXP, 1, 1000) / dists[1000] - statkit.BERRY_ESSEEN_C * RHO_EXP / EDGE) < 0.01,
      "bound/actual -> 8.62 at N = 1000")
CHECK_CLOSE(statkit.BERRY_ESSEEN_C * RHO_EXP / EDGE, 8.62, 0.005, "8.62")

# =============================================================================
# 3.3 Large deviations
# =============================================================================

example("3.17", "The normal threshold for P_fa = 1e-6")
print(f"z for 1e-6 = {Z6:.6f}; normal threshold N + z sqrt(N) on the sum of N pulse powers")
print("     N   exact T    normal T   P_fa(normal T)   ratio to 1e-6   sup|F_N - Phi|")
rows = {}
for nn in (1, 10, 100):
    g = statkit.Gamma(nn)
    t_ex = float(g.isf(PFA))
    t_no = nn + Z6 * math.sqrt(nn)
    pf = float(g.sf(t_no))
    rows[nn] = [t_ex, t_no, pf]
    print(f"    {nn:3d}  {t_ex:8.4f}  {t_no:8.4f}    {pf:.3e}        {pf / PFA:7.1f}         {dists[nn]:.6f}")
    CHECK_CLOSE(t_ex, optimize.brentq(lambda t: math.log(special.gammaincc(nn, t)) - math.log(PFA), nn, nn + 60, xtol=1e-13),
                1e-9, f"N = {nn}: exact threshold is the root of Q(N, T) = 1e-6")
    CHECK(pf > PFA, "N = %d: normal threshold too low", nn)
CHECK_CLOSE(rows[1][0], math.log(1e6), 1e-12, "N = 1: exact threshold = ln 1e6")
CHECK_CLOSE(rows[10][0], float(stats.chi2.isf(1e-6, 20)) / 2, 1e-9, "N = 10: chi-square(20) isf / 2")
CHECK_CLOSE(rows[10][2], math.exp(-rows[10][1]) * sum(rows[10][1] ** j / math.factorial(j) for j in range(10)), 1e-15,
            "N = 10: normal-threshold P_fa by the Poisson sum")
CHECK_CLOSE(rows[10][2] / PFA, 217, 0.5 / 217, "217 times at N = 10")
CHECK_CLOSE(rows[100][2] / PFA, 13.9, 0.05 / 13.9, "13.9 times at N = 100")

example("3.18", "The exact threshold in standard deviations")
print("z_eff = (T_exact - N)/sqrt(N) against z = 4.753424 and the skew-corrected z + (z^2 - 1)/(3 sqrt N)")
print("        N     z_eff      corrected   P_fa(normal T)/1e-6")
zprev = 1e9
for nn in (1, 10, 100, 1000, 10_000, 1_000_000):
    g = statkit.Gamma(nn)
    t_ex = float(g.isf(PFA))
    ze = (t_ex - nn) / math.sqrt(nn)
    cf = Z6 + (Z6**2 - 1) / (3 * math.sqrt(nn))
    ratio = float(g.sf(nn + Z6 * math.sqrt(nn))) / PFA
    print(f"  {nn:7d}   {ze:.6f}   {cf:.6f}    {ratio:9.3f}")
    CHECK(Z6 < ze < zprev, "N = %d: z_eff above z and falling", nn)
    CHECK(ratio > 1, "N = %d: normal threshold still too low", nn)
    if nn >= 1000:
        CHECK_CLOSE(ze, cf, 0.01 * (ze - Z6), f"N = {nn}: skew correction explains z_eff - z to 1 %")
    zprev = ze

example("3.19", "The rate function of the exponential, by Legendre transform")
print("I(a) = sup_theta [theta a - ln M(theta)], M(theta) = 1/(1 - theta), theta < 1")
print("       a       theta* (numeric)   1 - 1/a     I(a) (numeric)   a - 1 - ln a")
for a in (1.5, 2.0, rows[10][0] / 10, T1):
    res = optimize.minimize_scalar(lambda th: -(th * a + math.log(1 - th)), bounds=(-5, 1 - 1e-12), method="bounded",
                                   options={"xatol": 1e-12})
    print(f"  {a:8.4f}     {res.x:.6f}          {1 - 1 / a:.6f}    {-res.fun:.6f}         {a - 1 - math.log(a):.6f}")
    CHECK_CLOSE(res.x, 1 - 1 / a, 1e-5, f"a = {a}: theta* = 1 - 1/a")
    CHECK_CLOSE(-res.fun, a - 1 - math.log(a), 1e-9, f"a = {a}: I(a) = a - 1 - ln a")
CHECK_CLOSE(2 - 1 - math.log(2), 0.306853, 1e-6, "I(2)")

example("3.20", "Chernoff for a coin: relative entropy as the rate")
a, pz = 0.8, p_z
D = a * math.log(a / pz) + (1 - a) * math.log((1 - a) / (1 - pz))
up = float(stats.binom.sf(799, 1000, pz))
ch = math.exp(-1000 * D)
hf = math.exp(-2 * 1000 * (a - pz) ** 2)
rr = ((1 - a) / a) * (pz / (1 - pz))
refined = ch / ((1 - rr) * math.sqrt(2 * math.pi * 1000 * a * (1 - a)))
print(f"P(K >= 800) for 1000 shots at p = 0.75; D(0.8 || 0.75) = {D:.6f} nats, 2(a - p)^2 = {2 * (a - pz) ** 2:.6f}")
print(f"  Hoeffding  e^(-2N(a - p)^2)  = {hf:.4e}")
print(f"  Chernoff   e^(-N D)          = {ch:.4e}")
print(f"  refined    with prefactor    = {refined:.4e}   (term ratio {rr:.4f})")
print(f"  exact                        = {up:.4e}")
print(f"Hoeffding/exact = {hf / up:.1f}, Chernoff/exact = {ch / up:.2f}, refined/exact = {refined / up:.3f}")
CHECK_CLOSE(up, sum(math.comb(1000, j) * pz**j * (1 - pz) ** (1000 - j) for j in range(800, 1001)), 1e-15, "exact upper tail")
CHECK(up <= ch <= hf, "exact <= Chernoff <= Hoeffding")
CHECK(D >= 2 * (a - pz) ** 2, "D >= 2 (a - p)^2 (Pinsker)")
res = optimize.minimize_scalar(lambda th: -(th * a - math.log(1 - pz + pz * math.exp(th))), bounds=(0, 10), method="bounded",
                               options={"xatol": 1e-12})
CHECK_CLOSE(-res.fun, D, 1e-10, "Legendre transform of the Bernoulli log-MGF = relative entropy")
CHECK_CLOSE(refined / up, 1.0, 0.06, "refined within 6 %")

example("3.21", "Chernoff thresholds for the radar")
print("     N   exact T    Chernoff T   P_fa(Chernoff T)   excess (dB)")
for nn in (1, 10, 100):
    t_ch = nn * optimize.brentq(lambda a: nn * (a - 1 - math.log(a)) - math.log(1e6), 1 + 1e-12, 100, xtol=1e-14)
    pf = float(statkit.Gamma(nn).sf(t_ch))
    exdb = 10 * math.log10(t_ch / rows[nn][0])
    rows[nn] += [t_ch, pf]
    print(f"    {nn:3d}  {rows[nn][0]:8.4f}   {t_ch:8.4f}     {pf:.3e}          {exdb:.2f}")
    CHECK_CLOSE(statkit.chernoff_pfa(t_ch, nn), PFA, 1e-15, f"N = {nn}: chernoff_pfa(T_Chernoff) = 1e-6")
    CHECK(pf < PFA, "N = %d: Chernoff threshold conservative", nn)
    CHECK(statkit.chernoff_pfa(rows[nn][0], nn) >= PFA, "N = %d: Chernoff bound >= exact tail", nn)
CHECK_CLOSE(10 * math.log10(rows[10][3] / rows[10][0]), 0.52, 0.005, "0.52 dB at N = 10")
CHECK_CLOSE(10 * math.log10(rows[100][3] / rows[100][0]), 0.20, 0.005, "0.20 dB at N = 100")
CHECK_CLOSE(10 * math.log10(rows[1][3] / rows[1][0]), 1.07, 0.005, "about 1 dB for a single pulse")

example("3.22", "The tilted law")
print("tilt the unit exponential by e^(theta x)/M(theta) at theta* = 1 - 1/a: an exponential of mean a")
print("       a     K'(theta*)   K''(theta*)   a^2      P_tilt(S_10 >= 10a)")
for a in (1.5, 2.0, rows[10][0] / 10):
    th = 1 - 1 / a
    hh = 1e-5
    K = lambda t: -math.log(1 - t)
    k1 = (K(th + hh) - K(th - hh)) / (2 * hh)
    k2 = (K(th + hh) - 2 * K(th) + K(th - hh)) / hh**2
    pt = float(statkit.Gamma(10, a).sf(10 * a))
    print(f"  {a:7.4f}   {k1:.6f}     {k2:.4f}      {a * a:.4f}   {pt:.6f}")
    CHECK_CLOSE(k1, a, 1e-6, f"a = {a}: tilted mean K'(theta*) = a")
    CHECK_CLOSE(k2, a * a, 1e-3, f"a = {a}: tilted variance K''(theta*) = a^2")
    CHECK_CLOSE(pt, math.exp(-10) * sum(10.0**j / math.factorial(j) for j in range(10)), 1e-14,
                "P_tilt = Q(10, 10), the same for every a")
print(f"under the tilt the rare event is typical: P = Q(10, 10) = {1 - c10:.6f} for every a")

example("3.23", "Bahadur-Rao at a fixed deviation")
print("a = T/N = 2 fixed: Bahadur-Rao/exact against N")
print("       N   exact tail      Bahadur-Rao     ratio     (ratio - 1) x N")
br_r = {}
for nn in (1, 10, 100, 1000):
    t = 2.0 * nn
    ex = float(statkit.Gamma(nn).sf(t))
    br = statkit.bahadur_rao_pfa(t, nn)
    br_r[nn] = br / ex
    print(f"  {nn:6d}   {ex:.6e}   {br:.6e}   {br / ex:.5f}   {(br / ex - 1) * nn:.4f}")
    CHECK_CLOSE(br, math.exp(-nn * (1 - math.log(2))) / math.sqrt(2 * math.pi * nn), 1e-12 * br,
                f"N = {nn}: Bahadur-Rao at a = 2 = e^(-N I(2))/sqrt(2 pi N)")
CHECK_CLOSE((br_r[1000] - 1) * 1000, (br_r[100] - 1) * 100, 0.02 * (br_r[100] - 1) * 100, "error falls as 1/N")

example("3.24", "Four thresholds side by side")
print("     N   exact T    normal T   P_fa(normal T)   Chernoff T   P_fa(Chernoff T)   Bahadur-Rao/exact")
for nn in (1, 10, 100):
    t_ex, t_no, pf_no, t_ch, pf_ch = rows[nn]
    br = statkit.bahadur_rao_pfa(t_ex, nn) / PFA
    rows[nn].append(br)
    print(f"    {nn:3d}  {t_ex:8.4f}  {t_no:8.4f}    {pf_no:.3e}       {t_ch:8.4f}     {pf_ch:.3e}          {br:.4f}")
    a = t_ex / nn
    CHECK_CLOSE(br, statkit.chernoff_pfa(t_ex, nn) / ((a - 1) * math.sqrt(2 * math.pi * nn)) / PFA, 1e-12,
                f"N = {nn}: Bahadur-Rao = Chernoff/((a - 1) sqrt(2 pi N))")
CHECK(all(abs(rows[k][5] - 1) < 0.07 for k in (10, 100)), "Bahadur-Rao within 7 % for N = 10 and 100")
CHECK_CLOSE(rows[1][5], math.e * T1 / ((T1 - 1) * math.sqrt(2 * math.pi)), 1e-12, "N = 1: e T/((T - 1) sqrt(2 pi))")
print("at fixed P_fa = 1e-6, a -> 1 and the ratio levels off instead of tending to 1:")
for nn in (1000, 100_000):
    t_ex = float(statkit.Gamma(nn).isf(PFA))
    print(f"    N = {nn:6d}: a = {t_ex / nn:.5f}, Bahadur-Rao/exact = {statkit.bahadur_rao_pfa(t_ex, nn) / PFA:.4f}")
mills = float(stats.norm.pdf(Z6) / Z6 / stats.norm.sf(Z6))
print(f"  the limit is the Gaussian tail's own asymptote: (phi(z)/z)/Q(z) at z = {Z6:.4f} is {mills:.4f}")
t_big = float(statkit.Gamma(10**6).isf(PFA))
CHECK_CLOSE(statkit.bahadur_rao_pfa(t_big, 10**6) / PFA, mills, 1e-3, "N = 1e6: ratio -> Mills-ratio limit")

# =============================================================================
# 3.4 When averaging fails
# =============================================================================

example("3.25", "Q/I of receiver noise is Cauchy")
rng = np.random.default_rng(303)
reps, nn = 2000, 1000
zz = rng.standard_normal((reps, nn)) + 1j * rng.standard_normal((reps, nn))
t = zz.imag / zz.real
print(f"{reps} x {nn} values of Q/I (seed 303)")
q1, q2, q3 = np.percentile(t, [25, 50, 75])
print(f"  quartiles {q1:+.4f} {q2:+.4f} {q3:+.4f}   (standard Cauchy: -1, 0, +1)")
print(f"  P(|Q/I| < 1) = {np.mean(np.abs(t) < 1):.6f}   (1/2)")
print(f"  P(|Q/I| > 10) = {np.mean(np.abs(t) > 10):.5f}   (1 - (2/pi) arctan 10 = {1 - 2 / math.pi * math.atan(10):.5f})")
print(f"  largest |Q/I| = {np.max(np.abs(t)):.4g}")
se_q = math.sqrt(0.25 * 0.75 / t.size) / (1 / (2 * math.pi))
CHECK_CLOSE(q1, -1.0, 3 * se_q, "lower quartile -1 within 3 s.e.")
CHECK_CLOSE(q3, 1.0, 3 * se_q, "upper quartile +1 within 3 s.e.")
CHECK_CLOSE(float(np.mean(np.abs(t) < 1)), 0.5, 3 * math.sqrt(0.25 / t.size), "P(|Q/I| < 1) = 1/2 within 3 s.e.")
p10 = 1 - 2 / math.pi * math.atan(10)
CHECK_CLOSE(float(np.mean(np.abs(t) > 10)), p10, mc_tol(p10, t.size), "P(|Q/I| > 10) within 3 s.e.")
for val, ref, se_ in ((q1, -1.0, se_q), (q3, 1.0, se_q), (float(np.mean(np.abs(t) < 1)), 0.5, math.sqrt(0.25 / t.size)),
                     (float(np.mean(np.abs(t) > 10)), p10, math.sqrt(p10 * (1 - p10) / t.size))):
    CHECK_CLOSE(val, ref, 2 * se_, "Example 3.25: within 2 s.e. (the text's claim)")
CHECK_CLOSE(stats.cauchy.cdf(1) - stats.cauchy.cdf(-1), 0.5, 1e-15, "Cauchy P(|X| < 1) = 1/2")

example("3.26", "Averaging does not narrow the Cauchy law")
f1 = 1 / (2 * math.pi)
se_iqr = math.sqrt(0.25 / (reps * f1**2))
print("IQR of 2000 sample means of the first N values of each row (one Cauchy variable: 2)")
print("       N    IQR of the means   3 s.e.")
for nm in (1, 10, 100, 1000):
    v = t[:, :nm].mean(axis=1)
    print(f"    {nm:4d}    {iqr(v):.3f}              {3 * se_iqr:.3f}")
    CHECK_CLOSE(iqr(v), 2.0, 3 * se_iqr, f"N = {nm}: IQR of means = 2 within 3 s.e.")
    CHECK_CLOSE(iqr(v), 2.0, 2 * se_iqr, f"N = {nm}: IQR of means = 2 within 2 s.e. (the text's claim)")
CHECK_CLOSE(iqr(t.mean(axis=1)), 2.00906, 1e-5, "IQR of the means of 1000 = 2.009")

example("3.27", "One value moves the mean")
amax = np.max(np.abs(t), axis=1)
med_max = math.tan(math.pi / 2 * 2 ** (-1 / nn))
p_over = 1 - (2 / math.pi * math.atan(nn)) ** nn
print(f"largest |Q/I| in each row of {nn}: median over the rows {np.median(amax):.1f}"
      f" (tan(pi/2 x 2^(-1/N)) = {med_max:.1f}; 2N/(pi ln 2) = {2 * nn / (math.pi * math.log(2)):.1f})")
print(f"rows whose largest |Q/I| exceeds N = {nn}, moving the mean by more than 1: {np.mean(amax > nn):.4f}"
      f" (1 - ((2/pi) arctan N)^N = {p_over:.4f}; 1 - e^(-2/pi) = {1 - math.exp(-2 / math.pi):.4f})")
CHECK_CLOSE(float(np.mean(amax <= med_max)), 0.5, 3 * math.sqrt(0.25 / reps), "half the rows have max below the predicted median")
CHECK_CLOSE(float(np.mean(amax > nn)), p_over, mc_tol(p_over, reps), "P(max > N) within 3 s.e.")
CHECK_CLOSE(med_max, 2 * nn / (math.pi * math.log(2)), 0.001 * med_max, "median of the max ~ 2N/(pi ln 2)")

example("3.28", "The median settles")
medians = np.median(t, axis=1)
s_med = math.pi / (2 * math.sqrt(nn))
iqr_med = 2 * float(stats.norm.ppf(0.75)) * s_med
se_iqr_med = math.sqrt(0.25 / (reps * (stats.norm.pdf(stats.norm.ppf(0.75)) / s_med) ** 2))
sd_med = float(medians.std(ddof=1))
print(f"2000 medians of 1000 values of Q/I (seed 303):")
print(f"  IQR of the medians {iqr(medians):.4f}  (normal, sd pi/(2 sqrt N): {iqr_med:.4f}; 3 s.e. = {3 * se_iqr_med:.4f})")
print(f"  sd of the medians  {sd_med:.4f}  (pi/(2 sqrt N) = {s_med:.5f})")
print(f"  IQR of the means / IQR of the medians = {iqr(t.mean(axis=1)) / iqr(medians):.0f}")
CHECK_CLOSE(iqr(medians), iqr_med, 3 * se_iqr_med, "IQR of medians within 3 s.e.")
CHECK_CLOSE(iqr(medians), iqr_med, 2 * se_iqr_med, "IQR of medians within 2 s.e. (the text's claim)")
CHECK_CLOSE(sd_med, s_med, 3 * s_med / math.sqrt(2 * (reps - 1)), "sd of medians within 3 s.e. of pi/(2 sqrt N)")
CHECK_CLOSE(s_med, 1 / (2 * (1 / math.pi) * math.sqrt(nn)), 1e-15, "1/(2 f(0) sqrt N) with f(0) = 1/pi")

example("3.29", "Correlated samples: many quotes, few views")
rng = np.random.default_rng(316)
rho_ar, n_ar, chains = 0.9, 1000, 2000
x = statkit.ar1_chain(rho_ar, n_ar, rng, n_chains=chains)
vm = float(x.mean(axis=1).var(ddof=1))
kk = np.arange(1, n_ar)
exact_v = (1 + 2 * np.sum((1 - kk / n_ar) * rho_ar**kk)) / n_ar
tau = (1 + rho_ar) / (2 * (1 - rho_ar))
print(f"AR(1), rho = 0.9, unit variance; {chains} chains of {n_ar} (seed 316)")
print(f"  variance of the sample mean: observed {vm:.5f}; exact {exact_v:.5f}; i.i.d. formula 1/N = {1 / n_ar:.5f}")
print(f"  inflation N Var = {n_ar * vm:.2f}; 2 tau_int = (1 + rho)/(1 - rho) = {2 * tau:.0f};"
      f" effective sample size N/(2 tau_int) = {n_ar / (2 * tau):.1f}")
CHECK_CLOSE(vm, exact_v, 3 * exact_v * math.sqrt(2 / (chains - 1)), "Var(mean) within 3 s.e. of the exact finite-N value")
CHECK_CLOSE(vm, exact_v, 2 * exact_v * math.sqrt(2 / (chains - 1)), "Var(mean) within 2 s.e. (the text's claim)")
CHECK_CLOSE(exact_v * n_ar, 2 * tau, 0.01 * 2 * tau, "N Var -> 2 tau_int = 19 (to 1 %)")
CHECK_CLOSE(float(x.var()), 1.0, 0.02, "stationary unit variance")

# =============================================================================
# Exercise answers
# =============================================================================

print("\n--- Exercise answers")
n_cheb = math.ceil(0.25 / (0.05 * 0.01**2))
print(f"ex3.2: Chebyshev, +-0.01 at 95 %, p = 1/2: N = {n_cheb}")
CHECK(n_cheb == 50000, "ex3.2: Chebyshev N = 50000")
n95 = math.ceil(stats.norm.ppf(0.975) ** 2 * 0.25 / 0.01**2)
nh = math.ceil(math.log(2 / 0.05) / (2 * 0.01**2))
print(f"ex3.4: normal N = {n95}, Hoeffding N = {nh}")
CHECK(n95 == 9604, "ex3.4: 9604")
CHECK(2 * math.exp(-2 * nh * 1e-4) <= 0.05 < 2 * math.exp(-2 * (nh - 1) * 1e-4), "ex3.4: Hoeffding first at 18445")
CHECK_CLOSE(stats.norm.ppf(0.975) ** 2 * 0.25 / 0.01**2, 9603.65, 0.01 / 9603.65, "ex3.4: 9603.6 before rounding")
h03 = 2 * math.exp(-2 * 1000 * 0.03**2)
c03 = 0.1875 / (1000 * 0.03**2)
e03 = binom_tail_two_sided(1000, 0.75, 30)
print(f"ex3.5: eps = 0.03, N = 1000: Hoeffding {h03:.4f}, Chebyshev {c03:.4f}, exact {e03:.4f}")
CHECK_CLOSE(h03, 0.3306, 1e-4, "ex3.5: Hoeffding 0.3306")
CHECK_CLOSE(c03, 0.2083, 1e-4, "ex3.5: Chebyshev 0.2083")
CHECK_CLOSE(e03, 0.0311, 1e-4, "ex3.5: exact 0.0311")
print(f"        Hoeffding beats Chebyshev above eps = {optimize.brentq(lambda e: 2 * math.exp(-2000 * e * e) - 0.1875 / (1000 * e * e), 0.02, 0.1):.4f}")
CHECK_CLOSE(optimize.brentq(lambda e: 2 * math.exp(-2000 * e * e) - 0.1875 / (1000 * e * e), 0.02, 0.1), 0.0364, 1e-4,
            "ex3.5: crossover 0.0364")
print(f"ex3.8: sd of the <sigma_z> estimate from 1000 shots: sqrt(1 - 0.25)/sqrt(1000) = {math.sqrt(0.75 / 1000):.5f}")
CHECK_CLOSE(math.sqrt(0.75 / 1000), 0.02739, 1e-5, "ex3.8")
CHECK_CLOSE(math.sqrt(0.75 / 1000), 2 * math.sqrt(0.75 * 0.25 / 1000), 1e-15, "ex3.8: twice the sd of the fraction")
n_x = (1 - (math.sqrt(3) / 2) ** 2) / 0.01**2
print(f"ex3.9: shots for sd(r_x estimate) = 0.01 with r_x = 0.866: N = {n_x:.0f}; for r_y = 0: {1 / 0.01**2:.0f}")
CHECK_CLOSE(n_x, 2500, 1e-9, "ex3.9: 2500 shots")
c100 = float(statkit.Gamma(100).cdf(100.0))
print(f"ex3.12: P(S_100 <= 100): Edgeworth 1/2 + 0.132981/10 = {0.5 + EDGE / 10:.5f}; exact {c100:.5f}")
CHECK_CLOSE(c100, 0.5 + EDGE / 10, 1e-4, "ex3.12: Edgeworth to 1e-4")
CHECK_CLOSE(c100, 0.51330, 1e-5, "ex3.12: 0.51330")
be1000 = statkit.berry_esseen_bound(0.1875 * 0.625, math.sqrt(0.1875), 1000)
kg = np.arange(1001)
F = stats.binom.cdf(kg, 1000, 0.75)
Fl = F - stats.binom.pmf(kg, 1000, 0.75)
zk = (kg - 750) / SD_K
d_1000 = float(np.max(np.maximum(np.abs(F - stats.norm.cdf(zk)), np.abs(Fl - stats.norm.cdf(zk)))))
hj = float(stats.binom.pmf(750, 1000, 0.75)) / 2
print(f"ex3.13: Bernoulli(0.75), N = 1000: bound {be1000:.5f}; actual distance {d_1000:.5f}; half the largest jump {hj:.5f}")
CHECK_CLOSE(be1000, 0.02167, 1e-5, "ex3.13: bound")
CHECK_CLOSE(d_1000, 0.01699, 1e-5, "ex3.13: distance")
CHECK_CLOSE(hj, 0.01456, 1e-5, "ex3.13: half jump")
CHECK(hj <= d_1000 < be1000, "ex3.13: half jump <= distance < bound")
CHECK_CLOSE((0.75**2 + 0.25**2) / math.sqrt(0.1875), 1.443376, 1e-6, "ex3.13: rho/sigma^3")
n_be = math.ceil((statkit.BERRY_ESSEEN_C * RHO_EXP / 0.01) ** 2)
n_ed = math.ceil((EDGE / 0.01) ** 2)
d177 = statkit.kolmogorov_distance(std_gamma_cdf(n_ed), stats.norm.cdf, GRID)
print(f"ex3.14: pulses for a Berry-Esseen guarantee of 0.01: N = {n_be}; Edgeworth estimate N = {n_ed}, where D = {d177:.5f}")
CHECK(n_be == 13144, "ex3.14: 13144")
CHECK(n_ed == 177, "ex3.14: 177")
CHECK_CLOSE(d177, 0.01, 1e-4, "ex3.14: D_177 ~ 0.01")
v_sqrt3 = 2 * float(stats.norm.pdf(math.sqrt(3)))
print(f"ex3.15: |x^2 - 1| phi(x): at 0 {PHI0:.5f}, at sqrt 3 {v_sqrt3:.5f}")
CHECK_CLOSE(v_sqrt3, 0.17803, 1e-5, "ex3.15")
xx = np.linspace(0.01, 6, 600_000)
CHECK_CLOSE(float(xx[np.argmax((xx**2 - 1) * stats.norm.pdf(xx))]), math.sqrt(3), 1e-4, "ex3.15: maximum at sqrt 3")
gb = (0.25 - 0.75) / math.sqrt(0.1875)
print(f"ex3.16: Bernoulli(0.75) skewness (q - p)/sqrt(pq) = {gb:.4f}; count skewness at N = 1000: {gb / math.sqrt(1000):.4f}")
CHECK_CLOSE(gb, -1.1547, 1e-4, "ex3.16")
CHECK_CLOSE(gb / math.sqrt(1000), -0.0365, 1e-4, "ex3.16: count skewness")
t1000 = float(statkit.Gamma(1000).isf(PFA))
r1000 = float(statkit.Gamma(1000).sf(1000 + Z6 * math.sqrt(1000))) / PFA
print(f"ex3.18: N = 1000: exact T {t1000:.2f}, normal T {1000 + Z6 * math.sqrt(1000):.2f}, P_fa ratio {r1000:.2f}")
CHECK_CLOSE(r1000, 2.75, 0.005 / 2.75, "ex3.18: 2.75")
CHECK_CLOSE(t1000, 1157.58, 0.005 / 1157.58, "ex3.18: exact T")
print(f"ex3.19: 1e6 cells per scan: expected false alarms per scan at N = 10 with the normal threshold {1e6 * rows[10][2]:.0f}")
CHECK_CLOSE(1e6 * rows[10][2], 217, 0.5 / 217, "ex3.19: 217 per scan")
ch1 = statkit.chernoff_pfa(math.log(1e6), 1)
print(f"ex3.20: Chernoff bound for one pulse at ln 1e6: {ch1:.4e} = {ch1 / PFA:.2f} x 1e-6")
CHECK_CLOSE(ch1 / PFA, math.e * math.log(1e6), 1e-8, "ex3.20: e ln 1e6")
CHECK_CLOSE(ch1 / PFA, 37.55, 0.005, "ex3.20: 37.55")

print(f"ex3.21: Gaussian, deviation 4 sd: Chernoff e^(-8) = {math.exp(-8):.4e}, exact Q(4) = {float(stats.norm.sf(4)):.4e},"
      f" ratio {math.exp(-8) / float(stats.norm.sf(4)):.1f}")
CHECK_CLOSE(math.exp(-8) / float(stats.norm.sf(4)), 10.6, 0.05 / 10.6, "ex3.21: ratio 10.6")
res = optimize.minimize_scalar(lambda th: -(th * 4.0 - th * th / 2), bounds=(0, 10), method="bounded", options={"xatol": 1e-12})
CHECK_CLOSE(-res.fun, 8.0, 1e-9, "ex3.21: I(4) = 8 by Legendre transform")
ip = 6 * math.log(1.5) - 2
print(f"ex3.22: Poisson, lambda = 4 per window, 10 windows, >= 60 photons: I(6) = {ip:.5f},"
      f" bound {math.exp(-10 * ip):.4f}, exact {float(stats.poisson.sf(59, 40)):.5f}")
res = optimize.minimize_scalar(lambda th: -(th * 6 - 4 * (math.exp(th) - 1)), bounds=(0, 5), method="bounded",
                               options={"xatol": 1e-12})
CHECK_CLOSE(-res.fun, ip, 1e-9, "ex3.22: Poisson rate function by Legendre transform")
CHECK_CLOSE(math.exp(-10 * ip), 0.0132, 1e-4, "ex3.22: bound 0.0132")
CHECK_CLOSE(float(stats.poisson.sf(59, 40)), 0.00188, 1e-5, "ex3.22: exact 0.00188")
CHECK_CLOSE(float(stats.poisson.sf(59, 40)), 1 - sum(math.exp(-40) * 40.0**j / math.factorial(j) for j in range(60)), 1e-14,
            "ex3.22: exact by summation")
br1 = math.e * T1 / ((T1 - 1) * math.sqrt(2 * math.pi))
print(f"ex3.23: one pulse: Bahadur-Rao/exact = e T/((T - 1) sqrt(2 pi)) = {br1:.4f}")
CHECK_CLOSE(br1, 1.1691, 1e-4, "ex3.23")
CHECK_CLOSE(br1, statkit.bahadur_rao_pfa(T1, 1) / PFA, 1e-12, "ex3.23 vs module")
p100 = 1 - 2 / math.pi * math.atan(100)
print(f"ex3.26: P(|Q/I| > 10) = {p10:.5f}; P(|Q/I| > 100) = {p100:.6f}; 2/(pi x) at 100: {2 / (math.pi * 100):.6f}")
CHECK_CLOSE(p10, 0.06345, 1e-5, "ex3.26: 0.06345")
CHECK_CLOSE(p100, 0.006366, 1e-6, "ex3.26: 0.006366")
med_gauss = math.sqrt(math.pi / 2)
print(f"ex3.28: s.e. of the median of 1000 Cauchy values: {s_med:.5f}; Gaussian median/mean s.e. ratio sqrt(pi/2) = {med_gauss:.4f}")
CHECK_CLOSE(s_med, 0.04967, 1e-5, "ex3.28")
CHECK_CLOSE(1 / (2 * float(stats.norm.pdf(0))), med_gauss, 1e-15, "ex3.28: 1/(2 phi(0)) = sqrt(pi/2)")
tau5 = (1 + 0.5) / (2 * (1 - 0.5))
print(f"ex3.29: rho = 0.5: tau_int = {tau5:.1f}, ESS of 1000 = {1000 / (2 * tau5):.0f}")
CHECK_CLOSE(tau5, 1.5, 1e-15, "ex3.29: tau")
CHECK_CLOSE(1 + 2 * sum(0.5**k for k in range(1, 200)), 2 * tau5, 1e-12, "ex3.29: 1 + 2 sum rho^k = 2 tau")

sys.exit(book_finish(3))
