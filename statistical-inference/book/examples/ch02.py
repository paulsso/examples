"""ch02.py - the worked examples of Chapter 2, The Distributions of Counting and Noise.

Prints the output quoted in book/02-counting-noise.md and checks every number
the chapter states against an independent value: a hand formula, a sum of the
mass function, a quadrature, a series, scipy.stats, or a seeded Monte Carlo
within three standard errors.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, BELOW, ABOVE, book_finish
import statkit

from scipy import integrate, special, stats

PFA = 1e-6
T = math.log(1e6)                       # power threshold for P_fa = 1e-6, unit noise power
SIG = 1 / math.sqrt(2)                  # per-quadrature sd of unit-power complex noise
BLOCH = np.array([math.sin(math.pi / 3), 0.0, math.cos(math.pi / 3)])   # the running qubit


def se_tol(p, n, k=3.0):
    """k standard errors of a Monte Carlo probability p from n trials."""
    return k * math.sqrt(p * (1.0 - p) / n)


def moments(pmf, kmax):
    """Mean, variance and fourth central moment summed from a mass function on 0..kmax."""
    k = np.arange(kmax + 1, dtype=float)
    w = pmf(k)
    m = float(np.sum(k * w))
    v = float(np.sum((k - m) ** 2 * w))
    return m, v, float(np.sum((k - m) ** 4 * w))


def thin(pmf_in, eta, kmax=400, mmax=80):
    """Mass function of the detected count when each of n photons (n ~ pmf_in) is
    kept with probability eta: sum_n P(n) C(n, m) eta^m (1 - eta)^(n - m)."""
    n = np.arange(kmax + 1)
    w = pmf_in(n)
    return np.array([np.sum(w * stats.binom.pmf(m, n, eta)) for m in range(mmax + 1)])


def marcum_series(a, b, kmax=600):
    """Q1(a, b) = exp(-(a^2 + b^2)/2) sum_k (a/b)^k I_k(ab), with the scaled
    Bessel functions ive(k, x) = I_k(x) e^{-x} so that nothing overflows."""
    k = np.arange(kmax + 1)
    return float(np.sum(np.exp(k * math.log(a / b) - (a - b) ** 2 / 2) * special.ive(k, a * b)))


# =============================================================================
# 2.1 Counting: the binomial and Poisson laws
# =============================================================================

example("2.1", "The z-shot count of the running qubit")
spin = statkit.Binomial(1000, 0.75)
k = np.arange(1001)
m_pmf, v_pmf, _ = moments(spin.pdf, 1000)
print(f"K ~ Binomial(1000, 0.75): mean {spin.mean():.0f}, variance {spin.var():.1f}, sd {spin.std():.6f}")
print(f"from the pmf: sum k P(k) = {m_pmf:.6f}, sd = {math.sqrt(v_pmf):.6f}")
CHECK_CLOSE(m_pmf, 750.0, 1e-9, "mean summed from the pmf = Np")
CHECK_CLOSE(math.sqrt(v_pmf), math.sqrt(1000 * 0.75 * 0.25), 1e-9, "sd summed from the pmf = sqrt(Npq)")
big_ = stats.binom.pmf(k, 1000, 0.75) > 1e-80
CHECK(np.allclose(spin.pdf(k)[big_], stats.binom.pmf(k, 1000, 0.75)[big_], rtol=1e-11), "pmf = scipy.stats.binom above 1e-80")
rng = np.random.default_rng(101)
ups = [int(np.sum(statkit.BornOutcomes(BLOCH, ax).sample(rng, 1000) == 1))
       for ax in ([0, 0, 1], [1, 0, 0], [0, 1, 0])]
z756 = (ups[0] - 750) / spin.std()
print(f"Chapter 1's 1000 z-shots (seed 101): {ups[0]} up, {z756:+.2f} sd from the mean")
CHECK(ups == [756, 942, 490], "Chapter 1 up-counts 756, 942, 490 (seed 101)")
p_in = float(spin.cdf(777) - spin.cdf(722))
print(f"P(723 <= K <= 777) = P(|K - 750| <= 2 sd) = {p_in:.6f}")
CHECK_CLOSE(p_in, float(np.sum(stats.binom.pmf(np.arange(723, 778), 1000, 0.75))), 1e-12,
            "central probability summed from scipy's pmf")

example("2.2", "Moments from the generating function")
N, p = 1000, 0.75
q = 1 - p
print("   s      sum_k P(k) s^k     (q + p s)^N")
for s in (0.5, 0.9, 0.99, 1.0):
    g_sum = float(np.sum(spin.pdf(k) * s ** k))
    g_cf = (q + p * s) ** N
    print(f"  {s:4.2f}   {g_sum:.8e}   {g_cf:.8e}")
    CHECK_CLOSE(g_sum / g_cf, 1.0, 1e-10, f"pgf at s = {s}: sum = closed form")
f1 = float(np.sum(k * spin.pdf(k)))
f2 = float(np.sum(k * (k - 1) * spin.pdf(k)))
var_g = f2 + f1 - f1**2
print(f"G'(1) = E K = {f1:.6f}   G''(1) = E K(K - 1) = {f2:.4f}   N(N - 1)p^2 = {N * (N - 1) * p**2:.4f}")
print(f"Var K = G''(1) + G'(1) - G'(1)^2 = {var_g:.6f}  (Npq = {N * p * q})")
CHECK_CLOSE(f2, N * (N - 1) * p**2, 1e-11, "second factorial moment N(N-1)p^2")
CHECK_CLOSE(var_g, N * p * q, 1e-8, "variance from the pgf = Npq")

example("2.3", "Rounding 1 - p before the power")
print("               N  p = 1/N  (1 - p)**N direct  exp(N log1p(-p))  exact (series)    rel. err direct  rel. err log1p")
for n_c in (10**3, 10**6, 10**9, 10**12):
    pp = 1.0 / n_c
    direct = (1 - pp) ** n_c
    stable = math.exp(n_c * math.log1p(-pp))
    # N log(1 - p) = -sum_j N p^j / j = -sum_j N^(1-j)/j for p = 1/N, summed exactly enough
    series = -sum(n_c ** (1 - j) / j for j in range(1, 8))
    exact = math.exp(series)
    e_d, e_s = abs(direct / exact - 1), abs(stable / exact - 1)
    print(f"  {n_c:>14d}  {pp:.0e}    {direct:.12f}    {stable:.12f}    {exact:.12f}    {(BELOW(e_d, 1e-14, 'direct power at rounding level') if n_c == 1000 else f'{e_d:.1e}')}          {'< 4e-15' if e_s < 4e-15 else f'{e_s:.1e}'}")
    CHECK(e_s < 4e-15, "log1p form accurate to rounding at N = %d (rel err %.1e)", n_c, e_s)
    if n_c == 10**6:
        e6 = e_d
        CHECK_CLOSE(float(statkit.Binomial(n_c, pp).pdf(0)), exact, 1e-15, "statkit Binomial(1e6, 1e-6).pdf(0)")
print(f"statkit.Binomial(10**6, 1e-6).pdf(0) = {float(statkit.Binomial(10**6, 1e-6).pdf(0)):.8f}")
CHECK(2e-11 < e6 < 5e-11, "direct (1 - 1e-6)^1e6 has relative error about 3e-11 (got %.2e)", e6)
# a deep tail: one factor underflows although the product is representable
log462 = (special.gammaln(1001) - special.gammaln(463) - special.gammaln(539)
          + 462 * math.log(0.75) + 538 * math.log(0.25))
print(f"Binomial(1000, 0.75) at k = 462: 0.25**538 = {0.25**538:.1e}; statkit pdf = {float(spin.pdf(462)):.1e};"
      f" in logs: exp({log462:.4f}) = {math.exp(log462):.4e}")
CHECK(float(spin.pdf(462)) == 0.0 and 0.25**538 == 0.0, "the direct product underflows at k = 462")
CHECK_CLOSE(math.exp(log462) / float(stats.binom.pmf(462, 1000, 0.75)), 1.0, 1e-10, "log-space value = scipy")

# =============================================================================
example("2.4", "False alarms in a million cells")
cells, pfa = 10**6, 1e-6
fa = statkit.Binomial(cells, pfa)
po1 = statkit.Poisson(1.0)
print("  k    Binomial(1e6, 1e-6)   Poisson(1) = e^-1/k!   ratio - 1      (p/2)(k - (k - 1)^2)")
for kk in range(5):
    b_, pi_ = float(fa.pdf(kk)), float(po1.pdf(kk))
    first = pfa / 2 * (kk - (kk - 1) ** 2)
    print(f"  {kk}    {b_:.9f}           {pi_:.9f}          {b_ / pi_ - 1:+.4e}    {first:+.4e}")
    CHECK_CLOSE(pi_, math.exp(-1) / math.factorial(kk), 1e-15, f"Poisson(1) at {kk} = e^-1/k!")
    CHECK_CLOSE((b_ / pi_ - 1) / first if first != 0 else 0.0, 1.0 if first != 0 else 0.0, 2e-5,
                f"ratio - 1 vs its first-order term at k = {kk}")
CHECK_CLOSE(float(fa.pdf(0)), 0.36787926, 5e-9, "P(no false alarm) = 0.36787926")

example("2.5", "Total-variation distance and Le Cam's bound")
kk = np.arange(0, 60)
tv = 0.5 * float(np.sum(np.abs(fa.pdf(kk) - po1.pdf(kk))))
first = pfa / 4 * float(np.sum(po1.pdf(kk) * np.abs(kk - (kk - 1.0) ** 2)))
print(f"TV(Binomial(1e6, 1e-6), Poisson(1)) = {tv:.4e}")
print(f"Le Cam bound sum p_i^2 = N p^2      = {cells * pfa**2:.0e}")
print(f"first-order term (p/4) E|K - (K - 1)^2| = {first:.4e}")
CHECK(tv <= cells * pfa**2, "TV <= Le Cam bound")
CHECK_CLOSE(tv / first, 1.0, 0.01, "TV equals its first-order term to 1 %")
CHECK_CLOSE(tv, 2.759e-7, 0.001e-7, "TV = 2.759e-7")
print("  N        p = 1/N   TV(Binomial(N, 1/N), Poisson(1))   bound 1/N    TV x N")
for n_c in (10, 100, 1000, 10**6):
    tv_n = 0.5 * float(np.sum(np.abs(statkit.Binomial(n_c, 1 / n_c).pdf(kk) - po1.pdf(kk))))
    print(f"  {n_c:<8d} {1 / n_c:.0e}   {tv_n:.4e}                         {1 / n_c:.0e}      {tv_n * n_c:.4f}")
    CHECK(tv_n <= 1 / n_c, "Le Cam bound holds at N = %d", n_c)
    if n_c == 10:
        tv10 = tv_n
CHECK_CLOSE(tv * cells, first * cells, 0.01 * first * cells, "TV x N tends to (1/4)E|K - (K-1)^2|")

example("2.6", "The spin count is not Poisson")
po750 = statkit.Poisson(750.0)
lo_b, lo_p = float(spin.cdf(720)), float(po750.cdf(720))
print(f"Binomial(1000, 0.75): sd {spin.std():.6f}    Poisson(750): sd {po750.std():.6f}    ratio {po750.std() / spin.std():.4f} = 1/sqrt(q)")
print(f"P(K <= 720): binomial {lo_b:.6f}, Poisson {lo_p:.6f}")
tv_spin = 0.5 * float(np.sum(np.abs(spin.pdf(k) - po750.pdf(k)))) + 0.5 * float(po750.sf(1000))
print(f"TV distance {tv_spin:.4f}; Le Cam bound N p^2 = {1000 * 0.75**2:.1f}")
CHECK_CLOSE(po750.std() / spin.std(), 2.0, 1e-12, "sd ratio 1/sqrt(q) = 2")
CHECK_CLOSE(lo_b, float(stats.binom.cdf(720, 1000, 0.75)), 1e-12, "binomial lower tail = scipy")
CHECK_CLOSE(lo_p, float(stats.poisson.cdf(720, 750)), 1e-12, "Poisson lower tail = scipy")
CHECK(lo_p > 2 * lo_b, "Poisson model more than doubles P(K <= 720)")

# =============================================================================
# 2.2 Photon counting
# =============================================================================

example("2.7", "Coherent light of mean 4")
mu = 4.0
coh = statkit.Poisson(mu)
mc, vc, _ = moments(coh.pdf, 200)
print(f"Poisson(4): P(0) = {float(coh.pdf(0)):.7f}   P(n >= 10) = sf(9) = {float(coh.sf(9)):.7f}")
print(f"sum k P(k) = {mc:.9f}   sum (k - 4)^2 P(k) = {vc:.9f}   Fano = {vc / mc:.6f}")
print("  n    P(n)        P(n)/P(n-1) = mu/n")
for n_ in range(1, 6):
    print(f"  {n_}    {float(coh.pdf(n_)):.7f}   {float(coh.pdf(n_) / coh.pdf(n_ - 1)):.6f}")
    CHECK_CLOSE(float(coh.pdf(n_) / coh.pdf(n_ - 1)), mu / n_, 1e-13, f"ratio P(n)/P(n-1) = mu/n at {n_}")
CHECK_CLOSE(float(coh.pdf(0)), math.exp(-4), 1e-16, "P(0) = e^-4")
CHECK_CLOSE(float(coh.sf(9)), 1 - sum(math.exp(-4) * 4**j / math.factorial(j) for j in range(10)), 1e-15,
            "P(n >= 10) = 1 - sum_{j<10} e^-4 4^j/j!")
CHECK_CLOSE(mc, 4.0, 1e-12, "mean summed = 4")
CHECK_CLOSE(vc, 4.0, 1e-11, "variance summed = 4")

example("2.8", "A blinking source and the law of total variance")
# intensity 2 or 6 photons per window, each with probability 1/2, detected with efficiency eta
for eta in (1.0, 0.5):
    mix = lambda n_, eta=eta: 0.5 * stats.poisson.pmf(n_, 2 * eta) + 0.5 * stats.poisson.pmf(n_, 6 * eta)
    mm, vv, _ = moments(mix, 200)
    pred = eta * 4 + eta**2 * 4
    print(f"eta = {eta:.1f}: E n = {mm:.6f}  Var n = {vv:.6f}  (E n + eta^2 Var I = {pred:.6f})  Fano {vv / mm:.4f}")
    CHECK_CLOSE(mm, eta * 4, 1e-12, f"mixture mean at eta = {eta}")
    CHECK_CLOSE(vv, pred, 1e-11, f"Mandel's formula at eta = {eta}")
rng = np.random.default_rng(208)
inten = rng.choice([2.0, 6.0], 200_000)
counts = rng.poisson(inten)
v_mc = counts.var(ddof=1)
_, _, mu4 = moments(lambda n_: 0.5 * stats.poisson.pmf(n_, 2) + 0.5 * stats.poisson.pmf(n_, 6), 200)
print(f"200000 simulated windows (seed 208): mean {counts.mean():.4f}, variance {v_mc:.4f}")
CHECK_CLOSE(v_mc, 8.0, 3 * math.sqrt((mu4 - 64) / 200_000), "simulated variance within 3 s.e. of 8")
CHECK_CLOSE(counts.mean(), 4.0, 3 * math.sqrt(8 / 200_000), "simulated mean within 3 s.e. of 4")

example("2.9", "Thermal light from an exponential intensity")
be = statkit.BoseEinstein(mu)
print("  n    integral of Poisson x exponential    mu^n/(1 + mu)^(n+1)")
for n_ in (0, 1, 5, 10, 20):
    val = integrate.quad(lambda x: stats.poisson.pmf(n_, x) * math.exp(-x / mu) / mu, 0, np.inf,
                         epsabs=1e-14, limit=200)[0]
    print(f"  {n_:<3d}  {val:.10f}                         {float(be.pdf(n_)):.10f}")
    CHECK_CLOSE(val, mu**n_ / (1 + mu) ** (n_ + 1), 1e-12, f"Bose-Einstein pmf at n = {n_} by quadrature")
mb, vb, _ = moments(be.pdf, 400)
print(f"sum k P(k) = {mb:.9f}   variance = {vb:.9f}   Fano = {vb / mb:.6f}   (mu + mu^2 = {mu + mu**2:.0f})")
CHECK_CLOSE(vb, 20.0, 1e-9, "BE variance mu + mu^2 = 20")
CHECK_CLOSE(float(be.sf(9)), 0.8**10, 1e-15, "BE P(n >= 10) = (4/5)^10")
CHECK(np.allclose(be.pdf(np.arange(100)), stats.geom.pmf(np.arange(100), 1 / (1 + mu), loc=-1), rtol=1e-12),
      "BE = scipy geom(1/(1 + mu), loc=-1)")

example("2.10", "Same mean, different light")
lights = [("coherent (Poisson)", statkit.Poisson(mu), stats.poisson(mu)),
          ("thermal (Bose-Einstein)", statkit.BoseEinstein(mu), stats.geom(1 / (1 + mu), loc=-1)),
          ("Fock |8>, eta = 1/2 (binomial)", statkit.Binomial(8, 0.5), stats.binom(8, 0.5))]
rng = np.random.default_rng(201)
nwin = 100_000
print("  light                            var   Fano  P(0)       P(n >= 10)   sample mean  sample var")
for name, dist, ref in lights:
    x = dist.sample(rng, nwin)
    fano = dist.var() / dist.mean()
    print(f"  {name:31s} {dist.var():5.1f}  {fano:4.2f}  {float(dist.pdf(0)):.7f}  {float(dist.sf(9)):.7f}"
          f"    {x.mean():7.3f}     {x.var(ddof=1):7.3f}")
    kk = np.arange(0, 400)
    CHECK(np.allclose(dist.pdf(kk), ref.pmf(kk), rtol=1e-12, atol=1e-300), f"{name}: pmf = scipy.stats")
    CHECK_CLOSE(float(dist.sf(9)), float(ref.sf(9)), 1e-15, f"{name}: sf(9) = scipy.stats")
    m_, v_, mu4 = moments(dist.pdf, 399)
    CHECK_CLOSE(float(x.mean()), m_, 3 * math.sqrt(v_ / nwin), f"{name}: sample mean within 3 s.e.")
    CHECK_CLOSE(float(x.var(ddof=1)), v_, 3 * math.sqrt((mu4 - v_**2) / nwin), f"{name}: sample var within 3 s.e.")
r0 = float(statkit.BoseEinstein(mu).pdf(0) / statkit.Poisson(mu).pdf(0))
r10 = float(statkit.BoseEinstein(mu).sf(9) / statkit.Poisson(mu).sf(9))
print(f"  thermal/coherent: empty windows {r0:.2f}, windows with n >= 10: {r10:.1f}")
CHECK_CLOSE(r0, 0.2 * math.exp(4), 1e-12, "P(0) ratio = e^4/5")
CHECK_CLOSE(r10, 0.8**10 / float(stats.poisson.sf(9, 4)), 1e-12, "tail ratio from scipy")

example("2.11", "A number state through a lossy detector")
fock_in = lambda n_: (np.asarray(n_) == 8).astype(float)
det = thin(fock_in, 0.5, kmax=8, mmax=8)
fock = statkit.Binomial(8, 0.5)
print("  m      thinned |8>     Binomial(8, 1/2)")
for m_ in range(9):
    print(f"  {m_}      {det[m_]:.8f}      {float(fock.pdf(m_)):.8f}")
CHECK(np.allclose(det, fock.pdf(np.arange(9)), rtol=1e-14), "thinned |8> = Binomial(8, 1/2)")
print(f"mean {fock.mean():.1f}, variance {fock.var():.1f}, Fano {fock.var() / fock.mean():.2f}, Mandel Q = {fock.var() / fock.mean() - 1:+.2f}")
CHECK_CLOSE(fock.var() / fock.mean(), 0.5, 1e-15, "Fano 1/2")

example("2.12", "Loss pulls every light toward Poisson")
srcs = [("coherent, mu = 4", lambda n_: stats.poisson.pmf(n_, 4.0), 1.0),
        ("thermal, mu = 4", lambda n_: statkit.BoseEinstein(4.0).pdf(n_), 5.0),
        ("Fock |8>", fock_in, 0.0)]
etas = (1.0, 0.5, 0.25, 0.1)
print("  source              F       " + "   ".join(f"eta = {e:<4g}" for e in etas).rstrip())
for name, pmf_in, f_in in srcs:
    row = []
    for e in etas:
        pm = thin(pmf_in, e, kmax=300, mmax=300) if e < 1 else pmf_in(np.arange(301)).astype(float)
        m_ = float(np.sum(np.arange(len(pm)) * pm))
        v_ = float(np.sum(np.arange(len(pm)) ** 2 * pm)) - m_**2
        row.append(v_ / m_)
        CHECK_CLOSE(v_ / m_, 1 + e * (f_in - 1), 1e-9, f"{name}: F' = 1 + eta(F - 1) at eta = {e}")
    print(f"  {name:18s}  {f_in:4.2f}    " + "   ".join(f"{x:10.4f}" for x in row))

# =============================================================================
# 2.3 Noise and echo
# =============================================================================

example("2.13", "Squares of Gaussians")
rng = np.random.default_rng(214)
n_mc = 200_000
print("  k    law of sum of k squared N(0,1)   sample mean   sample var    (k, 2k)")
for kdf in (1, 2, 4):
    s_ = np.sum(rng.standard_normal((n_mc, kdf)) ** 2, axis=1)
    law = f"chi-square({kdf}) = Gamma({kdf / 2:g}, 2)"
    print(f"  {kdf}    {law:31s}  {s_.mean():.4f}        {s_.var(ddof=1):.4f}       ({kdf}, {2 * kdf})")
    CHECK_CLOSE(s_.mean(), kdf, 3 * math.sqrt(2 * kdf / n_mc), f"chi-square({kdf}) sample mean")
    # Var of sample variance ~ (mu4 - sigma^4)/n with mu4 = 12k + 3(2k)^2 ... for chi-square k: mu4 = 12k(k + 4)
    CHECK_CLOSE(s_.var(ddof=1), 2 * kdf, 3 * math.sqrt((12 * kdf * (kdf + 4) - 4 * kdf**2) / n_mc), f"chi-square({kdf}) sample var")
    CHECK(np.allclose(stats.chi2.pdf(np.linspace(0.1, 20, 40), kdf), stats.gamma.pdf(np.linspace(0.1, 20, 40), kdf / 2, scale=2),
                      rtol=1e-12), f"chi-square({kdf}) pdf = Gamma({kdf}/2, 2) pdf")
y = np.linspace(0.05, 10, 60)
CHECK(np.allclose(np.exp(-y / 2) / np.sqrt(2 * np.pi * y), stats.chi2.pdf(y, 1), rtol=1e-12),
      "change of variables y = x^2 gives the chi-square(1) density")

example("2.14", "The noise-power threshold")
ex1 = statkit.Exponential(1.0)
print(f"T = ln(1/P_fa) = {T:.4f}; chi-square(2) sf at 2T = {stats.chi2.sf(2 * T, 2):.3e}; "
      f"Exponential(1).isf(1e-6) = {float(ex1.isf(PFA)):.4f}")
print(f"envelope threshold sqrt(T) = {math.sqrt(T):.6f} = {math.sqrt(T) / SIG:.4f} sigma; Rayleigh sf there = {float(statkit.Rayleigh(SIG).sf(math.sqrt(T))):.3e}")
CHECK_CLOSE(float(stats.chi2.sf(2 * T, 2)), 1e-6, 1e-18, "chi-square(2) sf at 2T = 1e-6")
CHECK_CLOSE(float(ex1.isf(PFA)), 6 * math.log(10), 1e-14, "isf = 6 ln 10")
CHECK_CLOSE(math.sqrt(T), 3.716922, 1e-6, "envelope threshold 3.716922")
CHECK_CLOSE(float(statkit.Rayleigh(SIG).sf(math.sqrt(T))), 1e-6, 1e-18, "Rayleigh sf at sqrt(T)")
rng = np.random.default_rng(215)
pw = np.abs(statkit.complex_noise(rng, 2_000_000)) ** 2
n_over = int(np.sum(pw > T))
f5 = float(np.mean(pw > math.log(1e3)))
print(f"2000000 noise samples (seed 215): mean power {pw.mean():.4f}; above ln 1e3: {f5:.6f}; above T: {n_over}")
CHECK_CLOSE(pw.mean(), 1.0, 3 * math.sqrt(1 / 2e6), "mean noise power within 3 s.e.")
CHECK_CLOSE(f5, 1e-3, se_tol(1e-3, 2_000_000), "exceedance of ln 1e3 within 3 s.e.")
CHECK(abs(n_over - 2) <= 3 * math.sqrt(2), "count above T within 3 sd of its Poisson(2) mean (got %d)", n_over)

example("2.15", "Thresholds for N integrated pulses")
print("  N    threshold T_N    T_N/N    in dB per pulse   Poisson check P(Poisson(T_N) <= N-1)   chi2(2N).isf/2")
for npl in (1, 2, 4, 8):
    g = statkit.Gamma(npl, 1.0)
    tn = float(g.isf(PFA))
    pois = float(stats.poisson.cdf(npl - 1, tn))
    hand = math.exp(-tn) * sum(tn**j / math.factorial(j) for j in range(npl))
    print(f"  {npl}    {tn:10.6f}      {tn / npl:7.4f}  {10 * math.log10(tn / npl):7.3f}           {pois:.6e}                        {stats.chi2.isf(PFA, 2 * npl) / 2:10.6f}")
    CHECK_CLOSE(hand, 1e-6, 1e-17, f"N = {npl}: e^-t sum_(j<N) t^j/j! = 1e-6")
    CHECK_CLOSE(float(stats.chi2.isf(PFA, 2 * npl)) / 2, tn, 1e-9, f"N = {npl}: half the chi-square(2N) quantile")
    CHECK_CLOSE(float(g.sf(tn)), 1e-6, 1e-17, f"N = {npl}: Gamma sf at its isf")

# =============================================================================
s0_db = statkit.required_snr_db(0.9, PFA, 0)
s0 = 10 ** (s0_db / 10)
nu0 = math.sqrt(s0)

example("2.16", "The Rice envelope of a steady echo")
rice = statkit.Rice(nu0, SIG)
rg = np.linspace(0.0, 10.0, 201)
direct = np.array([integrate.quad(lambda ph: r_ / (2 * math.pi * SIG**2)
                                  * math.exp(-(r_**2 + nu0**2 - 2 * r_ * nu0 * math.cos(ph)) / (2 * SIG**2)),
                                  0, 2 * math.pi, epsabs=1e-14)[0] for r_ in rg[::20]])
CHECK(np.allclose(direct, rice.pdf(rg[::20]), rtol=1e-9, atol=1e-14), "Rice pdf = phase integral of the 2-D Gaussian")
CHECK(np.allclose(rice.pdf(rg), stats.rice(nu0 / SIG, scale=SIG).pdf(rg), rtol=1e-12, atol=1e-300), "Rice pdf = scipy.stats.rice")
m_int = integrate.quad(lambda r_: r_ * float(rice.pdf(r_)), 0, np.inf, epsabs=1e-12)[0]
v_int = integrate.quad(lambda r_: r_**2 * float(rice.pdf(r_)), 0, np.inf, epsabs=1e-12)[0] - m_int**2
print(f"SNR {s0:.4f} (nu = {nu0:.6f}, sigma = 1/sqrt(2))")
print(f"mean: Laguerre closed form {rice.mean():.9f}, integral of r p(r) {m_int:.9f}, nu + sigma^2/(2 nu) = {nu0 + SIG**2 / (2 * nu0):.6f}")
print(f"variance: 2 sigma^2 + nu^2 - mean^2 = {rice.var():.6f}, integral {v_int:.6f}, high-SNR limit sigma^2 = {SIG**2:.1f}")
print(f"peak of p(r) on a fine grid at r = {rg[np.argmax(rice.pdf(rg))]:.2f}")
CHECK_CLOSE(rice.mean(), m_int, 1e-9, "Rice mean closed form = integral")
CHECK_CLOSE(rice.mean(), 4.617341994, 1e-9, "Rice mean 4.617341994")
CHECK_CLOSE(rice.var(), v_int, 1e-8, "Rice variance closed form = integral")
CHECK(abs(rice.mean() - (nu0 + SIG**2 / (2 * nu0))) < 1e-3, "high-SNR mean nu + sigma^2/(2 nu)")
r_ray = np.linspace(0, 5, 51)
CHECK(np.allclose(statkit.Rice(0.0, SIG).pdf(r_ray), statkit.Rayleigh(SIG).pdf(r_ray), rtol=1e-13, atol=1e-300),
      "Rice with nu = 0 is Rayleigh")

example("2.17", "The steady target and the Marcum function")
a0, b0 = math.sqrt(2 * s0), math.sqrt(2 * T)
pd_q = float(statkit.marcum_q(a0, b0))
pd_int = integrate.quad(lambda r_: float(rice.pdf(r_)), math.sqrt(T), np.inf, epsabs=1e-13)[0]
pd_ser = marcum_series(a0, b0)
print(f"steady target needs {s0_db:.4f} dB = {s0:.4f} for P_d = 0.9 at P_fa = 1e-6")
print(f"Q1(sqrt(2 S), sqrt(2 T)) = Q1({a0:.4f}, {b0:.4f}) = {pd_q:.10f}")
print(f"integral of the Rice pdf above sqrt(T)   = {pd_int:.10f}")
print(f"Bessel series exp(-(a^2+b^2)/2) sum (a/b)^k I_k(ab) = {pd_ser:.10f}")
CHECK_CLOSE(pd_q, 0.9, 1e-10, "Marcum P_d = 0.9 at the root")
CHECK_CLOSE(pd_int, pd_q, 1e-10, "Marcum = integral of the Rice pdf")
CHECK_CLOSE(pd_ser, pd_q, 1e-10, "Marcum = Bessel series")
CHECK_CLOSE(s0_db, 13.18349006, 1e-7, "13.18349 dB (radar course)")
CHECK_CLOSE(float(statkit.Rice(nu0, SIG).sf(math.sqrt(T))), pd_q, 1e-14, "Rice.sf at sqrt(T) = Marcum")

example("2.18", "The steady-target detection curve")
print("  SNR (dB)   P_d (Marcum)    P_d (Bessel series)")
for d in (6.0, 9.0, 11.0, 13.0, 15.0, 17.0):
    sv = 10 ** (d / 10)
    pq = float(statkit.marcum_q(math.sqrt(2 * sv), b0))
    ps = marcum_series(math.sqrt(2 * sv), b0)
    print(f"  {d:5.1f}      {pq:.6f}        {ps:.6f}")
    CHECK_CLOSE(pq, ps, 1e-10, f"Marcum = series at {d} dB")
s05 = statkit.required_snr_db(0.5, PFA, 0)
print(f"P_d = 0.5 at {s05:.2f} dB; P_d = 0.9 at {s0_db:.2f} dB: {s0_db - s05:.2f} dB from a coin toss to 90 %")
CHECK_CLOSE(float(statkit.marcum_q(math.sqrt(2 * 10 ** (s05 / 10)), b0)), 0.5, 1e-10, "P_d = 0.5 at its root")
CHECK_CLOSE(s05, 11.24, 0.005, "11.24 dB for P_d = 0.5")

# =============================================================================
# 2.4 Fluctuating targets, clutter and confirmation
# =============================================================================

example("2.19", "Swerling 1 in closed form")
sw1 = statkit.Swerling(1, s0)
pd1 = sw1.detection_probability(PFA)
avg1 = integrate.quad(lambda x: float(statkit.marcum_q(math.sqrt(2 * x), b0)) * float(sw1.pdf(x)), 0, np.inf,
                      epsabs=1e-12, limit=200)[0]
s1_db = statkit.required_snr_db(0.9, PFA, 1)
s1_hand = math.log(PFA) / math.log(0.9) - 1
print(f"mean SNR {s0_db:.2f} dB: P_fa^(1/(1 + S)) = {pd1:.6f}; Marcum averaged over the exponential = {avg1:.6f}")
print(f"for P_d = 0.9: S = ln P_fa/ln P_d - 1 = {s1_hand:.3f} = {10 * math.log10(s1_hand):.2f} dB (root: {s1_db:.2f} dB), loss {s1_db - s0_db:.2f} dB")
CHECK_CLOSE(pd1, avg1, 1e-9, "Swerling 1 closed form = averaged Marcum")
CHECK_CLOSE(pd1, PFA ** (1 / (1 + s0)), 1e-15, "P_fa^(1/(1+S))")
CHECK_CLOSE(s1_db, 10 * math.log10(s1_hand), 1e-9, "Swerling 1 root = closed form")

example("2.20", "Swerling 3 by the Laplace transform")
sw3 = statkit.Swerling(3, s0)
pd3 = sw3.detection_probability(PFA)
avg3 = integrate.quad(lambda x: float(statkit.marcum_q(math.sqrt(2 * x), b0)) * float(sw3.pdf(x)), 0, np.inf,
                      epsabs=1e-12, limit=200)[0]
aa = 1 + s0 / 2
mix3 = (1 / aa) * math.exp(-T / aa) + (1 - 1 / aa) * float(stats.gamma.sf(T, 2, scale=aa))
s3_db = statkit.required_snr_db(0.9, PFA, 3)
print(f"a = 1 + S/2 = {aa:.4f}: mixture {1 / aa:.4f} Exp(a) + {1 - 1 / aa:.4f} Gamma(2, a)")
print(f"P_d: closed form {pd3:.6f}, mixture tail {mix3:.6f}, Marcum averaged over chi-square(4) {avg3:.6f}")
print(f"for P_d = 0.9: {s3_db:.2f} dB, loss {s3_db - s0_db:.2f} dB")
CHECK_CLOSE(pd3, avg3, 1e-9, "Swerling 3 closed form = averaged Marcum")
CHECK_CLOSE(pd3, mix3, 1e-14, "Swerling 3 closed form = mixture tail")
CHECK_CLOSE(s3_db, 17.30, 0.005, "Swerling 3 needs 17.30 dB")
# moment generating function check: E e^{-s y} = (1 + s)/(1 + a s)^2
rng = np.random.default_rng(221)
snr3 = sw3.sample(rng, 400_000)
y3 = np.abs(np.sqrt(snr3) * np.exp(2j * np.pi * rng.random(400_000)) + statkit.complex_noise(rng, 400_000)) ** 2
sv_ = 0.05
lt_mc = float(np.mean(np.exp(-sv_ * y3)))
lt_cf = (1 + sv_) / (1 + aa * sv_) ** 2
print(f"E exp(-0.05 y): simulated {lt_mc:.5f}, (1 + s)/(1 + a s)^2 = {lt_cf:.5f}")
CHECK_CLOSE(lt_mc, lt_cf, 3 * float(np.std(np.exp(-sv_ * y3))) / math.sqrt(400_000), "Laplace transform within 3 s.e.")

example("2.21", "Simulating the three targets")
rng = np.random.default_rng(202)
ntr = 200_000
print(f"  mean SNR {s0_db:.2f} dB, {ntr} trials per case (seed 202)")
print("    case  SNR law            P_d closed form   Monte Carlo   3 s.e.")
pds = {}
for case, law in ((0, "constant"), (1, "chi-square(2)"), (3, "chi-square(4)")):
    sw = statkit.Swerling(case, s0)
    pd_c = sw.detection_probability(PFA)
    snr = sw.sample(rng, ntr)
    phase = rng.uniform(0, 2 * math.pi, ntr)
    zz = np.sqrt(snr) * np.exp(1j * phase) + SIG * (rng.standard_normal(ntr) + 1j * rng.standard_normal(ntr))
    pd_mc = float(np.mean(np.abs(zz) ** 2 > T))
    pds[case] = pd_c
    print(f"    {case}     {law:17s}  {pd_c:.6f}          {pd_mc:.4f}        {se_tol(pd_c, ntr):.4f}")
    CHECK_CLOSE(pd_mc, pd_c, se_tol(pd_c, ntr), f"Swerling {case}: Monte Carlo within 3 s.e.")
CHECK_CLOSE(pds[1], 0.530815, 5e-7, "Swerling 1 P_d 0.530815")
CHECK_CLOSE(pds[3], 0.626972, 5e-7, "Swerling 3 P_d 0.626972")

# =============================================================================
example("2.22", "Weibull clutter of unit mean power")
c = 1.5
b = 1 / math.sqrt(math.gamma(1 + 2 / c))
wb = statkit.Weibull(c, b)
t_w = float(wb.isf(PFA)) ** 2
print(f"shape c = {c}, scale b = 1/sqrt(Gamma(1 + 2/c)) = {b:.6f}; E A^2 = {wb.var() + wb.mean()**2:.9f}")
print(f"power threshold for P_fa = 1e-6: b^2 (ln 1e6)^(2/c) = {t_w:.4f} = {10 * math.log10(t_w):.2f} dB")
print(f"Rayleigh (c = 2) threshold: {T:.4f} = {10 * math.log10(T):.2f} dB; Weibull is +{10 * math.log10(t_w / T):.2f} dB")
print("   power x   P(power > x): Rayleigh   Weibull c = 1.5   ratio")
for xx in (1.0, 10.0, T, t_w):
    pr, pwb = math.exp(-xx), float(wb.sf(math.sqrt(xx)))
    print(f"   {xx:7.4f}   {pr:.4e}               {pwb:.4e}        {pwb / pr:9.4g}")
    CHECK_CLOSE(pwb, math.exp(-(xx / b**2) ** (c / 2)), 1e-15, f"Weibull power tail at {xx:.4f}")
CHECK_CLOSE(wb.var() + wb.mean() ** 2, 1.0, 1e-14, "unit mean power")
CHECK_CLOSE(t_w, b**2 * T ** (2 / c), 1e-12, "threshold formula")
CHECK_CLOSE(t_w, 27.8426, 5e-5, "threshold 27.8426")
CHECK(np.allclose(wb.pdf(np.linspace(0.01, 4, 50)), stats.weibull_min(c, scale=b).pdf(np.linspace(0.01, 4, 50)), rtol=1e-12),
      "Weibull pdf = scipy weibull_min")

example("2.23", "A Rayleigh threshold in spiky clutter")
leak = float(wb.sf(math.sqrt(T)))
print(f"Rayleigh threshold T = {T:.4f} in Weibull clutter: P_fa = {leak:.4e} ({leak / PFA:.0f} times the design)")
rng = np.random.default_rng(203)
nw = 1_000_000
pwr = wb.sample(rng, nw) ** 2
t3 = b**2 * math.log(1e3) ** (2 / c)
f3, fl = float(np.mean(pwr > t3)), float(np.mean(pwr > T))
print(f"{nw} samples (seed 203): mean power {pwr.mean():.4f}; P(> 1e-3 threshold) = {f3:.6f}; P(> T) = {fl:.6f}")
CHECK_CLOSE(leak, math.exp(-(T / b**2) ** 0.75), 1e-16, "leak = exp(-(T/b^2)^(c/2))")
CHECK_CLOSE(leak / PFA, 284, 0.5 / 284, "284 times the design P_fa")
CHECK_CLOSE(float(pwr.mean()), 1.0, 3 * math.sqrt((b**4 * math.gamma(1 + 4 / c) - 1) / nw), "mean power within 3 s.e.")
CHECK_CLOSE(f3, 1e-3, se_tol(1e-3, nw), "1e-3 exceedance within 3 s.e.")
CHECK_CLOSE(fl, leak, se_tol(leak, nw), "Rayleigh-threshold exceedance within 3 s.e.")

# =============================================================================
example("2.24", "M-of-N confirmation is a binomial tail")
print(f"    {'per-scan p':22s}  {'2-of-3':>10s}  {'3-of-5':>10s}")
for label, pp in (("target, P_d = 0.9", 0.9), ("Swerling 1 at 13.18 dB", pds[1]), ("noise, P_fa = 1e-3", 1e-3)):
    p23, p35 = statkit.m_of_n_probability(pp, 2, 3), statkit.m_of_n_probability(pp, 3, 5)
    print(f"    {label:22s}  {p23:>10.4g}  {p35:>10.4g}")
    CHECK_CLOSE(p23, 3 * pp**2 - 2 * pp**3, 1e-15, f"{label}: 2-of-3 = 3p^2 - 2p^3")
    CHECK_CLOSE(p35, float(stats.binom.sf(2, 5, pp)), 1e-15, f"{label}: 3-of-5 = binom.sf(2, 5, p)")
print(f"    small-p approximations: C(3,2) p^2 = {3e-6:.3g}, C(5,3) p^3 = {10e-9:.3g}")
CHECK_CLOSE(statkit.m_of_n_probability(1e-3, 2, 3) / 3e-6, 1.0, 1e-3, "2-of-3 noise ~ 3 p^2")

example("2.25", "The mean is not the distribution")
pd_steady = statkit.Swerling(0, s0).detection_probability(PFA)
print("  matched mean                            quantity              ratio or value")
print(f"  thermal vs coherent light, mean 4       P(n = 0)              {r0:.1f}x")
print(f"  thermal vs coherent light, mean 4       P(n >= 10)            {r10:.1f}x")
print(f"  Weibull vs Rayleigh clutter, power 1    P(power > ln 1e6)     {leak / PFA:.0f}x")
print(f"  Swerling 1 vs steady target, {s0_db:.2f} dB  P_d                   {pds[1]:.2f} vs {pd_steady:.2f}")
CHECK_CLOSE(pd_steady, 0.9, 1e-10, "steady P_d 0.9")
CHECK(round(r0, 1) == 10.9 and round(r10, 1) == 13.2 and round(pds[1], 2) == 0.53, "summary values")

# =============================================================================
print("\n--- Exercise answers")
# Ex 2.1: Chapter 1's x count
sx = statkit.Binomial(1000, statkit.born_probability(BLOCH, [1, 0, 0]))
zx = (942 - sx.mean()) / sx.std()
print(f"ex2.1: x basis: mean {sx.mean():.4f}, sd {sx.std():.4f}, 942 is {zx:+.2f} sd")
CHECK_CLOSE(sx.std(), math.sqrt(1000 * 0.9330127018922193 * (1 - 0.9330127018922193)), 1e-12, "ex2.1 sd")
CHECK_CLOSE(zx, 1.14, 0.005, "ex2.1 z = 1.14")
sy = statkit.Binomial(1000, 0.5)
print(f"ex2.1: y basis: sd {sy.std():.4f}, 490 is {(490 - 500) / sy.std():+.2f} sd")
CHECK_CLOSE((490 - 500) / sy.std(), -0.63, 0.005, "ex2.1 y z-score")
# Ex 2.3: sum of binomials
conv = np.convolve(stats.binom.pmf(np.arange(301), 300, 0.75), stats.binom.pmf(np.arange(701), 700, 0.75))
CHECK(np.allclose(conv, stats.binom.pmf(np.arange(1001), 1000, 0.75), rtol=1e-9, atol=1e-300),
      "ex2.3: Binomial(300) * Binomial(700) = Binomial(1000)")
print("ex2.3: Binomial(300, 0.75) convolved with Binomial(700, 0.75) = Binomial(1000, 0.75)")
# Ex 2.4: N = 1000, p = 1e-3
kk = np.arange(0, 60)
tv1000 = 0.5 * float(np.sum(np.abs(statkit.Binomial(1000, 1e-3).pdf(kk) - po1.pdf(kk))))
print(f"ex2.4: TV(Binomial(1000, 1e-3), Poisson(1)) = {tv1000:.4e}; bound 1e-3; first-order 2.759e-4")
CHECK_CLOSE(tv1000, 2.759e-4, 0.01 * 2.759e-4, "ex2.4 TV ~ 2.76e-4")
# Ex 2.5: inhomogeneous cells
pi_ = np.r_[np.full(500_000, 1.5e-6), np.full(500_000, 0.5e-6)]
print(f"ex2.5: sum p_i = {pi_.sum():.6f}, Le Cam bound sum p_i^2 = {np.sum(pi_**2):.3e}")
CHECK_CLOSE(np.sum(pi_**2), 1.25e-6, 1e-15, "ex2.5 bound")
pb = np.convolve(statkit.Binomial(500_000, 1.5e-6).pdf(kk), statkit.Binomial(500_000, 0.5e-6).pdf(kk))[:60]
tv_inh = 0.5 * float(np.sum(np.abs(pb - po1.pdf(kk))))
print(f"ex2.5: exact TV distance {tv_inh:.4e}")
CHECK(tv_inh <= 1.25e-6, "ex2.5 TV within bound")
CHECK_CLOSE(tv_inh, 1.25 * 2.759e-7, 0.01 * 1.25 * 2.759e-7, "ex2.5 TV = 1.25 x 2.759e-7")
# Ex 2.8: uniform intensity on [0, 8]
umix = lambda n_: np.array([integrate.quad(lambda x: stats.poisson.pmf(j, x) / 8, 0, 8, epsabs=1e-14)[0] for j in np.atleast_1d(n_)])
mu_m, vu_m, _ = moments(umix, 80)
print(f"ex2.8: intensity uniform on [0, 8]: mean {mu_m:.6f}, var {vu_m:.6f}, Fano {vu_m / mu_m:.6f}")
CHECK_CLOSE(vu_m, 4 + 64 / 12, 1e-9, "ex2.8 variance 28/3")
# Ex 2.9: Fano of the spin count
print(f"ex2.9: Fano factor of Binomial(1000, 0.75) = q = {spin.var() / spin.mean():.2f}")
CHECK_CLOSE(spin.var() / spin.mean(), 0.25, 1e-15, "ex2.9 Fano q")
# Ex 2.11: tail ratio
print(f"ex2.11: P(n >= 10): thermal 0.8^10 = {0.8**10:.7f}, coherent {float(coh.sf(9)):.7f}, ratio {r10:.2f}")
CHECK_CLOSE(r10, 13.204, 0.0005 / 13.2, "ex2.11 ratio 13.20")
# Ex 2.12: two modes
nb2 = stats.nbinom(2, 2 / 6)
print(f"ex2.12: two modes, mean 4: P(0) = {nb2.pmf(0):.6f} = (1/3)^2, variance {nb2.var():.1f}")
CHECK_CLOSE(nb2.pmf(0), 1 / 9, 1e-15, "ex2.12 P(0) = 1/9")
CHECK_CLOSE(nb2.var(), 12.0, 1e-12, "ex2.12 variance 12")
# Ex 2.13 (THEORY ex 1): thermal light thinned
eta = 0.25
p_thin = thin(lambda n_: statkit.BoseEinstein(mu).pdf(n_), eta, kmax=300, mmax=59)
mean_t = float(np.sum(np.arange(60) * p_thin))
var_t = float(np.sum(np.arange(60) ** 2 * p_thin)) - mean_t**2
print(f"ex2.13: thermal light (mean 4) detected with eta = 0.25: mean {mean_t:.6f}, Fano {var_t / mean_t:.6f}")
CHECK(np.allclose(p_thin, statkit.BoseEinstein(eta * mu).pdf(np.arange(60)), rtol=1e-12, atol=1e-300),
      "ex2.13 thinned BE = BE(eta mu)")
CHECK_CLOSE(var_t / mean_t, 2.0, 1e-10, "ex2.13 Fano 2")
# Ex 2.14: efficiency for Q < -0.4 from |8>
for e in (0.4, 0.5):
    pm = thin(fock_in, e, kmax=8, mmax=8)
    m_ = float(np.sum(np.arange(9) * pm)); v_ = float(np.sum(np.arange(9) ** 2 * pm)) - m_**2
    print(f"ex2.14: |8> at eta = {e}: Q = {v_ / m_ - 1:+.4f}")
    CHECK_CLOSE(v_ / m_ - 1, -e, 1e-12, f"ex2.14 Q = -eta at {e}")
# Ex 2.16 (THEORY ex 3): ten pulses
t10 = float(statkit.Gamma(10).isf(PFA))
print(f"ex2.16: 10 pulses: threshold {t10:.6f}; Q(10, T) = {special.gammaincc(10, t10):.3e}; chi2(20) sf at 2T = {stats.chi2.sf(2 * t10, 20):.3e}")
CHECK_CLOSE(t10, 32.710341, 5e-7, "ex2.16 threshold 32.710341")
CHECK_CLOSE(float(stats.chi2.sf(2 * t10, 20)), 1e-6, 1e-18, "ex2.16 chi-square(20)")
print(f"ex2.16: per pulse {t10 / 10:.4f} = {10 * math.log10(t10 / 10):.2f} dB, against {T:.4f} = {10 * math.log10(T):.2f} dB for one pulse")
# Ex 2.18: Gaussian approximation
zq = float(stats.norm.isf(PFA))
tg = 10 + zq * math.sqrt(10)
pf_g = float(special.gammaincc(10, tg))
print(f"ex2.18: normal approximation 10 + {zq:.4f} sqrt(10) = {tg:.4f}; true P_fa there {pf_g:.3e} ({pf_g / PFA:.0f} times)")
CHECK_CLOSE(tg, 25.0316, 5e-5, "ex2.18 Gaussian threshold")
CHECK_CLOSE(pf_g, 2.169e-4, 0.001e-4, "ex2.18 true P_fa")
# Ex 2.20: steady target at 10 dB
p10 = float(statkit.marcum_q(math.sqrt(20), b0))
print(f"ex2.20: steady target at 10 dB: P_d = {p10:.4f}")
CHECK_CLOSE(p10, marcum_series(math.sqrt(20), b0), 1e-10, "ex2.20 series")
# Ex 2.19: Rice at high SNR
big = statkit.Rice(30.0, SIG)
print(f"ex2.19: nu = 30: mean - nu = {big.mean() - 30:.6f} (sigma^2/(2 nu) = {SIG**2 / 60:.6f}), var = {big.var():.6f}")
CHECK_CLOSE(big.mean() - 30, SIG**2 / 60, 1e-5, "ex2.19 mean offset")
CHECK_CLOSE(big.var(), 0.5, 1e-3, "ex2.19 variance -> sigma^2")
# Ex 2.22 (THEORY ex 2): Swerling 1 at P_d = 0.5
s_half = math.log(PFA) / math.log(0.5) - 1
print(f"ex2.22: Swerling 1, P_d = 0.5: S = {s_half:.4f} = {10 * math.log10(s_half):.2f} dB; steady {s05:.2f} dB; loss {10 * math.log10(s_half) - s05:.2f} dB")
CHECK_CLOSE(statkit.required_snr_db(0.5, PFA, 1), 10 * math.log10(s_half), 1e-9, "ex2.22 root")
CHECK_CLOSE(10 * math.log10(s_half) - s05, 1.53, 0.005, "ex2.22 loss 1.53 dB")
# Ex 2.23: P_d = 0.1
s01_0, s01_1 = statkit.required_snr_db(0.1, PFA, 0), statkit.required_snr_db(0.1, PFA, 1)
print(f"ex2.23: P_d = 0.1: steady {s01_0:.2f} dB, Swerling 1 {s01_1:.2f} dB (gain {s01_0 - s01_1:.2f} dB)")
CHECK_CLOSE(s01_1, 10 * math.log10(math.log(PFA) / math.log(0.1) - 1), 1e-9, "ex2.23 Swerling 1 at 0.1")
CHECK(s01_1 < s01_0, "ex2.23 fluctuation helps at P_d = 0.1")
# Ex 2.24: Swerling 3 mixture weights
print(f"ex2.24: weights 1/a = {1 / aa:.4f}, 1 - 1/a = {1 - 1 / aa:.4f}")
# Ex 2.25: Weibull c = 1
b1 = 1 / math.sqrt(math.gamma(3.0))
t_c1 = b1**2 * T**2
print(f"ex2.25: c = 1: b = {b1:.6f}, threshold {t_c1:.4f} = +{10 * math.log10(t_c1 / T):.2f} dB; Rayleigh leak {math.exp(-math.sqrt(T) / b1):.4e}")
CHECK_CLOSE(10 * math.log10(t_c1 / T), 8.39, 0.005, "ex2.25 +8.39 dB")
CHECK_CLOSE(float(statkit.Weibull(1.0, b1).sf(math.sqrt(T))), math.exp(-math.sqrt(2 * T)), 1e-16, "ex2.25 leak")
# Ex 2.26: Weibull amplitude moments
print(f"ex2.26: c = 1.5: E A = {wb.mean():.6f} (Rayleigh {statkit.Rayleigh(SIG).mean():.6f}); sd of power {math.sqrt(b**4 * math.gamma(1 + 4 / c) - 1):.4f} (Rayleigh 1)")
CHECK_CLOSE(wb.mean(), integrate.quad(lambda a_: a_ * float(wb.pdf(a_)), 0, np.inf)[0], 1e-10, "ex2.26 mean amplitude")
# Ex 2.28 (THEORY ex 4)
p35n, p45n, p45t = (statkit.m_of_n_probability(1e-3, 3, 5), statkit.m_of_n_probability(1e-3, 4, 5),
                    statkit.m_of_n_probability(0.9, 4, 5))
print(f"ex2.28: noise passes 3-of-5 with {p35n:.4e}, 4-of-5 with {p45n:.4e}; target (0.9) passes 4-of-5 with {p45t:.5f}")
CHECK_CLOSE(p45t, 5 * 0.9**4 * 0.1 + 0.9**5, 1e-15, "ex2.28 4-of-5 at 0.9")
CHECK(p35n > 1e-9 > p45n, "ex2.28 3-of-5 > 1e-9 > 4-of-5")
CHECK(9.5e-9 < p35n < 1.05e-8, "ex2.28 3-of-5 is ten times the 1e-9 target")
# Ex 2.29: 3-of-5 fixed point
CHECK_CLOSE(statkit.m_of_n_probability(0.5, 3, 5), 0.5, 1e-15, "ex2.29 3-of-5 at 1/2")
print(f"ex2.29: 3-of-5 at p = 0.5: {statkit.m_of_n_probability(0.5, 3, 5):.3f}; at 0.6: {statkit.m_of_n_probability(0.6, 3, 5):.5f}")
# Ex 2.30: Bayes after 2-of-3 (callback to Chapter 1's base rate)
post1 = statkit.bayes_posterior(1e-6, 0.9, 1e-6)
post23 = statkit.bayes_posterior(1e-6, 0.972, statkit.m_of_n_probability(1e-6, 2, 3))
print(f"ex2.30: P(target | alarm) = {post1:.4f}; P(target | 2-of-3 confirmed) = {post23:.8f}")
CHECK_CLOSE(post1, 0.4736845, 5e-8, "ex2.30 one alarm 0.4736845")
CHECK(post23 > 0.999996, "ex2.30 confirmation posterior")

sys.exit(book_finish(2))
