"""ch04.py - worked examples of Chapter 4, "Loops, Divergences and Regularization".

Every number quoted in book/04-loops-regularization.md is printed here and
checked against an independent value: a hand count, a closed form, a second
method of integration, or a known constant.

Conventions: Euclidean momenta, natural units hbar = c = 1, masses and
momenta in units of m unless stated. Dimensional regularization uses
d = 4 - 2 eps in this chapter. The phi^4 coupling is lambda phi^4/4!.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qfd

from itertools import combinations
from scipy import constants as sc
from scipy import integrate, optimize, special

PI2_16 = 16 * math.pi**2          # 16 pi^2, the one-loop factor of four dimensions
GAMMA_E = float(np.euler_gamma)


def degree_from_topology(dim, external, vertices, field_power=4):
    """D = dL - 2I, with I = (nV - E)/2 internal lines and L = I - V + 1 loops."""
    internal = (field_power * vertices - external) // 2
    loops = internal - vertices + 1
    return dim * loops - 2 * internal, internal, loops


def perfect_matchings(points):
    """All ways of pairing up an even list of points (Wick contractions)."""
    if not points:
        yield []
        return
    first, rest = points[0], points[1:]
    for i, partner in enumerate(rest):
        for m in perfect_matchings(rest[:i] + rest[i + 1:]):
            yield [(first, partner)] + m


def cutoff_tadpole(cutoff, mass):
    """int^Lambda d^4k/(2 pi)^4 1/(k^2 + m^2) = [L^2 - m^2 ln(1 + L^2/m^2)]/(16 pi^2)."""
    return (cutoff**2 - mass**2 * math.log1p(cutoff**2 / mass**2)) / PI2_16


# ============================================================================
#  4.1 Power counting
# ============================================================================

example("4.1", "Counting loops in phi^4 diagrams")
diagrams = [  # name, E, V, I counted by hand from the picture
    ("tadpole", 2, 1, 1),
    ("s-channel bubble", 4, 2, 2),
    ("sunset", 2, 2, 3),
    ("double scoop", 2, 2, 3),
    ("figure-eight (vacuum)", 0, 1, 2),
    ("basketball (vacuum)", 0, 2, 4),
    ("six-point triangle", 6, 3, 3),
    ("chain of two bubbles", 4, 3, 4),
]
print(f"{'diagram':24s}  E  V  I  L   D = 4L - 2I   4 - E")
for name, E, V, I in diagrams:
    L = I - V + 1
    D = 4 * L - 2 * I
    print(f"{name:24s} {E:2d} {V:2d} {I:2d} {L:2d}   {D:6d}       {4 - E:5d}")
    CHECK(4 * V == E + 2 * I, "%s: 4V = E + 2I", name)
    CHECK(D == qfd.superficial_degree(4, E, V) == 4 - E, "%s: D = 4 - E", name)

example("4.2", "Mass dimensions of phi^n couplings")
cases = [(4, 3), (4, 4), (4, 6), (3, 6), (6, 3), (2, 8)]
want = [1, 0, -2, 0, 0, 2]
for (d, n), w in zip(cases, want):
    g = float(qfd.coupling_mass_dimension(d, n))
    print(f"  phi^{n} in d = {d}: [g] = {g:g}")
    CHECK(g == w, "[g] for phi^%d in d = %d is %d", n, d, w)
print("  critical dimension d_c = 2n/(n - 2), where [g] = 0:")
for n in (3, 4, 6, 8):
    dc = 2 * n / (n - 2)
    print(f"    phi^{n}: d_c = {dc:.6g}")
    CHECK(abs(float(qfd.coupling_mass_dimension(dc, n))) < 1e-14, "[g] = 0 at d_c for phi^%d", n)

example("4.3", "The degree from the external legs")
print("D = d - (d-2)E/2 + (d-4)V against D = dL - 2I from the topology:")
for d, E in ((4, 2), (4, 4), (4, 6), (3, 2), (3, 4), (6, 4)):
    ds = [qfd.superficial_degree(d, E, V) for V in (1, 2, 3)]
    dt = [degree_from_topology(d, E, V)[0] for V in (1, 2, 3)]
    print(f"  d = {d}, E = {E}: D(V = 1, 2, 3) = " + ", ".join(f"{x:g}" for x in ds))
    CHECK(ds == dt, "d = %d, E = %d: formula = topology", d, E)

example("4.4", "What D predicts about the cutoff")
print("I_n(Lambda) = int^Lambda d^4k/(2 pi)^4 (k^2 + 1)^-n, by radial quadrature")
print(" Lambda   16pi^2 I_1/Lambda^2   16pi^2 I_2   16pi^2 Lambda^2 [I_3(inf) - I_3(Lambda)]")
i3_inf = qfd.loop_integral_radial(4, 3, 1.0)
CHECK_CLOSE(i3_inf, 1 / (32 * math.pi**2), 1e-12, "I_3(inf) = 1/(32 pi^2)")
for lam in (10.0, 100.0, 1000.0):
    i1 = qfd.loop_integral_radial(4, 1, 1.0, cutoff=lam)
    i2 = qfd.loop_integral_radial(4, 2, 1.0, cutoff=lam)
    tail = i3_inf - qfd.loop_integral_radial(4, 3, 1.0, cutoff=lam)
    a, b, c = PI2_16 * i1 / lam**2, PI2_16 * i2, PI2_16 * lam**2 * tail
    print(f" {lam:6.0f}      {a:.6f}          {b:.6f}       {c:.6f}")
    CHECK_CLOSE(i1, cutoff_tadpole(lam, 1.0), 1e-11, "tadpole closed form")
    CHECK_CLOSE(b, math.log1p(lam**2) - lam**2 / (lam**2 + 1), 1e-10, "bubble closed form")
    x = lam**2 + 1
    CHECK_CLOSE(c, lam**2 * (1 / x - 1 / (2 * x * x)), 2e-5, "I_3 tail closed form")

example("4.5", "Divergent subdiagrams")
# (name, E, V, I) of a whole diagram and of its divergent one-loop subdiagrams
nested = [
    ("six-point, bubble on a leg pair", (6, 4, 5), [("bubble", 2, 2)]),
    ("chain of two bubbles", (4, 3, 4), [("left bubble", 2, 2), ("right bubble", 2, 2)]),
    ("sunset", (2, 2, 3), [("any two of its three lines", 2, 2)]),
]
for name, (E, V, I), subs in nested:
    L = I - V + 1
    D = 4 * L - 2 * I
    print(f"  {name}: E = {E}, V = {V}, I = {I}, L = {L}, D = {D}")
    CHECK(D == 4 - E and 4 * V == E + 2 * I, "%s whole diagram", name)
    for sname, sV, sI in subs:
        sE = 4 * sV - 2 * sI          # legs of the subdiagram that leave it
        sL = sI - sV + 1
        sD = 4 * sL - 2 * sI
        print(f"     subdiagram {sname}: V = {sV}, I = {sI}, L = {sL}, its own E = {sE}, D = {sD}")
        CHECK(sD == 4 - sE == 0, "%s: subdiagram D = 0", sname)

example("4.6", "phi^4 in three, four and six dimensions")
print("  D(V) for V = 1..6:")
for d in (3, 4, 6):
    for E in (2, 4):
        Ds = [qfd.superficial_degree(d, E, V) for V in range(1, 7)]
        print(f"    d = {d}, E = {E}: " + " ".join(f"{x:3g}" for x in Ds))
        slope = Ds[1] - Ds[0]
        CHECK(slope == d - 4 and all(Ds[k + 1] - Ds[k] == slope for k in range(5)),
              "slope of D in V is d - 4 = %d", d - 4)
print("  divergent loop diagrams (L >= 1, D >= 0, E >= 2) of phi^4 in d = 3, V <= 20:")
found = []
for V in range(1, 21):
    for E in range(2, 4 * V + 1, 2):
        D, I, L = degree_from_topology(3, E, V)
        if L >= 1 and D >= 0:
            found.append((E, V, D))
            print(f"    E = {E}, V = {V}, L = {L}: D = {D:g}")
CHECK(found == [(2, 1, 1), (2, 2, 0)], "phi^4_3: only the tadpole and the sunset diverge")

example("4.7", "Fermi's constant and the electroweak scale")
gf = qfd.G_FERMI_GEV2
print(f"  G_F = {gf:.7e} GeV^-2, [G_F] = -2")
print(f"  G_F^(-1/2) = {gf ** -0.5:.2f} GeV,  v = (sqrt(2) G_F)^(-1/2) = {(math.sqrt(2) * gf) ** -0.5:.2f} GeV")
for E in (1.0, 10.0, 100.0, 292.81):
    print(f"  E = {E:7.2f} GeV: G_F E^2 = {gf * E * E:.4g}")
CHECK_CLOSE(gf, 1.1663787e-5, 1e-12, "CODATA G_F")
CHECK_CLOSE((math.sqrt(2) * gf) ** -0.5, 246.22, 1e-4, "v = 246.22 GeV (PDG)")
CHECK_CLOSE(gf ** -0.5, 2 ** 0.25 * 246.2196508, 1e-7, "G_F^-1/2 = 2^(1/4) v")
CHECK_CLOSE(gf * 292.81**2, 1.0, 1e-4, "G_F E^2 = 1 at E = G_F^-1/2")

example("4.8", "Newton's constant and the Planck mass")
gn_codata = sc.physical_constants["Newtonian constant of gravitation over h-bar c"][0]
gev = 1e9 * sc.e                                  # J
gn_si = sc.G / (sc.hbar * sc.c) * (gev / sc.c**2) ** 2   # GeV^-2 from G, hbar, c
mpl = gn_si ** -0.5
print(f"  G_N/(hbar c) = {gn_si:.5e} GeV^-2 (CODATA table: {gn_codata:.5e})")
print(f"  M_Pl = G_N^(-1/2) = {mpl:.5e} GeV;  M_Pl / v = {mpl / 246.22:.3e}")
print(f"  G_N E^2 at E = 1 TeV: {gn_si * 1e6:.2e}")
CHECK_CLOSE(gn_si / gn_codata, 1.0, 2e-5, "G_N from SI constants = CODATA G/(hbar c)")
CHECK_CLOSE(mpl / 1.22089e19, 1.0, 1e-5, "Planck mass 1.22089e19 GeV")

# ============================================================================
#  4.2 Regulating the bubble
# ============================================================================

example("4.9", "The symmetry factor of the bubble")
# external points 0..3; vertex A legs 4..7; vertex B legs 8..11
A, B = set(range(4, 8)), set(range(8, 12))
owner = {p: ("A" if p in A else "B") for p in range(4, 12)}
weights = {}
total = 0
for m in perfect_matchings(list(range(12))):
    total += 1
    ext = {}
    ab = selfA = selfB = extext = 0
    for p, q in m:
        if p < 4 and q < 4:
            extext += 1
        elif p < 4 or q < 4:
            e, v = (p, q) if p < 4 else (q, p)
            ext[e] = owner[v]
        elif owner[p] != owner[q]:
            ab += 1
        elif owner[p] == "A":
            selfA += 1
        else:
            selfB += 1
    if extext:
        cls = "external lines joined directly"
    elif ab == 2:
        groups = frozenset(frozenset(e for e in ext if ext[e] == v) for v in "AB")
        cls = {frozenset({frozenset({0, 1}), frozenset({2, 3})}): "s",
               frozenset({frozenset({0, 2}), frozenset({1, 3})}): "t",
               frozenset({frozenset({0, 3}), frozenset({1, 2})}): "u"}.get(groups, "other")
    elif ab == 1 and (selfA == 1 or selfB == 1):
        cls = "tadpole on a leg"
    else:
        cls = "other"
    weights[cls] = weights.get(cls, 0) + 1
norm = 2 * 24 * 24                     # 2! (4!)^2 from the expansion of exp(-S_int)
print(f"  12 points (4 external + 2 vertices x 4 legs): {total} contractions = 11!!")
for cls in ("s", "t", "u", "tadpole on a leg"):
    print(f"  {cls:16s}: {weights[cls]:4d} contractions, weight {weights[cls]}/{norm} = {weights[cls] / norm:g}")
CHECK(total == 10395, "11!! = 10395 matchings")
for cls in "stu":
    CHECK(weights[cls] == 576 and weights[cls] / norm == 0.5, "%s-channel bubble has symmetry factor 1/2", cls)
CHECK(weights["tadpole on a leg"] / norm == 2.0, "four leg tadpoles of weight 1/2 each")

example("4.10", "The sphere area and the cutoff bubble")
for d, known in ((2, 2 * math.pi), (3, 4 * math.pi), (4, 2 * math.pi**2)):
    sd = 2 * math.pi ** (d / 2) / special.gamma(d / 2)
    rad = integrate.quad(lambda k: k ** (d - 1) * math.exp(-k * k), 0, np.inf, epsabs=0, epsrel=1e-13)[0]
    print(f"  S_{d} = {sd:.8f} (known {known:.8f});  S_{d} int k^{d - 1} e^(-k^2) dk = {sd * rad:.8f} = pi^({d}/2)")
    CHECK_CLOSE(sd, known, 1e-13, "sphere area")
    CHECK_CLOSE(sd * rad, math.pi ** (d / 2), 1e-12, "Gaussian integral in d dimensions")
print("  bubble at p = 0, m = 1, hard cutoff:")
for lam in (10.0, 100.0, 1000.0):
    cut = float(qfd.bubble_cutoff(lam, 1.0))
    rad = qfd.loop_integral_radial(4, 2, 1.0, cutoff=lam)
    print(f"    Lambda = {lam:6.0f}: closed form {cut:.8f}   radial quadrature {rad:.8f}")
    CHECK_CLOSE(cut, rad, 1e-12, "cutoff bubble closed form vs quadrature")

example("4.11", "Each decade adds the same amount")
step = 2 * math.log(10) / PI2_16
print(f"  I(10 Lambda) - I(Lambda), m = 1;  ln(100)/(16 pi^2) = {step:.8f}")
for lam in (1.0, 10.0, 100.0, 1000.0):
    inc = float(qfd.bubble_cutoff(10 * lam, 1.0) - qfd.bubble_cutoff(lam, 1.0))
    print(f"    Lambda = {lam:6.0f}: {inc:.8f}")
CHECK_CLOSE(float(qfd.bubble_cutoff(1e4, 1.0) - qfd.bubble_cutoff(1e3, 1.0)), step, 3e-8, "increment per decade (up to m^2/Lambda^2)")
asym = (math.log(1e6) - 1) / PI2_16
print(f"  Lambda = 1000: exact {float(qfd.bubble_cutoff(1000.0, 1.0)):.8f},  (ln(Lambda^2/m^2) - 1)/(16 pi^2) = {asym:.8f}")
CHECK_CLOSE(float(qfd.bubble_cutoff(1000.0, 1.0)), asym, 2e-8, "large-Lambda form")

example("4.12", "The master integral at non-integer dimension")
print("  I(d, n) = int d^dk/(2 pi)^d (k^2 + Delta)^-n, Delta = 1.3")
for d, n in ((2, 2), (3, 2), (3, 3), (3.5, 2), (1.5, 1)):
    f_val = float(qfd.loop_integral_dimreg(d, n, 1.3))
    r_val = qfd.loop_integral_radial(d, n, 1.3)
    print(f"    d = {d:3g}, n = {n}: Gamma formula {f_val:.8g}   radial quadrature {r_val:.8g}")
    CHECK_CLOSE(f_val, r_val, 1e-11, "master formula vs radial")
cf3 = 1 / (8 * math.pi * math.sqrt(1.3))
print(f"    d = 3, n = 2 by hand: 1/(8 pi sqrt(Delta)) = {cf3:.8f}")
CHECK_CLOSE(float(qfd.loop_integral_dimreg(3, 2, 1.3)), cf3, 1e-13, "d = 3 closed form")

example("4.13", "The pole at d = 4")
res = 1 / (8 * math.pi**2)
slope = (math.log(4 * math.pi) - GAMMA_E) / PI2_16
print(f"  (4 - d) I(d, 2), Delta = 1 -> 1/(8 pi^2) = {res:.8f}")
for d in (3.9, 3.99, 3.999):
    val = (4 - d) * float(qfd.loop_integral_dimreg(d, 2, 1.0))
    print(f"    d = {d}: {val:.8f}   (value - residue)/(4 - d) = {(val - res) / (4 - d):.6f}")
print(f"  slope (ln 4 pi - gamma_E)/(16 pi^2) = {slope:.6f}")
v3999 = 0.001 * float(qfd.loop_integral_dimreg(3.999, 2, 1.0))
CHECK_CLOSE(v3999, res, 2e-5, "residue")
CHECK_CLOSE((v3999 - res) / 0.001, slope, 2e-3 * slope, "linear approach to the residue")

example("4.14", "The MS-bar finite part")
mu2, delta = 4.0, 1.0
target = math.log(mu2 / delta) / PI2_16
print(f"  mu^2 = 4, Delta = 1:  ln(mu^2/Delta)/(16 pi^2) = {target:.8f}")
for eps in (1e-3, 1e-4, 1e-5):
    full = mu2**eps * float(qfd.loop_integral_dimreg(4 - 2 * eps, 2, delta))
    sub = full - (1 / eps - GAMMA_E + math.log(4 * math.pi)) / PI2_16
    print(f"    eps = {eps:.0e}: mu^(2 eps) I = {full:.6f};  minus (1/eps - gamma_E + ln 4pi)/(16 pi^2) = {sub:.8f}")
    CHECK_CLOSE(sub, target, 12 * eps / PI2_16, "MS-bar remainder is ln(mu^2/Delta)/(16 pi^2) + O(eps)")

example("4.15", "MS against MS-bar")
c = math.log(4 * math.pi) - GAMMA_E
print(f"  ln 4pi - gamma_E = {c:.8f};  4 pi e^(-gamma_E) = {math.exp(c):.6f};  sqrt = {math.exp(c / 2):.6f}")
eps = 1e-6
ms = float(qfd.loop_integral_dimreg(4 - 2 * eps, 2, 1.0)) - 1 / (eps * PI2_16)   # mu = 1, pole only
msbar = qfd.bubble_msbar(0.0, 1.0, math.exp(c))                                  # mu-bar^2 = 4 pi e^-gamma
print(f"  bubble at p = 0, m = 1:  MS at mu = 1: {ms:.6f};  MS-bar at mu = {math.exp(c / 2):.4f}: {msbar:.6f}")
CHECK_CLOSE(c, 1.9538085, 1e-7, "ln 4 pi - gamma_E")
CHECK_CLOSE(ms, msbar, 2e-6, "MS at mu = MS-bar at mu sqrt(4 pi e^-gamma)")

example("4.16", "Cutoff and MS-bar, one constant apart")
for lam in (10.0, 100.0, 1000.0):
    cut = float(qfd.bubble_cutoff(lam, 1.0))
    ms = qfd.bubble_msbar(0.0, 1.0, lam**2)
    print(f"  Lambda = mu = {lam:6.0f}: cutoff {cut:.8f}   MS-bar {ms:.8f}   difference {cut - ms:+.8f}")
    CHECK_CLOSE(cut - ms, (-1 + math.log1p(1 / lam**2) + 1 / (lam**2 + 1)) / PI2_16, 1e-12,
                "difference closed form")
print(f"  -1/(16 pi^2) = {-1 / PI2_16:+.8f}")
CHECK_CLOSE(float(qfd.bubble_cutoff(1000.0, 1.0)) - qfd.bubble_msbar(0.0, 1.0, 1e6), -1 / PI2_16, 3e-8,
            "difference tends to -1/(16 pi^2)")

example("4.17", "A difference that no regulator changes")
want = math.log(4.0) / PI2_16
ms_diff = qfd.bubble_msbar(0.0, 1.0, 1.0) - qfd.bubble_msbar(0.0, 4.0, 1.0)
print(f"  I(m = 1) - I(m = 2) at p = 0:  ln(4)/(16 pi^2) = {want:.8f}")
for lam in (10.0, 100.0, 1000.0):
    d_cut = float(qfd.bubble_cutoff(lam, 1.0) - qfd.bubble_cutoff(lam, 2.0))
    print(f"    cutoff, Lambda = {lam:6.0f}: {d_cut:.8f}")
print(f"    MS-bar, any mu:          {ms_diff:.8f}")
CHECK_CLOSE(ms_diff, want, 1e-13, "MS-bar difference")
CHECK_CLOSE(float(qfd.bubble_cutoff(1000.0, 1.0) - qfd.bubble_cutoff(1000.0, 2.0)), want, 1e-7,
            "cutoff difference at Lambda = 1000")
CHECK_CLOSE(qfd.bubble_msbar(0.0, 1.0, 37.0) - qfd.bubble_msbar(0.0, 4.0, 37.0), want, 1e-13,
            "MS-bar difference independent of mu")

# ============================================================================
#  4.3 Feynman parameters
# ============================================================================

example("4.18", "Feynman's identity for two denominators")
for a, b in ((2.0, 5.0), (1.0, 1.0), (0.3, 7.0), (1.0, 100.0)):
    f = qfd.feynman_parameter_integral(a, b)
    print(f"  A = {a:5g}, B = {b:5g}: int_0^1 dx [xA + (1-x)B]^-2 = {f:.12f};  1/(AB) = {1 / (a * b):.12f}")
    CHECK_CLOSE(f, 1 / (a * b), 1e-12, "Feynman identity")

example("4.19", "Three denominators and a squared one")
a, b, cc = 1.5, 4.0, 0.7
three = integrate.dblquad(lambda y, x: 2.0 / (x * a + y * b + (1 - x - y) * cc) ** 3,
                          0, 1, 0, lambda x: 1 - x, epsabs=0, epsrel=1e-12)[0]
sq = integrate.quad(lambda x: 2 * x / (x * a + (1 - x) * b) ** 3, 0, 1, epsabs=0, epsrel=1e-13)[0]
print(f"  A = {a}, B = {b}, C = {cc}")
print(f"  2 int dx dy [xA + yB + (1-x-y)C]^-3 = {three:.10f};  1/(ABC) = {1 / (a * b * cc):.10f}")
print(f"  int_0^1 dx 2x [xA + (1-x)B]^-3     = {sq:.10f};  1/(A^2 B) = {1 / (a * a * b):.10f}")
CHECK_CLOSE(three, 1 / (a * b * cc), 1e-10, "three-denominator identity")
CHECK_CLOSE(sq, 1 / (a * a * b), 1e-12, "squared-denominator identity")


def bubble3_feynman(p, m=1.0):
    """d = 3 bubble from Feynman parameters and the master integral (n = 2, d = 3)."""
    f = lambda x: float(qfd.loop_integral_dimreg(3, 2, m * m + x * (1 - x) * p * p))
    return integrate.quad(f, 0, 1, epsabs=0, epsrel=1e-12)[0]


def bubble3_direct(p, m=1.0):
    """d = 3 bubble in spherical coordinates, angle done by hand, no shift, no parameters."""
    f = lambda k: k * k / (k * k + m * m) / (2 * k * p) * math.log(((k + p) ** 2 + m * m) / ((k - p) ** 2 + m * m))
    return integrate.quad(f, 0, np.inf, epsabs=0, epsrel=1e-11, limit=400)[0] / (4 * math.pi**2)


example("4.20", "The three-dimensional bubble at nonzero momentum")
print("  B_3(p) = int d^3k/(2 pi)^3 1/((k^2 + 1)((k + p)^2 + 1))")
print("      p    Feynman parameters   direct (no shift)   arctan(p/2)/(4 pi p)")
for p in (0.5, 2.0, 10.0):
    fp, dr, cf = bubble3_feynman(p), bubble3_direct(p), math.atan(p / 2) / (4 * math.pi * p)
    print(f"   {p:5.1f}      {fp:.10f}       {dr:.10f}       {cf:.10f}")
    CHECK_CLOSE(fp, cf, 1e-11, "Feynman-parameter d = 3 bubble")
    CHECK_CLOSE(dr, cf, 1e-9, "direct d = 3 bubble")


def shifted_integral(cutoff, shift, power_num, mass=1.0):
    """int_{|k|<Lambda} d^4k/(2 pi)^4 g(k + a), with g = k_par/(k^2+m^2)^2 (power_num = 1)
    or g = 1/(k^2+m^2)^2 (power_num = 0); k_par is the component along a.
    Hyperspherical coordinates: d^4k = k^3 dk sin^2(chi) dchi 4 pi, k.a = k a cos(chi)."""
    def g(chi, k):
        kpar = k * math.cos(chi) + shift
        den = (k * k + 2 * k * shift * math.cos(chi) + shift * shift + mass * mass) ** 2
        num = kpar if power_num == 1 else 1.0
        return k**3 * math.sin(chi) ** 2 * num / den
    val = integrate.dblquad(g, 0, cutoff, 0, math.pi, epsabs=1e-13, epsrel=1e-11)[0]
    return 4 * math.pi * val / (2 * math.pi) ** 4


example("4.21", "A shift that leaves a surface term")
surf = 1 / (32 * math.pi**2)
print(f"  shift a = 1, m = 1;  a/(32 pi^2) = {surf:.8f}")
print("   Lambda   linear (D = 1): int g(k + a)   log (D = 0): int h(k + a) - int h(k)")
for lam in (10.0, 100.0, 1000.0):
    lin = shifted_integral(lam, 1.0, 1)
    log_shift = shifted_integral(lam, 1.0, 0) - float(qfd.bubble_cutoff(lam, 1.0))
    print(f"   {lam:6.0f}         {lin:.8f}                    {log_shift:+.3e}")
    if lam == 1000.0:
        CHECK_CLOSE(lin, surf, 1e-5, "surface term a/(32 pi^2)")
        CHECK(abs(log_shift) < 1e-5, "log-divergent integral: shift costs nothing as Lambda grows")
CHECK(abs(shifted_integral(10.0, 0.0, 1)) < 1e-14, "unshifted odd integral vanishes")
r = (shifted_integral(100.0, 1.0, 0) - float(qfd.bubble_cutoff(100.0, 1.0))) / \
    (shifted_integral(1000.0, 1.0, 0) - float(qfd.bubble_cutoff(1000.0, 1.0)))
CHECK(95 < r < 105, "log-divergent shift difference falls like 1/Lambda^2 (ratio %.2f)", r)

example("4.22", "The MS-bar bubble at p^2 = m^2")
b1 = PI2_16 * qfd.bubble_msbar(1.0, 1.0, 1.0)
beta = math.sqrt(5)
b1_cf = 2 - beta * math.log((beta + 1) / (beta - 1))
print(f"  16 pi^2 B(p^2 = m^2 = mu^2): Feynman-parameter quadrature {b1:.8f}")
print(f"  closed form 2 - sqrt(5) ln((sqrt(5) + 1)/(sqrt(5) - 1)) = {b1_cf:.8f}")
CHECK_CLOSE(b1, b1_cf, 1e-12, "MS-bar bubble at p^2 = m^2")
CHECK_CLOSE(qfd.phi4_bubble_msbar(1.0, 1.0, 1.0), qfd.bubble_msbar(1.0, 1.0, 1.0), 1e-15,
            "Chapter 5's phi4_bubble_msbar is the same integral")


def closed_bubble(p2, m2=1.0, mu2=1.0):
    b = math.sqrt(1 + 4 * m2 / p2)
    return math.log(mu2 / m2) + 2 - b * math.log((b + 1) / (b - 1))


example("4.23", "Small and large momentum")
print("  16 pi^2 B(p^2), mu = m = 1")
print("     p^2    quadrature     closed form    approximation")
for p2 in (0.01, 0.1, 1.0):
    qv, cf = PI2_16 * qfd.bubble_msbar(p2, 1.0, 1.0), closed_bubble(p2)
    print(f"  {p2:7g}  {qv:+.8f}   {cf:+.8f}   {-p2 / 6 + p2**2 / 60:+.8f}  (-p^2/6 + p^4/60)")
    CHECK_CLOSE(qv, cf, 1e-11, "quadrature vs closed form")
for p2 in (100.0, 1e4, 1e6):
    qv, cf = PI2_16 * qfd.bubble_msbar(p2, 1.0, 1.0), closed_bubble(p2)
    print(f"  {p2:7g}  {qv:+.8f}   {cf:+.8f}   {2 - math.log(p2):+.8f}  (2 - ln p^2)")
    CHECK_CLOSE(qv, cf, 1e-11, "quadrature vs closed form")
CHECK_CLOSE(PI2_16 * qfd.bubble_msbar(0.01, 1.0, 1.0), -0.01 / 6 + 1e-4 / 60, 1e-8, "small-p series")
CHECK_CLOSE(PI2_16 * qfd.bubble_msbar(1e6, 1.0, 1.0), 2 - math.log(1e6), 3e-5, "large-p form")
CHECK(abs(PI2_16 * qfd.bubble_msbar(1e4, 1.0, 1.0) - 2 + math.log(1e4))
      > abs(PI2_16 * qfd.bubble_msbar(1e6, 1.0, 1.0) - 2 + math.log(1e6)), "large-p form improves with p")

example("4.24", "The vacuum-polarization weight")
w = lambda Q2: integrate.quad(lambda x: x * (1 - x) * math.log1p(x * (1 - x) * Q2), 0, 1,
                              epsabs=0, epsrel=1e-12)[0]
print("  V(Q^2) = int_0^1 dx x(1-x) ln(1 + x(1-x) Q^2/m^2)")
print("     Q^2/m^2    V(Q^2)       approximation")
print(f"        0.01   {w(0.01):.8f}   {0.01 / 30:.8f}  (Q^2/(30 m^2))")
for Q2 in (100.0, 1e4, 1e6):
    print(f"  {Q2:10g}   {w(Q2):.8f}   {math.log(Q2) / 6 - 5 / 18:.8f}  (ln(Q^2/m^2)/6 - 5/18)")
ln_int = integrate.quad(lambda x: x * (1 - x) * math.log(x * (1 - x)), 0, 1, epsabs=0, epsrel=1e-12)[0]
print(f"  int_0^1 x(1-x) ln(x(1-x)) dx = {ln_int:.10f} = -5/18")
CHECK_CLOSE(ln_int, -5 / 18, 1e-11, "-5/18")
CHECK_CLOSE(w(1e6), math.log(1e6) / 6 - 5 / 18, 1e-4, "large-Q form")
CHECK_CLOSE(w(0.01), 0.01 / 30, 1e-6, "small-Q form")

# ============================================================================
#  4.4 Where a cutoff fails
# ============================================================================


def angular_moment(d, power):
    """<n_1^power> over the unit sphere in d dimensions, by the polar-angle integral
    int cos^p(chi) sin^(d-2)(chi) dchi / int sin^(d-2)(chi) dchi (valid for real d > 1)."""
    num = integrate.quad(lambda c: math.cos(c) ** power * math.sin(c) ** (d - 2), 0, math.pi, epsabs=1e-13, epsrel=1e-13)[0]
    den = integrate.quad(lambda c: math.sin(c) ** (d - 2), 0, math.pi, epsabs=0, epsrel=1e-13)[0]
    return num / den


example("4.25", "Symmetric integration")
for d in (3, 4, 3.5):
    m2 = angular_moment(d, 2)
    print(f"  d = {d:3g}: <n_1^2> = {m2:.10f} = 1/d = {1 / d:.10f};  |<n_1>| < 1e-14")
    CHECK_CLOSE(m2, 1 / d, 1e-12, "<n_mu n_nu> = delta/d")
    CHECK(abs(angular_moment(d, 1)) < 1e-14, "odd moment vanishes")


example("4.26", "P below two dimensions")
print("  P = (2/d) int k^2/(k^2+1)^2 - int 1/(k^2+1), m = 1, no regulator")
for d in (0.8, 1.2, 1.5):
    t1 = (2 / d) * qfd.loop_integral_radial(d, 2, 1.0, numerator=1)
    t2 = qfd.loop_integral_radial(d, 1, 1.0)
    P = qfd.vacuum_polarization_zero(d, 1.0)
    kz = math.sqrt(d / (2 - d))
    print(f"    d = {d}: first term {t1:.8f}   second term {t2:.8f}   |P| < 1e-12   integrand changes sign at k = {kz:.4f}")
    CHECK(abs(P) < 1e-12, "P = 0 for d < 2")
    CHECK_CLOSE(t2, float(qfd.loop_integral_dimreg(d, 1, 1.0)), 1e-11, "second term = Gamma formula")
    CHECK(abs((2 / d - 1) * kz**2 - 1) < 1e-12, "sign change at k^2 = d/(2 - d)")

example("4.27", "A cutoff gives the photon a mass")
q = -1 / (32 * math.pi**2)
print(f"  d = 4, m = 1:  -1/(32 pi^2) = {q:.8f}")
for lam in (10.0, 100.0, 1000.0):
    P = qfd.vacuum_polarization_zero(4, 1.0, cutoff=lam)
    cf = -lam**4 / (32 * math.pi**2 * (lam**2 + 1))
    print(f"    Lambda = {lam:6.0f}: P = {P:.8f}   -Lambda^4/(32 pi^2 (Lambda^2 + m^2)) = {cf:.8f}   P/Lambda^2 = {P / lam**2:.8f}")
    CHECK_CLOSE(P, cf, 1e-9, "cutoff P closed form")
CHECK_CLOSE(qfd.vacuum_polarization_zero(4, 1.0, cutoff=1000.0) / 1e6, q, 1e-8, "P/Lambda^2 -> -1/(32 pi^2)")

example("4.28", "Zero in dimensional regularization")
print("  P = ((2-d)/d) I(d,1) - (2/d) m^2 I(d,2), m = 1")
for d in (3.7, 3.99, 3.999):
    t1 = (2 - d) / d * float(qfd.loop_integral_dimreg(d, 1, 1.0))
    t2 = (2 / d) * float(qfd.loop_integral_dimreg(d, 2, 1.0))
    print(f"    d = {d}: terms {t1:.8f} and {t2:.8f}   |P| < 1e-12 x term   (4 - d) x term = {(4 - d) * t1:.6f}")
    CHECK(abs(t1 - t2) < 1e-12 * abs(t1), "P = 0 at d = %g", d)
print(f"  1/(16 pi^2) = {1 / PI2_16:.6f}")
CHECK_CLOSE(0.001 * (2 - 3.999) / 3.999 * float(qfd.loop_integral_dimreg(3.999, 1, 1.0)), 1 / PI2_16, 2e-5,
            "each term ~ m^2/(16 pi^2 (4 - d))")

example("4.29", "No quadratic divergence in dimensional regularization")
print("  tadpole I(d, 1) = int d^dk/(2 pi)^d 1/(k^2 + m^2)")
for m in (1.0, 2.0, 3.0):
    dr = 0.001 * float(qfd.loop_integral_dimreg(3.999, 1, m * m))
    cut = PI2_16 * qfd.loop_integral_radial(4, 1, m * m, cutoff=100.0) - 100.0**2
    print(f"    m = {m:g}: dim reg (4 - d) I at d = 3.999: {dr:.6f}  (-m^2/(8 pi^2) = {-m * m / (8 * math.pi**2):.6f});"
          f"  cutoff 16pi^2 I - Lambda^2 at Lambda = 100: {cut:.4f}")
    CHECK_CLOSE(dr, -m * m / (8 * math.pi**2), 1.5e-3 * m * m, "dim-reg pole is proportional to m^2")
    CHECK_CLOSE(cut, -m * m * math.log1p(1e4 / (m * m)), 1e-7, "cutoff tadpole minus Lambda^2")

# ============================================================================
#  Exercise answers
# ============================================================================
print("\n--- Exercise answers")

# Ex 4.2: phi^3 in d = 6
d6 = [qfd.superficial_degree(6, E, V, field_power=3) for E, V in ((2, 2), (2, 4), (3, 3), (4, 2))]
loops = [degree_from_topology(6, E, V, 3)[2] for E, V in ((2, 2), (2, 4), (3, 3), (4, 2))]
print(f"Ex 4.2: phi^3, d = 6, (E, V) = (2, 2), (2, 4), (3, 3), (4, 2): D = " + ", ".join(f"{x:g}" for x in d6)
      + "; loops = " + ", ".join(str(x) for x in loops))
CHECK(d6 == [2, 2, 0, -2] and d6 == [degree_from_topology(6, E, V, 3)[0] for E, V in ((2, 2), (2, 4), (3, 3), (4, 2))],
      "Ex 4.2 D = 6 - 2E")
CHECK(loops == [1, 2, 1, 0], "Ex 4.2 (E, V) = (4, 2) is a tree")

# Ex 4.3: Yukawa, fermion loop with four scalar legs
V, Ipsi, Iphi = 4, 4, 0
L = Ipsi + Iphi - V + 1
print(f"Ex 4.3: Yukawa box: L = {L}, D = 4L - I_psi - 2 I_phi = {4 * L - Ipsi - 2 * Iphi}; 4 - E_phi = {4 - 4}")
CHECK(4 * L - Ipsi - 2 * Iphi == 0, "Ex 4.3 Yukawa box D = 0")

# Ex 4.5: chain of two bubbles at zero momentum = product of two bubbles
ib = float(qfd.bubble_cutoff(1000.0, 1.0))
print(f"Ex 4.5: I_Lambda(1000)^2 = {ib * ib:.8f}; ((ln 10^6 - 1)/(16 pi^2))^2 = {((math.log(1e6) - 1) / PI2_16) ** 2:.8f}")
CHECK_CLOSE(ib * ib, ((math.log(1e6) - 1) / PI2_16) ** 2, 1e-8, "Ex 4.5")

# Ex 4.6: phi^6 in d = 3
D6 = {E: [qfd.superficial_degree(3, E, V, field_power=6) for V in (1, 2, 3)] for E in (2, 4, 6, 8)}
print(f"Ex 4.6: phi^6, d = 3, D(V = 1, 2, 3): " + "; ".join(f"E = {E}: " + ", ".join(f"{x:g}" for x in D6[E]) for E in D6))
CHECK(all(D6[E] == [3 - E / 2] * 3 for E in D6), "Ex 4.6 D = 3 - E/2")

# Ex 4.7: G_F E^2 at the W mass
print(f"Ex 4.7: G_F (80.4 GeV)^2 = {qfd.G_FERMI_GEV2 * 80.4**2:.4f}")
CHECK_CLOSE(qfd.G_FERMI_GEV2 * 80.4**2, 0.0754, 1e-3, "Ex 4.7")

# Ex 4.8: dimension of the Pauli coupling
print(f"Ex 4.8: [c] = 4 - 2*(3/2) - 2 = {4 - 2 * 1.5 - 2:g}")
CHECK(4 - 2 * 1.5 - 2 == -1, "Ex 4.8")

# Ex 4.9: tadpole symmetry factor
cnt = 0
for m in perfect_matchings(list(range(6))):
    pairs = [tuple(sorted(pq)) for pq in m]
    ext_to_vertex = sum(1 for p, q in pairs if p < 2 <= q)
    if ext_to_vertex == 2:
        cnt += 1
print(f"Ex 4.9: tadpole: {cnt} of 15 contractions, weight {cnt}/24 = {cnt / 24:g}")
CHECK(cnt == 12 and cnt / 24 == 0.5, "Ex 4.9 tadpole factor 1/2")

# Ex 4.10: smooth (Gaussian) cutoff
for lam in (100.0, 1000.0):
    sm = integrate.quad(lambda u: u * math.exp(-u / lam**2) / (u + 1) ** 2, 0, np.inf, epsabs=0, epsrel=1e-12, limit=400)[0]
    print(f"Ex 4.10: Lambda = {lam:g}: 16 pi^2 I = {sm:.7f}; ln(Lambda^2) - gamma_E - 1 = {math.log(lam**2) - GAMMA_E - 1:.7f}")
CHECK_CLOSE(sm, math.log(1e6) - GAMMA_E - 1, 1e-4, "Ex 4.10")

# Ex 4.11: cutoff tadpole at Lambda = 10
t10 = qfd.loop_integral_radial(4, 1, 1.0, cutoff=10.0)
print(f"Ex 4.11: tadpole at Lambda = 10: {t10:.8f} = (100 - ln 101)/(16 pi^2) = {(100 - math.log(101)) / PI2_16:.8f}")
CHECK_CLOSE(t10, (100 - math.log(101)) / PI2_16, 1e-12, "Ex 4.11")

# Ex 4.13: dim-reg tadpole expansion
eps = 1e-4
exact = float(qfd.loop_integral_dimreg(4 - 2 * eps, 1, 1.0))
series = -(1 / eps - GAMMA_E + math.log(4 * math.pi) + 1) / PI2_16
print(f"Ex 4.13: eps = 1e-4, m = mu = 1: I(d, 1) = {exact:.6f}; -(1/eps - gamma_E + ln 4pi + 1)/(16 pi^2) = {series:.6f}")
CHECK_CLOSE(exact, series, 1e-5, "Ex 4.13")

# Ex 4.15: mu that matches the cutoff
lam = 1000.0
mu_match = lam / math.sqrt(math.e)
print(f"Ex 4.15: Lambda = 1000: MS-bar at mu = Lambda/sqrt(e) = {mu_match:.3f}: {qfd.bubble_msbar(0.0, 1.0, mu_match**2):.8f};"
      f" cutoff {float(qfd.bubble_cutoff(lam, 1.0)):.8f}")
CHECK_CLOSE(qfd.bubble_msbar(0.0, 1.0, mu_match**2), float(qfd.bubble_cutoff(lam, 1.0)), 3e-8, "Ex 4.15")

# Ex 4.17: two masses at Lambda = 10
d10 = float(qfd.bubble_cutoff(10.0, 1.0) - qfd.bubble_cutoff(10.0, 2.0))
print(f"Ex 4.17: Lambda = 10: cutoff difference {d10:.8f}, ln 4/(16 pi^2) = {math.log(4) / PI2_16:.8f}")
CHECK_CLOSE(d10, (math.log(101) - 100 / 101 - math.log(26) + 25 / 26) / PI2_16, 1e-13, "Ex 4.17")

# Ex 4.19: 1/(A^2 B) at A = 3, B = 1
sq = integrate.quad(lambda x: 2 * x / (3 * x + (1 - x)) ** 3, 0, 1, epsabs=0, epsrel=1e-13)[0]
print(f"Ex 4.19: A = 3, B = 1: int 2x/[xA + (1-x)B]^3 = {sq:.10f}; 1/9 = {1 / 9:.10f}")
CHECK_CLOSE(sq, 1 / 9, 1e-12, "Ex 4.19")

# Ex 4.20: large-p limit of the d = 3 bubble
p = 1000.0
print(f"Ex 4.20: p = 1000: B_3 = {bubble3_feynman(p):.6e}; 1/(8p) = {1 / (8 * p):.6e}")
CHECK_CLOSE(bubble3_feynman(p) * 8 * p, 1.0, 2e-3, "Ex 4.20")

# Ex 4.22: B at p^2 = 4 m^2, mu = m
b4 = PI2_16 * qfd.bubble_msbar(4.0, 1.0, 1.0)
print(f"Ex 4.22: 16 pi^2 B(p^2 = 4 m^2, mu = m) = {b4:.8f}")
CHECK_CLOSE(b4, 2 - math.sqrt(2) * math.log((math.sqrt(2) + 1) / (math.sqrt(2) - 1)), 1e-12, "Ex 4.22")
CHECK_CLOSE(b4, -0.49290096, 1e-8, "Ex 4.22 value")

# Ex 4.23: int_0^1 ln(x(1-x)) dx = -2
li = integrate.quad(lambda x: math.log(x * (1 - x)), 0, 1, epsabs=0, epsrel=1e-12)[0]
print(f"Ex 4.23: int_0^1 ln(x(1-x)) dx = {li:.10f}")
CHECK_CLOSE(li, -2.0, 1e-11, "Ex 4.23")

# Ex 4.24: p^2 at which 16 pi^2 B = -1 (mu = m)
root = optimize.brentq(lambda p2: PI2_16 * qfd.bubble_msbar(p2, 1.0, 1.0) + 1, 1.0, 100.0, xtol=1e-12)
print(f"Ex 4.24: 16 pi^2 B = -1 at p^2/m^2 = {root:.6f}")
CHECK_CLOSE(closed_bubble(root), -1.0, 1e-9, "Ex 4.24 closed form at the root")

# Ex 4.25: <n_1^4> = 3/(d(d+2))
for d in (3, 4):
    print(f"Ex 4.25: d = {d}: <n_1^4> = {angular_moment(d, 4):.10f}; 3/(d(d+2)) = {3 / (d * (d + 2)):.10f}")
    CHECK_CLOSE(angular_moment(d, 4), 3 / (d * (d + 2)), 1e-12, "Ex 4.25")

# Ex 4.26: sign change at d = 1.2
print(f"Ex 4.26: d = 1.2: k = sqrt(d/(2-d)) = {math.sqrt(1.2 / 0.8):.4f}")
CHECK_CLOSE(math.sqrt(1.2 / 0.8), 1.2247449, 1e-7, "Ex 4.26")

# Ex 4.27: subleading term of P_Lambda
pc = qfd.vacuum_polarization_zero(4, 1.0, cutoff=100.0) + 100.0**2 / (32 * math.pi**2)
print(f"Ex 4.27: P + Lambda^2/(32 pi^2) at Lambda = 100: {pc:.8f}; m^2/(32 pi^2) = {1 / (32 * math.pi**2):.8f}")
CHECK_CLOSE(pc, (1 - 1 / 10001) / (32 * math.pi**2), 1e-9, "Ex 4.27")

# Ex 4.28: Pauli-Villars with two regulator fields
M1, M2 = 10.0, 20.0
c2 = (M1**2 - 1) / (M2**2 - M1**2)      # solves c1 + c2 = -1 and c1 M1^2 + c2 M2^2 = -m^2 = -1
c1 = -1 - c2
CHECK_CLOSE(c1 + c2, -1, 1e-14, "PV condition sum c = 0")
CHECK_CLOSE(c1 * M1**2 + c2 * M2**2, -1, 1e-12, "PV condition sum c M^2 = 0")
for lam in (1e3, 1e4):
    one = qfd.vacuum_polarization_zero(4, 1.0, cutoff=lam) - qfd.vacuum_polarization_zero(4, M1, cutoff=lam)
    two = sum(ci * -lam**4 / (32 * math.pi**2 * (lam**2 + Mi**2)) for ci, Mi in ((1, 1.0), (c1, M1), (c2, M2)))
    print(f"Ex 4.28: Lambda = {lam:.0e}: one regulator {one:.6f} ((m^2 - M^2)/(32 pi^2) = {(1 - M1**2) / (32 * math.pi**2):.6f});"
          f" two regulators (c1 = {c1:.4f}, c2 = {c2:.4f}) {two:.2e}")
CHECK_CLOSE(one, (1 - M1**2) / (32 * math.pi**2), 1e-6, "Ex 4.28 one regulator")
CHECK(abs(two) < 1e-5, "Ex 4.28 two regulators cancel")

# Ex 4.29: residue of the UV and IR poles of a scaleless integral
print(f"Ex 4.29: S_4/(2 pi)^4 = {2 * math.pi**2 / (2 * math.pi) ** 4:.8f} = 1/(8 pi^2) = {1 / (8 * math.pi**2):.8f}")
CHECK_CLOSE(2 * math.pi**2 / (2 * math.pi) ** 4, 1 / (8 * math.pi**2), 1e-15, "Ex 4.29")

sys.exit(book_finish(4))
