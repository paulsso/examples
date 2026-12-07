"""ch06.py - worked examples of Chapter 6, "Scattering: The S-Matrix, LSZ and
Cross Sections".

Every number quoted in book/06-scattering.md is printed here and checked
against an independent value: a closed form, a hand computation, a second
numerical method (an ODE solution against the exact rotation, bisection
against the Kallen function, Monte Carlo against the invariant phase space,
an integral over t against an integral over angle), or a known constant.
Natural units hbar = c = 1, metric (+, -, -, -), energies in GeV.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qft

from fractions import Fraction
from scipy import integrate, optimize

NB = qft.GEV2_TO_MB * 1e6            # 1 GeV^-2 in nb
HBAR_GEV_S = qft.HBAR / (1e9 * qft.EV)  # hbar in GeV s
C_FM_PER_S = qft.C_LIGHT * 1e15        # c in fm/s


# ---------------------------------------------------------------------------
# Helpers the module does not have
# ---------------------------------------------------------------------------
def pulse_s_matrix(g, tau, detuning, t_span=8.0):
    """S = U_I(+inf, -inf) of a two-level system with H0 = (detuning/2) sigma_z and
    V(t) = g exp(-t^2/tau^2) sigma_x, in the interaction picture:
    H_I(t) = g f(t) [[0, e^{i d t}], [e^{-i d t}, 0]]. Integrated from -t_span*tau to
    +t_span*tau (the pulse is e^-64 there) with an adaptive Runge-Kutta method."""
    def rhs(t, y):
        u = y.reshape(2, 2)
        f = g * math.exp(-(t / tau) ** 2)
        h = np.array([[0, f * np.exp(1j * detuning * t)], [f * np.exp(-1j * detuning * t), 0]])
        return (-1j * h @ u).ravel()
    sol = integrate.solve_ivp(rhs, (-t_span * tau, t_span * tau), np.eye(2, dtype=complex).ravel(),
                              method="DOP853", rtol=1e-11, atol=1e-13)
    return sol.y[:, -1].reshape(2, 2)


def four_momenta(sqrt_s, ma, mb, mc, md, theta):
    """CM four-momenta of a + b -> c + d (masses may all differ); p1 along +z,
    p3 at angle theta in the x-z plane."""
    pa = float(qft.cm_momentum(sqrt_s, ma, mb))
    pc = float(qft.cm_momentum(sqrt_s, mc, md))
    p1 = np.array([math.hypot(ma, pa), 0, 0, pa])
    p2 = np.array([math.hypot(mb, pa), 0, 0, -pa])
    p3 = np.array([math.hypot(mc, pc), pc * math.sin(theta), 0, pc * math.cos(theta)])
    p4 = np.array([math.hypot(md, pc), -pc * math.sin(theta), 0, -pc * math.cos(theta)])
    return p1, p2, p3, p4


def clean(x):
    """Round to 9 decimals and turn -0.0 into 0.0, for printing."""
    return round(float(x), 9) + 0.0


def flux_frame(pa, pb):
    """4 E_A E_B |v_A - v_B| with the vector velocity difference, in the frame given."""
    va, vb = pa[1:] / pa[0], pb[1:] / pb[0]
    return 4 * pa[0] * pb[0] * np.linalg.norm(va - vb)


def flux_invariant(pa, pb):
    """4 sqrt((p_A.p_B)^2 - m_A^2 m_B^2)."""
    d = qft.minkowski_dot(pa, pb)
    return 4 * math.sqrt(d * d - qft.minkowski_dot(pa, pa) * qft.minkowski_dot(pb, pb))


print("Chapter 6: the S-matrix, LSZ and cross sections (hbar = c = 1, GeV)")

# ===========================================================================
# 6.1 Asymptotic states and the S-matrix
# ===========================================================================
example("6.1", "The time and length scales of a collision")
m_pi = 139.57039                              # charged pion, MeV
rng_fm = float(qft.compton_wavelength_fm(m_pi))
t_cross = 2 * rng_fm / C_FM_PER_S
t_det = 1.0e15 / C_FM_PER_S                   # 1 m at the speed of light
print(f"range of the pion-exchange force hbar/(m_pi c) = {rng_fm:.4f} fm")
print(f"time to cross 2 ranges at v = c: {t_cross:.3e} s")
print(f"time to reach a detector 1 m away: {t_det:.3e} s   ratio {t_det / t_cross:.2e}")
CHECK_CLOSE(rng_fm, 197.3269804 / m_pi, 1e-9, "hbar c / m_pi c^2")
CHECK_CLOSE(rng_fm, 1.4138, 1e-4, "range 1.4138 fm")
CHECK_CLOSE(t_cross, 2 * 1.4138e-15 / 2.99792458e8, 1e-27, "crossing time")
CHECK_CLOSE(t_det, 1 / 2.99792458e8, 1e-15, "flight time 1 m")
CHECK(3e14 < t_det / t_cross < 4e14, "the collision lasts ~1e-14 of the flight")

example("6.2", "The invariant measure d3p/(2E)")
m, eta = 1.0, 0.8
lam = qft.boost_matrix(eta, (0, 0, 1))
print(f"boost along z, rapidity {eta}, m = {m}:  dp'_z/dp_z (finite difference) against E'/E")
print("     p_z       dp'_z/dp_z      E'/E")
for pz in (-2.0, 0.0, 0.5, 3.0):
    def pzprime(z, px=0.3):
        p = np.array([math.sqrt(m * m + px * px + z * z), px, 0.0, z])
        return (lam @ p)[3]
    h = 1e-6
    jac = (pzprime(pz + h) - pzprime(pz - h)) / (2 * h)
    p = np.array([math.sqrt(m * m + 0.09 + pz * pz), 0.3, 0.0, pz])
    ratio = (lam @ p)[0] / p[0]
    print(f"  {pz:6.2f}    {jac:.8f}    {ratio:.8f}")
    CHECK_CLOSE(jac, ratio, 1e-8, "Jacobian of the boost = E'/E")

example("6.3", "The S-matrix of a pulsed two-level system")
g, tau = 0.5, 1.0
S = pulse_s_matrix(g, tau, 0.0)
theta_p = g * tau * math.sqrt(math.pi)
exact = np.array([[math.cos(theta_p), -1j * math.sin(theta_p)], [-1j * math.sin(theta_p), math.cos(theta_p)]])
print(f"g = {g}, tau = {tau}, no detuning: pulse area theta = g tau sqrt(pi) = {theta_p:.6f}")
Sc = [[complex(clean(z.real), clean(z.imag)) for z in row] for row in S]
print(f"  S (numerical) = [[{Sc[0][0].real:.6f}{Sc[0][0].imag:+.6f}i, {Sc[0][1].real:.6f}{Sc[0][1].imag:+.6f}i],")
print(f"                   [{Sc[1][0].real:.6f}{Sc[1][0].imag:+.6f}i, {Sc[1][1].real:.6f}{Sc[1][1].imag:+.6f}i]]")
print(f"  exact cos(theta) = {math.cos(theta_p):.6f}, sin(theta) = {math.sin(theta_p):.6f}")
print(f"  transition probability |S_21|^2 = {abs(S[1,0])**2:.6f}; first-order |T_21|^2 ~ theta^2 = {theta_p**2:.6f}")
print(f"  max |S^dagger S - 1| {'< 1e-9' if np.max(np.abs(S.conj().T @ S - np.eye(2))) < 1e-9 else '>= 1e-9'};"
      f" max |S - exp(-i theta sigma_x)| {'< 1e-9' if np.max(np.abs(S - exact)) < 1e-9 else '>= 1e-9'}")
CHECK(np.max(np.abs(S - exact)) < 1e-9, "S = exp(-i theta sigma_x)")
CHECK(np.max(np.abs(S.conj().T @ S - np.eye(2))) < 1e-9, "S is unitary")
CHECK_CLOSE(abs(S[1, 0]) ** 2, math.sin(theta_p) ** 2, 1e-9, "|S_21|^2 = sin^2 theta")
CHECK_CLOSE(theta_p, 0.886227, 1e-6, "theta")

example("6.4", "Energy conservation from a long pulse")
g_small = 1e-3
print(f"first-order amplitude S_21 = -i g tau sqrt(pi) exp(-d^2 tau^2/4), g = {g_small}:")
print("   tau    detuning d    S_21/(-i g) numerical    first order")
for tau_, d in ((1.0, 0.0), (1.0, 2.0), (4.0, 0.5), (4.0, 1.0)):
    S4 = pulse_s_matrix(g_small, tau_, d)
    amp = S4[1, 0] / (-1j * g_small)
    first = tau_ * math.sqrt(math.pi) * math.exp(-d * d * tau_ * tau_ / 4)
    print(f"   {tau_:3.0f}      {d:4.1f}         {abs(amp):.6f}               {first:.6f}")
    CHECK_CLOSE(abs(amp), first, 2e-4 * max(first, 1e-3) + 1e-6, "first-order Dyson term")
print("  as tau grows the line narrows and its area stays 2 pi:")
print("   tau    peak tau sqrt(pi)   FWHM 4 sqrt(ln 2)/tau   area")
for tau_ in (1.0, 4.0, 16.0):
    line = lambda d: tau_ * math.sqrt(math.pi) * math.exp(-d * d * tau_ * tau_ / 4)
    area = integrate.quad(line, -np.inf, np.inf, epsabs=1e-13)[0]
    half = optimize.brentq(lambda d: line(d) - 0.5 * line(0.0), 0.0, 10.0 / tau_)
    print(f"   {tau_:4.0f}      {line(0.0):8.4f}            {2 * half:.4f}          {area:.6f}")
    CHECK_CLOSE(area, 2 * math.pi, 1e-9, "area of the line = 2 pi")
    CHECK_CLOSE(2 * half, 4 * math.sqrt(math.log(2)) / tau_, 1e-9, "FWHM")

example("6.5", "The mass dimension of M")
# |p> has dimension -1 (from <p|q> = 2E (2pi)^3 delta^3), delta^4 has -4.
print("  n legs   [<out|in>]   [delta^4]   [M] = 4 - n   tree-level example")
examples_dim = {3: ("phi^3: M = -g, [g] = 1", 1), 4: ("phi^4: M = -lambda, [lambda] = 0", 0),
                6: ("phi^4, 2 -> 4: M ~ lambda^2/(p^2 - m^2)", -2)}
for n in (3, 4, 5, 6):
    dim_m = -n - (-4)
    label, want = examples_dim.get(n, ("(none in phi^3 or phi^4 at tree level)", dim_m))
    print(f"    {n}        {-n:3d}          -4          {dim_m:3d}         {label}")
    CHECK(dim_m == want, "[M] matches the explicit amplitude for n = %d", n)
print("  dimension of sigma for 2 -> n_f and of Gamma for 1 -> n_f:")
for nf in (2, 3, 4):
    dim_sig = 2 * (4 - 2 - nf) + (2 * nf - 4) - 2      # |M|^2 dPi / flux
    dim_gam = 2 * (4 - 1 - nf) + (2 * nf - 4) - 1      # |M|^2 dPi / (2M)
    print(f"    n_f = {nf}: [sigma] = {dim_sig}, [Gamma] = {dim_gam}")
    CHECK(dim_sig == -2 and dim_gam == 1, "sigma is an area and Gamma an energy for n_f = %d", nf)

example("6.6", "Unitarity: T dagger T = -i(T - T dagger)")
T = (S - np.eye(2)) / 1j
lhs = T.conj().T @ T
rhs = -1j * (T - T.conj().T)
print(f"pulse of Example 6.3: T = (S - 1)/i")
print(f"  T_11 = {clean(T[0,0].real):+.6f}{clean(T[0,0].imag):+.6f}i,  T_21 = {clean(T[1,0].real):+.6f}{clean(T[1,0].imag):+.6f}i")
print(f"  2 Im T_11 = {2 * T[0,0].imag:.6f};  |T_11|^2 + |T_21|^2 = {abs(T[0,0])**2 + abs(T[1,0])**2:.6f}")
print(f"  max |T^dagger T + i(T - T^dagger)| {'< 1e-9' if np.max(np.abs(lhs - rhs)) < 1e-9 else '>= 1e-9'}")
CHECK(np.max(np.abs(lhs - rhs)) < 1e-9, "T^dagger T = -i(T - T^dagger)")
CHECK_CLOSE(2 * T[0, 0].imag, 2 * (1 - math.cos(theta_p)), 1e-9, "2 Im T_11 = 2(1 - cos theta)")
CHECK_CLOSE(2 * T[0, 0].imag, abs(T[0, 0]) ** 2 + abs(T[1, 0]) ** 2, 1e-9, "optical theorem in miniature")

example("6.7", "The optical theorem at order lambda^2")
lam4, mm = 1.0, 1.0
print(f"phi^4, lambda = {lam4}, m = {mm} GeV: forward elastic amplitude at one loop")
print("  sqrt(s)    Im M (bubble, Feynman-parameter integral)   2 sqrt(s) |p| sigma_tot    beta/(32 pi)")
for rs in (2.5, 4.0, 10.0):
    s_ = rs * rs
    epsl = 1e-10

    def im_integrand(x):     # Im of -log(m^2 - x(1-x)s - i eps)
        return -np.angle(complex(mm * mm - x * (1 - x) * s_, -epsl))
    beta = math.sqrt(1 - 4 * mm * mm / s_)
    xm, xp = (1 - beta) / 2, (1 + beta) / 2
    im_int = sum(integrate.quad(im_integrand, a, b, epsabs=1e-13, limit=200)[0]
                 for a, b in ((0, xm), (xm, xp), (xp, 1)))
    im_v = -im_int / (32 * math.pi ** 2)      # V(s) = -(1/32 pi^2) int dx [... - log(...)]
    im_m = -lam4 ** 2 * im_v                  # M = -lambda + ... - lambda^2 V(s)
    p_cm = float(qft.cm_momentum(rs, mm, mm))
    sig = qft.cross_section_2to2(lambda c: lam4 ** 2, rs, mm, mm, identical_final=True)
    rhs_ = 2 * rs * p_cm * sig
    print(f"  {rs:5.1f}        {im_m:.8f}                              {rhs_:.8f}            {beta / (32 * math.pi):.8f}")
    CHECK_CLOSE(im_m, rhs_, 1e-8, "Im M_forward = 2 E_cm |p| sigma_tot")
    CHECK_CLOSE(rhs_, lam4 ** 2 * beta / (32 * math.pi), 1e-12, "= lambda^2 beta/(32 pi)")

# ===========================================================================
# 6.2 The LSZ reduction formula
# ===========================================================================
example("6.8", "The free propagator has a pole of residue i")
omega, epsf = 1.0, 0.05
print(f"one mode, omega = {omega}: G(k0) = int dt e^(i k0 t) G(t), G(t) = qft.mode_propagator(t, omega, eps)")
print(f"  eps = {epsf}: numerical Fourier transform against i/(k0^2 - omega^2 + i eps)")
print("   k0       G(k0) numerical            closed form")
gfun = lambda t: qft.mode_propagator(t, omega, epsf)
for k0 in (0.5, 0.9, 1.0, 1.1):
    # G(t) is even: G(k0) = 2 int_0^inf cos(k0 t) G(t) dt; e^{-Im(w) t} has fallen to e^-30 by t = 1200
    re = integrate.quad(lambda t: (np.cos(k0 * t) * gfun(t)).real, 0, 1200, limit=4000, epsabs=1e-12)[0]
    im = integrate.quad(lambda t: (np.cos(k0 * t) * gfun(t)).imag, 0, 1200, limit=4000, epsabs=1e-12)[0]
    gk = 2 * (re + 1j * im)
    closed = 1j / (k0 ** 2 - omega ** 2 + 1j * epsf)
    print(f"   {k0:4.2f}   {gk.real:+.6f}{gk.imag:+.6f}i      {closed.real:+.6f}{closed.imag:+.6f}i")
    CHECK(abs(gk - closed) < 1e-7 * max(1.0, abs(closed)), "Fourier transform of the mode propagator")
print("  (k0^2 - omega^2) G(k0) as eps -> 0:")
print("   k0       eps = 1e-2           eps = 1e-4           eps = 1e-6")
for k0 in (0.9, 0.99):
    row = []
    for e_ in (1e-2, 1e-4, 1e-6):
        x = k0 ** 2 - omega ** 2
        row.append(x * 1j / (x + 1j * e_))
    print("   " + f"{k0:4.2f}" + "".join(f"   {z.real:+.6f}{z.imag:+.6f}i" for z in row))
    CHECK(abs(row[-1] - 1j) < 1e-4, "residue -> i")

example("6.9", "A pole on top of a continuum")
mp, Zp, cc = 1.0, 0.9, 1.35
rho_c = lambda mu2: cc * mp ** 2 * math.sqrt(1 - 9 * mp ** 2 / mu2) / mu2 ** 2
weight_c = integrate.quad(rho_c, 9 * mp ** 2, np.inf, epsabs=1e-14)[0]
print(f"spectral density: Z delta(mu^2 - m^2) + continuum from (3m)^2, m = {mp}, Z = {Zp}")
print(f"  continuum weight int rho_c = {weight_c:.6f} (closed form 2c/27 = {2 * cc / 27:.6f});  Z + weight = {Zp + weight_c:.6f}")
CHECK_CLOSE(weight_c, 2 * cc / 27, 1e-10, "continuum weight 2c/27")
CHECK_CLOSE(Zp + weight_c, 1.0, 1e-10, "sum rule Z + int rho_c = 1")


def g_spec(p2):
    cont = integrate.quad(lambda mu2: rho_c(mu2) / (p2 - mu2), 9 * mp ** 2, np.inf, epsabs=1e-14)[0]
    return Zp / (p2 - mp ** 2) + cont, cont


print("   p^2 - m^2     (p^2 - m^2) G(p^2)     continuum part of G")
for dp in (1.0, 0.1, 0.01, 1e-4, -1e-4, -0.01):
    gv, cont = g_spec(mp ** 2 + dp)
    print(f"   {dp:+.0e}       {dp * gv:.6f}              {cont:.6f}")
CHECK_CLOSE(1e-4 * g_spec(mp ** 2 + 1e-4)[0], Zp, 1e-5, "(p^2 - m^2) G -> Z")
cont0 = integrate.quad(lambda mu2: rho_c(mu2) / (mp ** 2 - mu2), 9 * mp ** 2, np.inf, epsabs=1e-14)[0]
CHECK(abs(cont0) < 0.02 and cont0 < 0, "continuum is finite and smooth at p^2 = m^2")

example("6.10", "Only the infinite tail makes a pole")
a_tr, tau_tr = 0.7, 2.0
print(f"F(p0) = int_0^inf dt e^(i(p0 - E)t - eps t) h(t), h(t) = 1 + {a_tr} e^(-t/{tau_tr}) (a transient)")
print("   Delta = p0 - E     (Delta + i eps) F numerical      tail alone    transient alone")
eps_t = 1e-5
for delta in (1e-1, 1e-2, 1e-3):
    re = integrate.quad(lambda t: math.exp(-eps_t * t) * (1 + a_tr * math.exp(-t / tau_tr)), 0, np.inf,
                        weight="cos", wvar=delta)[0]
    im = integrate.quad(lambda t: math.exp(-eps_t * t) * (1 + a_tr * math.exp(-t / tau_tr)), 0, np.inf,
                        weight="sin", wvar=delta)[0]
    F = re + 1j * im
    z = delta + 1j * eps_t
    tail = 1j / z
    trans = a_tr * 1j / (z + 1j / tau_tr)
    prod = z * F
    print(f"   {delta:.0e}            {prod.real:+.6f}{prod.imag:+.6f}i         {(z * tail).imag:+.6f}i     {abs(z * trans):.6f}")
    CHECK(abs(F - (tail + trans)) < 1e-6 * abs(F), "F = i/(Delta + i eps) + a i/(Delta + i eps + i/tau)")
CHECK(abs(prod - 1j) < 2e-3, "(Delta + i eps) F -> i h(infinity)")

example("6.11", "LSZ at tree level: iM = -i lambda")
diags = qft.phi4_wick_diagrams(1, 4)
total = sum(d["count"] for d in diags)
conn = [d for d in diags if d["connected"]]
print(f"<phi(x1)..phi(x4) (phi^4)> at one vertex: {total} contractions -> {len(diags)} diagrams")
print(f"  fully connected: {len(conn)} diagram, {conn[0]['count']} contractions, weight 1/S = {conn[0]['weight']}")
print(f"  amplitude: (-i lambda/4!) x {conn[0]['count']} = -i lambda x {Fraction(conn[0]['count'], 24)}")
CHECK(total == 105, "7!! = 105 contractions")
CHECK(len(conn) == 1 and conn[0]["count"] == math.factorial(4), "4! ways to attach four legs")
CHECK(conn[0]["weight"] == 1, "the 1/4! cancels: 1/S = 1")
disc = [d for d in diags if not d["connected"]]
CHECK(sum(1 for d in disc if d["vacuum_free"]) == 6, "six disconnected diagrams: a free line and a tadpole-corrected line")
CHECK(sum(1 for d in disc if not d["vacuum_free"]) == 3, "three disconnected diagrams: two free lines and a vacuum bubble")

example("6.12", "Which order-lambda^2 diagrams contribute to M")
diags2 = qft.phi4_wick_diagrams(2, 4)
conn2 = [d for d in diags2 if d["connected"]]


def externals_per_vertex(d):
    nv = [0, 0]
    for a, b in d["edges"]:
        for x, y in ((a, b), (b, a)):
            if x.startswith("e") and y.startswith("v"):
                nv[int(y[1])] += 1
    return sorted(nv)


bubbles = [d for d in conn2 if externals_per_vertex(d) == [2, 2]]
legs = [d for d in conn2 if externals_per_vertex(d) == [1, 3]]
total2 = sum(d["count"] for d in diags2)
print(f"<phi(x1)..phi(x4) (phi^4)^2>: {total2} contractions -> {len(diags2)} diagrams, {len(conn2)} connected")
for d in conn2:
    kind = "bubble (amputated)" if d in bubbles else "external-leg correction"
    print(f"  1/S = {str(d['weight']):4}  {kind:24} {' '.join(f'{a}-{b}' for a, b in d['edges'])}")
amp_count = sum(d["count"] for d in bubbles)
print(f"  amputated connected: {len(bubbles)} diagrams (s, t, u), {amp_count} contractions; leg corrections: {len(legs)}")
CHECK(total2 == 10395, "11!! = 10395 contractions")
CHECK(len(conn2) == 7 and len(bubbles) == 3 and len(legs) == 4, "3 bubbles + 4 leg corrections")
CHECK(all(d["weight"] == Fraction(1, 2) for d in conn2), "every connected diagram has S = 2")
CHECK(amp_count == 3 * 576, "1728 contractions in the s, t, u bubbles")
# hand count of the s-channel bubble: 2 vertex orders x (4*3)(4*3) leg choices x 2 ways to pair the loop lines
CHECK(bubbles[0]["count"] == 2 * (4 * 3) * (4 * 3) * 2, "576 = 2 x 12 x 12 x 2")

example("6.13", "Pole mass and residue from a self-energy")
m0, s0, s1 = 1.0, 0.1, -0.05
inv = lambda p2: p2 - m0 ** 2 - (s0 + s1 * p2)       # inverse propagator / i
pole = optimize.brentq(inv, 0.5, 2.0, xtol=1e-15)
hstep = 1e-6
Znum = 1 / ((inv(pole + hstep) - inv(pole - hstep)) / (2 * hstep))
print(f"Lagrangian mass m0 = {m0}, self-energy Sigma(p^2) = {s0} + ({s1}) p^2")
print(f"  pole (root of p^2 - m0^2 - Sigma) at p^2 = {pole:.6f}: pole mass m = {math.sqrt(pole):.6f}")
print(f"  residue Z = 1/(1 - Sigma'(m^2)) = {Znum:.6f}")
print(f"  closed forms: m^2 = (m0^2 + s0)/(1 - s1) = {(m0**2 + s0) / (1 - s1):.6f}, Z = 1/(1 - s1) = {1 / (1 - s1):.6f}")
CHECK_CLOSE(pole, (m0 ** 2 + s0) / (1 - s1), 1e-12, "pole mass squared")
CHECK_CLOSE(Znum, 1 / (1 - s1), 1e-8, "residue Z")
CHECK_CLOSE(math.sqrt(pole), 1.023533, 1e-6, "m = 1.023533")
# the full propagator is the geometric series of self-energy insertions
p2t = 0.7
series = sum((1 / (p2t - m0 ** 2)) * ((s0 + s1 * p2t) / (p2t - m0 ** 2)) ** k for k in range(200))
print(f"  at p^2 = {p2t}: geometric series of insertions {series:.6f}, resummed 1/(p^2 - m0^2 - Sigma) = {1 / inv(p2t):.6f}")
CHECK_CLOSE(series, 1 / inv(p2t), 1e-10, "Dyson resummation")

# ===========================================================================
# 6.3 Rates: phase space and cross sections
# ===========================================================================
example("6.14", "Squaring a delta function")
print("int d(omega) [sin(omega T/2)/(omega/2)]^2 = 2 pi T:  peak T^2, width ~ 2 pi/T")
print("     T      integral      2 pi T     peak")


def sinc2_area(T):
    # x = omega T/2: area = 2T int sin^2 x/x^2 dx; integrate to X = 2000 pi and add the tail 1/X
    X = 2000 * math.pi
    f = lambda x: (math.sin(x) / x) ** 2 if x != 0 else 1.0
    core = sum(integrate.quad(f, k * math.pi, (k + 1) * math.pi, epsabs=1e-15)[0] for k in range(2000))
    return 2 * T * 2 * (core + 1 / (2 * X))


for T_ in (1.0, 10.0, 100.0):
    a_ = sinc2_area(T_)
    print(f"   {T_:5.0f}   {a_:10.6f}  {2 * math.pi * T_:10.6f}   {T_ ** 2:8.0f}")
    CHECK_CLOSE(a_, 2 * math.pi * T_, 1e-6, "sinc^2 area = 2 pi T")

example("6.15", "The flux factor in four frames")
ma_, mb_, rs_ = 1.0, 2.0, 10.0
pA, pB, _, _ = four_momenta(rs_, ma_, mb_, ma_, mb_, 0.0)
pi_cm = float(qft.cm_momentum(rs_, ma_, mb_))
lab = qft.boost_matrix(-math.atanh(pB[3] / pB[0]), (0, 0, 1))      # B at rest
frames = [("CM", np.eye(4)), ("B at rest (lab)", lab),
          ("boost along beam, rapidity 0.7", qft.boost_matrix(0.7, (0, 0, 1))),
          ("boost along x, rapidity 0.7", qft.boost_matrix(0.7, (1, 0, 0)))]
print(f"m_A = {ma_}, m_B = {mb_}, sqrt(s) = {rs_}: invariant 4 sqrt((pA.pB)^2 - mA^2 mB^2) = 4|p_i| sqrt(s) = {4 * pi_cm * rs_:.6f}")
print("  frame                              4 E_A E_B |v_A - v_B|    invariant form")
for name, L in frames:
    a, b = L @ pA, L @ pB
    ff, fi = flux_frame(a, b), flux_invariant(a, b)
    print(f"  {name:34} {ff:12.6f}          {fi:.6f}")
    CHECK_CLOSE(fi, 4 * pi_cm * rs_, 1e-12, "invariant flux")
    if "along x" in name:
        CHECK(abs(ff - fi) > 1.0, "transverse boost changes 4 E_A E_B |v_A - v_B|")
    else:
        CHECK_CLOSE(ff, fi, 1e-12, "collinear frames agree")
CHECK_CLOSE(4 * pi_cm * rs_, 4 * math.sqrt(((rs_ ** 2 - ma_ ** 2 - mb_ ** 2) / 2) ** 2 - ma_ ** 2 * mb_ ** 2), 1e-12,
            "4|p|sqrt(s) from s")

example("6.16", "A two-body decay width")
mu_, Mbig = 0.1, 1.0
print(f"Phi -> chi1 chi2 through -mu Phi chi1 chi2, M = {Mbig} GeV, mu = {mu_} GeV, |M|^2 = mu^2:")
print("   m(chi)    |p*|        Gamma (GeV)      Gamma/Gamma(0)   beta = sqrt(1 - 4m^2/M^2)")
g0 = float(qft.two_body_decay_width(mu_ ** 2, Mbig, 0.0, 0.0))
for md_ in (0.0, 0.3, 0.45, 0.499):
    gw = float(qft.two_body_decay_width(mu_ ** 2, Mbig, md_, md_))
    ps = float(qft.cm_momentum(Mbig, md_, md_))
    beta = math.sqrt(1 - 4 * md_ ** 2 / Mbig ** 2)
    print(f"   {md_:5.3f}    {ps:.6f}    {gw:.6e}     {gw / g0:.6f}         {beta:.6f}")
    CHECK_CLOSE(gw, mu_ ** 2 * (Mbig / 2) * beta / (8 * math.pi * Mbig ** 2), 1e-16, "Gamma = mu^2 beta/(16 pi M)")
CHECK_CLOSE(g0, 1.989437e-4, 1e-10, "Gamma(0) = mu^2/(16 pi M)")
tau0 = HBAR_GEV_S / g0
ctau = qft.HBARC_GEV_FM / g0
print(f"  massless daughters: tau = hbar/Gamma = {tau0:.4e} s, c tau = {ctau:.1f} fm")
yr = 1.0
print(f"  moving with rapidity {yr}: gamma = {math.cosh(yr):.4f}, Gamma_lab = Gamma/gamma = {g0 / math.cosh(yr):.6e} GeV,"
      f" decay length gamma beta c tau = {math.sinh(yr) * ctau:.1f} fm")
CHECK_CLOSE(tau0, 6.582119569e-25 / 1.9894368e-4, 1e-24, "tau")
CHECK_CLOSE(ctau, 0.1973269804 / 1.9894368e-4, 1e-3, "c tau")
CHECK_CLOSE(math.sinh(yr) * ctau, 1165.6, 0.05, "decay length")

example("6.17", "Two-body phase space from the Kallen function")
sqrt_s, m1, m2 = 10.0, 1.0, 3.0
p_star = float(qft.cm_momentum(sqrt_s, m1, m2))
lo, hi = 0.0, sqrt_s
for _ in range(200):
    mid = 0.5 * (lo + hi)
    if math.hypot(m1, mid) + math.hypot(m2, mid) < sqrt_s:
        lo = mid
    else:
        hi = mid
exact_ps = float(qft.two_body_phase_space(sqrt_s, m1, m2))
kal = float(qft.kallen(sqrt_s ** 2, m1 ** 2, m2 ** 2))
print(f"sqrt(s) = {sqrt_s} GeV, m1 = {m1}, m2 = {m2}: lambda(s, m1^2, m2^2) = {kal:.1f} GeV^4")
print(f"  |p*| = sqrt(lambda)/(2 sqrt s) = {p_star:.6f} GeV;  bisection on E1 + E2 = sqrt(s): {lo:.6f} GeV"
      f" (agree to {'< 1e-12' if abs(p_star - lo) < 1e-12 else abs(p_star - lo)})")
print(f"  int dPi_2 = |p*|/(4 pi sqrt s) = {exact_ps:.6f}")
CHECK_CLOSE(kal, 100 ** 2 + 1 + 81 - 2 * 100 - 2 * 9 - 2 * 900, 1e-12, "Kallen function by hand: 8064")
CHECK_CLOSE(p_star, lo, 1e-12, "|p*| Kallen vs bisection")
CHECK_CLOSE(exact_ps, lo / (40 * math.pi), 1e-15, "int dPi_2")
CHECK_CLOSE(p_star, 4.489989, 1e-6, "|p*| = 4.489989")

example("6.18", "Six-dimensional phase space by Monte Carlo")
print(f"two_body_phase_space_mc, 2e6 points, energy box half-width 1% of sqrt(s), seed 5:")
for eta_ in (0.0, 1.0):
    mc, err = qft.two_body_phase_space_mc(sqrt_s, m1, m2, rapidity=eta_, n=2_000_000, eps=0.01, seed=5)
    print(f"  pair rapidity {eta_}: {mc:.5f} +- {err:.5f}  ({(mc - exact_ps) / err:+.1f} sigma, relative error {err / exact_ps:.1%})")
    CHECK(abs(mc - exact_ps) < 3 * err, "Monte Carlo within 3 sigma at rapidity %g", eta_)
    CHECK(err / exact_ps < 0.005, "statistical error below 0.5%%")
print(f"  invariant value |p*|/(4 pi sqrt s) = {exact_ps:.5f}")

example("6.19", "Thresholds and the massless limit")
print("equal masses m1 = m2 = 1 GeV: int dPi_2 = beta/(8 pi), beta = sqrt(1 - 4m^2/s)")
print("   sqrt(s)     int dPi_2      beta/(8 pi)   8 pi int dPi_2")
for rs in (2.01, 2.1, 3.0, 10.0, 100.0, 1000.0):
    ps = float(qft.two_body_phase_space(rs, 1.0, 1.0))
    beta = math.sqrt(1 - 4 / rs ** 2)
    print(f"   {rs:7.2f}    {ps:.7f}     {beta / (8 * math.pi):.7f}     {8 * math.pi * ps:.6f}")
    CHECK_CLOSE(ps, beta / (8 * math.pi), 1e-15, "int dPi_2 = beta/(8 pi)")
ps0 = float(qft.two_body_phase_space(5.0, 0.0, 0.0))
print(f"  massless pair at any sqrt(s): {ps0:.7f} = 1/(8 pi) = {1 / (8 * math.pi):.7f}")
CHECK_CLOSE(ps0, 1 / (8 * math.pi), 1e-15, "1/(8 pi)")

example("6.20", "The phi^4 differential cross section")
lam, rs = 1.0, 10.0
dsdo = float(qft.dsigma_domega_cm(lam ** 2, rs, 0.5, 0.5))
print(f"phi^4, lambda = {lam}, sqrt(s) = {rs} GeV, m = 0.5 GeV: |M|^2 = lambda^2 = {lam ** 2}")
print(f"  dsigma/dOmega = {dsdo:.5e} GeV^-2 per sr;  lambda^2/(64 pi^2 s) = {lam ** 2 / (64 * math.pi ** 2 * rs ** 2):.5e}")
print(f"  = {dsdo * NB:.4f} nb per sr, the same at every angle")
CHECK_CLOSE(dsdo, lam ** 2 / (64 * math.pi ** 2 * rs ** 2), 1e-15, "dsigma/dOmega")
CHECK_CLOSE(dsdo * NB, 6.1644, 1e-5, "6.1644 nb/sr")

example("6.21", "From GeV^-2 to barns")
hbarc = qft.HBARC_GEV_FM
print(f"hbar c = {qft.HBARC_MEV_FM:.6f} MeV fm;  (hbar c)^2 = {hbarc ** 2:.7f} GeV^2 fm^2")
print(f"1 fm^2 = 10 mb, so 1 GeV^-2 = {hbarc ** 2 * 10:.6f} mb = {NB:.1f} nb  (qft.GEV2_TO_MB = {qft.GEV2_TO_MB:.6f})")
sig_ex = lam ** 2 / (32 * math.pi * rs ** 2)
print(f"sigma = {sig_ex:.5e} GeV^-2 = {sig_ex * qft.GEV2_TO_MB * 1e3:.5f} ub = {sig_ex * NB:.2f} nb")
CHECK_CLOSE(hbarc ** 2 * 10, qft.GEV2_TO_MB, 1e-12, "1 GeV^-2 = (hbar c)^2 x 10 mb/fm^2")
CHECK_CLOSE(qft.GEV2_TO_MB, 0.389379, 2e-6, "0.3894 mb")
CHECK_CLOSE(sig_ex * NB, 38.73, 0.005, "38.73 nb")
mumu = float(qft.ee_mumu_sigma(10.0)) * NB
print(f"for scale: sigma(e+e- -> mu+mu-) at sqrt(s) = 10 GeV = 4 pi alpha^2/(3s) = {mumu:.3f} nb")
CHECK_CLOSE(mumu, 4 * math.pi * (1 / 137.035999) ** 2 / 300 * NB, 1e-6, "e+e- -> mu+mu- at 10 GeV")

example("6.22", "An inelastic reaction and the 1/v law")
print("a a -> b b with |M|^2 = 1, identical b (factor 1/2); sigma = |p_f|/(32 pi s |p_i|)")
print("  exothermic, m_a = 1, m_b = 0.5:")
print("     |p_i|        sigma (GeV^-2)    sigma v_rel     closed form")
for pin in (0.3, 0.1, 0.01, 0.001):
    rs = 2 * math.hypot(1.0, pin)
    sig = qft.cross_section_2to2(lambda c: 1.0, rs, 1.0, 0.5, identical_final=True)
    pf = float(qft.cm_momentum(rs, 0.5, 0.5))
    vrel = 2 * pin / math.hypot(1.0, pin)          # |v_a - v_b| in the CM frame
    closed = pf / (32 * math.pi * rs ** 2 * pin)
    print(f"   {pin:7.3f}     {sig:12.6e}      {sig * vrel:.6e}    {closed:.6e}")
    CHECK_CLOSE(sig, closed, 1e-9, "sigma = |p_f|/(32 pi s |p_i|)")
lim = math.sqrt(1 - 0.25) / (64 * math.pi * 1.0)      # sigma v -> |p_f|/(16 pi s) at s = 4, |p_f| = sqrt(0.75)
print(f"  sigma v_rel -> sqrt(3)/2 / (64 pi) = {lim:.6e} at threshold")
CHECK_CLOSE(sig * vrel, lim, 1e-6, "sigma v_rel constant at threshold")
print("  endothermic, m_a = 1, m_b = 1.5 (threshold sqrt(s) = 3):")
print("   sqrt(s)    sigma (GeV^-2)    beta_f = sqrt(1 - 9/s)")
for rs in (3.001, 3.01, 3.1, 4.0):
    sig = qft.cross_section_2to2(lambda c: 1.0, rs, 1.0, 1.5, identical_final=True)
    bf = math.sqrt(1 - 9 / rs ** 2)
    print(f"   {rs:6.3f}     {sig:.6e}      {bf:.6f}")
    CHECK_CLOSE(sig, float(qft.cm_momentum(rs, 1.5, 1.5)) / (32 * math.pi * rs ** 2 * float(qft.cm_momentum(rs, 1.0, 1.0))),
                1e-12, "endothermic closed form")

# ===========================================================================
# 6.4 Mandelstam variables and phi^4 at tree level
# ===========================================================================
example("6.23", "Mandelstam invariants in a boosted frame")
ma, mb, mc_, md = 0.5, 1.5, 1.0, 2.0
p1, p2, p3, p4 = four_momenta(7.0, ma, mb, mc_, md, 0.8)
by = qft.boost_matrix(0.6, (0, 1, 0))
print(f"0.5 + 1.5 -> 1.0 + 2.0 GeV at sqrt(s) = 7 GeV, theta = 0.8; event boosted along y, rapidity 0.6")
for name, L in (("CM frame", np.eye(4)), ("boosted", by)):
    q = [L @ p for p in (p1, p2, p3, p4)]
    s, t, u = qft.mandelstam_invariants(*q)
    print(f"  {name:9} E1 = {q[0][0]:.6f}: s = {s:.6f}, t = {t:.6f}, u = {u:.6f}, s + t + u = {s + t + u:.6f} GeV^2")
    CHECK_CLOSE(s, 49.0, 1e-12, "s = 49")
    CHECK_CLOSE(s + t + u, ma ** 2 + mb ** 2 + mc_ ** 2 + md ** 2, 1e-12, "s + t + u = 7.5")
    CHECK_CLOSE(t, -6.333463, 1e-6, "t")
    CHECK_CLOSE(u, -35.166537, 1e-6, "u")

example("6.24", "t and the scattering angle")
pm, rs = 0.5, 10.0
pcm = float(qft.cm_momentum(rs, pm, pm))
print(f"elastic, equal masses {pm} GeV, sqrt(s) = {rs} GeV, |p| = {pcm:.6f} GeV")
print("   theta       t            -2p^2(1 - cos)     u           -2p^2(1 + cos)")
for th in (0.0, math.pi / 2, math.pi):
    q = qft.qed_cm_kinematics(rs, pm, pm, th)
    s, t, u = qft.mandelstam_invariants(*q)
    print(f"   {th:5.3f}    {clean(t):+11.6f}     {clean(-2 * pcm ** 2 * (1 - math.cos(th))):+11.6f}   {clean(u):+11.6f}   {clean(-2 * pcm ** 2 * (1 + math.cos(th))):+11.6f}")
    CHECK_CLOSE(t, -2 * pcm ** 2 * (1 - math.cos(th)), 1e-12, "t = -2p^2(1 - cos theta)")
    CHECK_CLOSE(u, -2 * pcm ** 2 * (1 + math.cos(th)), 1e-12, "u = -2p^2(1 + cos theta)")
print(f"  physical region: -4p^2 = {-4 * pcm ** 2:.6f} <= t <= 0;  4p^2 = s - 4m^2 = {rs ** 2 - 4 * pm ** 2:.6f}")
CHECK_CLOSE(4 * pcm ** 2, rs ** 2 - 4 * pm ** 2, 1e-12, "4p^2 = s - 4m^2")
dsdt = 1.0 / (64 * math.pi * rs ** 2 * pcm ** 2)
print(f"  phi^4: dsigma/dt = |M|^2/(64 pi s |p|^2) = {dsdt:.6e} GeV^-4;  x 4p^2 = {dsdt * 4 * pcm ** 2:.6e} = 2 sigma")
CHECK_CLOSE(dsdt * 4 * pcm ** 2, 2 * 1 / (32 * math.pi * rs ** 2), 1e-15, "int dsigma/dt dt = lambda^2/(16 pi s)")

example("6.25", "The Yukawa potential from t-channel exchange")
MY = 1.0
print(f"V(r) is the Fourier transform of 1/(q^2 + M^2), M = {MY}: qft.radial_fourier_3d on")
print("-M^2/(q^2 (q^2 + M^2)) (absolutely convergent) plus the exact transform 1/(4 pi r) of 1/q^2")
print("     r      numerical       e^(-Mr)/(4 pi r)")
for r in (0.5, 1.0, 2.0, 4.0):
    rest = qft.radial_fourier_3d(lambda q: -MY ** 2 / (q * q * (q * q + MY ** 2)), r, 400.0, panel=0.25, order=20)
    ft = rest + 1 / (4 * math.pi * r)
    yk = math.exp(-MY * r) / (4 * math.pi * r)
    print(f"   {r:4.1f}    {ft:.8f}     {yk:.8f}")
    CHECK_CLOSE(ft, yk, 1e-7, "Fourier transform of the propagator = Yukawa")

example("6.26", "The phi^4 total cross section")
lam, rs = 1.0, 10.0
for m in (0.0, 0.5, 2.0):
    sig = qft.cross_section_2to2(lambda c: lam ** 2, rs, m, m, identical_final=True)
    print(f"  m = {m}: sigma = {sig:.5e} GeV^-2 = {sig * NB:.2f} nb   (lambda^2/(32 pi s) = {lam ** 2 / (32 * math.pi * rs ** 2):.5e})")
    CHECK_CLOSE(sig, lam ** 2 / (32 * math.pi * rs ** 2), 1e-14, "sigma = lambda^2/(32 pi s)")

example("6.27", "The 1/s fall of the phi^4 cross section")
print("lambda = 1, m = 0.5 GeV")
print("   sqrt(s) (GeV)    sigma (nb)        s x sigma (GeV^2 nb)")
for rs in (1.5, 10.0, 100.0, 1000.0):
    sig = qft.cross_section_2to2(lambda c: 1.0, rs, 0.5, 0.5, identical_final=True) * NB
    print(f"   {rs:8.1f}       {sig:12.6g}      {rs ** 2 * sig:.2f}")
    CHECK_CLOSE(rs ** 2 * sig, NB / (32 * math.pi), 1e-9, "s sigma constant")
print(f"  s sigma = (1 GeV^-2 in nb)/(32 pi) = {NB / (32 * math.pi):.2f} GeV^2 nb")

example("6.28", "Forgetting the identical-particle factor")
right = qft.cross_section_2to2(lambda c: 1.0, 10.0, 0.0, 0.0, identical_final=True)
wrong = qft.cross_section_2to2(lambda c: 1.0, 10.0, 0.0, 0.0, identical_final=False)
print(f"phi^4, lambda = 1, sqrt(s) = 10 GeV: with the 1/2 {right * NB:.2f} nb; without it {wrong * NB:.2f} nb (twice too large)")
CHECK_CLOSE(wrong, 1 / (16 * math.pi * 100), 1e-14, "without the 1/2: lambda^2/(16 pi s)")
CHECK_CLOSE(wrong / right, 2.0, 1e-12, "ratio 2")

example("6.29", "Particles against events")
gg, MX, rs = 1.0, 2.0, 10.0
s_ = rs * rs


def msq_exchange(c):
    t = -s_ * (1 - c) / 2
    u = -s_ * (1 + c) / 2
    return (gg ** 2 * (1 / (s_ - MX ** 2) + 1 / (t - MX ** 2) + 1 / (u - MX ** 2))) ** 2


dsdo_x = lambda c: float(qft.dsigma_domega_cm(msq_exchange(c), rs, 0.0, 0.0))
sigma_x = qft.cross_section_2to2(msq_exchange, rs, 0.0, 0.0, identical_final=True)
full = integrate.quad(lambda c: 2 * math.pi * dsdo_x(c), -1, 1, epsabs=0, epsrel=1e-12)[0]
fwd = integrate.quad(lambda c: 2 * math.pi * dsdo_x(c), 0, 1, epsabs=0, epsrel=1e-12)[0]
# independent route: integrate dsigma/dt = |M|^2/(16 pi s^2) over t in [-s, 0] (massless), times 1/2
via_t = 0.5 * integrate.quad(lambda t: msq_exchange(1 + 2 * t / s_) / (16 * math.pi * s_ ** 2), -s_, 0,
                             epsabs=0, epsrel=1e-12)[0]
print(f"phi phi -> phi phi by exchange of a scalar X (mass {MX} GeV, coupling g = {gg} GeV), massless phi, sqrt(s) = {rs} GeV")
print(f"  |M|^2 at cos = 0.9, 0, -0.9: {msq_exchange(0.9):.6e}, {msq_exchange(0.0):.6e}, {msq_exchange(-0.9):.6e} GeV^-4")
print(f"  sigma (cross_section_2to2, with 1/2)    = {sigma_x:.6e} GeV^-2")
print(f"  sigma (1/2 int dsigma/dt dt)            = {via_t:.6e} GeV^-2")
print(f"  int over the sphere of dsigma/dOmega    = {full:.6e} GeV^-2 = {full / sigma_x:.6f} sigma (particles)")
print(f"  int over the forward hemisphere         = {fwd:.6e} GeV^-2 = {fwd / sigma_x:.6f} sigma (events)")
CHECK_CLOSE(msq_exchange(0.9), msq_exchange(-0.9), 1e-15, "|M|^2 symmetric under theta -> pi - theta")
CHECK_CLOSE(sigma_x, via_t, 1e-12, "sigma via angle = sigma via t")
CHECK_CLOSE(full / sigma_x, 2.0, 1e-10, "sphere integral = 2 sigma")
CHECK_CLOSE(fwd / sigma_x, 1.0, 1e-10, "hemisphere integral = sigma")

# ===========================================================================
# Exercise answers
# ===========================================================================
print("\n--- Exercise answers")
# 6.1: range of a Yukawa force from the Z boson
rz = float(qft.compton_wavelength_fm(91187.6))
print(f"  6.1 hbar/(M_Z c) = {rz:.6f} fm = {rz * 1e-15:.3e} m")
CHECK_CLOSE(rz, 197.3269804 / 91187.6, 1e-9, "6.1")
CHECK_CLOSE(rz, 2.164e-3, 1e-6, "6.1 value")
print(f"  6.1 pion range / Z range = {rng_fm / rz:.0f}")
CHECK(640 < rng_fm / rz < 660, "6.1 about 650 times shorter")
# 6.4: first-order transition probability with detuning, tau = 4, d = 1
print(f"  6.4 |S_21|^2/g^2 at tau = 4, d = 1: pi tau^2 e^(-d^2 tau^2/2) = {math.pi * 16 * math.exp(-8):.6f}")
CHECK_CLOSE(math.pi * 16 * math.exp(-8), 0.016862, 1e-6, "6.4")
# 6.5: [lambda] in d dimensions for phi^4: 4 - d; phi^6 in 4d: -2
for d in (2, 3, 4, 6):
    print(f"  6.5 d = {d}: [phi] = {(d - 2) / 2:g}, [lambda_4] = {d - 4 * (d - 2) / 2:g}, [lambda_6] = {d - 6 * (d - 2) / 2:g}")
CHECK(4 - 4 * 1 == 0 and 4 - 6 * 1 == -2, "6.5 in d = 4")
# 6.7: optical theorem for phi^4 at threshold: Im M vanishes as beta
print(f"  6.7 at sqrt(s) = 2.01 GeV, m = 1: Im M = lambda^2 beta/(32 pi) = {math.sqrt(1 - 4 / 2.01 ** 2) / (32 * math.pi):.6f}")
CHECK_CLOSE(math.sqrt(1 - 4 / 2.01 ** 2) / (32 * math.pi), 0.000991, 5e-7, "6.7")
# 6.9: sum rule with c chosen for Z = 0.75
print(f"  6.9 Z = 0.75 needs c = 27(1 - Z)/2 = {27 * 0.25 / 2:.3f}")
CHECK_CLOSE(27 * 0.25 / 2, 3.375, 1e-12, "6.9")
# 6.12: number of contractions in 2 -> 2 at order lambda^2 that are amputated and connected
print(f"  6.12 amputated connected contractions at order lambda^2: 3 x 576 = {3 * 576}, of {10395}")
# 6.13: Sigma = s0 + s1 (p^2 - m0^2)^2 has the pole at m0^2 + s0 only at first order
m0b, s0b, s2b = 1.0, 0.1, 0.2
pole_b = optimize.brentq(lambda p2: p2 - m0b ** 2 - (s0b + s2b * (p2 - m0b ** 2) ** 2), 0.5, 1.5, xtol=1e-15)
print(f"  6.13 Sigma = 0.1 + 0.2 (p^2 - 1)^2: pole at p^2 = {pole_b:.6f} (first order 1.1, second order 1.102)")
CHECK_CLOSE(pole_b, (1 - math.sqrt(1 - 4 * s2b * s0b)) / (2 * s2b) + 1, 1e-12, "6.13 quadratic root")
# 6.15: lab flux for a fixed target, E_A = 100 GeV on m_B = 1 GeV, m_A = 0
s_fx = 1.0 + 2 * 100.0 * 1.0
print(f"  6.15 fixed target, massless A of 100 GeV on m_B = 1 GeV: s = {s_fx:.0f} GeV^2, sqrt(s) = {math.sqrt(s_fx):.4f} GeV;"
      f" flux 4 E_A m_B = {4 * 100.0:.0f} = 2(s - m_B^2) = {2 * (s_fx - 1):.0f}")
CHECK_CLOSE(4 * 100.0, 2 * (s_fx - 1), 1e-12, "6.15 flux")
# 6.16 (THEORY ex. 3): Phi -> chi chi identical massless, mu = 0.1, M = 1
width = float(qft.two_body_decay_width(0.1 ** 2, 1.0, 0.0, 0.0, identical=True))
tau = HBAR_GEV_S / width
print(f"  6.16 Gamma = mu^2/(32 pi M) = {width:.4e} GeV, tau = hbar/Gamma = {tau:.3e} s")
CHECK_CLOSE(width, 0.01 / (32 * math.pi), 1e-18, "6.16 Gamma")
CHECK_CLOSE(tau, 6.6170e-21, 0.0005e-21, "6.16 tau")
# 6.18: MC error scaling 1/sqrt(n)
e_small = qft.two_body_phase_space_mc(10.0, 1.0, 3.0, n=200_000, seed=7)[1]
e_big = qft.two_body_phase_space_mc(10.0, 1.0, 3.0, n=2_000_000, seed=7)[1]
print(f"  6.18 MC error at n = 2e5 and 2e6: {e_small:.5f}, {e_big:.5f}; ratio {e_small / e_big:.2f} (sqrt(10) = 3.16)")
CHECK_CLOSE(e_small / e_big, math.sqrt(10), 0.1, "6.18 1/sqrt(n)")
# 6.19: massless phase space, and the threshold factor at sqrt(s) = 2.1
print(f"  6.19 1/(8 pi) = {1 / (8 * math.pi):.4f}")
CHECK_CLOSE(1 / (8 * math.pi), 0.0398, 5e-5, "6.19")
# 6.21: sqrt(s) where sigma(phi^4, lambda = 1) = 1 nb
s_1nb = NB / (32 * math.pi)
sig = qft.cross_section_2to2(lambda c: 1.0, math.sqrt(s_1nb), 0.0, 0.0, identical_final=True)
print(f"  6.21 sigma = 1 nb at s = {s_1nb:.0f} GeV^2, sqrt(s) = {math.sqrt(s_1nb):.1f} GeV")
CHECK_CLOSE(sig * NB, 1.0, 1e-9, "6.21 1 nb")
CHECK_CLOSE(math.sqrt(s_1nb), 62.2, 0.05, "6.21 62.2 GeV")
# 6.22: 1/v law: ratio of sigma at |p_i| = 0.01 and 0.001
r = (qft.cross_section_2to2(lambda c: 1.0, 2 * math.hypot(1, 0.001), 1.0, 0.5, True)
     / qft.cross_section_2to2(lambda c: 1.0, 2 * math.hypot(1, 0.01), 1.0, 0.5, True))
print(f"  6.22 sigma(|p_i| = 0.001)/sigma(|p_i| = 0.01) = {r:.4f}")
CHECK_CLOSE(r, 10.0, 1e-3, "6.22 ratio ~ 10")
s_a, s_b = 4 * (1 + 0.01 ** 2), 4 * (1 + 0.001 ** 2)
pf_a, pf_b = float(qft.cm_momentum(math.sqrt(s_a), 0.5, 0.5)), float(qft.cm_momentum(math.sqrt(s_b), 0.5, 0.5))
print(f"  6.22 relative changes: s {s_a / s_b - 1:.1e}, |p_f| {pf_b / pf_a - 1:.1e}")
CHECK_CLOSE(s_a / s_b - 1, 1.0e-4, 0.05e-4, "6.22 s change")
CHECK_CLOSE(pf_b / pf_a - 1, -0.7e-4, 0.05e-4, "6.22 p_f change")
# 6.23: angular |M|^2 = 1 + cos^2
sig_c = qft.cross_section_2to2(lambda c: 1 + c * c, 10.0, 0.0, 0.0)
print(f"  6.23 |M|^2 = 1 + cos^2, distinguishable, massless, sqrt(s) = 10 GeV: sigma = {sig_c:.6e} GeV^-2; 1/(12 pi s) = {1 / (1200 * math.pi):.6e}")
CHECK_CLOSE(sig_c, 1 / (12 * math.pi * 100), 1e-15, "6.23")
# 6.24: s + t + u for random masses and angles
rng = np.random.default_rng(6)
worst = 0.0
for _ in range(200):
    ms = rng.uniform(0.1, 2.0, 4)
    rs = ms[:2].sum() + ms[2:].sum() + rng.uniform(0.5, 5)
    q = four_momenta(rs, *ms, rng.uniform(0, math.pi))
    L = qft.boost_matrix(rng.uniform(-2, 2), rng.normal(size=3))
    s, t, u = qft.mandelstam_invariants(*(L @ p for p in q))
    worst = max(worst, abs(s + t + u - np.sum(ms ** 2)) / s)
print(f"  6.24 200 random events: max |s + t + u - sum m^2|/s = {worst:.1e}")
CHECK(worst < 1e-12, "6.24 s + t + u = sum m^2")
# 6.26: lambda = 0.1 at 100 GeV
s26 = qft.cross_section_2to2(lambda c: 0.1 ** 2, 100.0, 0.5, 0.5, identical_final=True) * NB
print(f"  6.26 lambda = 0.1, sqrt(s) = 100 GeV: sigma = {s26:.6g} nb")
CHECK_CLOSE(s26, 3.87323e-3, 1e-8, "6.26")
# 6.28: three identical particles: 1/3! = 1/6
print(f"  6.28 identical-particle factor for n = 3: 1/{math.factorial(3)}")
# 6.29: forward hemisphere fraction for the isotropic case
hemi = integrate.quad(lambda c: 1.0, 0, 1)[0] / integrate.quad(lambda c: 1.0, -1, 1)[0]
CHECK_CLOSE(hemi, 0.5, 1e-15, "6.29")
print(f"  6.29 isotropic phi^4: hemisphere fraction of int dsigma/dOmega = 0.5")
# 6.30: phi1 phi2 -> phi1 phi2 with M = -lambda', distinguishable: sigma = lambda'^2/(16 pi s)
s30 = qft.cross_section_2to2(lambda c: 1.0, 10.0, 0.5, 0.5)
print(f"  6.30 distinguishable, lambda' = 1, sqrt(s) = 10 GeV: sigma = {s30:.6e} GeV^-2 = 1/(16 pi s) = {1 / (1600 * math.pi):.6e}")
CHECK_CLOSE(s30, 1 / (1600 * math.pi), 1e-15, "6.30")

sys.exit(book_finish(6))
