"""ch06.py - the worked examples of Chapter 6, The Renormalization Group.

Natural units hbar = c = 1, Euclidean signature, the coupling lambda phi^4/4!.
Dimensional regularization in d = 4 - eps (the convention of Chapter 5 on),
RG time t = ln(mu/mu0), all couplings dimensionless unless stated. Every
number the chapter quotes is printed here and checked against an independent
value: a closed form, a second method (quadrature, a fit, an ODE solver) or a
hand computation.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qfd

import warnings
from scipy import integrate, optimize
from scipy import constants as sc

warnings.filterwarnings("ignore", category=integrate.IntegrationWarning)

L16 = 16 * math.pi**2            # the one-loop factor 16 pi^2, typed by hand
B1 = 3 / L16                     # one-loop coefficient b of beta = b lambda^2


def quad(f, a, b, **kw):
    kw.setdefault("epsabs", 0)
    kw.setdefault("epsrel", 1e-12)
    kw.setdefault("limit", 400)
    return integrate.quad(f, a, b, **kw)[0]


def lam_closed(t, lam0, b=B1):
    """One-loop running typed by hand: 1/lambda(t) = 1/lambda0 - b t."""
    return 1.0 / (1.0 / lam0 - b * t)


def flow2(g0, t_end, eps, t_eval=None, events=None):
    """Integrate the (r, u) flow of Chapter 6 in d = 4 - eps from t = 0 to t_end
    with DOP853, using the module's beta functions. r > 0 is carried as ln r so
    that tiny r keeps full relative accuracy; returns the solution with y = (r, u)."""
    def rhs(t, y):
        r = math.exp(y[0])
        br, bu = qfd.phi4_beta_epsilon((r, y[1]), eps)
        return [br / r, bu]
    ev = None
    if events is not None:
        ev = lambda t, y: events(t, (math.exp(y[0]), y[1]))
        ev.terminal, ev.direction = events.terminal, events.direction
    sol = integrate.solve_ivp(rhs, (0.0, t_end), [math.log(g0[0]), g0[1]], method="DOP853",
                              rtol=1e-12, atol=1e-12, t_eval=t_eval, events=ev)
    sol.y = np.vstack([np.exp(sol.y[0]), sol.y[1]])
    return sol


# ============================================================ 6.1.1
example("6.1", "Three measurements of 3/16pi^2")
a_ct = 3 / L16                                   # from the counterterm delta_lambda = 3 lambda^2/(16 pi^2 eps)
mom = qfd.phi4_mom_beta(0.5, 1000.0) / 0.25
g1, g2 = qfd.phi4_symmetric_vertex(1000.0, 0.5), qfd.phi4_symmetric_vertex(2000.0, 0.5)
two = (g2 - g1) / (0.25 * math.log(2))
print(f"counterterm pole coefficient a = 3/(16 pi^2)      = {a_ct:.8f}")
print(f"MOM slope q dGamma4/dq / lambda^2 at q = 1000 m   = {mom:.8f}")
print(f"[Gamma4(2000) - Gamma4(1000)] / (lambda^2 ln 2)   = {two:.8f}")
print(f"qfd.phi4_beta_one_loop(1) (the module's b)        = {float(qfd.phi4_beta_one_loop(1.0)):.8f}")
CHECK_CLOSE(a_ct, 0.018997721, 1e-9, "3/(16 pi^2) by hand")
CHECK_CLOSE(float(qfd.phi4_beta_one_loop(1.0)), a_ct, 1e-15, "module b equals the counterterm coefficient")
# MOM slope: tends to 3/16pi^2 with a mass correction ~ (m/q)^2 ln(q/m)
CHECK(abs(mom - a_ct) < 1e-6 and mom < a_ct, "MOM slope approaches b from below at q = 1000 m")
CHECK_CLOSE(two, a_ct, 1e-6, "two-scale difference of Gamma4 measures b")

example("6.2", "A vertex that obeys the Callan-Symanzik equation to O(lambda^3)")
lam_mu0, big_t = 0.5, 20.0                       # lambda(mu0) and ln(q/mu0)


def gamma_fixed(t, lam0=lam_mu0):
    """Fixed-order vertex at q = e^20 mu0, computed with the coupling at mu = e^t mu0."""
    lt = float(qfd.phi4_running_coupling(t, lam0))
    return float(qfd.phi4_fixed_order_vertex(math.exp(big_t - t), lt))


h = 1e-4
for lam0 in (0.5, 0.25):
    lam5 = float(qfd.phi4_running_coupling(5.0, lam0))
    resid = (gamma_fixed(5 + h, lam0) - gamma_fixed(5 - h, lam0)) / (2 * h)
    want = 2 * B1**2 * lam5**3 * (big_t - 5)
    print(f"lambda(mu0) = {lam0}: lambda(e^5 mu0) = {lam5:.6f}, beta = {B1 * lam5**2:.6e}, "
          f"d Gamma4/d ln mu = {resid:.6e}, 2 b^2 lambda^3 ln(q/mu) = {want:.6e}")
    CHECK_CLOSE(lam5, 1 / (1 / lam0 - B1 * 5), 1e-12, "lambda(t = 5) closed form")
    CHECK_CLOSE(resid, want, 1e-8, "CS residual equals 2 b^2 lambda^3 L")
    if lam0 == 0.5:
        resid_a, lam5_a = resid, lam5
    else:
        resid_b, lam5_b = resid, lam5
ratio_cs = resid_a / resid_b
print(f"residual ratio when lambda(mu0) halves: {ratio_cs:.4f}  (cube of the lambda(e^5 mu0) ratio: "
      f"{(lam5_a / lam5_b)**3:.4f})")
CHECK_CLOSE(ratio_cs, (lam5_a / lam5_b) ** 3, 1e-6, "residual scales as lambda^3")
CHECK_CLOSE(resid_a / 1.566144e-3, 1.0, 1e-6, "THEORY.md's 1.566144e-3")
CHECK_CLOSE(B1 * lam5_a**2 / 5.234876e-3, 1.0, 1e-6, "THEORY.md's beta = 5.234876e-3")

# ============================================================ 6.1.2
example("6.3", "The running mass")
lam0 = 1.0
print("  t     lambda(t)    exp(int gamma_m dt)   (lambda/lambda0)^(1/3)   r(t)/r0 = e^{-2t} m^2(t)/m0^2")
for t in (10.0, 30.0, 50.0):
    lt = float(qfd.phi4_running_coupling(t, lam0))
    integral = quad(lambda s: float(qfd.phi4_running_coupling(s, lam0)) / L16, 0.0, t)
    m2ratio = math.exp(integral)
    closed = (lt / lam0) ** (1 / 3)
    print(f"{t:5.0f}   {lt:10.6f}   {m2ratio:18.6f}   {closed:22.6f}   {math.exp(-2 * t) * m2ratio:.4e}")
    CHECK_CLOSE(m2ratio, closed, 1e-10, "m^2 ratio by quadrature of gamma_m vs (lambda/lambda0)^(1/3)")
    # the r-component of the epsilon-flow at eps = 0 is (-2 + lambda/16pi^2) r
    br = qfd.phi4_beta_epsilon((1.0, lt), 0.0)[0]
    CHECK_CLOSE(br, -2 + lt / L16, 1e-14, "beta_r = (-2 + gamma_m) r at eps = 0")

example("6.4", "How large the anomalous dimensions are")
print("  lambda    beta/lambda    gamma_m       gamma (field)   gamma/gamma_m")
for lam in (0.1, 1.0, 10.0):
    bl = float(qfd.phi4_beta_one_loop(lam)) / lam
    gm = lam / L16
    gf = float(qfd.phi4_anomalous_dimension(lam))
    print(f"  {lam:6.1f}   {bl:.6e}   {gm:.6e}   {gf:.6e}    {gf / gm:.6e}")
    CHECK_CLOSE(bl, 3 * gm, 1e-14, "beta/lambda = 3 gamma_m at one loop")
    CHECK_CLOSE(gf / gm, lam / (12 * L16), 1e-12, "gamma/gamma_m = lambda/(12*16pi^2)")
CHECK_CLOSE(float(qfd.phi4_anomalous_dimension(1.0)) / 3.341791e-6, 1.0, 1e-6, "gamma(1) = 3.34e-6 by hand")

example("6.5", "eta at the fixed point and the propagator's power law")
eps = 1.0
ustar = qfd.phi4_wilson_fisher_point(eps)[1]
eta = 2 * float(qfd.phi4_anomalous_dimension(ustar))
print(f"eps = 1: u* = {ustar:.6f}, eta = 2 gamma(u*) = {eta:.6f}  (eps^2/54 = {1 / 54:.6f})")
print(f"Delta_phi = (d - 2)/2 + gamma(u*) = {0.5 + eta / 2:.6f} in d = 3")
for span in (10.0, 1e3, 1e6):
    print(f"over a factor {span:9.0e} in p: G(p) p^2 changes by {span ** eta:.6f}")
CHECK_CLOSE(ustar, L16 / 3, 1e-12, "u* = 16 pi^2 eps/3")
CHECK_CLOSE(eta, 1 / 54, 1e-12, "eta = eps^2/54")
CHECK_CLOSE(1e3 ** eta, math.exp(3 * math.log(10) / 54), 1e-12, "10^(3/54)")

# ============================================================ 6.2.1
example("6.6", "Runge-Kutta against the closed form")
ts = np.array([10.0, 30.0, 50.0, 52.0])
num = qfd.phi4_flow_numeric(ts, 1.0)
closed = qfd.phi4_running_coupling(ts, 1.0)
for t, a, c in zip(ts, num, closed):
    print(f"t = {t:4.0f}: lambda = {a:.7g} (closed form {c:.7g}), 1/lambda = {1 / a:.7f}")
    CHECK_CLOSE(c, lam_closed(t, 1.0), 1e-12, "closed form vs 1/lambda = 1 - b t")
    CHECK_CLOSE(a / c, 1.0, 1e-8, "DOP853 vs closed form")
for want, got in zip((1.234533, 2.325212, 19.95454, 82.51874), closed):
    CHECK_CLOSE(got, want, 2e-7, "THEORY.md's table")

example("6.7", "Partial sums of the leading-log series")
print("  t    x = b lambda0 t   terms   partial sum      closed form    fixed order (2 terms)")
for t in (10.0, 40.0):
    x = B1 * t
    exact = float(qfd.phi4_running_coupling(t, 1.0))
    for n in (2, 5, 20):
        s = sum(x**k for k in range(n))
        print(f"{t:4.0f}   {x:.6f}        {n:3d}     {s:.8f}     {exact:.8f}   {1 + x:.6f}" if n == 2 else
              f"{t:4.0f}   {x:.6f}        {n:3d}     {s:.8f}     {exact:.8f}")
        CHECK_CLOSE(s, (1 - x**n) / (1 - x), 1e-12, "geometric partial sum")
    need = math.ceil(math.log(1e-6) / math.log(x))
    print(f"      terms for 1e-6 relative accuracy: {need};  fixed order / resummed = {(1 + x) / exact:.6f} "
          f"(1 - x^2 = {1 - x * x:.6f})")
    CHECK_CLOSE((1 + x) / exact, 1 - x * x, 1e-12, "fixed order/resummed = 1 - x^2")
    CHECK(x**need < 1e-6 <= x ** (need - 1), "term count for 1e-6")

example("6.8", "Landau poles for three starting couplings")
for lam0 in (0.5, 1.0, 2.0):
    tl = qfd.phi4_landau_pole(lam0)
    tq = quad(lambda lam: 1 / float(qfd.phi4_beta_one_loop(lam)), lam0, np.inf)
    print(f"lambda0 = {lam0}: t_L = ln(mu_L/mu0) = {tl:.6f}, mu_L/mu0 = {math.exp(tl):.4e}, "
          f"log10 = {tl / math.log(10):.2f}")
    CHECK_CLOSE(tl, tq, 1e-9, "t_L vs quadrature of d lambda/beta")
    CHECK_CLOSE(tl, L16 / (3 * lam0), 1e-12, "t_L = 16 pi^2/(3 lambda0)")
CHECK_CLOSE(math.exp(qfd.phi4_landau_pole(1.0)), 7.2501e22, 1e-4, "mu_L/mu0 = 7.25e22")

# ============================================================ 6.2.2
example("6.9", "Moving mu at fixed q")
print("q = e^20 mu0, lambda(mu0) = 0.5")
print("  ln(mu/mu0)   lambda(mu)    fixed-order Gamma4(q)")
vals_l, vals_g = [], []
for t in (0.0, 5.0, 10.0, 15.0, 20.0):
    lt = float(qfd.phi4_running_coupling(t, 0.5))
    gq = gamma_fixed(t)
    vals_l.append(lt)
    vals_g.append(gq)
    print(f"  {t:8.0f}     {lt:.6f}     {gq:.6f}")
    CHECK_CLOSE(gq, lt + B1 * lt**2 * (20 - t), 1e-14, "fixed order by hand")
lq = float(qfd.phi4_running_coupling(20.0, 0.5))
print(f"spread of lambda(mu): {max(vals_l) - min(vals_l):.6f};  spread of Gamma4(q): "
      f"{max(vals_g) - min(vals_g):.6f};  RG-improved lambda(q) = {lq:.6f}")
CHECK_CLOSE(vals_g[-1], lq, 1e-14, "mu = q makes fixed order exact at leading log")
CHECK((max(vals_g) - min(vals_g)) < 0.25 * (max(vals_l) - min(vals_l)), "the prediction moves far less")

example("6.10", "Fixed order against RG-improved")
print("lambda(mu) = 1")
print("  ln(q/mu)   fixed order   RG-improved   ratio")
for L in (5.0, 10.0, 20.0, 30.0, 40.0):
    fo = float(qfd.phi4_fixed_order_vertex(math.exp(L), 1.0))
    ri = float(qfd.phi4_running_coupling(L, 1.0))
    print(f"  {L:7.0f}     {fo:.6f}      {ri:.6f}     {ri / fo:.4f}")
    CHECK_CLOSE(fo, 1 + B1 * L, 1e-13, "fixed order = 1 + b L")
    CHECK_CLOSE(ri / fo, 1 / (1 - (B1 * L) ** 2), 1e-12, "ratio = 1/(1 - x^2)")
ri40 = float(qfd.phi4_flow_numeric([40.0], 1.0)[0])
CHECK_CLOSE(float(qfd.phi4_running_coupling(40.0, 1.0)), ri40, 1e-9, "improved vs RK flow to t = 40")
CHECK_CLOSE(float(qfd.phi4_fixed_order_vertex(math.exp(40.0), 1.0)), 1.759909, 1e-6, "THEORY.md 1.759909")
CHECK_CLOSE(ri40, 4.165085, 1e-6, "THEORY.md 4.165085")

example("6.11", "Running through a mass threshold")
# MOM coupling: d lambda/d ln q = phi4_mom_beta(lambda, q), m = 1, from lambda(1000) = 0.5 downward
s_start, s_end = math.log(1000.0), math.log(0.01)
qs = [1000.0, 100.0, 10.0, 1.0, 0.1, 0.01]
sol = integrate.solve_ivp(lambda s, y: [qfd.phi4_mom_beta(y[0], math.exp(s))], (s_start, s_end), [0.5],
                          method="DOP853", rtol=1e-11, atol=1e-13, t_eval=[math.log(q) for q in qs])
lam_mom = sol.y[0]
print("  q/m        lambda_MOM(q)   massless one loop   difference")
for q, lm in zip(qs, lam_mom):
    ml = lam_closed(math.log(q / 1000.0), 0.5)
    print(f"  {q:8g}   {lm:.8f}      {ml:.8f}       {lm - ml:+.3e}")
# decoupling check: between q = 0.1 and 0.01 the slope is ~ b lambda^2 q^2/6
lam_ir = lam_mom[-1]
pred = B1 * lam_ir**2 * (0.1**2 - 0.01**2) / 12
print(f"change from q = 0.1 to 0.01: {lam_mom[-2] - lam_ir:.4e}  (b lambda^2 (q1^2 - q2^2)/12 = {pred:.4e})")
CHECK_CLOSE((lam_mom[-2] - lam_ir) / pred, 1.0, 1e-2, "decoupling: running ~ q^2/(6 m^2) below m")
CHECK(abs(lam_mom[1] - lam_closed(math.log(0.1), 0.5)) < 1e-4, "above the mass the MOM flow is the massless one")
CHECK(abs(lam_mom[-1] - lam_closed(math.log(1e-5), 0.5)) > 5e-3, "below the mass they part ways")
lam_frozen = lam_mom[-1]

# ============================================================ 6.2.3
example("6.12", "Two loops against one")
tl = qfd.phi4_landau_pole(1.0)
lam2 = 9 * L16 / 17
zero = optimize.brentq(lambda x: float(qfd.phi4_beta_two_loop(x)), 10.0, 200.0, xtol=1e-12)
at_pole = float(qfd.phi4_flow_numeric([tl], 1.0, beta=qfd.phi4_beta_two_loop)[0])
l50 = float(qfd.phi4_running_coupling(50.0, 1.0))
frac = 1 - float(qfd.phi4_beta_two_loop(l50)) / float(qfd.phi4_beta_one_loop(l50))
print(f"two-loop beta: nontrivial zero at lambda = {zero:.4f}  (9 * 16 pi^2/17 = {lam2:.4f})")
print(f"at t = 50 (one-loop lambda = {l50:.2f}): two-loop term / one-loop term = {frac:.4f}")
print(f"from lambda0 = 1 at the one-loop pole t_L = {tl:.4f}: two-loop lambda = {at_pole:.4f}")
t_back = quad(lambda x: 1 / float(qfd.phi4_beta_two_loop(x)), 1.0, at_pole)
CHECK_CLOSE(zero, lam2, 1e-10, "two-loop zero")
CHECK_CLOSE(frac, l50 / lam2, 1e-12, "ratio = lambda/lambda2*")
CHECK_CLOSE(t_back, tl, 1e-8, "quadrature of 1/beta2 returns t_L")
# implicit closed form of the two-loop flow (Exercise 6.15)
A2, C2 = 3 / L16, 17 / (3 * L16**2)


def t_two_loop(lam, lam0=1.0):
    F = lambda x: -1 / (A2 * x) + (C2 / A2**2) * math.log(x / (A2 - C2 * x))
    return F(lam) - F(lam0)


CHECK_CLOSE(t_two_loop(at_pole), tl, 1e-8, "implicit two-loop solution at lambda(t_L)")
CHECK_CLOSE(at_pole, 23.8971, 1e-5, "THEORY.md 23.8971")

example("6.13", "The coupling a cutoff allows")
print("lambda at mu from a bare coupling lambda_B at the cutoff Lambda (one loop):")
print("  log10(Lambda/mu)   lambda_B = 1    lambda_B = 100   lambda_B -> infinity")
for p in (2, 5, 20, 100):
    L = p * math.log(10)
    row = [1 / (1 / lb + B1 * L) for lb in (1.0, 100.0)]
    bound = 1 / (B1 * L)
    print(f"  {p:10d}         {row[0]:.6f}        {row[1]:.6f}        {bound:.6f}")
    # independent: flow the bare coupling down with the module's RK integrator
    num = float(qfd.phi4_flow_numeric([-L], 1.0)[0])
    CHECK_CLOSE(num, row[0], 1e-8, "downward RK flow from lambda_B = 1")
    CHECK(row[1] < bound and row[0] < row[1], "lambda < 1/(b ln(Lambda/mu))")
CHECK_CLOSE(1 / (B1 * 100 * math.log(10)), 0.228603, 1e-5, "bound at 10^100")

example("6.14", "A bound on the Higgs coupling")
v = (math.sqrt(2) * qfd.G_FERMI_GEV2) ** -0.5
mpl = math.sqrt(sc.hbar * sc.c / sc.G) * sc.c**2 / (1e9 * sc.e)
print(f"v = (sqrt2 G_F)^(-1/2) = {v:.2f} GeV;  Planck mass sqrt(hbar c/G) c^2 = {mpl:.4e} GeV")
CHECK_CLOSE(mpl, sc.physical_constants["Planck mass energy equivalent in GeV"][0], 1e-5, "Planck mass")
CHECK_CLOSE(v, 246.22, 1e-4, "v = 246.22 GeV")
b4 = float(qfd.phi4_beta_one_loop(1.0, n_components=4))
CHECK_CLOSE(b4, 1 / (4 * math.pi**2), 1e-14, "N = 4: beta = lambda^2/(4 pi^2)")
print("  Lambda [GeV]    ln(Lambda/v)   lambda_max = 4 pi^2/ln   m_H max = v sqrt(lambda_max/3)")
for lam_cut in (1e3, 1e4, 1e10, mpl):
    L = math.log(lam_cut / v)
    lmax = 1 / (b4 * L)
    mh = v * math.sqrt(lmax / 3)
    print(f"  {lam_cut:10.3e}     {L:8.4f}        {lmax:10.4f}              {mh:8.1f} GeV")
    CHECK_CLOSE(lmax, 4 * math.pi**2 / L, 1e-12, "lambda_max")
lam_h = 3 * (125.0 / v) ** 2
t_h = 1 / (b4 * lam_h)
print(f"m_H = 125 GeV: lambda(v) = {lam_h:.4f}; scalar-only Landau pole at ln(Lambda/v) = {t_h:.2f}, "
      f"Lambda = {v * math.exp(t_h):.2e} GeV")
CHECK(v * math.exp(t_h) > mpl, "the measured Higgs coupling's pole lies beyond the Planck mass")

# ============================================================ 6.3.1
example("6.15", "The free action splits, the interaction does not")
shape = (8, 8)
A = qfd.free_field_kernel(shape, 0.5)
rng = np.random.default_rng(6)
phi = rng.normal(size=shape)
ph = np.fft.fftn(phi)
k = [2 * np.pi * np.fft.fftfreq(s) for s in shape]
K0, K1 = np.meshgrid(*k, indexing="ij")
slow_mask = (np.abs(K0) < np.pi / 2) & (np.abs(K1) < np.pi / 2)
phi_s = np.real(np.fft.ifftn(np.where(slow_mask, ph, 0)))
phi_f = phi - phi_s
S = lambda f: 0.5 * f.ravel() @ A @ f.ravel()
cross_free = S(phi) - S(phi_s) - S(phi_f)
q4 = lambda f: np.sum(f**4)
cross_int = q4(phi) - q4(phi_s) - q4(phi_f)
print(f"8x8 lattice, m = 0.5, slow modes |p_mu| < pi/2: {int(slow_mask.sum())} of 64 momenta")
print(f"free action: S[phi] = {S(phi):.6f}, S[slow] + S[fast] = {S(phi_s) + S(phi_f):.6f}, "
      f"cross term {'< 1e-12' if abs(cross_free) < 1e-12 else f'{cross_free:.3e}'}")
print(f"sum phi^4:  total = {q4(phi):.6f}, slow + fast = {q4(phi_s) + q4(phi_f):.6f}, cross terms {cross_int:.6f}")
CHECK(abs(cross_free) < 1e-12, "free action has no slow-fast cross term")
CHECK(abs(cross_int) > 1.0, "phi^4 couples slow and fast modes")
CHECK(int(slow_mask.sum()) == 9, "9 slow momenta (3 per axis)")
# independent check of the free cross term: it is phi_s^T A phi_f, zero by orthogonality in momentum space
CHECK(abs(phi_s.ravel() @ A @ phi_f.ravel()) < 1e-12, "phi_s A phi_f = 0")

example("6.16", "Expanding (1/2) Tr ln over one shell")
LAM, s_fac, lam = 1.0, 2.0, 1.0
lo = LAM / s_fac


def shell(f):
    """int_shell d^4k/(2 pi)^4 f(k) = (1/8 pi^2) int_{Lambda/s}^{Lambda} k^3 f(k) dk."""
    return quad(lambda kk: kk**3 * f(kk), lo, LAM) / (8 * math.pi**2)


I = {n: shell(lambda kk, n=n: kk ** (-2 * n)) for n in (1, 2, 3)}
I_closed = {1: (LAM**2 / 2) * (1 - s_fac**-2) / (8 * math.pi**2),
            2: math.log(s_fac) / (8 * math.pi**2),
            3: (s_fac**2 - 1) / (2 * LAM**2) / (8 * math.pi**2)}
for n in (1, 2, 3):
    print(f"I_{n} = int_shell k^(-{2 * n}) = {I[n]:.8e}  (closed form {I_closed[n]:.8e})")
    CHECK_CLOSE(I[n], I_closed[n], 1e-11, f"shell integral I_{n}")
CHECK_CLOSE(I[2], qfd.bubble_cutoff(LAM, 1e-6) - qfd.bubble_cutoff(lo, 1e-6), 1e-9,
            "I_2 = difference of the module's cutoff bubbles")
dm2 = lam * I[1] / 2
dlam = -1.5 * lam**2 * I[2]
g6 = 15 * lam**3 * I[3]
print(f"lambda = 1, s = 2: delta m^2 = {dm2:.6e} Lambda^2,  delta lambda = {dlam:.6e},  "
      f"generated g6 = {g6:.6e} / Lambda^2")
CHECK_CLOSE(dlam, -B1 * math.log(2), 1e-11, "delta lambda = -(3/16pi^2) ln s")
# second method: compute V_shell(phi) = 1/2 int_shell ln(1 + lam phi^2/(2 k^2)) and fit a polynomial in x = phi^2
xs = 0.1 * np.cos(np.pi * (np.arange(61) + 0.5) / 61)          # Chebyshev nodes in x = phi^2, |x| < 0.1
V = np.array([0.5 * shell(lambda kk, x=x: math.log1p(lam * x / (2 * kk * kk))) for x in xs])
coef = np.polynomial.polynomial.polyfit(xs, V, 12)
c_pred = (lam * I[1] / 4, -lam**2 * I[2] / 16, lam**3 * I[3] / 48)
print("V_shell(phi) = c1 phi^2 + c2 phi^4 + c3 phi^6 + ...:")
for j, (cf, cp) in enumerate(zip(coef[1:4], c_pred), start=1):
    print(f"  c{j}: fit {cf:+.8e}   expansion of ln {cp:+.8e}")
    CHECK_CLOSE(cf / cp, 1.0, 1e-8, f"fitted c{j}")
CHECK_CLOSE(c_pred[0] * 2, dm2, 1e-15, "c1 = delta m^2 / 2")
CHECK_CLOSE(c_pred[1] * 24, dlam, 1e-15, "c2 = delta lambda/4!")
CHECK_CLOSE(c_pred[2] * 720, g6, 1e-15, "c3 = g6/6!")

example("6.17", "Discrete shells against the continuous flow")
print("integrating out shells of s = 2, lambda_{n+1} = lambda_n - (3 lambda_n^2/16 pi^2) ln 2, from lambda = 1:")
print("  shells   ln(Lambda/mu)   discrete      continuous    difference")
lam_n = 1.0
for n in range(1, 101):
    lam_n = lam_n - B1 * lam_n**2 * math.log(2)
    if n in (1, 10, 100):
        cont = lam_closed(-n * math.log(2), 1.0)
        print(f"  {n:6d}   {n * math.log(2):10.4f}     {lam_n:.8f}   {cont:.8f}   {lam_n - cont:+.3e}")
        CHECK(lam_n < cont, "Euler-like discrete map lies below the flow")
        if n == 1:
            d1 = lam_n - cont
            CHECK_CLOSE(d1 / -(B1 * math.log(2)) ** 2, 1.0, 2e-2, "one shell differs by -(b ln2)^2 lambda^3")
        # 1/lambda gains b l + b^2 l^2 lambda_n + ... per shell: the excess sums to b l ln(lambda0/lambda_n)
        excess = 1 / lam_n - 1 / cont
        if n == 100:
            print(f"  excess of 1/lambda after 100 shells {excess:.6f}; b ln2 ln(lambda0/lambda) = "
                  f"{B1 * math.log(2) * math.log(1 / lam_n):.6f}")
            CHECK_CLOSE(excess / (B1 * math.log(2) * math.log(1 / lam_n)), 1.0, 0.03, "NLL excess")
            CHECK(abs(lam_n - cont) / cont < 1e-2, "100 shells agree with the flow to 1%")
# one shell as an effective flow: d(1/lambda)/d ln(Lambda/mu) = b + b^2 ln2 lambda + ...,
# so the finite step shifts the lambda^3 coefficient of beta by b^2 ln 2 (-> 0 as the step shrinks)
_lam = 1e-3
_shell = (1 / (_lam - B1 * _lam**2 * math.log(2)) - 1 / _lam) / math.log(2)
CHECK_CLOSE((_shell - B1) / _lam, B1**2 * math.log(2), 2e-3, "finite step shifts the lambda^3 coefficient by b^2 ln 2")

# ============================================================ 6.3.2
example("6.18", "Coupling dimensions")
print("coupling mass dimensions [g] = d - n(d-2)/2 - k:")
table = [(2, 0, 4, 2), (4, 0, 4, 0), (6, 0, 4, -2), (4, 2, 4, -2), (4, 0, 3, 1), (6, 0, 3, 0), (3, 0, 6, 0),
         (8, 0, 2, 2)]
for n, kk, d, want in table:
    g = float(qfd.operator_coupling_dimension(n, kk, d))
    print(f"  d = {d}, n = {n}, k = {kk}: [g] = {g:g} ({qfd.operator_relevance(n, kk, d)})")
    CHECK(g == want, "[g] for n = %d, k = %d, d = %d", n, kk, d)
    # independent: count dimensions, [phi] = (d-2)/2, [d^k phi^n] = n(d-2)/2 + k, [g] = d - that
    CHECK(g == d - (n * (d - 2) / 2 + kk), "dimension count")

example("6.19", "Fermi's constant as an irrelevant coupling")
gf = qfd.G_FERMI_GEV2
print(f"G_F = {gf:.7e} GeV^-2, [G_F] = -2;  G_F^(-1/2) = {gf ** -0.5:.1f} GeV")
for E in (0.1, 1.0, 10.0, 100.0):
    print(f"  E = {E:6g} GeV: dimensionless strength G_F E^2 = {gf * E * E:.4e}")
CHECK_CLOSE(gf**-0.5, 292.8, 1e-3, "G_F^-1/2 = 292.8 GeV")
CHECK_CLOSE(gf * 100.0**2 / (gf * 1.0**2), 1e4, 1e-12, "100x energy -> 10^4 x strength")
# the generated phi^6 of Example 6.16, seen at energy E: g6 E^2
for e_over in (0.1, 0.01):
    print(f"  generated phi^6 at E = {e_over:g} Lambda: g6 E^2 = {g6 * e_over**2:.4e}")
CHECK_CLOSE(g6 * 0.01**2, g6 * 1e-4, 1e-15, "suppression (E/Lambda)^2")

example("6.20", "phi^4 in the infrared: marginally irrelevant")
print("from lambda = 1 at mu0, flowing to mu = e^t mu0, t < 0:")
print("  t        lambda(t)     b|t| lambda(t)   irrelevant [g] = -2 for comparison: log10 e^{2t}")
for t in (-10.0, -100.0, -1000.0, -10000.0):
    lt = float(qfd.phi4_flow_numeric([t], 1.0)[0])
    print(f"  {t:7.0f}   {lt:.6e}   {B1 * abs(t) * lt:.6f}        {2 * t / math.log(10):.1f}")
    CHECK_CLOSE(lt, lam_closed(t, 1.0), 1e-8, "IR flow vs closed form")
CHECK_CLOSE(B1 * 1e4 * lam_closed(-1e4, 1.0), 1 / (1 + 1 / (B1 * 1e4)), 1e-12, "b|t|lambda -> 1")

# ============================================================ 6.4.1
example("6.21", "Flowing into the Wilson-Fisher coupling")
eps = 1.0
beta_u = lambda u: -eps * u + B1 * u**2
ustar = 1 / B1
print(f"d = 3 (eps = 1): u* = 16 pi^2/3 = {ustar:.6f}")
print("  u0      t       u(t), DOP853     closed form     (u - u*)/u*")
for u0, times in ((1.0, (-10.0, -20.0)), (500.0, (-2.0, -5.0, -10.0))):
    nums = qfd.phi4_flow_numeric(list(times), u0, beta=beta_u)
    for t, un in zip(times, nums):
        uc = 1 / (B1 / eps + (1 / u0 - B1 / eps) * math.exp(eps * t))
        print(f"  {u0:5g}  {t:5.0f}    {un:12.6f}     {uc:12.6f}    {(un - ustar) / ustar:+.4e}")
        CHECK_CLOSE(un, uc, 1e-8, "u flow vs closed form")
# approach rate: deviation shrinks by e^{eps} per e-fold
d1 = (1 / (B1 + (1 / 1.0 - B1) * math.exp(-10.0)) - ustar)
d2 = (1 / (B1 + (1 / 1.0 - B1) * math.exp(-20.0)) - ustar)
print(f"deviation ratio between t = -10 and t = -20: {d1 / d2:.2f}  (e^(10 eps) = {math.exp(10):.2f})")
x10 = B1 + (1 - B1) * math.exp(-10.0)
x20 = B1 + (1 - B1) * math.exp(-20.0)
CHECK_CLOSE(d1 / d2, math.exp(10.0) * x20 / x10, 1e-9, "deviation ratio e^{10} x(-20)/x(-10)")
CHECK(abs(d1 / d2 / math.exp(10.0) - 1) < 3e-3, "deviation decays like e^{eps t} to 0.3%")

example("6.22", "Eigenvalues at the Gaussian and Wilson-Fisher points")
for name, pt in (("Gaussian", np.array([0.0, 0.0])), ("Wilson-Fisher", qfd.phi4_wilson_fisher_point(1.0))):
    M, ev = qfd.rg_stability_matrix(lambda g: qfd.phi4_beta_epsilon(g, 1.0), pt)
    print(f"{name:14s} (r*, u*/16pi^2) = ({pt[0]:g}, {pt[1] / L16:.6f}): M = "
          f"[[{M[0, 0]:+.6f}, {M[0, 1]:+.6f}], [{M[1, 0]:+.6f}, {M[1, 1]:+.6f}]], eigenvalues {ev[0]:.6f}, {ev[1]:.6f}")
    CHECK(np.all(np.abs(qfd.phi4_beta_epsilon(pt, 1.0)) < 1e-10), "beta vanishes at the fixed point")
    us = pt[1] / L16
    # matrix by hand: [[-2 + u/16pi^2, r/16pi^2], [0, -eps + 6u/16pi^2]]
    CHECK_CLOSE(M[0, 0], -2 + us, 1e-7, "M_rr")
    CHECK_CLOSE(M[1, 1], -1 + 6 * us, 1e-7, "M_uu")
    CHECK(abs(M[0, 1]) < 1e-9 and abs(M[1, 0]) < 1e-9, "M off-diagonal vanishes")
    if name == "Wilson-Fisher":
        CHECK_CLOSE(ev[0], -(2 - 1 / 3), 1e-7, "relevant eigenvalue -(2 - eps/3)")
        CHECK_CLOSE(ev[1], 1.0, 1e-7, "irrelevant eigenvalue +eps")
    else:
        CHECK_CLOSE(ev[0], -2.0, 1e-7, "Gaussian: -2")
        CHECK_CLOSE(ev[1], -1.0, 1e-7, "Gaussian: -eps")
print(f"nu = 1/y_t = 1/(2 - eps/3) = {1 / (2 - 1 / 3):.6f}")

# ============================================================ 6.4.2
example("6.23", "Same exponent, different amplitude")
eps = 1.0
ustar = L16 * eps / 3
print("r0 = 1e-12; local exponent d ln r/d ln mu and amplitude r e^{y_t t}/r0, y_t = 5/3:")
print("  t        u0 = u*/2: slope   amplitude     u0 = 2u*: slope   amplitude")
times = [-1.0, -2.0, -5.0, -10.0, -15.0]
rows = {}
for u0 in (0.5 * ustar, 2.0 * ustar):
    sol = flow2((1e-12, u0), -15.0, eps, t_eval=times)
    r, u = sol.y
    slope = -2 + u / L16
    amp = r * np.exp((2 - eps / 3) * sol.t) / 1e-12
    rows[u0] = (slope, amp)
    # closed form r(t) = r0 e^{-(2-eps/3)t} ((c + d)/(c + d e^{eps t}))^{1/3}, c = b/eps, d = 1/u0 - c
    c, dd = B1 / eps, 1 / u0 - B1 / eps
    amp_closed = ((c + dd) / (c + dd * np.exp(eps * sol.t))) ** (1 / 3)
    for a_num, a_cl in zip(amp, amp_closed):
        CHECK_CLOSE(a_num, a_cl, 1e-8, "amplitude vs closed form")
    CHECK_CLOSE(amp_closed[-1], (ustar / u0) ** (1 / 3) * (1 + 0), 1e-6, "limit (u*/u0)^(1/3)")
for i, t in enumerate(times):
    a, b_ = rows[0.5 * ustar], rows[2.0 * ustar]
    print(f"  {t:5.0f}   {a[0][i]:+.6f}       {a[1][i]:.6f}      {b_[0][i]:+.6f}       {b_[1][i]:.6f}")
print(f"limits: slope -(2 - eps/3) = {-(2 - eps / 3):.6f}; amplitudes (u*/u0)^(1/3) = "
      f"{2 ** (1 / 3):.6f} and {0.5 ** (1 / 3):.6f}")
CHECK_CLOSE(rows[0.5 * ustar][0][-1], -5 / 3, 1e-6, "slope -> -5/3 (u0 = u*/2)")
CHECK_CLOSE(rows[2.0 * ustar][0][-1], -5 / 3, 1e-6, "slope -> -5/3 (u0 = 2u*)")

example("6.24", "nu from the flow for four starting couplings")
print("xi = 1/mu where r(mu) reaches 1, from r0 at mu0 = 1; nu = -slope of ln xi against ln r0")
r0s = np.array([1e-4, 1e-6, 1e-8, 1e-10])


def xi_of(r0, u0, eps):
    ev = lambda t, g: math.log(g[0])
    ev.terminal, ev.direction = True, 1
    sol = flow2((r0, u0), -200.0, eps, events=ev)
    return math.exp(-sol.t_events[0][0])


print("  u0/u*      xi(1e-4)      xi(1e-6)      xi(1e-8)      xi(1e-10)     nu")
nus = {}
for frac_u in (0.0, 0.5, 1.0, 2.0):
    xis = np.array([xi_of(r0, frac_u * ustar, 1.0) for r0 in r0s])
    nu = -qfd.log_log_slope(r0s[1:], xis[1:])
    nus[frac_u] = nu
    print(f"  {frac_u:5.1f}   " + "  ".join(f"{x:.6e}" for x in xis) + f"   {nu:.6f}")
    if frac_u == 0.0:
        CHECK_CLOSE(nu, 0.5, 1e-8, "Gaussian start: nu = 1/2")
        CHECK_CLOSE(xis[0], 100.0, 1e-8, "Gaussian xi = r0^(-1/2)")
    else:
        CHECK_CLOSE(nu, 0.6, 1e-4, "nu = 1/(2 - eps/3) = 0.6")
        # closed form of xi at u0 = u*: r0 xi^{y_t} = 1
        if frac_u == 1.0:
            CHECK_CLOSE(xis[2], 1e-8 ** (-0.6), 1e-8, "xi at u* = r0^(-3/5)")

example("6.25", "Above four dimensions the Gaussian point takes over")
eps = -0.5
wf = qfd.phi4_wilson_fisher_point(eps)
_, ev_g = qfd.rg_stability_matrix(lambda g: qfd.phi4_beta_epsilon(g, eps), np.array([0.0, 0.0]))
print(f"d = 4.5 (eps = -0.5): Wilson-Fisher point at u*/16pi^2 = {wf[1] / L16:.6f} (negative: unphysical)")
print(f"Gaussian eigenvalues {ev_g[0]:.6f}, {ev_g[1]:.6f}: one relevant direction (r), u irrelevant")
CHECK_CLOSE(ev_g[0], -2.0, 1e-7, "r relevant at Gaussian")
CHECK_CLOSE(ev_g[1], 0.5, 1e-7, "u irrelevant at Gaussian for eps < 0")
CHECK_CLOSE(wf[1] / L16, -1 / 6, 1e-12, "u* = 16pi^2 eps/3 < 0")
xis = np.array([xi_of(r0, 0.5 * L16, eps) for r0 in r0s])
nu45 = -qfd.log_log_slope(r0s[1:], xis[1:])
print("u0/16pi^2 = 0.5: xi = " + ", ".join(f"{x:.6e}" for x in xis) + f";  nu = {nu45:.6f}")
r0_deep = np.array([1e-16, 1e-18, 1e-20])
nu_deep = -qfd.log_log_slope(r0_deep, np.array([xi_of(r0, 0.5 * L16, eps) for r0 in r0_deep]))
print(f"closer to criticality, r0 = 1e-16 ... 1e-20: nu = {nu_deep:.6f}")
CHECK_CLOSE(nu45, 0.5, 1e-3, "mean-field nu = 1/2 above d = 4")
CHECK(abs(nu_deep - 0.5) < 0.1 * abs(nu45 - 0.5), "corrections to scaling shrink toward criticality")

# ============================================================ exercise answers
print("\n--- Exercise answers")
# Ex 6.3: residual ratio for halving -- in Example 6.2 already; print the ratio
print(f"6.3: residual ratio {ratio_cs:.4f}")
print(f"     b t = {B1 * 5:.7f}, lambda_a/lambda_b = {lam5_a / lam5_b:.5f}")
CHECK_CLOSE(B1 * 5, 0.0949886, 1e-7, "b t at t = 5")
CHECK_CLOSE(lam5_a / lam5_b, 2.04986, 1e-5, "lambda ratio")
# Ex 6.5: O(N) mass exponent (N+2)/(N+8)
for n in (1, 4):
    gm_over_beta = ((n + 2) / 3) / ((n + 8) / 3)
    print(f"6.5: N = {n}: m^2 proportional to lambda^{gm_over_beta:.4f}")
    lam_t = lam_closed(30.0, 1.0, b=(n + 8) / (3 * L16))
    integral = quad(lambda s: (n + 2) / 3 * lam_closed(s, 1.0, b=(n + 8) / (3 * L16)) / L16, 0.0, 30.0)
    CHECK_CLOSE(math.exp(integral), lam_t ** gm_over_beta, 1e-10, "O(N) running mass exponent")
# Ex 6.7: lambda0 = 0.1
t01 = qfd.phi4_landau_pole(0.1)
print(f"6.7: lambda0 = 0.1: t_L = {t01:.3f}, log10(mu_L/mu0) = {t01 / math.log(10):.1f}")
CHECK_CLOSE(t01, 526.379, 1e-6, "t_L(0.1) = 526.379")
CHECK_CLOSE(t01 / math.log(10), 228.6, 2e-4, "10^228.6")
# Ex 6.9: N = 4 Landau pole from lambda0 = 1
t4 = 1 / float(qfd.phi4_beta_one_loop(1.0, n_components=4))
print(f"6.9: N = 4, lambda0 = 1: t_L = 4 pi^2 = {t4:.4f}")
CHECK_CLOSE(t4, 4 * math.pi**2, 1e-12, "t_L = 4 pi^2")
print(f"     mu_L/mu0 = {math.exp(t4):.2e}")
CHECK_CLOSE(math.exp(t4) / 1.4e17, 1.0, 0.02, "mu_L/mu0 = 1.4e17")
CHECK_CLOSE(float(qfd.phi4_flow_numeric([0.999 * t4], 1.0, beta=lambda x: qfd.phi4_beta_one_loop(x, 4))[0]),
            1000.0, 1e-6, "N = 4 flow reaches 1000 at 0.999 t_L")
# Ex 6.11: scale variation mu in [q/2, 2q] for lambda(q) = 0.6
lq = 0.6
vals = []
for f in (0.5, 1.0, 2.0):
    lm = lam_closed(math.log(f), lq)              # lambda at mu = f q
    vals.append(lm + B1 * lm**2 * math.log(1 / f))
spread = max(vals) - min(vals)
print(f"6.11: Gamma4 with mu = q/2, q, 2q: " + ", ".join(f"{x:.7f}" for x in vals) + f"; spread {spread:.3e}")
shift = B1**2 * lq**3 * math.log(2) ** 2
print(f"      shift predicted for mu = q/2 and 2q: -b^2 lambda^3 ln^2 2 = {-shift:.3e}")
CHECK_CLOSE((vals[0] - lq) / -shift, 1.0, 0.03, "mu = q/2 shift")
CHECK_CLOSE((vals[2] - lq) / -shift, 1.0, 0.03, "mu = 2q shift")
# Ex 6.12: MS-bar vs MOM below threshold
print(f"6.12: MOM coupling frozen at {lam_frozen:.6f}; MS-bar one loop at q = 0.01 (mu from 1000): "
      f"{lam_closed(math.log(1e-5), 0.5):.6f}")
# Ex 6.14: two-loop implicit solution, printed in Example 6.12
print(f"6.14: implicit two-loop t(lambda = {at_pole:.4f}) = {t_two_loop(at_pole):.6f}")
# Ex 6.15: Higgs with Lambda = 10 TeV
L10 = math.log(1e4 / v)
print(f"6.15: Lambda = 10 TeV: lambda_max = {4 * math.pi**2 / L10:.4f}, m_H max = "
      f"{v * math.sqrt(4 * math.pi**2 / L10 / 3):.1f} GeV")
# Ex 6.17: massive shell
for mm in (0.1, 10.0):
    shell_m = shell(lambda kk, mm=mm: 1 / (kk * kk + mm * mm) ** 2)
    closed_m = (math.log((LAM**2 + mm**2) / (lo**2 + mm**2)) + mm**2 / (LAM**2 + mm**2)
                - mm**2 / (lo**2 + mm**2)) / L16
    print(f"6.17: m = {mm:g} Lambda: shell bubble = {shell_m:.6e} (massless {I[2]:.6e}, ratio {shell_m / I[2]:.4e})")
    CHECK_CLOSE(shell_m, closed_m, 1e-10, "massive shell bubble closed form")
CHECK_CLOSE(shell(lambda kk: 1 / (kk * kk + 100.0) ** 2) / I[2] / ((15 / 64) / (1e4 * math.log(2))), 1.0, 3e-2,
            "heavy mass: shell ~ (Lambda^4 - lo^4)/(4 m^4)/(8pi^2) / I2")
# Ex 6.18: the cutoff's inhomogeneous term shifts r* but not the eigenvalues
beta_cut = lambda g: np.array([(-2 + g[1] / L16) * g[0] - g[1] / L16, -g[1] + B1 * g[1] ** 2])
pt_cut = np.array([-(1 / 3) / (2 - 1 / 3), L16 / 3])
_, ev_cut = qfd.rg_stability_matrix(beta_cut, pt_cut)
print(f"6.18: with the cutoff term, r* = {pt_cut[0]:.6f}, eigenvalues {ev_cut[0]:.6f}, {ev_cut[1]:.6f}")
CHECK(np.all(np.abs(beta_cut(pt_cut)) < 1e-12), "shifted fixed point")
CHECK_CLOSE(ev_cut[0], -5 / 3, 1e-7, "y_t unchanged by the shift")
CHECK_CLOSE(ev_cut[1], 1.0, 1e-7, "omega unchanged by the shift")
# Ex 6.19: critical dimensions
for n in (3, 4, 6):
    dc = 2 * n / (n - 2)
    print(f"6.19: phi^{n} marginal at d_c = {dc:g}")
    CHECK(float(qfd.operator_coupling_dimension(n, 0, dc)) == 0.0, "d_c")
# Ex 6.20: a few more classifications
for n, kk, d, want in ((4, 2, 3, -1), (8, 0, 2, 2), (100, 0, 2, 2)):
    g = float(qfd.operator_coupling_dimension(n, kk, d))
    print(f"6.20: d = {d}, n = {n}, k = {kk}: [g] = {g:g} ({qfd.operator_relevance(n, kk, d)})")
    CHECK(g == want, "6.20 classification")
# Ex 6.21: energy where G_F E^2 = 1%
e1 = math.sqrt(0.01 / qfd.G_FERMI_GEV2)
print(f"6.21: G_F E^2 = 0.01 at E = {e1:.1f} GeV")
CHECK_CLOSE(e1, 0.1 * qfd.G_FERMI_GEV2 ** -0.5, 1e-12, "E = 0.1 G_F^-1/2")
mw = 80.4                                          # GeV, the W mass (approximate)
g_weak = 2 * mw / v
print(f"      W propagator correction (E/M_W)^2 at that energy = {(e1 / mw) ** 2:.3f}; g = 2 M_W/v = {g_weak:.3f}")
CHECK_CLOSE((e1 / mw) ** 2, 0.133, 0.01, "13% correction")
CHECK_CLOSE(g_weak, 0.65, 0.01, "g = 0.65")
# Ex 6.22: u flow at t = -5 from u0 = 1
lam_ir = float(qfd.phi4_flow_numeric([-5.0], 1.0, beta=lambda x: -x + B1 * x**2)[0])
x5 = B1 + (1 - B1) * math.exp(-5.0)
print(f"6.22: eps = 1, u0 = 1, t = -5: u = {lam_ir:.3f} (closed form {1 / x5:.3f}), u* = {1 / B1:.3f}")
CHECK_CLOSE(lam_ir, 1 / x5, 1e-8, "u(-5)")
CHECK_CLOSE(1 / x5, 39.051, 1e-4, "39.051")
# Ex 6.24: O(N) Wilson-Fisher: y_t = 2 - (N+2) eps/(N+8)
for n in (1, 2, 3, 4):
    bn = (n + 8) / (3 * L16)
    us = 1 / bn
    beta_n = lambda g, n=n, bn=bn: np.array([(-2 + (n + 2) / 3 * g[1] / L16) * g[0], -g[1] + bn * g[1] ** 2])
    _, evn = qfd.rg_stability_matrix(beta_n, np.array([0.0, us]))
    yt = 2 - (n + 2) / (n + 8)
    print(f"6.24: N = {n}: u* = {us:.4f}, y_t = {-evn[0]:.6f}, nu = 1/y_t = {1 / -evn[0]:.6f}")
    CHECK_CLOSE(-evn[0], yt, 1e-7, "O(N) y_t")
# Ex 6.26: amplitude ratio of xi for u0 = u*/2 and 2u*: ((u*/u0)^(1/3))^(-nu)... xi = (A r0)^(-nu)
nu1, eta1 = qfd.epsilon_expansion_exponents(1.0, 1, order=1)
print(f"6.26: O(eps) nu = 1/2 + eps/12 = {nu1:.4f}; 1/(2 - eps/3) = {1 / (2 - 1 / 3):.4f}")
CHECK_CLOSE(nu1, 0.5 + 1 / 12, 1e-12, "O(eps) nu")
CHECK_CLOSE(nu1, 0.5833, 1e-4, "0.5833")
print(f"6.26: nu at eps = 1 from the flow: u0 = u*/2 {nus[0.5]:.6f}, u0 = 2u* {nus[2.0]:.6f}")

# Ex 6.27: d = 4 (eps = 0): xi ~ r0^(-1/2) with a logarithmic correction
print("6.27: eps = 0, u0 = 1:")
for r0 in (1e-10, 1e-20, 1e-40):
    xi_num = xi_of(r0, 1.0, 0.0)
    # closed form: r(tau) = r0 e^{2 tau} (lambda(-tau)/lambda0)^(1/3) = 1, tau = ln xi
    ftau = lambda tau: math.log(r0) + 2 * tau + math.log(lam_closed(-tau, 1.0)) / 3
    tau = optimize.brentq(ftau, 0.0, 200.0, xtol=1e-14)
    eff = math.log(xi_num) / -math.log(r0)
    print(f"      r0 = {r0:.0e}: xi = {xi_num:.6e} (closed form {math.exp(tau):.6e}), "
          f"ln xi / ln(1/r0) = {eff:.6f}")
    CHECK_CLOSE(xi_num / math.exp(tau), 1.0, 1e-8, "d = 4 xi vs closed form")

sys.exit(book_finish(6))
