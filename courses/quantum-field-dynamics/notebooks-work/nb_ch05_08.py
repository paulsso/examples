"""Notebooks for Chapters 5-8."""

CH5 = {
    "num": 5, "slug": "phi4-renormalization", "title": "Renormalization of φ⁴ Theory",
    "anchor": "chapter-5--renormalization-of-φ⁴-theory",
    "intro": """
Renormalization trades the divergent bare coupling for a coupling defined
by a measurement. This notebook plots the MS-bar finite part of the
one-loop bubble and the renormalized four-point vertex, measures the β
function from the momentum dependence of the vertex (and sees heavy
particles decouple below the mass), and checks scheme independence: two
schemes give two couplings, but the same prediction up to the order not
computed.
""",
    "pairs": [
        ("""
## The renormalized bubble and the one-loop vertex

After MS-bar subtraction the bubble is
B̄(p²) = −(1/16π²)∫₀¹dx ln[(m² + x(1−x)p²)/μ²]. The left panel shows
16π²B̄ for three renormalization scales μ, with the closed form −J(p²) for
μ = m on top. Changing μ shifts the curve by a constant, ln(μ²/m²). At
large p² it falls like −ln(p²/μ²). On the right, the 1PI vertex at the
symmetric point, Γ⁽⁴⁾ = λ − (3λ²/2)B̄(q²), grows logarithmically with q: the
effective quartic coupling depends on the scale at which it is measured.
""", r"""
m = 1.0
p2 = np.geomspace(1e-2, 1e6, 80)
r = np.sqrt(1 + 4 * m**2 / p2)
J = -2 + r * np.log((r + 1) / (r - 1))

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for mu in (1.0, 10.0, 100.0):
    ax[0].semilogx(p2, 16 * np.pi**2 * qfd.phi4_bubble_msbar(p2, m, mu), label=f"μ = {mu:g} m")
ax[0].semilogx(p2, -J, "k:", lw=2, label="−J(p²), closed form (μ = m)")
ax[0].set(xlabel="p²/m²", ylabel="16π² B̄(p²)", title="MS-bar finite part of the bubble")
ax[0].legend()
q = np.geomspace(0.1, 1e4, 80)
for lam in (0.25, 0.5, 1.0):
    ax[1].semilogx(q, qfd.phi4_symmetric_vertex(q, lam), label=f"λ(μ = m) = {lam}")
ax[1].set(xlabel="q/m", ylabel="Γ⁽⁴⁾(s = t = u = q²)", title="one-loop vertex at the symmetric point")
ax[1].legend()
plt.tight_layout()
plt.show()
print(f"16 pi^2 Bbar at p^2 = 100: {16 * np.pi**2 * qfd.phi4_bubble_msbar(100.0):.8f}")
"""),
        ("""
## The β function measured from an amplitude

The slope q dΓ⁽⁴⁾/dq is the β function of the momentum-subtraction
coupling. `phi4_mom_beta` gives it as a Feynman-parameter integral, and the
dots are finite differences of the vertex itself. Far above the mass the
slope is 3λ²/(16π²), the universal one-loop coefficient. Below the mass it
falls like (3λ²/16π²)q²/(6m²): heavy particles decouple, and the coupling
stops running. Comparing Γ⁽⁴⁾ at q = 1000 and 2000 gives the coefficient
from two amplitudes.
""", r"""
lam = 0.5
b = 3 / (16 * np.pi**2)
q = np.geomspace(0.01, 1e4, 100)
slope = qfd.phi4_mom_beta(lam, q) / lam**2
qs = np.geomspace(0.1, 1e3, 13)
h = 1e-3
fd = (qfd.phi4_symmetric_vertex(qs * np.exp(h), lam) - qfd.phi4_symmetric_vertex(qs * np.exp(-h), lam)) / (2 * h)
g1, g2 = qfd.phi4_symmetric_vertex(1000.0, lam), qfd.phi4_symmetric_vertex(2000.0, lam)
print(f"[Gamma4(2000) - Gamma4(1000)] / (lambda^2 ln 2) = {(g2 - g1) / (lam**2 * np.log(2)):.8f}; "
      f"3/(16 pi^2) = {b:.8f}")

plt.figure(figsize=(7, 4.5))
plt.loglog(q, slope, label="q dΓ⁽⁴⁾/dq / λ², Feynman-parameter integral")
plt.loglog(qs, fd / lam**2, "o", label="finite difference of Γ⁽⁴⁾")
plt.axhline(b, color="k", ls="--", lw=0.8, label="3/(16π²)")
plt.loglog(q[q < 3], b * q[q < 3] ** 2 / 6, ":", label="(3/16π²) q²/(6m²)")
plt.xlabel("q/m")
plt.title("MOM β function: running above m, decoupling below")
plt.legend()
plt.show()
"""),
        ("""
## Scheme independence

Take a measured λ_MOM at q_ref = 10m, convert it to MS-bar at μ = 10m with
`phi4_msbar_from_mom`, and predict Γ⁽⁴⁾ at Q = 1000m in both schemes. The
two couplings differ at O(λ²), slope 2 on the log-log plot. The two
predictions differ only at O(λ³), slope 3: the scheme dependence is pushed
into the order that was not computed.
""", r"""
q_ref, Q, m = 10.0, 1000.0, 1.0
lams = np.geomspace(0.02, 0.8, 15)
pred_mom = qfd.phi4_mom_prediction(lams, q_ref, Q, m)    # one-loop running in the MOM scheme
lam_ms = qfd.phi4_msbar_from_mom(lams, q_ref, m, q_ref)
pred_ms = qfd.phi4_symmetric_vertex(Q, lam_ms, m, q_ref)
coupling_gap = np.abs(lam_ms - lams)
prediction_gap = np.abs(pred_ms - pred_mom)
print(f"slopes: couplings {qfd.log_log_slope(lams, coupling_gap):.3f}, "
      f"predictions {qfd.log_log_slope(lams, prediction_gap):.3f}")
lm = 0.5
print(f"lambda_MOM = {lm}: lambda_MSbar(10) = {qfd.phi4_msbar_from_mom(lm, q_ref, m, q_ref):.8f}")

plt.figure(figsize=(7, 4.5))
plt.loglog(lams, coupling_gap, "o-", label="|λ_MS-bar − λ_MOM| at μ = q_ref")
plt.loglog(lams, prediction_gap, "s-", label="|Γ⁽⁴⁾(Q): MS-bar − MOM|")
plt.loglog(lams, coupling_gap[-1] * (lams / lams[-1]) ** 2, ":", color="0.5", label="∝ λ²")
plt.loglog(lams, prediction_gap[-1] * (lams / lams[-1]) ** 3, "--", color="0.5", label="∝ λ³")
plt.gca().tick_params(axis="x", which="minor", labelbottom=False)
plt.xlabel("λ_MOM(q_ref)")
plt.title("two schemes, one prediction")
plt.legend()
plt.show()
"""),
        ("""
## Try this

- Exercise 3: for N real fields the one-loop coefficient is
  (N + 8)/(3·16π²). Evaluate it for N = 4, the Higgs doublet.
- Change `m` in the β-function cell (or pass `m=` to `phi4_mom_beta`):
  where does the coupling start to run?
- Exercise 2: 16π²B̄ at p² = 4m² with μ = m.
- Move `q_ref` and `Q` in the scheme cell: is the λ³ scaling always there?
""", r"""
for N in (1, 2, 3, 4):
    print(f"N = {N}: beta/lambda^2 = {float(qfd.phi4_beta_one_loop(1.0, n_components=N)):.6f}")
print(f"16 pi^2 Bbar(4 m^2) = {16 * np.pi**2 * qfd.phi4_bubble_msbar(4.0):.5f}")
for mass in (0.1, 1.0, 10.0):
    print(f"m = {mass:5}: q dGamma4/dq / (3 lambda^2/16 pi^2) at q = 1:",
          f"{qfd.phi4_mom_beta(0.5, 1.0, m=mass) / (3 * 0.25 / (16 * np.pi**2)):.4f}")
"""),
    ],
}

CH6 = {
    "num": 6, "slug": "renormalization-group", "title": "The Renormalization Group",
    "anchor": "chapter-6--the-renormalization-group",
    "intro": """
The renormalization group turns the scale dependence of couplings into a
flow. This notebook integrates the one-loop flow of λφ⁴/4! numerically and
against the closed form, finds the Landau pole, compares one- and two-loop
running, shows how RG improvement resums the large logarithms of a
fixed-order vertex, and draws the flow of (m²/μ², λ) in d = 4 − ε with its
Gaussian and Wilson–Fisher fixed points.
""",
    "pairs": [
        ("""
## Running to the Landau pole

λ(μ) = λ₀/(1 − (3λ₀/16π²) ln(μ/μ₀)) blows up at t_L = 16π²/(3λ₀). The
left panel shows the closed form (lines) and an adaptive Runge–Kutta
integration of dλ/dt = 3λ²/16π² (dots) for three starting couplings, with
their poles. On the right, the two-loop β function
3λ²/(16π²) − (17/3)λ³/(16π²)² flows from λ₀ = 1 to its own zero at
9·16π²/17 instead of a pole. Two truncations that disagree this badly
say only that neither can be trusted near the pole.
""", r"""
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for lam0, c in ((0.5, "C0"), (1.0, "C1"), (2.0, "C2")):
    tL = qfd.phi4_landau_pole(lam0)
    t = np.linspace(0, 0.995 * tL, 400)
    ax[0].semilogy(t, qfd.phi4_running_coupling(t, lam0), color=c, label=f"λ₀ = {lam0}, t_L = {tL:.2f}")
    tn = np.linspace(0, 0.99 * tL, 12)
    ax[0].semilogy(tn, qfd.phi4_flow_numeric(tn, lam0), "o", ms=4, color=c)
    ax[0].axvline(tL, color=c, ls=":")
ax[0].set(xlabel="t = ln(μ/μ₀)", ylabel="λ(μ)", title="one loop: closed form and RK (dots)")
ax[0].legend()

tL = qfd.phi4_landau_pole(1.0)
t = np.linspace(0, 1.4 * tL, 400)
two = qfd.phi4_flow_numeric(t, 1.0, beta=qfd.phi4_beta_two_loop)
one = qfd.phi4_running_coupling(t[t < 0.998 * tL], 1.0)
ax[1].semilogy(t[t < 0.998 * tL], one, label="one loop")
ax[1].semilogy(t, two, label="two loops")
ax[1].axhline(9 * 16 * np.pi**2 / 17, color="k", ls="--", lw=0.8, label="two-loop zero 9·16π²/17")
ax[1].axvline(tL, color="0.6", ls=":")
ax[1].set(xlabel="t = ln(μ/μ₀)", title="λ₀ = 1: one loop against two")
ax[1].legend()
plt.tight_layout()
plt.show()
print(f"Landau pole for lambda0 = 1: ln(mu_L/mu0) = {tL:.6f}; two-loop lambda there = "
      f"{qfd.phi4_flow_numeric([tL], 1.0, beta=qfd.phi4_beta_two_loop)[0]:.4f}")
"""),
        ("""
## RG improvement

The massless one-loop vertex in terms of the coupling at μ is
λ(μ) + (3λ(μ)²/16π²) ln(q/μ): fixed order keeps the first two terms of the
geometric series of leading logarithms. The running coupling λ(q) sums
the whole series. On the left the two part ways once (3λ/16π²) ln(q/μ) is
no longer small. On the right, the scale μ is varied at fixed q: the
coupling λ(μ) moves a lot, but the fixed-order vertex computed with it
moves much less. Its residual μ dependence is the O(λ³) term nobody
computed. That is the Callan–Symanzik equation at work.
""", r"""
logs = np.linspace(0, 50, 200)
lam_mu = 1.0
fixed = qfd.phi4_fixed_order_vertex(np.exp(logs), lam_mu)
improved = qfd.phi4_running_coupling(logs, lam_mu)
print(f"ln(q/mu) = 40: fixed order {qfd.phi4_fixed_order_vertex(np.exp(40.0), 1.0):.6f}, "
      f"RG-improved {qfd.phi4_running_coupling(40.0, 1.0):.6f}")

lam0, q_log = 0.5, 20.0
t = np.linspace(0, q_log, 100)                       # ln(mu/mu0), with q = e^20 mu0
lam_t = qfd.phi4_running_coupling(t, lam0)
vertex = qfd.phi4_fixed_order_vertex(np.exp(q_log - t), lam_t)

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].plot(logs, fixed, label="fixed order: λ + (3λ²/16π²) ln(q/μ)")
ax[0].plot(logs, improved, label="RG-improved: λ(q)")
ax[0].set(xlabel="ln(q/μ)", ylabel="Γ⁽⁴⁾(q)", title="λ(μ) = 1")
ax[0].legend()
ax[1].plot(t, lam_t, label="λ(μ)")
ax[1].plot(t, vertex, label="fixed-order Γ⁽⁴⁾(q) with λ(μ)")
ax[1].set(xlabel="ln(μ/μ₀)", title="q = e²⁰ μ₀: the prediction moves much less than λ(μ)")
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## Fixed points in d = 4 − ε

With dimensionless couplings r = m²/μ² and u = λμ^{−ε}, the one-loop flow
is μ dr/dμ = (−2 + u/16π²)r and μ du/dμ = −εu + 3u²/(16π²). The stream
plot shows the flow towards the infrared (decreasing μ) for ε = 1. The
Gaussian point at the origin is unstable in both directions. The
Wilson–Fisher point at u* = 16π²ε/3 attracts along u and repels along r:
one relevant direction, the temperature. `rg_stability_matrix` linearizes
the flow there. Below, the classification of operators by the mass
dimension of their couplings.
""", r"""
eps = 1.0
r = np.linspace(-0.6, 0.6, 40)
g = np.linspace(-0.12, 0.6, 40)                     # g = u/(16π²)
R, Gm = np.meshgrid(r, g)
beta_r, beta_u = qfd.phi4_beta_epsilon((R, Gm * 16 * np.pi**2), eps)
wf = qfd.phi4_wilson_fisher_point(eps)
matrix, eigenvalues = qfd.rg_stability_matrix(lambda c: qfd.phi4_beta_epsilon(c, eps), wf)
print(f"Wilson-Fisher point: u*/(16 pi^2) = {wf[1] / (16 * np.pi**2):.6f}; stability eigenvalues {eigenvalues}")

plt.figure(figsize=(6.5, 5))
plt.streamplot(r, g, -beta_r, -beta_u / (16 * np.pi**2), density=1.3, color="0.4", linewidth=0.8)
plt.plot(0, 0, "ko", ms=8, label="Gaussian")
plt.plot(wf[0], wf[1] / (16 * np.pi**2), "r*", ms=14, label="Wilson–Fisher")
plt.xlabel("r = m²/μ²")
plt.ylabel("u/(16π²)")
plt.title(f"infrared flow, d = 4 − ε, ε = {eps}")
plt.legend(loc="lower left")
plt.show()

print("d   φ^2         φ^4         φ^6         (∂φ)²φ²")
for d in (2, 3, 4, 6):
    row = [qfd.operator_relevance(2, 0, d), qfd.operator_relevance(4, 0, d),
           qfd.operator_relevance(6, 0, d), qfd.operator_relevance(4, 2, d)]
    print(f"{d}   " + "  ".join(f"{x:10s}" for x in row))
"""),
        ("""
## Try this

- Exercise 1: where is the one-loop Landau pole for λ₀ = 0.1? Express it as
  log₁₀(μ_L/μ₀).
- Exercise 3: in d = 3 (ε = 1) start from u = 1 at μ₀ and flow five
  e-folds into the infrared. The cell integrates the flow numerically to
  t = −5 (negative RG times run toward the infrared) and compares with the
  closed form. Raise `steps` to see u approach u*.
- Set `eps = -0.5` (d > 4) in the fixed-point cell: where does the
  Wilson–Fisher point go, and which fixed point now controls the infrared?
""", r"""
print(f"lambda0 = 0.1: log10(mu_L/mu0) = {qfd.phi4_landau_pole(0.1) / np.log(10):.1f}")
eps, b, u0, steps = 1.0, 3 / (16 * np.pi**2), 1.0, 5.0
beta_u = lambda u: -eps * u + b * u**2              # mu du/dmu in d = 4 - eps
u_numeric = qfd.phi4_flow_numeric([-steps], u0, beta=beta_u)[0]
u_closed = 1 / (b / eps + (1 / u0 - b / eps) * np.exp(-eps * steps))
print(f"u after {steps} e-folds: numeric {u_numeric:.3f}, closed form {u_closed:.3f}, "
      f"u* = {qfd.phi4_wilson_fisher_point(eps)[1]:.3f}")
"""),
    ],
}

CH7 = {
    "num": 7, "slug": "critical-phenomena", "title": "Critical Phenomena and Universality",
    "anchor": "chapter-7--critical-phenomena-and-universality",
    "intro": """
Near a critical point the Ising model is a Euclidean φ⁴ theory, and its
exponents come out of an RG fixed point. Here you compare mean field with
Onsager's exact square-lattice solution and fit the exponent β from each,
iterate real-space RG maps (exact decimation in 1D, Migdal–Kadanoff in
2D) as cobweb diagrams, and plot the ε-expansion of ν and η against the 3D
values. Sampling the 2D model by Monte Carlo is done in
[computational-physics, Chapter 10](../../computational-physics/THEORY.md#chapter-10--the-2d-ising-model).
""",
    "pairs": [
        ("""
## Mean field against Onsager

The Curie–Weiss magnetization solves m = tanh(zJm/T) and vanishes at
T_c = zJ = 4 on the square lattice. Yang's exact
M = (1 − sinh⁻⁴(2J/T))^{1/8} vanishes at Onsager's T_c = 2/ln(1 + √2) =
2.269. On the right, both are plotted against the reduced temperature
−t = (T_c − T)/T_c on log-log axes, and `log_log_slope` fits the exponent
β from the curves: ½ for mean field, 1/8 for the 2D Ising model.
""", r"""
Tc = qfd.onsager_tc()
T = np.linspace(0.5, 5, 400)
t = np.geomspace(1e-6, 1e-2, 40)
fit = t < 1e-4
m_mf = qfd.curie_weiss_magnetization(4 * (1 - t))
M_2d = qfd.onsager_magnetization(Tc * (1 - t))
print(f"Onsager T_c = {Tc:.7f}; sinh(2/T_c) = {np.sinh(2 / Tc):.15f}")
print(f"fitted beta: mean field {qfd.log_log_slope(t[fit], m_mf[fit]):.5f}, "
      f"2D Ising {qfd.log_log_slope(t[fit], M_2d[fit]):.5f}")

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].plot(T, qfd.curie_weiss_magnetization(T), label="mean field (Curie–Weiss)")
ax[0].plot(T, qfd.onsager_magnetization(T), label="exact (Onsager–Yang)")
ax[0].axvline(4, color="C0", ls=":")
ax[0].axvline(Tc, color="C1", ls=":")
ax[0].set(xlabel="T (J/k_B)", ylabel="magnetization per spin", title="square-lattice Ising model")
ax[0].legend()
ax[1].loglog(t, m_mf, label="mean field")
ax[1].loglog(t, M_2d, label="2D Ising")
ax[1].loglog(t, np.sqrt(3 * t), ":", color="0.5", label="√(3|t|)")
ax[1].set(xlabel="−t = (T_c − T)/T_c", title="order parameter near T_c")
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## Real-space RG: decimation and Migdal–Kadanoff

Summing over every second spin of an Ising chain is exact:
tanh K' = tanh² K. The cobweb on the left iterates it from K = 1: the
coupling flows to zero, and there is no finite-temperature fixed point.
The partition function obeys Z_N(K) = A^{N/2} Z_{N/2}(K'), checked here
against a sum over all 256 states of an 8-spin ring. On the right, the
Migdal–Kadanoff map K' = ½ ln cosh 4K of the square lattice has an unstable
fixed point K*: couplings just below flow to the disordered phase, just
above to the ordered one. Its location brackets Onsager's K_c with the
other ordering of the two steps, and neither is quantitative.
""", r"""
def cobweb(ax, f, k0, steps, kmax, color):
    k = np.linspace(1e-3, kmax, 300)
    ax.plot(k, f(k), "k")
    ax.plot(k, k, ":", color="0.5")
    x = k0
    for _ in range(steps):
        y = float(f(x))
        ax.plot([x, x], [x, y], color=color, lw=0.9)
        ax.plot([x, y], [y, y], color=color, lw=0.9)
        x = y

decimate = lambda k: qfd.decimate_chain(k)[0]
kp, A = qfd.decimate_chain(1.0)
print(f"K = 1: K' = {kp:.8f}; Z_8(K) = {qfd.ising_ring_partition_brute(8, 1.0):.6f}, "
      f"A^4 Z_4(K') = {A**4 * qfd.ising_ring_partition(4, kp):.6f}")
flow = [1.0]
for _ in range(5):
    flow.append(float(decimate(flow[-1])))
print("1D flow:", " -> ".join(f"{k:.4f}" for k in flow))

mk = lambda k: qfd.migdal_kadanoff_2d(k, True)
k_star, nu = qfd.rg_fixed_point_1d(mk, (0.1, 1.0))
k_dual, nu_dual = qfd.rg_fixed_point_1d(lambda k: qfd.migdal_kadanoff_2d(k, False), (0.1, 2.0))
Kc = 1 / qfd.onsager_tc()
print(f"Migdal-Kadanoff: K* = {k_star:.6f} (T_c = {1 / k_star:.4f}), nu = {nu:.4f}; "
      f"decimate-first K* = {k_dual:.6f} (T_c = {1 / k_dual:.4f}); Onsager K_c = {Kc:.6f}")

fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
cobweb(ax[0], decimate, 1.0, 6, 1.1, "C3")
ax[0].set(xlabel="K", ylabel="K'", title="1D decimation: tanh K' = tanh² K")
cobweb(ax[1], mk, k_star - 0.01, 6, 0.6, "C0")
cobweb(ax[1], mk, k_star + 0.01, 4, 0.6, "C3")
ax[1].axvline(k_star, color="C2", ls="--", label=f"K* = {k_star:.4f}")
ax[1].axvline(Kc, color="C1", ls=":", label=f"Onsager K_c = {Kc:.4f}")
ax[1].set(xlabel="K", ylabel="K'", title="2D Migdal–Kadanoff: K' = ½ ln cosh 4K", ylim=(0, 0.6))
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## Universality: the ε-expansion

At the Wilson–Fisher point of d = 4 − ε, ν = ½ + (N+2)ε/(4(N+8)) + O(ε²)
and η = (N+2)ε²/(2(N+8)²). The lines show both orders for N = 1, 2, 3
(Ising, XY, Heisenberg); the markers at ε = 1 are the 3D values quoted in
THEORY.md (Ising from Pelissetto and Vicari 2002; XY from Exercise 3). The
dots are ν = 1/y_t from the eigenvalue of Chapter 6's stability matrix,
computed numerically at each ε: they follow the one-loop line at small ε.
""", r"""
eps = np.linspace(0, 1.5, 100)
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for N, c in ((1, "C0"), (2, "C1"), (3, "C2")):
    nu1, _ = qfd.epsilon_expansion_exponents(eps, N, order=1)
    nu2, eta2 = qfd.epsilon_expansion_exponents(eps, N, order=2)
    ax[0].plot(eps, nu1, ":", color=c)
    ax[0].plot(eps, nu2, "-", color=c, label=f"N = {N}")
    ax[1].plot(eps, eta2, "-", color=c, label=f"N = {N}")
e_dots = np.linspace(0.05, 1.5, 10)
nu_matrix = [-1 / qfd.rg_stability_matrix(lambda g: qfd.phi4_beta_epsilon(g, e),
                                          qfd.phi4_wilson_fisher_point(e))[1][0] for e in e_dots]
ax[0].plot(e_dots, nu_matrix, "o", color="C0", ms=4, label="1/y_t, stability matrix (N = 1)")
ax[0].plot([1], [0.6301], "k*", ms=12, label="3D Ising")
ax[0].plot([1], [0.672], "kD", ms=6, label="3D XY")
ax[0].axhline(0.5, color="0.6", lw=0.8)
ax[0].set(xlabel="ε = 4 − d", ylabel="ν", title="ν: O(ε) dotted, O(ε²) solid")
ax[0].legend(fontsize=8)
ax[1].plot([1], [0.0364], "k*", ms=12, label="3D Ising")
ax[1].plot([1], [0.038], "kD", ms=6, label="3D XY")
ax[1].set(xlabel="ε = 4 − d", ylabel="η", title="η to O(ε²)")
ax[1].legend()
plt.tight_layout()
plt.show()
nu, eta = qfd.epsilon_expansion_exponents(1.0, 1)
print(f"epsilon = 1, N = 1: nu = {qfd.epsilon_expansion_exponents(1.0, 1, order=1)[0]:.6f} (O(eps)), "
      f"{nu:.6f} (O(eps^2)); eta = {eta:.6f}")
"""),
        ("""
## Try this

- Exercise 1: a chain at K = 2 has what correlation length, and how many
  exact decimations bring it below one lattice spacing? The cell counts
  them.
- Exercise 2: mean field on the simple cubic lattice (z = 6) against the
  Monte Carlo T_c = 4.5115. Change `z` in `curie_weiss_magnetization` and
  find where m vanishes.
- Exercise 3: change `N` below to 2 and compare with ν ≈ 0.672.
""", r"""
K = 2.0
xi = float(qfd.ising_chain_xi_closed_form(K))
steps = 0
while xi >= 1:
    K = float(qfd.decimate_chain(K)[0])
    xi = float(qfd.ising_chain_xi_closed_form(K))
    steps += 1
print(f"xi(K = 2) = {float(qfd.ising_chain_xi_closed_form(2.0)):.3f}; below one spacing after {steps} decimations")
print(f"m(T = 5.99, z = 6) = {qfd.curie_weiss_magnetization(5.99, z=6):.4f}, m(T = 6.01) = "
      f"{qfd.curie_weiss_magnetization(6.01, z=6):.4f}; ratio to Monte Carlo 6/4.5115 = {6 / 4.5115:.3f}")
N = 2
print(f"N = {N}, eps = 1: (nu, eta) =", tuple(round(v, 4) for v in qfd.epsilon_expansion_exponents(1.0, N)))
"""),
    ],
}

CH8 = {
    "num": 8, "slug": "effective-potential", "title": "The Effective Potential and Symmetry Breaking",
    "anchor": "chapter-8--the-effective-potential-and-symmetry-breaking",
    "intro": """
The effective potential decides whether a symmetry is broken once
fluctuations are included. This notebook plots the one-loop
Coleman–Weinberg term (and its imaginary part where m²(φ) < 0), breaks the
symmetry of massless scalar QED radiatively and measures the scalar-to-vector
mass ratio, finds the Goldstone direction as a zero eigenvalue of the
Hessian, and compares the exact, convex effective action of a
zero-dimensional double well with the non-convex loop expansion.
""",
    "pairs": [
        ("""
## The one-loop Coleman–Weinberg term

One real bosonic degree of freedom with field-dependent mass² m² adds
V₁ = m⁴/(64π²)[ln(m²/μ²) − c] in MS-bar, with c = 3/2 for scalars and 5/6 for
gauge bosons. Where m² < 0 the logarithm is complex, with
|Im V₁| = m⁴/(64π): half the decay rate of an unstable homogeneous state,
not a correction to an energy. The third m²-derivative, 1/(32π²m²), is
regulator independent; the cell checks it by finite differences.
""", r"""
m2 = np.linspace(-1.0, 2.0, 401)
fig, ax = plt.subplots(figsize=(7, 4.5))
for c, label in ((1.5, "scalar, c = 3/2"), (5 / 6, "gauge boson, c = 5/6")):
    ax.plot(m2, np.real(qfd.cw_one_loop(m2, c=c)), label=f"Re V₁, {label}")
ax.plot(m2, np.imag(qfd.cw_one_loop(m2)), label="Im V₁")
neg = m2[m2 < 0]
ax.plot(neg, neg**2 / (64 * np.pi), "k:", lw=2, label="m⁴/(64π)")
ax.axhline(0, color="0.7", lw=0.6)
ax.set(xlabel="m²(φ)/μ²", ylabel="V₁ (units of μ⁴)", title="one-loop contribution per degree of freedom")
ax.legend()
plt.show()

h = 2e-3
third = (np.real(qfd.cw_one_loop(1 + 2 * h)) - 2 * np.real(qfd.cw_one_loop(1 + h))
         + 2 * np.real(qfd.cw_one_loop(1 - h)) - np.real(qfd.cw_one_loop(1 - 2 * h))) / (2 * h**3)
print(f"d^3 V1/d(m^2)^3 at m^2 = 1: {third:.8f}; 1/(32 pi^2) = {1 / (32 * np.pi**2):.8f}")
print(f"Im V1 at m^2 = -1: {np.imag(qfd.cw_one_loop(-1.0)):.8f}")
"""),
        ("""
## Radiative symmetry breaking in massless scalar QED

V = λφ⁴/4! + (3e⁴φ⁴/64π²)[ln(e²φ²/μ²) − 5/6] has a minimum away from zero
although the classical potential has none. On the left, V/v⁴ against φ/v
for three values of λ: the curves coincide. λ only sets the scale v
(dimensional transmutation), so the mass ratio cannot depend on it. On the
right, `scalar_qed_masses` minimizes V numerically for a range of gauge
couplings, and m_S²/m_V² follows 3e²/(8π²) = 3α/(2π). Below, the Hessian
of V on the two real components of Φ has one zero eigenvalue at the
minimum: the Goldstone direction.
""", r"""
e = np.sqrt(4 * np.pi * qfd.ALPHA)
lam0 = 3 * e**4 / (8 * np.pi**2)
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for scale in (0.3, 1.0, 2.0):
    v, ms2, mv2 = qfd.scalar_qed_masses(e, scale * lam0)
    x = np.linspace(1e-3, 1.5, 300)
    ax[0].plot(x, qfd.scalar_qed_potential(x * v, e, scale * lam0) / v**4,
               lw=4 - scale, label=f"λ = {scale} × 3e⁴/(8π²): v = {v:.3f} μ")
ax[0].set(xlabel="φ/v", ylabel="V/v⁴", title="one-loop potential at the CODATA α")
ax[0].legend(fontsize=8)

es = np.linspace(0.1, 1.0, 19)
masses = [qfd.scalar_qed_masses(x, 3 * x**4 / (8 * np.pi**2)) for x in es]
ratio = [ms2 / mv2 for _, ms2, mv2 in masses]
ax[1].plot(es, ratio, "o", label="numerical minimum")
ax[1].plot(es, 3 * es**2 / (8 * np.pi**2), "-", label="3e²/(8π²)")
ax[1].set(xlabel="gauge coupling e", ylabel="m_S²/m_V²", title="the scalar is light")
ax[1].legend()
plt.tight_layout()
plt.show()

v, ms2, mv2 = qfd.scalar_qed_masses(e, lam0)
print(f"alpha = 1/{1 / qfd.ALPHA:.6f}: m_S^2/m_V^2 = {ms2 / mv2:.6e}, 3 alpha/(2 pi) = {3 * qfd.ALPHA / (2 * np.pi):.6e}, "
      f"m_S/m_V = {np.sqrt(ms2 / mv2):.5f}")
_, ev = qfd.potential_hessian(lambda f: qfd.scalar_qed_potential(np.linalg.norm(f), e, lam0), [v, 0.0])
print(f"Hessian eigenvalues at (v, 0), in units of m_S^2: {ev / ms2}")
"""),
        ("""
## Convexity: the exact Γ against the loop expansion

In zero dimensions, Z(J) = ∫dφ exp(−N s(φ) + Jφ) with the double well
s(φ) = −φ²/2 + φ⁴/4, and N plays the volume. `double_well_effective_action_0d`
does the Legendre transform exactly. The left panel shows Γ/N for growing
N: it is convex, and it flattens towards the Maxwell construction, flat
at −¼ between the minima. The classical s and the one-loop expansion
(real part) are not convex, and the one-loop Γ is complex where
s'' = 3φ² − 1 < 0. On the right, the exact Γ''/N stays positive everywhere
and shrinks like 1/N between the wells, while s'' is negative there.
""", r"""
phis = np.linspace(-1.4, 1.4, 29)
fine = np.linspace(-1.5, 1.5, 301)
s = -fine**2 / 2 + fine**4 / 4
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for N in (10, 30, 100):
    G = np.array([qfd.double_well_effective_action_0d(p, N) for p in phis])
    ax[0].plot(phis, G[:, 0], "o-", ms=3, label=f"exact Γ/N, N = {N}")
    ax[1].semilogy(phis, G[:, 1], "o-", ms=3, label=f"exact Γ″/N, N = {N}")
ax[0].plot(fine, s, "k--", label="classical s(φ)")
ax[0].plot(fine, np.where(np.abs(fine) < 1, -0.25, s), "k:", lw=2, label="convex hull")
one_loop = qfd.double_well_one_loop_action_0d(fine, 10)
ax[0].plot(fine, one_loop.real, color="C4", label="one loop, N = 10 (real part)")
ax[0].axvspan(-1 / np.sqrt(3), 1 / np.sqrt(3), color="C4", alpha=0.1)
ax[0].set(xlabel="φ_c", ylim=(-0.45, 0.4), title="effective action of a double well")
ax[0].legend(fontsize=8)
ax[1].set(xlabel="φ_c", title="curvature: exact Γ is convex")
ax[1].legend(fontsize=8)
plt.tight_layout()
plt.show()
print(f"one-loop Gamma/N at phi = 0, N = 10: {complex(qfd.double_well_one_loop_action_0d(0.0, 10)):.6f}")
"""),
        ("""
## Try this

- Exercise 2: compute m_S²/m_V² for scalar QED at e = 1.
- Exercise 3: compare the two-saddle Laplace estimate
  −¼ − (ln 2 + ½ ln(π/N))/N with the exact Γ(0)/N at N = 1000.
- Exercise 4: repeat the Hessian test for an O(4)-symmetric potential with
  the same radial profile. Count the zero eigenvalues at (v, 0, 0, 0).
""", r"""
v1, ms2_1, mv2_1 = qfd.scalar_qed_masses(1.0, 3 / (8 * np.pi**2))
print(f"e = 1: m_S^2/m_V^2 = {ms2_1 / mv2_1:.6f}, 3/(8 pi^2) = {3 / (8 * np.pi**2):.6f}")
N = 1000
laplace = -0.25 - (np.log(2) + 0.5 * np.log(np.pi / N)) / N
print(f"N = {N}: Laplace {laplace:.6f}, exact {qfd.double_well_effective_action_0d(0.0, N)[0]:.6f}")
e = np.sqrt(4 * np.pi * qfd.ALPHA)
lam0 = 3 * e**4 / (8 * np.pi**2)
v, ms2, _ = qfd.scalar_qed_masses(e, lam0)
_, ev = qfd.potential_hessian(lambda f: qfd.scalar_qed_potential(np.linalg.norm(f), e, lam0), [v, 0, 0, 0])
print("O(4) Hessian eigenvalues / m_S^2:", np.round(ev / ms2, 6))
"""),
    ],
}

NOTEBOOKS = [CH5, CH6, CH7, CH8]
