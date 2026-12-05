"""Notebooks for Chapters 9-12."""

CH9 = {
    "num": 9, "slug": "gauge-theories", "title": "Gauge Theories, Ghosts and BRST",
    "anchor": "chapter-9--gauge-theories-ghosts-and-brst",
    "intro": """
Non-Abelian gauge theory starts from a Lie algebra. This notebook extracts
the structure constants of SU(3) from the Gell-Mann matrices, checks their
antisymmetry and the Jacobi identity, computes the Casimirs C_F, C_A and
T_F for SU(N) from the matrices alone, finds the colour factors of
quark–antiquark exchange, and then gauge-fixes a two-variable model to see
Faddeev–Popov determinants and Gribov copies at work.
""",
    "pairs": [
        ("""
## Structure constants from the Gell-Mann matrices

With Tᵃ = λᵃ/2, f^{abc} = −2i Tr([Tᵃ, Tᵇ]Tᶜ). The printout lists the nine
independent nonzero values (a < b < c, counted from 1): 1, ±½ and √3/2.
The left panel shows Σ_c (f^{abc})², which says which pairs of generators
fail to commute. The diagonal generators T³ and T⁸ (the Cartan
subalgebra) commute, so the (3, 8) entry is zero. On the right, the Jacobi identity
holds to rounding for every SU(N) tried. That identity is what makes the
adjoint generators (T_A^a)_{bc} = −i f^{abc} a representation, and what
makes BRST nilpotent on the ghosts.
""", r"""
T = qfd.gell_mann_matrices() / 2
f = qfd.structure_constants(T)
nonzero = [(a, b, c) for a, b, c in np.argwhere(np.abs(f) > 1e-12) if a < b < c]
print(", ".join(f"f{a + 1}{b + 1}{c + 1} = {f[a, b, c]:+.6f}" for a, b, c in nonzero))
print(f"antisymmetry: max |f_abc + f_bac| = {np.abs(f + f.transpose(1, 0, 2)).max():.1e}; "
      f"sum f^2 = {np.sum(f**2):.6f} = N(N^2 - 1) = 24")
f2 = qfd.structure_constants(np.array(qfd.PAULI) / 2)
print("SU(2) from sigma/2: f^123 =", f2[0, 1, 2])

Ns = range(2, 7)
violations = [qfd.jacobi_violation(qfd.structure_constants(qfd.sun_generators(n))) for n in Ns]
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
im = ax[0].imshow(np.sum(f**2, axis=2), cmap="viridis", extent=(0.5, 8.5, 8.5, 0.5))
fig.colorbar(im, ax=ax[0])
ax[0].set(xlabel="b", ylabel="a", title="SU(3): Σ_c (f^abc)²", xticks=range(1, 9), yticks=range(1, 9))
ax[1].semilogy(list(Ns), np.maximum(violations, 1e-18), "o")
ax[1].set(xlabel="N", ylabel="max Jacobi violation", title="Jacobi identity for SU(N)", ylim=(1e-18, 1e-12))
plt.tight_layout()
plt.show()
"""),
        ("""
## Casimirs and colour factors

`quadratic_casimir` takes Σ_a TᵃTᵃ = C_R·1 and `dynkin_index` reads
Tr(TᵃTᵇ) = T_R δᵃᵇ, for the fundamental generators of `sun_generators(N)`
and for the adjoint generators built from their structure constants. The
points land on C_F = (N² − 1)/(2N), C_A = N and T_F = ½: for SU(3),
C_F = 4/3 and C_A = 3. The printout then diagonalizes the one-gluon
exchange operator Σ_a Tᵃ ⊗ (−Tᵃ*) between a quark and an antiquark: −C_F
once (the colour singlet, attractive) and +1/(2N) eight times (the
octet).
""", r"""
rows = []
for n in range(2, 7):
    t = qfd.sun_generators(n)
    t_adj = qfd.adjoint_generators(qfd.structure_constants(t))
    rows.append((n, qfd.quadratic_casimir(t), qfd.quadratic_casimir(t_adj), qfd.dynkin_index(t),
                 qfd.dynkin_index(t_adj)))
rows = np.array(rows)
print(" N   C_F       C_A       T_F       T_A")
for n, cf, ca, tf, ta in rows:
    print(f"{n:2.0f}   {cf:.6f}  {ca:.6f}  {tf:.6f}  {ta:.6f}")

t3 = qfd.sun_generators(3)
exchange = sum(np.kron(ta, -ta.conj()) for ta in t3)
print("eigenvalues of sum_a T^a x (-T^a*):", np.round(np.sort(np.linalg.eigvalsh(exchange)), 6))

n = np.linspace(2, 6, 100)
plt.figure(figsize=(7, 4))
plt.plot(rows[:, 0], rows[:, 1], "o", color="C0", label="C_F from the matrices")
plt.plot(n, (n**2 - 1) / (2 * n), "-", color="C0", label="(N² − 1)/(2N)")
plt.plot(rows[:, 0], rows[:, 2], "s", color="C1", label="C_A from f^abc")
plt.plot(n, n, "-", color="C1", label="N")
plt.plot(rows[:, 0], rows[:, 3], "^", color="C2", label="T_F")
plt.xlabel("N")
plt.title("SU(N) Casimirs")
plt.legend()
plt.show()
"""),
        ("""
## Gauge fixing and Gribov copies in two variables

Take x ∈ ℝ², the action S = (|x|² − 1)² invariant under rotations (the
"gauge group" SO(2)), and the gauge condition x₂ = 0 (white line, left).
Every orbit, a circle, crosses the slice twice, at x₁ = ±r: two Gribov
copies. On the right, the integrand along the slice for the three
Faddeev–Popov choices. The naive determinant |x₁| counts each orbit
twice. Dividing by the number of copies restores Z. The signed
determinant x₁, which is what a ghost integral computes, is odd, and the
copies cancel: Z = 0, the lattice 0/0 in miniature.
""", r"""
x = np.linspace(-2, 2, 401)
X, Y = np.meshgrid(x, x)
weight = np.exp(-qfd.gauge_orbit_model_action(np.hypot(X, Y)))
x1 = np.linspace(-2.5, 2.5, 501)
w1 = np.exp(-qfd.gauge_orbit_model_action(np.abs(x1)))

Z = qfd.gauge_orbit_partition_function()
print(f"Z without gauge fixing = {Z:.8f}")
for mode in ("naive", "copies", "signed"):
    zg = qfd.gauge_fixed_partition_function(mode)
    print(f"  {mode:6s}: Z = {zg:.8f}   ratio to Z = {zg / Z:.6f}")

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
ax[0].imshow(weight, origin="lower", extent=(-2, 2, -2, 2), cmap="magma")
ax[0].axhline(0, color="w", lw=1.5)
r = 1.2
th = np.linspace(0, 2 * np.pi, 200)
ax[0].plot(r * np.cos(th), r * np.sin(th), "c--", lw=1)
ax[0].plot([-r, r], [0, 0], "co", ms=8)
ax[0].set(xlabel="x₁", ylabel="x₂", title="e^(−S): one orbit, two copies on the slice")
ax[1].plot(x1, np.abs(x1) * w1, label="naive Δ = |x₁|")
ax[1].plot(x1, np.abs(x1) / 2 * w1, label="copies counted, Δ = |x₁|/2")
ax[1].plot(x1, x1 * w1, label="signed Δ = x₁ (ghosts)")
ax[1].axhline(0, color="0.7", lw=0.6)
ax[1].set(xlabel="x₁ on the gauge slice", title="Faddeev–Popov integrands")
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## Try this

- Exercise 1: check the completeness relation
  Σ_a Tᵃ_ij Tᵃ_kl = ½(δ_il δ_kj − δ_ij δ_kl/N) for N = 4, then change `N`.
- Exercise 3: restrict the gauge slice to x₁ > 0 (one copy per orbit) and
  integrate 2π∫₀^∞ x₁ e^{−S} dx₁. It should give Z.
- Replace `sun_generators(3)` in the exchange line of the previous cell by
  N = 2 or 4: the singlet eigenvalue is −C_F, the other one 1/(2N).
""", r"""
N = 4
t = qfd.sun_generators(N)
lhs = np.einsum("aij,akl->ijkl", t, t)
d = np.eye(N)
rhs = 0.5 * (np.einsum("il,kj->ijkl", d, d) - np.einsum("ij,kl->ijkl", d, d) / N)
print(f"N = {N}: max |completeness violation| = {np.abs(lhs - rhs).max():.1e}")

from scipy.integrate import trapezoid

x1 = np.linspace(0, 3, 30001)
fundamental_region = 2 * np.pi * trapezoid(x1 * np.exp(-qfd.gauge_orbit_model_action(x1)), x1)
print(f"one copy per orbit: Z = {fundamental_region:.8f}; without gauge fixing {qfd.gauge_orbit_partition_function():.8f}")
"""),
    ],
}

CH10 = {
    "num": 10, "slug": "asymptotic-freedom", "title": "Asymptotic Freedom and Running in QCD",
    "anchor": "chapter-10--asymptotic-freedom-and-running-in-qcd",
    "intro": """
QCD's coupling shrinks at short distances. This notebook builds the
one-loop coefficient β₀ from the Casimirs of Chapter 9 and finds where
asymptotic freedom is lost, runs α_s from α_s(M_Z) = 0.118 down to 1 GeV
through the flavour thresholds at one to four loops, checks that Λ_QCD is
the same from every starting scale, and sets QCD's running beside QED's,
which goes the other way.
""",
    "pairs": [
        ("""
## The sign of β₀

β₀ = (11C_A − 4T_F n_f)/3: gluons (with their ghosts) antiscreen, quarks
screen. Built from C_A and T_F computed from the SU(3) matrices, it
reproduces 11 − 2n_f/3. The plot shows β₀ against n_f for SU(2), SU(3)
and SU(4): asymptotic freedom (β₀ > 0) is lost at n_f = 11N/2, which is
16.5 for QCD. Nature has 6.
""", r"""
t = qfd.sun_generators(3)
CA = qfd.quadratic_casimir(qfd.adjoint_generators(qfd.structure_constants(t)))
TF = qfd.dynkin_index(t)
for nf in range(7):
    print(f"n_f = {nf}: (11 C_A - 4 T_F n_f)/3 = {(11 * CA - 4 * TF * nf) / 3:.4f}   qcd_beta0 = {qfd.qcd_beta0(nf):.4f}")

nf = np.linspace(0, 25, 251)
plt.figure(figsize=(7, 4))
for nc in (2, 3, 4):
    plt.plot(nf, qfd.qcd_beta0(nf, nc), label=f"SU({nc}): β₀ = 0 at n_f = {11 * nc / 2:g}")
plt.axhline(0, color="k", lw=0.6)
plt.axvline(6, color="0.6", ls=":", label="six quarks")
plt.xlabel("number of Dirac flavours n_f")
plt.ylabel("β₀")
plt.title("asymptotic freedom needs β₀ > 0")
plt.legend()
plt.show()
"""),
        ("""
## Running α_s from M_Z down to 1 GeV

`alpha_s_run` integrates the β function in ln μ² at one to four loops,
changing n_f at m_c(m_c) and m_b(m_b) (and m_t above M_Z). All curves
start at α_s(M_Z) = 0.118. Higher loops matter more the lower one goes. At
m_τ the four-loop value lands inside the range of τ-decay determinations
(the band, 0.31–0.33), while one loop falls short. At 1 GeV the loop
orders disagree badly: perturbation theory is running out.
""", r"""
Q = np.geomspace(1.0, 1000.0, 120)
plt.figure(figsize=(8, 4.8))
for loops in (1, 2, 3, 4):
    plt.semilogx(Q, qfd.alpha_s_run(Q, loops=loops), label=f"{loops} loop{'s' if loops > 1 else ''}")
for m, name in ((qfd.M_CHARM_GEV, "m_c"), (qfd.M_BOTTOM_GEV, "m_b"), (qfd.M_TOP_GEV, "m_t")):
    plt.axvline(m, color="0.75", ls=":")
    plt.text(m * 1.05, 0.45, name)
plt.plot(qfd.M_Z_GEV, qfd.ALPHA_S_MZ, "k*", ms=12, label="α_s(M_Z) = 0.118")
plt.fill_between([qfd.M_TAU_GEV * 0.93, qfd.M_TAU_GEV * 1.07], 0.31, 0.33, color="C3", alpha=0.3,
                 label="τ decays at m_τ")
plt.xlabel("Q (GeV)")
plt.ylabel("α_s(Q)")
plt.title("running QCD coupling, MS-bar")
plt.legend()
plt.show()

print("Q          1-loop   2-loop   3-loop   4-loop")
for name, q in (("M_Z", qfd.M_Z_GEV), ("m_b", qfd.M_BOTTOM_GEV), ("m_tau", qfd.M_TAU_GEV),
                ("m_c", qfd.M_CHARM_GEV), ("1 GeV", 1.0)):
    print(f"{name:7s}  " + "  ".join(f"{qfd.alpha_s_run(q, loops=k):.4f}" for k in (1, 2, 3, 4)))
"""),
        ("""
## Λ_QCD, and QED running the other way

Λ = Q exp(−2π/(β₀α_s(Q))) is the scale the quantum theory generates from a
dimensionless coupling. Computed from α_s(Q) at any Q between 10 and
150 GeV it is the same number (left): one loop and two loops each give
their own RG-invariant Λ⁽⁵⁾, two different definitions of one physical
scale. On the right, the change of the inverse couplings from their
values at M_Z: QED's leptons screen, so 1/α falls as Q grows; QCD's gluons
antiscreen, so 1/α_s rises.
""", r"""
Qs = np.geomspace(10, 150, 15)
lam1 = [1e3 * qfd.lambda_qcd_one_loop(qfd.alpha_s_run(q), q, 5) for q in Qs]
lam2 = [1e3 * qfd.lambda_qcd_two_loop(qfd.alpha_s_run(q, loops=2), q, 5) for q in Qs]
print(f"Lambda^(5): one loop {np.mean(lam1):.1f} MeV (spread {np.ptp(lam1):.1e}), "
      f"two loop {np.mean(lam2):.1f} MeV (spread {np.ptp(lam2):.1e})")

Q = np.geomspace(5, 1000, 100)
qed = qfd.qed_inverse_alpha_leptonic(Q) - qfd.qed_inverse_alpha_leptonic(qfd.M_Z_GEV)
qcd = 1 / qfd.alpha_s_run(Q) - 1 / qfd.ALPHA_S_MZ
print(f"1/alpha(M_Z), leptons only, one loop = {float(qfd.qed_inverse_alpha_leptonic(qfd.M_Z_GEV)):.3f}")

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].semilogx(Qs, lam1, "o-", label="one loop")
ax[0].semilogx(Qs, lam2, "s-", label="two loops")
ax[0].set(xlabel="starting scale Q (GeV)", ylabel="Λ⁽⁵⁾ (MeV)", title="Λ does not depend on where you start")
ax[0].legend()
ax[1].semilogx(Q, qed, label="QED, three leptons: 1/α(Q) − 1/α(M_Z)")
ax[1].semilogx(Q, qcd, label="QCD, one loop: 1/α_s(Q) − 1/α_s(M_Z)")
ax[1].axhline(0, color="k", lw=0.6)
ax[1].set(xlabel="Q (GeV)", title="screening against antiscreening")
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## Try this

- Change `alpha_ref` below: how much does α_s(m_τ) move at four loops
  when α_s(M_Z) moves in its third digit?
- Exercise 2: for n_f = 16 the two-loop β function has an infrared fixed
  point α* = −4πβ₀/β₁ (Banks–Zaks). Evaluate it, then try n_f = 15.
- Exercise 3: at what Q does the one-loop three-flavour α_s, run from
  α_s(m_c), reach 1?
""", r"""
for alpha_ref in (0.117, 0.118, 0.119):
    print(f"alpha_s(M_Z) = {alpha_ref}: alpha_s(m_tau), 4 loops = {qfd.alpha_s_run(qfd.M_TAU_GEV, alpha_ref, loops=4):.4f}")
for nf in (16, 15):
    b0, b1, _, _ = qfd.qcd_beta_coefficients(nf)
    print(f"n_f = {nf}: beta0 = {b0:.4f}, beta1 = {b1:.4f}, alpha* = {-4 * np.pi * b0 / b1:.5f}")
lam3 = qfd.lambda_qcd_one_loop(qfd.alpha_s_run(qfd.M_CHARM_GEV), qfd.M_CHARM_GEV, 3)
q1 = lam3 * np.exp(2 * np.pi / 9)
print(f"Lambda^(3) = {1e3 * lam3:.1f} MeV; one-loop alpha_s = 1 at Q = {q1:.4f} GeV "
      f"(check: {qfd.alpha_s_one_loop(q1, qfd.alpha_s_run(qfd.M_CHARM_GEV), qfd.M_CHARM_GEV, 3):.6f})")
"""),
    ],
}

CH11 = {
    "num": 11, "slug": "anomalies-instantons", "title": "Anomalies, Instantons and Topology",
    "anchor": "chapter-11--anomalies-instantons-and-topology",
    "intro": """
Some effects are invisible to perturbation theory, or exact at one loop.
This notebook counts colours with the π⁰ → γγ width, checks that the gauge
anomalies of one Standard-Model generation cancel (and only for three
colours), compares the instanton (dilute-gas) tunnelling splitting of a
double well with exact diagonalization, and shows that the topological
charge of a lattice U(1) field is an integer that survives gauge
transformations and deformations.
""",
    "pairs": [
        ("""
## π⁰ → γγ and anomaly cancellation

The anomaly fixes Γ(π⁰ → γγ) = (α²m_π³/64π³f_π²)(N_c/3)². The bars show it
for N_c = 1 … 5 against the PrimEx-II measurement, 7.80 ± 0.12 eV: N_c = 3
gives 7.78 eV, and the rate is quadratic in the number of colours. On the
right, two of the anomaly sums of one generation, in exact rational
arithmetic, as functions of N_c: ΣY³ = (3 − N_c)/4 and the SU(2)²U(1) sum
(N_c − 3)/6. Both vanish only at N_c = 3, where the quarks' −3/4 cancels the
leptons' +3/4.
""", r"""
nc = np.arange(1, 6)
width = qfd.pi0_two_photon_width(nc)
for n, w in zip(nc, width):
    print(f"N_c = {n}: Gamma(pi0 -> gamma gamma) = {w:.4f} eV")
sums = {n: qfd.sm_anomaly_sums(n_c=n) for n in nc}
print("N_c = 3, one generation:", {k: str(v) for k, v in sums[3].items()})
quarks = qfd.sm_anomaly_sums(fields=qfd.SM_GENERATION[:3])["U1^3"]
leptons = qfd.sm_anomaly_sums(fields=qfd.SM_GENERATION[3:])["U1^3"]
print(f"Sum Y^3: quarks {quarks}, leptons {leptons}")

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].bar(nc, width, color="C0")
ax[0].axhspan(qfd.PI0_WIDTH_MEASURED_EV - 0.12, qfd.PI0_WIDTH_MEASURED_EV + 0.12, color="C3", alpha=0.4,
              label="PrimEx-II")
ax[0].set(xlabel="number of colours N_c", ylabel="Γ (eV)", title="π⁰ → γγ from the anomaly")
ax[0].legend()
ax[1].plot(nc, [float(sums[n]["U1^3"]) for n in nc], "o-", label="Σ Y³")
ax[1].plot(nc, [float(sums[n]["SU2^2 U1"]) for n in nc], "s-", label="SU(2)²U(1)")
ax[1].axhline(0, color="k", lw=0.6)
ax[1].set(xlabel="number of colours N_c", title="anomaly sums of one generation")
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## The double-well instanton

For V = λ(x² − 1)² (ħ = m = 1) the Euclidean equation ẍ = +V'(x) has the
solution x(τ) = tanh(ωτ/2): motion in the inverted potential from one
maximum to the other. The left panel shows it for three actions S₀; its
action ∫ẋ²dτ, integrated numerically, is S₀. On the right, the exact
splitting E₁ − E₀ from diagonalizing the finite-difference Hamiltonian,
divided by the dilute-gas formula 2ω√(6S₀/π)e^{−S₀}, with and without the
two-loop factor 1 − 71/(72S₀). The ratio approaches 1 as S₀ grows. The
splitting itself is e^{−S₀}. At fixed ω, S₀ = ω³/(12λ), and e^{−S₀} has a
vanishing Taylor series in λ: no order of perturbation theory sees it.
""", r"""
from scipy.integrate import trapezoid

tau = np.linspace(-3, 3, 6001)
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for S0 in (4.0, 8.0, 12.0):
    lam, omega = qfd.double_well_parameters(S0)
    x = qfd.double_well_instanton(tau, lam)
    action = trapezoid(np.gradient(x, tau) ** 2, tau)
    print(f"S0 = {S0:4.1f}: lambda = {lam:.4f}, omega = {omega:.4f}, integral of xdot^2 = {action:.6f}")
    ax[0].plot(tau, x, label=f"S₀ = {S0:g}, ω = {omega:g}")
ax[0].set(xlabel="Euclidean time τ", ylabel="x(τ)", title="instantons x(τ) = tanh(ωτ/2)")
ax[0].legend()

S0s = np.arange(3.0, 14.5, 1.0)
lams = [qfd.double_well_parameters(s)[0] for s in S0s]
exact = np.array([qfd.double_well_splitting_exact(l) for l in lams])
dilute = np.array([qfd.double_well_splitting_instanton(l) for l in lams])
corrected = np.array([qfd.double_well_splitting_instanton(l, correction=True) for l in lams])
ax[1].plot(S0s, exact / dilute, "o-", label="exact / dilute gas")
ax[1].plot(S0s, exact / corrected, "s-", label="exact / (dilute gas × (1 − 71/(72 S₀)))")
ax[1].axhline(1, color="k", lw=0.6)
ax[1].set(xlabel="instanton action S₀", title="tunnelling splitting E₁ − E₀")
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## Winding numbers on a lattice

The winding number of a closed loop of U(1) phases is an integer, unchanged
by small wiggles. On an 8×8 torus, `u1_charge_q_field` builds a field with
uniform flux 2πq/L² per plaquette and topological charge
Q = (1/2π)Σ_p arg e^{iθ_p} = q. A random gauge transformation
θ_μ(x) → θ_μ(x) + α(x) − α(x + μ̂) leaves every plaquette angle unchanged.
A deformation changes the plaquettes but not Q. Even random fields have
integer Q (right): on a torus the unwrapped plaquette angles sum to zero.
""", r"""
rng = np.random.default_rng(11)
phi = np.linspace(0, 2 * np.pi, 60, endpoint=False)
print("winding numbers of e^(ik phi), with noise:",
      [qfd.winding_number(k * phi + 0.3 * rng.normal(size=phi.size)) for k in (-2, 0, 1, 3)])

L, q = 8, 2
theta = qfd.u1_charge_q_field(L, q)
alpha = rng.uniform(-np.pi, np.pi, (L, L))
gauged = theta.copy()
gauged[0] += alpha - np.roll(alpha, -1, axis=0)
gauged[1] += alpha - np.roll(alpha, -1, axis=1)
deformed = gauged + 0.4 * rng.normal(size=theta.shape)
for name, field in (("smooth", theta), ("gauge transformed", gauged), ("deformed", deformed)):
    print(f"{name:18s}: Q = {qfd.u1_topological_charge(field):+.12f}")
random_fields = rng.uniform(-np.pi, np.pi, (2000, 2, L, L))
charges = qfd.u1_topological_charge(random_fields)
print(f"2000 random fields: max |Q - round(Q)| = {np.abs(charges - np.rint(charges)).max():.1e}")

fig, ax = plt.subplots(1, 3, figsize=(14, 3.8))
for a, (name, field) in zip(ax[:2], (("gauge transformed", gauged), ("deformed", deformed))):
    im = a.imshow(np.angle(np.exp(1j * qfd.u1_plaquette_angles(field))).T, origin="lower",
                  cmap="twilight", vmin=-np.pi, vmax=np.pi)
    a.set(title=f"plaquette angles, {name}", xlabel="x", ylabel="y")
fig.colorbar(im, ax=ax[1])
ax[2].hist(np.rint(charges), bins=np.arange(np.rint(charges).min() - 0.5, np.rint(charges).max() + 1), rwidth=0.8)
ax[2].set(xlabel="Q", title="charges of random 8x8 fields")
plt.tight_layout()
plt.show()
"""),
        ("""
## Try this

- Exercise 1: recompute the width with f_π = 130.2/√2 MeV.
- Exercise 2: add a right-handed neutrino (a gauge singlet, Y = 0) to the
  generation. Do any anomaly sums change?
- Exercise 3: for what S₀ is the dilute-gas splitting 10⁻⁶ ω? The cell
  interpolates on a grid of S₀.
- Change `q` or the deformation strength in the winding cell. How large
  must the noise be before Q changes?
""", r"""
print(f"f_pi = 130.2/sqrt 2: Gamma = {qfd.pi0_two_photon_width(3, f_pi=130.2 / np.sqrt(2)):.4f} eV")
with_nu = qfd.SM_GENERATION + (("nu^c", 1, 1, 0),)
print("with a right-handed neutrino:", {k: str(v) for k, v in qfd.sm_anomaly_sums(fields=with_nu).items()})
S0 = np.linspace(10, 20, 2001)
ratio = 2 * np.sqrt(6 * S0 / np.pi) * np.exp(-S0)       # splitting / omega
print(f"splitting = 1e-6 omega at S0 = {np.interp(-6, np.log10(ratio[::-1]), S0[::-1]):.4f}")
"""),
    ],
}

CH12 = {
    "num": 12, "slug": "lattice-field-theory", "title": "Lattice Field Theory",
    "anchor": "chapter-12--lattice-field-theory",
    "intro": """
The lattice is a regulator that needs no perturbation theory and keeps
gauge invariance exact. This notebook simulates compact U(1) gauge theory
on an 8×8 torus by Metropolis and compares the plaquette with its exact
value, estimates error bars by binning and watches the topological charge
decorrelate slowly, compares a 4×4 Ising Monte Carlo with exact
enumeration, takes the continuum limit of the string tension, and counts
the fermion doublers. All runs are seeded.
""",
    "pairs": [
        ("""
## Compact U(1): Monte Carlo against the exact plaquette

In two dimensions the plaquettes of compact U(1) are independent in axial
gauge, so ⟨cos θ_p⟩ = I₁(β)/I₀(β) in infinite volume, and the character
expansion gives the 8×8 torus value. Three couplings run side by side for
3000 sweeps (seed 7), the same run as THEORY.md's worked example. On the
left, the Monte Carlo points with binned error bars on the exact curve. On
the right, the binned error divided by the naive one, against the block
length 2^k: it rises towards √(2τ_int) (dashed) as the blocks outlast the
autocorrelation time.
""", r"""
betas = (1.0, 2.0, 4.0)
plaq, charge, acc = qfd.u1_metropolis(8, betas, 3000, seed=7)
exact64 = qfd.u1_plaquette_exact(np.array(betas), volume=64)
print("beta  <cos theta_p> MC        exact (V = 64)  I1/I0     tau_int  accept")
errors, taus = [], []
for i, b in enumerate(betas):
    errs = qfd.binning_errors(plaq[i])
    tau = qfd.integrated_autocorrelation_time(plaq[i])
    errors.append(errs)
    taus.append(tau)
    print(f"{b:4.0f}  {plaq[i].mean():.5f} +- {errs[-1]:.5f}   {exact64[i]:.6f}        "
          f"{float(qfd.u1_plaquette_exact(b)):.6f}  {tau:5.2f}    {acc[i]:.3f}")

bb = np.linspace(0.05, 6, 200)
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].plot(bb, qfd.u1_plaquette_exact(bb), label="I₁(β)/I₀(β)")
ax[0].errorbar(betas, plaq.mean(axis=1), yerr=[e[-1] for e in errors], fmt="o", capsize=4,
               label="Metropolis, 8x8")
ax[0].set(xlabel="β", ylabel="⟨cos θ_p⟩", title="2D compact U(1)")
ax[0].legend()
for i, (b, c) in enumerate(zip(betas, ("C0", "C1", "C2"))):
    ax[1].plot(2 ** np.arange(len(errors[i])), errors[i] / errors[i][0], "o-", color=c, label=f"β = {b:g}")
    ax[1].axhline(np.sqrt(2 * taus[i]), color=c, ls="--")
ax[1].set_xscale("log", base=2)
ax[1].set(xlabel="block length (sweeps)", ylabel="binned / naive error", title="error bars by binning")
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## The slow mode, and the Ising model at T_c

The topological charge Q of Chapter 11 is measured along the same chains.
At β = 1 it jumps freely. At β = 4 it changes rarely, because changing Q
means passing through rough configurations whose action cost grows with
β: its integrated autocorrelation time grows far faster than the
plaquette's. On the right, the 2D Ising model at Onsager's T_c on a 4×4
torus, where all 65,536 states can be summed: 16 checkerboard Metropolis
chains (seed 3) give the energy per site within the binned error of the
exact value.
""", r"""
for i, b in enumerate(betas):
    print(f"beta = {b:g}: tau_int of Q^2 = {qfd.integrated_autocorrelation_time(charge[i] ** 2):5.1f} sweeps, "
          f"of the plaquette = {taus[i]:.2f}")

Tc = qfd.onsager_tc()
e_exact, m_exact, c_exact = qfd.ising_exact_enumeration(4, Tc)
series = qfd.ising_metropolis(4, Tc, 2000, seed=3)
errs = qfd.binning_errors(series)
tau = qfd.integrated_autocorrelation_time(series)
print(f"4x4 Ising at T_c: exact <E>/N = {e_exact:.6f}, Metropolis {series.mean():.5f} +- {errs[-1]:.5f}; "
      f"binned/naive = {errs[-1] / errs[0]:.3f}, sqrt(2 tau_int) = {np.sqrt(2 * tau):.3f}")

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].step(np.arange(1500), charge[0][:1500], where="post", color="C0", lw=0.6, alpha=0.5, label="β = 1")
ax[0].step(np.arange(1500), charge[2][:1500], where="post", color="C3", lw=1.8, label="β = 4")
ax[0].set(xlabel="sweep", ylabel="topological charge Q", title="topology freezes as β grows")
ax[0].legend()
running = np.cumsum(series.mean(axis=0)) / np.arange(1, series.shape[1] + 1)
ax[1].plot(running, label="running mean over 16 chains")
ax[1].axhline(e_exact, color="k", ls="--", label="exact enumeration")
ax[1].axhspan(e_exact - errs[-1], e_exact + errs[-1], color="0.85")
ax[1].set(xlabel="sweep", ylabel="⟨E⟩/N", title="4x4 Ising at T_c", ylim=(e_exact - 0.05, e_exact + 0.05))
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## The continuum limit, and fermion doubling

With β = 1/(g²a²) in 2D U(1), the dimensionless string tension
σ/g² = β·σa² must approach its continuum value, the Coulomb energy ½, as
β → ∞. The left panel shows it against 1/β, with the O(a²) correction
½ + 1/(4β). On the right, why fermions are hard: the naive lattice Dirac
operator involves sin(p), which vanishes at p = π as well as at p = 0, so
each dimension doubles the species (2^d in d dimensions). Wilson's term
r(1 − cos p) leaves p = 0 massless and gives the doublers masses 2r per
component at π.
""", r"""
beta = np.geomspace(1, 1024, 40)
sigma_over_g2 = beta * qfd.u1_string_tension(beta)
print("naive fermion zero modes, d = 1..4:", [qfd.naive_fermion_zero_modes(d) for d in (1, 2, 3, 4)])
print("Wilson fermions, d = 4, {mass: multiplicity}:", qfd.wilson_doubler_masses(4))

p = np.linspace(-np.pi, np.pi, 400)
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].plot(1 / beta, sigma_over_g2, "o", ms=4, label="β σa², exact")
ax[0].plot(1 / beta, 0.5 + 1 / (4 * beta), "--", label="½ + 1/(4β)")
ax[0].set(xlabel="1/β = g²a²", ylabel="σ/g²", title="string tension: continuum limit")
ax[0].legend()
ax[1].plot(p, np.abs(np.sin(p)), label="naive |sin p|")
ax[1].plot(p, np.sqrt(np.sin(p) ** 2 + (1 - np.cos(p)) ** 2), label="Wilson, r = 1")
ax[1].plot(p, np.abs(p), ":", color="0.5", label="continuum |p|")
ax[1].set(xlabel="lattice momentum p (1/a)", ylabel="|energy| at zero mass", title="fermion doubling in 1D")
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## Try this

- Rerun the U(1) cell with another `seed` and with `sweeps` = 500 and 10000:
  how do the binned errors scale?
- Change the proposal `step` of `u1_metropolis` (default 1.5): watch the
  acceptance and τ_int trade off.
- Exercise 3: the 2×2 Wilson loop at β = 2 is (I₁/I₀)⁴. Read off σa².
- Check the lattice φ⁴ action of a constant field against V(m²φ²/2 + λφ⁴/24),
  and change Wilson's `r`.
""", r"""
w22 = float(qfd.u1_plaquette_exact(2.0)) ** 4
print(f"<W(2x2)> at beta = 2: {w22:.6f}, sigma a^2 = {-np.log(w22) / 4:.6f}")
plaq, _, acc = qfd.u1_metropolis(8, (2.0,), 1000, seed=1, step=0.8)
print(f"step 0.8: acceptance {acc[0]:.3f}, tau_int {qfd.integrated_autocorrelation_time(plaq[0]):.2f}")
phi = np.full((6, 6), 0.7)
m2, lam = 0.5, 2.0
print(f"constant-field action {qfd.phi4_lattice_action(phi, m2, lam):.6f} vs "
      f"{phi.size * (m2 * 0.7**2 / 2 + lam * 0.7**4 / 24):.6f}")
print("Wilson masses, d = 4, r = 0.5:", qfd.wilson_doubler_masses(4, r=0.5))
"""),
    ],
}

NOTEBOOKS = [CH9, CH10, CH11, CH12]
