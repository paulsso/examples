SLUG = "qed-tree-level"
TITLE = "Quantum Electrodynamics at Tree Level"
ANCHOR = "chapter-9--quantum-electrodynamics-at-tree-level"
INTRO = """
The textbook QED process, `e⁺e⁻ → μ⁺μ⁻`, computed three ways: from the 16
explicit spinor amplitudes, from numerical traces, and from the massless
formula `2e⁴(t² + u²)/s²`. This notebook compares them over the whole angular
range from threshold to 20 GeV, plots the `1 + cos²θ` distribution and the
cross section `4πα²/(3s)` in nanobarns, and builds the R-ratio with and
without colour.
"""

# sections merged into notebook cells (body cells stay within 4-8)
GROUPS = [[0, 1], [2], [3]]

CELLS = [
("md", """
## Spinors, traces and the formula

`qft.qed_cm_kinematics(√s, m_in, m_out, θ)` builds the four momenta in the CM
frame. `qft.ee_mumu_msq_spinors` sums `|M|²` over the 16 spin combinations of
explicit Dirac spinors; `qft.ee_mumu_msq_traces` multiplies the 4 × 4 matrices
`p̸ ± m` and `γ^μ` and takes the two traces numerically. Both keep the electron
and muon masses. They agree to rounding at every angle and energy. At high
energy both approach the massless `1 + cos²θ` (`qft.ee_mumu_msq_massless`), and
near threshold (`√s = 0.22 GeV`, just above `2m_μ`) the distribution is almost
flat.
"""),
("code", """
m_e, m_mu = qft.LEPTON_MASSES_GEV["e"], qft.LEPTON_MASSES_GEV["mu"]
cos_t = np.linspace(-0.98, 0.98, 25)
fig, ax = plt.subplots(figsize=(6.5, 4.2))
worst = 0.0
for sqrt_s in (0.22, 0.5, 20.0):
    spin, trace = [], []
    for c in cos_t:
        p = qft.qed_cm_kinematics(sqrt_s, m_e, m_mu, np.arccos(c))
        spin.append(qft.ee_mumu_msq_spinors(*p, m_e, m_mu))
        trace.append(qft.ee_mumu_msq_traces(*p, m_e, m_mu))
    worst = max(worst, np.max(np.abs(np.array(spin) - trace) / np.array(spin)))
    line, = ax.plot(cos_t, spin, "o", ms=4, label=f"spinors, √s = {sqrt_s} GeV")
    ax.plot(cos_t, trace, "-", color=line.get_color(), lw=0.8)
ax.plot(cos_t, 1 + cos_t**2, "k--", label="1 + cos²θ")
ax.set(xlabel="cos θ", ylabel="¼Σ|M|² / e⁴", title="e⁻e⁺ → μ⁻μ⁺ (lines: numerical traces)")
ax.legend(fontsize=8)
plt.show()
print(f"largest relative difference spinors vs traces: {worst:.1e}")
p = qft.qed_cm_kinematics(20.0, m_e, m_mu, np.arccos(0.6))
s, t, u = qft.mandelstam_invariants(*p)
print(f"20 GeV, cos 0.6: spinors {qft.ee_mumu_msq_spinors(*p, m_e, m_mu):.8f}, "
      f"massless 2(t^2 + u^2)/s^2 {qft.ee_mumu_msq_massless(s, t, u):.6f}, 1 + cos^2 = 1.36")
"""),
("md", """
## The angular distribution

`qft.ee_mumu_dcs(√s, cos θ, m_μ)` is `(α²/4s)β[1 + 4m²/s + (1 − 4m²/s)cos²θ]`.
Normalized to its value at 90°, it goes from flat at threshold to `1 + cos²θ`
at high energy. A vector coupling preserves chirality, and the four surviving
helicity amplitudes give `(1 + cos θ)² + (1 − cos θ)² = 2(1 + cos²θ)`. The shape
is even in `cos θ`: no forward–backward asymmetry in tree-level QED.
"""),
("code", """
theta = np.linspace(0, 2 * np.pi, 361)
fig = plt.figure(figsize=(5.5, 5.5))
ax = fig.add_subplot(projection="polar")
for sqrt_s in (0.215, 0.25, 0.5, 20.0):
    d = qft.ee_mumu_dcs(sqrt_s, np.cos(theta), m_mu)
    ax.plot(theta, d / qft.ee_mumu_dcs(sqrt_s, 0.0, m_mu), label=f"√s = {sqrt_s} GeV")
ax.set_theta_zero_location("E")
ax.set_title("dσ/dΩ relative to 90° (beam along 0°)")
ax.legend(loc="lower left", fontsize=8, bbox_to_anchor=(-0.1, -0.15))
plt.show()
"""),
("md", """
## The cross section

`qft.ee_mumu_sigma(√s, m_μ)` in GeV⁻², times `qft.GEV2_TO_NB`, gives nanobarns:
`σ·s = 4πα²/3 = 86.85 nb GeV²` for massless muons, 0.2171 nb at 20 GeV and
0.776 nb at the Υ(4S), `√s = 10.58 GeV`. Near threshold the factor `β(3 − β²)/2`
suppresses the rate: to 0.725 of the massless value at `√s = 0.25 GeV`.
"""),
("code", """
from scipy import integrate
nb = qft.GEV2_TO_NB
print(f"sigma * s = {qft.ee_mumu_sigma(1.0) * nb:.4f} nb GeV^2;  "
      f"angular integral of dsigma/dOmega: {integrate.quad(lambda c: 2 * np.pi * qft.ee_mumu_dcs(1.0, c), -1, 1)[0] * nb:.4f}")
for r in (20.0, 10.58):
    print(f"sigma(sqrt s = {r} GeV) = {qft.ee_mumu_sigma(r) * nb:.4f} nb")
print(f"sigma/sigma(m = 0) at 0.25 GeV: {qft.ee_mumu_sigma(0.25, m_mu) / qft.ee_mumu_sigma(0.25):.6f}")
roots = np.logspace(np.log10(2 * m_mu * 1.0001), np.log10(50), 300)
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
axes[0].loglog(roots, qft.ee_mumu_sigma(roots, m_mu) * nb, label="with m_μ")
axes[0].loglog(roots, qft.ee_mumu_sigma(roots) * nb, "--", label="4πα²/(3s)")
axes[0].set(xlabel="√s (GeV)", ylabel="σ (nb)", title="σ(e⁺e⁻ → μ⁺μ⁻)")
axes[0].legend()
axes[1].semilogx(roots, qft.ee_mumu_sigma(roots, m_mu) / qft.ee_mumu_sigma(roots))
axes[1].set(xlabel="√s (GeV)", ylabel="σ / σ(m = 0)", title="threshold factor β(3 − β²)/2")
plt.tight_layout()
plt.show()
"""),
("md", """
## The R-ratio

Replace the muon by a quark of charge `Q_q`, and count `N_c = 3` colours:
`R = σ(e⁺e⁻ → hadrons)/σ(e⁺e⁻ → μ⁺μ⁻) = N_c Σ Q_q²` (`qft.r_ratio`, exact
fractions). It steps from 2 (u, d, s) to 10/3 (with c) to 11/3 (with b).
Without colour the plateaus would be 2/3, 10/9 and 11/9, a factor 3 below the
measured ones.
"""),
("code", """
sets = ["uds", "udsc", "udscb"]
with_colour = [qft.r_ratio(f) for f in sets]
without = [qft.r_ratio(f, n_colours=1) for f in sets]
for f, a, b in zip(sets, with_colour, without):
    print(f"{f:6s} R = {str(a):5s} = {float(a):.4f}   without colour {b}")
x = np.arange(len(sets))
fig, ax = plt.subplots(figsize=(6, 3.8))
ax.bar(x - 0.2, [float(v) for v in with_colour], 0.4, label="N_c = 3")
ax.bar(x + 0.2, [float(v) for v in without], 0.4, label="no colour")
ax.set(xticks=x, xticklabels=sets, ylabel="R", title="parton-model R-ratio")
ax.legend()
plt.show()
"""),
("md", """
## Try this

- Integrate `qft.ee_mumu_dcs` over the forward and backward hemispheres and show
  that `A_FB = 0`.
- At `√s = 1.1 × 2m_μ`, find `β` and the surviving fraction of the massless
  cross section.
- Include the leading QCD correction `1 + α_s/π` with `α_s = 0.2` in `R` between
  the charm and bottom thresholds.
- Change one muon spinor to the wrong spin label inside your own copy of the
  spinor sum and see which spin amplitudes vanish.
"""),
]
