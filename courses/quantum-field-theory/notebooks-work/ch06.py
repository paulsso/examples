SLUG = "scattering"
TITLE = "Scattering: The S-Matrix, LSZ and Cross Sections"
ANCHOR = "chapter-6--scattering-the-s-matrix-lsz-and-cross-sections"
INTRO = """
From an amplitude `M` to a number a detector counts: Mandelstam invariants,
two-body phase space, the flux factor, and the identical-particle factor ½.
This notebook boosts an event and watches `s, t, u` stay put, integrates the
two-body phase space by Monte Carlo in two frames, plots the tree-level φ⁴
cross section against energy in nanobarns, and computes a two-body decay
width. Energies are in GeV, cross sections in GeV⁻² or nb.
"""

# sections merged into notebook cells (body cells stay within 4-8)
GROUPS = [[0, 1], [2], [3]]

CELLS = [
("md", """
## Mandelstam invariants

`qft.cm_momentum(√s, m₁, m₂)` gives the CM momentum from the Källén function,
and `qft.mandelstam_invariants` computes `s, t, u` from four-vectors. The event
below has masses 0.5, 1.5 → 1.0, 2.0 GeV at `√s = 7 GeV` and `θ = 0.8`. Boosting
the whole event along y changes every energy and gives each particle a
y-momentum, but leaves the invariants alone;
`s + t + u` is always `Σm² = 7.5 GeV²`.
"""),
("code", """
sqrt_s, theta = 7.0, 0.8
m1, m2, m3, m4 = 0.5, 1.5, 1.0, 2.0
pi_, pf = qft.cm_momentum(sqrt_s, m1, m2), qft.cm_momentum(sqrt_s, m3, m4)
n = np.array([np.sin(theta), 0.0, np.cos(theta)])
p1 = np.r_[np.hypot(m1, pi_), 0, 0, pi_]
p2 = np.r_[np.hypot(m2, pi_), 0, 0, -pi_]
p3 = np.r_[np.hypot(m3, pf), pf * n]
p4 = np.r_[np.hypot(m4, pf), -pf * n]
print(" rapidity     E1 of p1        s           t           u        s + t + u")
for eta in (0.0, 0.5, 1.0, 2.0, 4.0):
    lam = qft.boost_matrix(eta, (0, 1, 0))
    q = [lam @ p for p in (p1, p2, p3, p4)]
    s, t, u = qft.mandelstam_invariants(*q)
    print(f"  {eta:5.1f}   {q[0][0]:10.4f}   {s:10.6f}  {t:10.6f}  {u:10.6f}   {s + t + u:10.6f}")
"""),
("md", """
## Two-body phase space by Monte Carlo

`∫dΠ₂ = |p*|/(4π√s)` (`qft.two_body_phase_space`). The Monte Carlo
`qft.two_body_phase_space_mc` does the six-dimensional integral directly, in a
frame where the pair moves with a given rapidity: the momentum shell is then an
off-centre ellipsoid. The left panel shows that shell for masses 1 and 3 GeV at
`√s = 10 GeV`; the right panel shows the estimate at several rapidities against
the invariant value 0.035730.
"""),
("code", """
sqrt_s, m1, m2 = 10.0, 1.0, 3.0
p_star = qft.cm_momentum(sqrt_s, m1, m2)
e1_star = np.hypot(m1, p_star)
angle = np.linspace(0, 2 * np.pi, 300)                  # CM direction of p1 in the x-z plane
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
for eta in (0.0, 1.0, 2.0):
    pz = np.cosh(eta) * p_star * np.cos(angle) + np.sinh(eta) * e1_star     # boost along z
    px = p_star * np.sin(angle)
    axes[0].plot(pz, px, label=f"pair rapidity {eta}")
axes[0].set(xlabel="p₁,z (GeV)", ylabel="p₁,x (GeV)", aspect="equal", title="the momentum shell of p₁ (x–z plane)")
axes[0].legend(fontsize=8)

exact = qft.two_body_phase_space(sqrt_s, m1, m2)
etas = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
est = np.array([qft.two_body_phase_space_mc(sqrt_s, m1, m2, rapidity=e, seed=1) for e in etas])
axes[1].errorbar(etas, est[:, 0], yerr=est[:, 1], fmt="o", capsize=3, label="Monte Carlo (2×10⁶ points)")
axes[1].axhline(exact, color="k", ls="--", label="|p*|/(4π√s)")
axes[1].set(xlabel="pair rapidity", ylabel="∫dΠ₂", title="a Lorentz-invariant integral")
axes[1].legend()
plt.tight_layout()
plt.show()
print(f"|p*| = {p_star:.6f} GeV, int dPi_2 = {exact:.6f}")
for e, (v, err) in zip(etas, est):
    print(f"  rapidity {e:3.1f}: {v:.5f} +- {err:.5f}  ({(v - exact) / err:+.1f} sigma)")
"""),
("md", """
## The φ⁴ cross section

With `iM = −iλ`, `dσ/dΩ = λ²/(64π²s)` in the CM frame
(`qft.dsigma_domega_cm`), and `qft.cross_section_2to2` integrates `|M|²` over
the sphere numerically with the flux and phase-space factors, including the
factor ½ for identical final particles. The result is `λ²/(32πs)`, independent
of the mass: 38.73 nb at `√s = 10 GeV` for `λ = 1`. Without the ½ every rate
would be twice too large. The dashed line marks 1 nb, reached at `√s = 62.2 GeV`.
"""),
("code", """
nb = qft.GEV2_TO_MB * 1e6
print(f"dsigma/dOmega at sqrt(s) = 10 GeV, lambda = 1: {qft.dsigma_domega_cm(1.0, 10.0, 0.5, 0.5):.5e} GeV^-2")
roots = np.logspace(0.1, 3, 40)
sigma = np.array([qft.cross_section_2to2(lambda c: 1.0, r, 0.5, 0.5, identical_final=True) for r in roots])
sigma0 = np.array([qft.cross_section_2to2(lambda c: 1.0, r, 0.0, 0.0, identical_final=True) for r in roots])
fig, ax = plt.subplots(figsize=(6.5, 4.2))
ax.loglog(roots, sigma * nb, "o", ms=4, label="numerical, m = 0.5 GeV")
ax.loglog(roots, sigma0 * nb, "-", label="numerical, m = 0")
ax.loglog(roots, 2 * sigma0 * nb, ":", label="forgetting the identical-particle ½")
ax.axhline(1.0, color="k", ls="--", lw=0.8)
ax.set(xlabel="√s (GeV)", ylabel="σ (nb)", title="φ⁴ at tree level, λ = 1")
ax.legend()
plt.show()
s10 = qft.cross_section_2to2(lambda c: 1.0, 10.0, 0.5, 0.5, identical_final=True)
print(f"sigma(10 GeV) = {s10:.5e} GeV^-2 = {s10 * nb:.2f} nb;  lambda^2/(32 pi s) = {1 / (32 * np.pi * 100):.5e}")
print(f"sigma = 1 nb at sqrt(s) = {np.sqrt(nb / (32 * np.pi)):.1f} GeV")
"""),
("md", """
## A decay width

`qft.two_body_decay_width(|M|², M, m₁, m₂)` is `Γ = |p*||M|²/(8πM²)`. For a
scalar of mass 1 GeV decaying to two identical massless scalars through
`−(μ/2)Φχ²` with `μ = 0.1 GeV`, `|M|² = μ²` and `Γ = μ²/(32πM) = 9.947 × 10⁻⁵ GeV`,
a lifetime `ħ/Γ = 6.62 × 10⁻²¹ s`. Giving the daughters a mass closes the
phase space at threshold, `2m = M`.
"""),
("code", """
mu, big_m = 0.1, 1.0
gamma = qft.two_body_decay_width(mu**2, big_m, 0.0, 0.0, identical=True)
tau = qft.HBAR / (gamma * 1e9 * qft.EV)
print(f"Gamma = {gamma:.4e} GeV, tau = hbar/Gamma = {tau:.3e} s")
md = np.linspace(0, 0.5, 200)
fig, ax = plt.subplots(figsize=(6, 3.8))
ax.plot(md, [qft.two_body_decay_width(mu**2, big_m, x, x, identical=True) for x in md])
ax.set(xlabel="daughter mass m (GeV)", ylabel="Γ (GeV)", title="Φ → χχ, M = 1 GeV, μ = 0.1 GeV")
plt.show()
"""),
("md", """
## Try this

- Show that `∫dΠ₂ = 1/(8π)` for two massless particles at any `√s` with
  `qft.two_body_phase_space`.
- Give `qft.cross_section_2to2` an angle-dependent `|M|²`, for example
  `lambda c: 1 + c**2`, and compare with the analytic integral.
- Lower the number of Monte Carlo points (`n=`) and check that the error bars
  scale as `1/√n`.
- Prove `s + t + u = Σm²` numerically for random masses and angles.
"""),
]
