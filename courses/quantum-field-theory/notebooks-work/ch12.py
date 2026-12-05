SLUG = "symmetry-breaking"
TITLE = "Symmetry Breaking: Goldstone Bosons and the Higgs Mechanism"
ANCHOR = "chapter-12--symmetry-breaking-goldstone-bosons-and-the-higgs-mechanism"
INTRO = """
A Lagrangian can be symmetric while its ground state is not. This notebook
minimizes the O(N) Mexican-hat potential from random starts, counts the
massless modes of the Hessian at whatever vacuum the minimizer finds
(`N − 1` Goldstone bosons, whatever the direction), gives a gauge field a mass
`ev` in the Abelian Higgs model, and builds the electroweak gauge-boson mass
matrix from `(α(M_Z), G_F, M_Z)`: one massless photon, two degenerate W's and
a Z, with `ρ = 1`.
"""

# sections merged into notebook cells (body cells stay within 4-8)
GROUPS = [[0, 1], [2], [3]]

CELLS = [
("md", """
## The Mexican hat

`qft.mexican_hat_potential(φ, μ, λ) = −½μ²|φ|² + ¼λ|φ|⁴` for a real N-vector.
Its minima form a sphere `|φ| = v = μ/√λ`. `qft.mexican_hat_minimum` minimizes
it with BFGS from a seeded random start: each seed lands at a different point
of the circle (here N = 2, `μ = 2`, `λ = 0.5`, so `v = 2√2`). The symmetry
picks no direction; the start does.
"""),
("code", """
mu, lam = 2.0, 0.5
x = np.linspace(-4.5, 4.5, 301)
X, Y = np.meshgrid(x, x)
V = qft.mexican_hat_potential(np.stack([X, Y], axis=-1), mu, lam)
fig, ax = plt.subplots(figsize=(5.5, 5))
cs = ax.contourf(X, Y, V, levels=30, cmap="viridis")
fig.colorbar(cs, ax=ax, label="V(φ)")
for seed in range(8):
    v = qft.mexican_hat_minimum(2, mu, lam, seed=seed)
    ax.plot(*v, "wo", mec="k")
    print(f"seed {seed}: vacuum = ({v[0]:+.6f}, {v[1]:+.6f}), |v| = {np.linalg.norm(v):.8f}")
ax.add_patch(plt.Circle((0, 0), mu / np.sqrt(lam), fill=False, color="w", ls="--"))
ax.set(xlabel="φ₁", ylabel="φ₂", aspect="equal", title="O(2) potential and eight numerical vacua")
plt.show()
print("mu/sqrt(lam) =", mu / np.sqrt(lam))
"""),
("md", """
## Counting Goldstone bosons

`qft.mexican_hat_spectrum(N)` diagonalizes the finite-difference Hessian
(`qft.hessian_fd`) at the numerical minimum. Nothing in it knows which modes
"should" be massless, yet for every N it finds `N − 1` zero eigenvalues (to the
`10⁻⁵` finite-difference noise) and one at `2μ² = 8`: `m_h = √2μ`. For `N = 1`
the symmetry `φ → −φ` is discrete and there are no flat directions.
"""),
("code", """
fig, ax = plt.subplots(figsize=(6.5, 4))
for n in range(1, 7):
    m2 = qft.mexican_hat_spectrum(n, mu, lam, seed=n)
    zeros = int(np.sum(np.abs(m2) < 1e-5))
    ax.plot([n] * len(m2), m2, "o", color="C0")
    print(f"N = {n}: m^2 = {np.round(m2, 6) + 0},  massless modes {zeros}")
ax.axhline(2 * mu**2, color="gray", ls=":", label="2μ²")
ax.set(xlabel="N", ylabel="mass² of the fluctuation modes", title="O(N) → O(N−1): N − 1 Goldstones")
ax.legend()
plt.show()
"""),
("md", """
## The Abelian Higgs mechanism

Gauge the U(1) of a complex scalar. `qft.gauge_boson_mass_matrix` builds
`M²_ab = Φ₀†{X_a, X_b}Φ₀` from generators that include their couplings; for one
generator `X = e` and the vacuum `Φ₀ = v/√2` it gives `m_A = ev` (1.5 for
`e = 0.3`, `v = 5`). The would-be Goldstone becomes the photon's longitudinal
polarization. The Higgs mass is `√2μ = √(2λ)v`, so `m_A/m_h = e/√(2λ)`; when it is
below 1 the coherence length `1/m_h` is shorter than the penetration depth
`1/m_A`, a type II superconductor.
"""),
("code", """
e, v = 0.3, 5.0
m2 = qft.gauge_boson_mass_matrix([e * np.eye(1)], [v / np.sqrt(2)])
print(f"e = {e}, v = {v}: m_A = {np.sqrt(m2[0, 0]):.6f}  (e v = {e * v})")
es = np.linspace(0.05, 1.0, 50)
fig, ax = plt.subplots(figsize=(6.5, 4))
for vv in (1.0, 2.5, 5.0):
    ax.plot(es, [np.sqrt(qft.gauge_boson_mass_matrix([x * np.eye(1)], [vv / np.sqrt(2)])[0, 0]) for x in es],
            label=f"v = {vv}")
ax.set(xlabel="gauge coupling e", ylabel="photon mass m_A", title="m_A = e v")
ax.legend()
plt.show()
lam_h = 0.1
print(f"e = {e}, lambda = {lam_h}: m_A/m_h = e/sqrt(2 lambda) = {e / np.sqrt(2 * lam_h):.4f}")
"""),
("md", """
## Electroweak masses at tree level

`qft.electroweak_vev()` gives `v = (√2 G_F)^{−1/2} = 246.22 GeV`.
`qft.electroweak_tree_level(α(M_Z))` takes `α(M_Z) = 1/128.9`, `G_F` and `M_Z` as
inputs and returns the couplings and the four generators acting on the Higgs
doublet; the 4 × 4 mass matrix of `(W¹, W², W³, B)` at
`qft.higgs_doublet_vacuum(v)` then has one zero (the photon), two degenerate W
masses `gv/2 = 79.96 GeV` and the input `M_Z`. The ratio
`ρ = m_W²/(m_Z² cos²θ_W)` is 1. The measured `m_W = 80.377 GeV` is 0.52% above
the tree value; with the low-energy `α = 1/137.036` the prediction would be
80.94 GeV, too high. The running of α is the largest correction.
"""),
("code", """
vev = qft.electroweak_vev()
ew = qft.electroweak_tree_level(1 / 128.9)
w, vecs = np.linalg.eigh(qft.gauge_boson_mass_matrix(ew["generators"], qft.higgs_doublet_vacuum(vev)))
masses = np.sqrt(np.clip(w, 0, None))
sw2 = ew["sin2_theta_w"]
print(f"v = {vev:.2f} GeV;  sin^2 theta_W = {sw2:.4f}, g = {ew['g']:.4f}, g' = {ew['g_prime']:.4f}")
print("masses of the four mass eigenstates (GeV):", np.round(masses, 4))
print(f"rho = {masses[1]**2 / (masses[3]**2 * (1 - sw2)):.8f}")
photon = vecs[:, 0] * np.sign(vecs[3, 0])
print(f"photon = {photon[2]:.4f} W3 + {photon[3]:.4f} B;  sin theta_W = {np.sqrt(sw2):.4f}, cos theta_W = {np.sqrt(1 - sw2):.4f}")

from scipy import constants as sc
m_w_measured = sc.physical_constants["W to Z mass ratio"][0] * qft.M_Z_GEV
inv_alpha = np.linspace(125, 140, 61)
m_w = [qft.electroweak_tree_level(1 / x)["m_w"] for x in inv_alpha]
fig, ax = plt.subplots(figsize=(6.5, 4))
ax.plot(inv_alpha, m_w, label="tree-level m_W from (α, G_F, M_Z)")
ax.axhline(m_w_measured, color="k", ls="--", label=f"measured {m_w_measured:.3f} GeV")
ax.axvline(128.9, color="C1", ls=":", label="1/α(M_Z)")
ax.axvline(1 / qft.ALPHA, color="C2", ls=":", label="1/α(0)")
ax.set(xlabel="1/α used as input", ylabel="m_W (GeV)", title="which α? the running matters")
ax.legend(fontsize=8)
plt.show()
"""),
("md", """
## Try this

- A complex triplet with a U(3)-invariant potential is a real 6-vector with
  O(6) symmetry: check that `qft.mexican_hat_spectrum(6)` has five zero modes.
- With `m_h = 125.2 GeV`, find the doublet's `λ = m_h²/(2v²)` and `μ = m_h/√2`.
- Show that `Q = T₃ + Y = diag(1, 0)` annihilates `qft.higgs_doublet_vacuum(v)`,
  and that the photon row of the mass matrix vanishes.
- Count degrees of freedom before and after breaking: 4 (doublet) + 4 × 2
  (massless vectors) against 1 (h) + 3 × 3 (W⁺, W⁻, Z) + 2 (photon).
"""),
]
