SLUG = "dirac-field"
TITLE = "The Dirac Field"
ANCHOR = "chapter-7--the-dirac-field"
INTRO = """
The gamma matrices, the spinors `u` and `v`, and the anticommutators that make
the Dirac Hamiltonian bounded below. This notebook checks the Clifford algebra
and the trace theorems over every index combination, verifies the spin sums,
shows that a spinor needs a `4π` rotation to come back to itself while a vector
needs `2π`, measures how far a boost is from unitary, and then quantizes a
small 1 + 1-dimensional Dirac field both ways: as fermions, whose ground
state is the filled sea, and as bosons, whose energy has no floor.
"""

# sections merged into notebook cells (body cells stay within 4-8)
GROUPS = [[0, 1], [2], [3]]

CELLS = [
("md", """
## The algebra, checked everywhere

`qft.dirac_gamma_matrices(rep)` returns `γ⁰…γ³` in the Dirac or the Weyl
representation; `qft.dirac_gamma5` and `qft.feynman_slash` complete the set.
The cell checks `{γ^μ, γ^ν} = 2g^{μν}` and the trace theorems
`Tr γ^μγ^ν = 4g^{μν}`, the four-gamma trace, and
`Tr γ^μγ^νγ^ργ^σγ⁵ = −4iε^{μνρσ}` (with `ε^{0123} = +1`) for all 16 + 256 + 256
index combinations at once.
"""),
("code", """
import itertools
g_metric = qft.METRIC
eye4 = np.eye(4)
for rep in ("dirac", "weyl"):
    g = qft.dirac_gamma_matrices(rep)
    g5 = qft.dirac_gamma5(rep)
    cliff = max(np.abs(g[m] @ g[n] + g[n] @ g[m] - 2 * g_metric[m, n] * eye4).max()
                for m in range(4) for n in range(4))
    anti5 = max(np.abs(g5 @ g[m] + g[m] @ g5).max() for m in range(4))
    print(f"{rep:5s}: max Clifford deviation {cliff:.1e}, max |{{g5, g^mu}}| {anti5:.1e}, g5^2 = 1: {np.allclose(g5 @ g5, eye4)}")

g, g5 = qft.dirac_gamma_matrices(), qft.dirac_gamma5()
tr2 = np.einsum("mab,nba->mn", g, g)
tr4 = np.einsum("mab,nbc,rcd,sda->mnrs", g, g, g, g)
tr4_5 = np.einsum("mab,nbc,rcd,sde,ea->mnrs", g, g, g, g, g5)
G = g_metric
want4 = 4 * (np.einsum("mn,rs->mnrs", G, G) - np.einsum("mr,ns->mnrs", G, G) + np.einsum("ms,nr->mnrs", G, G))
eps = np.zeros((4, 4, 4, 4))
for perm in itertools.permutations(range(4)):
    eps[perm] = np.linalg.det(np.eye(4)[list(perm)])     # sign of the permutation
print("Tr g^mu g^nu = 4 g^{mu nu}:            max dev", np.abs(tr2 - 4 * G).max())
print("Tr of four gammas:                     max dev", np.abs(tr4 - want4).max())
print("Tr g g g g g5 = -4i eps^{mu nu rho sigma}: max dev", np.abs(tr4_5 + 4j * eps).max())
"""),
("md", """
## Spinors and spin sums

`qft.dirac_spinor_u(p, m, s)` and `qft.dirac_spinor_v(p, m, s)` are normalized
to `ūu = 2m`, `v̄v = −2m`, and `qft.dirac_spin_sum` adds `u ū` or `v v̄` over the
two spins. Every QED trace calculation rests on `Σ u ū = p̸ + m` and
`Σ v v̄ = p̸ − m`. The cell checks them at seeded random momenta and masses,
and also `v = iγ²u*`.
"""),
("code", """
rng = np.random.default_rng(7)
worst = 0.0
for _ in range(20):
    p3, m = rng.normal(size=3), rng.uniform(0.1, 2.0)
    p = np.r_[np.sqrt(m**2 + p3 @ p3), p3]
    slash = qft.feynman_slash(p)
    dev_u = np.abs(qft.dirac_spin_sum(p3, m, "u") - (slash + m * eye4)).max()
    dev_v = np.abs(qft.dirac_spin_sum(p3, m, "v") - (slash - m * eye4)).max()
    dev_c = max(np.abs(1j * g[2] @ np.conj(qft.dirac_spinor_u(p3, m, s)) - qft.dirac_spinor_v(p3, m, s)).max()
                for s in (0, 1))
    worst = max(worst, dev_u, dev_v, dev_c)
print("largest deviation over 20 random momenta (spin sums and v = i g^2 u*):", f"{worst:.1e}")
p3, m = np.array([0.3, -0.7, 1.1]), 0.8
u = qft.dirac_spinor_u(p3, m, 0)
print("ubar u =", np.round(qft.dirac_bar(u) @ u, 10), "  2m =", 2 * m)
"""),
("md", """
## A spinor needs 720°

`qft.spinor_transformation(ω)` exponentiates the generators `S^{μν}`, and
`qft.vector_transformation(ω)` does the same in the vector representation. For
a rotation by `θ` about z (`ω₁₂ = −ω₂₁ = θ`), the vector comes back at
`θ = 2π`, the spinor only at `4π`: at `2π`, `S = −1`. For a boost along x with
rapidity `η` (`ω₀₁ = η`), `S` is not unitary: `S†S = S² = cosh η + α_x sinh η`,
so `max|S†S − 1| = sinh η`. What stays invariant is `S†γ⁰S = γ⁰`, which is why
`ψ̄ψ` uses `ψ̄ = ψ†γ⁰`.
"""),
("code", """
angles = np.linspace(0, 4 * np.pi, 161)
spin, vec = [], []
for th in angles:
    w = np.zeros((4, 4))
    w[1, 2], w[2, 1] = th, -th
    spin.append(qft.spinor_transformation(w)[0, 0])
    vec.append(qft.vector_transformation(w)[1, 1])
etas = np.linspace(0, 2, 41)
nonunitary, invariant = [], []
for eta in etas:
    w = np.zeros((4, 4))
    w[0, 1], w[1, 0] = eta, -eta
    S = qft.spinor_transformation(w)
    nonunitary.append(np.abs(S.conj().T @ S - eye4).max())
    invariant.append(np.abs(S.conj().T @ g[0] @ S - g[0]).max())
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
axes[0].plot(angles / np.pi, np.real(spin), label="Re S₁₁ (spinor)")
axes[0].plot(angles / np.pi, vec, "--", label="Λ¹₁ (vector)")
axes[0].set(xlabel="rotation angle / π", title="rotation about z")
axes[0].legend()
axes[1].plot(etas, nonunitary, label="max |S†S − 1|")
axes[1].plot(etas, np.sinh(etas), "k:", label="sinh η")
axes[1].plot(etas, invariant, label="max |S†γ⁰S − γ⁰|")
axes[1].set(xlabel="rapidity η", title="boost along x")
axes[1].legend()
plt.tight_layout()
plt.show()
w = np.zeros((4, 4)); w[1, 2], w[2, 1] = 2 * np.pi, -2 * np.pi
print("S(2 pi) = -1:", np.allclose(qft.spinor_transformation(w), -eye4),
      "  Lambda(2 pi) = +1:", np.allclose(qft.vector_transformation(w), eye4))
"""),
("md", """
## Fermions have a floor, bosons do not

Take the free Dirac field in 1 + 1 dimensions, `h(k) = kσ_x + mσ_z`, with three
momenta `k = 2πn/L`, `n = −1, 0, 1` (`L = 10`, `m = 0.5`): six modes.
`qft.lattice_dirac_fock_hamiltonian` builds the second-quantized `H` on the
`2⁶ = 64`-dimensional fermionic Fock space with Jordan–Wigner operators
(`qft.jordan_wigner_annihilators`). `H` conserves the particle number `N`, so
each `N` sector can be diagonalized separately. The fermionic minimum is reached
at `N = 3`, the filled Dirac sea with `E₀ = −Σ_k √(k² + m²)`, and the cheapest
excitation costs `m`. Bosons in the same modes could all pile into the lowest
level, `E = −0.803N`, without limit.
"""),
("code", """
L, m = 10.0, 0.5
ks = 2 * np.pi * np.array([-1, 0, 1]) / L
H, N, single = qft.lattice_dirac_fock_hamiltonian(ks, m)
cs = qft.jordan_wigner_annihilators(6)
car = max(np.abs(qft.anticommutator(cs[i], qft.dagger(cs[j])) - (i == j) * np.eye(64)).max()
          for i in range(6) for j in range(6))
print("single-particle energies:", np.round(single, 6), f"  max |{{c_i, c_j^dag}} - delta_ij| = {car:.1e}")
print("[H, N] = 0:", np.allclose(qft.commutator(H, N), 0))
counts = np.rint(np.diag(N).real).astype(int)
nvals = np.arange(7)
fermi = []
for n in nvals:
    idx = np.where(counts == n)[0]
    fermi.append(np.linalg.eigvalsh(H[np.ix_(idx, idx)])[0])
bose = -nvals * np.abs(single).max()
fig, ax = plt.subplots(figsize=(6.5, 4))
ax.plot(nvals, fermi, "o-", label="fermions: min E in each N sector")
ax.plot(nvals, bose, "s--", label="bosons: −N E_max (no floor)")
ax.set(xlabel="particle number N", ylabel="lowest energy", title="six-mode Dirac field, L = 10, m = 0.5")
ax.legend()
plt.show()
e_all = np.linalg.eigvalsh(H)
print(f"ground state E0 = {e_all[0]:.7f};  -sum sqrt(k^2 + m^2) = {-np.sum(np.sqrt(ks**2 + m**2)):.7f}")
print(f"gap above the sea = {e_all[1] - e_all[0]:.6f} (= m)")
"""),
("md", """
## Try this

- Add momenta: `n = −2 … 2` gives ten modes and a 1024-dimensional Fock space.
  Is the ground state still the half-filled sea?
- Evaluate `Σ_s u ū` at rest and compare with `m(1 + γ⁰)`.
- Check `Tr[(p̸ + m)(q̸ + m)] = 4(p·q + m²)` for two random on-shell momenta.
- Show numerically that `1, γ^μ, σ^{μν}, γ^μγ⁵, γ⁵` (16 matrices) have rank 16
  when flattened.
"""),
]
