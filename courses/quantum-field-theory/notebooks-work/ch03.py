SLUG = "canonical-quantization"
TITLE = "Canonical Quantization of the Free Scalar Field"
ANCHOR = "chapter-3--canonical-quantization-of-the-free-scalar-field"
INTRO = """
Quantizing a field means quantizing its normal modes. This notebook builds the
Hamiltonian of three coupled oscillators in a truncated Fock basis and checks
that its spectrum is that of independent modes. It then sums the zero-point
energies of a massless chain and extracts the Casimir energy `−π/(24L)` in two
ways that disagree about everything divergent: a lattice and an exponential
cutoff.
"""

# sections merged into notebook cells (body cells stay within 4-8)
GROUPS = [[0, 1], [2, 3], [4]]

CELLS = [
("md", """
## Three coupled oscillators are three independent modes

`qft.chain_fock_hamiltonian(K, nmax)` writes `H = Σ½π² + ½φᵀKφ` for a chain
with stiffness matrix `K` in the occupation basis of the *uncoupled* sites,
truncated at `nmax` levels per site. For three massless sites with fixed ends
(`a = 1`) and `nmax = 12` that is a 1728 × 1728 matrix. Its spectrum should be
`E₀ + Σ_k n_k ω_k`, with `E₀ = ½Σω_k = 2.013670` and `ω_k` the square roots of
the eigenvalues of `K`. The level diagram compares the two.
"""),
("code", """
import itertools
kmat = qft.lattice_kg_stiffness(3, 1.0, 0.0, periodic=False)
omega = np.sqrt(np.linalg.eigvalsh(kmat))
levels = np.linalg.eigvalsh(qft.chain_fock_hamiltonian(kmat, 12))[:10]
e0 = omega.sum() / 2
fock = sorted(e0 + np.dot(n, omega) for n in itertools.product(range(5), repeat=3))[:10]
print("normal modes:", np.round(omega, 6), "  E0 = sum(omega)/2 =", round(e0, 6))
print("exact diagonalization  :", np.round(levels, 6))
print("E0 + sum n_k omega_k   :", np.round(fock, 6))

fig, ax = plt.subplots(figsize=(5, 5))
for e in levels:
    ax.hlines(e, 0, 1, color="C0")
for e in fock:
    ax.hlines(e, 1.4, 2.4, color="C1")
ax.set(xticks=[0.5, 1.9], xticklabels=["exact H\\n(1728 states)", "E0 + n·ω"], ylabel="energy",
       title="lowest ten levels")
plt.show()
"""),
("md", """
The truncation is the only approximation. Two quanta in a normal mode need
higher site levels, so the error in the ground state and in a two-quantum
level falls as `nmax` grows:
"""),
("code", """
nmaxes = range(4, 13)
err0, err3 = [], []
for nmax in nmaxes:
    lv = np.linalg.eigvalsh(qft.chain_fock_hamiltonian(kmat, nmax))[:4]
    err0.append(abs(lv[0] - fock[0]))
    err3.append(abs(lv[3] - fock[3]))
fig, ax = plt.subplots(figsize=(6, 4))
ax.semilogy(list(nmaxes), err0, "o-", label="ground state")
ax.semilogy(list(nmaxes), err3, "s-", label="fourth level (two quanta in mode 1)")
ax.set(xlabel="levels per site, nmax", ylabel="|exact − Fock prediction|", title="truncation error")
ax.legend()
plt.show()
"""),
("md", """
## The Casimir energy on a lattice

For `N` interior sites with fixed ends, `L = (N + 1)a`, and
`qft.casimir_lattice_energy(N)` sums `½ω_j` from the eigenvalues of `K`. The
closed form (`qft.casimir_lattice_closed_form`) expands as
`E₀ = 2L/(πa²) − 1/(2a) − π/(24L) − π³a²/(5760L³) + …`. Subtracting the bulk and
boundary terms and multiplying by `L` should leave `−π/24 = −0.1309`.
"""),
("code", """
ns = np.unique(np.logspace(1, np.log10(400), 25).astype(int))
finite_l = []
for n in ns:
    length = n + 1.0
    e0 = qft.casimir_lattice_energy(n)
    assert abs(e0 - qft.casimir_lattice_closed_form(n)) < 1e-8
    finite_l.append((e0 - 2 * length / np.pi + 0.5) * length)
fig, ax = plt.subplots(figsize=(6.5, 4))
ax.semilogx(ns + 1, finite_l, "o", label="eigenvalue sum: L (E0 − 2L/π + 1/2)")
lgrid = np.logspace(1, np.log10(401), 200)
ax.semilogx(lgrid, -np.pi / 24 - np.pi**3 / (5760 * lgrid**2), "k-", lw=0.8, label="−π/24 − π³/(5760 L²)")
ax.axhline(-np.pi / 24, color="gray", ls="--", label="−π/24")
ax.set(xlabel="L (units of a)", ylabel="L × finite part", title="massless chain with fixed ends")
ax.legend()
plt.show()
print(f"N = {ns[-1]}: L x finite part = {finite_l[-1]:.7f};  -pi/24 = {-np.pi / 24:.7f}")
"""),
("md", """
## The same number from an exponential cutoff

`qft.casimir_cutoff_energy(L, ε)` sums `½Σ ω_n e^{−εω_n}` with `ω_n = nπ/L`.
It diverges as `L/(2πε²)` when `ε → 0`, a bulk energy density that is
completely different from the lattice's `2/(πa²)`. What remains after
subtracting it, `qft.casimir_cutoff_finite_part`, converges to the same
`−π/(24L)`. Zeta regularization gets there in one line, `(π/2L)ζ(−1)` with
`ζ(−1) = −1/12`.
"""),
("code", """
from scipy import special
eps = np.logspace(-3, -0.3, 30)
total = np.array([qft.casimir_cutoff_energy(1.0, e) for e in eps])
finite = np.array([qft.casimir_cutoff_finite_part(1.0, e) for e in eps])
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
axes[0].loglog(eps, total, label="E(L = 1, ε)")
axes[0].loglog(eps, 1 / (2 * np.pi * eps**2), "k--", label="bulk L/(2πε²)")
axes[0].set(xlabel="ε", ylabel="regulated zero-point energy", title="the divergent sum")
axes[0].legend()
axes[1].semilogx(eps, finite, "o", ms=3, label="E − L/(2πε²)")
t = np.pi * eps
axes[1].semilogx(eps, -np.pi / 24 + np.pi / 2 * (t**2 / 240 - t**4 / 6048), "k-", lw=0.8,
                 label="−π/24 + (π/2)(t²/240 − t⁴/6048)")
axes[1].axhline(-np.pi / 24, color="gray", ls="--")
axes[1].set(xlabel="ε", ylabel="finite part", title="what is left: −π/(24L)")
axes[1].legend(fontsize=8)
plt.tight_layout()
plt.show()
print(f"finite part at eps = 1e-3: {qft.casimir_cutoff_finite_part(1.0, 1e-3):.7f};  -pi/24 = {-np.pi / 24:.7f}")
print(f"zeta(-1) = {special.zeta(-1.0):.8f}")
"""),
("md", """
## The force does not care about the regulator

The Casimir energy `−π/(24L)` depends on `L`, so the two points attract with
`F = −π/(24L²)`. Both regulators give it, as the plot of `L × finite part`
against `L` at fixed cutoff shows: the lattice (fixed `a = 1`) and the
exponential cutoff (fixed `ε = 0.05`) converge to the same line once `L` is
large compared with the cutoff length.
"""),
("code", """
lengths = np.arange(5, 81, 5)
lat = [(qft.casimir_lattice_energy(int(l) - 1) - 2 * l / np.pi + 0.5) * l for l in lengths]
cut = [qft.casimir_cutoff_finite_part(float(l), 0.05) * l for l in lengths]
fig, ax = plt.subplots(figsize=(6.5, 4))
ax.plot(lengths, lat, "o", label="lattice, a = 1")
ax.plot(lengths, cut, "s", mfc="none", label="exponential cutoff, ε = 0.05")
ax.axhline(-np.pi / 24, color="gray", ls="--", label="−π/24")
ax.set(xlabel="L", ylabel="L × (E − divergent terms)", title="two regulators, one Casimir energy")
ax.legend()
plt.show()
"""),
("md", """
## Try this

- Use a periodic ring instead (`qft.lattice_kg_stiffness(N, 1.0, 0.0)`): its
  zero-point energy is `cot(π/(2N))` and the Casimir coefficient is `−π/6`,
  four times the Dirichlet value.
- Restore units: `−πħc/(24L)` at `L = 1 μm` is −0.02583 eV, close to `k_B T` at
  room temperature. Compute it with `qft.HBARC_MEV_FM`.
- Plot `E₀ − 2L/(πa²)` for the lattice against `L`: it tends to the boundary
  energy `−1/(2a)`, which does not depend on `L` and so exerts no force.
- Replace the smooth cutoff by a sharp one, `n ≤ ΛL/π`, and plot the finite part
  against `L`: it jumps.
"""),
]
