SLUG = "time-reversal"
TITLE = "Symmetries, Conservation Laws and Time Reversal"
ANCHOR = "chapter-2--symmetries-conservation-laws-and-time-reversal"
INTRO = r"""
Symmetry operators as matrices you can apply. This notebook shows the
spinor sign of a 2π rotation, then builds random time-reversal-invariant
Hamiltonians and watches Kramers' theorem pair up every level when
`Θ² = −1` and do nothing when `Θ² = +1`. It follows the levels along a
T-even parameter and under a T-odd magnetic field, draws the parity
selection rule of Exercise 4 as a checkerboard of matrix elements, and
sweeps the crystal field of Exercise 6. The operators come from `aqm.py`.
"""

CELLS = [
    ("md", r"""
## A rotation by 2π

`aqm.rotation_operator(j, axis, θ)` is `exp(−iθ n·J)`. Its normalized trace
(the character) is plotted against `θ` for four spins, about the tilted
axis `(1, 2, 3)` used in Exercise 1. Integer spins come back to `+1` at
`θ = 2π`; half-integer spins come back to `−1` and need `4π`.
"""),
    ("code", r"""
axis = (1, 2, 3)
angles = np.linspace(0, 4 * np.pi, 241)
fig, ax = plt.subplots(figsize=(8, 4))
for j in (0.5, 1, 1.5, 2):
    chi = [np.trace(aqm.rotation_operator(j, axis, a)).real / (2 * j + 1) for a in angles]
    ax.plot(angles / np.pi, chi, label=f"j = {j}")
    d = aqm.rotation_operator(j, axis, 2 * np.pi)
    print(f"j = {j}: D(2 pi) = {np.real(d[0, 0]):+.0f} x identity, "
          f"max deviation {np.max(np.abs(d - d[0, 0] * np.eye(d.shape[0]))):.1e}")
ax.axvline(2, color="gray", lw=0.8, ls=":")
ax.set(xlabel="rotation angle θ / π", ylabel="Tr D(θ) / (2j + 1)",
       title="rotations about (1, 2, 3): spinors need 4π")
ax.legend()
plt.show()
"""),
    ("md", r"""
## Kramers pairs in random Hamiltonians

`aqm.random_time_reversal_invariant_hamiltonian(U, rng)` symmetrizes a
random Hermitian matrix with its time reverse `U H* U†`, so that
`Θ = U K` commutes with it. Two six-dimensional systems are compared, with
200 samples each from seed 2: spin ½ with three orbitals (`Θ² = −1`) and
spin 1 with two orbitals (`Θ² = +1`). The histograms show all spacings
between neighbouring levels, in units of the mean spacing. For spin ½ half
of them are exactly zero, the Kramers partners. For spin 1 there is no
zero, and small spacings are rare: levels of a real symmetric matrix repel.
"""),
    ("code", r"""
u_half = aqm.kron(np.eye(3), aqm.time_reversal_unitary(0.5))
u_one = aqm.kron(np.eye(2), aqm.time_reversal_unitary(1))
for name, u in [("spin 1/2 x 3 orbitals", u_half), ("spin 1 x 2 orbitals", u_one)]:
    print(f"{name}: Theta^2 = U U* = {np.real(np.diag(u @ u.conj()))[0]:+.0f}")

rng = np.random.default_rng(2)
spacings = {}
for name, u in [("spin 1/2 x 3 orbitals", u_half), ("spin 1 x 2 orbitals", u_one)]:
    gaps, pairs = [], []
    for _ in range(200):
        e = np.linalg.eigvalsh(aqm.random_time_reversal_invariant_hamiltonian(u, rng))
        gaps.append(np.diff(e))
        pairs.append(aqm.kramers_pair_splittings(e))
    gaps = np.concatenate(gaps)
    spacings[name] = gaps / gaps.mean()
    if "1/2" in name:
        print(f"  {name}: largest splitting within the pairs (E1, E2), (E3, E4), ...: {np.max(np.abs(pairs)):.1e}")
    else:
        print(f"  {name}: smallest spacing between any two levels: {gaps.min():.1e}")

v = rng.normal(size=(1000, 2)) + 1j * rng.normal(size=(1000, 2))
overlap = [abs(np.vdot(x, aqm.apply_antiunitary(aqm.time_reversal_unitary(0.5), x))) / np.vdot(x, x).real for x in v]
print(f"1000 random spinors: max |<v|Theta v>|/<v|v> = {max(overlap):.1e} (Theta has no eigenvectors)")

fig, axes = plt.subplots(1, 2, figsize=(11, 3.8), sharey=True)
for ax, (name, s) in zip(axes, spacings.items()):
    ax.hist(s, bins=np.linspace(0, 4, 41), color="C0" if "1/2" in name else "C1")
    ax.set(xlabel="level spacing / mean spacing", title=name)
axes[0].set_ylabel("count")
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## Levels along a path, with and without a magnetic field

Take two T-invariant Hamiltonians `H₁, H₂` and follow
`H(λ) = H₁ cos λ + H₂ sin λ`. Every `H(λ)` is T-invariant. For spin ½ the
levels move in rigid pairs (left; each curve is two levels). For spin 1 they repel and never cross
(middle). On the right, a Zeeman term `b S_z` is added to one spin-½
Hamiltonian. `aqm.time_reverse_operator` confirms that it is T-odd, and
the doublets split linearly in `b`: only a magnetic field lifts Kramers
degeneracy.
"""),
    ("code", r"""
rng = np.random.default_rng(7)
lam = np.linspace(0, np.pi, 121)
fig, axes = plt.subplots(1, 3, figsize=(13, 4))
for ax, (name, u) in zip(axes[:2], [("spin 1/2 x 3 orbitals", u_half), ("spin 1 x 2 orbitals", u_one)]):
    h1 = aqm.random_time_reversal_invariant_hamiltonian(u, rng)
    h2 = aqm.random_time_reversal_invariant_hamiltonian(u, rng)
    levels = np.array([np.linalg.eigvalsh(np.cos(x) * h1 + np.sin(x) * h2) for x in lam])
    ax.plot(lam, levels, color="C0" if "1/2" in name else "C1", lw=1.2)
    ax.set(xlabel="λ", ylabel="energy", title=f"{name}: T-even path")

zeeman = aqm.kron(np.eye(3), aqm.SIGMA_Z / 2)
print("Theta S_z Theta^-1 = -S_z:", np.allclose(aqm.time_reverse_operator(u_half, zeeman), -zeeman))
h0 = aqm.random_time_reversal_invariant_hamiltonian(u_half, rng)
b = np.linspace(0, 1, 101)
levels = np.array([np.linalg.eigvalsh(h0 + x * zeeman) for x in b])
axes[2].plot(b, levels, color="C2", lw=1.2)
axes[2].set(xlabel="field b", ylabel="energy", title="spin 1/2 x 3 orbitals + b S_z")
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## Parity selection rules on a grid (Exercise 4)

The oscillator `V = x²/2` on the grid of Exercise 4 (1200 points, a box of
length 24) has eigenstates of alternating parity. The left panel is
`|⟨m|x|n⟩|` for the first eight states, the right `|⟨m|x²|n⟩|`. The odd
operator `x` connects only states of opposite parity, the even `x²` only
states of equal parity, so each matrix is a checkerboard. The printed
elements are the three of Exercise 4.
"""),
    ("code", r"""
x, h = aqm.grid(1200, 24.0)
energies, psi = aqm.eigenstates(aqm.fd_hamiltonian(0.5 * x**2, h), k=8, h=h)
x_mat = psi.T @ (x[:, None] * psi) * h
x2_mat = psi.T @ (x[:, None] ** 2 * psi) * h
print(f"|<0|x|1>| = {abs(x_mat[0, 1]):.6f}   |<0|x|2>| = {abs(x_mat[0, 2]):.1e}   |<0|x^2|2>| = {abs(x2_mat[0, 2]):.6f}")

fig, axes = plt.subplots(1, 2, figsize=(10, 4.3))
for ax, mat, name in [(axes[0], x_mat, "|⟨m|x|n⟩|"), (axes[1], x2_mat, "|⟨m|x²|n⟩|")]:
    im = ax.imshow(np.abs(mat), cmap="viridis")
    ax.set(xlabel="n", ylabel="m", title=name)
    fig.colorbar(im, ax=ax, shrink=0.85)
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## A spin-1 ion in a low-symmetry crystal (Exercise 6)

`H = D S_z² + E(S_x² − S_y²)` is quadratic in `S`, so it is T-even. With
`D = 1` the cell sweeps the rhombic term `E`. At `E = 0` the `m = ±1` pair
is degenerate by axial symmetry; any `E` splits it, which Kramers allows
because `Θ² = +1` for spin 1. The dot marks `E = 0.2`.
"""),
    ("code", r"""
sx, sy, sz = aqm.angular_momentum_matrices(1)
u1 = aqm.time_reversal_unitary(1)
def crystal_field(d, e):
    return d * sz @ sz + e * (sx @ sx - sy @ sy)
print("H is T-invariant:", np.allclose(aqm.time_reverse_operator(u1, crystal_field(1, 0.2)), crystal_field(1, 0.2)))
print("levels at D = 1, E = 0.2:", np.round(np.linalg.eigvalsh(crystal_field(1, 0.2)), 6))

e_vals = np.linspace(0, 0.5, 101)
levels = np.array([np.linalg.eigvalsh(crystal_field(1.0, e)) for e in e_vals])
fig, ax = plt.subplots(figsize=(6.5, 4))
ax.plot(e_vals, levels)
ax.plot([0.2] * 3, np.linalg.eigvalsh(crystal_field(1, 0.2)), "ko")
ax.set(xlabel="rhombic term E (D = 1)", ylabel="energy", title="spin 1 in a crystal field")
plt.show()
"""),
    ("md", r"""
## Try this

- Use `aqm.time_reversal_unitary(0.5, 0.5, 0.5)` (three spins ½) and
  `(0.5, 0.5)` (two) in the Kramers cell: the parity of the number of
  half-integer spins decides, not the dimension.
- Exercise 5: diagonalize `aqm.heisenberg_dimer()` and check that it
  commutes with the total spin built from `aqm.kron`.
- Exercise 7: check with `aqm.apply_antiunitary` that `(|1⟩ + |−1⟩)/√2`,
  `i|0⟩` and `i(|1⟩ − |−1⟩)/√2` are invariant under spin-1 time reversal.
- Add `b S_z` to the spin-1 crystal field and watch which levels move
  linearly and which quadratically.
"""),
]
