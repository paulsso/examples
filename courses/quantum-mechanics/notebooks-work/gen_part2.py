"""Chapters 7-12 of the quantum-mechanics notebooks (cell lists for gen_notebooks.py)."""

CH7 = dict(
    n=7, slug="ch07-two-level-systems",
    title="Dirac Notation and Two-Level Systems",
    anchor="chapter-7--dirac-notation-and-two-level-systems",
    intro="""\
Matrices as quantum mechanics: the spectral theorem and the propagator
`U(t) = e^{−iHt/ħ}` for a random Hermitian matrix, Rabi oscillations of a
driven two-level system and their dependence on the detuning, an avoided
crossing, and the arbitrary phases that make raw eigenvectors from two
solvers disagree. Units `ħ = 1`, times in `1/Ω`, except for one SI π pulse.""",
    cells=[
("md", """\
## The spectral theorem and U(t)

`random_hermitian(6, seed=7)` is a reproducible test matrix. Its eigenvectors
form a basis (`Σ|n⟩⟨n| = 1`), it is rebuilt from `Σ E_n|n⟩⟨n|`, and
`unitary_propagator` gives `U(t)` from the same decomposition. Left: `U†U`
stays the identity to round-off for every `t`. Right: the populations of a
state in the original basis slosh around, but always add to one."""),
("code", """\
H = qm.random_hermitian(6, seed=7)
w, v = qm.eigenstates(H)
print("eigenvalues:", np.round(w, 4))
print(f"completeness error {np.abs(v @ qm.dagger(v) - np.eye(6)).max():.1e}, "
      f"spectral reconstruction error {np.abs((v * w) @ qm.dagger(v) - H).max():.1e}")

ts = np.linspace(0, 20, 401)
psi0 = np.zeros(6, dtype=complex)
psi0[0] = 1.0
unitarity, populations = [], []
for t in ts:
    U = qm.unitary_propagator(H, t)
    unitarity.append(np.abs(qm.dagger(U) @ U - np.eye(6)).max())
    populations.append(np.abs(U @ psi0)**2)
populations = np.array(populations)

fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
ax[0].semilogy(ts, np.maximum(unitarity, 1e-17))
ax[0].set_xlabel("t")
ax[0].set_ylabel("max |U†U − 1|")
ax[1].stackplot(ts, populations.T, labels=[f"|⟨{i}|ψ(t)⟩|²" for i in range(6)])
ax[1].set_xlabel("t")
ax[1].set_ylim(0, 1)
ax[1].legend(fontsize=7, loc="upper right")
plt.tight_layout()
plt.show()
print("U(1) U(1.5) = U(2.5):",
      np.allclose(qm.unitary_propagator(H, 1.0) @ qm.unitary_propagator(H, 1.5), qm.unitary_propagator(H, 2.5)))"""),
("md", """\
## Rabi oscillations

In the rotating frame the driven two-level system is
`H = (ħ/2)(Ωσ_x + Δσ_z)` (`rabi_hamiltonian`), with the detuning
`Δ = ω − ω₀`. Starting in `|g⟩`, the
excited population follows Rabi's formula
`P(t) = Ω²/(Ω² + Δ²) · sin²(√(Ω² + Δ²) t/2)`: lines from `rabi_probability`,
dots from `evolve`. Detuned by `Δ = Ω/2`, at most 80% of the population is
transferred, and the oscillation is faster."""),
("code", """\
t = np.linspace(0, 20, 401)
g = np.array([1, 0], dtype=complex)
plt.figure(figsize=(10, 4))
for delta in (0.0, 0.5, 1.0, 2.0):
    line, = plt.plot(t, qm.rabi_probability(t, 1.0, delta), label=f"Δ = {delta} Ω")
    H = qm.rabi_hamiltonian(1.0, delta)
    dots = t[::10]
    plt.plot(dots, [abs(qm.evolve(H, g, s)[1])**2 for s in dots], "o", ms=3, color=line.get_color())
plt.xlabel("t (1/Ω)")
plt.ylabel("P_e(t)")
plt.legend(loc="upper right")
plt.show()
H = qm.rabi_hamiltonian(1.0, 0.5)
t_max = np.pi / np.sqrt(1.25)
print(f"Delta = 0.5: P at t = pi/sqrt(Omega^2 + Delta^2) = {abs(qm.evolve(H, g, t_max)[1])**2:.12f}")"""),
("md", """\
## The detuning–time map

Scanning the detuning gives the Rabi "chevron": on resonance the population
inverts completely at the π pulse `Ωt = π`; off resonance the oscillation is
faster and never complete, and its maximum `Ω²/(Ω² + Δ²)` is a Lorentzian in
`Δ`."""),
("code", """\
detunings = np.linspace(-5, 5, 201)
times = np.linspace(0, 12, 241)
chevron = qm.rabi_probability(times[None, :], 1.0, detunings[:, None])
fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
im = ax[0].imshow(chevron, origin="lower", aspect="auto", extent=(0, 12, -5, 5))
ax[0].set_xlabel("t (1/Ω)")
ax[0].set_ylabel("Δ / Ω")
plt.colorbar(im, ax=ax[0], label="P_e")
ax[1].plot(detunings, 1 / (1 + detunings**2), label="P_max = Ω²/(Ω² + Δ²)")
ax[1].plot(detunings, chevron.mean(axis=1), label="time average over 0 ≤ t ≤ 12")
ax[1].set_xlabel("Δ / Ω")
ax[1].legend()
plt.tight_layout()
plt.show()"""),
("md", """\
## An avoided crossing

For `H(ε) = [[ε/2, V], [V, −ε/2]]` the uncoupled levels `±ε/2` cross, but the
eigenvalues from `two_level_energies` do not: the minimum gap is `2|V|`, 0.6
for `V = 0.3`. The colour shows the weight of the lower eigenvector on the
diabatic state `|2⟩`; it changes character across the crossing."""),
("code", """\
V = 0.3
eps = np.linspace(-2, 2, 4001)
E_minus, E_plus = qm.two_level_energies(eps / 2, -eps / 2, V)
gap = E_plus - E_minus
print(f"minimum gap {gap.min():.6f} at eps = {eps[np.argmin(gap)]:+.4f}")

sample = eps[::80]
weights = [abs(qm.eigenstates(np.array([[e / 2, V], [V, -e / 2]]))[1][1, 0])**2 for e in sample]
plt.figure(figsize=(8, 4.5))
plt.plot(eps, eps / 2, "k:", lw=1)
plt.plot(eps, -eps / 2, "k:", lw=1, label="diabatic ±ε/2")
plt.plot(eps, E_plus, "gray")
plt.plot(eps, E_minus, "gray")
lower = qm.two_level_energies(sample / 2, -sample / 2, V)[0]
sc = plt.scatter(sample, lower, c=weights, cmap="coolwarm", zorder=3)
plt.colorbar(sc, label="weight of lower state on |2⟩")
plt.xlabel("ε")
plt.ylabel("energy")
plt.legend()
plt.show()"""),
("md", """\
## Eigenvectors have no phase

`numpy.linalg.eigh` and `numpy.linalg.eig` return the same eigenvectors up to
arbitrary phases. Comparing raw columns fails; comparing `|⟨u|v⟩|` or the
projectors `|v⟩⟨v|` succeeds, and so does comparing the columns after
`fix_eigenvector_gauge`."""),
("code", """\
H = qm.random_hermitian(6, seed=7)
w1, v1 = np.linalg.eigh(H)
w2, v2 = np.linalg.eig(H)
v2 = v2[:, np.argsort(w2.real)]
print("relative phases of the columns (rad):", np.round(np.angle(np.sum(v1.conj() * v2, axis=0)), 3))
print(f"raw columns:         max difference {np.abs(v1 - v2).max():.2e}")
print(f"|<u|v>| per column:  max deviation from 1 {np.abs(np.abs(np.sum(v1.conj() * v2, axis=0)) - 1).max():.1e}")
proj = lambda v: np.einsum("ik,jk->kij", v, v.conj())
print(f"projectors:          max difference {np.abs(proj(v1) - proj(v2)).max():.1e}")
print(f"after gauge fixing:  max difference "
      f"{np.abs(qm.fix_eigenvector_gauge(v1) - qm.fix_eigenvector_gauge(v2)).max():.1e}")"""),
("md", """\
## A π pulse in SI units

A resonant drive with `Ω/2π = 1 MHz` inverts the population after
`t = π/Ω = 0.500 μs`. The same functions work in SI when `hbar = qm.HBAR`
is passed."""),
("code", """\
Omega = 2 * np.pi * 1e6                          # rad/s
H_si = qm.rabi_hamiltonian(Omega, 0.0, hbar=qm.HBAR)
t_si = np.linspace(0, 2e-6, 201)
P_si = [abs(qm.evolve(H_si, g, s, hbar=qm.HBAR)[1])**2 for s in t_si]
plt.figure(figsize=(7, 3.2))
plt.plot(t_si * 1e6, P_si)
plt.axvline(np.pi / Omega * 1e6, color="k", ls=":")
plt.xlabel("t (μs)")
plt.ylabel("P_e")
plt.show()
print(f"pi pulse: t = {np.pi / Omega * 1e6:.3f} us, "
      f"P = {abs(qm.evolve(H_si, g, np.pi / Omega, hbar=qm.HBAR)[1])**2:.12f}")"""),
("md", """\
## Try this

- For `Δ = Ω = 1`, find the largest excited-state probability and the first
  time it is reached (Exercise 2) by reading the curve, then check it against
  `qm.rabi_probability`.
- Put a complex coupling `V = 0.3j` into the avoided crossing. What changes?
- Build a Hermitian matrix with a degenerate eigenvalue,
  `Q, _ = np.linalg.qr(qm.random_hermitian(6))` and
  `H = Q @ np.diag([1, 1, 2, 3, 4, 5]) @ Q.conj().T`: which comparisons of
  eigenvectors still work?"""),
    ])


CH8 = dict(
    n=8, slug="ch08-spin",
    title="Spin One-Half",
    anchor="chapter-8--spin-one-half",
    intro="""\
Spin one-half with 2×2 matrices: the Pauli algebra, states on the Bloch
sphere and Larmor precession drawn in 3D, measurement statistics along a
tilted axis, a chain of Stern–Gerlach filters that turns a beam around, the
sign flip of a spinor under a 360° rotation, and the precession frequencies
of the electron and the proton in laboratory fields.""",
    cells=[
("md", """\
## The Pauli algebra

`σ_iσ_j = δ_ij + iε_ijkσ_k` holds exactly in floating point, since every entry
is 0, ±1 or ±i. With `S = (ħ/2)σ` from `spin_operators` it gives
`[S_x, S_y] = iħS_z` and `S² = (3/4)ħ²`."""),
("code", """\
eps = np.zeros((3, 3, 3))
eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1
eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1
worst = max(np.abs(qm.PAULI[i] @ qm.PAULI[j] - (i == j) * qm.SIGMA_0
                   - 1j * sum(eps[i, j, k] * qm.PAULI[k] for k in range(3))).max()
            for i in range(3) for j in range(3))
Sx, Sy, Sz = qm.spin_operators()
print(f"max |s_i s_j - delta_ij - i eps_ijk s_k| = {worst}")
print("[Sx, Sy] = i Sz:", np.array_equal(qm.commutator(Sx, Sy), 1j * Sz))
print("S^2 =\\n", (Sx @ Sx + Sy @ Sy + Sz @ Sz).real)"""),
("md", """\
## The Bloch sphere and Larmor precession

`spin_state(θ, φ)` is the spinor pointing along `n̂`, and `bloch_vector`
recovers `n̂ = ⟨σ⟩`. Under `H = ωS_z` the Bloch vector precesses about `z`
(blue). A field along `x`, as in a resonant drive, turns `|↑⟩` along a great
circle through the poles (orange). Both are a repeated
`unitary_propagator` step."""),
("code", """\
def trajectory(H, psi, t_end, steps=200):
    U = qm.unitary_propagator(H, t_end / steps)
    out = []
    for _ in range(steps + 1):
        out.append(qm.bloch_vector(psi))
        psi = U @ psi
    return np.array(out)

omega = 2 * np.pi
larmor = trajectory(omega * Sz, qm.spin_state(np.pi / 3, 0.0), 1.0)
flip = trajectory(omega * Sx, qm.spin_state(0.0, 0.0), 1.0)
print("Bloch vector of |n+> at theta = 60 deg:", np.round(qm.bloch_vector(qm.spin_state(np.pi / 3, 0.0)), 6))

fig = plt.figure(figsize=(12, 5))
ax = fig.add_subplot(1, 2, 1, projection="3d")
u, v = np.mgrid[0:2 * np.pi:30j, 0:np.pi:15j]
ax.plot_wireframe(np.cos(u) * np.sin(v), np.sin(u) * np.sin(v), np.cos(v), color="gray", lw=0.3)
ax.plot(*larmor.T, lw=2, label="H = ωS_z from θ = 60°")
ax.plot(*flip.T, lw=2, label="H = ωS_x from |↑⟩")
ax.set_box_aspect((1, 1, 1))
ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_zlabel("z")
ax.legend(fontsize=8)
ax2 = fig.add_subplot(1, 2, 2)
tt = np.linspace(0, 1, 201)
for i, name in enumerate("xyz"):
    ax2.plot(tt, larmor[:, i], label=f"⟨σ_{name}⟩, Larmor")
ax2.set_xlabel("t (periods)")
ax2.legend()
plt.tight_layout()
plt.show()"""),
("md", """\
## Measurement along a tilted axis

A spin prepared along `+z` and analyzed along an axis at angle `Θ` gives `+`
with probability `cos²(Θ/2)`, the expectation of `spin_projector`. The dots
are seeded simulated runs of 1000 particles each."""),
("code", """\
rng = np.random.default_rng(0)
angles = np.linspace(0, np.pi, 13)
up = qm.spin_state(0.0, 0.0)
p_plus = np.array([qm.expectation(qm.spin_projector(th, 0.0), up).real for th in angles])
counts = rng.binomial(1000, p_plus) / 1000
th = np.linspace(0, np.pi, 200)
plt.figure(figsize=(7, 3.5))
plt.plot(np.degrees(th), np.cos(th / 2)**2, "k", label="cos²(Θ/2)")
plt.plot(np.degrees(angles), counts, "o", label="1000 particles per angle")
plt.xlabel("analyzer angle Θ (deg)")
plt.ylabel("fraction '+'")
plt.legend()
plt.show()
print(f"Theta = 120 deg: P(+) = {qm.expectation(qm.spin_projector(2 * np.pi / 3, 0.0), up).real:.6f}")"""),
("md", """\
## Stern–Gerlach filters in series

Three magnets: `+z`, then the `+x` output of an `x` analyzer, then `z`. The
`x` filter passes `½`, and a quarter of the original beam comes out `−z`
although none entered that way. With `N` filters whose axes step from `z` to
`−z`, the beam is turned around with probability `cos^{2N}(π/(2N))`, which
tends to 1 (0.759148 for `N = 9`); with no intermediate filter the `−z`
output is exactly zero."""),
("code", """\
def chain(axes_theta, psi):
    prob = 1.0
    for th in axes_theta:
        phi = qm.spin_projector(th, 0.0) @ psi
        p = np.vdot(phi, phi).real
        prob *= p
        if p == 0:
            return 0.0
        psi = phi / np.sqrt(p)
    return prob

print(f"z+ -> x+ -> z-: {chain([np.pi / 2, np.pi], up):.4f}   z+ -> z-: {chain([np.pi], up):.4f}")
Ns = np.arange(1, 41)
through = [chain(np.pi * np.arange(1, N + 1) / N, up) for N in Ns]
plt.figure(figsize=(7, 3.5))
plt.plot(Ns, through, "o", label="projector chain")
plt.plot(Ns, np.cos(np.pi / (2 * Ns))**(2 * Ns), "k", lw=1, label="cos²ᴺ(π/(2N))")
plt.xlabel("number of filters N")
plt.ylabel("fraction leaving as −z")
plt.legend()
plt.show()
print(f"N = 9: {through[8]:.6f}")"""),
("md", """\
## A spinor is not a vector

`spin_rotation(ϑ, n̂) = cos(ϑ/2) − i sin(ϑ/2) n̂·σ`. Rotate `|+x⟩` about `z`:
the Bloch vector returns after `2π`, but the spinor's components have changed
sign. Only a `4π` rotation restores the state."""),
("code", """\
plus_x = qm.spin_state(np.pi / 2, 0.0)
theta_rot = np.linspace(0, 4 * np.pi, 401)
states = np.array([qm.spin_rotation(t, [0, 0, 1]) @ plus_x for t in theta_rot])
bloch_x = [qm.bloch_vector(s)[0] for s in states]
plt.figure(figsize=(9, 3.8))
plt.plot(theta_rot / np.pi, np.sqrt(2) * states[:, 0].real, label="√2 Re ψ↑")
plt.plot(theta_rot / np.pi, np.sqrt(2) * states[:, 1].real, "--", label="√2 Re ψ↓")
plt.plot(theta_rot / np.pi, bloch_x, "k", lw=1, label="⟨σ_x⟩")
for m in (2, 4):
    plt.axvline(m, color="gray", ls=":")
plt.xlabel("rotation angle (units of π)")
plt.legend()
plt.show()
print("R(2 pi) =\\n", np.round(qm.spin_rotation(2 * np.pi, [1, 1, 0]), 12))"""),
("md", """\
## Larmor frequencies in the laboratory

`gyromagnetic_ratio(g, μ)` gives `|γ| = |g|μ/ħ`, and `larmor_frequency` the
precession frequency `γB/2π`. The electron (about 28.0 GHz/T) sets the scale
of ESR: an X-band spectrometer at 0.35 T works near 9.8 GHz. The proton
(42.58 MHz/T) sets that of NMR: a 3 T MRI scanner works near 127.7 MHz."""),
("code", """\
gamma_e = qm.gyromagnetic_ratio(qm.G_ELECTRON, qm.MU_B)
gamma_p = qm.gyromagnetic_ratio(qm.G_PROTON, qm.MU_N)
B = np.linspace(0, 3.5, 200)
fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
ax[0].plot(B, qm.larmor_frequency(gamma_e, B) / 1e9)
ax[0].plot(0.35, qm.larmor_frequency(gamma_e, 0.35) / 1e9, "ko")
ax[0].set_title("electron")
ax[0].set_xlabel("B (T)")
ax[0].set_ylabel("f (GHz)")
ax[1].plot(B, qm.larmor_frequency(gamma_p, B) / 1e6)
ax[1].plot(3.0, qm.larmor_frequency(gamma_p, 3.0) / 1e6, "ko")
ax[1].set_title("proton")
ax[1].set_xlabel("B (T)")
ax[1].set_ylabel("f (MHz)")
plt.tight_layout()
plt.show()
print(f"electron: {qm.larmor_frequency(gamma_e, 1.0) / 1e9:.6f} GHz/T, at 0.35 T {qm.larmor_frequency(gamma_e, 0.35) / 1e9:.4f} GHz")
print(f"proton:   {qm.larmor_frequency(gamma_p, 1.0) / 1e6:.5f} MHz/T, at 3 T {qm.larmor_frequency(gamma_p, 3.0) / 1e6:.3f} MHz")
print(f"gamma_e / gamma_p = {gamma_e / gamma_p:.3f}")"""),
("md", """\
## Try this

- Add a field along `x` to the Larmor Hamiltonian, `ω(S_z + 0.5 S_x)`: about
  which axis does the Bloch vector precess now?
- Compute the neutron's precession time in a 10 mT field with
  `physical_constants["neutron g factor"]` and `qm.MU_N` (Exercise 3). How
  long does the `4π` rotation of the neutron interferometer take?
- Rotate about an axis that is not `z`: is the `−1` after `2π` the same?"""),
    ])


CH9 = dict(
    n=9, slug="ch09-angular-momentum",
    title="Angular Momentum in Three Dimensions",
    anchor="chapter-9--angular-momentum-in-three-dimensions",
    intro="""\
Angular momentum from its commutators alone: the matrices for any `j`, the
outcomes of an `L_x` measurement in a state of definite `L_z`, the shapes of
the spherical harmonics and their orthonormality by exact quadrature, the
radial equation with its centrifugal barrier for the 3D oscillator, and the
vector model's cone, which never closes. Units `ħ = 1`.""",
    cells=[
("md", """\
## Matrices for any j

`angular_momentum_matrices(j)` builds `J_x, J_y, J_z` from the ladder
recipe, in the basis `m = j, …, −j`. They satisfy `[J_i, J_j] = iε_ijkJ_k` to
round-off, `J²` is `j(j + 1)` times the identity, and `J_x` has the same
spectrum as `J_z`. For `j = ½` they are the Pauli matrices over two."""),
("code", """\
print(" j     dim  max|[Jx,Jy] - iJz|   J^2 eigenvalues     J_x spectrum")
for j in (0.5, 1, 1.5, 2, 2.5, 3):
    Jx, Jy, Jz = qm.angular_momentum_matrices(j)
    err = max(np.abs(qm.commutator(Jx, Jy) - 1j * Jz).max(),
              np.abs(qm.commutator(Jy, Jz) - 1j * Jx).max(),
              np.abs(qm.commutator(Jz, Jx) - 1j * Jy).max())
    j2 = np.linalg.eigvalsh(Jx @ Jx + Jy @ Jy + Jz @ Jz)
    spec = np.linalg.eigvalsh(Jx)[::-1]
    print(f"{j:4}  {Jx.shape[0]:3}   {err:.1e}           {j2.min():.4f}..{j2.max():.4f}     "
          + " ".join(f"{s:+.2f}" for s in spec))
print("j = 1/2 gives sigma/2:", all(np.allclose(J, s / 2) for J, s in zip(qm.angular_momentum_matrices(0.5), qm.PAULI)))"""),
("md", """\
## L_x has no value in |l, m⟩

In a state of definite `L_z` a measurement of `L_x` still returns one of
`−l … l`, with probabilities `|⟨x-eigenvector|l, m⟩|²`. For `l = 2` the
distributions are symmetric (`⟨L_x⟩ = 0`), and their spread
`ΔL_x = √((l(l + 1) − m²)/2)` is smallest for `m = ±l`, but never zero."""),
("code", """\
l = 2
Jx, Jy, Jz = qm.angular_momentum_matrices(l)
wx, vx = np.linalg.eigh(Jx)
fig, ax = plt.subplots(1, 2 * l + 1, figsize=(14, 2.8), sharey=True)
for i, m in enumerate(range(l, -l - 1, -1)):
    state = np.zeros(2 * l + 1, dtype=complex)
    state[i] = 1.0
    probs = np.abs(vx.conj().T @ state)**2
    ax[i].bar(wx, probs)
    ax[i].set_title(f"|2, {m:+d}⟩: ΔL_x = {qm.operator_spread(Jx, state):.3f}", fontsize=9)
    ax[i].set_xlabel("L_x outcome")
ax[0].set_ylabel("probability")
plt.tight_layout()
plt.show()"""),
("md", """\
## The spherical harmonics

`spherical_harmonic(l, m, θ, φ)` wraps `scipy.special.sph_harm_y`, with the
degree first and the polar angle first. Each panel is `|Y_l^m(θ, 0)|²` as a
polar plot in the `x–z` plane, with `z` up. Below, the overlap matrix of all
25 harmonics with `l ≤ 4` from `spherical_harmonic_gram`: with 6 × 10
quadrature points it is the identity to round-off; with too few points in
`θ` it is not."""),
("code", """\
theta = np.linspace(0, np.pi, 181)
fig, axes = plt.subplots(4, 4, figsize=(11, 10), subplot_kw=dict(projection="polar"))
for l in range(4):
    for m in range(4):
        ax = axes[l, m]
        if m > l:
            ax.set_axis_off()
            continue
        r = np.abs(qm.spherical_harmonic(l, m, theta, 0.0))**2
        ax.plot(theta, r, "C0")
        ax.plot(-theta, r, "C0")
        ax.set_theta_zero_location("N")
        ax.set_xticklabels([])
        ax.set_yticklabels([])
        ax.set_title(f"l = {l}, m = {m}", fontsize=9)
plt.tight_layout()
plt.show()

G, labels = qm.spherical_harmonic_gram(4)
print(f"{len(labels)} harmonics, max |G - I| = {np.abs(G - np.eye(len(labels))).max():.1e}")
for n_theta in (3, 4, 5, 6):
    Gs, _ = qm.spherical_harmonic_gram(4, n_theta=n_theta)
    print(f"  {n_theta} Gauss-Legendre points in cos(theta): max |G - I| = {np.abs(Gs - np.eye(25)).max():.1e}")"""),
("md", """\
## The radial equation and the centrifugal barrier

With `ψ = R(r)Y_l^m` and `u = rR`, the 3D problem becomes Chapter 4's
one-dimensional one on a half-line, with the barrier `l(l + 1)/(2r²)`
(`centrifugal_potential`) added. For the isotropic oscillator
`V = r²/2`, `radial_levels_uniform` reproduces `E = 2n_r + l + 3/2`; levels
with the same `N = 2n_r + l` coincide even for different `l`, so the
degeneracy is `(N + 1)(N + 2)/2`."""),
("code", """\
r = np.linspace(0.02, 4.5, 400)
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
for l in range(4):
    ax[0].plot(r, r**2 / 2 + qm.centrifugal_potential(l, r), label=f"l = {l}")
ax[0].set_ylim(0, 10)
ax[0].set_xlabel("r")
ax[0].set_ylabel("V_eff(r) = r²/2 + l(l + 1)/(2r²)")
ax[0].legend()

for l in range(5):
    E, u, rr, h = qm.radial_levels_uniform(lambda s: s**2 / 2, l, 10.0, 1500, k=3)
    for e in E[E < 7.9]:
        ax[1].hlines(e, l - 0.35, l + 0.35)
        ax[1].text(l + 0.38, e, f"×{2 * l + 1}", va="center", fontsize=8)
    print(f"l = {l}: " + "  ".join(f"{e:.6f}" for e in E))
for N in range(6):
    ax[1].axhline(N + 1.5, color="gray", ls=":", lw=0.8)
    ax[1].text(4.9, N + 1.5, f"N = {N}: {(N + 1) * (N + 2) // 2} states", va="bottom", fontsize=8)
ax[1].set_xlim(-0.6, 6.4)
ax[1].set_ylim(0.8, 8)
ax[1].set_xlabel("l")
ax[1].set_ylabel("E (ħω)")
plt.tight_layout()
plt.show()"""),
("md", """\
## The vector model's cone

Even for `m = l` the components `L_x` and `L_y` do not vanish, so `L` never
points along `z`: the smallest cone angle is `arccos(l/√(l(l + 1)))`
(`vector_model_angle`), 45° at `l = 1` and 17.5° at `l = 10`. It shrinks
only like `1/√l`. The state `|l, l⟩` saturates Robertson's bound
`ΔL_xΔL_y ≥ |⟨L_z⟩|/2 = l/2`."""),
("code", """\
ls = np.arange(1, 41)
angle = np.degrees(qm.vector_model_angle(ls, ls))
products = []
for l in range(1, 11):
    Jx, Jy, Jz = qm.angular_momentum_matrices(l)
    top = np.zeros(2 * l + 1, dtype=complex)
    top[0] = 1.0
    products.append(qm.operator_spread(Jx, top) * qm.operator_spread(Jy, top))
fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
ax[0].plot(ls, angle, "o", ms=4, label="arccos(l/√(l(l + 1)))")
ax[0].plot(ls, np.degrees(1 / np.sqrt(ls)), "k--", label="1/√l (rad)")
ax[0].set_xlabel("l")
ax[0].set_ylabel("cone half-angle (deg)")
ax[0].legend()
ax[1].plot(range(1, 11), products, "o", label="ΔL_x ΔL_y in |l, l⟩")
ax[1].plot(range(1, 11), np.arange(1, 11) / 2, "k--", label="l/2")
ax[1].set_xlabel("l")
ax[1].legend()
plt.tight_layout()
plt.show()
print(f"cone angle: l = 1 {angle[0]:.2f} deg, l = 10 {angle[9]:.2f} deg")"""),
("md", """\
## Try this

- For `j = 1`, find the eigenvector of `J_x` with eigenvalue `+1` and the
  probabilities of `m = 1, 0, −1` when `J_z` is measured (Exercise 2).
- Try `qm.angular_momentum_matrices(1.25)`: why must it fail?
- Replace the oscillator by a finite spherical well in the radial solver and
  find the depth at which the first `l = 0` state appears (Chapter 4,
  Exercise 4)."""),
    ])


CH10 = dict(
    n=10, slug="ch10-hydrogen",
    title="The Hydrogen Atom",
    anchor="chapter-10--the-hydrogen-atom",
    intro="""\
Hydrogen from its closed forms and from a numerical radial solver: the
radial probability densities and their mean radii, the level diagram with
Lyman α (vacuum only) and the Balmer lines in vacuum and in air, the
logarithmic grid that resolves the nucleus and the outer shells at once, and
the cusp that makes a uniform grid treat `s` states badly. Atomic units
(`a₀`, hartree) unless eV or nm are stated.""",
    cells=[
("md", """\
## Radial probability densities

`hydrogen_radial_function(n, l, r)` is the normalized `R_nl`; the probability
of finding the electron between `r` and `r + dr` is `r²R_nl² dr`. The dotted
lines are `⟨r⟩ = (3n² − l(l + 1))/2` from `hydrogen_mean_radius`: 1.5 `a₀`
for 1s, 6 for 2s, 5 for 2p. A state has `n − l − 1` radial nodes."""),
("code", """\
r = np.linspace(0, 80, 8000)
dr = r[1] - r[0]
fig, ax = plt.subplots(2, 1, figsize=(10, 6), sharex=True)
for i, (n, l, name) in enumerate([(1, 0, "1s"), (2, 0, "2s"), (2, 1, "2p"),
                                  (3, 0, "3s"), (3, 1, "3p"), (3, 2, "3d")]):
    P = r**2 * qm.hydrogen_radial_function(n, l, r)**2
    a = ax[0] if n < 3 else ax[1]
    line, = a.plot(r, P, label=f"{name}: ⟨r⟩ = {qm.hydrogen_mean_radius(n, l)} a₀")
    a.axvline(qm.hydrogen_mean_radius(n, l), color=line.get_color(), ls=":")
    print(f"{name}: norm {np.sum(P) * dr:.6f}, <r> {np.sum(r * P) * dr:.6f}")
for a in ax:
    a.set_ylabel("r² R²")
    a.legend()
    a.set_xlim(0, 32)
ax[1].set_xlabel("r (a₀)")
plt.tight_layout()
plt.show()"""),
("md", """\
## Levels and lines

`hydrogen_energy_ev` gives `−13.6057 eV · Z²/n²`, scaled by the reduced-mass
factor for a finite nucleus. All `l` of a shell are degenerate. Photons from
`hydrogen_line_nm` are vacuum wavelengths: Lyman α at 121.568 nm, Hα at
656.470 nm. Tables quote wavelengths above 200 nm in standard air, which puts
Hα at 656.288 nm; always say which medium you mean."""),
("code", """\
ns = np.arange(1, 7)
E = qm.hydrogen_energy_ev(ns, nuclear_mass=qm.M_P)
print(f"mu/m_e = {qm.reduced_mass_factor(qm.M_P):.9f}, E_1 = {E[0]:.6f} eV "
      f"(infinite mass {qm.hydrogen_energy_ev(1):.6f} eV)")

fig, ax = plt.subplots(1, 2, figsize=(13, 5))
for n, e in zip(ns, E):
    for l in range(min(n, 4)):
        ax[0].hlines(e, l - 0.3, l + 0.3)
    if n <= 3:
        ax[0].text(3.45, e, f"n = {n}", va="center", fontsize=8)
for (lo, hi, col) in [(1, 2, "C4"), (2, 3, "C3"), (2, 4, "C2"), (2, 5, "C0")]:
    x0 = 0.0 if lo == 1 else 1.0
    ax[0].annotate("", xy=(x0 + 0.1 * hi, E[lo - 1]), xytext=(x0 + 0.1 * hi, E[hi - 1]),
                   arrowprops=dict(arrowstyle="->", color=col))
ax[0].set_xticks(range(4), ["s", "p", "d", "f"])
ax[0].set_ylabel("energy (eV)")
ax[0].set_title("Lyman α (violet), Balmer (red, green, blue)")

print(" line         vacuum (nm)   air (nm)")
for upper in range(3, 9):
    vac = qm.hydrogen_line_nm(2, upper)
    air = vac / qm.air_refractive_index(vac)
    ax[1].axvline(air, color=plt.cm.turbo((air - 380) / 300), lw=2)
    print(f" Balmer {upper}->2   {vac:9.3f}   {air:9.3f}")
lyman = qm.hydrogen_line_nm(1, 2)
print(f" Lyman  2->1   {lyman:9.3f}   (vacuum UV: no air wavelength)")
ax[1].set_xlim(370, 680)
ax[1].set_yticks([])
ax[1].set_xlabel("air wavelength (nm)")
ax[1].set_title("the Balmer series in the visible")
plt.tight_layout()
plt.show()"""),
("md", """\
## A radial solver on a logarithmic grid

1s varies on the scale `a₀/Z` at the nucleus while `n = 4` reaches 40 `a₀`.
`radial_levels_log` puts points uniformly in `x = ln r`, which crowds them
near the nucleus, and solves a generalized eigenproblem in shift-invert
form. It reproduces `−1/(2n²)` hartree for every `l`, and each eigenvector
has `n − l − 1` nodes (`count_radial_nodes`)."""),
("code", """\
fig, ax = plt.subplots(1, 2, figsize=(13, 4.2))
print(" state   E (log grid)       -1/(2n^2)        nodes")
for l in range(4):
    E, u, rg, dx = qm.radial_levels_log(lambda s: -1 / s, l, k=4 - l, n=4000)
    for i, e in enumerate(E):
        n = l + 1 + i
        print(f" {n}{'spdf'[l]}    {e:.10f}   {-1 / (2 * n**2):.10f}   {qm.count_radial_nodes(u[:, i])}")
        if l == 0:
            ax[0].plot(rg, u[:, i], label=f"{n}s, log grid")
            ax[0].plot(rg, rg * qm.hydrogen_radial_function(n, 0, rg), "k:", lw=1)
ax[0].set_xlim(0, 30)
ax[0].set_xlabel("r (a₀)")
ax[0].set_ylabel("u(r) = rR(r)   (dotted: closed form)")
ax[0].legend()

rg, dx = qm.log_grid(4000)
ax[1].loglog(rg[1:], np.diff(rg), label="spacing of the log grid")
ax[1].axhline(30 / 1500, color="k", ls="--", label="a uniform grid with as many points over 30 a₀")
ax[1].set_xlabel("r (a₀)")
ax[1].set_ylabel("local spacing (a₀)")
ax[1].legend()
plt.tight_layout()
plt.show()"""),
("md", """\
## The cusp on a uniform grid

On a uniform grid starting at `r = 0` (`radial_levels_uniform`), the 1s
energy is far worse than the 2p energy, and too high. The Dirichlet wall
extends `u` as an odd function whose second derivative jumps at the origin,
the kink of `e^{−Zr}` at the nucleus. The errors follow `+h²/8` for 1s and
`−h²/384` for 2p, a factor 48 apart."""),
("code", """\
hs, err_1s, err_2p = [], [], []
for h_target in (0.08, 0.04, 0.02, 0.01):
    n = int(round(30.0 / h_target)) - 1
    e1, _, _, h = qm.radial_levels_uniform(lambda s: -1 / s, 0, 30.0, n, k=1)
    e2, _, _, _ = qm.radial_levels_uniform(lambda s: -1 / s, 1, 30.0, n, k=1)
    hs.append(h)
    err_1s.append(e1[0] + 0.5)
    err_2p.append(e2[0] + 0.125)
    print(f"h = {h:.4f}: 1s error {err_1s[-1]:+.4e} (h^2/8 = {h**2 / 8:.4e}), "
          f"2p error {err_2p[-1]:+.4e} (-h^2/384 = {-h**2 / 384:.4e})")
hs = np.array(hs)
plt.figure(figsize=(6.5, 4))
plt.loglog(hs, err_1s, "o", label="1s: E_h − E")
plt.loglog(hs, hs**2 / 8, "k--", lw=1, label="h²/8")
plt.loglog(hs, -np.array(err_2p), "s", label="2p: −(E_h − E)")
plt.loglog(hs, hs**2 / 384, "k:", lw=1, label="h²/384")
plt.xlabel("h (a₀)")
plt.ylabel("|error| (hartree)")
plt.legend()
plt.show()"""),
("md", """\
## Try this

- He⁺: pass `z=2` and the α-particle mass to `qm.hydrogen_line_nm` for the
  `2 → 1` line (Exercise 1).
- Integrate the 1s density beyond `2a₀` (Exercise 2).
- In the log-grid solver raise `r_min` from `1e-8` to `1e-3`: the s levels
  move up by about `2r_min/n³` (a hard sphere at the nucleus), the p levels
  hardly at all. Why?
- Replace `-1/s` by a screened potential `-np.exp(-s / 3) / s` and watch the
  `l`-degeneracy of each shell break."""),
    ])


CH11 = dict(
    n=11, slug="ch11-approximation-methods",
    title="Approximation Methods: Perturbation Theory and the Variational Principle",
    anchor="chapter-11--approximation-methods-perturbation-theory-and-the-variational-principle",
    intro="""\
Perturbation theory and the variational principle, each against an exact
answer. You will see the anharmonic oscillator's perturbation series agree,
then fail, then diverge; the linear Stark effect from degenerate
perturbation theory; a Gaussian trial state whose energy is good while its
tail is poor; and the ladder of helium energies from first-order
perturbation theory down to experiment. `ħ = m = ω = 1` for the oscillator,
atomic units for hydrogen and helium.""",
    cells=[
("md", """\
## The anharmonic oscillator: exact against perturbative

For `H = p²/2 + x²/2 + λx⁴`, `quartic_oscillator_levels` diagonalizes in a
truncated number basis; second-order perturbation theory gives
`½ + 3λ/4 − 21λ²/8`. Second order is good at `λ = 0.01`, off by about 0.01 at
`λ = 0.1`, and gives a negative energy at `λ = 1`."""),
("code", """\
lams = np.linspace(0, 1, 51)
exact = np.array([qm.quartic_oscillator_levels(lam, size=100, k=1)[0] for lam in lams])
pt1 = 0.5 + 0.75 * lams
pt2 = pt1 - 21 / 8 * lams**2
plt.figure(figsize=(8, 4))
plt.plot(lams, exact, "k", lw=2, label="exact diagonalization")
plt.plot(lams, pt1, "--", label="first order")
plt.plot(lams, pt2, "--", label="second order")
plt.ylim(-0.5, 1.4)
plt.xlabel("λ")
plt.ylabel("E₀")
plt.legend()
plt.show()
for lam in (0.01, 0.1, 1.0):
    e = qm.quartic_oscillator_levels(lam, size=100, k=1)[0]
    print(f"lam = {lam:<5}: exact {e:.9f}, second order {0.5 + 0.75 * lam - 21 / 8 * lam**2:.7f}")"""),
("md", """\
## An asymptotic series

`rayleigh_schrodinger_series` runs the perturbation recursion to any order in
the number basis. The coefficients grow factorially, so the series has zero
radius of convergence: at fixed `λ` the terms shrink until `k ≈ 1/(3λ)` and
then grow. The best one can do is to stop at the smallest term, and the
error is then about that term's size."""),
("code", """\
order = 25
size = 4 * order + 2
x, _ = qm.oscillator_basis_xp(size + 4)
x4 = np.linalg.matrix_power(x, 4)[:size, :size]
c = qm.rayleigh_schrodinger_series(np.arange(size) + 0.5, x4, order)
print("c_0..c_4 =", c[:5])
kk = np.arange(order + 1)
fig, ax = plt.subplots(1, 2, figsize=(12, 4))
for lam in (0.02, 0.05, 0.1):
    ax[0].semilogy(kk, np.abs(c * lam**kk), "o-", ms=3, label=f"λ = {lam}")
    e = qm.quartic_oscillator_levels(lam, size=200, k=1)[0]
    ax[1].semilogy(kk, np.abs(np.cumsum(c * lam**kk) - e), "o-", ms=3, label=f"λ = {lam}")
ax[0].set_xlabel("order k")
ax[0].set_ylabel("|c_k λᵏ|")
ax[0].legend()
ax[1].set_xlabel("order k")
ax[1].set_ylabel("|partial sum − exact|")
ax[1].legend()
plt.tight_layout()
plt.show()"""),
("md", """\
## The linear Stark effect

In the degenerate `n = 2` shell the energy denominators vanish, so
`V = eFz` is diagonalized inside the shell first. `stark_matrix_n2` builds the
matrix of `z` by quadrature; its only nonzero element is
`⟨2s|z|2p₀⟩ = −3a₀`, and the level splits as `eFa₀ × (−3, 0, 0, +3)`:
linearly in the field."""),
("code", """\
Z = qm.stark_matrix_n2()
print("z in (2s, 2p0, 2p+1, 2p-1), units a0:\\n", np.round(Z, 9))
shifts = np.linalg.eigvalsh(Z)
F = np.linspace(0, 2e6, 50)                      # V/m
plt.figure(figsize=(7, 3.8))
for s in shifts:
    plt.plot(F / 1e6, s * qm.A0 * F * 1e3)       # e F z in eV is F z numerically; to meV
plt.xlabel("field F (MV/m)")
plt.ylabel("shift of the n = 2 level (meV)")
plt.show()
print(f"at F = 1 MV/m: +-{3 * qm.A0 * 1e6 * 1e3:.4f} meV")"""),
("md", """\
## The variational principle: good energy, poor tail

For the pure quartic `H = p²/2 + x⁴`, the Gaussian trial energy
`gaussian_trial_energy` is minimal at `a³ = 3/4`, with
`E* = (3/4)^{4/3} = 0.681420`, 2.0% above the exact 0.667986. The trial state
overlaps the exact one (`quartic_ground_state_on_grid`) almost perfectly,
yet on the log scale its tail is far too fat: it puts ten times too much
probability beyond `|x| = 2`."""),
("code", """\
a = np.linspace(0.3, 3, 300)
a_star, e_star = qm.gaussian_variational_ground(1.0, omega2=0.0)
e_exact = qm.quartic_oscillator_levels(1.0, omega2=0.0, size=200, k=1)[0]
xg, h, psi, e_grid = qm.quartic_ground_state_on_grid(1.0, omega2=0.0)
trial = (2 * a_star / np.pi) ** 0.25 * np.exp(-a_star * xg**2)
overlap = (np.sum(trial * psi) * h) ** 2
tail = lambda f: np.sum(f[np.abs(xg) > 2]**2) * h
print(f"a* = {a_star:.6f}, E* = {e_star:.6f}, exact {e_exact:.6f}; |<trial|exact>|^2 = {overlap:.5f}")
print(f"P(|x| > 2): exact {tail(psi):.3e}, trial {tail(trial):.3e}")

fig, ax = plt.subplots(1, 2, figsize=(12, 4))
ax[0].plot(a, qm.gaussian_trial_energy(a, 1.0, omega2=0.0), label="E(a) = a/2 + 3/(16a²)")
ax[0].axhline(e_exact, color="k", ls="--", label="exact E₀")
ax[0].plot(a_star, e_star, "ko")
ax[0].set_ylim(0.6, 1.2)
ax[0].set_xlabel("trial width parameter a")
ax[0].legend()
ax[1].semilogy(xg, psi**2, label="exact |ψ₀|²")
ax[1].semilogy(xg, trial**2, "--", label="Gaussian trial")
ax[1].set_ylim(1e-12, 2)
ax[1].set_xlim(-4, 4)
ax[1].set_xlabel("x")
ax[1].legend()
plt.tight_layout()
plt.show()"""),
("md", """\
## Helium: a ladder of approximations

A product of two hydrogenic 1s orbitals with exponent `ζ` gives
`E(ζ) = ζ² − 2Zζ + 5ζ/8` (`helium_variational_energy`). `ζ = 2` is
first-order perturbation theory (−74.83 eV); the minimum at `ζ = 27/16`
expresses screening (−77.49 eV). Letting the orbital take any shape gives the
Hartree–Fock value −2.86168 hartree (`helium_hartree`, extrapolated from two
grids). What remains to the exact −2.903724 hartree is the correlation
energy. The last rung is experiment: the two ionization energies,
24.587 + 54.418 eV, add up to −79.005 eV, within 0.01 eV of the exact
nonrelativistic value (relativity and nuclear recoil make up the rest)."""),
("code", """\
zeta = np.linspace(1.2, 2.3, 200)
e1, _, _ = qm.helium_hartree(n=3999)
e2, eps2, _ = qm.helium_hartree(n=7999)
e_hf = (4 * e2 - e1) / 3
ladder = {"first order (ζ = 2)": qm.helium_variational_energy(2.0),
          "variational (ζ = 27/16)": qm.helium_variational_energy(27 / 16),
          "Hartree–Fock": e_hf,
          "exact nonrelativistic": -2.903724,
          "measured": -(24.587387 + 54.417765) / qm.HARTREE_EV}
for name, e in ladder.items():
    print(f"{name:26s} {e:.6f} hartree  {e * qm.HARTREE_EV:8.2f} eV")

fig, ax = plt.subplots(1, 2, figsize=(12, 4))
ax[0].plot(zeta, qm.helium_variational_energy(zeta))
ax[0].plot(27 / 16, qm.helium_variational_energy(27 / 16), "ko")
ax[0].set_xlabel("orbital exponent ζ")
ax[0].set_ylabel("E(ζ) (hartree)")
for i, (name, e) in enumerate(ladder.items()):
    ax[1].hlines(e, 0, 1, color=f"C{i}", lw=2)
    va = {"exact nonrelativistic": "top", "measured": "bottom"}.get(name, "center")
    ax[1].text(1.05, e, name, va=va, fontsize=9)       # the last two nearly coincide
ax[1].set_xlim(0, 2.6)
ax[1].set_xticks([])
ax[1].set_ylabel("ground-state energy (hartree)")
plt.tight_layout()
plt.show()"""),
("md", """\
## Try this

- Plot the partial sums at `λ = 0.1` against order and mark the optimal
  truncation `k ≈ 1/(3λ)`.
- Repeat the Gaussian-trial cell with `omega2=1.0` and `lam = 0.1`: how close
  is the bound now?
- Set `z=1` in `qm.helium_variational_energy` for the hydride ion H⁻
  (Exercise 4). Does the trial predict a bound ion?
- Compute the first-order shift of oscillator level `n = 1` with
  `rayleigh_schrodinger_series(..., state=1)` (Exercise 2)."""),
    ])


CH12 = dict(
    n=12, slug="ch12-entanglement-and-bell",
    title="Identical Particles, Entanglement and Bell's Theorem",
    anchor="chapter-12--identical-particles-entanglement-and-bells-theorem",
    intro="""\
Two particles at a time. You will see the exchange "force" in the joint
density of two particles in a box, the sign of a Slater determinant, the
entanglement entropy of a family of two-qubit states, the singlet's
correlations against Bell's own local model, the CHSH combination as a
function of the measurement angles, and why Alice's measurement cannot
signal to Bob.""",
    cells=[
("md", """\
## The exchange "force"

`two_particle_box_state(1, 2, x, kind)` puts one particle in each of the two
lowest box states, as distinguishable particles, bosons or fermions. No force
acts, yet the joint densities differ: bosons bunch on the diagonal
`x₁ = x₂`, fermions vanish there. `mean_square_separation` gives
`⟨(x₁ − x₂)²⟩ = 0.103341, 0.038450, 0.168232 L²`."""),
("code", """\
x, h = qm.grid(600, 1.0, centered=False)
kinds = ("distinguishable", "boson", "fermion")
fig, ax = plt.subplots(1, 4, figsize=(16, 3.8))
for i, kind in enumerate(kinds):
    psi2 = qm.two_particle_box_state(1, 2, x, kind)
    msd = qm.mean_square_separation(psi2, x, h)
    ax[i].imshow(np.abs(psi2)**2, origin="lower", extent=(0, 1, 0, 1))
    ax[i].set_title(f"{kind}: ⟨(x₁−x₂)²⟩ = {msd:.6f}", fontsize=9)
    ax[i].set_xlabel("x₂")
    ax[i].set_ylabel("x₁")
    offsets = np.arange(-len(x) + 1, len(x))          # x₂ − x₁ = k h along the k-th diagonal
    density = [np.trace(np.abs(psi2)**2, offset=k) * h for k in offsets]
    ax[3].plot(-offsets * h, density, label=kind)
ax[3].set_xlabel("x₁ − x₂")
ax[3].set_ylabel("probability density")
ax[3].legend(fontsize=8)
plt.tight_layout()
plt.show()"""),
("md", """\
## Slater determinants

For `N` fermions `slater_determinant` evaluates `det[φ_i(x_j)]/√N!`. Swapping
two particles flips its sign; repeating an orbital makes it vanish (Pauli
exclusion)."""),
("code", """\
orb = lambda n: (lambda y: qm.box_orbital(n, y))
three = [orb(1), orb(2), orb(3)]
pos = [0.2, 0.5, 0.7]
print(f"psi(0.2, 0.5, 0.7) = {qm.slater_determinant(three, pos):+.6f}")
print(f"psi(0.5, 0.2, 0.7) = {qm.slater_determinant(three, [0.5, 0.2, 0.7]):+.6f}")
print(f"repeated orbital:    {qm.slater_determinant([orb(1), orb(1), orb(3)], pos):+.6f}")

grid2 = np.linspace(0, 1, 201)
slice_ = [[qm.slater_determinant(three, [a, b, 0.7]) for b in grid2] for a in grid2]
plt.figure(figsize=(5, 4))
plt.imshow(np.array(slice_), origin="lower", extent=(0, 1, 0, 1), cmap="RdBu")
plt.colorbar(label="Ψ(x₁, x₂, 0.7)")
plt.xlabel("x₂")
plt.ylabel("x₁")
plt.title("three fermions, third particle at 0.7")
plt.show()"""),
("md", """\
## Entanglement entropy

For `cos t|00⟩ + sin t|11⟩`, `schmidt_decomposition` gives the coefficients
`cos t` and `sin t`, and `entanglement_entropy` the entropy in bits: 0 for a
product, 0.600876 at `t = π/8`, 1 for a maximally entangled state at
`t = π/4`. The purity of the reduced state from the core's `partial_trace`
falls to ½ there."""),
("code", """\
ts = np.linspace(0, np.pi / 2, 201)
entropy, purity = [], []
for t in ts:
    psi = np.array([np.cos(t), 0, 0, np.sin(t)], dtype=complex)
    entropy.append(qm.entanglement_entropy(psi, (2, 2)))
    rho_a = qm.partial_trace(np.outer(psi, psi.conj()), (2, 2), keep=[0])
    purity.append(np.trace(rho_a @ rho_a).real)
plt.figure(figsize=(7, 3.8))
plt.plot(ts / np.pi, entropy, label="S (bits)")
plt.plot(ts / np.pi, purity, label="Tr ρ_A²")
plt.xlabel("t / π")
plt.legend()
plt.show()
singlet = qm.singlet_state()
s, A, B = qm.schmidt_decomposition(singlet, (2, 2))
print(f"singlet: Schmidt coefficients {np.round(s, 6)}, S = {qm.entanglement_entropy(singlet, (2, 2)):.6f} bits")
print("reduced state of one spin:\\n", np.round(qm.partial_trace(np.outer(singlet, singlet.conj()), (2, 2), keep=[0]).real, 12))"""),
("md", """\
## The singlet against a local model

For the singlet `spin_correlation` gives `E(a, b) = −cos θ_ab`. Bell's own
local model, with a hidden angle `λ` uniform on a circle and outcomes
`A = sign cos(a − λ)`, `B = −sign cos(b − λ)`, gives the straight line
`−1 + 2θ/π`. The two agree at 0, `π/2` and `π`, and differ in between,
which is where the CHSH angles sit."""),
("code", """\
theta = np.linspace(0, np.pi, 181)
E_quantum = [qm.spin_correlation(singlet, 0.0, th) for th in theta]
rng = np.random.default_rng(2)
lam = rng.uniform(0, 2 * np.pi, 200000)
E_local = [np.mean(np.sign(np.cos(0.0 - lam)) * -np.sign(np.cos(th - lam))) for th in theta[::6]]
plt.figure(figsize=(7, 4))
plt.plot(theta / np.pi, E_quantum, label="singlet: −cos θ")
plt.plot(theta[::6] / np.pi, E_local, "o", ms=4, label="Bell's local model (sampled)")
plt.plot(theta / np.pi, -1 + 2 * theta / np.pi, "k:", lw=1, label="−1 + 2θ/π")
for a in (0.25, 0.75):
    plt.axvline(a, color="gray", ls=":")
plt.xlabel("angle between the analyzers θ / π")
plt.ylabel("E(θ)")
plt.legend()
plt.show()"""),
("md", """\
## CHSH

`chsh_value` combines four correlations,
`S = E(a, b) − E(a, b′) + E(a′, b) + E(a′, b′)`. Along the family
`a = 0`, `b = φ`, `a′ = 2φ`, `b′ = 3φ`, the singlet reaches `|S| = 2√2 = 2.828`
at `φ = π/4`. The 16 deterministic local strategies of
`chsh_local_strategies` give only `±2`, and any mixture of them (seeded
random weights, right) stays inside `|S| ≤ 2`."""),
("code", """\
phis = np.linspace(0, np.pi, 361)
S = [qm.chsh_value(singlet, 0.0, 2 * p, p, 3 * p) for p in phis]
print(f"|S| at the CHSH angles: {abs(qm.chsh_value(singlet, 0, np.pi / 2, np.pi / 4, 3 * np.pi / 4)):.6f}")
strategies = qm.chsh_local_strategies()
values = np.array([v for _, v in strategies])
print("local deterministic strategies:", len(strategies), "values", sorted(set(values.tolist())))
mixtures = rng.dirichlet(np.full(16, 0.05), size=5000) @ values

fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
ax[0].plot(phis / np.pi, np.abs(S), label="|S|, singlet")
ax[0].axhline(2, color="k", ls="--", label="local bound 2")
ax[0].axhline(2 * np.sqrt(2), color="gray", ls=":", label="2√2 (Tsirelson)")
ax[0].set_xlabel("φ / π")
ax[0].legend()
ax[1].hist(mixtures, bins=60, range=(-2.9, 2.9))
for v in (-2 * np.sqrt(2), 2 * np.sqrt(2)):
    ax[1].axvline(v, color="gray", ls=":")
ax[1].set_xlabel("S of random mixtures of local strategies")
plt.tight_layout()
plt.show()"""),
("md", """\
## No signaling

`bob_state_after_alice_measures` returns Bob's state when Alice measures
along `θ` and does not tell him the result. Conditioned on her outcome, his
`⟨σ_z⟩` follows her axis as `∓cos θ`; averaged over her outcomes, his state
is `𝟙/2` whatever she chose. The same holds for a partially entangled state:
the unconditional `ρ_B` never depends on Alice's axis."""),
("code", """\
partial = np.array([np.cos(np.pi / 8), 0, 0, np.sin(np.pi / 8)], dtype=complex)
thetas = np.linspace(0, np.pi, 61)
fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
for a, state, name in ((ax[0], singlet, "singlet"), (ax[1], partial, "cos(π/8)|00⟩ + sin(π/8)|11⟩")):
    cond_plus, cond_minus, uncond = [], [], []
    for th in thetas:
        rho_b, probs, conds = qm.bob_state_after_alice_measures(state, th)
        cond_plus.append(qm.expectation(qm.SIGMA_Z, conds[0]).real)
        cond_minus.append(qm.expectation(qm.SIGMA_Z, conds[1]).real)
        uncond.append(qm.expectation(qm.SIGMA_Z, rho_b).real)
    a.plot(thetas, cond_plus, label="Bob's ⟨σ_z⟩ | Alice +1")
    a.plot(thetas, cond_minus, label="Bob's ⟨σ_z⟩ | Alice −1")
    a.plot(thetas, uncond, "k", lw=2, label="Bob's ⟨σ_z⟩, outcome unknown")
    a.set_title(name, fontsize=10)
    a.set_xlabel("Alice's axis θ")
    a.legend(fontsize=8)
plt.tight_layout()
plt.show()
dev = max(np.abs(qm.bob_state_after_alice_measures(singlet, th)[0] - np.eye(2) / 2).max() for th in thetas)
print(f"singlet: max |rho_B - 1/2| over Alice's axes = {dev:.1e}")"""),
("md", """\
## Try this

- Repeat the box calculation for the orbitals `n = 1` and `n = 3` (Exercise
  1): why do all three kinds now give the same `⟨(x₁ − x₂)²⟩`?
- Search for a larger `|S|` by giving `chsh_value` random angles: none beats
  `2√2`.
- Replace the singlet by `cos(π/8)|00⟩ + sin(π/8)|11⟩` in the CHSH cell. What
  is the largest violation along the same family of angles?
- Put three spinless fermions in a box: what is their ground energy in units
  of `E₁` (Exercise 4)?"""),
    ])

CHAPTERS_7_12 = [CH7, CH8, CH9, CH10, CH11, CH12]
