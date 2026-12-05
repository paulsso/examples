SLUG = "classical-fields"
TITLE = "Classical Field Theory and Noether's Theorem"
ANCHOR = "chapter-2--classical-field-theory-and-noethers-theorem"
INTRO = """
A chain of masses and springs is a Klein–Gordon field with a lattice
cutoff. This notebook diagonalizes the chain and compares its normal modes
with the lattice dispersion relation, evolves a complex φ⁴ field with the
leapfrog integrator and watches its two Noether charges (the energy wobbles,
the U(1) charge does not move), finds the step at which leapfrog goes
unstable, and compares the canonical and Belinfante energy–momentum tensors
of a Maxwell field.
"""

# sections merged into notebook cells (body cells stay within 4-8)
GROUPS = [[0], [1, 2, 3], [4]]

CELLS = [
("md", """
## Normal modes of the chain

`qft.lattice_kg_stiffness(n, a, m)` is the matrix `K` of `φ̈ = −Kφ` on a ring.
Its eigenvalues are `ω²`. The modes of a ring come in pairs `±k`, so the
sorted frequencies belong to the sorted `|k|`. They lie on the lattice
dispersion `ω² = m² + (2/a)² sin²(ka/2)` (`qft.lattice_kg_dispersion`), which
bends below the continuum `√(k² + m²)` as `k` approaches the zone edge `π/a`.
"""),
("code", """
length, m = 10.0, 1.0
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axes[0]
for n in (20, 40):
    a = length / n
    w = np.sqrt(np.linalg.eigvalsh(qft.lattice_kg_stiffness(n, a, m)))
    k_abs = np.sort(np.abs(2 * np.pi * np.fft.fftfreq(n, d=a)))
    kk = np.linspace(0, np.pi / a, 200)
    line, = ax.plot(kk, qft.lattice_kg_dispersion(kk, a, m), label=f"lattice formula, a = {a}")
    ax.plot(k_abs, w, "o", ms=3, color=line.get_color(), label=f"eigenvalues of K, N = {n}")
    print(f"N = {n}: max |sqrt(eig K) - formula| = {np.max(np.abs(w - qft.lattice_kg_dispersion(k_abs, a, m))):.1e}")
kk = np.linspace(0, 4 * np.pi, 200)
ax.plot(kk, np.sqrt(kk**2 + m**2), "k--", label="continuum sqrt(k² + m²)")
ax.set(xlabel="|k|", ylabel="ω", title="ring of length L = 10, m = 1")
ax.legend(fontsize=8)

# one mode, k = 6 pi/L, as the lattice is refined
k3 = 6 * np.pi / length
w_cont = np.sqrt(k3**2 + m**2)
ns = np.array([20, 40, 80, 160])
errs = []
for n in ns:
    w = np.sqrt(np.linalg.eigvalsh(qft.lattice_kg_stiffness(n, length / n, m)))
    errs.append(w[np.argmin(np.abs(w - w_cont))] / w_cont - 1)   # the j = 3 pair
a_vals = length / ns
ax = axes[1]
ax.loglog(a_vals, -np.array(errs), "o", label="1 − ω₃/ω (eigenvalues)")
ax.loglog(a_vals, k3**4 * a_vals**2 / (24 * w_cont**2), "k--", label="k⁴a²/(24ω²)")
ax.set(xlabel="lattice spacing a", ylabel="relative frequency error", title="mode k = 6π/L: error ∝ a²")
ax.legend()
plt.tight_layout()
plt.show()
print("error ratios when a halves:", np.round(np.array(errs[:-1]) / np.array(errs[1:]), 4))
"""),
("md", """
## Noether charges under leapfrog

A Gaussian packet with positive frequency, `φ = e^{−x²/2 + 2ix}`, `φ̇ = −iω₀φ`,
on a ring of 256 sites (`a = 0.1`, `m = 1`, `λ = 1`), is evolved to `t = 20` by
`qft.leapfrog_field`, which records the energy (`qft.lattice_field_energy`)
and the U(1) charge (`qft.lattice_field_charge`) at every step. A phase
rotation commutes with every leapfrog step, so the charge is conserved to
rounding. Time translation by a fraction of a step is not a symmetry of the
map, so the energy wobbles, by an amount that falls fourfold when `dt` halves,
and does not drift.
"""),
("code", """
n, a, lam = 256, 0.1, 1.0
x = a * (np.arange(n) - n // 2)
k0 = 2.0
w0 = np.sqrt(k0**2 + m**2)
phi0 = np.exp(-x**2 / 2) * np.exp(1j * k0 * x)
v0 = -1j * w0 * phi0
print(f"Q(0) = {qft.lattice_field_charge(phi0, v0, a):.6f},  2 omega0 sqrt(pi) = {2 * w0 * np.sqrt(np.pi):.6f}")

fig, axes = plt.subplots(1, 2, figsize=(11, 4))
for dt in (0.02, 0.01):
    steps = int(round(20 / dt))
    _, _, en, q = qft.leapfrog_field(phi0, v0, dt, steps, a, m, lam, record_every=1)
    t = dt * np.arange(steps + 1)
    axes[0].plot(t, (en - en[0]) / en[0], lw=0.8, label=f"dt = {dt}")
    axes[1].plot(t, (q - q[0]) / q[0], lw=0.8, label=f"dt = {dt}")
    print(f"dt = {dt}: max |dE/E| = {np.max(np.abs(en - en[0])) / en[0]:.3e},  max |dQ/Q| = {np.max(np.abs(q - q[0])) / q[0]:.1e}")
axes[0].set(xlabel="t", ylabel="(E(t) − E(0))/E(0)", title="energy: bounded, O(dt²)")
axes[1].set(xlabel="t", ylabel="(Q(t) − Q(0))/Q(0)", title="U(1) charge: exact up to rounding")
for ax in axes:
    ax.legend()
plt.tight_layout()
plt.show()
"""),
("md", """
The same run as a space–time picture of `|φ|²`. The packet moves at the group
velocity `k₀/ω₀` and spreads; the self-interaction changes its shape but not
its charge.
"""),
("code", """
dt, chunk, frames = 0.02, 10, 100
phi, v = phi0.copy(), v0.copy()
history = [np.abs(phi)**2]
for _ in range(frames):
    phi, v = qft.leapfrog_field(phi, v, dt, chunk, a, m, lam)
    history.append(np.abs(phi)**2)
fig, ax = plt.subplots(figsize=(7, 4))
ax.imshow(np.array(history), origin="lower", aspect="auto", cmap="magma",
          extent=[x[0], x[-1], 0, frames * chunk * dt])
ax.set(xlabel="x", ylabel="t", title="|φ(x, t)|², complex φ⁴ on a ring, λ = 1")
plt.show()
"""),
("md", """
## Where leapfrog breaks: the CFL bound

Each mode rotates by an angle `θ` per step with `cos θ = 1 − dt²ω²/2`. That is
a rotation only if `dt ω ≤ 2`. The highest frequency on the lattice sits at the
zone edge, `ω_max = √(m² + 4/a²) = √401 = 20.025` for `a = 0.1`, so leapfrog is
stable for `dt < 0.09988`. A single-site kick excites every mode; just below
the bound it stays bounded, just above it the zone-edge mode grows
exponentially.
"""),
("code", """
w_max = np.sqrt(m**2 + 4 / a**2)
print(f"omega_max = {w_max:.4f},  2/omega_max = {2 / w_max:.5f}")
fig, ax = plt.subplots(figsize=(6.5, 4))
for dt in (0.0995, 0.1005):
    phi = np.zeros(64, dtype=complex)
    phi[32] = 1.0
    v = np.zeros(64, dtype=complex)
    amp = [1.0]
    for _ in range(40):
        phi, v = qft.leapfrog_field(phi, v, dt, 10, a, m, 0.0)
        amp.append(np.max(np.abs(phi)))
    ax.semilogy(10 * np.arange(41), amp, "o-", ms=3, label=f"dt = {dt}")
ax.set(xlabel="step", ylabel="max |φ|", title="single-site kick, λ = 0, a = 0.1")
ax.legend()
plt.show()
"""),
("md", """
## The Maxwell field: canonical vs Belinfante

For uniform crossed fields `E = x̂`, `B = ŷ` (`qft.em_gradient_for_fields`),
the canonical Noether tensor (`qft.em_canonical_stress_tensor`) puts zero
energy density in a field whose energy density is `½(E² + B²) = 1`, and its
momentum density `T^{03} = 0.5` differs from its energy flux `T^{30} = 0`. The
Belinfante tensor (`qft.em_belinfante_stress_tensor`) is symmetric, traceless
and gauge invariant, with `T^{00} = T^{03} = 1`. A gauge transformation
`A → A + ∂Λ` with `Λ = 0.7 t x` changes the first and not the second.
"""),
("code", """
np.set_printoptions(precision=3, suppress=True)
da = qft.em_gradient_for_fields([1, 0, 0], [0, 1, 0])
gauge = np.zeros((4, 4))
gauge[0, 1] = gauge[1, 0] = 0.7          # d_mu d_nu Lambda for Lambda = 0.7 t x
for name, grad in (("original gauge", da), ("after A -> A + dLambda", da + gauge)):
    tc = qft.em_canonical_stress_tensor(grad)
    tb = qft.em_belinfante_stress_tensor(grad)
    print(f"{name}:\\n canonical T^{{mu nu}} =\\n{tc}\\n Belinfante T^{{mu nu}} =\\n{tb}\\n")
print("Belinfante trace g_{mu nu} T^{mu nu} =", np.trace(qft.METRIC @ qft.em_belinfante_stress_tensor(da)))
"""),
("md", """
## Try this

- Set `lam = 0` in the leapfrog cell: the charge is still exact, and the energy
  error is now purely the time-step error of a linear map.
- Raise `lam` to 20 and see whether the energy stays bounded.
- Try `dt` between 0.0995 and 0.1005 in the CFL cell and locate the threshold.
- Pick a random gradient `dA` (seeded) and check that the Belinfante tensor has
  `T^{0i} = (E × B)^i`.
"""),
]
