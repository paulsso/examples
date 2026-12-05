SLUG = "geometric-phases"
TITLE = "Adiabatic Evolution and Geometric Phases"
ANCHOR = "chapter-5--adiabatic-evolution-and-geometric-phases"
INTRO = r"""
Slow change, and the phase it leaves behind. This notebook integrates the
Landau–Zener sweep and compares it with `exp(−2πV²/α)` (Exercise 1),
computes Berry phases as gauge-invariant products of overlaps and shows
their `O(1/N²)` convergence, follows a spin on the Bloch sphere while its
field rotates and splits the phase into dynamical and geometric parts, and
maps out the Chern number of the lattice model of Exercise 7. Units
`ħ = 1`; all the propagators and phases come from `aqm.py`.
"""

CELLS = [
    ("md", r"""
## Landau–Zener

`H = (αt/2)σ_z + Vσ_x`: the diabatic levels `±αt/2` cross, the adiabatic
ones `±½√(α²t² + 4V²)` avoid each other by `2V` (left).
`aqm.landau_zener_numerical` integrates from `t = −80` to `80` with exact
2 × 2 midpoint steps and returns the probability of jumping the gap. On
the right it is plotted on a log scale against `2πV²/α`: the points fall
on the line `e^{−x}`. The printout repeats the worked example for
`V = 0.1, 0.3, 0.5` and checks Exercise 1, where `α = 2πV²/ln 2` should give
exactly ½.
"""),
    ("code", r"""
t = np.linspace(-6, 6, 400)
V = 0.5
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
ax = axes[0]
ax.plot(t, 0.5 * t, "k:", lw=0.8)
ax.plot(t, -0.5 * t, "k:", lw=0.8, label="diabatic ±αt/2")
ax.plot(t, 0.5 * np.sqrt(t**2 + 4 * V**2), "C0")
ax.plot(t, -0.5 * np.sqrt(t**2 + 4 * V**2), "C0", label="adiabatic")
ax.set(xlabel="t", ylabel="energy", title=f"avoided crossing, α = 1, V = {V}")
ax.legend()

couplings = np.linspace(0.05, 0.8, 12)
p_num = np.array([aqm.landau_zener_numerical(v, 1.0, 80, 160000) for v in couplings])
x = 2 * np.pi * couplings**2
ax = axes[1]
ax.semilogy(x, aqm.landau_zener_probability(couplings, 1.0), label="exp(−2πV²/α)")
ax.semilogy(x, p_num, "o", label="integrated")
ax.set(xlabel="2πV²/(ħα)", ylabel="P (jump the gap)", title="Landau–Zener, α = 1")
ax.legend()
plt.tight_layout()
plt.show()

for v in (0.1, 0.3, 0.5):
    print(f"V = {v}: integrated {aqm.landau_zener_numerical(v, 1.0, 80, 160000):.8f}   formula {aqm.landau_zener_probability(v, 1.0):.8f}")
alpha_half = 2 * np.pi * 0.2**2 / np.log(2)
print(f"Exercise 1: V = 0.2, alpha = 0.5: P = {aqm.landau_zener_numerical(0.2, 0.5, 80, 160000):.4f}; "
      f"alpha = {alpha_half:.4f}: P = {aqm.landau_zener_numerical(0.2, alpha_half, 80, 160000):.4f}")
"""),
    ("md", r"""
## Berry phases from a loop of states

`aqm.berry_phase_bargmann` takes a closed loop of states and returns
`−arg ∏⟨ψ_k|ψ_{k+1}⟩`, which no choice of phases can change. Left: the
error of `aqm.berry_phase_cone` for spin ½ around the cone `θ = π/3`
(solid angle `π`, so `γ = −π/2`) falls as `1/N²`. Right: the phase
against the cone angle for spin ½ and spin 1, against `−jΩ` reduced mod
2π. On the equator spin ½ gets `−π`, a sign; spin 1 gets `−2π`, nothing
(Exercise 3). The printout regauges every state with a random phase
(Exercise 4).
"""),
    ("code", r"""
ns = 2 ** np.arange(3, 11)
err = [abs(aqm.berry_phase_cone(np.pi / 3, int(n)) + np.pi / 2) for n in ns]
thetas = np.linspace(0.01, np.pi - 0.01, 120)
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
axes[0].loglog(ns, err, "o-", label="|γ_N + π/2|")
axes[0].loglog(ns, err[0] * (ns[0] / ns) ** 2, "k--", lw=0.8, label="∝ 1/N²")
axes[0].set(xlabel="N states on the loop", ylabel="error", title="spin ½, cone θ = π/3")
axes[0].legend()
for j, color in [(0.5, "C0"), (1, "C1")]:
    gamma = [aqm.berry_phase_cone(th, 400, j) for th in thetas]
    exact = np.angle(np.exp(-1j * j * 2 * np.pi * (1 - np.cos(thetas))))
    axes[1].plot(np.degrees(thetas), gamma, ".", color=color, ms=3, label=f"j = {j}: Bargmann, N = 400")
    axes[1].plot(np.degrees(thetas), exact, "-", color=color, lw=0.8, label=f"−jΩ mod 2π")
axes[1].set(xlabel="cone angle θ (degrees)", ylabel="γ (rad)", title="Berry phase around a cone")
axes[1].legend(fontsize=8)
plt.tight_layout()
plt.show()

rng = np.random.default_rng(4)
loop = aqm.spin_coherent_state(0.5, np.pi / 3, 2 * np.pi * np.arange(64) / 64)
regauged = loop * np.exp(1j * rng.uniform(0, 2 * np.pi, 64))[:, None]
print(f"Exercise 4, N = 64: gamma = {aqm.berry_phase_bargmann(loop):.8f}, after random phases {aqm.berry_phase_bargmann(regauged):.8f}")
"""),
    ("md", r"""
## A rotating field on the Bloch sphere

The field `ω₀n̂(t)` (`ω₀ = 1`) turns on the cone `θ = π/3` at rate `ω`.
The state that is exactly cyclic is tilted to a slightly larger angle
`θ′`, and the left panel follows it for one period with exact steps
(`aqm.two_level_step_propagators`, as `aqm.rotating_field_phases` does).
Over the period it collects a dynamical phase many times larger than the
geometric phase near `−π/2`. On the right, `aqm.rotating_field_phases`
separates them for several `ω`: the geometric phase equals
`−π(1 − cos θ′)` (Aharonov–Anandan) and approaches `−Ω/2` linearly as
`ω → 0`, as `πω sin²θ` predicts.
"""),
    ("code", r"""
omega0, omega, theta = 1.0, 0.1, np.pi / 3
n_steps = 4000
dt = 2 * np.pi / omega / n_steps
tm = dt * (np.arange(n_steps) + 0.5)
field = 0.5 * omega0 * np.column_stack([np.sin(theta) * np.cos(omega * tm), np.sin(theta) * np.sin(omega * tm),
                                        np.full(n_steps, np.cos(theta))])
steps = aqm.two_level_step_propagators(field, dt)
b_rot = 0.5 * np.array([omega0 * np.sin(theta), 0.0, omega0 * np.cos(theta) - omega])
psi = np.linalg.eigh(sum(c * s for c, s in zip(b_rot, aqm.PAULI)))[1][:, 1]
bloch = [aqm.bloch_vector(aqm.pure_density_matrix(psi))]
for u in steps:
    psi = u @ psi
    bloch.append(aqm.bloch_vector(aqm.pure_density_matrix(psi)))
bloch = np.array(bloch)

fig = plt.figure(figsize=(12, 4.8))
ax = fig.add_subplot(1, 2, 1, projection="3d")
u_, v_ = np.meshgrid(np.linspace(0, 2 * np.pi, 40), np.linspace(0, np.pi, 20))
ax.plot_wireframe(np.cos(u_) * np.sin(v_), np.sin(u_) * np.sin(v_), np.cos(v_), color="gray", lw=0.3)
ax.plot(*(2 * field / omega0).T, "C1", label="field direction n̂(t)")
ax.plot(*bloch.T, "C0", label="Bloch vector of ψ(t)")
ax.set(title=f"ω = {omega}: one period", box_aspect=(1, 1, 1),
       xticks=[-1, 0, 1], yticks=[-1, 0, 1], zticks=[-1, 0, 1])
ax.legend(loc="upper left", fontsize=8)

omegas = np.array([0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01])
res = np.array([aqm.rotating_field_phases(omega0, w, theta) for w in omegas])
ax = fig.add_subplot(1, 2, 2)
ax.loglog(omegas, np.abs(res[:, 2] + np.pi / 2), "o", label="|geometric + π/2|")
ax.loglog(omegas, np.pi * omegas * np.sin(theta) ** 2, "k--", lw=0.8, label="πω sin²θ")
ax.set(xlabel="rotation rate ω", title="geometric phase → −Ω/2 as ω → 0")
ax.legend()
plt.tight_layout()
plt.show()
for w, (tot, dyn, geo, c) in zip(omegas, res):
    if w in (0.1, 0.03, 0.01):
        print(f"omega = {w:4}: dynamical {dyn:10.5f}  total {tot:+.6f}  geometric {geo:+.6f}  -pi(1 - cos theta') {-np.pi * (1 - c):+.6f}")
"""),
    ("md", r"""
## Chern numbers of a lattice model (Exercise 7)

For `H(k) = d(k)·σ` with `d = (sin k_x, sin k_y, m + cos k_x + cos k_y)`,
`aqm.chern_number_lattice` multiplies overlaps around every plaquette of
the Brillouin zone. The result is an integer that can change only where
the gap closes, `d(k) = 0`, at `m = 0` and `±2`. The left panel sweeps
`m`; the right panel shows the lower band's plaquette phases
`arg∏⟨u|u′⟩` (minus the Berry curvature in the chapter's convention) for
`m = 1`, which sum to `2πC`.
"""),
    ("code", r"""
def qwz(m):
    return lambda kx, ky: (np.sin(kx), np.sin(ky), m + np.cos(kx) + np.cos(ky))

masses = np.linspace(-3.95, 3.95, 80)
chern = [aqm.chern_number_lattice(qwz(m), n_k=40) for m in masses]
for m in (-3, -1, 1, 3):
    print(f"m = {m:+d}: C = {round(aqm.chern_number_lattice(qwz(m), n_k=40)):+d}")

n_k = 60
k = -np.pi + 2 * np.pi * np.arange(n_k) / n_k
kx, ky = np.meshgrid(k, k, indexing="ij")
dx, dy, dz = qwz(1.0)(kx, ky)
h = dx[..., None, None] * aqm.SIGMA_X + dy[..., None, None] * aqm.SIGMA_Y + dz[..., None, None] * aqm.SIGMA_Z
u = np.linalg.eigh(h)[1][..., 0]
link = lambda a, b: np.sum(a.conj() * b, axis=-1)
ux, uy = np.roll(u, -1, 0), np.roll(u, -1, 1)
flux = np.angle(link(u, ux) * link(ux, np.roll(ux, -1, 1)) * link(np.roll(ux, -1, 1), uy) * link(uy, u))
print(f"m = 1, {n_k} x {n_k} plaquettes: sum of plaquette phases / 2 pi = {flux.sum() / (2 * np.pi):+.6f}")

fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
axes[0].plot(masses, chern, ".-")
for m in (-2, 0, 2):
    axes[0].axvline(m, color="gray", ls=":", lw=0.8)
axes[0].set(xlabel="m", ylabel="Chern number C (lower band)", title="the gap closes at m = 0, ±2")
im = axes[1].imshow(flux.T, origin="lower", extent=(-np.pi, np.pi, -np.pi, np.pi), cmap="RdBu_r")
axes[1].set(xlabel="k_x", ylabel="k_y", title="plaquette phases, m = 1")
fig.colorbar(im, ax=axes[1])
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## Try this

- Exercise 2: evaluate `|⟨−|Ḣ|+⟩|/(E₊ − E₋)²` at the crossing and check
  `P = e^{−π/(4η)}` with `aqm.landau_zener_numerical` for `η = 0.1`.
- Exercise 6: `aqm.aharonov_bohm_phase(1e-15)` is the phase for 1 mT
  through 1 µm². How large a field changes it by 2π?
- Shorten the Landau–Zener window from `t_max = 80` to 10. How large is
  the error, and why does the diabatic population keep oscillating?
- Replace `qwz` by `d = (sin k_x, sin k_y, m + cos k_x)`. Where can its
  Chern number change?
"""),
]
