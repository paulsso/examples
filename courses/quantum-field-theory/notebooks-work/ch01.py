SLUG = "why-fields"
TITLE = "Why Fields: Relativity, Causality and Natural Units"
ANCHOR = "chapter-1--why-fields-relativity-causality-and-natural-units"
INTRO = """
This notebook works in natural units and with the Lorentz group, then looks
at the problem that makes fields necessary. You will convert masses to
Compton wavelengths, follow one event through a family of boosts, measure the
Thomas–Wigner rotation left over when two boosts along different axes are
combined, and plot the amplitude of a particle with `H = √(p² + m²)` outside
its own light cone. Every function used here is in `qft.py`; the numbers it
prints are the ones THEORY.md checks.
"""

# sections merged into notebook cells (body cells stay within 4-8)
GROUPS = [[0, 1], [2], [3]]

CELLS = [
("md", """
## Natural units

With `ħ = c = 1` every quantity is a power of GeV, and two constants take it
back to the laboratory: `ħc = 197.327 MeV fm` and `1 GeV⁻² = 0.3894 mb`. A
mass `m` sets a length, the reduced Compton wavelength `ƛ = ħ/(mc)`. For the
electron it is 386.159 fm, and for the charged pion 1.414 fm, the range of
the nuclear force.
"""),
("code", """
print(f"hbar c = {qft.HBARC_MEV_FM:.6f} MeV fm    1 GeV^-2 = {qft.GEV_INV2_MB:.6f} mb")
masses_mev = {
    "electron": qft.M_E_MEV,
    "muon": qft.LEPTON_MASSES_GEV["mu"] * 1e3,
    "charged pion": 139.570,
    "proton": qft.M_P * qft.C_LIGHT**2 / qft.EV / 1e6,
}
for name, m in masses_mev.items():
    lam = float(qft.compton_wavelength_fm(m))
    print(f"  {name:13s} m = {m:10.4f} MeV   hbar/(m c) = {lam:10.4f} fm")
"""),
("md", """
## One event, many frames

A boost along x with rapidity `η` is `qft.boost_matrix(η)`. Below, a timelike
and a spacelike event are boosted with `η` from −1.5 to 1.5. Each stays on
its hyperbola `x·x = const` (computed with `qft.minkowski_dot`). The spacelike
event's time coordinate changes sign: whether it happens before or after the
origin depends on the observer. The right panel shows why rapidities, not
velocities, add: `qft.velocity_addition` never exceeds 1, while the naive sum
(dotted) does.
"""),
("code", """
etas = np.linspace(-1.5, 1.5, 61)
events = {"timelike (t, x) = (1, 0.4)": np.array([1.0, 0.4, 0.0, 0.0]),
          "spacelike (t, x) = (0.4, 1)": np.array([0.4, 1.0, 0.0, 0.0])}
fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
ax = axes[0]
for label, x in events.items():
    boosted = np.array([qft.boost_matrix(eta) @ x for eta in etas])
    ax.plot(boosted[:, 1], boosted[:, 0], ".", ms=4, label=label)
    change = np.max(np.abs(qft.minkowski_dot(boosted, boosted) - qft.minkowski_dot(x, x)))
    print(f"{label}: x.x = {qft.minkowski_dot(x, x):+.4f}, largest change over the boosts {change:.1e}")
ax.plot([-3, 3], [-3, 3], "k--", lw=0.8)
ax.plot([-3, 3], [3, -3], "k--", lw=0.8)
ax.set(xlim=(-3, 3), ylim=(-3, 3), xlabel="x", ylabel="t", aspect="equal",
       title="one event seen from boosted frames")
ax.legend(loc="lower right", fontsize=8)

ax = axes[1]
v2 = np.linspace(0.0, 0.999, 200)
for v1 in (0.3, 0.6, 0.9):
    line, = ax.plot(v2, qft.velocity_addition(v1, v2), label=f"v1 = {v1}")
    ax.plot(v2, v1 + v2, ":", color=line.get_color())
ax.axhline(1.0, color="k", lw=0.8)
ax.set(xlabel="v2", ylabel="combined velocity", ylim=(0, 1.6),
       title="relativistic (solid) vs naive (dotted) addition")
ax.legend()
plt.tight_layout()
plt.show()

b = qft.boost_matrix(np.arctanh(0.6)) @ qft.boost_matrix(np.arctanh(0.8))
print(f"B(0.6) B(0.8): v = {b[0, 1] / b[0, 0]:.8f}   35/37 = {35 / 37:.8f}")
print("B(ln 2) B(ln 3) = B(ln 6):", np.allclose(qft.boost_matrix(np.log(2)) @ qft.boost_matrix(np.log(3)),
                                               qft.boost_matrix(np.log(6)), atol=1e-13))
"""),
("md", """
## Two boosts along different axes

Boosting along x with `v₁` and then along y with `v₂` does not give a pure
boost. `qft.boost_rotation_decomposition` splits the product into the boost
to the same four-velocity and a rotation. For `v₁ = 0.6`, `v₂ = 0.8` the
rotation is 18.92° about z, with `cos θ = 35/37`. The plot shows how the angle
grows as both velocities approach 1: this is the origin of Thomas precession.
"""),
("code", """
def wigner_angle_deg(v1, v2):
    lam = qft.boost_matrix(np.arctanh(v2), (0, 1, 0)) @ qft.boost_matrix(np.arctanh(v1), (1, 0, 0))
    assert qft.is_lorentz(lam, 1e-10)
    _, _, angle = qft.boost_rotation_decomposition(lam)
    return np.degrees(angle)

theta = wigner_angle_deg(0.6, 0.8)
print(f"B_y(0.8) B_x(0.6): leftover rotation {theta:.2f} deg, cos = {np.cos(np.radians(theta)):.8f}"
      f" (35/37 = {35 / 37:.8f})")

v = np.linspace(0.01, 0.99, 99)
fig, ax = plt.subplots(figsize=(6.5, 4))
for v1 in (0.3, 0.6, 0.9, 0.99):
    ax.plot(v, [wigner_angle_deg(v1, x) for x in v], label=f"v1 = {v1}")
ax.plot([0.8], [theta], "ko")
ax.set(xlabel="v2 (second boost, along y)", ylabel="rotation angle (deg)",
       title="Thomas–Wigner rotation of B_y(v2) B_x(v1)")
ax.legend()
plt.show()
"""),
("md", """
## A particle that leaks out of its light cone

Keeping only the positive root, `H = √(p² + m²)`, gives the amplitude
`U(t, r) = ⟨x|e^{−iHt}|0⟩ = i m² t K₂(ms)/(2π²s²)` with `s = √(r² − t²)` for
`r > t` (`qft.sqrt_hamiltonian_amplitude`). It falls like `e^{−ms}` but is never
zero. Below it is plotted at `t = 1` for three masses, against `e^{−ms}`, and the
closed form is compared with direct momentum integration
(`qft.sqrt_hamiltonian_amplitude_numeric`). The integral needs a convergence
factor `e^{−εE}`, which turns `t` into `t − iε`; at `ε = 0.3` the two agree to
rounding, and extrapolating `ε → 0` recovers the real-time value.
"""),
("code", """
t = 1.0
r = np.linspace(1.02, 10.0, 300)
fig, ax = plt.subplots(figsize=(7, 4.5))
for m in (0.5, 1.0, 2.0):
    ax.semilogy(r, np.abs(qft.sqrt_hamiltonian_amplitude(t, r, m)), label=f"|U(1, r)|, m = {m}")
ax.semilogy(r, np.exp(-np.sqrt(r**2 - t**2)), "k:", label="exp(−ms), m = 1")
ax.axvline(t, color="gray", lw=0.8)
ax.set(xlabel="r", ylabel="amplitude", title="outside the light cone r > t = 1")
ax.legend()
plt.show()

eps = 0.3
print(f"regulated amplitude at complex time t - {eps}i, m = 1:")
for rr in (1.5, 2.0, 3.0, 5.0):
    num = qft.sqrt_hamiltonian_amplitude_numeric(t, rr, 1.0, eps)
    exact = complex(qft.sqrt_hamiltonian_amplitude(t - 1j * eps, rr, 1.0))
    print(f"  r = {rr:3.1f}: numeric {num:.6e}   closed form {exact:.6e}   |diff| {abs(num - exact):.1e}")

u = [qft.sqrt_hamiltonian_amplitude_numeric(t, 2.0, 1.0, e) for e in (0.02, 0.01, 0.005)]
u0 = (u[0] - 6 * u[1] + 8 * u[2]) / 3        # quadratic extrapolation to eps = 0
print(f"r = 2, eps -> 0: {u0.imag:.4e} i   closed form {complex(qft.sqrt_hamiltonian_amplitude(t, 2.0, 1.0)).imag:.4e} i")
"""),
("md", """
## Try this

- Change `t` in the last cell, and watch the amplitude rise towards the light
  cone `r = t`.
- Compose three boosts and three rotations with seeded random parameters, and
  check `qft.is_lorentz` and the invariance of `x·x`.
- Find the Compton wavelength of the Z boson (`qft.M_Z_GEV`, in GeV) in fm.
- Plot the Thomas–Wigner angle against the product `γ₁γ₂` and compare with
  `cos θ = (γ₁ + γ₂)/(1 + γ₁γ₂)`.
"""),
]
