SLUG = "dirac"
TITLE = "Relativistic Quantum Mechanics: Klein–Gordon and Dirac"
ANCHOR = "chapter-12--relativistic-quantum-mechanics-kleingordon-and-dirac"
INTRO = r"""
The Dirac equation as 4 × 4 matrices. This notebook checks the Clifford
algebra and draws the free spectrum with its two negative-energy states,
follows the hydrogen-like 1s level from `Z = 1` to the collapse at
`Zα = 1` (Exercise 5), shows `g = 2` as the pairing of Landau levels,
scans the Klein step through its three regimes (Exercise 6), and plots the
trembling velocity of a localized spinor (Exercise 7). Natural units
`ħ = c = 1`, with energies and momenta in units of `m`; hydrogen energies
come from `aqm.py` in eV.
"""

CELLS = [
    ("md", r"""
## The Clifford algebra and the free spectrum

`aqm.dirac_gammas` builds `γ^μ` in the Dirac and Weyl representations; the
cell checks `{γ^μ, γ^ν} = 2g^{μν}` in both. The free Hamiltonian
`aqm.dirac_hamiltonian(p, m)` has eigenvalues `±√(p² + m²)`, each twice
(left), separated by the gap `2m`. The degeneracy is spin, but not spin
along a fixed axis: for the momentum of Exercise 3, the helicity `Σ·p̂`
commutes with `H` and `Σ_z` does not.
"""),
    ("code", r"""
for rep in ("dirac", "weyl"):
    g = aqm.dirac_gammas(rep)
    dev = max(np.max(np.abs(aqm.anticommutator(g[a], g[b]) - 2 * aqm.MINKOWSKI_METRIC[a, b] * np.eye(4)))
              for a in range(4) for b in range(4))
    print(f"{rep:5s}: max |{{g^mu, g^nu}} - 2 g^(mu nu)| = {dev:.1e}")

p = np.array([0.3, -0.4, 1.2])
H = aqm.dirac_hamiltonian(p, 1.0)
sigma = [aqm.kron(np.eye(2), s) for s in aqm.PAULI]             # Sigma_i = diag(sigma_i, sigma_i)
helicity = sum(pi * s for pi, s in zip(p / np.linalg.norm(p), sigma))
print("Exercise 3: eigenvalues", np.round(np.linalg.eigvalsh(H), 6),
      f"  |[H, Sigma.p]| = {np.linalg.norm(aqm.commutator(H, helicity)):.1e}",
      f"  |[H, Sigma_z]| = {np.linalg.norm(aqm.commutator(H, sigma[2])):.6f}")

momenta = np.linspace(-3, 3, 121)
spectrum = np.array([np.linalg.eigvalsh(aqm.dirac_hamiltonian([0, 0, q], 1.0)) for q in momenta])
fig, ax = plt.subplots(figsize=(7, 4.4))
ax.plot(momenta, spectrum, "C0")
ax.plot(momenta, 1 + momenta**2 / 2, "k:", lw=0.8, label="m + p²/2m")
ax.set(xlabel="p_z / m", ylabel="E / m", ylim=(-3.5, 3.5), title="free Dirac spectrum: ±√(p² + m²), each twice")
ax.legend()
plt.show()
"""),
    ("md", r"""
## Hydrogen-like ions: Bohr, α⁴ and Dirac

The 1s binding energy divided by the Bohr value `Z²Ry`, for `Z` up to
the collapse:
the fine-structure formula of Chapter 9 (`aqm.fine_structure_energy`)
and the exact Dirac level (`aqm.dirac_hydrogen_energy`). They agree for
light atoms and part company as `Zα` grows; for uranium the printout
repeats Exercise 5. The Dirac curve ends where `Zα` reaches 1 and the
square root turns imaginary. The spin-0 Klein–Gordon level
(`aqm.klein_gordon_hydrogen_energy`) gives out earlier, where its own
square root fails.
"""),
    ("code", r"""
z = np.arange(1, 141)
ry = aqm.RYDBERG_EV
with np.errstate(invalid="ignore"):
    dirac = aqm.dirac_hydrogen_energy(1, 0.5, z, binding=True) * aqm.MC2_EV
    kg = aqm.klein_gordon_hydrogen_energy(1, 0, z, binding=True) * aqm.MC2_EV
formula = -aqm.fine_structure_energy(1, 0.5, z)
for label, value in [("Bohr Z^2 Ry", 92**2 * ry), ("alpha^4 formula", -aqm.fine_structure_energy(1, 0.5, 92)),
                     ("Dirac", aqm.dirac_hydrogen_energy(1, 0.5, 92, binding=True) * aqm.MC2_EV)]:
    print(f"Z = 92, 1s binding, {label:16s}: {value / 1e3:.3f} keV")
print(f"Dirac level exists up to Z = {z[np.isfinite(dirac)].max()} (1/alpha = {1 / aqm.ALPHA:.3f})")

fig, ax = plt.subplots(figsize=(8, 4.4))
ax.plot(z, formula / (z**2 * ry), label="fine-structure formula (α⁴)")
ax.plot(z, dirac / (z**2 * ry), label="Dirac, exact")
ax.plot(z, kg / (z**2 * ry), "--", label="Klein–Gordon (spin 0)")
ax.axhline(1, color="gray", ls=":", label="Bohr")
ax.set(xlabel="Z", ylabel="1s binding / (Z² Ry)", title="hydrogen-like 1s from Z = 1 to the collapse")
ax.legend()
plt.show()
"""),
    ("md", r"""
## Landau levels and g = 2

In a uniform field the Dirac levels are `√(m² + 2n qB)`
(`aqm.dirac_landau_levels`, a Fock-space diagonalization). Every level
with `n ≥ 1` is doubly degenerate: spin down in Landau level `n_L` sits
exactly on spin up in `n_L + 1` (for `qB > 0`, as computed here; for the
electron's negative charge the roles swap), because the spin splitting equals the
cyclotron spacing. That coincidence is the statement `g = 2`. The dots are
the numerical levels, the lines the closed form.
"""),
    ("code", r"""
print("qB = 0.1, lowest positive levels:", np.round(aqm.dirac_landau_levels(1.0, 0.1)[:7], 8))
fields = np.linspace(0.02, 0.5, 25)
fig, ax = plt.subplots(figsize=(7.5, 4.4))
for qb in fields:
    lv = aqm.dirac_landau_levels(1.0, qb)
    lv = lv[lv < 2.0]
    ax.plot(np.full(lv.size, qb), lv, "k.", ms=4)
qb_fine = np.linspace(0, 0.5, 100)
for n in range(8):
    ax.plot(qb_fine, np.sqrt(1 + 2 * n * qb_fine), lw=0.8, label=f"n = {n}" if n < 4 else None)
ax.set(xlabel="qB / m²", ylabel="E / m", ylim=(0.95, 2.0), title="Dirac Landau levels √(m² + 2n qB)")
ax.legend()
plt.show()
"""),
    ("md", r"""
## The Klein step

A spin-up electron with `E = 2`, `m = 1` meets a step `V₀`.
`aqm.dirac_step_coefficients` matches four-spinors at the step. Below
`V₀ = E − m` the wave is partly transmitted; between `E − m` and `E + m`
it is evanescent and `R = 1`; beyond `E + m = 3`, in the Klein zone, a
transmitted wave reappears in the negative-energy continuum. Choosing the
transmitted momentum by its group velocity gives `T > 0` even for a very
high step; choosing it by its phase velocity gives `R > 1` and `T < 0`.
Both conserve current, `R + T = 1`. Neither is a one-particle answer.
"""),
    ("code", r"""
v0 = np.linspace(0.0, 10.0, 400)          # avoids V0 = E + m exactly, where q = 0 and the spinor degenerates
group = np.array([aqm.dirac_step_coefficients(2.0, v, 1.0, "group") for v in v0])
phase = np.array([aqm.dirac_step_coefficients(2.0, v, 1.0, "phase") for v in v0])
for v in (0.5, 2.0, 5.0):
    rg, tg = aqm.dirac_step_coefficients(2.0, v, 1.0, "group")
    rp, tp = aqm.dirac_step_coefficients(2.0, v, 1.0, "phase")
    print(f"V0 = {v}: group R = {rg:.6f}, T = {tg:.6f};  phase R = {rp:.6f}, T = {tp:.6f}")

fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
for ax, data, name in [(axes[0], group, "group-velocity choice"), (axes[1], phase, "phase-velocity choice")]:
    ax.plot(v0, data[:, 0], label="R")
    ax.plot(v0, data[:, 1], label="T")
    ax.axvspan(1, 3, color="gray", alpha=0.15)
    ax.axvline(3, color="gray", ls=":")
    ax.set(xlabel="step height V₀ (E = 2, m = 1)", title=name, ylim=(-6, 7))
    ax.legend()
axes[0].set_ylabel("R, T")
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## Zitterbewegung (Exercise 7)

Start from the spinor `(1, 0, 0, 0)` with momentum `p` along `z`. It is
not an energy eigenstate: it mixes positive and negative energies, so the
velocity `⟨α_z⟩` (`aqm.zitterbewegung_velocity`) oscillates at `2E`
about its mean, as `(mp/E²)(1 − cos 2Et)`. The amplitude of the trembling
in position, `mp/2E³`, is largest at `p = m/√2`. For an electron the
frequency `2mc²/ħ` and the length `ħ/2mc` follow from the constants.
"""),
    ("code", r"""
t = np.linspace(0, 12, 600)
fig, ax = plt.subplots(figsize=(8, 4))
for p, color in [(0.3, "C0"), (1 / np.sqrt(2), "C1"), (2.0, "C2")]:
    e = np.sqrt(p**2 + 1)
    v = aqm.zitterbewegung_velocity(p, 1.0, t)
    ax.plot(t, v, color=color, label=f"p = {p:.3f}")
    ax.plot(t[::20], (p / e**2) * (1 - np.cos(2 * e * t[::20])), "o", ms=3, color=color)
    print(f"p = {p:.4f}: max |<v_z> - (mp/E^2)(1 - cos 2Et)| = {np.max(np.abs(v - (p / e**2) * (1 - np.cos(2 * e * t)))):.1e}, "
          f"position amplitude mp/2E^3 = {p / (2 * e**3):.6f}")
print(f"electron: 2 m c^2/hbar = {2 * aqm.M_E * aqm.C_LIGHT**2 / aqm.HBAR:.4e} rad/s, "
      f"hbar/(2 m c) = {aqm.HBAR / (2 * aqm.M_E * aqm.C_LIGHT):.4e} m")
ax.set(xlabel="t (1/m)", ylabel="⟨α_z⟩ (units of c)", title="Zitterbewegung of the spinor (1, 0, 0, 0)")
ax.legend()
plt.show()
"""),
    ("md", r"""
## Try this

- Exercise 1: find the unitary that maps the Dirac representation to the
  Weyl one, and check `γ₅ = diag(−1, −1, 1, 1)` there with
  `aqm.dirac_gamma5`.
- Exercise 2: use `aqm.klein_gordon_hydrogen_energy` to find the
  Klein–Gordon `2p–2s` splitting of hydrogen in GHz, and compare with the
  Dirac degeneracy of `2s₁/₂` and `2p₁/₂`.
- Rerun `aqm.dirac_landau_levels(1.0, 0.1, n_fock=20)`. How many levels
  survive the truncation, and are they still paired?
- Extend the Klein-step scan to `E = 1.2`. Where do the three regimes
  begin now?
"""),
]
