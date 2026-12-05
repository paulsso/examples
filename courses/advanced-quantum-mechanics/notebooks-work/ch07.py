SLUG = "wkb"
TITLE = "The WKB Approximation and Semiclassical Physics"
ANCHOR = "chapter-7--the-wkb-approximation-and-semiclassical-physics"
INTRO = r"""
Semiclassics with error bars. This notebook compares Bohr–Sommerfeld
levels with exact ones for the oscillator and the quartic well, lays a WKB
wave function over an exact eigenstate to show where the approximation
holds and where it fails, measures the double-well tunneling splitting
against the instanton and the textbook WKB formulas (Exercise 7), and
puts six alpha emitters on a Geiger–Nuttall plot with Gamow's model.
Units `ħ = m = 1`, except for alpha decay (MeV, fm, seconds).
"""

CELLS = [
    ("md", r"""
## Bohr–Sommerfeld against exact levels

`aqm.bohr_sommerfeld_energies` solves `∮p dx = 2π(n + μ)` numerically.
For the oscillator with the Maslov `μ = ½` it is exact; with `μ = 0` every
level is low by `ħω/2`. For `H = p²/2 + x⁴` the exact levels come from
`aqm.grid_energies` (finite differences, Richardson-extrapolated). The
relative error of WKB is 18% for the ground state and then falls like
`(n + ½)⁻²` (the dashed line).
"""),
    ("code", r"""
ho = lambda x: 0.5 * x**2
print("oscillator, mu = 1/2:", np.round(aqm.bohr_sommerfeld_energies(ho, 6, 0.0, -20, 20), 10))
print("oscillator, mu = 0:  ", np.round(aqm.bohr_sommerfeld_energies(ho, 6, 0.0, -20, 20, maslov=0.0), 10))

quartic = lambda x: x**4
n = np.arange(21)
wkb = aqm.bohr_sommerfeld_energies(quartic, 21, 0.0, -10, 10)
exact = aqm.grid_energies(quartic, 12.0, 3000, 21)
rel = (wkb - exact) / exact
for k in (0, 1, 2, 5, 10, 20):
    print(f"x^4, n = {k:2d}: exact {exact[k]:11.7f}   WKB {wkb[k]:11.7f}   relative error {rel[k]:+.3e}")

fig, ax = plt.subplots(figsize=(7, 4.2))
ax.loglog(n + 0.5, np.abs(rel), "o", label="|WKB − exact| / exact")
ax.loglog(n + 0.5, abs(rel[10]) * (10.5 / (n + 0.5)) ** 2, "k--", lw=0.8, label="∝ (n + ½)⁻²")
ax.set(xlabel="n + ½", ylabel="relative error", title="quartic oscillator: Bohr–Sommerfeld")
ax.legend()
plt.show()
"""),
    ("md", r"""
## A WKB wave function over an exact one

The state `n = 10` of the quartic well. The exact density (from
`aqm.fd_hamiltonian` and `aqm.eigenstates`) is set against the WKB form
`(2/(T p)) cos²(∫_a^x p dx′ − π/4)`, normalized with `T = ∫dx/p`, and its
envelope, the classical density `1/(T p)`. Inside the well the two
densities coincide. Near the turning points `p → 0` and WKB blows up;
there the Airy function takes over, over a few Airy lengths `ℓ`.
"""),
    ("code", r"""
from scipy.integrate import trapezoid
level = 10
x, h = aqm.grid(1600, 8.0)
e_grid, psi = aqm.eigenstates(aqm.fd_hamiltonian(quartic(x), h), k=level + 1, h=h)
energy = wkb[level]
a, b = aqm.turning_points(quartic, energy, 0.0, -5, 5)
inside = (x > a) & (x < b)
p = np.sqrt(2 * np.clip(energy - quartic(x), 0, None))
phase = np.concatenate([[0.0], np.cumsum(0.5 * (p[1:] + p[:-1]) * h)])
phase -= np.interp(a, x, phase)
period = trapezoid(np.where(inside, 1 / np.where(p > 0, p, 1), 0), x)
dens_wkb = np.where(inside, 2 / (period * np.where(p > 0, p, 1)) * np.cos(phase - np.pi / 4) ** 2, np.nan)
print(f"E_10: grid {e_grid[level]:.6f}, Bohr-Sommerfeld {energy:.6f}; turning points {a:.4f}, {b:.4f}; "
      f"Airy length at b: {(1 / (2 * 4 * b**3)) ** (1 / 3):.4f}")

fig, ax = plt.subplots(figsize=(9, 4.2))
ax.plot(x, psi[:, level] ** 2, "k", lw=1.5, label="exact |ψ₁₀|²")
ax.plot(x, dens_wkb, "C1", lw=1, label="WKB")
ax.plot(x, np.where(inside, 1 / (period * np.where(p > 0, p, 1)), np.nan), "C0--", lw=1, label="classical 1/(T p)")
for tp in (a, b):
    ax.axvline(tp, color="gray", ls=":")
ax.set(xlabel="x", ylim=(0, 1.2 * np.max(psi[:, level] ** 2)), xlim=(-3, 3), title="quartic well, n = 10")
ax.legend()
plt.show()
"""),
    ("md", r"""
## The double-well splitting

`V = (x² − a²)²/(8a²)` has minima at `±a` with `ω = 1` and a barrier
action `S₀ = 2a²/3`. The exact splitting is `E₁ − E₀` from
`aqm.grid_energies`. The instanton formula
(`aqm.double_well_splitting_instanton`) approaches it as `S₀` grows, at the
rate of its correction `1 − 71/(72S₀)` (right, dashed). The textbook WKB
formula (`aqm.double_well_splitting_wkb`) looks closer for `a ≳ 2.5`, but
its prefactor is off by `√(e/π)` for deep barriers. It needs `ħω/2` below
the barrier top `a²/8`, that is `a > 2`. The printout is
Exercise 7, `a = 3`.
"""),
    ("code", r"""
depths = np.array([2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0])
exact_split, inst, naive = [], [], []
for a in depths:
    e = aqm.grid_energies(lambda y: aqm.double_well_potential(y, a), 2 * a + 14, 3000, 2)
    exact_split.append(e[1] - e[0])
    inst.append(aqm.double_well_splitting_instanton(a))
    naive.append(aqm.double_well_splitting_wkb(a) if a > 2 else np.nan)   # a = 2: E at the barrier top
exact_split, inst, naive = map(np.array, (exact_split, inst, naive))
s0 = 2 * depths**2 / 3
k3 = list(depths).index(3.0)
print(f"Exercise 7, a = 3: exact {exact_split[k3]:.5f}, instanton {inst[k3]:.5f}, "
      f"with 1 - 71/(72 S0): {inst[k3] * (1 - 71 / (72 * s0[k3])):.5f}")

fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
axes[0].semilogy(depths, exact_split, "ko", label="exact (grid)")
a_fine = np.linspace(2.0, 5.0, 61)
axes[0].semilogy(a_fine, [aqm.double_well_splitting_instanton(a) for a in a_fine], "C0-", label="instanton")
axes[0].semilogy(a_fine[1:], [aqm.double_well_splitting_wkb(a) for a in a_fine[1:]], "C1--", label="textbook WKB")
axes[0].set(xlabel="a (minima at ±a)", ylabel="ΔE", title="tunneling splitting")
axes[0].legend()
axes[1].plot(1 / s0, exact_split / inst, "ko", label="exact / instanton")
axes[1].plot(1 / s0, 1 - 71 / (72 * s0), "k--", lw=0.8, label="1 − 71/(72 S₀)")
axes[1].plot(1 / s0, naive / inst, "C1s", ms=4, label="textbook WKB / instanton")
axes[1].axhline(np.sqrt(np.e / np.pi), color="C1", ls=":", lw=0.8, label="√(e/π)")
axes[1].set(xlabel="1 / S₀", ylabel="ratio", title="approach to the instanton result")
axes[1].legend(fontsize=8)
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## Gamow's alpha decay and the Geiger–Nuttall law

`aqm.alpha_decay_log10_half_life` is Gamow's model with a touching-spheres
radius and no fitted parameter. The six measured half-lives (the chapter's
table) span 21 decades and lie close to a straight line in `Z_d/√Q`. The
model follows them to within 1.2 decades. The grey curve is the model
for a daughter with `Z = 84`, `A = 218` as `Q` varies: nearly straight.
Exercise 6 derives its slope from the leading Gamow term, which neglects
the nuclear radius; the printout compares the two.
"""),
    ("code", r"""
nuclei = [("Th-232", 88, 228, 4.082, 17.65), ("U-238", 90, 234, 4.270, 17.15),
          ("Ra-226", 86, 222, 4.871, 10.70), ("Po-210", 82, 206, 5.407, 7.08),
          ("Rn-222", 84, 218, 5.590, 5.52), ("Po-214", 82, 210, 7.833, -3.78)]
print("nucleus   Q/MeV   Z_d/sqrt(Q)   model   measured")
fig, ax = plt.subplots(figsize=(7.5, 4.5))
for name, z, a, q, measured in nuclei:
    model = aqm.alpha_decay_log10_half_life(z, a, q)
    print(f"{name:8s} {q:6.3f}   {z / np.sqrt(q):9.3f}   {model:+6.2f}   {measured:+6.2f}")
    ax.plot(z / np.sqrt(q), measured, "ko")
    ax.plot(z / np.sqrt(q), model, "C1s")
    ax.annotate(name, (z / np.sqrt(q), measured), textcoords="offset points", xytext=(5, -10), fontsize=8)
qs = np.linspace(4.0, 9.0, 60)
curve = aqm.alpha_decay_log10_half_life(84, 218, qs)
ax.plot(84 / np.sqrt(qs), curve, color="gray", lw=1, label="model, Z_d = 84, A_d = 218")
slope = np.polyfit(84 / np.sqrt(qs), curve, 1)[0]
mu_c2 = 4 * 218 * 931.494 / 222
print(f"slope of the model curve: {slope:.3f}; leading term with R -> 0 (Exercise 6): "
      f"{4 * np.pi * aqm.ALPHA * np.sqrt(mu_c2 / 2) / np.log(10):.3f} MeV^(1/2)")
ax.plot([], [], "ko", label="measured")
ax.plot([], [], "C1s", label="Gamow model")
ax.set(xlabel="Z_d / √(Q/MeV)", ylabel="log₁₀ (t½ / s)", title="Geiger–Nuttall")
ax.legend()
plt.show()
"""),
    ("md", r"""
## Try this

- Exercise 4: run `aqm.bohr_sommerfeld_energies` on the Morse potential
  `V = 10(1 − e^{−x})²` and compare with `aqm.grid_energies`. How many
  bound levels are there?
- Exercise 3: change the quartic well's exponent to 6. Does the relative
  error still fall like `(n + ½)⁻²`?
- In the WKB cell, try `level = 0` and `level = 2`. When does the WKB
  density stop resembling the exact one?
- Exercise 1: for `V = x`, compare the point where `|dƛ/dx| = 1` with the
  Airy length `(ħ²/2mF)^{1/3}`.
"""),
]
