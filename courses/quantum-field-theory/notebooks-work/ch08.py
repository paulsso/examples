SLUG = "photons"
TITLE = "The Electromagnetic Field and Photons"
ANCHOR = "chapter-8--the-electromagnetic-field-and-photons"
INTRO = """
A photon has two polarizations, yet QED calculations sum over four with
`−g_{μν}`. This notebook shows when that is allowed (only for amplitudes that
obey the Ward identity), looks at the norms of the one-photon states of
covariant quantization, and then computes the Casimir energy between two
plates from the regulated mode sum, extrapolates it to `−π²/(720a³)`, and
turns it into a pressure in pascals.
"""

# sections merged into notebook cells (body cells stay within 4-8)
GROUPS = [[0, 1, 2], [3], [4]]

CELLS = [
("md", """
## Two transverse polarizations

`qft.photon_polarizations(k)` returns two real unit vectors orthogonal to `k`
and to each other (Coulomb gauge); their outer products add up to the
transverse projector `δ^{ij} − k^ik^j/|k|²` (`qft.transverse_projector`), whose
eigenvalues are 0, 1, 1: two physical polarizations.
"""),
("code", """
rng = np.random.default_rng(8)
for _ in range(3):
    k3 = rng.normal(size=3)
    eps = qft.photon_polarizations(k3)
    proj = qft.transverse_projector(k3)
    print(f"k = {np.round(k3, 3)}: max |sum eps eps - P| = {np.abs(eps.T @ eps - proj).max():.1e}, "
          f"max |eps.k| = {np.abs(eps @ k3).max():.1e}, eigenvalues of P = {np.round(np.linalg.eigvalsh(proj), 12) + 0}")
"""),
("md", """
## The Ward identity makes `−g_{μν}` legal

For an amplitude `M^μ = c₁ε₁ + c₂ε₂ + c₃k` with `k·M = 0`, the physical sum
`Σ_λ|ε_λ·M|²` equals `−g_{μν}M^μM^{ν*}`. Adding a piece that violates the
identity, `M → M + c (1, 0, 0, 0)`, breaks the equality. The plot sweeps `c`.
The physical sum does not see the timelike piece at all, while the `−g` rule
changes by `−2c Re M⁰ − c²`. The two agree at `c = 0`, where `k·M = 0`, and
otherwise only at the accidental second root `c = −2 Re M⁰`, close to zero for
this `M`.
"""),
("code", """
k3 = np.array([0.3, -1.2, 0.5])
k4 = np.r_[np.linalg.norm(k3), k3]
e4 = [np.r_[0.0, e] for e in qft.photon_polarizations(k3)]
coef = rng.normal(size=3) + 1j * rng.normal(size=3)
conserved = coef[0] * e4[0] + coef[1] * e4[1] + coef[2] * k4
dot = lambda a, b: a @ qft.METRIC @ b

def sums(amp):
    physical = sum(abs(dot(e, amp))**2 for e in e4)
    feynman = -np.real(dot(amp, np.conj(amp)))
    return physical, feynman

cs = np.linspace(-3, 3, 121)
phys, feyn, ward = [], [], []
for c in cs:
    amp = conserved + c * np.array([1.0, 0, 0, 0])
    p, f = sums(amp)
    phys.append(p); feyn.append(f); ward.append(abs(dot(k4, amp)))
fig, ax = plt.subplots(figsize=(6.5, 4))
ax.plot(cs, phys, label="Σ over the 2 physical polarizations")
ax.plot(cs, feyn, "--", label="−g_{μν} M^μ M^ν*")
ax.plot(cs, ward, ":", label="|k·M|")
ax.set(xlabel="violation c", title="the −g rule needs k·M = 0")
ax.legend()
plt.show()
p0, f0 = sums(conserved)
print(f"at c = 0: physical sum {p0:.10f}, -g rule {f0:.10f}")
"""),
("md", """
## Norms in covariant quantization

With `[a_μ, a_ν†] = −g_{μν}`, the one-photon states `ε^μa_μ†|0⟩` have the norm
matrix `−g_{μν}` (`qft.photon_gram_matrix`): one state, the timelike photon,
has norm −1. Restricted to the Lorenz condition `k·ε = 0`, the norms are
0, 1, 1: two photons and one null direction, which is parallel to `k^μ` and
therefore pure gauge.
"""),
("code", """
full = np.linalg.eigvalsh(qft.photon_gram_matrix(k3))
w, vecs = np.linalg.eigh(qft.photon_gram_matrix(k3, lorenz_subspace=True))
print("all four polarizations:", np.round(full, 12) + 0)
print("with k.eps = 0        :", np.round(w, 12) + 0)
from scipy import linalg
basis = linalg.null_space(np.r_[np.linalg.norm(k3), -k3][None, :])   # the same subspace, as 4-vectors
null = basis @ vecs[:, 0]
cosine = abs(null @ k4) / (np.linalg.norm(null) * np.linalg.norm(k4))
print(f"null direction vs k^mu: cosine = {cosine:.12f}")
"""),
("md", """
## The Casimir energy from the mode sum

Between ideal plates a distance `a` apart, `qft.casimir_mode_sum_finite_part(a, δ)`
sums the zero-point energies with a damping `e^{−δω}` and subtracts the bulk
term `3a/(π²δ⁴)`. The remainder tends to `−π²/(720a³) = −0.01370778` for `a = 1`,
with an error that the Euler–Maclaurin formula predicts as `π⁴δ²/(5040a⁵)`.
Richardson extrapolation from `δ = 0.05` and `0.025` removes it.
"""),
("code", """
exact = -np.pi**2 / 720
deltas = np.logspace(np.log10(0.02), np.log10(0.5), 14)
finite = np.array([qft.casimir_mode_sum_finite_part(1.0, d) for d in deltas])
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
axes[0].plot(deltas, finite, "o-", label="finite part")
axes[0].axhline(exact, color="k", ls="--", label="−π²/720")
axes[0].set(xlabel="δ", ylabel="E/A (a = 1)", title="regulated sum minus bulk")
axes[0].legend()
axes[1].loglog(deltas, finite - exact, "o", label="finite part + π²/720")
axes[1].loglog(deltas, np.pi**4 * deltas**2 / 5040, "k-", lw=0.8, label="π⁴δ²/5040")
axes[1].set(xlabel="δ", title="the error is the next Euler–Maclaurin term")
axes[1].legend()
plt.tight_layout()
plt.show()
f1, f2 = qft.casimir_mode_sum_finite_part(1.0, 0.05), qft.casimir_mode_sum_finite_part(1.0, 0.025)
print(f"Richardson (4 f(0.025) - f(0.05))/3 = {(4 * f2 - f1) / 3:.8f};  -pi^2/720 = {exact:.8f}")
"""),
("md", """
## In the laboratory

Restoring `ħc`, `E/A = −π²ħc/(720a³)` (`qft.casimir_energy_per_area_si`) and the
attractive pressure is `P = π²ħc/(240a⁴)` (`qft.casimir_pressure_si`): 1.30 mPa
at 1 μm and 13.0 Pa at 100 nm. It would reach one atmosphere at 10.64 nm, but
there real metals, transparent above their plasma frequency, are nowhere near
ideal plates.
"""),
("code", """
a = np.logspace(-8.3, -5, 200)
fig, ax = plt.subplots(figsize=(6.5, 4.2))
ax.loglog(a * 1e9, qft.casimir_pressure_si(a), label="π²ħc/(240a⁴)")
ax.axhline(101325, color="gray", ls=":", label="1 atm")
for x in (1e-6, 1e-7):
    ax.plot(x * 1e9, qft.casimir_pressure_si(x), "ko")
ax.set(xlabel="plate separation a (nm)", ylabel="pressure (Pa)", title="ideal-plate Casimir pressure")
ax.legend()
plt.show()
print(f"a = 1 um: E/A = {qft.casimir_energy_per_area_si(1e-6) * 1e9:.4f} nJ/m^2, P = {qft.casimir_pressure_si(1e-6) * 1e3:.4f} mPa")
print(f"a = 100 nm: P = {qft.casimir_pressure_si(1e-7):.2f} Pa")
print(f"P = 1 atm at a = {(np.pi**2 * qft.HBAR * qft.C_LIGHT / (240 * 101325))**0.25 * 1e9:.2f} nm")
print(f"force on 1 cm^2 at 1 um: {qft.casimir_pressure_si(1e-6) * 1e-4:.3e} N")
"""),
("md", """
## Try this

- Differentiate `qft.casimir_energy_per_area_si` numerically and check that
  `−d(E/A)/da` is the pressure.
- Repeat the Ward-identity sweep with a violation along `k` itself,
  `M → M + c k`: does the `−g` rule still hold, and why?
- Count polarizations in `d` dimensions: build the projector `δ^{ij} − k̂^ik̂^j`
  in `d − 1` space dimensions and find its rank.
- Change the damping in `casimir_mode_sum_finite_part` to a Gaussian cutoff (in
  your own copy) and check that the finite part is the same.
"""),
]
