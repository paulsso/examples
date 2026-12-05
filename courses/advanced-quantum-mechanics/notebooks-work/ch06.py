SLUG = "scattering"
TITLE = "Scattering Theory in Three Dimensions"
ANCHOR = "chapter-6--scattering-theory-in-three-dimensions"
INTRO = r"""
Phase shifts in, cross sections out. This notebook integrates the radial
equation for a Yukawa potential and sets the exact angular distribution
against the first Born approximation, checks the optical theorem, follows
the scattering length of a square well through its zero-energy bound
states (Exercises 5 and 7), takes the hard sphere from `4πa²` to `2πa²`
and shows the forward diffraction peak that carries the difference, and
recovers Rutherford's formula for alpha particles on gold (Exercise 1).
Units `ħ = m = 1` with lengths in units of the range, except for the
Rutherford cell (MeV and fm).
"""

CELLS = [
    ("md", r"""
## Yukawa: exact partial waves against Born

`aqm.radial_phase_shifts` integrates `u_l″ = [l(l+1)/r² + 2V − k²]u_l` for
all `l ≤ 25` at once (Numerov) and matches to Riccati–Bessel functions.
For `V = g e^{−r}/r` at `k = 1`, the left panel compares
`|f(θ)|²` from the phase shifts (`aqm.partial_wave_amplitude`) with the
Born `f_B = −2g/(1 + q²)` (`aqm.yukawa_born_amplitude`). At `g = −0.1` they
agree to 15% at every angle; at `g = −1` Born misses the backward cross
section by more than a factor of 2. The right panel shows how fast the
phase shifts fall with `l`. The printout checks the optical theorem:
`∫|f|²dΩ` (`aqm.integrated_cross_section`) equals `(4π/k) Im f(0)`.
"""),
    ("code", r"""
k = 1.0
theta = np.linspace(0, np.pi, 181)
q = 2 * k * np.sin(theta / 2)
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
for g, color in [(-0.1, "C0"), (-1.0, "C1")]:
    deltas = aqm.radial_phase_shifts(lambda r: g * np.exp(-r) / r, k, 25)
    amp = lambda th: aqm.partial_wave_amplitude(deltas, k, th)
    axes[0].semilogy(np.degrees(theta), np.abs(amp(theta)) ** 2, color=color, label=f"g = {g}: exact")
    axes[0].semilogy(np.degrees(theta), aqm.yukawa_born_amplitude(q, g, 1.0) ** 2, "--", color=color, label=f"g = {g}: Born")
    axes[1].semilogy(np.arange(26), np.abs(deltas) + 1e-18, "o-", color=color, ms=3, label=f"g = {g}")
    sigma = aqm.integrated_cross_section(amp)
    print(f"g = {g:5}: sigma = int |f|^2 = {sigma:.6f}, (4 pi/k) Im f(0) = {4 * np.pi / k * amp(0.0).imag:.6f}, "
          f"partial-wave sum {aqm.partial_wave_cross_section(deltas, k):.6f}, Born sigma "
          f"{aqm.integrated_cross_section(lambda th: aqm.yukawa_born_amplitude(2 * k * np.sin(th / 2), g, 1.0)):.6f}")
axes[0].set(xlabel="θ (degrees)", ylabel="dσ/dΩ", title="Yukawa, k = μ = 1")
axes[0].legend(fontsize=8)
axes[1].set(xlabel="l", ylabel="|δ_l| (rad)", ylim=(1e-12, 3), title="phase shifts at k = 1")
axes[1].legend()
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## The scattering length of a square well

For an attractive well of depth `K₀²/2` and radius 1, the closed form
`a = 1 − tan K₀/K₀` (`aqm.square_well_scattering_length`) diverges each
time a bound state reaches zero energy, at `K₀ = π/2, 3π/2, …`. The dots
come from the radial solver at `k = 0.001`, as `a = −tan δ₀/k`. Born's
`−K₀²/3` (dashed) sees none of the structure. The two markers are
Exercise 5 (`K₀R = 1.6`, just past the first threshold, `a = 22.395R`) and
Exercise 7 (the first zero of `a` beyond it, `K₀R = 4.4934`).
"""),
    ("code", r"""
def well(k0):
    v0 = -0.5 * k0**2
    return lambda r: np.where(r < 1, v0, np.where(np.abs(r - 1) < 1e-12, 0.5 * v0, 0.0))

k0 = np.linspace(0.02, 5.5, 2000)
a_closed = aqm.square_well_scattering_length(k0)
a_closed[np.abs(a_closed) > 40] = np.nan                      # break the line at the poles
k_dots = np.array([0.5, 1.0, 1.5, 1.6, 2.0, 2.5, 3.0, 3.5, 4.0, 4.4934, 5.0])
a_dots = [-np.tan(aqm.radial_phase_shifts(well(x), 0.001, 0, r_max=20.0)[0]) / 0.001 for x in k_dots]
print(f"Exercise 5: a(K0 R = 1.6) = {aqm.square_well_scattering_length(1.6):.3f} R")
print(f"Exercise 7: a(K0 R = 4.4934) = {aqm.square_well_scattering_length(4.4934):.1e} R; radial solver {a_dots[-2]:.1e} R")

fig, ax = plt.subplots(figsize=(8, 4.5))
ax.plot(k0, a_closed, label="a/R, closed form")
ax.plot(k_dots, a_dots, "ko", ms=4, label="radial solver, k = 0.001")
ax.plot(k0, -k0**2 / 3, "--", label="Born −K₀²R²/3")
for x in (np.pi / 2, 3 * np.pi / 2):
    ax.axvline(x, color="gray", ls=":", lw=0.8)
ax.axhline(0, color="k", lw=0.6)
ax.set(xlabel="K₀R", ylabel="a / R", ylim=(-30, 30), title="square-well scattering length")
ax.legend()
plt.show()
"""),
    ("md", r"""
## The hard sphere: from 4πa² to 2πa²

`aqm.hard_sphere_phase_shifts` gives `tan δ_l = j_l(ka)/y_l(ka)`. The
left panel sums `σ/(πa²)` from `ka = 0.01` to 1000: 4 at low energy,
where the long wave scatters isotropically, and 2 at high energy, never
the classical 1. The right panel is `|f(θ)|²` at three energies: as `ka`
grows a forward peak of angular width about `1/(ka)` appears. It is the
diffraction that forms the shadow, and it carries the second `πa²`.
"""),
    ("code", r"""
def l_max(ka):
    return int(ka + 3 * ka ** (1 / 3) + 15)

kas = np.logspace(-2, 3, 60)
ratio = [aqm.partial_wave_cross_section(aqm.hard_sphere_phase_shifts(x, l_max(x)), x) / np.pi for x in kas]
for x in (0.01, 1, 1000):
    print(f"ka = {x:7g}: sigma/(pi a^2) = {aqm.partial_wave_cross_section(aqm.hard_sphere_phase_shifts(x, l_max(x)), x) / np.pi:.6f}")

fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
axes[0].semilogx(kas, ratio)
for level in (4, 2, 1):
    axes[0].axhline(level, color="gray", ls=":", lw=0.8)
axes[0].set(xlabel="ka", ylabel="σ / πa²", ylim=(0.8, 4.2), title="hard sphere total cross section")
theta = np.linspace(0, np.pi, 2001)
for x in (1, 10, 30):
    deltas = aqm.hard_sphere_phase_shifts(x, l_max(x))
    f2 = np.abs(aqm.partial_wave_amplitude(deltas, x, theta)) ** 2     # a = 1, k = ka
    axes[1].semilogy(np.degrees(theta), f2, label=f"ka = {x}")
axes[1].axhline(0.25, color="k", ls="--", lw=0.8, label="classical a²/4")
axes[1].set(xlabel="θ (degrees)", ylabel="|f|² / a²", title="angular distribution")
axes[1].legend()
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## Rutherford from Yukawa (Exercise 1)

Alpha particles of 5 MeV on gold: `aqm.rutherford_cross_section` gives
517.6 fm²/sr at 90°. The Born amplitude of a Yukawa potential with
`g = Z₁Z₂e²` reproduces it as `μ → 0`. A finite `μ` models the screening
by the atomic electrons; it only matters at angles so small that the
momentum transfer `q` is below `μ`, where it removes the forward
divergence.
"""),
    ("code", r"""
e2 = aqm.ALPHA * aqm.HBARC_MEV_FM                   # MeV fm
g, energy, mass = 2 * 79 * e2, 5.0, 4 * 931.494     # alpha on gold, MeV
k = np.sqrt(2 * mass * energy) / aqm.HBARC_MEV_FM    # 1/fm
print(f"e^2 = {e2:.6f} MeV fm; Rutherford at 90 deg: {aqm.rutherford_cross_section(np.pi / 2, g, energy):.1f} fm^2/sr; "
      f"closest approach {g / energy:.1f} fm")
theta = np.logspace(-7, np.log10(np.pi), 400)
q = 2 * k * np.sin(theta / 2)
fig, ax = plt.subplots(figsize=(7.5, 4.5))
ax.loglog(np.degrees(theta), aqm.rutherford_cross_section(theta, g, energy), "k", lw=2, label="Rutherford")
for mu in (1e-6, 1e-4, 1e-3):
    born = aqm.yukawa_born_amplitude(q, g, mu, mass=mass, hbar=aqm.HBARC_MEV_FM) ** 2
    ax.loglog(np.degrees(theta), born, "--", label=f"Yukawa Born, μ = {mu:g} fm⁻¹")
ratio = aqm.yukawa_born_amplitude(2 * k * np.sin(np.pi / 4), g, 1e-6, mass=mass, hbar=aqm.HBARC_MEV_FM) ** 2 \
        / aqm.rutherford_cross_section(np.pi / 2, g, energy)
print(f"Born (mu = 1e-6 /fm) / Rutherford at 90 deg = {ratio:.6f}")
ax.set(xlabel="θ (degrees)", ylabel="dσ/dΩ (fm²/sr)", title="5 MeV alphas on gold")
ax.legend()
plt.show()
"""),
    ("md", r"""
## Try this

- Exercise 3: compute `Im f(0)` from the exact phase shifts and `kσ_B/(4π)`
  from the Born cross section for `g = −0.1` and `g = −0.01`. How does
  their ratio approach 1?
- Make the Yukawa potential repulsive (`g > 0`). Which partial waves change
  sign, and how does Born fare now?
- Exercise 5: find the bound state of the `K₀R = 1.6` well from
  `K cot(KR) = −κ` and compare `κ` with `1/a`.
- In the hard-sphere cell, measure the width of the forward peak at
  `ka = 10, 30, 100` and check the `1/(ka)` scaling.
"""),
]
