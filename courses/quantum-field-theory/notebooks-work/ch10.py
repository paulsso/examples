SLUG = "compton-mott-bhabha"
TITLE = "More QED Processes: Compton, Mott and Bhabha"
ANCHOR = "chapter-10--more-qed-processes-compton-mott-and-bhabha"
INTRO = """
Three classic QED processes. For Compton scattering this notebook plots the
photon's energy loss, the Klein–Nishina angular distribution, and the total
cross section falling far below the classical Thomson value, and it checks
the Klein–Nishina numerator against 16 explicit spinor and polarization
amplitudes. For Mott scattering it shows the spin factor that kills
backscattering, and for Bhabha scattering it splits `|M|²` into t-channel,
s-channel and interference and shows what the Fermi minus sign does.
"""

# sections merged into notebook cells (body cells stay within 4-8)
GROUPS = [[0, 1, 2], [3], [4]]

CELLS = [
("md", """
## Compton kinematics

A photon of energy `k = ω/m` scattered through `θ` keeps the fraction
`ω′/ω = 1/(1 + k(1 − cos θ))` (`qft.compton_energy_ratio`). In wavelength the
shift `λ′ − λ = λ_c(1 − cos θ)` (`qft.compton_shift`) does not depend on the
energy at all, with `λ_c = h/(m_e c) = 2.426 pm`. The 662 keV line of ¹³⁷Cs,
scattered through 90°, comes out at 288.39 keV.
"""),
("code", """
theta = np.linspace(0, np.pi, 181)
fig, ax = plt.subplots(figsize=(6.5, 4))
for k in (0.01, 0.1, 1.0, 10.0):
    ax.plot(np.degrees(theta), qft.compton_energy_ratio(k, theta), label=f"k = ω/m = {k}")
ax.set(xlabel="θ (deg)", ylabel="ω′/ω", title="the photon's energy after scattering")
ax.legend()
plt.show()
k_cs = 662.0 / (qft.M_E_GEV * 1e6)
print(f"Compton wavelength h/(m_e c) = {qft.LAMBDA_COMPTON * 1e12:.6f} pm; shift at 90 deg = {qft.compton_shift(np.pi / 2) * 1e12:.6f} pm")
print(f"662 keV at 90 deg: omega' = {662.0 * qft.compton_energy_ratio(k_cs, np.pi / 2):.4f} keV")
"""),
("md", """
## The Klein–Nishina distribution

`qft.klein_nishina_dcs(k, θ)` is `dσ/dΩ` in units of `r_e²`. At low energy it is
the Thomson pattern `½(1 + cos²θ)`, symmetric front to back; as `k` grows the
recoil factor `(ω′/ω)²` suppresses large angles and the photons go forward.
The dots come from `qft.compton_msq_spinors`, which sums the two diagrams over
explicit spinors and transverse polarizations with no `−g_{μν}` shortcut; they
lie on `2(ω′/ω + ω/ω′ − sin²θ)`, the Klein–Nishina numerator.
"""),
("code", """
fig = plt.figure(figsize=(12, 4.8))
ax = fig.add_subplot(1, 2, 1, projection="polar")
full = np.linspace(0, 2 * np.pi, 361)
for k in (0.001, 0.1, 1.957, 10.0):
    ax.plot(full, qft.klein_nishina_dcs(k, full), label=f"k = {k}")
ax.set_theta_zero_location("E")
ax.set_title("dσ/dΩ / r_e² (photon in along 0°)")
ax.legend(loc="lower left", fontsize=8, bbox_to_anchor=(-0.15, -0.15))

ax = fig.add_subplot(1, 2, 2)
th = np.radians(np.arange(10, 180, 20))
for k in (0.001, 1.957, 50.0):
    P = qft.compton_energy_ratio(k, theta)
    line, = ax.semilogy(np.degrees(theta), 2 * (P + 1 / P - np.sin(theta)**2), label=f"k = {k}")
    ax.semilogy(np.degrees(th), [qft.compton_msq_spinors(k, x) for x in th], "o", ms=4, color=line.get_color())
ax.set(xlabel="θ (deg)", ylabel="⟨|M|²⟩ / e⁴", title="16 spinor amplitudes (dots) vs Klein–Nishina")
ax.legend()
plt.tight_layout()
plt.show()
"""),
("md", """
## The total cross section

`qft.klein_nishina_total(k)` is the closed-form integral in units of `r_e²`,
compared here with `σ_T = (8π/3)r_e² = 0.6652 b` (`qft.thomson_cross_section`).
At 1 MeV (`k = 1.957`) it is already only 0.317 `σ_T`; at
`k = 1000` it is 0.0030 `σ_T`, where the asymptote `(3/8k)(ln 2k + ½)` finally
holds. The cross section falls to half of `σ_T` at `k = 0.6902`. Classical
Thomson scattering, with no recoil, overestimates every one of these.
"""),
("code", """
from scipy import integrate, optimize
sigma_t = 8 * np.pi / 3
print(f"sigma_T = {qft.thomson_cross_section():.5f} b,  r_e = {qft.R_E_CLASSICAL * 1e15:.6f} fm")
ks = np.logspace(-3, 3, 200)
ratio = qft.klein_nishina_total(ks) / sigma_t
fig, ax = plt.subplots(figsize=(6.5, 4.2))
ax.loglog(ks, ratio, label="Klein–Nishina")
big = ks > 3
ax.loglog(ks[big], 3 / (8 * ks[big]) * (np.log(2 * ks[big]) + 0.5), "k--", label="(3/8k)(ln 2k + ½)")
ax.axhline(1.0, color="gray", ls=":", label="Thomson")
for k in (0.1, 1.957, 10.0):
    quad = integrate.quad(lambda t: 2 * np.pi * np.sin(t) * qft.klein_nishina_dcs(k, t), 0, np.pi)[0]
    ax.loglog(k, quad / sigma_t, "ko", ms=5)
    print(f"k = {k:6.3f}: sigma/sigma_T = {qft.klein_nishina_total(k) / sigma_t:.8f} (quadrature {quad / sigma_t:.8f})")
ax.set(xlabel="k = ω/m", ylabel="σ / σ_T", title="Compton scattering falls with energy")
ax.legend()
plt.show()
k_half = optimize.brentq(lambda k: qft.klein_nishina_total(k) / sigma_t - 0.5, 0.1, 2.0)
print(f"sigma = sigma_T/2 at k = {k_half:.4f}, omega = {k_half * qft.M_E_GEV * 1e6:.1f} keV")
"""),
("md", """
## Mott scattering: the spin factor

An electron off a static charge scatters with the Rutherford cross section
(`qft.rutherford_dcs`) times `1 − β² sin²(θ/2)` (`qft.mott_dcs`). The factor
comes from the spinors: `qft.mott_spin_factor_spinors` sums `|ū′γ⁰u|²/(4E²)`
over spins and reproduces it (dots). At `p = m_e`, `β² = ½`; at 1 GeV the
electron is ultra-relativistic, the factor becomes `cos²(θ/2)`, and
backscattering is suppressed by `1 − β² = (m/E)²`, because a vector coupling
conserves helicity.
"""),
("code", """
fig, ax = plt.subplots(figsize=(6.5, 4))
theta = np.linspace(0.05, np.pi, 300)
th = np.radians([30, 60, 90, 120, 150, 170])
for p in (0.2 * qft.M_E_GEV, qft.M_E_GEV, 1.0):
    ratio = qft.mott_dcs(p, theta) / qft.rutherford_dcs(p, theta)
    line, = ax.plot(np.degrees(theta), ratio, label=f"p = {p:.4g} GeV")
    ax.plot(np.degrees(th), [qft.mott_spin_factor_spinors(p, x) for x in th], "o", ms=4, color=line.get_color())
ax.set(xlabel="θ (deg)", ylabel="Mott / Rutherford", title="the electron's spin factor (dots: spinor sums)")
ax.legend()
plt.show()
print(f"1 GeV, 90 deg: {qft.mott_spin_factor_spinors(1.0, np.pi / 2):.8f};  backscattering factor at 180 deg: "
      f"{qft.mott_spin_factor_spinors(1.0, np.pi):.4e} = (m/E)^2 = {qft.M_E_GEV**2 / (1 + qft.M_E_GEV**2):.4e}")
"""),
("md", """
## Bhabha scattering and the Fermi sign

`e⁻e⁺ → e⁻e⁺` has a t-channel (exchange) and an s-channel (annihilation)
diagram with a relative minus sign. With masses neglected,
`¼Σ|M|² = 2e⁴[(s² + u²)/t² + 2u²/(st) + (t² + u²)/s²]`
(`qft.bhabha_msq_massless`): t-channel, interference and s-channel. The
interference is negative. `qft.bhabha_msq_spinors` takes the relative sign as
an argument; with the wrong sign `+1` the interference flips and the result is
too large. At `√s = 10 GeV` and `cos θ = 0.5` the pieces are `50 + 1.25 − 9 = 42.25`.
The right panel compares the Bhabha `dσ/dΩ` (`qft.bhabha_dcs`) with
`e⁺e⁻ → μ⁺μ⁻`: the `1/t²` pole makes small-angle Bhabha scattering huge, which
is why colliders use it to measure their luminosity.
"""),
("code", """
sqrt_s = 10.0
s = sqrt_s**2
c = np.linspace(-0.95, 0.95, 200)
t, u = -s / 2 * (1 - c), -s / 2 * (1 + c)
t_ch = 2 * (s**2 + u**2) / t**2
s_ch = 2 * (t**2 + u**2) / s**2
inter = 4 * u**2 / (s * t)
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axes[0]
ax.semilogy(c, qft.bhabha_msq_massless(s, t, u), "k", lw=2, label="total")
ax.semilogy(c, t_ch, label="t-channel")
ax.semilogy(c, s_ch, label="s-channel")
ax.semilogy(c, -inter, "--", label="−interference")
cp = np.array([-0.8, -0.4, 0.0, 0.5, 0.8])
for sign, mark in ((-1, "ko"), (+1, "rs")):
    vals = [qft.bhabha_msq_spinors(*qft.qed_cm_kinematics(sqrt_s, qft.M_E_GEV, qft.M_E_GEV, np.arccos(x)),
                                   relative_sign=sign) for x in cp]
    ax.semilogy(cp, vals, mark, ms=5, mfc="none", label=f"spinors, relative sign {sign:+d}")
ax.set(xlabel="cos θ", ylabel="¼Σ|M|² / e⁴", title="Bhabha at √s = 10 GeV")
ax.legend(fontsize=7)
axes[1].semilogy(c, qft.bhabha_dcs(sqrt_s, c) * qft.GEV2_TO_NB, label="e⁺e⁻ → e⁺e⁻")
axes[1].semilogy(c, qft.ee_mumu_dcs(sqrt_s, c) * qft.GEV2_TO_NB, label="e⁺e⁻ → μ⁺μ⁻")
axes[1].set(xlabel="cos θ", ylabel="dσ/dΩ (nb/sr)", title="the 1/t² pole")
axes[1].legend()
plt.tight_layout()
plt.show()
p = qft.qed_cm_kinematics(sqrt_s, qft.M_E_GEV, qft.M_E_GEV, np.arccos(0.5))
print(f"cos 0.5: spinors (sign -1) {qft.bhabha_msq_spinors(*p):.6f}, sign +1 {qft.bhabha_msq_spinors(*p, relative_sign=+1):.6f}")
"""),
("md", """
## Try this

- Find the Compton edge of the 662 keV line: the largest kinetic energy an
  electron can take, at `θ = 180°`.
- Plot `qft.klein_nishina_dcs` at `k = 10⁻⁷` and compare with `½(1 + cos²θ)`.
- Evaluate the Bhabha `¼Σ|M|²` at 90°, where `t = u = −s/2`, and compare with
  `9e⁴`.
- Use `qft.mott_dcs` with `Z = 79` (gold) and compare a 1 GeV electron with a
  spinless particle of the same momentum.
"""),
]
