SLUG = "radar-cross-section"
TITLE = "Targets and Radar Cross Section"
ANCHOR = "chapter-3--targets-and-radar-cross-section"
INTRO = r"""
Radar cross section has little to do with physical size. This notebook
evaluates the exact Mie series of a conducting sphere across the Rayleigh,
resonance and optical regions, and follows a 10 cm sphere from VHF to
X-band. It sets the narrow specular flash of a tilted flat plate against
the on-axis RCS of a corner reflector, then compares detection curves of
steady and fluctuating (Swerling) targets with a seeded Monte Carlo. The
last cell asks where fluctuation stops hurting and starts helping.
"""

CELLS = [
    ("md", r"""
## The sphere across three regions

`radar.sphere_rcs_normalized(ka)` sums the Mie series for `σ/πa²`. Below
`ka ≈ 0.5` it follows the Rayleigh law `9(ka)⁴` (dashed), so a small
sphere's echo falls as `λ⁻⁴`. In the resonance region the specular echo
and the creeping wave around the back interfere, and the RCS oscillates
about `πa²`: it peaks at 3.6550 times `πa²` at `ka = 1.028`, a
circumference of about one wavelength. In the optical region it settles
towards 1. `radar.sphere_scattering_efficiency` (orange) tends to 2 instead,
the extinction paradox. On the right, `radar.sphere_rcs` gives a 10 cm
sphere in dBsm against frequency: −32.67 dBsm at 100 MHz, −9.42 dBsm at
477 MHz and −15.19 dBsm at 10 GHz. It is brightest in the resonance region.
"""),
    ("code", r"""
ka = np.logspace(np.log10(0.05), np.log10(50), 1500)
s = radar.sphere_rcs_normalized(ka)
q = radar.sphere_scattering_efficiency(ka)
i_peak = np.argmax(s)
freq = np.logspace(np.log10(30e6), np.log10(20e9), 1200)
a = 0.10

fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
ax = axes[0]
ax.axvspan(0.05, 0.5, color="C0", alpha=0.07)
ax.axvspan(10, 50, color="C2", alpha=0.07)
ax.loglog(ka, s, lw=2, label="backscatter σ/πa² (Mie)")
ax.loglog(ka, q, lw=1, color="C1", label="total scattering / πa²")
ax.loglog(ka[ka < 1.5], 9 * ka[ka < 1.5] ** 4, "k--", lw=1, label="Rayleigh 9(ka)⁴")
ax.axhline(1, color="0.4", lw=0.8, ls=":")
ax.plot(ka[i_peak], s[i_peak], "o", color="C3", ms=8)
ax.text(0.07, 2.0, "Rayleigh", fontsize=9)
ax.text(2.0, 0.08, "resonance", fontsize=9)
ax.text(14, 0.08, "optical", fontsize=9)
ax.set(xlabel="ka = 2πa/λ", ylabel="normalized cross section", ylim=(1e-5, 10), title="conducting sphere")
ax.legend(loc="lower right", fontsize=9)

ax = axes[1]
ax.semilogx(freq / 1e9, radar.db10(radar.sphere_rcs(a, freq)), lw=2, label="a = 10 cm, Mie")
ax.axhline(float(radar.db10(np.pi * a ** 2)), color="0.4", ls=":", label="optical πa²")
for f in (100e6, 477e6, 10e9):
    ax.plot(f / 1e9, float(radar.db10(radar.sphere_rcs(a, f))), "o", color="C3")
ax.set(xlabel="frequency (GHz)", ylabel="RCS (dBsm)", ylim=(-60, -5), title="one sphere, many frequencies")
ax.legend(loc="lower right")
for ax in axes:
    ax.grid(alpha=0.3, which="both")
plt.tight_layout()
plt.show()

print(f"peak sigma/pi a^2 on this grid: {s[i_peak]:.4f} at ka = {ka[i_peak]:.3f}")
for f in (100e6, 477e6, 10e9):
    print(f"  f = {f / 1e6:7.0f} MHz: ka = {2 * np.pi * a / float(radar.wavelength(f)):6.3f}, "
          f"sigma = {float(radar.db10(radar.sphere_rcs(a, f))):7.2f} dBsm")
"""),
    ("md", r"""
## Plate and corner reflector

A 1 m × 1 m plate at 10 GHz has `4πA²/λ²`, 41.46 dBsm, head-on
(`radar.flat_plate_rcs`). Tilt it and the physical-optics pattern
`radar.rect_plate_rcs` collapses: 35.92 dBsm at 0.5°, a null at 0.859°,
and sidelobes that fall off as the plate turns further. A trihedral corner
reflector with 1 m edges (`radar.trihedral_rcs`) gives 36.68 dBsm on its
axis and, unlike the plate, holds a large RCS over a wide cone of angles,
which is why corner reflectors calibrate radars and SAR images.
"""),
    ("code", r"""
f0 = 10e9
theta = np.radians(np.linspace(-6, 6, 4001))
plate = radar.rect_plate_rcs(1.0, 1.0, theta, f0)
null = np.degrees(np.arcsin(float(radar.wavelength(f0)) / 2))

fig, ax = plt.subplots(figsize=(9, 4))
ax.plot(np.degrees(theta), radar.db10(np.maximum(plate, 1e-6)), lw=1.5, label="1 m × 1 m plate (physical optics)")
ax.axhline(float(radar.db10(radar.trihedral_rcs(1.0, f0))), color="C1", ls="--",
           label="trihedral, 1 m edges, on axis")
for x in (-null, null):
    ax.axvline(x, color="0.5", ls=":", lw=1)
ax.set(xlabel="tilt angle θ (deg)", ylabel="RCS (dBsm)", ylim=(-10, 45), title="10 GHz: the specular flash")
ax.legend(loc="lower center")
ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()

for deg in (0.0, 0.5, 1.0, 2.0):
    print(f"plate at {deg:3.1f} deg: {float(radar.db10(radar.rect_plate_rcs(1, 1, np.radians(deg), f0))):+6.2f} dBsm")
print(f"first null asin(lam/2a) = {null:.3f} deg; trihedral {float(radar.db10(radar.trihedral_rcs(1.0, f0))):.2f} dBsm")
"""),
    ("md", r"""
## Fluctuating targets: Swerling 0, 1 and 3

`radar.swerling_detection_probability` gives the single-pulse `P_d` at
`P_fa = 10⁻⁶` for a steady target (Marcum Q), an exponential RCS
(Swerling 1) and a chi-square-4 RCS (Swerling 3). The dots are a seeded
Monte Carlo (`radar.monte_carlo_detection_probability`, 4000 trials each).
For `P_d = 0.9` the steady target needs 13.18 dB, Swerling 1 21.14 dB and
Swerling 3 17.30 dB: fluctuation costs 7.96 and 4.11 dB. At low `P_d` the
curves cross, and a fluctuating target needs less SNR, because an
occasional strong glint is a detection.
"""),
    ("code", r"""
pfa = 1e-6
snr_db = np.linspace(0, 30, 301)
rng = np.random.default_rng(3)
mc_db = np.arange(6, 30, 3.0)
fig, ax = plt.subplots(figsize=(8, 4.5))
for i, (case, label) in enumerate([(0, "Swerling 0 (steady)"), (1, "Swerling 1"), (3, "Swerling 3")]):
    pd = radar.swerling_detection_probability(radar.from_db10(snr_db), pfa, case)
    ax.plot(snr_db, pd, color=f"C{i}", lw=2, label=label)
    mc = [radar.monte_carlo_detection_probability(float(radar.from_db10(x)), pfa, 4000, swerling=case, rng=rng)
          for x in mc_db]
    ax.plot(mc_db, mc, "o", color=f"C{i}", ms=5)
ax.axhline(0.9, color="0.5", ls=":", lw=1)
ax.set(xlabel="mean single-pulse SNR (dB)", ylabel="P_d", title="P_fa = 1e-6, one pulse (dots: Monte Carlo)")
ax.legend(loc="lower right")
ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()

for case in (0, 1, 3):
    print(f"Swerling {case}: P_d = 0.9 needs {radar.swerling_required_snr_db(0.9, pfa, case):.2f} dB")
"""),
    ("md", r"""
## Try this

Where do the steady and Swerling 1 curves cross? At `P_d = 0.3` the
fluctuating target already needs less, 10.20 dB against 10.30 dB. Change
`pfa` or the case and find the crossover, or try Exercise 1: a 1 mm sphere
at λ = 10 cm, deep in the Rayleigh region.
"""),
    ("code", r"""
from scipy.optimize import brentq

pfa_try, case = 1e-6, 1
gap = lambda pd: radar.swerling_required_snr_db(pd, pfa_try, case) - radar.swerling_required_snr_db(pd, pfa_try, 0)
for pd in (0.3, 0.5, 0.7, 0.9):
    print(f"P_d = {pd}: Swerling {case} minus steady = {gap(pd):+.2f} dB")
print(f"crossover at P_d = {brentq(gap, 0.3, 0.9):.4f}")

a, lam = 1e-3, 0.10
ka = 2 * np.pi * a / lam
print(f"1 mm sphere at 10 cm: ka = {ka:.4f}, Mie {float(radar.db10(radar.sphere_rcs(a, radar.C_LIGHT / lam))):.2f} dBsm, "
      f"Rayleigh {float(radar.db10(9 * np.pi * a**2 * ka**4)):.2f} dBsm")
"""),
]
