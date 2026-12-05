SLUG = "running-alpha"
TITLE = "Radiative Corrections: Loops, Regularization and Running α"
ANCHOR = "chapter-11--radiative-corrections-loops-regularization-and-running-α"
INTRO = """
Loops diverge, regulators disagree about constants, and the coefficient of the
logarithm survives: it makes the coupling run. This notebook compares a cutoff
with dimensional regularization, plots the electron's vacuum polarization from
the Uehling regime to the Z mass, runs `1/α` from 137.036 towards the Z with
lepton loops alone, and builds the electron's `g − 2` order by order against
the measured value. Masses and momenta are in GeV.
"""

# sections merged into notebook cells (body cells stay within 4-8)
GROUPS = [[0, 1], [2], [3, 4]]

CELLS = [
("md", """
## Two regulators, one logarithm

The Euclidean bubble `∫d⁴k_E/(2π)⁴ (k² + m²)⁻²` with `|k_E| < Λ`
(`qft.euclidean_bubble_cutoff`) grows like `[ln(Λ²/m²) − 1]/16π²`. Dimensional
regularization gives `[2/ε − γ_E + ln 4π − ln(m²/μ²)]/16π²` instead: a different
constant, but the same coefficient `1/16π² = 0.006333` of the logarithm.
"""),
("code", """
from scipy import integrate
m = 1.0
lam = np.logspace(0, 4, 200)
bubble = qft.euclidean_bubble_cutoff(lam, m)
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
axes[0].semilogx(lam, bubble, label="cutoff, closed form")
axes[0].semilogx(lam, (np.log(lam**2 / m**2) - 1) / (16 * np.pi**2), "k--", label="[ln(Λ²/m²) − 1]/16π²")
for x in (10.0, 1000.0):
    radial = integrate.quad(lambda k: k**3 / (k**2 + m**2)**2, 0, x)[0] / (8 * np.pi**2)
    axes[0].plot(x, radial, "ko")
    print(f"Lambda/m = {x:6.0f}: closed form {qft.euclidean_bubble_cutoff(x, m):.8f}, radial quadrature {radial:.8f}")
axes[0].set(xlabel="Λ/m", ylabel="I(Λ)", title="the bubble with a hard cutoff")
axes[0].legend()
slope = np.gradient(bubble, np.log(lam**2))
axes[1].semilogx(lam, slope, label="dI/d ln Λ²")
axes[1].axhline(1 / (16 * np.pi**2), color="k", ls="--", label="1/16π²")
axes[1].set(xlabel="Λ/m", title="the coefficient of the logarithm")
axes[1].legend()
plt.tight_layout()
plt.show()
"""),
("md", """
## Vacuum polarization

`qft.vacuum_polarization(Q, m)` is the renormalized one-loop `Π̂(−Q²)` of a
fermion of mass `m`, in closed form (a power series below `Q² = 0.1m²`). For
`Q ≪ m` it is the Uehling term `αQ²/(15πm²)`; for `Q ≫ m` it is
`(α/3π)[ln(Q²/m²) − 5/3]`. The bare leading log
(`qft.vacuum_polarization_leading_log`) is useless near and below `2m`, and
below `Q = m` it even has the wrong sign.
"""),
("code", """
m_e = qft.LEPTON_MASSES_GEV["e"]
q = np.logspace(-5, 2.2, 300)
full = qft.vacuum_polarization(q, m_e)
ll = qft.vacuum_polarization_leading_log(q, m_e)
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.loglog(q, full, "k", lw=2, label="one loop, exact")
ax.loglog(q, qft.ALPHA * q**2 / (15 * np.pi * m_e**2), "--", label="Uehling αQ²/(15πm²)")
ax.loglog(q[ll > 0], ll[ll > 0], ":", label="leading log (α/3π) ln(Q²/m²)")
sub = ll - 5 / 3 * qft.ALPHA / (3 * np.pi)
ax.loglog(q[sub > 0], sub[sub > 0], "-.", label="leading log − (5/3)(α/3π)")
ax.axvline(2 * m_e, color="gray", lw=0.8)
ax.set(xlabel="Q (GeV)", ylabel="Π̂(−Q²)", ylim=(1e-12, 0.1), title="electron loop")
ax.legend(fontsize=8)
plt.show()
for x in (1e-4, 1e-3, 1.0, qft.M_Z_GEV):
    print(f"Q = {x:9.4g} GeV: Pi = {qft.vacuum_polarization(x, m_e):.7e}, leading log {qft.vacuum_polarization_leading_log(x, m_e):+.6e}")
"""),
("md", """
## The running coupling

`qft.alpha_running(Q, fermions, leading_log)` sums the loops,
`α(Q²) = α/(1 − Σ_f Π̂_f)`. The electron alone takes `1/α = 137.036` to 134.65 at
`Q = M_Z` (134.47 at leading log); the muon and tau bring it to 132.73. The
measured value is about 1/128.9. The gap, `Δα_had ≈ 0.028`, is hadronic vacuum
polarization, which cannot be computed from quark loops because confined
quarks have no pole mass: the right panel puts the five light quarks into the
leading-log formula with "constituent" and with "current" masses, and the
answer is whatever mass one assumes.
"""),
("code", """
leptons = [(mass, -1.0, 1) for mass in qft.LEPTON_MASSES_GEV.values()]
electron = leptons[:1]
qs = np.logspace(-3, np.log10(200), 200)
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axes[0]
ax.semilogx(qs, 1 / qft.alpha_running(qs, electron, leading_log=False), label="electron loop")
ax.semilogx(qs, 1 / qft.alpha_running(qs, leptons, leading_log=False), label="e, μ, τ loops")
hi = qs[qs > 5.0]                       # the leading log only makes sense above every threshold
ax.semilogx(hi, 1 / qft.alpha_running(hi, leptons, leading_log=True), ":", label="e, μ, τ, leading log (Q > 5 GeV)")
ax.plot(qft.M_Z_GEV, 128.9, "k*", ms=12, label="measured at M_Z")
ax.set(xlabel="Q (GeV)", ylabel="1/α(Q²)", title="QED coupling with lepton loops")
ax.legend()
for name, f in (("electron only", electron), ("e + mu + tau", leptons)):
    print(f"1/alpha(M_Z), {name:13s}: leading log {1 / qft.alpha_running(qft.M_Z_GEV, f):.3f}, "
          f"one loop {1 / qft.alpha_running(qft.M_Z_GEV, f, leading_log=False):.3f}")
d_lep = 1 - qft.ALPHA * 1 / qft.alpha_running(qft.M_Z_GEV, leptons, leading_log=False)
print(f"Delta alpha_lep = {d_lep:.5f};  1/128.9 needs Delta alpha_had = {1 - qft.ALPHA * 128.9 - d_lep:.4f}")

charges = [2 / 3, -1 / 3, -1 / 3, 2 / 3, -1 / 3]
ax = axes[1]
for label, masses in (("constituent", (0.3, 0.3, 0.5, 1.5, 4.5)), ("current", (0.0022, 0.0047, 0.095, 1.27, 4.18))):
    quarks = [(mq, qq, 3) for mq, qq in zip(masses, charges)]
    d_had = sum(qft.vacuum_polarization_leading_log(qft.M_Z_GEV, mq, qq, 3) for mq, qq, _ in quarks)
    ax.semilogx(hi, 1 / qft.alpha_running(hi, leptons + quarks, leading_log=True), label=f"+ quarks, {label} masses")
    print(f"quark loops at M_Z, {label:11s} masses: Delta alpha_had = {d_had:.4f}")
ax.semilogx(hi, 1 / qft.alpha_running(hi, leptons, leading_log=True), "k:", label="leptons only")
ax.plot(qft.M_Z_GEV, 128.9, "k*", ms=12)
ax.set(xlabel="Q (GeV)", ylabel="1/α(Q²)", title="leading log with quark loops")
ax.legend(fontsize=8)
plt.tight_layout()
plt.show()
"""),
("md", """
## The electron's g − 2

Schwinger's one-loop result `a_e = α/2π = 0.0011614` differs from the measured
`a_e = 0.00115965218` by only 1.758 × 10⁻⁶. `qft.electron_anomaly_qed(n)`
adds the mass-independent QED coefficients through `(α/π)ⁿ`, with `C₂`
(`qft.electron_anomaly_c2`) in closed form, and `qft.electron_anomaly_heavy_vp`
the muon and tau vacuum-polarization loops on the vertex's internal photon. The
first three orders each gain about two digits; after four loops and the muon
and tau loops, theory and measurement differ by `2.1 × 10⁻¹²`,
1.8 parts per billion. CODATA's `α` is partly fitted to `a_e` itself, so this
is a consistency check.
"""),
("code", """
from scipy import constants as sc
a_meas = sc.physical_constants["electron mag. mom. anomaly"][0]
orders = np.arange(1, 5)
a_n = np.array([qft.electron_anomaly_qed(n) for n in orders])
heavy = qft.electron_anomaly_heavy_vp(qft.LEPTON_MASSES_GEV["mu"]) + qft.electron_anomaly_heavy_vp(qft.LEPTON_MASSES_GEV["tau"])
for n, a in zip(orders, a_n):
    print(f"through (alpha/pi)^{n}: a_e = {a:.13f}   minus measured {a - a_meas:+.3e}")
print(f"C2 = {qft.electron_anomaly_c2():.12f}; mu and tau loops {heavy:.3e}; "
      f"final remainder {a_n[-1] + heavy - a_meas:+.2e}")
fig, ax = plt.subplots(figsize=(6, 3.8))
ax.semilogy(orders, np.abs(a_n - a_meas), "o-", label="|theory − measured|, mass-independent QED")
ax.semilogy([4], [abs(a_n[-1] + heavy - a_meas)], "s", ms=8, label="… plus μ and τ loops")
ax.set(xticks=orders, xlabel="loops included", ylabel="|Δa_e|", title="electron g − 2, order by order")
ax.legend(fontsize=8)
plt.show()
"""),
("md", """
## Soft photons

An `e⁺e⁻` beam radiates soft photons with the spectrum `dP ≈ β dω/ω`, where
`β = (2α/π)[ln(s/m_e²) − 1]` (`qft.isr_radiator`). At the B factories,
`√s = 10.58 GeV`, `β = 0.0877`: about one event in five radiates a photon
carrying between 1% and 10% of the beam energy.
"""),
("code", """
roots = np.logspace(-1, 3, 200)
fig, ax = plt.subplots(figsize=(6, 3.8))
ax.semilogx(roots, qft.isr_radiator(roots))
ax.plot(10.58, qft.isr_radiator(10.58), "ko")
ax.set(xlabel="√s (GeV)", ylabel="β", title="initial-state radiator (2α/π)[ln(s/m²) − 1]")
plt.show()
b = qft.isr_radiator(10.58)
print(f"beta(10.58 GeV) = {b:.4f};  P(1% < omega/E < 10%) ~ beta ln 10 = {b * np.log(10):.3f}")
"""),
("md", """
## Try this

- Compute `1/α` at `Q = 10 GeV` from the three lepton loops at one loop, with
  `leading_log=False`.
- Compare `qft.vacuum_polarization(Q, m_e)` with the Uehling term at
  `Q = 10⁻⁵ GeV` and find the size of the next correction.
- Add the top quark (charge 2/3, three colours, its mass from the Particle Data
  Group) to the running with `leading_log=False`, and look at what it does
  below and above its threshold.
- Replace the measured `a_e` by the value with α from atom-recoil measurements
  (look it up) and see how the residual changes.
"""),
]
