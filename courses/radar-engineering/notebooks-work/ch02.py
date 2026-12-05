SLUG = "antennas-propagation"
TITLE = "Antennas and Propagation"
ANCHOR = "chapter-2--antennas-and-propagation"
INTRO = r"""
An antenna's far-field pattern is the Fourier transform of its
illumination, and the ground below a radar turns free space into lobes and
nulls. This notebook computes the patterns of line and circular apertures
by quadrature and puts the illuminations beside them, so you can see what a
taper buys and what it costs. It then follows a sea-skimming target through
the multipath lobes of a radar on a mast, as a curve against range and as a
coverage diagram in range and height. The last cell adds atmospheric
attenuation to Chapter 1's detection range.
"""

CELLS = [
    ("md", r"""
## Aperture patterns and tapers

`radar.line_aperture_pattern(u, taper)` evaluates `E(u) = ∫ w(ξ) e^{i2πuξ} dξ`
by the midpoint rule, with `u = (D/λ) sin θ` in units of `λ/D`, and
`radar.circular_aperture_pattern` does the Hankel transform of a circular
dish. Uniform illumination gives `sinc u` (half-power beamwidth 0.8859 λ/D,
first sidelobe −13.26 dB) and the Airy pattern (1.0290 λ/D, −17.57 dB).
Lowering the illumination at the edges pulls the sidelobes down, to
−23.00 dB for the cosine taper and −42.67 dB for Hamming, but widens the
beam and lowers the taper efficiency `|∫w|²/∫w²`. `radar.beam_metrics`
root-finds the numbers in the table.
"""),
    ("code", r"""
u = np.linspace(-6, 6, 2401)
x = np.linspace(-0.5, 0.5, 401)
fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), gridspec_kw={"width_ratios": [1, 2.2]})
for i, name in enumerate(["uniform", "cosine", "hamming"]):
    axes[0].plot(x, radar.aperture_taper(name, x), color=f"C{i}", label=name)
    e = radar.line_aperture_pattern(u, name)
    axes[1].plot(u, radar.db20(np.maximum(np.abs(e), 1e-5)), color=f"C{i}", label=f"line, {name}")
e_circ = radar.circular_aperture_pattern(u, "uniform")
axes[1].plot(u, radar.db20(np.maximum(np.abs(e_circ), 1e-5)), color="0.3", ls="--", lw=1, label="circular, uniform")
axes[0].set(xlabel="position x/D", ylabel="illumination w", title="illumination", ylim=(0, 1.1))
axes[1].set(xlabel="u = (D/λ) sin θ", ylabel="|E| (dB)", ylim=(-95, 3), title="far-field pattern")
axes[0].legend()
axes[1].legend(loc="lower center", ncol=4, fontsize=8.5)
for ax in axes:
    ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()

print("aperture   taper        HPBW (lam/D)  1st null   peak sidelobe  taper eff.")
for kind, name in [("line", "uniform"), ("line", "cosine"), ("line", "hamming"),
                   ("circular", "uniform"), ("circular", "parabolic")]:
    f = (lambda v, n=name: radar.line_aperture_pattern(v, n)) if kind == "line" else \
        (lambda v, n=name: radar.circular_aperture_pattern(v, n))
    hpbw, null, psl = radar.beam_metrics(f)
    eff = f"{radar.taper_efficiency(name):.4f}" if kind == "line" else "   -"
    print(f"{kind:10s} {name:10s}   {hpbw:8.4f}     {null:7.4f}    {psl:8.2f} dB     {eff}")
"""),
    ("md", r"""
## Multipath lobing over a flat sea

A 10 GHz radar on a 20 m mast watches a target flying 5 m above a smooth
sea. The direct ray and the ray reflected with coefficient −1 interfere,
and the echo power is multiplied by `F⁴`. `radar.flat_earth_propagation_factor`
uses `F = 2|sin(2π h_r h_t/(λR))|`; `radar.two_ray_propagation_factor` uses
the exact path difference, and the two curves lie on top of each other.
The target vanishes in nulls at 6.671 and 3.336 km and is +12.04 dB above
free space at the lobe peaks, 13.343 and 4.448 km. Beyond the last lobe
the echo, `F⁴/R⁴`, falls towards `R⁻⁸`. The right panel shows the echo
power relative to its free-space value at 10 km, with the free-space `R⁻⁴`
line for comparison; the radar horizon is 27.65 km away.
"""),
    ("code", r"""
f0, hr, ht = 10e9, 20.0, 5.0
r = np.linspace(1e3, 40e3, 8000)
f_flat = radar.flat_earth_propagation_factor(r, hr, ht, f0)
f_exact = radar.two_ray_propagation_factor(r, hr, ht, f0)
horizon = float(radar.radar_horizon(hr) + radar.radar_horizon(ht))

fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
axes[0].plot(r / 1e3, radar.db10(np.maximum(f_flat ** 4, 1e-6)), lw=2, label="flat earth, 2|sin(...)|")
axes[0].plot(r / 1e3, radar.db10(np.maximum(f_exact ** 4, 1e-6)), lw=1, ls="--", color="C1", label="exact geometry")
axes[0].axhline(0, color="0.4", lw=0.8)
axes[0].set(xlabel="range (km)", ylabel="F⁴ (dB re free space)", ylim=(-40, 15), xlim=(1, 40),
            title="pattern-propagation factor, two way")
axes[0].legend(loc="lower left")
rr = np.logspace(np.log10(3e3), np.log10(40e3), 2000)
p_free = radar.db10((10e3 / rr) ** 4)
p_multi = p_free + radar.db10(np.maximum(radar.flat_earth_propagation_factor(rr, hr, ht, f0) ** 4, 1e-9))
axes[1].semilogx(rr / 1e3, p_free, color="0.4", ls="--", label="free space, R⁻⁴")
axes[1].semilogx(rr / 1e3, p_multi, color="C0", label="over the sea, F⁴/R⁴")
axes[1].semilogx(rr / 1e3, p_multi[-1] + 80 * np.log10(rr[-1] / rr), color="C2", ls=":", lw=1.5,
                 label="R⁻⁸ guide")
axes[1].axvline(horizon / 1e3, color="C3", ls=":", label=f"line of sight {horizon / 1e3:.2f} km")
axes[1].set(xlabel="range (km)", ylabel="echo power (dB re free space at 10 km)", ylim=(-80, 25),
            title="lobes, nulls and the R⁻⁸ tail")
axes[1].set_xticks([3, 5, 10, 20, 40], ["3", "5", "10", "20", "40"])
axes[1].xaxis.set_minor_formatter(plt.NullFormatter())
axes[1].legend(loc="lower left")
for ax in axes:
    ax.grid(alpha=0.3, which="both")
plt.tight_layout()
plt.show()

lam = float(radar.wavelength(f0))
print(f"last lobe peak 4 h_r h_t/lam = {4 * hr * ht / lam / 1e3:.3f} km; nulls at 2 h_r h_t/(n lam) = "
      + ", ".join(f"{2 * hr * ht / (n * lam) / 1e3:.3f}" for n in (1, 2, 3)) + " km")
print(f"max |F_exact - F_flat| over 3-30 km: "
      f"{np.max(np.abs(f_exact - f_flat)[(r > 3e3) & (r < 30e3)]):.1e}")
"""),
    ("md", r"""
## A coverage diagram

The same factor as a map over range and target height shows why a
ground-based radar sees low targets in fingers. Each lobe is a band of
constant `h_t/R`, an elevation angle. The lowest lobe points at
`λ/(4h_r)`, 0.0215°, above the horizon, and below it the coverage fades
towards the sea. The dashed line is the target height of the previous plot.
"""),
    ("code", r"""
r_km = np.linspace(1, 30, 600)
h = np.linspace(0.1, 60, 500)
F4 = radar.flat_earth_propagation_factor(r_km[None, :] * 1e3, hr, h[:, None], f0) ** 4
fig, ax = plt.subplots(figsize=(10, 4.5))
im = ax.pcolormesh(r_km, h, radar.db10(np.maximum(F4, 1e-3)), cmap="magma", vmin=-20, vmax=12.04,
                   shading="auto", rasterized=True)
ax.axhline(ht, color="w", ls="--", lw=1)
ax.set(xlabel="range (km)", ylabel="target height (m)", title="F⁴ (dB) for a 10 GHz radar at 20 m")
fig.colorbar(im, ax=ax, label="dB re free space")
plt.tight_layout()
plt.show()
print(f"lowest lobe elevation lam/(4 h_r) = {lam / (4 * hr) * 1e3:.4f} mrad = {np.degrees(lam / (4 * hr)):.4f} deg")
"""),
    ("md", r"""
## Try this

`radar.max_detection_range_attenuated` adds a two-way atmospheric loss
`2αR` to the radar equation and root-finds the range. At `α = 0.01 dB/km`
Chapter 1's 165.89 km shrinks to 141.03 km. Try heavier attenuation (rain
at X-band is a few tenths of a dB per km), a lower mast in the lobing cells
above, or your own taper: `radar.line_aperture_pattern` also accepts an
array of weights, for example `np.hanning(2000)` or a Taylor taper.
"""),
    ("code", r"""
p = dict(peak_power=1e6, gain_db=40.0, frequency=3e9, rcs=1.0, bandwidth=1e6,
         noise_figure_db=3.0, losses_db=6.0)
for alpha in (0.0, 0.005, 0.01, 0.02, 0.05):
    r_att = radar.max_detection_range_attenuated(13.2, alpha, **p)
    print(f"alpha = {alpha:5.3f} dB/km: R_max = {r_att / 1e3:7.2f} km, "
          f"two-way loss {float(radar.two_way_atmospheric_loss_db(r_att, alpha)):.2f} dB")

w = np.hanning(2000)
hpbw, null, psl = radar.beam_metrics(lambda v: radar.line_aperture_pattern(v, w))
print(f"your taper: HPBW {hpbw:.4f} lam/D, first null {null:.4f}, peak sidelobe {psl:.2f} dB, "
      f"efficiency {radar.taper_efficiency(w):.4f}")
"""),
]
