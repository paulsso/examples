SLUG = "fmcw-sar"
TITLE = "FMCW Radar and Synthetic Aperture Radar"
ANCHOR = "chapter-12--fmcw-radar-and-synthetic-aperture-radar"
INTRO = r"""
Two radars that turn time into frequency. This notebook simulates the
dechirped signal of a 77 GHz automotive FMCW radar, resolves two targets a
few centimetres apart, and forms the range–Doppler map of a chirp
sequence. It then simulates an L-band strip-map SAR pass over three point
targets, shows their range migration in the raw data, and focuses them
with the range–Doppler algorithm, with and without range-cell-migration
correction. The last cell changes the antenna length and shows the
course's last surprise: a smaller antenna gives a sharper image.
"""

CELLS = [
    ("md", r"""
## FMCW: range becomes a beat frequency

The worked example's radar sweeps `B = 4 GHz` in 51.2 μs at 77 GHz and
takes 512 complex samples per chirp. `radar.fmcw_chirp_sequence` computes
the exact dechirped phase; each target leaves a tone at
`f_b = 2RB/(cT)` (`radar.fmcw_beat_frequency`), 2.6060 MHz for 5 m. An FFT
over the chirp turns frequency into range with bins of `c/(2B)`, 3.75 cm
(`radar.fmcw_range_resolution`). On the right, two targets 7.5 cm apart (two
bins) are resolved; 2.5 cm apart they merge into one peak. The receiver only
needs the beat bandwidth, here 10 MHz, for centimetre resolution.
"""),
    ("code", r"""
fc, bw, tc, ns, nch, tr = 77e9, 4e9, 51.2e-6, 512, 128, 60e-6
dr = float(radar.fmcw_range_resolution(bw))
t_fast = np.arange(ns) * tc / ns
one = radar.fmcw_chirp_sequence([5.0, 12.3], [0.0, 0.0], fc, bw, tc, ns, 1, tr, [1.0, 0.5])[0]
fig, axes = plt.subplots(1, 3, figsize=(15, 3.8))
axes[0].plot(t_fast[:40] * 1e6, one[:40].real, "o-", ms=3, lw=1)
axes[0].set(xlabel="fast time (μs)", ylabel="Re beat", title="dechirped signal, targets at 5 m and 12.3 m")
nfft = 4096
r_axis = np.arange(nfft) * dr * ns / nfft
spec = np.abs(np.fft.fft(one * np.hanning(ns), nfft))           # Hann window: low sidelobes
axes[1].plot(r_axis, radar.db20(np.maximum(spec / spec.max(), 1e-5)), lw=1)
axes[1].set(xlabel="range (m)", ylabel="|FFT| (dB)", ylim=(-110, 3), xlim=(0, 19.19), title="range profile (Hann window)")
for i, sep in enumerate([0.075, 0.025]):
    pair = radar.fmcw_chirp_sequence([5.0, 5.0 + sep], [0.0, 0.0], fc, bw, tc, ns, 1, tr)[0]
    sp = np.abs(np.fft.fft(pair, nfft))
    axes[2].plot(r_axis, sp / sp.max(), color=f"C{i}", lw=1.5, label=f"targets {sep * 100:g} cm apart")
    for r0 in (5.0, 5.0 + sep):
        axes[2].axvline(r0, color=f"C{i}", ls=":", lw=1)
axes[2].set(xlabel="range (m)", ylabel="|FFT| (normalized)", xlim=(4.7, 5.4), title="resolution c/(2B) = 3.75 cm")
axes[2].legend(fontsize=9)
for ax in axes:
    ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()
print(f"c/(2B) = {dr * 100:.3f} cm; beat at 5 m {float(radar.fmcw_beat_frequency(5.0, bw, tc)) / 1e6:.4f} MHz; "
      f"max range with {ns / tc / 1e6:.0f} MHz complex sampling {ns * dr:.2f} m")
"""),
    ("md", r"""
## A range–Doppler map from a chirp sequence

128 chirps every 60 μs. A target with range rate `v` advances the beat's
phase by `4πvT_r/λ` per chirp, so a second FFT across chirps
(`radar.fmcw_range_doppler_map`) measures it, with a span of ±16.223 m/s
(`radar.fmcw_max_velocity`) and bins of 0.2535 m/s
(`radar.fmcw_velocity_resolution`). The two targets of the worked example,
5 m at +2 m/s and 12.3 m at −4.5 m/s, land within a bin of their mid-frame
positions: 5.022 m, +2.028 m/s and 12.291 m, −4.563 m/s.
"""),
    ("code", r"""
truth = ((5.0, 2.0, 1.0), (12.3, -4.5, 0.5))
beat = radar.fmcw_chirp_sequence([t[0] for t in truth], [t[1] for t in truth], fc, bw, tc, ns, nch, tr,
                                 [t[2] for t in truth])
rdm = np.abs(radar.fmcw_range_doppler_map(beat)) ** 2
vmax = float(radar.fmcw_max_velocity(fc, tr))
dv = float(radar.fmcw_velocity_resolution(fc, tr, nch))
rng_axis = np.arange(ns) * dr
vel_axis = (np.arange(nch) - nch // 2) * dv
fig, ax = plt.subplots(figsize=(10, 4.5))
im = ax.pcolormesh(rng_axis, vel_axis, radar.db10(rdm / rdm.max()), vmin=-60, vmax=0, cmap="viridis",
                   shading="auto", rasterized=True)
for r0, v0, _ in truth:
    ax.plot(r0 + v0 * nch * tr / 2, v0, "o", mfc="none", mec="w", ms=14)
ax.set(xlabel="range (m)", ylabel="range rate (m/s, + receding)", title="77 GHz chirp sequence: range–Doppler map")
fig.colorbar(im, label="dB re peak")
plt.tight_layout()
plt.show()

work = rdm.copy()
for _ in truth:
    iv, ir = np.unravel_index(np.argmax(work), work.shape)
    print(f"peak at {ir * dr:7.3f} m, {(iv - nch // 2) * dv:+7.3f} m/s")
    work[max(iv - 4, 0): iv + 5, max(ir - 4, 0): ir + 5] = 0
print(f"unambiguous range rate +/- {vmax:.3f} m/s, resolution {dv:.4f} m/s")
"""),
    ("md", r"""
## SAR: migration and focusing

An L-band SAR (λ = 0.2398 m, 100 m/s, PRF 200 Hz, 100 MHz chirps of 2 μs)
with a 2 m antenna passes three point targets near 3 km
(`radar.sar_raw_data`). Left: after range compression each echo is a curve,
not a line. Over the synthetic aperture of 359.8 m
(`radar.sar_aperture_length`) the range changes by 5.388 m
(`radar.sar_range_migration`), 4.3 range bins. Middle:
`radar.sar_range_doppler_image` compresses in range, transforms to
Doppler, straightens the curves (RCMC) and applies the azimuth matched
filter; every target comes out at its own pixel with an azimuth width of
0.886 m, `0.886 D/2`, the same at every range. Right: without RCMC the
energy stays smeared over several range cells and the peak drops by
8.24 dB.
"""),
    ("code", r"""
fc_s, v, prf, br, tau, fs_s = 1.25e9, 100.0, 200.0, 100e6, 2e-6, 120e6
m_az, n_rg, r_near = 1024, 512, 2900.0
drg = radar.C_LIGHT / (2 * fs_s)
tg = np.array([[0.0, r_near + 80 * drg, 1.0], [25.0, r_near + 64 * drg, 1.0], [-20.0, r_near + 104 * drg, 1.0]])
lam_s = float(radar.wavelength(fc_s))
raw = radar.sar_raw_data(tg, fc_s, v, prf, m_az, 2.0, br, tau, fs_s, r_near, n_rg)
rep = radar.sar_lfm_replica(br, tau, fs_s)
rc = np.fft.ifft(np.fft.fft(raw, axis=1) * np.conj(np.fft.fft(rep, n_rg)), axis=1)   # range compression
img = radar.sar_range_doppler_image(raw, fc_s, v, prf, br, tau, fs_s, r_near, True, 3000.0)
img_nc = radar.sar_range_doppler_image(raw, fc_s, v, prf, br, tau, fs_s, r_near, False, 3000.0)

x_az = (np.arange(m_az) - m_az / 2) * v / prf
r_rg = r_near + np.arange(n_rg) * drg
peak = np.abs(img).max()
fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), layout="constrained")
panels = [(rc, "range-compressed raw data", (-250, 250), (2960, 3050)),
          (img, "focused, with RCMC", (-30, 35), (2970, 3040)),
          (img_nc, "focused, without RCMC (zoom on one target)", (-4, 4), (2992, 3010))]
for ax, (data, title, xl, yl) in zip(axes, panels):
    a = np.abs(data)
    ref = peak if data is not rc else a.max()
    im = ax.pcolormesh(x_az, r_rg, radar.db20(np.maximum(a / ref, 1e-4)).T, vmin=-40, vmax=0, cmap="magma",
                       shading="auto", rasterized=True)
    ax.set(xlim=xl, ylim=yl, xlabel="along-track x (m)", ylabel="slant range (m)", title=title)
fig.colorbar(im, ax=axes, shrink=0.8, label="dB")
plt.show()

print(f"L = lambda R/D = {radar.sar_aperture_length(lam_s, 3000.0, 2.0):.1f} m, B_d = 2v/D = "
      f"{radar.sar_doppler_bandwidth(v, 2.0):.1f} Hz, migration {float(radar.sar_range_migration(lam_s, 3000.0, 2.0)):.3f} m "
      f"= {float(radar.sar_range_migration(lam_s, 3000.0, 2.0)) / drg:.1f} range bins")
for x0, r0, _ in tg:
    ia, ir = int(round(x0 * prf / v + m_az / 2)), int(round((r0 - r_near) / drg))
    print(f"target ({x0:+5.1f} m, {r0:7.2f} m): azimuth IRW {radar.impulse_response_width(img[:, ir]) * v / prf:.3f} m, "
          f"range IRW {radar.impulse_response_width(img[ia, :]) * drg:.3f} m")
print(f"without RCMC: peak {20 * np.log10(np.abs(img_nc).max() / peak):.2f} dB")
"""),
    ("md", r"""
## Try this: a smaller antenna, a sharper image

Strip-map SAR resolves `δ_az = D/2` along track
(`radar.sar_azimuth_resolution`), whatever the range and the wavelength. A
shorter antenna has a wider beam, keeps each target in view for longer and
synthesizes a longer aperture. Doubling the antenna to 4 m doubles the
azimuth width to 1.773 m. Try other lengths (keep `PRF ≥ 2v/D`, so
`D ≥ 1 m` here, or the azimuth signal aliases), or move the targets to
other ranges.
"""),
    ("code", r"""
from scipy.signal import resample

fig, ax = plt.subplots(figsize=(8, 4))
ir, up = 80, 16
for i, dd in enumerate([2.0, 4.0]):
    raw_d = radar.sar_raw_data(tg, fc_s, v, prf, m_az, dd, br, tau, fs_s, r_near, n_rg)
    img_d = radar.sar_range_doppler_image(raw_d, fc_s, v, prf, br, tau, fs_s, r_near, True, 3000.0)
    cut = np.abs(resample(img_d[:, ir], m_az * up))                # band-limited interpolation for the plot
    width = radar.impulse_response_width(img_d[:, ir]) * v / prf
    x_fine = (np.arange(m_az * up) / up - m_az / 2) * v / prf
    ax.plot(x_fine, radar.db20(np.maximum(cut / cut.max(), 1e-4)), "-", lw=1.5, color=f"C{i}",
            label=f"D = {dd:g} m: IRW {width:.3f} m (0.886 D/2 = {0.886 * dd / 2:.3f} m)")
ax.set(xlim=(-8, 8), ylim=(-40, 3), xlabel="along-track x (m)", ylabel="dB", title="azimuth cut through the target")
ax.legend(loc="lower center", fontsize=9)
ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()
"""),
]
