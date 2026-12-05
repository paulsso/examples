SLUG = "ambiguity-function"
TITLE = "The Ambiguity Function"
ANCHOR = "chapter-7--the-ambiguity-function"
INTRO = r"""
The ambiguity function is the matched filter's response to a target
displaced in delay and Doppler. This notebook computes the surfaces of four
waveforms, a simple pulse, a linear-FM pulse, the 13-chip Barker code and a
pulse train, and checks that each holds the same volume `E²`. It cuts the
surfaces along delay and Doppler, shows how half a cycle of Doppler wrecks
the Barker code's sidelobes, and zooms into the pulse train's bed of
nails. The last cell lets you design your own code.
"""

CELLS = [
    ("md", r"""
## Four surfaces, one volume

`radar.ambiguity_function(s, fs)` forms `s[n] s*[n − m]` for every lag and
Fourier transforms each row, scaled so that `|χ(0, 0)| = E`. The simple
pulse is a ridge-free mound: a triangle in delay and a sinc in Doppler. The
chirp (`B = 10 MHz`, `T = 3.2 μs`, `BT = 32`) shears it into a diagonal
ridge along `f = −kτ`. The Barker 13 code spreads the volume into a low
pedestal around a sharp central spike. The pulse train of 8 pulses stacks
it into spikes at multiples of the PRI and the PRF. `radar.ambiguity_volume`
gives `∫∫|χ|² dτ df / E² = 1` for every one: ambiguity can be moved, never
removed.
"""),
    ("code", r"""
waves = {}
t_p = 1e-6
# (signal, sample rate, number of Doppler bins)
waves["simple pulse, T = 1 μs"] = (radar.rect_pulse(t_p, 64e6), 64e6, 1024)
_, chirp = radar.lfm_chirp(10e6, 3.2e-6, 40e6)
waves["linear FM, BT = 32"] = (chirp, 40e6, 1024)
waves["Barker 13, 1 μs chips"] = (radar.phase_coded_pulse(radar.barker_code(13), 8), 8e6, 2048)
waves["pulse train, 8 × 1 μs, PRI 5 μs"] = (radar.pulse_train(radar.rect_pulse(1e-6, 8e6), 8, 40), 8e6, 4000)

surfaces = {}
fig, axes = plt.subplots(2, 2, figsize=(12, 8.5), layout="constrained")
for ax, (name, (s, fs, nd)) in zip(axes.flat, waves.items()):
    d, f, chi = radar.ambiguity_function(s, fs, nd)
    e = radar.energy(s, 1 / fs)
    surfaces[name] = (d, f, chi, e)
    a = np.abs(chi) / e
    im = ax.pcolormesh(d * 1e6, f / 1e6, radar.db20(np.maximum(a, 1e-3)).T, cmap="viridis", vmin=-40, vmax=0,
                  shading="auto", rasterized=True)
    ax.set_title(name, fontsize=10)
    ax.set(xlabel="delay τ (μs)", ylabel="Doppler f (MHz)")
    print(f"{name:34s} |chi(0,0)| / E = {np.abs(chi).max() / e:.6f}, "
          f"volume / E^2 = {radar.ambiguity_volume(d, f, chi) / e**2:.12f}")
axes[0, 0].set(xlim=(-1.2, 1.2), ylim=(-5, 5))
axes[0, 1].set(xlim=(-3.3, 3.3), ylim=(-20, 20))
axes[1, 0].set(xlim=(-13.5, 13.5), ylim=(-1, 1))
axes[1, 1].set(xlim=(-40, 40), ylim=(-1, 1))
fig.colorbar(im, ax=axes, shrink=0.6, label="|χ(τ, f)| / E (dB)")
plt.show()
"""),
    ("md", r"""
## Cuts: Barker 13 at zero and half-cycle Doppler

The zero-Doppler cut of the Barker code is its autocorrelation: sidelobes
of exactly 1/13, −22.28 dB, against the peak. Property 3 of the chapter
says the zero-delay cut depends only on the envelope, so the code has the
same `sinc(fT)` Doppler cut as an unmodulated 13 μs pulse. At
`f_d = 1/(2T)`, 38.46 kHz, the peak falls by 3.92 dB (to `2/π`), and
`radar.ambiguity_delay_cut` shows the sidelobes jumping to −6.92 dB re `E`,
only 2.99 dB below the shrunken peak. The phase code is Doppler
intolerant.
"""),
    ("code", r"""
s_b, fs_b, _ = waves["Barker 13, 1 μs chips"]
e_b = radar.energy(s_b, 1 / fs_b)
T_code = 13e-6
fig, axes = plt.subplots(1, 2, figsize=(12, 4))
for i, fd in enumerate([0.0, 1 / (2 * T_code)]):
    d, y = radar.ambiguity_delay_cut(s_b, fs_b, fd)
    a = np.abs(y) / e_b
    axes[0].plot(d * 1e6, radar.db20(np.maximum(a, 1e-4)), color=f"C{i}", lw=1.5,
                 label=f"f_d = {fd / 1e3:.2f} kHz")
    main = np.abs(d) < 1e-6
    print(f"f_d = {fd / 1e3:6.2f} kHz: peak {float(radar.db20(a[main].max())):6.2f} dB re E, "
          f"highest sidelobe {float(radar.db20(a[~main].max())):6.2f} dB re E")
axes[0].axhline(float(radar.db20(1 / 13)), color="0.5", ls=":", lw=1)
axes[0].set(xlabel="delay (μs)", ylabel="|χ(τ, f_d)| / E (dB)", ylim=(-40, 2), title="Barker 13: delay cuts")
axes[0].legend(loc="upper right")

d, f, chi, e = surfaces["Barker 13, 1 μs chips"]
zero = len(d) // 2
fine = np.linspace(-0.3e6, 0.3e6, 1201)
axes[1].plot(f / 1e3, np.abs(chi[zero]) / e, "o", ms=3, label="Barker 13, zero-delay cut")
axes[1].plot(fine / 1e3, np.abs(np.sinc(fine * T_code)), lw=1, label="|sinc(f T)|, T = 13 μs")
axes[1].axvline(1 / (2 * T_code) / 1e3, color="C3", ls=":", lw=1)
axes[1].set(xlabel="Doppler (kHz)", ylabel="|χ(0, f)| / E", xlim=(-300, 300), title="the Doppler cut sees only |s|²")
axes[1].legend(loc="upper right")
for ax in axes:
    ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## The pulse train's bed of nails

Eight 1 μs pulses every 5 μs. Along delay, spikes at every PRI with heights
`(N − |m|)/N`: 0.875, 0.75, 0.625, …, the range ambiguities of Chapter 1.
Along Doppler, spikes at every multiple of the 200 kHz PRF, weighted by the
single pulse's spectrum (0.9365 and 0.7599 for the sampled pulse, against
`sinc(n/5)` = 0.9355 and 0.7568), each only `1/(N·PRI)` = 25 kHz to its
first null: the Doppler ambiguities of Chapter 8.
"""),
    ("code", r"""
d, f, chi, e = surfaces["pulse train, 8 × 1 μs, PRI 5 μs"]
zero_d, zero_f = len(d) // 2, len(f) // 2
fig, axes = plt.subplots(1, 2, figsize=(12, 4))
axes[0].plot(d * 1e6, np.abs(chi[:, zero_f]) / e, lw=1.2)
pri_lags = np.arange(-7, 8)
axes[0].plot(pri_lags * 5, (8 - np.abs(pri_lags)) / 8, "o", color="C3", ms=4, label="(N − |m|)/N")
axes[0].set(xlabel="delay (μs)", ylabel="|χ(τ, 0)| / E", title="zero-Doppler cut: range ambiguities")
axes[0].legend()
axes[1].plot(f / 1e3, np.abs(chi[zero_d]) / e, lw=1.2)
nn = np.arange(-3, 4)
axes[1].plot(nn * 200, np.abs(np.sinc(nn / 5)), "o", color="C3", ms=4, label="sinc(n τ_p / T_r)")
axes[1].set(xlabel="Doppler (kHz)", ylabel="|χ(0, f)| / E", xlim=(-700, 700),
            title="zero-delay cut: Doppler ambiguities")
axes[1].legend()
for ax in axes:
    ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()

for m in range(4):
    print(f"|chi(m PRI, 0)|/E, m = {m}: {np.abs(chi[zero_d + 40 * m, zero_f]) / e:.4f}")
for n in range(3):
    print(f"|chi(0, n PRF)|/E, n = {n}: {np.abs(chi[zero_d, np.argmin(np.abs(f - n * 200e3))]) / e:.4f}")
"""),
    ("md", r"""
## Try this: your own code

Replace `code` with any sequence of unit phasors: the 11-chip Barker code
(Exercise 3, peak sidelobe −20.83 dB), a random binary or polyphase code,
or a chirp. Whatever you choose, the volume stays `E²`; only its
placement changes. Watch where the code puts it: a thumbtack with a
pedestal, a ridge, or spikes.
"""),
    ("code", r"""
code = radar.barker_code(11)
# code = np.exp(2j * np.pi * np.random.default_rng(1).random(31))   # a random polyphase code
spc, fs = 8, 8e6
s = radar.phase_coded_pulse(code, spc)
d, f, chi, e = (*radar.ambiguity_function(s, fs), radar.energy(s, 1 / fs))
cut = np.abs(chi[:, len(f) // 2]) / e
side = cut[np.abs(d) >= 1e-6]
print(f"{len(code)} chips: peak sidelobe {float(radar.db20(side.max())):.2f} dB, "
      f"volume / E^2 = {radar.ambiguity_volume(d, f, chi) / e**2:.9f}")
plt.figure(figsize=(7, 4))
plt.pcolormesh(d * 1e6, f / 1e3, radar.db20(np.maximum(np.abs(chi) / e, 1e-3)).T, cmap="viridis",
               vmin=-40, vmax=0, shading="auto", rasterized=True)
plt.ylim(-500, 500)
plt.colorbar(label="|χ| / E (dB)")
plt.xlabel("delay (μs)")
plt.ylabel("Doppler (kHz)")
plt.title("your code")
plt.show()
"""),
]
