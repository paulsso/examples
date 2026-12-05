SLUG = "pulse-compression"
TITLE = "Pulse Compression with Linear FM"
ANCHOR = "chapter-6--pulse-compression-with-linear-fm"
INTRO = r"""
A linear-FM pulse is long enough for energy and wide enough for
resolution. This notebook draws a chirp, its instantaneous frequency and
its flat spectrum, then compresses the worked example's `BT = 1000` chirp
with and without a Hamming or Hann taper and measures each response. A weak
target beside a strong one shows what the taper is for, a Doppler-shifted
echo shows the range–Doppler coupling, and the last cell does stretch
processing with a slow ADC.
"""

CELLS = [
    ("md", r"""
## The chirp

`radar.lfm_chirp(B, T, fs)` samples `exp(iπkt²)`, `k = B/T`, centred on
`t = 0`. For a readable picture the chirp below has `B = 2 MHz` in 10 μs.
Its phase is quadratic, so the oscillation speeds up from one end to the
other, and `radar.instantaneous_frequency` recovers the straight line `kt`
from `−B/2` to `+B/2`. Each frequency in the band is visited once, so the
spectrum is nearly flat across `B`, with Fresnel ripples at this modest
`BT = 20`.
"""),
    ("code", r"""
fs = 20e6
t, s = radar.lfm_chirp(2e6, 10e-6, fs)
f_inst = radar.instantaneous_frequency(s, fs)
spec = np.fft.fftshift(np.fft.fft(s, 4096))
f = np.fft.fftshift(np.fft.fftfreq(4096, 1 / fs))

fig, axes = plt.subplots(1, 3, figsize=(13, 3.6))
axes[0].plot(t * 1e6, s.real, lw=1)
axes[0].set(xlabel="t (μs)", ylabel="Re s", title="linear FM, B = 2 MHz, T = 10 μs")
axes[1].plot(0.5 * (t[1:] + t[:-1]) * 1e6, f_inst / 1e6, lw=2)
axes[1].set(xlabel="t (μs)", ylabel="frequency (MHz)", title="instantaneous frequency kt")
axes[2].plot(f / 1e6, radar.db20(np.maximum(np.abs(spec) / np.abs(spec).max(), 1e-6)), lw=1)
axes[2].set(xlabel="frequency (MHz)", ylabel="|S(f)| (dB)", ylim=(-40, 3), xlim=(-3, 3), title="spectrum")
for ax in axes:
    ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()
print(f"slope of the instantaneous frequency: {np.polyfit(0.5 * (t[1:] + t[:-1]), f_inst, 1)[0]:.4g} Hz/s, "
      f"k = B/T = {2e6 / 10e-6:.4g} Hz/s")
"""),
    ("md", r"""
## Compression and weighting: no free lunch

The worked example's chirp, `B = 10 MHz`, `T = 100 μs`, `BT = 1000`, sampled
at 40 MHz, is compressed by `radar.pulse_compress` with no taper, a Hamming
taper and a Hann taper on the reference. `radar.compressed_pulse_metrics`
measures the 3-dB width and the peak sidelobe: 0.8857/B and −13.27 dB
untapered, 130.3 ns (×1.47) and −42.66 dB with Hamming. The price of the
taper is in `radar.window_snr_loss_db`: 1.34 dB for Hamming and 1.76 dB for
Hann, a loss of SNR on top of the wider mainlobe. On the right a target
35 dB weaker sits 1.5 μs from a strong one. Without a taper it is lost in
the strong target's sidelobes. With Hamming it stands clear.
"""),
    ("code", r"""
from scipy.signal import resample

B, T, fs = 10e6, 100e-6, 40e6
_, s = radar.lfm_chirp(B, T, fs)
n = len(s)
up = 8                                       # plot the band-limited output interpolated 8 times
fig, axes = plt.subplots(1, 2, figsize=(13, 4.2))
for i, w in enumerate([None, "hamming", "hann"]):
    y = radar.pulse_compress(s, s, w)
    yi = np.abs(resample(y, len(y) * up))
    tau = (np.arange(len(yi)) / up - (n - 1)) / fs
    axes[0].plot(tau * B, radar.db20(np.maximum(yi / yi.max(), 1e-6)), color=f"C{i}", lw=1.2,
                 label=w or "no taper")
    _, width, psl = radar.compressed_pulse_metrics(y, fs)
    loss = radar.window_snr_loss_db(radar.compression_taper(w or "rect", n))
    print(f"{(w or 'no taper'):9s}: 3-dB width {width * 1e9:6.1f} ns = {width * B:.4f}/B, "
          f"peak sidelobe {psl:7.2f} dB, SNR loss {loss:.2f} dB")
axes[0].set(xlabel="delay × B (resolution cells)", ylabel="|y| (dB re peak)", xlim=(-12, 12), ylim=(-80, 3),
            title="compressed pulse, BT = 1000")
axes[0].legend(loc="upper right")

delay = int(round(1.5e-6 * fs))
rx = np.zeros(3 * n, dtype=complex)
rx[n:2 * n] += s
rx[n + delay:2 * n + delay] += radar.from_db20(-35) * s
for i, w in enumerate([None, "hamming"]):
    y = radar.pulse_compress(rx, s, w)[n - 1 + n - 200: n - 1 + n + 400]   # -5 ... +10 us around the strong target
    y = np.abs(resample(y, len(y) * up))
    tau = (np.arange(len(y)) / up - 200) / fs
    axes[1].plot(tau * 1e6, radar.db20(np.maximum(y / y.max(), 1e-6)), color=f"C{i}", lw=1.2,
                 label=w or "no taper")
axes[1].axvline(1.5, color="C3", ls=":", lw=1)
axes[1].set(xlabel="delay (μs)", ylabel="|y| (dB re strong target)", xlim=(-3, 4), ylim=(-80, 3),
            title="strong target at 0, a −35 dB target at 1.5 μs")
axes[1].legend(loc="upper right")
for ax in axes:
    ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## Range–Doppler coupling

An echo shifted by `f_d` looks like the chirp advanced by `f_d/k`, so the
compressed peak moves by `−f_d/k` and drops to `1 − |f_d|/B`. For the
worked example's 50 kHz (a fast jet at X-band) that is −0.5000 μs, 75 m in
range, and only −0.044 dB of peak. The chirp still compresses (it is
Doppler tolerant) but puts the target at the wrong range. Below, the
compressed output for several Doppler shifts; the dots mark `−f_d/k`.
"""),
    ("code", r"""
tt, s = radar.lfm_chirp(B, T, fs)
k = B / T
fig, ax = plt.subplots(figsize=(9, 4))
for i, fd in enumerate([0.0, 50e3, 200e3, 500e3]):
    echo = s * np.exp(2j * np.pi * fd * tt)
    y = np.abs(radar.pulse_compress(echo, s))
    tau = (np.arange(len(y)) - (n - 1)) / fs
    ax.plot(tau * 1e6, y / n, color=f"C{i}", lw=1.2, label=f"f_d = {fd / 1e3:g} kHz")
    ax.plot(-fd / k * 1e6, 1 - fd / B, "o", color=f"C{i}")
    peak_t, _, _ = radar.compressed_pulse_metrics(radar.pulse_compress(echo, s), fs)
    print(f"f_d = {fd / 1e3:5.0f} kHz: peak at {(peak_t - (n - 1) / fs) * 1e6:+.4f} us "
          f"(-f_d/k = {-fd / k * 1e6 + 0.0:+.4f} us, {float(radar.range_from_delay(-fd / k)) + 0.0:+.2f} m), "
          f"height {float(radar.db20(y.max() / n)):+.3f} dB (1 - f_d/B: {float(radar.db20(1 - fd / B)):+.3f} dB)")
ax.set(xlabel="delay (μs)", ylabel="|y| / N", xlim=(-6, 1), title="Doppler moves the compressed peak")
ax.legend()
ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## Try this: stretch processing

Mix the echoes with the reference chirp before the ADC, and each delay
becomes a tone at `−kτ`. `radar.stretch_beat_signal` does the mixing and
`radar.stretch_range_profile` turns the FFT into range. In the worked
example, two echoes at 200 and 600 ns and only 25 ADC samples at 250 kHz
give peaks at 29.979 and 89.938 m, with bins `c/(2B)` = 14.99 m apart.
Move the echoes, add a third one, or zero-pad with `n_fft` to see the
peaks between the bins.
"""),
    ("code", r"""
delays = [200e-9, 600e-9]
amps = [1.0, 0.7]
adc = 250e3
_, beat = radar.stretch_beat_signal(delays, amps, B, T, adc)
for n_fft, style in ((len(beat), "o-"), (512, "-")):
    rg, mag = radar.stretch_range_profile(beat, adc, k, n_fft)
    plt.plot(rg, mag / mag.max(), style, ms=4, lw=1, label=f"{len(beat)} samples, FFT of {n_fft}")
for d in delays:
    plt.axvline(float(radar.range_from_delay(d)), color="0.5", ls=":")
plt.xlim(0, 150)
plt.xlabel("range (m)")
plt.ylabel("|FFT| (normalized)")
plt.title(f"stretch processing: ADC at {adc / 1e3:g} kHz")
plt.legend()
plt.show()
"""),
]
