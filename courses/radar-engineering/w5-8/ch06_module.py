# --- Chapter 6: pulse compression with linear FM -----------------------------


def lfm_chirp(bandwidth, duration, sample_rate):
    """Unit-amplitude linear-FM pulse s(t) = exp(iπ k t²), k = B/T in Hz/s,
    sampled at `sample_rate` Hz on round(T·fs) instants centred on t = 0, so
    the instantaneous frequency k·t sweeps −B/2 … +B/2 (bandwidth B in Hz,
    duration T in s). Returns (t, s)."""
    n = int(round(duration * sample_rate))
    t = (np.arange(n) - (n - 1) / 2.0) / sample_rate
    k = bandwidth / duration
    return t, np.exp(1j * np.pi * k * t ** 2)


def instantaneous_frequency(signal, sample_rate):
    """Instantaneous frequency in Hz of a complex baseband signal, from the
    phase advance between neighbouring samples: f[n] = fs·arg(s[n+1] s*[n])/2π,
    valid at the midpoints between samples (|f| < fs/2)."""
    s = np.asarray(signal, dtype=complex)
    return sample_rate * np.angle(s[1:] * np.conj(s[:-1])) / (2.0 * np.pi)


def compression_taper(name, n):
    """Amplitude taper of length n: "rect", "hamming" (0.54 + 0.46 cos) or
    "hann", in the symmetric form that is zero-phase about the pulse centre."""
    x = (np.arange(n) - (n - 1) / 2.0) / n
    if name in (None, "rect"):
        return np.ones(n)
    if name == "hamming":
        return 0.54 + 0.46 * np.cos(2.0 * np.pi * x)
    if name == "hann":
        return 0.5 + 0.5 * np.cos(2.0 * np.pi * x)
    raise ValueError(f"unknown taper {name!r}")


def pulse_compress(received, reference, window=None):
    """Pulse compression: the matched filter for `reference`, optionally
    weighted by an amplitude taper (a name for `compression_taper`, or an array) applied
    to the reference. For a linear-FM pulse, time maps onto frequency (f = kt),
    so a time taper on the reference is a spectral weighting. Output by
    `fft_correlate`, zero lag at index len(reference) − 1."""
    ref = np.asarray(reference, dtype=complex)
    if window is not None:
        ref = ref * (compression_taper(window, len(ref)) if isinstance(window, str) else np.asarray(window))
    return fft_correlate(received, ref)


def window_snr_loss_db(window):
    """SNR loss in dB (positive) of an amplitude taper w on a matched filter:
    10 log₁₀(N Σw² / (Σw)²), the taper's equivalent noise bandwidth in bins."""
    w = np.asarray(window, dtype=float)
    return float(db10(len(w) * np.sum(w ** 2) / np.sum(w) ** 2))


def compressed_pulse_metrics(output, sample_rate, upsample=16):
    """Peak position, 3-dB width and peak sidelobe of a compressed pulse.

    The output is first interpolated `upsample` times by FFT zero padding
    (exact for a band-limited output sampled above its Nyquist rate, as a
    compressed pulse is when fs > B). The mainlobe runs from the peak to the
    first local minimum of |y| on each side. Returns (peak_time, width_3db,
    peak_sidelobe_db): the peak time (s, from index 0 of `output`, refined
    by a parabola through the three largest samples), the 3-dB width (s,
    linear interpolation) and the highest sidelobe in dB (20 log₁₀, re the
    peak)."""
    y0 = np.asarray(output, dtype=complex)
    n = len(y0)
    spec = np.fft.fft(y0)
    m = n * upsample
    padded = np.zeros(m, dtype=complex)
    h = (n + 1) // 2
    padded[:h] = spec[:h]
    padded[m - (n - h):] = spec[h:]
    y = np.abs(np.fft.ifft(padded) * upsample)
    fs = sample_rate * upsample
    i = int(np.argmax(y))
    a, b, c = y[i - 1], y[i], y[i + 1]
    peak = b - 0.125 * (a - c) ** 2 / (a - 2 * b + c)
    peak_time = (i + 0.5 * (a - c) / (a - 2 * b + c)) / fs
    lo = i
    while lo > 0 and y[lo - 1] < y[lo]:
        lo -= 1
    hi = i
    while hi < len(y) - 1 and y[hi + 1] < y[hi]:
        hi += 1
    side = np.concatenate([y[:lo + 1], y[hi:]])
    half = peak / np.sqrt(2.0)
    j = i
    while y[j] >= half:
        j -= 1
    left = j + (half - y[j]) / (y[j + 1] - y[j])
    j = i
    while y[j] >= half:
        j += 1
    right = j - (half - y[j]) / (y[j - 1] - y[j])
    return float(peak_time), float((right - left) / fs), float(db20(side.max() / peak))


def stretch_beat_signal(delays, amplitudes, bandwidth, duration, sample_rate):
    """Stretch (dechirp-on-receive) processing: the mixer output of echoes of
    an LFM pulse (B Hz, T s) at the given delays (s) and complex amplitudes,
    multiplied by the conjugate of the reference chirp and sampled at the
    low ADC rate `sample_rate`. Each echo becomes a tone at −k·delay
    (k = B/T). The mixing is done on the analogue signals, so the ADC needs
    only the beat bandwidth, not B. Returns (t, beat)."""
    n = int(round(duration * sample_rate))
    t = (np.arange(n) - (n - 1) / 2.0) / sample_rate
    k = bandwidth / duration
    beat = np.zeros(n, dtype=complex)
    for tau, amp in zip(np.atleast_1d(delays), np.atleast_1d(amplitudes)):
        inside = np.abs(t - tau) <= duration / 2.0
        beat += inside * amp * np.exp(1j * np.pi * k * ((t - tau) ** 2 - t ** 2))
    return t, beat


def stretch_range_profile(beat, sample_rate, chirp_rate, n_fft=None):
    """Range profile from a dechirped signal: FFT, then beat frequency f ↦
    range R = −c f/(2k) (k = chirp rate in Hz/s). Returns (ranges in m,
    |FFT|), ranges ascending."""
    n_fft = len(beat) if n_fft is None else n_fft
    spec = np.fft.fftshift(np.fft.fft(beat, n_fft))
    f = np.fft.fftshift(np.fft.fftfreq(n_fft, 1.0 / sample_rate))
    ranges = -C_LIGHT * f / (2.0 * chirp_rate)
    order = np.argsort(ranges)
    return ranges[order], np.abs(spec[order])
