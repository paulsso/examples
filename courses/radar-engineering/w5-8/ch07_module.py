# --- Chapter 7: the ambiguity function ---------------------------------------

BARKER_CODES = {
    2: (1, -1),
    3: (1, 1, -1),
    4: (1, 1, -1, 1),
    5: (1, 1, 1, -1, 1),
    7: (1, 1, 1, -1, -1, 1, -1),
    11: (1, 1, 1, -1, -1, -1, 1, -1, -1, 1, -1),
    13: (1, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1),
}


def barker_code(length):
    """The binary Barker code of the given length (2, 3, 4, 5, 7, 11 or 13) as
    an array of ±1. Its aperiodic autocorrelation sidelobes are at most 1 in
    magnitude against a peak equal to the length."""
    return np.array(BARKER_CODES[length], dtype=float)


def phase_coded_pulse(code, samples_per_chip):
    """Complex baseband pulse of rectangular chips: each element of `code`
    (±1, or a complex unit phasor) held for `samples_per_chip` samples."""
    return np.repeat(np.asarray(code, dtype=complex), samples_per_chip)


def pulse_train(pulse, n_pulses, pri_samples):
    """`n_pulses` copies of `pulse` at a pulse repetition interval of
    `pri_samples` samples (PRI = pri_samples/fs s), zeros in between."""
    pulse = np.asarray(pulse, dtype=complex)
    out = np.zeros(n_pulses * pri_samples, dtype=complex)
    for m in range(n_pulses):
        out[m * pri_samples:m * pri_samples + len(pulse)] = pulse
    return out


def ambiguity_function(signal, sample_rate, n_doppler=None):
    """Ambiguity function χ(τ, f) = ∫ s(t) s*(t − τ) e^{i2πft} dt of a sampled
    signal, on the grid of every lag τ = m/fs (|m| < N) and n_doppler Doppler
    frequencies f = k·fs/n_doppler (fftshifted, −fs/2 ≤ f < fs/2).

    For each lag the product s[n] s*[n − m] is Fourier transformed over n; the
    sum is scaled by dt = 1/fs, so |χ(0, 0)| = E = Σ|s|² dt (J at 1 Ω). Use
    n_doppler ≥ N (default: the next power of two ≥ 2N) for the full Doppler
    period. Returns (delays in s, dopplers in Hz, χ[delay, doppler])."""
    s = np.asarray(signal, dtype=complex)
    n = len(s)
    n_doppler = 1 << (2 * n - 1).bit_length() if n_doppler is None else n_doppler
    lags = np.arange(-(n - 1), n)
    prod = np.zeros((len(lags), n), dtype=complex)
    for row, m in enumerate(lags):
        if m >= 0:
            prod[row, m:] = s[m:] * np.conj(s[:n - m])
        else:
            prod[row, :n + m] = s[:n + m] * np.conj(s[-m:])
    # e^{+i2πft}: an inverse DFT times its length
    chi = np.fft.fftshift(np.fft.ifft(prod, n_doppler, axis=1) * n_doppler, axes=1) / sample_rate
    dopplers = np.fft.fftshift(np.fft.fftfreq(n_doppler, 1.0 / sample_rate))
    return lags / sample_rate, dopplers, chi


def ambiguity_volume(delays, dopplers, chi):
    """Volume ∫∫ |χ(τ, f)|² dτ df of a gridded ambiguity function (from
    `ambiguity_function`) by the rectangle rule; equals E² when the grid
    covers every lag and a full Doppler period. Units J²."""
    return float(np.sum(np.abs(chi) ** 2) * (delays[1] - delays[0]) * (dopplers[1] - dopplers[0]))


def ambiguity_delay_cut(signal, sample_rate, doppler):
    """The delay cut χ(τ, f_d) at one Doppler frequency (Hz), by correlating
    the Doppler-shifted signal s(t) e^{i2πf_d t} with s (a matched filter
    mismatched in Doppler). Returns (delays in s, χ), scaled by dt like
    `ambiguity_function`."""
    s = np.asarray(signal, dtype=complex)
    t = np.arange(len(s)) / sample_rate
    y = fft_correlate(s * np.exp(2j * np.pi * doppler * t), s) / sample_rate
    return np.arange(-(len(s) - 1), len(s)) / sample_rate, y
