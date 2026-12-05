def fmcw_beat_frequency(range_m, bandwidth, chirp_time):
    """Beat frequency (Hz) of a stationary target at range_m (m) for an FMCW
    chirp sweeping bandwidth (Hz) in chirp_time (s): f_b = 2RB/(cT)."""
    return 2.0 * np.asarray(range_m, dtype=float) * bandwidth / (C_LIGHT * chirp_time)


def fmcw_range_resolution(bandwidth):
    """Range resolution (m) c/(2B) of a radar of swept bandwidth B (Hz)."""
    return C_LIGHT / (2.0 * np.asarray(bandwidth, dtype=float))


def fmcw_max_velocity(carrier, chirp_period):
    """Maximum unambiguous range rate (m/s), ±λ/(4 T_r), of a chirp sequence
    with carrier frequency (Hz) and chirp repetition period T_r (s)."""
    return wavelength(carrier) / (4.0 * chirp_period)


def fmcw_velocity_resolution(carrier, chirp_period, n_chirps):
    """Range-rate resolution (m/s) λ/(2 N T_r) of N chirps every T_r (s)."""
    return wavelength(carrier) / (2.0 * n_chirps * chirp_period)


def fmcw_chirp_sequence(ranges, rates, carrier, bandwidth, chirp_time, n_samples, n_chirps,
                        chirp_period, amplitudes=None):
    """Complex dechirped (beat) signal of an FMCW chirp sequence, shape
    (n_chirps, n_samples): n_samples complex samples over each chirp of
    chirp_time (s) sweeping bandwidth (Hz) above carrier (Hz), one chirp every
    chirp_period (s). Point targets at ranges (m) with range rates (m/s,
    positive receding); the exact delay τ = 2(R + v t)/c is used, so range
    migration and range–Doppler coupling are included. Phase of tx·rx*:
    2π(f_c τ + k τ t − k τ²/2), k = B/T."""
    slope = bandwidth / chirp_time
    t_fast = np.arange(n_samples) * chirp_time / n_samples
    t_abs = np.arange(n_chirps)[:, None] * chirp_period + t_fast[None, :]
    amps = np.ones(len(ranges)) if amplitudes is None else amplitudes
    out = np.zeros((n_chirps, n_samples), dtype=complex)
    for r0, v, a in zip(ranges, rates, amps):
        tau = 2.0 * (r0 + v * t_abs) / C_LIGHT
        out += a * np.exp(2j * np.pi * (carrier * tau + slope * tau * t_fast - 0.5 * slope * tau ** 2))
    return out


def fmcw_range_doppler_map(beat):
    """Range–Doppler map of a chirp sequence (rows = chirps, columns = fast-time
    samples): FFT over fast time (range bins), then over slow time with the
    zero range rate moved to the centre row. Returns the complex map."""
    return np.fft.fftshift(np.fft.fft(np.fft.fft(beat, axis=1), axis=0), axes=0)


def sar_aperture_length(wavelength_m, range_m, antenna_length):
    """Synthetic aperture length (m) λR/D: the along-track distance over which a
    point at range R stays in a real beam of width λ/D."""
    return wavelength_m * range_m / antenna_length


def sar_doppler_bandwidth(speed, antenna_length):
    """Doppler bandwidth (Hz) 2v/D of a point target crossing the beam of an
    antenna of along-track length D (m) at platform speed v (m/s)."""
    return 2.0 * speed / antenna_length


def sar_azimuth_resolution(antenna_length):
    """Azimuth resolution (m) of strip-map SAR, v/B_d = D/2, independent of
    range and wavelength (the −3 dB width is 0.886 of it)."""
    return antenna_length / 2.0


def sar_range_migration(wavelength_m, range_m, antenna_length):
    """Range migration (m) across the synthetic aperture:
    √(R² + (L/2)²) − R ≈ L²/(8R), L = λR/D."""
    half = sar_aperture_length(wavelength_m, range_m, antenna_length) / 2.0
    return np.sqrt(range_m ** 2 + half ** 2) - range_m


def sar_lfm_replica(pulse_bw, pulse_width, fs):
    """Baseband LFM pulse (replica) sweeping −B/2 … +B/2 Hz over pulse_width (s),
    sampled at fs (Hz): exp(iπ(B/τ)t²), |t| ≤ τ/2."""
    t = np.arange(int(round(pulse_width * fs))) / fs - pulse_width / 2.0
    return np.exp(1j * np.pi * pulse_bw / pulse_width * t ** 2)


def sar_raw_data(targets, carrier, speed, prf, n_pulses, antenna_length, pulse_bw, pulse_width,
                 fs, r_near, n_range):
    """Simulated strip-map SAR echoes, complex baseband, shape (n_pulses, n_range).
    targets: rows (x along track (m), closest-approach slant range R₀ (m),
    amplitude). Pulse m is at slow time η = (m − n_pulses/2)/prf, platform at
    x = vη; fast-time sample n is at delay 2 r_near/c + n/fs. Each echo is the
    LFM pulse delayed by 2R(η)/c with phase −4πR(η)/λ, R(η) = √(R₀² + (vη − x)²),
    and is received while |sin(squint)| ≤ λ/(2D) (a beam of width λ/D with flat
    gain, so the Doppler bandwidth is exactly 2v/D)."""
    lam = C_LIGHT / carrier
    eta = (np.arange(n_pulses) - n_pulses / 2) / prf
    t = 2.0 * r_near / C_LIGHT + np.arange(n_range) / fs
    k = pulse_bw / pulse_width
    raw = np.zeros((n_pulses, n_range), dtype=complex)
    for x, r0, amp in np.atleast_2d(targets):
        rr = np.sqrt(r0 ** 2 + (speed * eta - x) ** 2)
        lit = np.abs((x - speed * eta) / rr) <= lam / (2.0 * antenna_length)
        dt = t[None, :] - 2.0 * rr[:, None] / C_LIGHT - pulse_width / 2.0
        inside = (np.abs(dt) <= pulse_width / 2.0) & lit[:, None]
        raw += np.where(inside, amp * np.exp(1j * np.pi * k * dt ** 2
                                             - 4j * np.pi * rr[:, None] / lam), 0.0)
    return raw


def sar_range_doppler_image(raw, carrier, speed, prf, pulse_bw, pulse_width, fs, r_near, rcmc=True,
                            r_ref=None):
    """Range–Doppler algorithm: range compression (matched filter, as
    fft_correlate on each line), azimuth FFT, range-cell-migration correction
    by a range-frequency phase ramp (bulk: the shift r_ref(1/D − 1) of the
    reference range r_ref, default the swath centre), azimuth matched filter
    exp(+i4πR₀(D(f_η) − 1)/λ) with R₀ the range of each bin and
    D = √(1 − (λ f_η/(2v))²) (the constant phase −4πR₀/λ of each target is
    kept), inverse azimuth FFT. Returns the complex image, rows = azimuth
    (same η grid as the raw data), columns = slant range r_near + n c/(2 fs)."""
    lam = C_LIGHT / carrier
    n_az, n_r = raw.shape
    rep = sar_lfm_replica(pulse_bw, pulse_width, fs)
    rc = np.fft.ifft(np.fft.fft(raw, axis=1) * np.conj(np.fft.fft(rep, n_r)), axis=1)
    rd = np.fft.fft(rc, axis=0)
    f_eta = np.fft.fftfreq(n_az, 1.0 / prf)
    dfac = np.sqrt(1.0 - (lam * f_eta / (2.0 * speed)) ** 2)
    r_bins = r_near + np.arange(n_r) * C_LIGHT / (2.0 * fs)
    if rcmc:
        r_ref = r_bins[n_r // 2] if r_ref is None else r_ref
        shift = r_ref * (1.0 / dfac - 1.0)                  # extra range at each Doppler
        f_r = np.fft.fftfreq(n_r, 1.0 / fs)
        rd = np.fft.ifft(np.fft.fft(rd, axis=1)
                         * np.exp(4j * np.pi * f_r[None, :] * shift[:, None] / C_LIGHT), axis=1)
    rd *= np.exp(4j * np.pi * r_bins[None, :] * (dfac[:, None] - 1.0) / lam)
    return np.fft.ifft(rd, axis=0)


def impulse_response_width(cut, upsample=16):
    """−3 dB width, in samples of the input, of the main lobe of a band-limited
    1-D response (complex or real), measured after FFT interpolation by the
    factor upsample."""
    cut = np.asarray(cut, dtype=complex)
    n = len(cut)
    spec = np.fft.fft(cut)
    pad = np.zeros(n * upsample, dtype=complex)
    pad[: n // 2] = spec[: n // 2]
    pad[-(n - n // 2):] = spec[n // 2:]
    p = np.abs(np.fft.ifft(pad)) ** 2
    i = int(np.argmax(p))
    half = p[i] / 2.0
    lo = i
    while p[lo - 1] > half:
        lo -= 1
    hi = i
    while p[(hi + 1) % len(p)] > half:
        hi += 1
    left = lo - (p[lo] - half) / (p[lo] - p[lo - 1])
    right = hi + (p[hi] - half) / (p[hi] - p[(hi + 1) % len(p)])
    return (right - left) / upsample
