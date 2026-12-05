# --- Chapter 1: echoes, range and the radar equation -------------------------


def watts_to_dbm(power):
    """Power in dBm (10 log₁₀ of the power in milliwatts) from watts. Vectorized."""
    return db10(np.asarray(power, dtype=float) / 1e-3)


def dbm_to_watts(dbm):
    """Power in watts from dBm. Vectorized."""
    return 1e-3 * from_db10(dbm)


def range_from_delay(delay):
    """Target range R = cτ/2 in metres for a two-way delay τ in seconds. Vectorized."""
    return C_LIGHT * np.asarray(delay, dtype=float) / 2.0


def delay_from_range(target_range):
    """Two-way delay τ = 2R/c in seconds for a range R in metres. Vectorized."""
    return 2.0 * np.asarray(target_range, dtype=float) / C_LIGHT


def unambiguous_range(prf):
    """Maximum unambiguous range c/(2·PRF) in metres for a PRF in Hz. Vectorized."""
    return C_LIGHT / (2.0 * np.asarray(prf, dtype=float))


def apparent_range(target_range, prf):
    """Range in metres at which a target at true range R (m) appears with a
    pulse repetition frequency PRF (Hz): R mod c/(2·PRF). Vectorized."""
    return np.mod(np.asarray(target_range, dtype=float), unambiguous_range(prf))


def pulse_range_resolution(pulse_width):
    """Range resolution cτ/2 in metres of an uncoded pulse of width τ (s). Vectorized."""
    return C_LIGHT * np.asarray(pulse_width, dtype=float) / 2.0


def radar_equation_snr(peak_power, gain_db, frequency, rcs, target_range, bandwidth,
                       noise_figure_db=0.0, losses_db=0.0, temperature=T0):
    """Single-pulse SNR (linear power ratio) of the monostatic radar equation

        SNR = P_t G² λ² σ / ((4π)³ R⁴ k T B F L)

    with P_t in W, the antenna gain G in dBi (same antenna on transmit and
    receive), the carrier frequency in Hz, the RCS σ in m², the range R in m,
    the noise bandwidth B in Hz, the noise figure F and the system losses L
    in dB, and the noise temperature T in K. Vectorized over every argument."""
    lam = wavelength(frequency)
    g = from_db10(gain_db)
    signal = (np.asarray(peak_power, dtype=float) * g**2 * lam**2 * np.asarray(rcs, dtype=float)
              / ((4.0 * np.pi) ** 3 * np.asarray(target_range, dtype=float) ** 4))
    noise = thermal_noise_power(bandwidth, noise_figure_db, temperature) * from_db10(losses_db)
    return signal / noise


def radar_link_budget(peak_power, gain_db, frequency, rcs, target_range, bandwidth,
                      noise_figure_db=0.0, losses_db=0.0, temperature=T0):
    """The radar equation as a dB link budget: a list of (term, dB) rows whose
    sum is the single-pulse SNR in dB. Same arguments and units as
    radar_equation_snr (scalars). The terms are P_t (dBW), G² (dB), λ²
    (dB m²), σ (dBsm), −(4π)³, −R⁴ (dB m⁴), −kT (dBW/Hz), −B (dB Hz), −F, −L."""
    lam = float(wavelength(frequency))
    return [
        ("P_t   (dBW)", float(db10(peak_power))),
        ("G^2   (dB)", 2.0 * float(gain_db)),
        ("lam^2 (dB m^2)", float(db10(lam**2))),
        ("sigma (dBsm)", float(db10(rcs))),
        ("-(4 pi)^3", -float(db10((4.0 * np.pi) ** 3))),
        ("-R^4  (dB m^4)", -float(db10(float(target_range) ** 4))),
        ("-kT   (dBW/Hz)", -float(db10(K_B * temperature))),
        ("-B    (dB Hz)", -float(db10(bandwidth))),
        ("-F    (dB)", -float(noise_figure_db)),
        ("-L    (dB)", -float(losses_db)),
    ]


def max_detection_range(snr_required_db, peak_power, gain_db, frequency, rcs, bandwidth,
                        noise_figure_db=0.0, losses_db=0.0, temperature=T0):
    """Range in metres at which the radar equation's single-pulse SNR equals the
    required SNR (dB): R_max = [P_t G² λ² σ / ((4π)³ k T B F L SNR_min)]^(1/4).
    Same units as radar_equation_snr. Vectorized."""
    snr_at_1m = radar_equation_snr(peak_power, gain_db, frequency, rcs, 1.0, bandwidth,
                                   noise_figure_db, losses_db, temperature)
    return (snr_at_1m / from_db10(snr_required_db)) ** 0.25


def simulate_pulse_echoes(target_ranges, target_amplitudes, prf, pulse_width, sample_rate,
                          n_pulses, noise_power=0.0, rng=None):
    """Complex-baseband receive data of a pulsed radar as a (n_pulses, n_fast)
    array: row m is the m-th pulse repetition interval (PRI = 1/PRF, s),
    sampled at sample_rate (Hz) from the instant pulse m is transmitted.

    Pulse k is a rectangular pulse of width pulse_width (s), sent at t = k·PRI.
    A target at range R (m) with complex amplitude a returns a copy delayed
    by 2R/c, rounded to the nearest sample, so an echo with delay > PRI
    lands in a later row ("second-time-around"). Echoes of pulses sent
    before row 0 are absent. Optional circular Gaussian noise of power
    noise_power per sample (seed rng for reproducible runs)."""
    n_fast = int(round(sample_rate / prf))
    n_pulse = max(1, int(round(pulse_width * sample_rate)))
    total = n_pulses * n_fast
    rx = np.zeros(total, dtype=complex)
    for r, a in zip(np.atleast_1d(target_ranges), np.atleast_1d(target_amplitudes)):
        d = int(round(float(delay_from_range(r)) * sample_rate))
        for k in range(n_pulses):
            start = k * n_fast + d
            if start >= total:
                break
            rx[start:min(start + n_pulse, total)] += a
    if noise_power > 0.0:
        rx += complex_noise(total, noise_power, rng)
    return rx.reshape(n_pulses, n_fast)
