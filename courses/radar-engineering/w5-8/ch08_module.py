# --- Chapter 8: Doppler processing --------------------------------------------
import math


def doppler_shift(radial_velocity, frequency):
    """Two-way Doppler shift f_d = 2v/λ in Hz for a radial velocity in m/s
    (positive = closing) and a carrier frequency in Hz. Vectorized."""
    return 2.0 * np.asarray(radial_velocity, dtype=float) / wavelength(frequency)


def blind_speed(frequency, prf, n=1):
    """n-th blind speed v_b = n λ·PRF/2 in m/s (carrier and PRF in Hz): the
    radial velocities whose Doppler shift is a multiple of the PRF."""
    return n * wavelength(frequency) * prf / 2.0


def fold_doppler(doppler, prf):
    """Apparent Doppler frequency (Hz) after slow-time sampling at `prf` Hz:
    f_d folded into [−PRF/2, PRF/2). Vectorized."""
    f = np.asarray(doppler, dtype=float)
    return (f + prf / 2.0) % prf - prf / 2.0


def slow_time_samples(range_m, radial_velocity, frequency, prf, n_pulses, amplitude=1.0):
    """Echo phasors of one range gate over `n_pulses` pulses: the two-way
    phase a·exp(−i4πR_m/λ) at the ranges R_m = R₀ − v·m/PRF (v > 0 closing).
    The Doppler shift is not put in by hand; it appears as the pulse-to-pulse
    phase advance."""
    m = np.arange(n_pulses)
    r = range_m - radial_velocity * m / prf
    return amplitude * np.exp(-4j * np.pi * r / wavelength(frequency))


def mti_weights(n_pulses):
    """Binomial MTI canceller weights with alternating signs: [1, −1] for the
    two-pulse canceller, [1, −2, 1] for the three-pulse, … (n_pulses − 1
    cascaded single delay-line cancellers)."""
    k = np.arange(n_pulses)
    return np.array([(-1) ** j * math.comb(n_pulses - 1, j) for j in k], dtype=float)


def mti_response(doppler, prf, n_pulses=2):
    """Amplitude response |H(f)| of the binomial `n_pulses` canceller at
    Doppler frequency f (Hz), computed from the weights as
    |Σ w_j e^{−i2πf j/PRF}|. Equals (2|sin(πf/PRF)|)^(n_pulses − 1)."""
    w = mti_weights(n_pulses)
    f = np.asarray(doppler, dtype=float)[..., None]
    return np.abs(np.sum(w * np.exp(-2j * np.pi * f * np.arange(n_pulses) / prf), axis=-1))


def gaussian_clutter_correlation(lag_time, sigma_f):
    """Correlation coefficient ρ(τ) = exp(−2π²σ_f²τ²) of clutter with a
    Gaussian Doppler spectrum of standard deviation σ_f Hz (lag in s)."""
    return np.exp(-2.0 * np.pi ** 2 * sigma_f ** 2 * np.asarray(lag_time, dtype=float) ** 2)


def mti_improvement_factor(n_pulses, sigma_f, prf):
    """MTI improvement factor (linear) of the binomial canceller against
    Gaussian-spectrum clutter: I = (Σw²)/(wᵀ R w), the signal gain averaged
    over all target Dopplers divided by the clutter power gain, with
    R_jl = ρ((j − l)/PRF)."""
    w = mti_weights(n_pulses)
    lag = (np.arange(n_pulses)[:, None] - np.arange(n_pulses)[None, :]) / prf
    r = gaussian_clutter_correlation(lag, sigma_f)
    return float(np.sum(w ** 2) / (w @ r @ w))


def gaussian_clutter(n_pulses, n_realizations, sigma_f, prf, power=1.0, rng=None):
    """Seeded realizations of zero-Doppler clutter with a Gaussian spectrum
    (σ_f Hz) over `n_pulses` pulses: rows of circular complex Gaussian
    vectors with covariance power·ρ((j − l)/PRF), drawn through the
    eigen-decomposition of that covariance. Shape (n_realizations, n_pulses)."""
    rng = np.random.default_rng(0) if rng is None else rng
    lag = (np.arange(n_pulses)[:, None] - np.arange(n_pulses)[None, :]) / prf
    cov = power * gaussian_clutter_correlation(lag, sigma_f)
    vals, vecs = linalg.eigh(cov)
    root = vecs * np.sqrt(np.clip(vals, 0.0, None))
    return complex_noise((n_realizations, n_pulses), 1.0, rng) @ root.T


def range_doppler_map(data, prf, window="hann"):
    """Pulse-Doppler processing: an FFT over slow time of a (n_pulses,
    n_range) data cube, with a Hann (default) or rectangular (None) taper.
    Returns (Doppler frequencies in Hz, fftshifted to −PRF/2 … PRF/2, and the
    complex map of shape (n_pulses, n_range)). Doppler bin width = PRF/N."""
    data = np.asarray(data, dtype=complex)
    n = data.shape[0]
    w = np.ones(n) if window is None else 0.5 - 0.5 * np.cos(2.0 * np.pi * np.arange(n) / n)
    rd = np.fft.fftshift(np.fft.fft(data * w[:, None], axis=0), axes=0)
    return np.fft.fftshift(np.fft.fftfreq(n, 1.0 / prf)), rd


def chinese_remainder(residues, moduli):
    """The unique x in [0, Π moduli) with x ≡ r_i (mod m_i), for pairwise
    coprime integer moduli (the Chinese remainder theorem)."""
    x, m = 0, 1
    for r, mi in zip(residues, moduli):
        # solve x + m·t ≡ r (mod mi)
        t = ((r - x) * pow(m, -1, mi)) % mi
        x, m = x + m * t, m * mi
    return x % m


def resolve_doppler_ambiguity(apparent, prfs, max_doppler):
    """Unfold Doppler measured at several PRFs: the f in [0, max_doppler)
    whose folds f mod PRF_i best match the apparent frequencies (each given
    in [0, PRF_i)), by searching the unfoldings of the first PRF and
    minimizing the summed squared circular mismatch at the others (Hz)."""
    best, best_cost = None, np.inf
    for n in range(int(np.ceil(max_doppler / prfs[0]))):
        f = apparent[0] + n * prfs[0]
        cost = 0.0
        for a, p in zip(apparent[1:], prfs[1:]):
            d = (f - a) % p
            cost += min(d, p - d) ** 2
        if cost < best_cost:
            best, best_cost = f, cost
    return float(best)
