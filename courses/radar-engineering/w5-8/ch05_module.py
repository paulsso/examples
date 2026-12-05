# --- Chapter 5: the matched filter -------------------------------------------
from scipy import optimize
from scipy import signal as sps


def rect_pulse(duration, sample_rate, amplitude=1.0):
    """Rectangular pulse of `duration` seconds sampled at `sample_rate` Hz:
    round(duration·fs) complex samples of the given amplitude (√W at a 1 Ω
    reference, so |s|² is power in W)."""
    n = int(round(duration * sample_rate))
    return np.full(n, amplitude, dtype=complex)


def matched_filter_output_snr(waveform, noise_power=1.0, n_trials=4000, rng=None):
    """Monte Carlo output SNR (linear power ratio) of the filter matched to
    `waveform`, sampled at the signal peak (zero lag).

    The signal term is |Σ|s|²|² = E²; the noise term is the mean of |Σ n s*|²
    over `n_trials` draws of circular complex noise with power `noise_power`
    per sample. The closed form is E/σ² (E = Σ|s|², σ² = noise_power), the
    discrete version of 2E/N₀. Returns (snr, standard error of snr)."""
    rng = np.random.default_rng(0) if rng is None else rng
    s = np.asarray(waveform, dtype=complex)
    peak = abs(np.vdot(s, s)) ** 2
    noise = complex_noise((n_trials, len(s)), noise_power, rng)
    out = np.abs(noise @ np.conj(s)) ** 2
    mean_noise = out.mean()
    snr = peak / mean_noise
    return float(snr), float(snr * out.std(ddof=1) / mean_noise / np.sqrt(n_trials))


def filter_efficiency(pulse, impulse_response):
    """Cauchy–Schwarz efficiency η = max_t |(s ∗ h)(t)|² / (‖s‖² ‖h‖²) of a
    filter h applied to a pulse s (both sampled on the same grid).

    η ≤ 1 with equality only for the matched filter h ∝ s*(−t); the mismatch
    loss is −10 log₁₀ η dB. Dimensionless; the sample spacing cancels."""
    s = np.asarray(pulse, dtype=complex)
    h = np.asarray(impulse_response, dtype=complex)
    y = sps.fftconvolve(s, h)
    return float(np.max(np.abs(y)) ** 2 / (np.sum(np.abs(s) ** 2) * np.sum(np.abs(h) ** 2)))


def rect_mismatch_efficiency(bandwidth_time, kind="rc", samples_per_pulse=None, span=2000.0):
    """Efficiency η (linear) of a rectangular pulse of length τ through a
    non-matched filter whose 3-dB bandwidth B (two-sided, i.e. the bandpass
    width; the baseband cutoff is B/2) gives the product Bτ = `bandwidth_time`.

    kind = "rc": single-pole RC low-pass, h(t) = e^(−t/RC), RC = 1/(πB).
    kind = "ideal": brick-wall low-pass of cutoff B/2, h(t) = sinc(Bt),
    truncated to |t| ≤ span·τ. Both are computed by time-domain convolution
    on a grid of `samples_per_pulse` samples per τ (default 400 for "rc",
    with midpoint samples, and 100 for "ideal", whose band-limited sinc is
    sampled above its Nyquist rate)."""
    if samples_per_pulse is None:
        samples_per_pulse = 400 if kind == "rc" else 100
    dt = 1.0 / samples_per_pulse            # τ = 1
    pulse = np.ones(samples_per_pulse)
    b = float(bandwidth_time)
    if kind == "rc":
        rc = 1.0 / (np.pi * b)
        t = (np.arange(int(np.ceil(40 * rc / dt))) + 0.5) * dt
        h = np.exp(-t / rc)
    elif kind == "ideal":
        m = int(round(span / dt))
        t = np.arange(-m, m + 1) * dt
        h = np.sinc(b * t)
    else:
        raise ValueError("kind must be 'rc' or 'ideal'")
    return filter_efficiency(pulse, h)


def optimum_mismatch(kind="rc", bracket=(0.05, 3.0)):
    """Bτ that maximizes the efficiency of `rect_mismatch_efficiency` for the
    given filter kind, and the loss there in dB. Returns (Bτ, loss_dB)."""
    res = optimize.minimize_scalar(lambda x: -rect_mismatch_efficiency(x, kind),
                                   bounds=bracket, method="bounded",
                                   options={"xatol": 1e-5})
    return float(res.x), float(-db10(-res.fun))


def straddle_loss_db(mf_output, step):
    """Straddle (range-sampling) loss of a finely sampled matched-filter
    output when it is sampled only every `step` fine samples.

    Each of the `step` sampling phases keeps the largest sample it sees; its
    loss is 20 log₁₀(max over the kept samples / true peak), a negative
    number in dB. Returns (worst-case loss dB, mean loss dB over phases)."""
    y = np.abs(np.asarray(mf_output))
    peak = y.max()
    losses = np.array([db20(y[p::step].max() / peak) for p in range(step)])
    return float(losses.min()), float(losses.mean())
