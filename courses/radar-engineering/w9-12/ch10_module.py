from scipy import optimize
from scipy.signal import windows as _ch10_windows


def ula_steering_vector(n, d_over_lambda, theta):
    """Steering vector(s) a(θ) of an n-element uniform linear array with
    spacing d (in wavelengths), phase-centred on the array middle:
    a_m = exp(i 2π (d/λ) (m − (n−1)/2) sin θ), θ in rad from broadside.
    Shape θ.shape + (n,)."""
    m = np.arange(n) - (n - 1) / 2.0
    return np.exp(2j * np.pi * d_over_lambda * m * np.sin(np.asarray(theta, dtype=float))[..., None])


def uniform_array_factor(psi, n):
    """Closed-form array factor sin(Nψ/2)/(N sin(ψ/2)) of n uniform elements
    (ψ = kd(sin θ − sin θ₀) in rad; 1 at ψ = 0). Vectorized."""
    psi = np.asarray(psi, dtype=float)
    num, den = np.sin(n * psi / 2.0), n * np.sin(psi / 2.0)
    small = np.abs(den) < 1e-12
    return np.where(small, np.cos(n * psi / 2.0) / np.cos(psi / 2.0), num / np.where(small, 1.0, den))


def array_factor(theta, weights, d_over_lambda, theta0=0.0):
    """Complex array factor Σ w_m a_m(θ₀)* a_m(θ) / Σ w_m of a linear array
    with real amplitude weights, steered to θ₀ (rad) by phase shifts; 1 at θ₀.
    θ in rad, spacing in wavelengths. Vectorized over θ."""
    w = np.asarray(weights, dtype=float)
    n = len(w)
    steer = w * np.conj(ula_steering_vector(n, d_over_lambda, theta0))
    return ula_steering_vector(n, d_over_lambda, theta) @ steer / w.sum()


def array_beamwidth(weights, d_over_lambda, theta0=0.0):
    """Exact half-power (−3 dB) beamwidth in rad of a steered linear array,
    from the roots of |AF|² = 1/2 on each side of θ₀ (no element pattern)."""
    w = np.asarray(weights, dtype=float)
    n = len(w)
    f = lambda t: abs(array_factor(t, w, d_over_lambda, theta0)) ** 2 - 0.5
    step = 0.6 / (n * d_over_lambda)                   # well inside the first null in sin θ
    lo = np.arcsin(max(np.sin(theta0) - step, -1.0))
    hi = np.arcsin(min(np.sin(theta0) + step, 1.0))
    return optimize.brentq(f, theta0, hi) - optimize.brentq(f, lo, theta0)


def array_peak_sidelobe_db(weights, oversample=64):
    """Peak sidelobe level in dB (20 log₁₀ amplitude) of a linear array's
    pattern relative to its main beam, over all ψ, from an oversampled FFT."""
    w = np.asarray(weights, dtype=float)
    nfft = oversample * len(w)
    pat = np.abs(np.fft.fft(w, nfft))
    pat /= pat[0]
    half = pat[: nfft // 2]
    first_null = np.argmax(np.diff(half) > 0)          # the pattern starts rising again
    return float(db20(half[first_null:].max()))


def taylor_weights(n, sll_db=30.0, nbar=5):
    """Taylor amplitude taper for n elements with design sidelobe level
    −sll_db dB and nbar nearly equal sidelobes (scipy's taylor window, peak 1)."""
    return _ch10_windows.taylor(n, nbar=nbar, sll=sll_db, norm=False)


def array_taper_efficiency(weights):
    """SNR efficiency of an amplitude taper (linear, ≤ 1):
    |Σ w|² / (N Σ |w|²), the taper loss in dB being −10 log₁₀ of it."""
    w = np.asarray(weights)
    return float(np.abs(w.sum()) ** 2 / (len(w) * np.sum(np.abs(w) ** 2)))


def grating_lobe_directions(d_over_lambda, theta0):
    """Directions (rad) of the grating lobes of a linear array with spacing d
    (wavelengths) steered to θ₀: sin θ = sin θ₀ + m λ/d, m ≠ 0, |sin θ| ≤ 1."""
    s = np.sin(theta0) + np.arange(-10, 11) / d_over_lambda
    s = s[(np.abs(s) <= 1.0) & (np.arange(-10, 11) != 0)]
    return np.arcsin(s)


def max_scan_without_grating_lobes(d_over_lambda):
    """Largest scan angle θ₀ (rad) with no grating lobe in visible space,
    from d ≤ λ/(1 + |sin θ₀|): θ₀ = arcsin(λ/d − 1) (π/2 if d ≤ λ/2)."""
    return float(np.arcsin(min(1.0 / d_over_lambda - 1.0, 1.0)))


def scan_loss_db(theta0, exponent=1.0):
    """One-way gain change in dB (10 log₁₀) of an array scanned to θ₀ (rad) when
    the element power pattern is cos^exponent θ (1 = projected aperture)."""
    return exponent * db10(np.cos(theta0))


def monopulse_ratio(theta, n, d_over_lambda, theta0=0.0):
    """Monopulse ratio Δ/Σ of a uniform n-element array (n even) split into two
    halves: Σ = right + left, Δ = right − left, both steered to θ₀ (rad).
    Equals i tan(Nψ/4) with ψ = 2π(d/λ)(sin θ − sin θ₀)."""
    v = ula_steering_vector(n, d_over_lambda, theta) * np.conj(ula_steering_vector(n, d_over_lambda, theta0))
    left, right = v[..., : n // 2].sum(axis=-1), v[..., n // 2:].sum(axis=-1)
    return (right - left) / (right + left)


def monopulse_angle(ratio, n, d_over_lambda, theta0=0.0):
    """Invert a monopulse ratio (from monopulse_ratio, or measured) to the
    target angle in rad: ψ = (4/N) arctan(Im Δ/Σ), sin θ = sin θ₀ + ψ/(2π d/λ)."""
    psi = 4.0 / n * np.arctan(np.imag(ratio))
    return np.arcsin(np.sin(theta0) + psi / (2 * np.pi * d_over_lambda))


def interference_covariance(n, d_over_lambda, jammer_angles, jnr_db, noise_power=1.0):
    """Covariance R = σ² I + Σ_j J_j a(θ_j) a(θ_j)ᴴ (W) of n elements receiving
    white noise of power σ² and point jammers at θ_j (rad) with per-element
    jammer-to-noise ratios jnr_db (dB, 10 log₁₀)."""
    r = noise_power * np.eye(n, dtype=complex)
    for th, jnr in zip(np.atleast_1d(jammer_angles), np.atleast_1d(jnr_db)):
        a = ula_steering_vector(n, d_over_lambda, th)
        r += noise_power * from_db10(jnr) * np.outer(a, a.conj())
    return r


def mvdr_weights(cov, steering):
    """MVDR (Capon) weights w = R⁻¹a / (aᴴR⁻¹a): unit gain toward a, minimum
    output power. Works for an estimated covariance too (SMI)."""
    ra = linalg.solve(cov, steering, assume_a="pos")
    return ra / np.vdot(steering, ra)


def output_sinr(weights, steering, cov, signal_power=1.0):
    """Output SINR (linear) |wᴴa|² P_s / (wᴴ R w) of a beamformer."""
    w = np.asarray(weights)
    return float(signal_power * abs(np.vdot(w, steering)) ** 2 / np.real(np.vdot(w, cov @ w)))


def smi_mean_sinr_loss(n, k):
    """Mean of the SINR ratio ρ (linear) of sample-matrix-inversion MVDR with
    k signal-free snapshots and n elements (Reed, Mallett and Brennan 1974):
    ρ ~ Beta(k + 2 − n, n − 1), E ρ = (k + 2 − n)/(k + 1)."""
    return (k + 2.0 - n) / (k + 1.0)
