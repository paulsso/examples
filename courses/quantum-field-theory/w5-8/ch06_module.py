# --- Chapter 6: the S-matrix, phase space and cross sections ----------------
# Natural units ħ = c = 1, metric (+, −, −, −). Four-vectors are arrays whose
# last axis is (E, p_x, p_y, p_z).
from scipy import integrate

GEV2_TO_MB = (HBARC_MEV_FM * 1e-3) ** 2 * 10.0   # 1 GeV⁻² in mb (≈ 0.3894)


def kallen(a, b, c):
    """Källén triangle function λ(a, b, c) = a² + b² + c² − 2ab − 2bc − 2ca
    (arguments are squared masses, GeV² → GeV⁴). Vectorized."""
    return a * a + b * b + c * c - 2 * a * b - 2 * b * c - 2 * c * a


def cm_momentum(sqrt_s, m1, m2):
    """|p*| of either particle in the CM frame of a two-body state of invariant
    mass √s: √λ(s, m₁², m₂²)/(2√s). Energies in GeV (or any unit)."""
    s = np.asarray(sqrt_s, dtype=float) ** 2
    return np.sqrt(kallen(s, m1 * m1, m2 * m2)) / (2 * np.sqrt(s))


def two_body_phase_space(sqrt_s, m1, m2):
    """Lorentz-invariant two-body phase space ∫dΠ₂ = |p*|/(4π√s) for
    distinguishable particles. Dimensionless in natural units."""
    return cm_momentum(sqrt_s, m1, m2) / (4 * np.pi * np.asarray(sqrt_s, dtype=float))


def two_body_phase_space_mc(sqrt_s, m1, m2, rapidity=0.0, n=2_000_000, eps=0.01, seed=1):
    """Monte Carlo estimate of ∫dΠ₂ = ∫d³p₁/((2π)³2E₁) d³p₂/((2π)³2E₂) (2π)⁴δ⁴(P − p₁ − p₂)
    in a frame where the pair moves along z with the given rapidity. The δ³ is
    used to set p₂ = P − p₁; the remaining energy δ is a box of half-width
    eps·√s. p₁ is drawn uniformly in a box that contains the shell. Returns
    (estimate, standard error). Natural units."""
    rng = np.random.default_rng(seed)
    ch, sh = np.cosh(rapidity), np.sinh(rapidity)
    big_e, big_p = sqrt_s * ch, sqrt_s * sh
    p_star = cm_momentum(sqrt_s, m1, m2)
    e1_star = np.sqrt(m1 * m1 + p_star**2)
    pad = 0.05 * p_star + 2 * eps * sqrt_s * ch
    lo = np.array([-p_star - pad, -p_star - pad, -ch * p_star + sh * e1_star - pad])
    hi = np.array([p_star + pad, p_star + pad, ch * p_star + sh * e1_star + pad])
    p1 = lo + (hi - lo) * rng.random((n, 3))
    p2 = -p1
    p2[:, 2] += big_p
    e1 = np.sqrt(m1 * m1 + np.sum(p1**2, axis=1))
    e2 = np.sqrt(m2 * m2 + np.sum(p2**2, axis=1))
    half = eps * sqrt_s
    inside = np.abs(big_e - e1 - e2) < half
    volume = float(np.prod(hi - lo))
    f = np.where(inside, 2 * np.pi / (2 * half) / ((2 * np.pi) ** 3 * 4 * e1 * e2), 0.0) * volume
    return float(f.mean()), float(f.std(ddof=1) / np.sqrt(n))


def mandelstam_invariants(p1, p2, p3, p4):
    """s = (p₁ + p₂)², t = (p₁ − p₃)², u = (p₁ − p₄)² for 1 + 2 → 3 + 4."""
    p1, p2, p3, p4 = map(np.asarray, (p1, p2, p3, p4))
    s = minkowski_dot(p1 + p2, p1 + p2)
    t = minkowski_dot(p1 - p3, p1 - p3)
    u = minkowski_dot(p1 - p4, p1 - p4)
    return s, t, u


def dsigma_domega_cm(msq, sqrt_s, m_in, m_out):
    """CM differential cross section dσ/dΩ = |M|² |p_f| / (64π² s |p_i|) for
    2 → 2 with equal masses in each pair (GeV⁻² when |M|² is dimensionless)."""
    s = np.asarray(sqrt_s, dtype=float) ** 2
    return msq * cm_momentum(sqrt_s, m_out, m_out) / (64 * np.pi**2 * s * cm_momentum(sqrt_s, m_in, m_in))


def cross_section_2to2(msq_of_cos, sqrt_s, m_in, m_out, identical_final=False):
    """Total cross section of 1 + 2 → 3 + 4 from the general formula
    σ = (1/(4|p_i|√s)) ∫|M|² dΠ₂ with dΠ₂ = |p_f| dΩ/(16π²√s), integrating
    |M|²(cos θ) numerically over the CM solid angle; a factor ½ for identical
    final particles. msq_of_cos is a function of cos θ. Returns σ in GeV⁻²
    for energies in GeV."""
    p_i = cm_momentum(sqrt_s, m_in, m_in)
    p_f = cm_momentum(sqrt_s, m_out, m_out)
    angular, _ = integrate.quad(lambda c: 2 * np.pi * msq_of_cos(c), -1.0, 1.0, epsabs=0, epsrel=1e-12)
    sigma = angular * p_f / (16 * np.pi**2 * sqrt_s) / (4 * p_i * sqrt_s)
    return sigma / 2 if identical_final else sigma


def two_body_decay_width(msq, big_m, m1, m2, identical=False):
    """Decay rate Γ = |p*| |M|² / (8π M²) of a particle of mass M into two
    bodies (|M|² constant, already spin-summed/averaged); ½ for identical
    daughters. GeV for masses in GeV."""
    width = cm_momentum(big_m, m1, m2) * msq / (8 * np.pi * big_m**2)
    return width / 2 if identical else width
