# --- Chapter 8: the effective potential and symmetry breaking -----------------
# Natural units ħ = c = 1. Field values and masses in one unit (any: GeV, or
# units of the renormalization scale μ); potentials in unit⁴. Euclidean
# conventions: V_eff(φ) = Γ[φ]/(volume) for constant φ.

from scipy import optimize as _ch08_optimize


def cw_one_loop(m2, mu=1.0, c=1.5):
    """One-loop Coleman–Weinberg contribution of ONE real bosonic degree of
    freedom with field-dependent mass² m2, in MS-bar:
        V₁ = m⁴/(64π²) [ln(m²/μ²) − c],
    c = 3/2 for scalars (and fermions), 5/6 for gauge bosons in dimensional
    regularization. Multiply by the number of degrees of freedom (negative for
    fermions). m2 in unit², mu in unit; returns unit⁴. For m2 < 0 the result is
    complex (principal branch, Im V₁ = +m⁴/(64π)). Vectorized."""
    m2 = np.asarray(m2)
    if np.any(np.real(m2) < 0):
        m2 = m2.astype(complex)
    with np.errstate(divide="ignore", invalid="ignore"):
        v = m2**2 / (64 * np.pi**2) * (np.log(m2 / mu**2) - c)
    return np.where(m2 == 0, 0.0, v)


def scalar_qed_potential(phi, e, lam, mu=1.0):
    """One-loop effective potential of massless scalar QED (Coleman–Weinberg
    1973) in MS-bar, for the real radial field φ = √2|Φ| ≥ 0:
        V = λφ⁴/4! + 3 × V₁(m_V² = e²φ², c = 5/6).
    The scalar loops are O(λ²) ~ O(e⁸) and are dropped. The potential depends on
    the field components (φ₁, φ₂) of Φ = (φ₁ + iφ₂)/√2 only through φ² = φ₁² + φ₂².
    φ, mu in one unit; V in unit⁴. Vectorized over φ."""
    r2 = np.asarray(phi, dtype=float) ** 2
    return lam * r2**2 / 24 + 3 * np.real(cw_one_loop(e**2 * r2, mu, 5.0 / 6.0))


def _ch08_derivative(f, x, h):
    return (f(x + h) - f(x - h)) / (2 * h)


def scalar_qed_masses(e, lam, mu=1.0):
    """Radiative symmetry breaking in massless scalar QED: the minimum v of
    scalar_qed_potential (root of dV/dφ, numerically), the scalar mass²
    m_S² = V''(v) by finite differences, and the vector mass² m_V² = e²v².
    Returns (v, m_S², m_V²) in unit, unit², unit²."""
    V = lambda p: float(scalar_qed_potential(p, e, lam, mu))
    # dV/dφ = φ³ g(φ) with g monotonic in ln φ; bracket the nonzero root
    g = lambda lp: _ch08_derivative(V, np.exp(lp), 1e-6 * np.exp(lp)) / np.exp(3 * lp)
    lv = _ch08_optimize.brentq(g, np.log(mu / e) - 40, np.log(mu / e) + 40, xtol=1e-14)
    v = float(np.exp(lv))
    h = 1e-3 * v
    ms2 = (V(v + h) - 2 * V(v) + V(v - h)) / h**2
    return v, ms2, (e * v) ** 2


def potential_hessian(potential, x, step=1e-4):
    """Hessian ∂²V/∂φ_a∂φ_b of a scalar function of a field vector x by central
    differences (relative step). Returns (matrix, ascending eigenvalues); the
    eigenvalues are the masses² of the fluctuations about x (unit² for V in
    unit⁴ and φ in unit)."""
    x = np.asarray(x, dtype=float)
    n = x.size
    h = step * max(1.0, float(np.max(np.abs(x))))
    hess = np.empty((n, n))
    for a in range(n):
        for b in range(n):
            ea, eb = np.eye(n)[a] * h, np.eye(n)[b] * h
            hess[a, b] = (potential(x + ea + eb) - potential(x + ea - eb)
                          - potential(x - ea + eb) + potential(x - ea - eb)) / (4 * h * h)
    hess = 0.5 * (hess + hess.T)
    return hess, np.sort(linalg.eigvalsh(hess))


def _ch08_double_well(phi):
    return -0.5 * phi**2 + 0.25 * phi**4


_CH08_GRID = np.linspace(-4.0, 4.0, 40001)


def _ch08_moments(J, n):
    f = -n * _ch08_double_well(_CH08_GRID) + J * _CH08_GRID
    fmax = f.max()
    w = np.exp(f - fmax)
    dx = _CH08_GRID[1] - _CH08_GRID[0]
    z = np.sum(w) * dx
    mean = np.sum(w * _CH08_GRID) * dx / z
    var = np.sum(w * (_CH08_GRID - mean) ** 2) * dx / z
    return fmax + np.log(z), mean, var


def double_well_effective_action_0d(phi_c, n):
    """Exact effective action of the zero-dimensional 'field theory'
    Z(J) = ∫dφ exp(−N s(φ) + Jφ), s(φ) = −φ²/2 + φ⁴/4 (minima at ±1, s = −1/4),
    by Legendre transform: W = ln Z, φ_c = W'(J), Γ(φ_c) = Jφ_c − W(J).
    N plays the role of the volume (or 1/ħ). Returns (Γ/N, Γ''(φ_c)/N) with
    Γ'' = 1/W''(J) > 0: Γ is convex. Dimensionless; |φ_c| < 1.5."""
    J = _ch08_optimize.brentq(lambda j: _ch08_moments(j, n)[1] - phi_c, -60.0 * n, 60.0 * n, xtol=1e-13)
    w, _, var = _ch08_moments(J, n)
    return (J * phi_c - w) / n, 1.0 / (var * n)


def double_well_one_loop_action_0d(phi, n):
    """Loop expansion of the same Γ to one loop: N s(φ) + ½ ln(N s''(φ)/2π),
    divided by N. Complex where s''(φ) = 3φ² − 1 < 0 (|φ| < 1/√3)."""
    phi = np.asarray(phi, dtype=float)
    s2 = (3 * phi**2 - 1).astype(complex)
    return _ch08_double_well(phi) + 0.5 * np.log(n * s2 / (2 * np.pi)) / n
