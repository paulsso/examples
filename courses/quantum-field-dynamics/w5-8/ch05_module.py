# --- Chapter 5: renormalization of phi^4 theory -------------------------------
# Euclidean conventions: S_E = ∫ d⁴x [½(∂φ)² + ½m²φ² + (λ/4!)φ⁴], natural
# units ħ = c = 1. Masses, momenta and renormalization scales share one unit
# (any: GeV, or units of m); λ is dimensionless.

from scipy import integrate

LOOP_16PI2 = 16 * np.pi**2   # 16π², the one-loop factor of four dimensions


def phi4_beta_one_loop(lam, n_components=1):
    """One-loop β function μ dλ/dμ of the (λ/4!)(φ²)² theory with N real
    components: (N + 8)λ²/(3·16π²), which is 3λ²/(16π²) for N = 1. Dimensionless."""
    lam = np.asarray(lam, dtype=float)
    return (n_components + 8) * lam**2 / (3 * LOOP_16PI2)


def _phi4_feynman_log(p2, m, mu):
    return integrate.quad(lambda x: np.log((m**2 + x * (1 - x) * p2) / mu**2), 0.0, 1.0,
                          epsabs=1e-13, epsrel=1e-12, limit=200)[0]


def phi4_bubble_msbar(p2, m=1.0, mu=1.0):
    """MS-bar finite part of the Euclidean one-loop bubble
        B(p²) = ∫ d^dk/(2π)^d 1/((k² + m²)((k + p)² + m²)),
    i.e. B̄(p²) = −(1/16π²) ∫₀¹ dx ln[(m² + x(1−x)p²)/μ²], by quadrature over the
    Feynman parameter. p2 = Euclidean p² ≥ 0 (unit²); m, mu in the same unit.
    Dimensionless. Vectorized over p2."""
    p2 = np.asarray(p2, dtype=float)
    f = np.vectorize(lambda q: -_phi4_feynman_log(q, m, mu) / LOOP_16PI2)
    out = f(p2)
    return float(out) if out.ndim == 0 else out


def phi4_vertex_one_loop(s, t, u, lam, m=1.0, mu=1.0):
    """Renormalized 1PI four-point vertex Γ⁽⁴⁾ of λφ⁴/4! at one loop in MS-bar,
        Γ⁽⁴⁾ = λ − (λ²/2)[B̄(s) + B̄(t) + B̄(u)],
    with λ = λ(μ) the MS-bar coupling and s, t, u the Euclidean squared channel
    momenta (unit²). Dimensionless. Γ⁽⁴⁾ is the effective quartic coupling."""
    return lam - 0.5 * lam**2 * (phi4_bubble_msbar(s, m, mu) + phi4_bubble_msbar(t, m, mu)
                                 + phi4_bubble_msbar(u, m, mu))


def phi4_symmetric_vertex(q, lam, m=1.0, mu=1.0):
    """Γ⁽⁴⁾ at the Euclidean symmetric point s = t = u = q² (one loop, MS-bar
    coupling λ at scale μ). q, m, mu in one unit; dimensionless. This is the
    momentum-subtraction (MOM) coupling λ_MOM(q)."""
    return phi4_vertex_one_loop(q**2, q**2, q**2, lam, m, mu)


def phi4_mom_beta(lam, q, m=1.0):
    """Mass-dependent one-loop β function of the MOM coupling,
        q dΓ⁽⁴⁾/dq = (3λ²/16π²) ∫₀¹ dx x(1−x)q²/(m² + x(1−x)q²),
    which tends to 3λ²/(16π²) for q ≫ m and to 0 for q ≪ m (decoupling).
    q, m in one unit; dimensionless. Vectorized over q."""
    q = np.asarray(q, dtype=float)

    def one(qq):
        return integrate.quad(lambda x: x * (1 - x) * qq**2 / (m**2 + x * (1 - x) * qq**2),
                              0.0, 1.0, epsabs=1e-14, epsrel=1e-12, limit=200)[0]
    out = 3 * lam**2 / LOOP_16PI2 * np.vectorize(one)(q)
    return float(out) if out.ndim == 0 else out


def phi4_msbar_from_mom(lam_mom, q_ref, m=1.0, mu=1.0):
    """One-loop scheme conversion: the MS-bar coupling λ(μ) that reproduces a
    measured MOM coupling λ_MOM at q_ref, λ = λ_MOM + (3/2)λ_MOM² B̄(q_ref²).
    q_ref, m, mu in one unit; dimensionless."""
    return lam_mom + 1.5 * lam_mom**2 * phi4_bubble_msbar(q_ref**2, m, mu)
