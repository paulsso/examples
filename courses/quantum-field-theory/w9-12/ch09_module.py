# --- Chapter 9: Quantum electrodynamics at tree level -------------------------
#  Natural units ħ = c = 1, energies and momenta in GeV, metric (+, −, −, −).
#  Four-vectors are arrays (E, p_x, p_y, p_z). Gamma matrices in the Dirac
#  representation, built from the core's Pauli matrices.
from fractions import Fraction

GEV2_TO_NB = (HBARC_MEV_FM * 1e-3) ** 2 * 1e7   # 1 GeV⁻² = 0.389379 mb = 3.89379e5 nb
QUARK_CHARGES = {"u": Fraction(2, 3), "d": Fraction(-1, 3), "s": Fraction(-1, 3),
                 "c": Fraction(2, 3), "b": Fraction(-1, 3), "t": Fraction(2, 3)}


def qed_cm_kinematics(sqrt_s, m_in, m_out, theta):
    """Four-momenta (p1, p2, p3, p4) in GeV for a + b → c + d in the CM frame,
    masses m_in (a, b) and m_out (c, d); p1 along +z, p3 at angle theta (rad)
    in the x–z plane."""
    e = sqrt_s / 2
    pi = np.sqrt(e**2 - m_in**2)
    pf = np.sqrt(e**2 - m_out**2)
    n = np.array([np.sin(theta), 0.0, np.cos(theta)])
    p1 = np.array([e, 0, 0, pi])
    p2 = np.array([e, 0, 0, -pi])
    p3 = np.concatenate([[e], pf * n])
    p4 = np.concatenate([[e], -pf * n])
    return p1, p2, p3, p4


def ee_mumu_msq_spinors(p1, p2, p3, p4, m_e, m_mu, e=1.0):
    """Spin-averaged ¼Σ|M|² for e⁻(p1) e⁺(p2) → μ⁻(p3) μ⁺(p4), from the 16
    explicit spinor amplitudes M = (e²/s)[v̄₂γ^μu₁][ū₃γ_μv₄]. Dimensionless."""
    g = dirac_gamma_matrices()
    s = minkowski_dot(p1 + p2, p1 + p2)
    total = 0.0
    for s1 in (0, 1):
        for s2 in (0, 1):
            j_e = np.array([dirac_bar(dirac_spinor_v(np.asarray(p2)[1:], m_e, s2)) @ g[mu] @ dirac_spinor_u(np.asarray(p1)[1:], m_e, s1)
                            for mu in range(4)])
            for s3 in (0, 1):
                for s4 in (0, 1):
                    j_m = np.array([dirac_bar(dirac_spinor_u(np.asarray(p3)[1:], m_mu, s3)) @ g[mu] @ dirac_spinor_v(np.asarray(p4)[1:], m_mu, s4)
                                    for mu in range(4)])
                    amp = e**2 / s * (j_e @ METRIC @ j_m)
                    total += abs(amp) ** 2
    return total / 4


def ee_mumu_msq_traces(p1, p2, p3, p4, m_e, m_mu, e=1.0):
    """¼Σ|M|² for e⁻e⁺ → μ⁻μ⁺ from the trace form
    (e⁴/4s²) Tr[(p̸₂ − m_e)γ^μ(p̸₁ + m_e)γ^ν] Tr[(p̸₃ + m_μ)γ_μ(p̸₄ − m_μ)γ_ν],
    with the traces taken numerically. Dimensionless."""
    g = dirac_gamma_matrices()
    one = np.eye(4)
    a = feynman_slash(p2) - m_e * one
    b = feynman_slash(p1) + m_e * one
    c = feynman_slash(p3) + m_mu * one
    d = feynman_slash(p4) - m_mu * one
    le = np.array([[np.trace(a @ g[m] @ b @ g[n]) for n in range(4)] for m in range(4)])
    lm = np.array([[np.trace(c @ g[m] @ d @ g[n]) for n in range(4)] for m in range(4)])
    s = minkowski_dot(p1 + p2, p1 + p2)
    return float(np.real(np.sum(le * (METRIC @ lm @ METRIC)))) * e**4 / (4 * s**2)


def ee_mumu_msq_massless(s, t, u, e=1.0):
    """¼Σ|M|² = 2e⁴(t² + u²)/s² for e⁺e⁻ → μ⁺μ⁻ with all masses neglected.
    Mandelstam variables in GeV²; dimensionless."""
    return 2 * e**4 * (t**2 + u**2) / s**2


def ee_mumu_dcs(sqrt_s, cos_theta, m_mu=0.0, alpha=ALPHA):
    """dσ/dΩ in GeV⁻²/sr for e⁺e⁻ → μ⁺μ⁻ (m_e = 0):
    (α²/4s) β [1 + 4m²/s + (1 − 4m²/s) cos²θ], β = √(1 − 4m²/s)."""
    s = sqrt_s**2
    r = 4 * m_mu**2 / s
    beta = np.sqrt(1 - r)
    return alpha**2 / (4 * s) * beta * (1 + r + (1 - r) * np.asarray(cos_theta) ** 2)


def ee_mumu_sigma(sqrt_s, m_mu=0.0, alpha=ALPHA):
    """Total σ(e⁺e⁻ → μ⁺μ⁻) in GeV⁻² (multiply by GEV2_TO_NB for nb):
    (4πα²/3s) β(3 − β²)/2, which is 4πα²/(3s) for m_μ → 0."""
    s = np.asarray(sqrt_s, dtype=float) ** 2
    beta = np.sqrt(np.clip(1 - 4 * m_mu**2 / s, 0, None))
    return 4 * np.pi * alpha**2 / (3 * s) * beta * (3 - beta**2) / 2


def r_ratio(flavours, n_colours=3):
    """Parton-model R = σ(e⁺e⁻ → hadrons)/σ(e⁺e⁻ → μ⁺μ⁻) = N_c Σ_q Q_q², for a
    string of quark flavours such as "uds". Returned exactly, as a Fraction."""
    return n_colours * sum(QUARK_CHARGES[q] ** 2 for q in flavours)
