# --- Chapter 10: Asymptotic freedom and running in QCD -----------------------
#  Natural units; energies in GeV. Couplings α_s = g²/4π in the MS-bar scheme.
#  β-function convention: with a = α_s/(4π),
#      da/d ln μ² = −β₀a² − β₁a³ − β₂a⁴ − β₃a⁵,
#  so that at one loop μ dα_s/dμ = −(β₀/2π) α_s².
from scipy import integrate as _ch10_integrate
from scipy.special import zeta as _ch10_zeta

M_Z_GEV = 91.1876                 # Z mass (PDG), GeV
ALPHA_S_MZ = 0.118                # α_s(M_Z), MS-bar, 5 flavours (PDG world average ≈ 0.118)
M_CHARM_GEV = 1.27                # MS-bar m_c(m_c), GeV: the 3 ↔ 4 flavour threshold
M_BOTTOM_GEV = 4.18               # MS-bar m_b(m_b), GeV: the 4 ↔ 5 flavour threshold
M_TOP_GEV = 172.5                 # top pole mass, GeV: the 5 ↔ 6 flavour threshold
M_TAU_GEV = sc.physical_constants["tau mass energy equivalent in MeV"][0] / 1e3
M_MU_GEV = sc.physical_constants["muon mass energy equivalent in MeV"][0] / 1e3
M_E_GEV = sc.physical_constants["electron mass energy equivalent in MeV"][0] / 1e3


def qcd_beta0(n_f, n_c=3):
    """One-loop coefficient β₀ = (11 C_A − 4 T_F n_f)/3 for SU(n_c) with n_f
    Dirac quark flavours in the fundamental (C_A = n_c, T_F = ½);
    β₀ = 11 − 2n_f/3 for QCD. Positive β₀ means asymptotic freedom. Vectorized."""
    return (11 * n_c - 2 * np.asarray(n_f, dtype=float)) / 3


def qcd_beta_coefficients(n_f):
    """(β₀, β₁, β₂, β₃) of QCD (n_c = 3) in the MS-bar scheme, in the
    a = α_s/4π convention above (β₂, β₃: Tarasov–Vladimirov–Zharkov 1980;
    van Ritbergen–Vermaseren–Larin 1997). Dimensionless."""
    z3 = _ch10_zeta(3)
    b0 = 11 - 2 * n_f / 3
    b1 = 102 - 38 * n_f / 3
    b2 = 2857 / 2 - 5033 * n_f / 18 + 325 * n_f**2 / 54
    b3 = (149753 / 6 + 3564 * z3 - (1078361 / 162 + 6508 * z3 / 27) * n_f
          + (50065 / 162 + 6472 * z3 / 81) * n_f**2 + 1093 * n_f**3 / 729)
    return b0, b1, b2, b3


def alpha_s_one_loop(q, alpha_ref, q_ref, n_f):
    """Closed-form one-loop running at fixed n_f:
    1/α_s(Q) = 1/α_s(Q_ref) + (β₀/2π) ln(Q/Q_ref). Q in GeV. Vectorized in q."""
    return 1.0 / (1.0 / alpha_ref + qcd_beta0(n_f) / (2 * np.pi) * np.log(np.asarray(q) / q_ref))


def lambda_qcd_one_loop(alpha, q, n_f):
    """One-loop Λ_QCD (GeV): α_s(Q) = 4π/(β₀ ln(Q²/Λ²)) ⇒ Λ = Q exp(−2π/(β₀ α_s(Q)))."""
    return q * np.exp(-2 * np.pi / (qcd_beta0(n_f) * alpha))


def lambda_qcd_two_loop(alpha, q, n_f):
    """Two-loop Λ_QCD (GeV), defined by the exact two-loop relation
    ln(Q²/Λ²) = 1/(β₀a) + (β₁/β₀²) ln(β₀²a/(β₀ + β₁a)),  a = α_s(Q)/4π,
    whose large-Q expansion is the standard a = 1/(β₀L) − β₁ ln L/(β₀³L²)."""
    b0, b1, _, _ = qcd_beta_coefficients(n_f)
    a = alpha / (4 * np.pi)
    big_l = 1 / (b0 * a) + b1 / b0**2 * np.log(b0**2 * a / (b0 + b1 * a))
    return q * np.exp(-big_l / 2)


def n_flavours(q):
    """Number of active quark flavours at scale Q (GeV), with thresholds at
    m_c(m_c), m_b(m_b) and m_t."""
    return 3 + (q >= M_CHARM_GEV) + (q >= M_BOTTOM_GEV) + (q >= M_TOP_GEV)


def alpha_s_run(q, alpha_ref=ALPHA_S_MZ, q_ref=M_Z_GEV, loops=1):
    """α_s(Q) from α_s(Q_ref) by integrating the 'loops'-loop β function
    (1 ≤ loops ≤ 4) numerically in ln μ², changing n_f at the quark
    thresholds with α_s continuous there (exact at one loop; at higher loops
    the MS-bar matching adds O(α_s³) steps, below 0.1 %). Q in GeV; scalar
    or array."""
    def one(qq):
        edges = [M_CHARM_GEV, M_BOTTOM_GEV, M_TOP_GEV]
        lo, hi = sorted((q_ref, qq))
        pts = [q_ref] + [m for m in (edges if qq > q_ref else edges[::-1]) if lo < m < hi] + [qq]
        a = alpha_ref / (4 * np.pi)
        for start, stop in zip(pts[:-1], pts[1:]):
            nf = n_flavours(np.sqrt(start * stop))
            b = qcd_beta_coefficients(nf)[:loops]

            def rhs(_t, y, b=b):
                return [-sum(bk * y[0] ** (k + 2) for k, bk in enumerate(b))]
            sol = _ch10_integrate.solve_ivp(rhs, (2 * np.log(start), 2 * np.log(stop)), [a],
                                            method="DOP853", rtol=1e-12, atol=1e-15)
            a = sol.y[0, -1]
        return 4 * np.pi * a
    if np.ndim(q) == 0:
        return float(one(float(q)))
    return np.array([one(float(x)) for x in np.ravel(q)]).reshape(np.shape(q))


def qed_inverse_alpha_leptonic(q):
    """One-loop 1/α(Q) of QED with only the three charged leptons running
    (on-shell α(0) = ALPHA, step thresholds at the lepton masses):
    1/α(Q) = 1/α − (2/3π) Σ_ℓ ln(Q/m_ℓ) for Q > m_ℓ. Q in GeV. Vectorized."""
    q = np.asarray(q, dtype=float)
    out = np.full(q.shape, 1 / ALPHA)
    for m in (M_E_GEV, M_MU_GEV, M_TAU_GEV):
        out = out - 2 / (3 * np.pi) * np.log(np.maximum(q / m, 1.0))
    return out
