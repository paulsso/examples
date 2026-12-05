# --- Chapter 10: Compton, Mott and Bhabha scattering ---------------------------
#  Natural units ħ = c = 1 (GeV) unless a docstring says otherwise; photon
#  energies often as k = ω/m, the energy in units of the electron rest energy.
#  Uses dirac_gamma_matrices, dirac_spinor_u, dirac_spinor_v and dirac_bar from Chapter 7.
R_E_CLASSICAL = sc.physical_constants["classical electron radius"][0]   # m, = α ħ/(m_e c)
LAMBDA_COMPTON = sc.physical_constants["Compton wavelength"][0]         # m, = h/(m_e c)
M_E_GEV = sc.physical_constants["electron mass energy equivalent in MeV"][0] * 1e-3


def thomson_cross_section():
    """σ_T = (8π/3) r_e² in barns (1 b = 10⁻²⁸ m²)."""
    return 8 * np.pi / 3 * R_E_CLASSICAL**2 / 1e-28


def compton_energy_ratio(k, theta):
    """ω'/ω = 1/(1 + k(1 − cos θ)) for a photon of energy k = ω/m scattered
    through theta (rad) off an electron at rest. Dimensionless."""
    return 1.0 / (1.0 + k * (1.0 - np.cos(theta)))


def compton_shift(theta):
    """Wavelength shift λ' − λ = λ_c(1 − cos θ) in metres."""
    return LAMBDA_COMPTON * (1.0 - np.cos(theta))


def klein_nishina_dcs(k, theta):
    """Klein–Nishina dσ/dΩ in units of r_e² per steradian (lab frame):
    ½ P²(P + 1/P − sin²θ), P = ω'/ω. Reduces to ½(1 + cos²θ) as k → 0."""
    p = compton_energy_ratio(k, theta)
    return 0.5 * p**2 * (p + 1 / p - np.sin(theta) ** 2)


def klein_nishina_total(k):
    """Total Klein–Nishina cross section in units of r_e², k = ω/m:
    2π{(1+k)/k³ [2k(1+k)/(1+2k) − ln(1+2k)] + ln(1+2k)/(2k) − (1+3k)/(1+2k)²}.
    Relative rounding error ≈ 10⁻¹⁶/k²; tends to 8π/3 as k → 0."""
    k = np.asarray(k, dtype=float)
    l = np.log1p(2 * k)
    return 2 * np.pi * ((1 + k) / k**3 * (2 * k * (1 + k) / (1 + 2 * k) - l)
                        + l / (2 * k) - (1 + 3 * k) / (1 + 2 * k) ** 2)


def compton_msq_spinors(k, theta, m=1.0, e=1.0):
    """Spin- and polarization-averaged |M|² for γ e⁻ → γ e⁻ in the electron rest
    frame, from explicit spinors and transverse polarization vectors (photon
    energy ω = k m, along +z; scattered into the x–z plane at theta). Both
    diagrams, M = −e² ε'*_ν ε_μ ū'[γ^ν(p̸+k̸+m)γ^μ/(2p·k) + γ^μ(p̸−k̸'+m)γ^ν/(−2p·k')]u.
    Dimensionless."""
    g = dirac_gamma_matrices()
    one = np.eye(4)
    w = k * m
    wp = w * compton_energy_ratio(k, theta)
    n = np.array([np.sin(theta), 0.0, np.cos(theta)])
    p = np.array([m, 0.0, 0.0, 0.0])
    kk = np.array([w, 0.0, 0.0, w])
    kp = np.concatenate([[wp], wp * n])
    pp = p + kk - kp
    pols_in = [np.array([0, 1.0, 0, 0]), np.array([0, 0, 1.0, 0])]
    e1 = np.array([np.cos(theta), 0.0, -np.sin(theta)])
    pols_out = [np.concatenate([[0.0], e1]), np.array([0, 0, 1.0, 0])]
    slash = lambda a: g[0] * a[0] - g[1] * a[1] - g[2] * a[2] - g[3] * a[3]
    d = lambda a, b: a[0] * b[0] - a[1:] @ b[1:]
    prop_s = (slash(p + kk) + m * one) / (2 * d(p, kk))
    prop_u = (slash(p - kp) + m * one) / (-2 * d(p, kp))
    total = 0.0
    for s in (0, 1):
        u = dirac_spinor_u(np.asarray(p)[1:], m, s)
        for sp in (0, 1):
            ub = dirac_bar(dirac_spinor_u(np.asarray(pp)[1:], m, sp))
            for eps in pols_in:
                for epsp in pols_out:
                    a, b = slash(eps), slash(epsp)     # real polarizations: ε* = ε
                    amp = -e**2 * ub @ (b @ prop_s @ a + a @ prop_u @ b) @ u
                    total += abs(amp) ** 2
    return total / 4


def rutherford_dcs(p, theta, Z=1, m=M_E_GEV, alpha=ALPHA):
    """Rutherford cross section with relativistic kinematics, for a spinless
    charge of momentum p (GeV) off a static charge Ze: Z²α²E²/(4p⁴ sin⁴(θ/2)),
    in GeV⁻²/sr."""
    e = np.sqrt(p**2 + m**2)
    return Z**2 * alpha**2 * e**2 / (4 * p**4 * np.sin(theta / 2) ** 4)


def mott_dcs(p, theta, Z=1, m=M_E_GEV, alpha=ALPHA):
    """Mott cross section for an electron of momentum p (GeV) off a static
    charge Ze: Rutherford × (1 − β² sin²(θ/2)), in GeV⁻²/sr."""
    beta2 = p**2 / (p**2 + m**2)
    return rutherford_dcs(p, theta, Z, m, alpha) * (1 - beta2 * np.sin(theta / 2) ** 2)


def mott_spin_factor_spinors(p, theta, m=M_E_GEV):
    """½Σ_spins |ū(p')γ⁰u(p)|² / (4E²) from explicit spinors, for elastic
    scattering of momentum p (GeV) through theta off a static source.
    Dimensionless; the Mott factor 1 − β² sin²(θ/2) in closed form."""
    g0 = dirac_gamma_matrices()[0]
    e = np.sqrt(p**2 + m**2)
    pi = np.array([e, 0.0, 0.0, p])
    pf = np.array([e, p * np.sin(theta), 0.0, p * np.cos(theta)])
    total = sum(abs(dirac_bar(dirac_spinor_u(np.asarray(pf)[1:], m, b)) @ g0 @ dirac_spinor_u(np.asarray(pi)[1:], m, a)) ** 2
                for a in (0, 1) for b in (0, 1))
    return total / 2 / (4 * e**2)


def bhabha_msq_spinors(p1, p2, p3, p4, m=M_E_GEV, e=1.0, relative_sign=-1):
    """¼Σ|M|² for e⁻(p1) e⁺(p2) → e⁻(p3) e⁺(p4) from explicit spinors:
    M = e²{[ū₃γ^μu₁][v̄₂γ_μv₄]/t + relative_sign·[ū₃γ^μv₄][v̄₂γ_μu₁]/s}.
    Fermi statistics fixes relative_sign = −1. Dimensionless."""
    g = dirac_gamma_matrices()
    d = lambda a, b: a[0] * b[0] - a[1:] @ b[1:]
    s, t = d(p1 + p2, p1 + p2), d(p1 - p3, p1 - p3)
    cur = lambda bra, ket: np.array([bra @ g[mu] @ ket for mu in range(4)])
    total = 0.0
    for a in (0, 1):
        u1 = dirac_spinor_u(np.asarray(p1)[1:], m, a)
        for b in (0, 1):
            vb2 = dirac_bar(dirac_spinor_v(np.asarray(p2)[1:], m, b))
            for c in (0, 1):
                ub3 = dirac_bar(dirac_spinor_u(np.asarray(p3)[1:], m, c))
                for dd in (0, 1):
                    v4 = dirac_spinor_v(np.asarray(p4)[1:], m, dd)
                    tch = cur(ub3, u1) @ METRIC @ cur(vb2, v4) / t
                    sch = cur(ub3, v4) @ METRIC @ cur(vb2, u1) / s
                    total += abs(e**2 * (tch + relative_sign * sch)) ** 2
    return total / 4


def bhabha_msq_massless(s, t, u, e=1.0):
    """¼Σ|M|² for Bhabha scattering, masses neglected (GeV² arguments):
    2e⁴[(s² + u²)/t² + 2u²/(st) + (t² + u²)/s²] = t-channel + interference + s-channel."""
    return 2 * e**4 * ((s**2 + u**2) / t**2 + 2 * u**2 / (s * t) + (t**2 + u**2) / s**2)


def bhabha_dcs(sqrt_s, cos_theta, alpha=ALPHA):
    """Bhabha dσ/dΩ in the CM frame, masses neglected, GeV⁻²/sr:
    |M|²/(64π²s) with e² = 4πα."""
    s = sqrt_s**2
    c = np.asarray(cos_theta)
    t, u = -s / 2 * (1 - c), -s / 2 * (1 + c)
    return bhabha_msq_massless(s, t, u, e=np.sqrt(4 * np.pi * alpha)) / (64 * np.pi**2 * s)
