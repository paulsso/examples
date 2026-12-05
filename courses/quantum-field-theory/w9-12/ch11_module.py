# --- Chapter 11: Radiative corrections, running α and g − 2 --------------------
#  Natural units ħ = c = 1, masses and momenta in GeV. Π̂ denotes the
#  renormalized one-loop vacuum polarization at spacelike q² = −Q² (Π̂(0) = 0).
import math
from scipy import special

M_Z_GEV = 91.1876                       # Z boson mass, GeV (PDG)
LEPTON_MASSES_GEV = {
    "e": sc.physical_constants["electron mass energy equivalent in MeV"][0] * 1e-3,
    "mu": sc.physical_constants["muon mass energy equivalent in MeV"][0] * 1e-3,
    "tau": sc.physical_constants["tau mass energy equivalent in MeV"][0] * 1e-3,
}
# Mass-independent QED coefficients of a_e = Σ C_n (α/π)ⁿ: C₁ = 1/2 (Schwinger 1948),
# C₂ closed form (Petermann 1957, Sommerfield 1957), C₃ (Laporta & Remiddi 1996),
# C₄ (Laporta 2017).
A_E_C3 = 1.181241456587
A_E_C4 = -1.912245764926


def euclidean_bubble_cutoff(cutoff, m):
    """∫ d⁴k_E/(2π)⁴ 1/(k² + m²)² with |k_E| < Λ, closed form
    [ln(1 + Λ²/m²) − Λ²/(Λ² + m²)]/(16π²). Dimensionless (Λ, m in GeV)."""
    x = (np.asarray(cutoff, dtype=float) / m) ** 2
    return (np.log1p(x) - x / (1 + x)) / (16 * np.pi**2)


def _ch11_bubble_integral(z):
    """6∫₀¹ x(1−x) ln(1 + x(1−x) z) dx for z = Q²/m² ≥ 0 (dimensionless):
    closed form for z ≥ 0.1, the convergent power series below."""
    z = np.atleast_1d(np.asarray(z, dtype=float))
    out = np.empty_like(z)
    big = z >= 0.1
    r = 4 / z[big]
    beta = np.sqrt(1 + r)
    out[big] = -5 / 3 + r + (1 - r / 2) * beta * np.log((beta + 1) * (beta + 1) / r)
    zs = z[~big]
    series = np.zeros_like(zs)
    for j in range(1, 12):
        c = math.factorial(j + 1) ** 2 / math.factorial(2 * j + 3)
        series += (-1) ** (j + 1) * zs**j / j * c
    out[~big] = 6 * series
    return out


def vacuum_polarization(q, m, charge=1.0, n_colours=1, alpha=ALPHA):
    """One-loop renormalized vacuum polarization Π̂(−Q²) of a fermion of mass m
    (GeV), electric charge `charge` (units of e) and n_colours colours, at
    spacelike momentum transfer Q = q (GeV). Dimensionless:
    (α/3π) N_c Q_f² [−5/3 + r + (1 − r/2)β ln((β+1)/(β−1))], r = 4m²/Q², β = √(1+r).
    → (α/3π) N_c Q_f² [ln(Q²/m²) − 5/3] for Q ≫ m, (α/15π) N_c Q_f² Q²/m² for Q ≪ m."""
    z = (np.asarray(q, dtype=float) / m) ** 2
    res = alpha / (3 * np.pi) * n_colours * charge**2 * _ch11_bubble_integral(z)
    return res if np.ndim(q) else float(res[0])


def vacuum_polarization_leading_log(q, m, charge=1.0, n_colours=1, alpha=ALPHA):
    """Leading-log Π̂(−Q²) ≈ (α/3π) N_c Q_f² ln(Q²/m²). Dimensionless."""
    return alpha / (3 * np.pi) * n_colours * charge**2 * np.log((np.asarray(q, dtype=float) / m) ** 2)


def alpha_running(q, fermions=None, leading_log=True, alpha=ALPHA):
    """Effective coupling α(Q²) = α/(1 − Σ_f Π̂_f(−Q²)) at spacelike Q = q (GeV).
    `fermions` is a list of (mass GeV, charge, colours); default the three
    charged leptons. leading_log=True uses (α/3π) N_c Q_f² ln(Q²/m_f²)."""
    if fermions is None:
        fermions = [(mass, -1.0, 1) for mass in LEPTON_MASSES_GEV.values()]
    pol = vacuum_polarization_leading_log if leading_log else vacuum_polarization
    total = sum(pol(q, mf, qf, nc, alpha) for mf, qf, nc in fermions)
    return alpha / (1 - total)


def electron_anomaly_c2():
    """C₂ = 197/144 + π²/12 − (π²/2) ln 2 + (3/4) ζ(3) = −0.328478966, the
    two-loop coefficient of (α/π)² in a_e. Dimensionless."""
    return 197 / 144 + np.pi**2 / 12 - np.pi**2 / 2 * np.log(2) + 0.75 * special.zeta(3)


def electron_anomaly_qed(order, alpha=ALPHA):
    """Mass-independent QED part of a_e = (g − 2)/2 through (α/π)^order,
    order = 1…4. Order 1 is Schwinger's α/2π. Dimensionless."""
    coeffs = [0.5, electron_anomaly_c2(), A_E_C3, A_E_C4]
    x = alpha / np.pi
    return sum(c * x ** (n + 1) for n, c in enumerate(coeffs[:order]))


def electron_anomaly_heavy_vp(m_heavy, alpha=ALPHA):
    """Leading contribution to a_e of a heavy-lepton (mass m_heavy, GeV)
    vacuum-polarization loop inside the one-loop vertex, (1/45)(m_e/M)² (α/π)²
    valid for M ≫ m_e. Dimensionless."""
    return (LEPTON_MASSES_GEV["e"] / m_heavy) ** 2 / 45 * (alpha / np.pi) ** 2


def isr_radiator(sqrt_s, m=None, alpha=ALPHA):
    """Soft-photon radiator β = (2α/π)[ln(s/m²) − 1] of an e⁺e⁻ (or ff̄) initial
    state at CM energy sqrt_s (GeV): the soft-photon spectrum is dP ≈ β dω/ω,
    so β is the emission probability per unit of ln ω. Dimensionless."""
    m = LEPTON_MASSES_GEV["e"] if m is None else m
    return 2 * alpha / np.pi * (np.log(sqrt_s**2 / m**2) - 1)
