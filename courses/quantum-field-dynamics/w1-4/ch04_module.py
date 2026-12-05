# --- Chapter 4: Loops, divergences and regularization ------------------------
from scipy import integrate as _ch4_integrate
from scipy import special as _ch4_special


def coupling_mass_dimension(dim, field_power):
    """Mass dimension of the coupling g of g φⁿ/n! in d spacetime dimensions
    (natural units ħ = c = 1, [φ] = (d − 2)/2): [g] = d − n(d − 2)/2.
    Renormalizable by power counting iff [g] ≥ 0. Vectorized."""
    return np.asarray(dim) - np.asarray(field_power) * (np.asarray(dim) - 2) / 2


def superficial_degree(dim, external, vertices, field_power=4):
    """Superficial degree of divergence of a φⁿ diagram with E external legs
    and V vertices in d dimensions: D = d − (d − 2)E/2 − [g]V, with
    [g] = coupling_mass_dimension(d, n). For φ⁴: D = d − (d−2)E/2 + (d−4)V."""
    return dim - (dim - 2) * external / 2 - coupling_mass_dimension(dim, field_power) * vertices


def loop_integral_dimreg(dim, power, delta):
    """The Euclidean one-loop master integral in d dimensions (natural units):
        ∫ d^dk/(2π)^d 1/(k² + Δ)ⁿ = Γ(n − d/2) / ((4π)^{d/2} Γ(n)) Δ^{d/2 − n},
    analytic in d; it has poles where n − d/2 = 0, −1, … (e.g. n = 2, d = 4).
    Δ in mass², result in mass^{d − 2n}. Vectorized in dim and delta."""
    dim = np.asarray(dim, dtype=float)
    return (_ch4_special.gamma(power - dim / 2) / ((4 * np.pi) ** (dim / 2) * _ch4_special.gamma(power))
            * np.asarray(delta, dtype=float) ** (dim / 2 - power))


def loop_integral_radial(dim, power, delta, cutoff=np.inf, numerator=0):
    """The same integral by direct radial quadrature, for any real d > 0:
        S_d/(2π)^d ∫₀^Λ dk k^{d−1} k^{2·numerator} / (k² + Δ)ⁿ,
    S_d = 2π^{d/2}/Γ(d/2) the area of the unit sphere in d dimensions.
    Λ = cutoff (∞ when it converges). Natural units; Δ in mass²."""
    sphere = 2 * np.pi ** (dim / 2) / _ch4_special.gamma(dim / 2)
    f = lambda k: k ** (dim - 1 + 2 * numerator) / (k * k + delta) ** power
    if np.isinf(cutoff):
        val = _ch4_integrate.quad(f, 0, np.inf, epsabs=0, epsrel=1e-12, limit=400)[0]
    else:
        val = _ch4_integrate.quad(f, 0, cutoff, epsabs=0, epsrel=1e-12, limit=400)[0]
    return float(sphere / (2 * np.pi) ** dim * val)


def bubble_cutoff(cutoff, mass):
    """One-loop φ⁴ bubble at zero external momentum with a hard Euclidean
    cutoff |k| < Λ in d = 4 (dimensionless; natural units):
        ∫^Λ d⁴k/(2π)⁴ 1/(k² + m²)² = [ln(1 + Λ²/m²) − Λ²/(Λ² + m²)] / (16π²)."""
    r = (np.asarray(cutoff, dtype=float) / mass) ** 2
    return (np.log1p(r) - r / (1 + r)) / (16 * np.pi**2)


def bubble_msbar(p2, mass2, mu2):
    """The MS-bar-subtracted one-loop bubble in d = 4 at Euclidean external
    momentum p² ≥ 0 (dimensionless; p², m², μ² in mass²), as a Feynman-
    parameter integral done by quadrature:
        B(p²) = (1/16π²) ∫₀¹ dx ln(μ² / (m² + x(1−x)p²))."""
    f = lambda x: np.log(mu2 / (mass2 + x * (1 - x) * p2))
    return float(_ch4_integrate.quad(f, 0.0, 1.0, epsabs=0, epsrel=1e-13)[0] / (16 * np.pi**2))


def feynman_parameter_integral(a, b):
    """∫₀¹ dx 1/[x a + (1 − x) b]², which Feynman's identity says equals
    1/(ab) for a, b > 0. By quadrature."""
    return float(_ch4_integrate.quad(lambda x: 1.0 / (x * a + (1 - x) * b) ** 2, 0, 1,
                                     epsabs=0, epsrel=1e-13)[0])


def vacuum_polarization_zero(dim, mass, cutoff=np.inf):
    """The combination that the QED Ward identity forces to vanish (the photon
    mass term of the one-loop vacuum polarization at q = 0 is ∝ e²δ_μν P):
        P = ∫ d^dk/(2π)^d [ (2/d) k²/(k² + m²)² − 1/(k² + m²) ].
    Radial quadrature (natural units; result in mass^{d−2}). Converges without
    a cutoff only for d < 2, where it is 0 for every d; with a 4D cutoff it
    is −Λ⁴/(32π²(Λ² + m²)) ≠ 0."""
    return (2 / dim) * loop_integral_radial(dim, 2, mass**2, cutoff, numerator=1) \
        - loop_integral_radial(dim, 1, mass**2, cutoff)


G_FERMI_GEV2 = sc.physical_constants["Fermi coupling constant"][0]   # GeV⁻² (CODATA 2022)
