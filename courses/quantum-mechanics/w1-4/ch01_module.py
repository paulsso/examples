# --- Chapter 1: blackbody radiation, photons, de Broglie waves ---------------
# SI units throughout (frequencies in Hz, wavelengths in m, temperatures in K),
# except where a name says _ev (electronvolts).
from scipy import integrate, optimize


def planck_radiance_nu(nu, temperature):
    """Planck's spectral radiance B_ν(T) = (2hν³/c²) / (e^{hν/kT} − 1),
    in W m⁻² sr⁻¹ Hz⁻¹. ν in Hz, T in K; vectorized over ν."""
    nu = np.asarray(nu, dtype=float)
    x = H_PLANCK * nu / (K_B * temperature)
    return 2 * H_PLANCK * nu**3 / C_LIGHT**2 / np.expm1(x)


def rayleigh_jeans_radiance_nu(nu, temperature):
    """Classical (equipartition) radiance B_ν = 2ν²kT/c², in W m⁻² sr⁻¹ Hz⁻¹.
    The hν ≪ kT limit of planck_radiance_nu; it grows without bound as ν²."""
    nu = np.asarray(nu, dtype=float)
    return 2 * nu**2 * K_B * temperature / C_LIGHT**2


def planck_radiance_lambda(wavelength, temperature):
    """Planck's spectral radiance per unit wavelength,
    B_λ(T) = (2hc²/λ⁵) / (e^{hc/λkT} − 1), in W m⁻² sr⁻¹ m⁻¹. λ in m, T in K."""
    lam = np.asarray(wavelength, dtype=float)
    x = H_PLANCK * C_LIGHT / (lam * K_B * temperature)
    return 2 * H_PLANCK * C_LIGHT**2 / lam**5 / np.expm1(x)


def wien_peak_x(power=5):
    """Root x > 0 of x = power·(1 − e^{−x}) (dimensionless x = hc/(λkT) or hν/kT).
    power=5 locates the peak of B_λ (x = 4.965…), power=3 that of B_ν (2.821…)."""
    return optimize.brentq(lambda x: x - power * (1 - np.exp(-x)), 0.5, 20.0, xtol=1e-15)


def wien_displacement_constant():
    """Wien's constant b = λ_max·T = hc/(x k_B), x = 4.965…, in m K."""
    return H_PLANCK * C_LIGHT / (wien_peak_x(5) * K_B)


def planck_integral():
    """∫₀^∞ x³/(eˣ − 1) dx by adaptive quadrature (dimensionless; exactly π⁴/15)."""
    value, _ = integrate.quad(lambda x: x**3 * np.exp(-x) / -np.expm1(-x) if x > 0 else 0.0,
                              0.0, np.inf, epsabs=1e-13, epsrel=1e-13)
    return value


def stefan_boltzmann_from_planck():
    """σ = 2π k⁴ I / (h³c²) with I = ∫x³/(eˣ−1)dx computed numerically,
    in W m⁻² K⁻⁴ (total emitted flux σT⁴ = π ∫B_ν dν)."""
    return 2 * np.pi * K_B**4 * planck_integral() / (H_PLANCK**3 * C_LIGHT**2)


def photon_energy_ev(wavelength):
    """Photon energy E = hc/λ in eV, λ in m. Vectorized."""
    return H_PLANCK * C_LIGHT / (np.asarray(wavelength, dtype=float) * EV)


def stopping_voltage(wavelength, work_function_ev):
    """Einstein's photoelectric law: eV_s = hc/λ − φ. Returns V_s in volts
    (0 below threshold). λ in m, φ in eV. Vectorized over λ."""
    return np.maximum(photon_energy_ev(wavelength) - work_function_ev, 0.0)


def de_broglie_wavelength(kinetic_energy_ev, mass=M_E, relativistic=False):
    """de Broglie wavelength λ = h/p in m for a particle of the given kinetic
    energy (eV) and mass (kg). Non-relativistic p = √(2mK) by default;
    relativistic=True uses p c = √(K² + 2K mc²)."""
    k = np.asarray(kinetic_energy_ev, dtype=float) * EV
    if relativistic:
        p = np.sqrt(k**2 + 2 * k * mass * C_LIGHT**2) / C_LIGHT
    else:
        p = np.sqrt(2 * mass * k)
    return H_PLANCK / p


def double_slit_intensity(y, wavelength, slit_separation, screen_distance, slit_width=0.0):
    """Fraunhofer two-slit intensity on a screen, normalized to 1 at y = 0:
    cos²(π d sinθ/λ) · sinc²(π w sinθ/λ), sinθ = y/√(y² + L²).
    All lengths in m; vectorized over the screen coordinate y."""
    y = np.asarray(y, dtype=float)
    s = y / np.hypot(y, screen_distance)
    envelope = np.sinc(slit_width * s / wavelength) ** 2   # np.sinc(u) = sin(πu)/(πu)
    return np.cos(np.pi * slit_separation * s / wavelength) ** 2 * envelope


def fringe_spacing(wavelength, slit_separation, screen_distance):
    """Small-angle bright-fringe spacing Δy = λL/d, in m."""
    return wavelength * screen_distance / slit_separation
