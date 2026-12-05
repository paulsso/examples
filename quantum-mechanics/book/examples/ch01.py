"""ch01.py - worked examples of Chapter 1, "Why Quantum: Planck, Photons and
de Broglie Waves".

Every number quoted in book/01-planck-and-photons.md is printed here and
checked against an independent value: a closed form, a second method (a
direct sum, a lattice count, a Monte Carlo average, a numerical maximum), or
a CODATA constant from scipy.constants.

Units: SI throughout (Hz, m, K, W), with energies of photons and particles
in eV where a name or a label says so, as in qm.py's Chapter 1 functions.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qm

from scipy import constants as sc
from scipy import integrate, optimize
from scipy.special import gammainc, lambertw

H, C, KB, E, ME = sc.h, sc.c, sc.k, sc.e, sc.m_e
HBAR = sc.hbar
HC_EV_NM = H * C / E * 1e9                                   # 1239.84198 eV nm
MC2_EV = sc.physical_constants["electron mass energy equivalent in MeV"][0] * 1e6
MNC2_EV = sc.physical_constants["neutron mass energy equivalent in MeV"][0] * 1e6
AMU = sc.physical_constants["atomic mass constant"][0]
T_SUN = 5772.0                                               # K, IAU nominal effective temperature


def x_of(nu, t):
    return H * nu / (KB * t)


def nu_of(x, t):
    return x * KB * t / H


def lam_thermal(m, t):
    """Thermal de Broglie wavelength h/sqrt(2 pi m k_B T), in m."""
    return H / math.sqrt(2 * math.pi * m * KB * t)


def lattice_count(radius):
    """Number of integer points n in Z^3 with |n| <= radius, by summing over
    (nx, ny) the count 2 floor(sqrt(R^2 - nx^2 - ny^2)) + 1 of allowed nz."""
    r = int(math.floor(radius))
    n = np.arange(-r, r + 1, dtype=np.int64)
    s = n[:, None] ** 2 + n[None, :] ** 2
    rem = radius * radius - s
    ok = rem >= 0
    return int(np.sum(2 * np.floor(np.sqrt(rem[ok])) + 1))


# ============================================================================
#  1.1 Blackbody radiation
# ============================================================================

example("1.1", "Counting the modes of a cavity")
print("  lattice points |n| <= R in Z^3 against the sphere volume (4 pi/3) R^3")
for radius in (10, 20, 40, 80):
    count = lattice_count(radius)
    vol = 4 * math.pi / 3 * radius**3
    print(f"  R = {radius:3d}: count {count:8d}   (4 pi/3) R^3 = {vol:10.1f}   ratio {count / vol:.5f}")
    CHECK(abs(count / vol - 1) < 1.5 / radius, "lattice count -> sphere volume at R = %d", radius)
# A 1 mm cube, periodic walls: k = 2 pi n / L, nu = c|n|/L. Modes between 500 and 501 THz.
L_box, nu1, nu2 = 1e-3, 500e12, 501e12
shell = lattice_count(L_box * nu2 / C) - lattice_count(L_box * nu1 / C)
modes_counted = 2 * shell
nu_mid = 0.5 * (nu1 + nu2)
modes_formula = 8 * math.pi * nu_mid**2 / C**3 * L_box**3 * (nu2 - nu1)
print(f"  1 mm cube, 500-501 THz: counted {modes_counted} modes; 8 pi nu^2 V dnu/c^3 = {modes_formula:.0f}")
CHECK_CLOSE(modes_counted / modes_formula, 1.0, 2e-3, "shell count vs g(nu) V dnu")
g500 = 8 * math.pi * 500e12**2 / C**3
print(f"  g(500 THz) = 8 pi nu^2/c^3 = {g500:.4e} modes per m^3 per Hz")
CHECK_CLOSE(g500, 8 * math.pi * 2.5e29 / 299792458.0**3, 1e-12, "g(500 THz) by hand")

example("1.2", "Equipartition for a classical oscillator")
rng = np.random.default_rng(2024)
nsamp = 1_000_000
q = rng.standard_normal(nsamp)          # units m = omega = k_B T = 1: Boltzmann weight e^{-(p^2+q^2)/2}
p = rng.standard_normal(nsamp)
energy = 0.5 * (p**2 + q**2)
mean_e = float(energy.mean())
frac3 = float(np.mean(energy > 3.0))
print(f"  {nsamp} oscillators sampled from the Boltzmann weight (k_B T = 1)")
print(f"  mean energy {mean_e:.4f} (equipartition: 1)   fraction with E > 3 k_B T: {frac3:.4f} (e^-3 = {math.exp(-3):.4f})")
CHECK(abs(mean_e - 1.0) < 5.0 / math.sqrt(nsamp), "Monte Carlo mean energy %.5f vs k_B T", mean_e)
CHECK(abs(frac3 - math.exp(-3)) < 5.0 * math.sqrt(math.exp(-3) / nsamp), "tail fraction vs e^-3")
num, _ = integrate.quad(lambda e: e * math.exp(-e), 0, np.inf)
den, _ = integrate.quad(lambda e: math.exp(-e), 0, np.inf)
print(f"  quadrature: int E e^-E dE / int e^-E dE = {num / den:.10f}")
CHECK_CLOSE(num / den, 1.0, 1e-10, "quadrature <E> = k_B T")
kt300 = KB * 300 / E * 1e3
ktsun = KB * T_SUN / E
print(f"  k_B T at 300 K = {kt300:.3f} meV; at 5772 K = {ktsun:.4f} eV")
CHECK_CLOSE(kt300, 300 / 11604.518 * 1e3, 1e-5, "k_B T(300 K) in meV via 1 eV = 11604.518 K")

example("1.3", "Rayleigh-Jeans in a room-temperature cavity")
T = 300.0
a_rad = 4 * sc.Stefan_Boltzmann / C
u_planck = a_rad * T**4
print(f"  T = 300 K; Planck's total energy density a T^4 = {u_planck:.4e} J/m^3")
CHECK_CLOSE(u_planck, 4 * 5.670374419e-8 / 299792458.0 * 300.0**4, 1e-9, "a T^4 from sigma")
for nuc in (1e12, 1e13, 1e14, 1e15):
    closed = 8 * math.pi * KB * T * nuc**3 / (3 * C**3)
    quad_u, _ = integrate.quad(lambda f: 4 * math.pi / C * float(qm.rayleigh_jeans_radiance_nu(f, T)), 0, nuc,
                               epsrel=1e-12)
    print(f"  RJ energy below {nuc / 1e12:6.0f} THz: {closed:.4e} J/m^3 = {closed / u_planck:10.4g} x Planck total")
    CHECK_CLOSE(quad_u / closed, 1.0, 1e-9, "RJ energy below nu_c: quadrature vs 8 pi k T nu^3/(3 c^3)")

# ----------------------------------------------------------------------------

example("1.4", "Planck's mean energy by direct summation")
print("     x    sum_n n x e^{-nx}/sum_n e^{-nx}   x/(e^x - 1)    <n> = 1/(e^x - 1)")
for xv in (0.01, 1.0, 10.0):
    n = np.arange(0, 20000)
    w = np.exp(-n * xv)
    direct = float(np.sum(n * xv * w) / np.sum(w))          # <E>/(k_B T)
    closed = xv / math.expm1(xv)
    print(f"  {xv:5g}   {direct:.8f}                      {closed:.8f}     {1 / math.expm1(xv):.6g}")
    CHECK_CLOSE(direct, closed, 1e-12, "direct Boltzmann sum vs x/(e^x - 1)")
CHECK_CLOSE(1 / math.expm1(0.01), 99.50083, 1e-6, "<n> at x = 0.01")

example("1.5", "Planck against Rayleigh-Jeans at the Sun's temperature")
xs = np.array([0.01, 1.0, 10.0])
ratio = qm.rayleigh_jeans_radiance_nu(nu_of(xs, T_SUN), T_SUN) / qm.planck_radiance_nu(nu_of(xs, T_SUN), T_SUN)
print(f"  Rayleigh-Jeans/Planck at h nu/kT = 0.01, 1, 10: {ratio[0]:.5f}, {ratio[1]:.5f}, {ratio[2]:.1f}")
CHECK(np.allclose(ratio, np.expm1(xs) / xs, rtol=1e-12), "RJ/Planck = (e^x - 1)/x")
CHECK_CLOSE(ratio[1], math.e - 1, 1e-12, "ratio at x = 1 is e - 1")
wien_tail = 10.0 * math.exp(-10.0) / (10.0 / math.expm1(10.0))
print(f"  x = 10: Wien tail x e^-x over x/(e^x - 1) = {wien_tail:.7f} (1 - e^-10 = {1 - math.exp(-10):.7f})")
CHECK_CLOSE(wien_tail, 1 - math.exp(-10), 1e-14, "Wien tail ratio is 1 - e^-x")

example("1.6", "Where the classical energy overshoots")
total = qm.planck_integral()
x_cross = optimize.brentq(lambda X: X**3 / 3 - total, 0.1, 10.0, xtol=1e-14)
x_peak_nu = qm.wien_peak_x(3)
below, _ = integrate.quad(lambda x: x**3 / math.expm1(x), 0, x_cross, epsabs=1e-14)
print(f"  RJ energy up to h nu/kT = X exceeds Planck's total once X > {x_cross:.4f}")
print(f"  peak of B_nu at x = {x_peak_nu:.6f}; Planck's own share below X = {x_cross:.4f}: {below / total:.4f}")
print(f"  RJ energy below x = 10: {1000 / 3:.1f}, Planck's total: {total:.4f} (ratio {1000 / 3 / total:.1f})")
CHECK_CLOSE(x_cross, (3 * math.pi**4 / 15) ** (1 / 3), 1e-12, "crossing X vs (3 pi^4/15)^(1/3)")
CHECK(x_cross < x_peak_nu, "crossing lies below the B_nu peak")
# independent: series sum_n int_0^X x^3 e^{-nx} dx, via the incomplete gamma
kk = np.arange(1, 200001, dtype=float)
series = float(np.sum(6 / kk**4 * gammainc(4, kk * x_cross)))
CHECK_CLOSE(below, series, 1e-12, "share below X: quadrature vs incomplete-gamma series")

# ----------------------------------------------------------------------------

example("1.7", "Two densities, one spectrum")
lam = 500e-9
b_lam = float(qm.planck_radiance_lambda(lam, T_SUN))
b_nu = float(qm.planck_radiance_nu(C / lam, T_SUN))
print(f"  T = 5772 K, lambda = 500 nm: B_lambda = {b_lam:.5e} W m^-2 sr^-1 m^-1")
print(f"  B_nu(c/lambda) = {b_nu:.5e} W m^-2 sr^-1 Hz^-1; B_nu c/lambda^2 = {b_nu * C / lam**2:.5e}")
CHECK_CLOSE(b_lam / (b_nu * C / lam**2), 1.0, 1e-13, "B_lambda = B_nu |d nu/d lambda|")
band_l, _ = integrate.quad(lambda l: float(qm.planck_radiance_lambda(l, T_SUN)), 400e-9, 700e-9, epsrel=1e-12)
band_n, _ = integrate.quad(lambda f: float(qm.planck_radiance_nu(f, T_SUN)), C / 700e-9, C / 400e-9, epsrel=1e-12)
frac_vis = math.pi * band_l / (sc.Stefan_Boltzmann * T_SUN**4)
print(f"  400-700 nm: int B_lambda d lambda = {band_l:.5e}, int B_nu d nu = {band_n:.5e} W m^-2 sr^-1")
print(f"  share of the total flux sigma T^4 in 400-700 nm: {frac_vis:.4f}")
CHECK_CLOSE(band_l / band_n, 1.0, 1e-10, "band power the same in either variable")
# independent: the share through the series for the incomplete integral in x
x1, x2 = H * C / (700e-9 * KB * T_SUN), H * C / (400e-9 * KB * T_SUN)
share = sum(6 / k**4 * (gammainc(4, k * x2) - gammainc(4, k * x1)) for k in range(1, 300)) / (math.pi**4 / 15)
CHECK_CLOSE(frac_vis, share, 1e-10, "visible share vs series")

example("1.8", "Wien's root and the displacement law")
x5 = qm.wien_peak_x(5)
b = qm.wien_displacement_constant()
print(f"  peak of B_lambda: x = 5(1 - e^-x)  ->  x = {x5:.10f}")
print(f"  Wien constant b = hc/(x k_B) = {b * 1e3:.7f} mm K")
CHECK_CLOSE(x5, 5 + lambertw(-5 * math.exp(-5)).real, 1e-12, "Wien x vs 5 + W0(-5 e^-5)")
CHECK_CLOSE(b, sc.physical_constants["Wien wavelength displacement law constant"][0], 1e-15, "b vs CODATA")
for name, t in (("cosmic background", 2.725), ("human skin", 306.0), ("lamp filament", 2800.0), ("Sun", T_SUN)):
    lmax = b / t
    res = optimize.minimize_scalar(lambda l: -float(qm.planck_radiance_lambda(l * lmax, t)),
                                   bracket=(0.8, 1.0, 1.25), tol=1e-10)
    print(f"  {name:17s} T = {t:>6g} K: lambda_max = b/T = {lmax * 1e6:10.4f} um")
    CHECK_CLOSE(res.x, 1.0, 1e-6, "numerical maximum of B_lambda at b/T")

example("1.9", "The Stefan-Boltzmann constant and the Sun")
integral = qm.planck_integral()
sigma = qm.stefan_boltzmann_from_planck()
print(f"  integral x^3/(e^x - 1) = {integral:.12f}   (pi^4/15 = {math.pi**4 / 15:.12f})")
print(f"  sigma = 2 pi k^4 I/(h^3 c^2) = {sigma:.6e} W m^-2 K^-4")
CHECK_CLOSE(integral, math.pi**4 / 15, 1e-11, "quadrature vs pi^4/15")
CHECK_CLOSE(sigma / sc.Stefan_Boltzmann, 1.0, 1e-11, "sigma vs CODATA")
flux = sigma * T_SUN**4
r_sun = 6.957e8
lum = 4 * math.pi * r_sun**2 * flux
print(f"  Sun: sigma T^4 = {flux:.4e} W/m^2; 4 pi R^2 sigma T^4 with R = 6.957e8 m: {lum:.4e} W")
CHECK_CLOSE(lum, 3.828e26, 2e-4, "solar luminosity vs IAU nominal 3.828e26 W")
nu_all = np.linspace(1e9, 6e15, 600001)
flux_trap = math.pi * integrate.trapezoid(qm.planck_radiance_nu(nu_all, T_SUN), nu_all)
CHECK_CLOSE(flux_trap / flux, 1.0, 1e-6, "pi * trapezoid of B_nu vs sigma T^4")

# ============================================================================
#  1.2 Photons
# ============================================================================

example("1.10", "How long would a wave take to free an electron?")
phi = 2.28
intensity, area = 1e-3, 1e-19
t_wait = phi * E / (intensity * area)
print(f"  work function 2.28 eV = {phi * E:.4e} J; intensity 1 mW/m^2 on an area 1e-19 m^2")
print(f"  power collected {intensity * area:.1e} W; time to gather 2.28 eV: {t_wait:.0f} s = {t_wait / 60:.0f} min")
CHECK_CLOSE(t_wait, 2.28 * 1.602176634e-19 / 1e-22, 1e-9, "accumulation time by hand")

example("1.11", "Stopping voltages for a work function of 2.28 eV")
e400 = float(qm.photon_energy_ev(400e-9))
vs = qm.stopping_voltage(np.array([400e-9, 250e-9, 550e-9]), phi)
lam_th = H * C / (phi * E)
print(f"  hc = {HC_EV_NM:.5f} eV nm; 400 nm photon: {e400:.4f} eV")
print(f"  work function 2.28 eV: V_s(400 nm) = {vs[0]:.4f} V, V_s(250 nm) = {vs[1]:.4f} V,"
      f" V_s(550 nm) = {vs[2]:.1f} V (threshold {lam_th * 1e9:.1f} nm)")
CHECK_CLOSE(HC_EV_NM, 1239.84198, 1e-5, "hc in eV nm")
CHECK_CLOSE(vs[0], 1239.84198 / 400 - 2.28, 1e-7, "V_s(400 nm) by hand")
CHECK_CLOSE(vs[1], 1239.84198 / 250 - 2.28, 1e-7, "V_s(250 nm) by hand")
CHECK(vs[2] == 0.0 and lam_th < 550e-9, "no emission below threshold")
CHECK_CLOSE(lam_th * 1e9, 1239.84198 / 2.28, 1e-6, "threshold hc/phi")

example("1.12", "Millikan's line: h from the stopping voltages")
lams = np.array([200, 250, 300, 350, 400, 450, 500]) * 1e-9
nus = C / lams
noise = 0.005                                                  # V, rms
rng = np.random.default_rng(1916)
print("  7 wavelengths 200-500 nm, stopping voltages with 5 mV rms noise; straight-line fit V_s = a nu + c")
print("  phi (eV)   points   fitted h = e a (J s)   h/e (V s)      phi = -e c (eV)")
for phi_m in (2.28, 3.00):
    v_true = qm.stopping_voltage(lams, phi_m)
    on = v_true > 0
    v_meas = v_true + noise * rng.standard_normal(lams.size)
    f15 = nus[on] / 1e15                                       # PHz: keeps the fit well scaled
    slope, icept = np.polyfit(f15, v_meas[on], 1)
    slope /= 1e15
    se = noise / math.sqrt(np.sum((nus[on] - nus[on].mean()) ** 2))   # standard error of the slope
    print(f"  {phi_m:8.2f}   {on.sum():6d}   {slope * E:.4e}             {slope:.4e}     {-icept:.3f}")
    CHECK(abs(slope - H / E) < 4 * se, "fitted h/e within 4 standard errors (phi = %.2f)", phi_m)
    CHECK(abs(-icept - phi_m) < 0.05, "intercept recovers the work function")
    exact_slope = np.polyfit(f15, v_true[on], 1)[0] / 1e15
    CHECK_CLOSE(exact_slope * E / H, 1.0, 1e-10, "noise-free slope is exactly h/e")
print(f"  exact: h = {H:.4e} J s, h/e = {H / E:.4e} V s; standard error of the last slope {se / (H / E) * 100:.1f}%")

# ----------------------------------------------------------------------------

example("1.13", "Photon energies across the spectrum")
kt_room = KB * 300 / E
print("  source                     wavelength       E = hc/lambda      h nu/(k_B T), 300 K")
for name, lam_m in (("FM radio, 100 MHz", C / 100e6), ("microwave oven, 2.45 GHz", C / 2.45e9),
                    ("CO2 laser", 10.6e-6), ("HeNe laser", 632.8e-9), ("violet", 400e-9),
                    ("UV lamp", 250e-9), ("Cu K-alpha X-ray", 0.15406e-9)):
    ev = float(qm.photon_energy_ev(lam_m))
    print(f"  {name:25s}  {lam_m:10.4e} m     {ev:10.4e} eV      {ev / kt_room:9.3e}")
    CHECK_CLOSE(ev, HC_EV_NM / (lam_m * 1e9), 1e-12, "E = hc/lambda in eV nm")
CHECK_CLOSE(float(qm.photon_energy_ev(0.15406e-9)), 8047.8, 2e-5, "Cu K-alpha near 8.05 keV")

example("1.14", "Counting photons in a beam")
for power in (1e-3, 1e-15):
    rate = power / (H * C / 632.8e-9)
    print(f"  HeNe 632.8 nm, P = {power:.0e} W: {rate:.4e} photons/s; mean spacing c/rate = {C / rate:.3e} m")
    CHECK_CLOSE(rate, power * 632.8e-9 / (6.62607015e-34 * 299792458.0), 1e-9, "photon rate by hand")
CHECK_CLOSE(C / (1e-15 / (H * C / 632.8e-9)), 9.41e4, 1e-3, "spacing of photons at 1 fW")

example("1.15", "Photon momentum, radiation pressure and the Compton wavelength")
p_ph = H / 632.8e-9
print(f"  632.8 nm photon: p = h/lambda = {p_ph:.4e} kg m/s;  E/c = {float(qm.photon_energy_ev(632.8e-9)) * E / C:.4e}")
CHECK_CLOSE(p_ph / (float(qm.photon_energy_ev(632.8e-9)) * E / C), 1.0, 1e-13, "p = E/c")
print(f"  1 W beam: force when absorbed P/c = {1 / C:.4e} N, when reflected 2P/c = {2 / C:.4e} N")
lam_c = H / (ME * C)
print(f"  electron Compton wavelength h/(m_e c) = {lam_c * 1e12:.7f} pm")
CHECK_CLOSE(lam_c, sc.physical_constants["Compton wavelength"][0], 1e-20, "Compton wavelength vs CODATA")
shift90 = lam_c * (1 - math.cos(math.pi / 2))
print(f"  Compton shift at 90 deg on Cu K-alpha (0.15406 nm): {shift90 * 1e12:.4f} pm = {shift90 / 0.15406e-9 * 100:.2f}%")
CHECK_CLOSE(shift90 / 0.15406e-9 * 100, 1.575, 1e-3, "relative Compton shift at 90 deg")

# ============================================================================
#  1.3 Matter waves
# ============================================================================

example("1.16", "A baseball, a dust grain and an electron")
lam_ball = H / (0.145 * 40.0)
lam_dust = H / (1e-15 * 1e-3)
lam100 = float(qm.de_broglie_wavelength(100.0))
print(f"  baseball 0.145 kg at 40 m/s:      lambda = {lam_ball:.3e} m")
print(f"  dust grain 1e-15 kg at 1 mm/s:    lambda = {lam_dust:.3e} m")
print(f"  electron at 100 eV:               lambda = {lam100:.4e} m = {lam100 * 1e9:.7f} nm")
CHECK_CLOSE(lam_ball * 1e34, 6.62607015 / 5.8, 1e-9, "baseball wavelength")
CHECK_CLOSE(lam100 * 1e9, HC_EV_NM / math.sqrt(2 * MC2_EV * 100.0), 1e-9, "lambda(100 eV) vs hc/sqrt(2 mc^2 K)")

example("1.17", "The electron's wavelength in practical units")
const = H / math.sqrt(2 * ME * E) * 1e9
print(f"  lambda = h/sqrt(2 m e V) = {const:.7f} nm / sqrt(K/eV)")
CHECK_CLOSE(const, HC_EV_NM / math.sqrt(2 * MC2_EV), 1e-9, "1.2264 constant via hc and mc^2")
for k_ev in (1.0, 10.0, 54.0, 100.0, 1000.0):
    lam_k = float(qm.de_broglie_wavelength(k_ev)) * 1e9
    print(f"  K = {k_ev:6.0f} eV: lambda = {lam_k:.4f} nm")
    CHECK_CLOSE(lam_k, const / math.sqrt(k_ev), 1e-12, "lambda = 1.2264/sqrt(K)")

example("1.18", "When the electron is fast")
lam100r = float(qm.de_broglie_wavelength(100.0, relativistic=True))
print(f"  electron, 100 eV: lambda = {lam100 * 1e9:.7f} nm (relativistic {lam100r * 1e9:.7f} nm)")
print(f"  fractional shortening {1 - lam100r / lam100:.6e}; K/(4 mc^2) = {100.0 / (4 * MC2_EV):.6e}")
CHECK_CLOSE(1 - lam100r / lam100, 100.0 / (4 * MC2_EV), 1e-8, "relativistic correction ~ K/(4 mc^2)")
for k_ev in (1e5, 1e6):
    l_nr = float(qm.de_broglie_wavelength(k_ev)) * 1e12
    l_r = float(qm.de_broglie_wavelength(k_ev, relativistic=True)) * 1e12
    print(f"  K = {k_ev / 1e3:6.0f} keV: non-relativistic {l_nr:.4f} pm, relativistic {l_r:.4f} pm")
    gamma = 1 + k_ev / MC2_EV
    beta = math.sqrt(1 - 1 / gamma**2)
    CHECK_CLOSE(l_r * 1e-12, H / (gamma * ME * beta * C), 1e-20, "lambda = h/(gamma m v)")

# ----------------------------------------------------------------------------

example("1.19", "Davisson and Germer's 54 eV electrons")
lam54 = float(qm.de_broglie_wavelength(54.0))
d_ni = 0.215e-9
theta = math.degrees(math.asin(lam54 / d_ni))
print(f"  Davisson-Germer, 54 eV: lambda = {lam54 * 1e9:.4f} nm;"
      f" first maximum at sin(theta) = lambda/d, d = 0.215 nm: theta = {theta:.1f} deg")
CHECK_CLOSE(theta, 50.0, 1.0, "angle vs measured 50 deg")
CHECK_CLOSE(math.sin(math.radians(theta)) * d_ni, lam54, 1e-20, "grating equation")
k_min = (H / d_ni) ** 2 / (2 * ME) / E
print(f"  no first-order maximum unless lambda < d: K > (h/d)^2/(2m) = {k_min:.2f} eV")
CHECK_CLOSE(k_min, (const / 0.215) ** 2, 1e-10, "threshold energy via 1.2264^2/d^2")

example("1.20", "Atoms and molecules are waves too")
m_he = 4.002602 * AMU
v_he = math.sqrt(3 * KB * 300 / m_he)
lam_he = H / (m_he * v_he)
m_c60 = 60 * 12.0 * AMU
lam_c60 = H / (m_c60 * 220.0)
print(f"  helium-4 at its rms speed at 300 K ({v_he:.0f} m/s): lambda = {lam_he * 1e9:.4f} nm")
print(f"  C60 (720 u) at 220 m/s: lambda = {lam_c60 * 1e12:.2f} pm, about 1/400 of its 1 nm diameter")
CHECK_CLOSE(lam_he, H / math.sqrt(3 * m_he * KB * 300), 1e-20, "helium: h/sqrt(3 m k T)")
lam_c60_mod = float(qm.de_broglie_wavelength(0.5 * m_c60 * 220.0**2 / E, mass=m_c60))
CHECK_CLOSE(lam_c60_mod / lam_c60, 1.0, 1e-12, "C60 via qm.de_broglie_wavelength")
CHECK_CLOSE(1e-9 / lam_c60, 400, 0.02, "C60 diameter / wavelength about 400")

example("1.21", "Phase and group velocity of a matter wave")
k_e = 100.0
v_e = math.sqrt(2 * k_e * E / ME)
kw = math.sqrt(2 * ME * k_e * E) / HBAR
omega = lambda kk: HBAR * kk**2 / (2 * ME)
v_phase = omega(kw) / kw
dk = kw * 1e-6
v_group = (omega(kw + dk) - omega(kw - dk)) / (2 * dk)
print(f"  electron at 100 eV: v = {v_e:.4e} m/s, k = p/hbar = {kw:.4e} 1/m, omega = E/hbar = {omega(kw):.4e} 1/s")
print(f"  phase velocity omega/k = {v_phase:.4e} m/s = {v_phase / v_e:.4f} v; group velocity d omega/dk = {v_group:.4e} m/s = {v_group / v_e:.4f} v")
CHECK_CLOSE(v_group / v_e, 1.0, 1e-9, "group velocity = particle velocity")
CHECK_CLOSE(v_phase / v_e, 0.5, 1e-12, "phase velocity = v/2")
CHECK_CLOSE(2 * math.pi / kw, lam100, 1e-20, "2 pi/k = de Broglie wavelength")
# the plane wave e^{i(kx - wt)} solves i hbar dpsi/dt = -(hbar^2/2m) d2psi/dx2: finite differences
xx, tt = 0.37 / kw, 0.21 / omega(kw)
psi = lambda x, t: np.exp(1j * (kw * x - omega(kw) * t))
hx, ht = 1e-4 / kw, 1e-4 / omega(kw)
lhs = 1j * HBAR * (psi(xx, tt + ht) - psi(xx, tt - ht)) / (2 * ht)
rhs = -HBAR**2 / (2 * ME) * (psi(xx + hx, tt) - 2 * psi(xx, tt) + psi(xx - hx, tt)) / hx**2
print(f"  plane wave: (i hbar dpsi/dt) / (-(hbar^2/2m) d2psi/dx2) = {(lhs / rhs).real:.6f} {(lhs / rhs).imag:+.6f}i")
CHECK_CLOSE(abs(lhs / rhs - 1), 0.0, 1e-6, "plane wave solves the free Schrodinger equation")

# ============================================================================
#  1.4 Interference
# ============================================================================

lam_hene, d_slit, L_scr = 632.8e-9, 0.25e-3, 1.0

example("1.22", "Fringe spacing for a HeNe laser")
dy = qm.fringe_spacing(lam_hene, d_slit, L_scr)
print(f"  lambda = 632.8 nm, d = 0.25 mm, L = 1 m: fringe spacing lambda L/d = {dy * 1e3:.4f} mm")
print(f"  angle between fringes lambda/d = {lam_hene / d_slit * 1e3:.4f} mrad; Fraunhofer distance d^2/lambda = {d_slit**2 / lam_hene:.4f} m")
CHECK_CLOSE(dy, 632.8e-9 * 1.0 / 0.25e-3, 1e-15, "lambda L/d by hand")

example("1.23", "The computed pattern: sin theta against tan theta")
y = np.linspace(-0.012, 0.012, 240001)
inten = qm.double_slit_intensity(y, lam_hene, d_slit, L_scr)
pk = (inten[1:-1] > inten[:-2]) & (inten[1:-1] >= inten[2:]) & (inten[1:-1] > 0.5)
peaks = y[1:-1][pk]
spacing = float(np.mean(np.diff(peaks)))
exact = L_scr * math.tan(math.asin(4 * lam_hene / d_slit)) / 4
print(f"  maxima found in +-12 mm: {peaks.size} (m = -4 ... 4)")
for m in range(1, 5):
    ym = L_scr * math.tan(math.asin(m * lam_hene / d_slit))
    found = peaks[peaks.size // 2 + m]
    if m in (1, 4):
        print(f"  m = {m}: L tan(asin(m lambda/d)) = {ym * 1e3:.5f} mm   found {found * 1e3:.5f} mm   m lambda L/d = {m * dy * 1e3:.5f} mm")
    CHECK(abs(found - ym) < 1.5e-7, "peak %d at L tan theta_m", m)
print(f"  fringe spacing from the computed pattern: {spacing * 1e3:.4f} mm; lambda L/d = {dy * 1e3:.4f} mm")
print(f"  excess of the mean spacing over lambda L/d: {(spacing - dy) * 1e6:.2f} um")
CHECK(peaks.size == 9, "nine maxima in the window")
CHECK_CLOSE(spacing * 1e3, exact * 1e3, 2e-5, "mean spacing vs L tan(asin(4 lambda/d))/4")
CHECK_CLOSE((exact - dy) * 1e6, 0.13, 0.006, "excess about 0.13 um")

example("1.24", "Slits of finite width: the envelope")
w_slit = 0.05e-3
print(f"  slit width w = 0.05 mm = d/5: height of bright fringe m (sinc^2(m w/d))")
for m in range(0, 6):
    s_m = m * lam_hene / d_slit
    y_m = L_scr * s_m / math.sqrt(1 - s_m**2)
    height = float(qm.double_slit_intensity(y_m, lam_hene, d_slit, L_scr, slit_width=w_slit))
    u = math.pi * m * w_slit / d_slit
    expect = 1.0 if m == 0 else (math.sin(u) / u) ** 2
    print(f"  m = {m}: y = {y_m * 1e3:7.4f} mm   height {height:.4f}")
    CHECK_CLOSE(height, expect, 1e-12, "envelope height sinc^2(m/5)")
first_zero = L_scr * math.tan(math.asin(lam_hene / w_slit))
print(f"  first zero of the envelope (sin theta = lambda/w) at y = {first_zero * 1e3:.4f} mm")
CHECK_CLOSE(first_zero * 1e3, 1e3 * (lam_hene / w_slit) / math.sqrt(1 - (lam_hene / w_slit) ** 2), 1e-12, "envelope zero position")
CHECK_CLOSE(first_zero * 1e3, 12.657, 1e-4, "envelope zero coincides with order m = 5")

# ----------------------------------------------------------------------------

example("1.25", "Building the pattern one particle at a time")
y = np.linspace(-12e-3, 12e-3, 4001)
i_env = qm.double_slit_intensity(y, lam_hene, d_slit, L_scr, slit_width=w_slit)
prob = i_env / i_env.sum()
bright = qm.double_slit_intensity(y, lam_hene, d_slit, L_scr) > 0.5     # bright half of each fringe
f_exact = float(np.sum(prob[bright]))
f_uniform = float(np.mean(bright))
rng = np.random.default_rng(1)
print(f"  share of the screen that is 'bright half': {f_uniform:.3f}; exact share of hits there: {f_exact:.4f}")
print("     N    hits in bright halves    share")
for n_hits in (50, 500, 20000):
    idx = rng.choice(y.size, size=n_hits, p=prob)
    f = float(np.mean(bright[idx]))
    print(f"  {n_hits:5d}         {int(np.sum(bright[idx])):5d}               {f:.4f}")
    CHECK(abs(f - f_exact) < 4 * math.sqrt(f_exact * (1 - f_exact) / n_hits), "sample share within 4 sigma (N=%d)", n_hits)
phase_frac = (d_slit * (y / np.hypot(y, L_scr)) / lam_hene + 0.5) % 1.0          # position within a fringe
CHECK_CLOSE(f_uniform, float(np.mean(np.abs(phase_frac - 0.5) < 0.25)), 1e-3, "bright-half share of the screen")
CHECK_CLOSE(f_exact, 0.5 + 1 / math.pi, 0.01, "share near 1/2 + 1/pi for a cos^2 pattern")

example("1.26", "Amplitudes add, probabilities do not")
print("  point slits, amplitudes psi_1,2 = (1/2) exp(+-i pi d s/lambda), s = sin(theta)")
print("     s d/lambda   |psi_1|^2   |psi_2|^2   sum of separate   |psi_1 + psi_2|^2")
for frac in (0.0, 0.25, 0.5):
    s = frac * lam_hene / d_slit
    phase = math.pi * d_slit * s / lam_hene
    p1, p2 = 0.5 * np.exp(1j * phase), 0.5 * np.exp(-1j * phase)
    both = abs(p1 + p2) ** 2
    yy = L_scr * s / math.sqrt(1 - s**2)
    module = float(qm.double_slit_intensity(yy, lam_hene, d_slit, L_scr))
    print(f"     {frac:8.2f}      {abs(p1)**2:.4f}      {abs(p2)**2:.4f}      {abs(p1)**2 + abs(p2)**2:.4f}            {both:.4f}")
    CHECK_CLOSE(module, both, 1e-12, "module pattern = |psi_1 + psi_2|^2")
sgrid = np.linspace(-0.5, 0.5, 200001) * lam_hene / d_slit
avg = integrate.trapezoid(np.cos(np.pi * d_slit * sgrid / lam_hene) ** 2, sgrid) / (sgrid[-1] - sgrid[0])
print(f"  average of |psi_1 + psi_2|^2 over one fringe: {avg:.6f} (sum of separate: 0.5)")
CHECK_CLOSE(avg, 0.5, 1e-9, "interference redistributes, average conserved")

example("1.27", "Electrons one at a time")
k_t = 50e3
lam_t = float(qm.de_broglie_wavelength(k_t, relativistic=True))
gamma = 1 + k_t / MC2_EV
beta = math.sqrt(1 - 1 / gamma**2)
v_t = beta * C
print(f"  50 keV electron: lambda = {lam_t * 1e12:.4f} pm, v = {beta:.4f} c = {v_t:.4e} m/s")
print(f"  at 1000 electrons/s the mean distance between electrons is {v_t / 1000 / 1e3:.0f} km")
CHECK_CLOSE(lam_t, HC_EV_NM * 1e-9 / math.sqrt(k_t**2 + 2 * k_t * MC2_EV), 1e-20, "lambda = hc/sqrt(K^2 + 2K mc^2)")
CHECK_CLOSE(beta, math.sqrt(k_t * (k_t + 2 * MC2_EV)) / (k_t + MC2_EV), 1e-12, "beta = pc/E")

# ----------------------------------------------------------------------------

example("1.28", "Two tests for quantum behaviour")
lam_el = lam_thermal(ME, 300.0)
spacing_cu = (8.5e28) ** (-1 / 3)
m_n2 = 28.0134 * AMU
lam_n2 = lam_thermal(m_n2, 300.0)
spacing_air = (KB * 300.0 / 101325.0) ** (1 / 3)
print(f"  thermal wavelength h/sqrt(2 pi m k_B T) at 300 K:")
print(f"  electrons in copper: {lam_el * 1e9:.2f} nm vs spacing {spacing_cu * 1e9:.3f} nm  (ratio {lam_el / spacing_cu:.1f})")
print(f"  nitrogen in air:     {lam_n2 * 1e9:.4f} nm vs spacing {spacing_air * 1e9:.2f} nm  (ratio {lam_n2 / spacing_air:.4f})")
CHECK_CLOSE(lam_el * 1e9, 4.30, 2e-3, "electron thermal wavelength")
CHECK_CLOSE(x_of(C / 500e-9, 300.0), HC_EV_NM / 500 / kt_room, 1e-12, "h nu/kT for 500 nm")
CHECK(lam_el / spacing_cu > 10 and lam_n2 / spacing_air < 0.01, "electrons quantum, air classical")


# ============================================================================
#  Exercise answers (checked, not quoted)
# ============================================================================

print("\n--- Exercise answers")
# 1.2: modes of a 1 litre cavity between 400 and 700 nm
n_vis = 8 * math.pi / 3 * 1e-3 * ((C / 400e-9) ** 3 - (C / 700e-9) ** 3) / C**3
print(f"  ex1.2: modes in 1 L between 400 and 700 nm: {n_vis:.3e}")
CHECK_CLOSE(n_vis, 8 * math.pi / 3 * 1e-3 * (1 / 400e-9**3 - 1 / 700e-9**3), 1e-9, "ex1.2 mode count")
CHECK_CLOSE(n_vis, 1.065e17, 1e-3, "ex1.2 value")
# 1.5: expansion of <E>/kT
xv = 0.1
exact_e = xv / math.expm1(xv)
series_e = 1 - xv / 2 + xv**2 / 12
print(f"  ex1.5: x = 0.1: x/(e^x - 1) = {exact_e:.8f}, 1 - x/2 + x^2/12 = {series_e:.8f}")
CHECK(abs(exact_e - series_e) < xv**4 / 720 * 1.01 and abs(exact_e - series_e) > 0, "ex1.5 next term -x^4/720")
# 1.6: CMB, 10 % excess of RJ
x10 = optimize.brentq(lambda x: math.expm1(x) / x - 1.1, 0.01, 1.0, xtol=1e-14)
nu10 = nu_of(x10, 2.725)
print(f"  ex1.6: (e^x - 1)/x = 1.1 at x = {x10:.4f}; at 2.725 K nu = {nu10 / 1e9:.2f} GHz")
CHECK_CLOSE(x10, 0.1877, 1e-3, "ex1.6 x")
CHECK_CLOSE(nu10 / 1e9, 10.66, 1e-3, "ex1.6 nu")
# 1.7: the Sun's two peaks
x3 = qm.wien_peak_x(3)
nu_peak = nu_of(x3, T_SUN)
print(f"  ex1.7: Sun B_lambda peak {b / T_SUN * 1e9:.1f} nm; B_nu peak x = {x3:.6f}, nu = {nu_peak / 1e12:.1f} THz,"
      f" c/nu = {C / nu_peak * 1e9:.0f} nm")
CHECK_CLOSE(x3, 3 + lambertw(-3 * math.exp(-3)).real, 1e-12, "ex1.7 x3 vs Lambert W")
nu_num = optimize.minimize_scalar(lambda f: -float(qm.planck_radiance_nu(f * 1e14, T_SUN)),
                                  bracket=(3.0, 3.4, 3.8), tol=1e-12).x * 1e14
CHECK_CLOSE(nu_peak / nu_num, 1.0, 1e-6, "ex1.7 numerical maximum of B_nu")
CHECK_CLOSE(b / T_SUN * 1e9, 502.04, 0.01, "ex1.7 lambda_max")
# 1.8: Gamma(4) zeta(4)
zsum = sum(6.0 / k**4 for k in range(1, 100000))
print(f"  ex1.8: sum 6/n^4 = {zsum:.10f}, pi^4/15 = {math.pi**4 / 15:.10f}")
CHECK_CLOSE(zsum, math.pi**4 / 15, 1e-12, "ex1.8 6 zeta(4)")
# 1.9: a room-temperature body
x300 = qm.wien_peak_x(3)
nu300 = nu_of(x300, 300.0)
rj_err = math.expm1(x300) / x300
print(f"  ex1.9: 300 K: b/T = {b / 300 * 1e6:.3f} um; B_nu peak {nu300 / 1e12:.2f} THz (c/nu = {C / nu300 * 1e6:.1f} um);"
      f" RJ/Planck there {rj_err:.2f}")
CHECK_CLOSE(rj_err, float(qm.rayleigh_jeans_radiance_nu(nu300, 300.0) / qm.planck_radiance_nu(nu300, 300.0)),
            1e-12, "ex1.9 RJ/Planck at the peak")
CHECK_CLOSE(x300, 2.821439, 1e-6, "ex1.9 x for B_nu peak")
# 1.10: a second metal
lam_th45 = HC_EV_NM / 4.5
v200 = float(qm.stopping_voltage(200e-9, 4.5))
print(f"  ex1.10: phi = 4.5 eV: threshold {lam_th45:.1f} nm, V_s(200 nm) = {v200:.3f} V")
CHECK_CLOSE(v200, HC_EV_NM / 200 - 4.5, 1e-9, "ex1.10 V_s")
# 1.12: threshold frequency
nu0 = 2.28 * E / H
print(f"  ex1.12: nu_0 = phi/h = {nu0 / 1e12:.1f} THz for phi = 2.28 eV")
CHECK_CLOSE(nu0 * 543.8e-9 / C, 1.0, 1e-4, "ex1.12 nu_0 = c/lambda_th")
# 1.13: microwave oven
rate_mw = 800.0 / (H * 2.45e9)
print(f"  ex1.13: 800 W at 2.45 GHz: {rate_mw:.3e} photons/s, {H * 2.45e9 / E * 1e6:.2f} ueV each")
CHECK_CLOSE(rate_mw, 4.93e26, 2e-3, "ex1.13 rate")
# 1.15: solar sail
f_sail = 2 * 1361.0 * 100.0 / C
print(f"  ex1.15: sail 100 m^2, 1361 W/m^2, reflecting: F = {f_sail * 1e3:.3f} mN")
CHECK_CLOSE(f_sail, 9.08e-4, 1e-3, "ex1.15 force")
# 1.16: thermal neutron
lam_n = float(qm.de_broglie_wavelength(0.0253, mass=sc.m_n))
print(f"  ex1.16: thermal neutron 0.0253 eV: lambda = {lam_n * 1e9:.4f} nm")
CHECK_CLOSE(lam_n * 1e9, HC_EV_NM / math.sqrt(2 * MNC2_EV * 0.0253), 1e-12, "ex1.16 neutron")
CHECK_CLOSE(lam_n * 1e9, 0.1798, 1e-4, "ex1.16 value")
# 1.17: photon vs electron at 100 eV
ratio_pe = HC_EV_NM / 100 / (lam100 * 1e9)
print(f"  ex1.17: photon 100 eV: {HC_EV_NM / 100:.2f} nm; ratio to electron {ratio_pe:.1f}")
CHECK_CLOSE(ratio_pe, math.sqrt(2 * MC2_EV / 100), 1e-6, "ex1.17 ratio sqrt(2 mc^2/K)")
# 1.18: 1 % shortening
k1 = 2 * MC2_EV * (1 / 0.99**2 - 1)
l_nr, l_r = float(qm.de_broglie_wavelength(k1)), float(qm.de_broglie_wavelength(k1, relativistic=True))
print(f"  ex1.18: lambda shortened by 1% at K = {k1 / 1e3:.2f} keV (first-order estimate {0.04 * MC2_EV / 1e3:.2f} keV)")
CHECK_CLOSE(1 - l_r / l_nr, 0.01, 1e-12, "ex1.18 1% shortening")
# 1.19: 65 eV
th65 = math.degrees(math.asin(float(qm.de_broglie_wavelength(65.0)) / d_ni))
print(f"  ex1.19: 65 eV: lambda = {float(qm.de_broglie_wavelength(65.0)) * 1e9:.4f} nm, theta = {th65:.1f} deg")
CHECK_CLOSE(th65, math.degrees(math.asin(const / math.sqrt(65) / 0.215)), 1e-9, "ex1.19 angle")
# 1.20: X-ray of 0.1669 nm
e_x = HC_EV_NM / (lam54 * 1e9)
print(f"  ex1.20: photon of lambda = {lam54 * 1e9:.4f} nm: {e_x / 1e3:.2f} keV")
CHECK_CLOSE(e_x, float(qm.photon_energy_ev(lam54)), 1e-9, "ex1.20 photon energy")
# 1.21: relativistic phase and group velocities, v_p v_g = c^2 (100 keV electron)
k_r = 1e5 * E
p_r = math.sqrt(k_r**2 + 2 * k_r * ME * C**2) / C
e_tot = k_r + ME * C**2
v_g_r = p_r * C**2 / e_tot
v_p_r = e_tot / p_r
print(f"  ex1.21: 100 keV electron: v_g = {v_g_r / C:.4f} c, v_p = {v_p_r / C:.4f} c, v_p v_g/c^2 = {v_p_r * v_g_r / C**2:.6f}")
dp = p_r * 1e-6
egy = lambda pp: math.sqrt((pp * C) ** 2 + (ME * C**2) ** 2)
CHECK_CLOSE((egy(p_r + dp) - egy(p_r - dp)) / (2 * dp) / v_g_r, 1.0, 1e-8, "ex1.21 dE/dp = pc^2/E")
CHECK_CLOSE(v_p_r * v_g_r / C**2, 1.0, 1e-12, "ex1.21 v_p v_g = c^2")
# 1.22: electrons through 1 um slits
dy_e = qm.fringe_spacing(lam54, 1e-6, 1.0)
print(f"  ex1.22: 54 eV electrons, d = 1 um, L = 1 m: fringe spacing {dy_e * 1e6:.4f} um")
CHECK_CLOSE(dy_e, lam54 * 1.0 / 1e-6, 1e-18, "ex1.22 spacing")
# 1.26: dots needed for 5 sigma
n5 = 25 * f_exact * (1 - f_exact) / (f_exact - 0.5) ** 2
print(f"  ex1.26: N for 5 sigma from the bright-half share: {n5:.0f}")
CHECK(20 < n5 < 40, "ex1.26 about 30 dots")
# 1.27: photons in a 1 m apparatus at 1 fW
occ = (1e-15 / (H * C / 632.8e-9)) * 1.0 / C
print(f"  ex1.27: 1 fW HeNe beam: mean number of photons in 1 m: {occ:.2e}")
CHECK_CLOSE(occ, 1.0 / 9.41e4, 1e-3, "ex1.27 occupancy = L/spacing")

# ----------------------------------------------------------------------------
#  Numbers stated in the prose around the examples (checked, not printed)
# ----------------------------------------------------------------------------
CHECK_CLOSE(L_box * 500e12 / C, 1700, 0.02, "R ~ 1700 for a 1 mm box at 500 THz")
CHECK(abs(modes_counted / modes_formula - 1) < 3.5e-5, "shell count within three parts in 1e5")
CHECK_CLOSE(KB * 300 / E, 1 / 40, 0.04, "k_B T(300 K) about 1/40 eV")
CHECK_CLOSE(n_vis * KB * 300, 4.41e-4, 0.002, "ex1.2: modes x k_B T = 4.4e-4 J")
CHECK_CLOSE(n_vis * KB * 300 / 1e-3 / u_planck, 72000, 0.005, "ex1.2: 72,000 times the true total at 300 K")
CHECK_CLOSE(math.expm1(10.0), 22025.5, 1e-5, "x = 10: excited one time in 22,000")
CHECK_CLOSE(math.expm1(10.0) / 10.0, 2200, 2e-3, "x = 10: energy 2200 times below classical")
CHECK_CLOSE(H * C / (10 * KB * T_SUN) * 1e9, 249.3, 1e-3, "x = 10 at 5772 K is 249 nm")
CHECK_CLOSE(math.log10(b_lam / b_nu), 21.08, 1e-3, "B_lambda/B_nu units differ by 21 orders")
CHECK_CLOSE(x5 * KB * T_SUN / E, 2.47, 1e-3, "peak photon 4.965 k_B T = 2.47 eV at 5772 K")
CHECK_CLOSE(HC_EV_NM / (b / T_SUN * 1e9), 2.47, 1e-3, "hc/lambda_max = 2.47 eV")
CHECK_CLOSE(flux / 1e6, 63, 0.002, "63 MW per square metre")
CHECK_CLOSE(HC_EV_NM / 550, 2.25, 0.002, "550 nm photon carries 2.25 eV")
CHECK_CLOSE(HC_EV_NM / 3.00, 413.3, 1e-3, "threshold of the 3.00 eV metal is 413 nm")
CHECK_CLOSE(HC_EV_NM / 200, 6.199, 1e-4, "200 nm photon 6.199 eV")
CHECK(round(x_of(C / 700e-9, 300)) == 69 and round(x_of(C / 400e-9, 300)) == 120, "visible modes at 300 K: x from 69 to 120")
CHECK_CLOSE(lam_c / 500e-9, 4.85e-6, 1e-3, "Compton shift is 5 parts in a million at 500 nm")
CHECK_CLOSE(3.0 / (H * 2.45e9 / E), 3.0e5, 0.02, "ex1.13: 3 eV / 10 ueV = 300,000")
CHECK_CLOSE(8.05e3 * E / C, 4.3e-24, 0.01, "ex1.14: momentum of an 8.05 keV photon")
CHECK_CLOSE(HC_EV_NM / 8.05e3, 0.154, 0.01, "ex1.14: 8.05 keV is 0.154 nm")
CHECK_CLOSE(f_sail / 9.81 * 1e3, 0.093, 0.01, "ex1.15: weight of a tenth of a gram")
CHECK_CLOSE(lam_ball / 0.84e-15, 1.36e-19, 0.01, "baseball wavelength vs proton radius 0.84 fm")
CHECK_CLOSE(MC2_EV, 510999, 1e-6, "m_e c^2 = 510,999 eV")
r100k = 1 - float(qm.de_broglie_wavelength(1e5, relativistic=True)) / float(qm.de_broglie_wavelength(1e5))
r1m = float(qm.de_broglie_wavelength(1e6)) / float(qm.de_broglie_wavelength(1e6, relativistic=True)) - 1
CHECK_CLOSE(r100k, 0.046, 0.01, "100 keV: relativistic shortening 4.6%")
CHECK_CLOSE(r1m, 0.41, 0.01, "1 MeV: non-relativistic formula 40% too long")
CHECK(abs((1 - lam100r / lam100) / (100.0 / (4 * MC2_EV)) - 1) < 1e-4, "first-order estimate within 0.01%")
CHECK_CLOSE(1 - 0.04 * MC2_EV / k1, 0.015, 0.02, "ex1.18: estimate 1.5% low")
CHECK_CLOSE(e_x / 54.0, 137.6, 1e-3, "ex1.20: X-ray has ~140 times the energy")
CHECK_CLOSE(L_scr / (d_slit**2 / lam_hene), 10.1, 0.01, "screen ten times the Fraunhofer distance")
CHECK_CLOSE(math.asin(4 * lam_hene / d_slit) * 1e3, 10.1, 0.01, "outer fringe at 10 mrad")
CHECK_CLOSE(math.sqrt(f_exact * (1 - f_exact) / 50), 0.055, 0.02, "sd of the share at N = 50")
CHECK(abs(0.8168 - f_exact) < 0.002, "N = 20000 share within 0.002")
CHECK_CLOSE(0.5 + 1 / math.pi, 0.818, 1e-3, "1/2 + 1/pi")
CHECK_CLOSE(spacing_air / lam_n2, 181, 0.01, "nitrogen waves 180 times smaller than spacing")

sys.exit(book_finish(1))
