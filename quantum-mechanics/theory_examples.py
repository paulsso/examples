#!/usr/bin/env python3
# ============================================================================
#  theory_examples.py — the worked examples of THEORY.md, self-checking
# ============================================================================
#
#  Every number quoted in THEORY.md is printed by this program, and every
#  example asserts its own result against an independent value (a closed
#  form, a second method, or a known constant); the process exits nonzero
#  on any failure. The course's functions come from qm.py, the
#  module the notebooks use, so the notebooks compute what is checked here.
#
#  Run: make theory      (Python 3.10+, NumPy, SciPy; no Jupyter needed)
# ============================================================================

from __future__ import annotations

import math
import sys

import numpy as np

import qm as course

PASSED = 0
TOTAL = 0


def check(label: str, ok: bool) -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += bool(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}")


def check_close(label: str, got: float, want: float, tol: float, digits: int = 10) -> None:
    check(f"{label}: got {got:.{digits}g}, expected {want:.{digits}g} (tol {tol:.2g})", abs(got - want) <= tol)


def exercise_answers() -> None:
    print("  --- exercise answers")


def chapter_1():
    from scipy import constants as sc
    from scipy import optimize

    print("--- 1.1 Planck's law: Wien's constant and Stefan-Boltzmann")
    x5 = course.wien_peak_x(5)
    b = course.wien_displacement_constant()
    integral = course.planck_integral()
    sigma = course.stefan_boltzmann_from_planck()
    print(f"  peak of B_lambda: x = 5(1 - e^-x)  ->  x = {x5:.10f}")
    print(f"  Wien constant b = hc/(x k_B) = {b * 1e3:.7f} mm K")
    print(f"  integral x^3/(e^x - 1) = {integral:.12f}   (pi^4/15 = {math.pi**4 / 15:.12f})")
    print(f"  sigma = 2 pi k^4 I/(h^3 c^2) = {sigma:.6e} W m^-2 K^-4")
    # x = 5 + W(-5 e^-5) (Lambert W, principal branch): an independent closed form
    from scipy.special import lambertw
    check_close("Wien x vs 5 + W0(-5 e^-5)", x5, 5 + lambertw(-5 * math.exp(-5)).real, 1e-12)
    check_close("b [m K] vs CODATA (scipy.constants)", b,
                sc.physical_constants["Wien wavelength displacement law constant"][0], 1e-15)
    check_close("quadrature vs pi^4/15", integral, math.pi**4 / 15, 1e-11)
    check_close("sigma vs CODATA Stefan-Boltzmann (relative)", sigma / sc.Stefan_Boltzmann, 1.0, 1e-11)

    # Rayleigh-Jeans: cumulative energy ∫0^X x² dx = X³/3 overtakes Planck's total π⁴/15
    t_sun = 5772.0
    x_cross = optimize.brentq(lambda X: X**3 / 3 - integral, 0.1, 10.0, xtol=1e-14)
    nu = np.array([0.01, 1.0, 10.0]) * sc.k * t_sun / sc.h
    ratio = course.rayleigh_jeans_radiance_nu(nu, t_sun) / course.planck_radiance_nu(nu, t_sun)
    print(f"  Rayleigh-Jeans/Planck at h nu/kT = 0.01, 1, 10: "
          f"{ratio[0]:.5f}, {ratio[1]:.5f}, {ratio[2]:.1f}")
    print(f"  RJ energy up to h nu/kT = X exceeds Planck's total once X > {x_cross:.4f}")
    xs = np.array([0.01, 1.0, 10.0])
    check("RJ/Planck = (e^x - 1)/x at x = 0.01, 1, 10",
          np.allclose(ratio, np.expm1(xs) / xs, rtol=1e-12))
    check_close("crossing X vs (3 pi^4/15)^(1/3)", x_cross, (3 * math.pi**4 / 15) ** (1 / 3), 1e-12)

    print("--- 1.2 Photons: photoelectric effect")
    hc_ev_nm = sc.h * sc.c / sc.e * 1e9
    phi = 2.28
    e400 = float(course.photon_energy_ev(400e-9))
    vs = course.stopping_voltage(np.array([400e-9, 250e-9, 550e-9]), phi)
    lam_th = sc.h * sc.c / (phi * sc.e)
    print(f"  hc = {hc_ev_nm:.5f} eV nm; 400 nm photon: {e400:.4f} eV")
    print(f"  work function 2.28 eV: V_s(400 nm) = {vs[0]:.4f} V, V_s(250 nm) = {vs[1]:.4f} V,"
          f" V_s(550 nm) = {vs[2]:.1f} V (threshold {lam_th * 1e9:.1f} nm)")
    check_close("hc [eV nm] vs 1239.84198", hc_ev_nm, 1239.84198, 1e-5)
    check_close("V_s(400 nm) = 1239.84198/400 - 2.28", vs[0], 1239.84198 / 400 - 2.28, 1e-7)
    check("no emission below threshold (550 nm > 543.8 nm)", vs[2] == 0.0 and lam_th < 550e-9)

    print("--- 1.3 de Broglie waves")
    lam100 = float(course.de_broglie_wavelength(100.0))
    lam100r = float(course.de_broglie_wavelength(100.0, relativistic=True))
    lam54 = float(course.de_broglie_wavelength(54.0))
    theta = math.degrees(math.asin(lam54 / 0.215e-9))
    print(f"  electron, 100 eV: lambda = {lam100 * 1e9:.7f} nm (relativistic {lam100r * 1e9:.7f} nm)")
    print(f"  Davisson-Germer, 54 eV: lambda = {lam54 * 1e9:.4f} nm;"
          f" first maximum at sin(theta) = lambda/d, d = 0.215 nm: theta = {theta:.1f} deg")
    # independent route: λ = hc/√(2 mc² K) with mc² in eV from CODATA
    mc2 = sc.physical_constants["electron mass energy equivalent in MeV"][0] * 1e6
    check_close("lambda(100 eV) [nm] vs hc/sqrt(2 mc^2 K)", lam100 * 1e9,
                hc_ev_nm / math.sqrt(2 * mc2 * 100.0), 1e-9)
    check_close("relativistic correction ~ K/(4 mc^2) (relative)", 1 - lam100r / lam100,
                100.0 / (4 * mc2), 1e-8)
    check_close("Davisson-Germer angle [deg] vs measured 50 deg", theta, 50.0, 1.0)

    print("--- 1.4 Double slit (HeNe 632.8 nm, d = 0.25 mm, L = 1 m)")
    lam, d, screen = 632.8e-9, 0.25e-3, 1.0
    y = np.linspace(-0.012, 0.012, 240001)
    intensity = course.double_slit_intensity(y, lam, d, screen)
    peaks = y[1:-1][(intensity[1:-1] > intensity[:-2]) & (intensity[1:-1] >= intensity[2:])
                    & (intensity[1:-1] > 0.5)]
    spacing = float(np.mean(np.diff(peaks)))
    print(f"  fringe spacing from the computed pattern: {spacing * 1e3:.4f} mm;"
          f" lambda L/d = {course.fringe_spacing(lam, d, screen) * 1e3:.4f} mm")
    # peaks at y_m = L tan(theta_m), sin(theta_m) = m lambda/d; the window holds m = -4..4,
    # so the mean spacing is exactly y_4/4 (the excess over lambda L/d is tan vs sin)
    exact = screen * math.tan(math.asin(4 * lam / d)) / 4
    check_close("mean peak spacing [mm] vs L tan(asin(4 lambda/d))/4", spacing * 1e3, exact * 1e3, 2e-5)

    exercise_answers()
    lam_sun = b / t_sun
    x3 = course.wien_peak_x(3)
    nu_peak = x3 * sc.k * t_sun / sc.h
    lam_nu = sc.c / nu_peak
    print(f"  ex1: Sun (5772 K) B_lambda peak {lam_sun * 1e9:.1f} nm; B_nu peak x = {x3:.6f},"
          f" nu = {nu_peak / 1e12:.1f} THz, c/nu = {lam_nu * 1e9:.0f} nm")
    check_close("ex1: lambda_max(5772 K) [nm]", lam_sun * 1e9, 502.04, 0.01)
    check_close("ex1: x for B_nu vs 3 + W0(-3 e^-3)", x3, 3 + lambertw(-3 * math.exp(-3)).real, 1e-12)
    # independent route: maximize B_nu itself numerically
    nu_num = optimize.minimize_scalar(lambda f: -course.planck_radiance_nu(f * 1e14, t_sun),
                                      bracket=(3.0, 3.4, 3.8), tol=1e-12).x * 1e14
    check_close("ex1: c/nu_max [nm] vs c/(numerical maximum of B_nu)", lam_nu * 1e9,
                sc.c / nu_num * 1e9, 1e-3)
    lam_n = float(course.de_broglie_wavelength(0.0253, mass=sc.m_n))
    print(f"  ex3: thermal neutron 0.0253 eV: lambda = {lam_n * 1e9:.4f} nm")
    mnc2 = sc.physical_constants["neutron mass energy equivalent in MeV"][0] * 1e6
    check_close("ex3: neutron lambda [nm] vs hc/sqrt(2 m_n c^2 K)", lam_n * 1e9,
                hc_ev_nm / math.sqrt(2 * mnc2 * 0.0253), 1e-12)
    check_close("ex3: neutron lambda [nm] vs 0.1798", lam_n * 1e9, 0.1798, 1e-4)
    print(f"  ex4: hc/lambda = 100 eV  ->  lambda = {hc_ev_nm / 100:.2f} nm,"
          f" photon at 100 eV vs electron: ratio {hc_ev_nm / 100 / (lam100 * 1e9):.1f}")
    check_close("ex4: photon/electron wavelength ratio = sqrt(2 mc^2/K)",
                hc_ev_nm / 100 / (lam100 * 1e9), math.sqrt(2 * mc2 / 100), 1e-6)

def chapter_2():
    print("--- 2.1 Free Gaussian packet, FFT propagation (hbar = m = 1)")
    n, length = 4096, 200.0
    sigma0, k0 = 1.0, 2.0
    x, dx, _ = course.fft_periodic_grid(n, length)
    psi0 = course.gaussian_packet(x, sigma0, k0)
    print(f"  grid N = {n}, L = {length:g}, dx = {dx:.5f}; sigma0 = {sigma0:g}, k0 = {k0:g}")
    print("     t     <x>        Delta x     sigma(t) closed form")
    worst_norm = worst_width = worst_mean = worst_psi = 0.0
    for t in (0.0, 2.0, 5.0, 10.0):
        psi = course.free_evolve_fft(psi0, dx, t)
        norm, mean, spread = course.position_moments(psi, x)
        exact = course.free_gaussian_exact(x, t, sigma0, k0)
        err = float(np.max(np.abs(psi - exact)))
        width = float(course.gaussian_width(t, sigma0))
        print(f"  {t:4.0f}   {round(mean, 6) + 0.0:9.6f}   {spread:.8f}   {width:.8f}")
        worst_norm = max(worst_norm, abs(norm - 1))
        worst_width = max(worst_width, abs(spread - math.sqrt(1 + (t / (2 * sigma0**2)) ** 2)))
        worst_mean = max(worst_mean, abs(mean - k0 * t))
        worst_psi = max(worst_psi, err)
    print(f"  over these times: max |norm - 1| {'<' if worst_norm < 1e-14 else '>='} 1e-14,"
          f" max |psi - closed form| {'<' if worst_psi < 1e-13 else '>='} 1e-13")
    check("norm conserved to round-off (|norm - 1| < 1e-13)", worst_norm < 1e-13)
    check("Delta x = sqrt(1 + (t/2)^2) at t = 0, 2, 5, 10 (to 1e-10)", worst_width < 1e-10)
    check("<x> = hbar k0 t / m (group velocity 2, to 1e-10)", worst_mean < 1e-10)
    check("FFT result = closed-form psi(x, t) (max error < 1e-12)", worst_psi < 1e-12)

    print("--- 2.2 Probability current and continuity at t = 3")
    t, dt = 3.0, 1e-4
    psi = course.free_evolve_fft(psi0, dx, t)
    rho = np.abs(psi) ** 2
    j = course.probability_current(psi, dx)
    v_field = k0 + (x - k0 * t) * t / (4 * sigma0**4 + t**2)
    j_err = float(np.max(np.abs(j - rho * v_field)) / np.max(np.abs(j)))
    drho = (np.abs(course.free_evolve_fft(psi0, dx, t + dt)) ** 2
            - np.abs(course.free_evolve_fft(psi0, dx, t - dt)) ** 2) / (2 * dt)
    kk = 2 * np.pi * np.fft.fftfreq(n, dx)
    djdx = np.fft.ifft(1j * kk * np.fft.fft(j)).real
    resid = float(np.max(np.abs(drho + djdx)) / np.max(np.abs(drho)))
    j_fd = course.probability_current(psi, dx, spectral=False)
    flux_fd = float(np.sum(j_fd) * dx)
    flux_fd_pred = math.sin(k0 * dx) / dx * math.exp(-dx**2 / (8 * sigma0**2))
    flux = float(np.sum(j) * dx)
    print(f"  integral of j = {flux:.10f}   (<p>/m = hbar k0/m = {k0:g})")
    print(f"  j vs rho * [k0 + (x - k0 t) t/(4 sigma0^4 + t^2)]: max relative error"
          f" {'<' if j_err < 1e-13 else '>='} 1e-13")
    print(f"  same with central differences (np.gradient): integral of j = {flux_fd:.10f}"
          f" (<sin(k dx)>/dx = {flux_fd_pred:.10f})")
    print(f"  continuity residual max|d rho/dt + dj/dx| / max|d rho/dt| = {resid:.1e}")
    check_close("integral of j = hbar k0 / m", flux, k0, 1e-10)
    check("spectral j = rho v(x, t) of the spreading Gaussian (rel. error < 1e-12)", j_err < 1e-12)
    check_close("central-difference flux = sin(k0 dx)/dx exp(-dx^2/(8 sigma0^2))", flux_fd, flux_fd_pred, 1e-10)
    check("continuity: d rho/dt + dj/dx = 0 (rel. residual < 1e-7, dt = 1e-4)", resid < 1e-7)
    real = course.free_evolve_fft(course.gaussian_packet(x, sigma0, 0.0), dx, 0.0)
    flux0 = float(np.sum(course.probability_current(real, dx)) * dx)
    print(f"  real packet (k0 = 0): |integral of j| {'<' if abs(flux0) < 1e-15 else '>='} 1e-15")
    check("a real wave function carries no current (|integral j| < 1e-14)", abs(flux0) < 1e-14)

    print("--- 2.3 The naive grid: finite-difference H, h = 0.1, t = 5")
    xg, h = course.grid(599, 60.0)
    hfd = course.fd_hamiltonian(np.zeros_like(xg), h)
    psi_fd = course.evolve(hfd, course.gaussian_packet(xg, sigma0, k0), 5.0)
    norm_fd = course.norm_on_grid(psi_fd, h)
    mean_fd = float(np.sum(xg * np.abs(psi_fd) ** 2) * h / norm_fd)
    lattice = 5.0 * math.sin(k0 * h) / h * math.exp(-h**2 / (8 * sigma0**2))
    print(f"  <x>(5): FD {mean_fd:.6f}; lattice group velocity prediction {lattice:.6f};"
          f" exact continuum {k0 * 5.0:.1f}")
    check_close("FD <x> vs 5 sin(k0 h)/h exp(-h^2/(8 sigma0^2))", mean_fd, lattice, 1e-6)
    check("FD evolution is still unitary (|norm - 1| < 1e-12)", abs(norm_fd - 1) < 1e-12)

    exercise_answers()
    xb, hb = course.grid(399, 1.0, centered=False)
    phi1 = math.sqrt(2) * np.sin(math.pi * xb)
    phi2 = math.sqrt(2) * np.sin(2 * math.pi * xb)
    x12 = float(np.sum(xb * phi1 * phi2) * hb)
    omega = 3 * math.pi**2 / 2
    print(f"  ex1: x12 = {x12:.6f} L (-16/(9 pi^2) = {-16 / (9 * math.pi**2):.6f}),"
          f" omega = 3 pi^2 hbar/(2 m L^2) = {omega:.4f} hbar/(m L^2)")
    check_close("ex1: x12 by quadrature vs -16/(9 pi^2)", x12, -16 / (9 * math.pi**2), 1e-9)
    hb_mat = course.fd_hamiltonian(np.zeros_like(xb), hb)
    alpha = 0.7
    psi_b = (phi1 + np.exp(1j * alpha) * phi2) / math.sqrt(2)
    ts = np.array([0.0, 0.05, 0.1])
    means = [float(np.sum(xb * np.abs(course.evolve(hb_mat, psi_b, tt)) ** 2) * hb) for tt in ts]
    pred = 0.5 + 2 * x12 * np.cos(omega * ts - alpha) / 2
    check("ex1: <x>(t) = L/2 - (16L/9pi^2) cos(omega t - alpha) on the FD grid (to 1e-5)",
          np.max(np.abs(np.array(means) - pred)) < 1e-5)
    t_e = 2 * math.sqrt(3) * course.M_E * (1e-9) ** 2 / course.HBAR
    t_dust = 2 * math.sqrt(3) * 1e-9 * (1e-6) ** 2 / course.HBAR
    year = 365.25 * 86400
    print(f"  ex2: width doubles at t = 2 sqrt(3) m sigma0^2/hbar: electron, 1 nm: {t_e * 1e15:.1f} fs;"
          f" 1 microgram grain, 1 um: {t_dust / year:.2e} years")
    check_close("ex2: electron doubling time [fs]", t_e * 1e15, 29.92, 0.01)
    check_close("ex2: sigma(t_e) / sigma0 = 2 (SI closed form)",
                float(course.gaussian_width(t_e, 1e-9, mass=course.M_E, hbar=course.HBAR)) / 1e-9, 2.0, 1e-12)
    h_max = math.sqrt(6e-3) / k0
    print(f"  ex4: (k0 h)^2/6 < 1e-3 needs h < {h_max:.4f}; at h = 0.039 the speed ratio is"
          f" {math.sin(k0 * 0.039) / (k0 * 0.039):.5f}")
    check_close("ex4: h_max = sqrt(6e-3)/k0", h_max, 0.03873, 1e-5)
    check("ex4: sin(k0 h)/(k0 h) at h = 0.038 is within 0.1% of 1",
          abs(math.sin(k0 * 0.038) / (k0 * 0.038) - 1) < 1e-3)
    # the packet's speed carries the extra factor exp(-h^2/(8 sigma0^2))
    h_pk = math.sqrt(1e-3 / (k0**2 / 6 + 1 / (8 * sigma0**2)))
    from scipy import optimize
    h_exact = optimize.brentq(lambda hh: math.sin(k0 * hh) / (k0 * hh)
                              * math.exp(-hh**2 / (8 * sigma0**2)) - (1 - 1e-3), 1e-3, 0.1, xtol=1e-14)
    print(f"  ex4: sigma0 = {sigma0:g} packet: (k0^2/6 + 1/(8 sigma0^2)) h^2 < 1e-3 needs h < {h_pk:.4f}")
    check_close("ex4: packet h_max vs root of sin(k0 h)/(k0 h) exp(-h^2/8) = 0.999", h_pk, h_exact, 1e-4)
    check_close("ex4: packet h_max vs 0.0355", h_pk, 0.0355, 5e-5)

def chapter_3():
    print("--- 3.1 The Gaussian saturates Robertson's bound (hbar = 1)")
    n, length = 4096, 200.0
    sigma0, k0 = 1.0, 2.0
    x, dx, _ = course.fft_periodic_grid(n, length)
    psi = course.gaussian_packet(x, sigma0, k0)
    p, phi = course.momentum_distribution(psi, x)
    sigma_p = 1 / (2 * sigma0)
    phi_exact = (2 * math.pi * sigma_p**2) ** -0.25 * np.exp(-(p - k0) ** 2 / (4 * sigma_p**2))
    phi_err = float(np.max(np.abs(np.abs(phi) - phi_exact)))
    for t in (0.0, 5.0):
        psi_t = course.free_evolve_fft(psi, dx, t)
        _, _, spread_x = course.position_moments(psi_t, x)
        p_mean, spread_p = course.momentum_spread_fft(psi_t, x)
        print(f"  t = {t:g}: Delta x = {spread_x:.8f}, <p> = {p_mean:.8f}, Delta p = {spread_p:.8f},"
              f" product = {spread_x * spread_p:.8f}")
        check_close(f"t = {t:g}: Delta x Delta p = sqrt(1 + (t/2)^2)/2", spread_x * spread_p,
                    math.sqrt(1 + (t / 2) ** 2) / 2, 1e-10)
    print(f"  |phi(p)| vs (2 pi sigma_p^2)^(-1/4) exp(-(p - k0)^2/(4 sigma_p^2)): max error"
          f" {'<' if phi_err < 1e-12 else '>='} 1e-12")
    check("FFT momentum amplitude = closed-form Gaussian (to 1e-12)", phi_err < 1e-12)

    print("--- 3.2 Infinite-well ground state (L = 1): Delta x Delta p = sqrt(pi^2/12 - 1/2)")
    want = math.sqrt(math.pi**2 / 12 - 0.5)
    dx_exact = math.sqrt(1 / 12 - 1 / (2 * math.pi**2))
    print(f"  closed form: Delta x = {dx_exact:.8f} L, Delta p = pi hbar/L, product = {want:.8f} hbar"
          f" ({(want / 0.5 - 1) * 100:.1f}% above hbar/2)")
    print("     n      h        Delta x      product (FD p)   error     product (FFT p)  error")
    errs_fd, errs_fft = [], []
    for npts in (99, 199, 399):
        xb, hb = course.grid(npts, 1.0, centered=False)
        _, vb = course.eigenstates(course.fd_hamiltonian(np.zeros(npts), hb), k=1, h=hb)
        psi_b = vb[:, 0]
        _, _, sx = course.position_moments(psi_b, xb)
        _, sp_fd = course.momentum_spread_fd(psi_b, hb)
        _, sp_fft = course.momentum_spread_fft(psi_b, xb, pad=8)
        errs_fd.append(sx * sp_fd - want)
        errs_fft.append(sx * sp_fft - want)
        print(f"  {npts:4d}  {hb:.5f}  {sx:.8f}   {sx * sp_fd:.8f}   {errs_fd[-1]:+.2e}   "
              f"{sx * sp_fft:.8f}   {errs_fft[-1]:+.2e}")
    r_fd = errs_fd[1] / errs_fd[2]
    r_fft = errs_fft[1] / errs_fft[2]
    print(f"  error ratio when h halves: FD {r_fd:.3f} (second order), FFT {r_fft:.3f} (first order)")
    check_close("FD product at n = 399 vs sqrt(pi^2/12 - 1/2)", errs_fd[2] + want, want, 2e-6)
    check_close("FD error ratio -> 4", round(r_fd, 6), 4.0, 0.01)
    check_close("FFT error ratio -> 2 (kink at the walls: |phi|^2 ~ p^-4)", round(r_fft, 6), 2.0, 0.05)
    check("box product 0.568 exceeds the Gaussian's 0.5",
          errs_fd[2] + want > 0.5 and abs(errs_fd[2] + want - 0.567862) < 5e-6)

    print("--- 3.3 [x, p] on a grid (n = 199, L = 20, h = 0.1)")
    xg, h = course.grid(199, 20.0)
    xm = np.diag(xg).astype(complex)
    pm = course.fd_momentum_matrix(199, h)
    comm = course.commutator(xm, pm)
    tr = complex(np.trace(comm))
    psi_g = course.gaussian_packet(xg, 1.0, k0) * math.sqrt(h)
    psi_g /= np.linalg.norm(psi_g)
    c_g = course.expectation(comm, psi_g)
    pred = math.cos(k0 * h) * math.exp(-h**2 / 8)
    _, vtop = course.eigenstates(course.fd_hamiltonian(np.zeros(199), h))
    top = vtop[:, -1].astype(complex)
    c_top = course.expectation(comm, top)
    print(f"  Tr[X, P] = {abs(tr):.1f} (an identity i hbar 1 would give {199}i)")
    print(f"  Gaussian, k0 = 2: <[X, P]>/(i hbar) = {c_g.imag:.8f}"
          f"  (<cos kh> = cos(k0 h) exp(-h^2/8) = {pred:.8f})")
    print(f"  highest lattice mode: <[X, P]>/(i hbar) = {c_top.imag:.8f}"
          f"  (cos(199 pi/200) = {math.cos(199 * math.pi / 200):.8f})")
    check("trace of a commutator of finite matrices vanishes (|Tr| < 1e-10)", abs(tr) < 1e-10)
    check_close("Gaussian <[X,P]>/(i hbar) vs cos(k0 h) exp(-h^2/8)", c_g.imag, pred, 1e-10)
    check_close("top mode <[X,P]>/(i hbar) vs cos(n pi/(n+1))", c_top.imag,
                math.cos(199 * math.pi / 200), 1e-10)
    rng = np.random.default_rng(3)
    ratios = []
    for _ in range(500):
        v = rng.normal(size=199) + 1j * rng.normal(size=199)
        v /= np.linalg.norm(v)
        ratios.append(course.operator_spread(xm, v) * course.operator_spread(pm, v)
                      / course.robertson_bound(xm, pm, v))
    gauss_ratio = (course.operator_spread(xm, psi_g) * course.operator_spread(pm, psi_g)
                   / course.robertson_bound(xm, pm, psi_g))
    print(f"  Robertson Delta X Delta P / (|<[X,P]>|/2): min over 500 random states {min(ratios):.1f};"
          f" lattice Gaussian {gauss_ratio:.6f}")
    check("Robertson holds for all 500 random states (ratio >= 1)", min(ratios) >= 1.0)
    check_close("lattice Gaussian nearly saturates it", gauss_ratio, 1.0, 1e-3)

    exercise_answers()
    xb, hb = course.grid(399, 1.0, centered=False)
    _, vb = course.eigenstates(course.fd_hamiltonian(np.zeros(399), hb), k=2, h=hb)
    _, _, sx2 = course.position_moments(vb[:, 1], xb)
    _, sp2 = course.momentum_spread_fd(vb[:, 1], hb)
    want2 = math.sqrt(4 * math.pi**2 / 12 - 0.5)
    print(f"  ex1: n = 2 box state: Delta x Delta p = {sx2 * sp2:.5f} hbar"
          f" (sqrt(n^2 pi^2/12 - 1/2) = {want2:.5f})")
    check_close("ex1: n = 2 product on the FD grid", sx2 * sp2, want2, 2e-5)
    sigma_t = 0.010
    delta_f = 1 / (4 * math.pi * sigma_t)
    tt = np.linspace(-0.2, 0.2, 40001)
    window = np.exp(-tt**2 / (4 * sigma_t**2))
    _, sp_w = course.momentum_spread_fft(window, tt, hbar=1.0, pad=4)
    print(f"  ex3: Gaussian window sigma_t = 10 ms: Delta f = 1/(4 pi sigma_t) = {delta_f:.4f} Hz")
    check_close("ex3: Delta f = Delta omega/(2 pi) from the FFT", sp_w / (2 * math.pi), delta_f, 1e-6)

def chapter_4():
    print("--- 4.1 Infinite well")
    e1 = float(course.infinite_well_energy(1, 1e-9, mass=course.M_E, hbar=course.HBAR)) / course.EV
    print(f"  electron, L = 1 nm: E_1 = {e1:.5f} eV, E_n = n^2 E_1")
    check_close("E_1 [eV] vs h^2/(8 m L^2)", e1, course.H_PLANCK**2 / (8 * course.M_E * 1e-18) / course.EV, 1e-12)

    print("--- 4.2 Finite well V = -V0 for |x| < a: a = 1, V0 = 32 (hbar = m = 1)")
    a, v0 = 1.0, 32.0
    z0 = course.finite_well_z0(a, v0)
    count = course.finite_well_bound_count(z0)
    e_root = course.finite_well_energies(a, v0)
    print(f"  z0 = a sqrt(2 m V0)/hbar = {z0:g}; ceil(2 z0/pi) = {count}")
    e_h, h1 = course.finite_well_fd_energies(a, v0, 10.0, 499, k=8)
    e_h2, h2 = course.finite_well_fd_energies(a, v0, 10.0, 999, k=8)
    rich = (4 * e_h2 - e_h) / 3
    print("   level   root finding    FD h = 0.02    FD h = 0.01    Richardson")
    for i, e in enumerate(e_root):
        print(f"    {i}     {e:12.8f}  {e_h[i]:12.6f}  {e_h2[i]:12.6f}  {rich[i]:12.6f}")
    check("root finding finds ceil(2 z0/pi) = 6 states", len(e_root) == count == 6)
    check("FD (L = 10, h = 0.01) has exactly 6 negative eigenvalues", int(np.sum(e_h2 < 0)) == 6)
    check("levels 0-4: Richardson-extrapolated FD = root finding (to 1e-5)",
          np.max(np.abs(rich[:5] - e_root[:5])) < 1e-5)
    zs = np.sqrt(2 * (e_root + v0)) * a
    lhs_even, lhs_odd = zs[0::2] * np.tan(zs[0::2]), -zs[1::2] / np.tan(zs[1::2])
    check("roots satisfy z tan z = sqrt(z0^2 - z^2) (even) and -z cot z = ... (odd), to 1e-9",
          np.allclose(lhs_even, np.sqrt(z0**2 - zs[0::2] ** 2), atol=1e-9)
          and np.allclose(lhs_odd, np.sqrt(z0**2 - zs[1::2] ** 2), atol=1e-9))
    inf = course.infinite_well_energy(np.arange(1, 7), 2 * a) - v0
    check("every level lies below the infinite well of width 2a (E_n + V0 < n^2 pi^2/8)",
          bool(np.all(e_root < inf)))

    print("--- 4.3 Convergence of the ground state with h (box L = 10)")
    print("     h      error (edge = -V0/2)  ratio    error (naive step)  ratio")
    prev_a = prev_n = None
    ratios_a, ratios_n = [], []
    for npts in (249, 499, 999):
        ea, h = course.finite_well_fd_energies(a, v0, 10.0, npts, k=1)
        en, _ = course.finite_well_fd_energies(a, v0, 10.0, npts, k=1, edge_average=False)
        err_a, err_n = ea[0] - e_root[0], en[0] - e_root[0]
        ra = f"{prev_a / err_a:6.3f}" if prev_a is not None else "     -"
        rn = f"{prev_n / err_n:6.3f}" if prev_n is not None else "     -"
        if prev_a is not None:
            ratios_a.append(prev_a / err_a)
            ratios_n.append(prev_n / err_n)
        print(f"   {h:.2f}     {err_a:+.4e}        {ra}     {err_n:+.4e}       {rn}")
        prev_a, prev_n = err_a, err_n
    print(f"  at h = 0.01 the naive error is {prev_n / prev_a:.1f} times the edge-averaged one")
    check_close("edge-averaged FD: error ratio when h halves -> 4", round(ratios_a[-1], 6), 4.0, 0.05)
    check_close("naively sampled step: ratio -> 2 (first order)", round(ratios_n[-1], 6), 2.0, 0.1)

    print("--- 4.4 A box that is too small (h = 0.01)")
    e_small, _ = course.finite_well_fd_energies(a, v0, 3.0, 299, k=7)
    kappa = math.sqrt(-2 * e_root[-1])
    print(f"  box L = 3: {int(np.sum(e_small < 0))} bound states; level 5 at {e_small[5]:+.4f}"
          f" (true {e_root[5]:.4f}); level 0 moves by {e_small[0] - e_h2[0]:+.2e} from its L = 10 value")
    print(f"  box L = 10: level 5 at {e_h2[5]:+.4f}; decay length of level 5: 1/kappa = {1 / kappa:.3f}")
    check("L = 3 loses the sixth state (5 negative eigenvalues)", int(np.sum(e_small < 0)) == 5)
    check("L = 3 raises level 5 above zero", e_small[5] > 0)
    shift0 = e_small[0] - e_h2[0]
    kappa0 = math.sqrt(-2 * e_root[0])
    check("level 0 barely moves (deep state, decay length 1/kappa = 0.127): |shift| < 1e-3",
          0 < shift0 < 1e-3 and abs(1 / kappa0 - 0.127) < 5e-4)
    check_close("L = 10 level 5 vs root finding", e_h2[5], e_root[5], 0.01)

    print("--- 4.5 Delta-function well, alpha = 1")
    alpha = 1.0
    xg, h = course.grid(999, 30.0)
    v = np.zeros_like(xg)
    v[np.argmin(np.abs(xg))] = -alpha / h
    e_fd, _ = course.eigenstates(course.fd_hamiltonian(v, h), k=2)
    e_lat = -(math.sqrt(1 + alpha**2 * h**2) - 1) / h**2
    a_small = 1e-6
    e_narrow = course.finite_well_energies(a_small, alpha / (2 * a_small))
    print(f"  E = -m alpha^2/(2 hbar^2) = {course.delta_well_energy(alpha):g}")
    print(f"  FD, V = -alpha/h at one point, h = {h:.2f}: E = {e_fd[0]:.8f}"
          f" (lattice closed form {e_lat:.8f}); next level {e_fd[1]:+.5f} > 0")
    print(f"  finite well a = 1e-6, V0 = alpha/(2a): {len(e_narrow)} bound state, E = {e_narrow[0]:.6f}")
    check_close("FD delta well vs -(sqrt(1 + alpha^2 h^2) - 1)/h^2", e_fd[0], e_lat, 1e-9)
    check("only one bound state on the grid", e_fd[1] > 0)
    check_close("narrow finite well -> -alpha^2/2", e_narrow[0], -alpha**2 / 2, 1e-5)
    check("narrow finite well has exactly one bound state", len(e_narrow) == 1)

    exercise_answers()
    de = 3 * e1
    lam = course.H_PLANCK * course.C_LIGHT / (de * course.EV)
    print(f"  ex1: E_2 - E_1 = {de:.5f} eV, photon wavelength {lam * 1e9:.1f} nm")
    check_close("ex1: wavelength [nm] = 8 m c L^2 / (3 h) (the answer's formula; E_1 is checked in 4.1)", lam * 1e9,
                8 * course.M_E * course.C_LIGHT * 1e-18 / (3 * course.H_PLANCK) * 1e9, 1e-6)
    e_weak = course.finite_well_energies(1.0, 0.005)
    print(f"  ex2: z0 = 0.1 (a = 1, V0 = 0.005): E = {e_weak[0]:.5e}; delta limit -z0^4/2 = {-0.1**4 / 2:.5e};"
          f" ratio {e_weak[0] / (-0.1**4 / 2):.5f}")
    check_close("ex2: E/(-z0^4/2) vs 1 - (4/3) z0^2", e_weak[0] / (-0.1**4 / 2), 1 - 4 * 0.01 / 3, 5e-4)
    z0_e = course.finite_well_z0(0.5e-9, 10 * course.EV, mass=course.M_E, hbar=course.HBAR)
    n_e = len(course.finite_well_energies(0.5e-9, 10 * course.EV, mass=course.M_E, hbar=course.HBAR))
    print(f"  ex3: electron, depth 10 eV, width 1 nm: z0 = {z0_e:.4f}, {n_e} bound states")
    check("ex3: root count = ceil(2 z0/pi) = 6", n_e == course.finite_well_bound_count(z0_e) == 6)
    # independent route: z0 = a sqrt(2 mc^2 V0)/(hbar c) with CODATA mc^2 [eV] and hbar c [eV nm]
    from scipy.constants import physical_constants as pc
    mc2_ev = pc["electron mass energy equivalent in MeV"][0] * 1e6
    hbarc_ev_nm = pc["reduced Planck constant times c in MeV fm"][0]
    check_close("ex3: z0 vs (0.5 nm) sqrt(2 mc^2 V0)/(hbar c)", z0_e,
                0.5 * math.sqrt(2 * mc2_ev * 10) / hbarc_ev_nm, 1e-9)

def chapter_5():
    from scipy import special, stats

    # --- (a) truncated ladder operators: [a, a†] and H in the number basis
    n_lev = 10
    a, ad = course.ladder_operators(n_lev)
    comm = course.commutator(a, ad)
    diag = np.diag(comm).real
    print(f"  truncated to N = {n_lev}: diag [a, a†] = {np.array2string(diag, precision=0, floatmode='fixed')}")
    check("[a, a†] = 1 on levels 0..N-2", np.allclose(diag[:-1], 1.0, atol=1e-14))
    check_close("[a, a†] in the top level = −(N − 1)", diag[-1], -(n_lev - 1), 1e-12)
    check("Tr [a, a†] = 0 (true of every commutator of finite matrices)", abs(np.trace(comm)) < 1e-12)
    x_m, p_m = course.oscillator_xp_matrices(n_lev)
    h_m = (x_m @ x_m + p_m @ p_m) / 2
    h_diag = np.diag(h_m).real
    print(f"  diag (x² + p²)/2 = {np.array2string(h_diag, precision=1, floatmode='fixed')}")
    check("(x² + p²)/2 is diagonal", np.max(np.abs(h_m - np.diag(np.diag(h_m)))) < 1e-14)
    check("levels 0..N-2 equal n + 1/2", np.allclose(h_diag[:-1], np.arange(n_lev - 1) + 0.5, atol=1e-13))
    check_close("top level: (N − 1)/2 instead of N − 1/2", h_diag[-1], (n_lev - 1) / 2, 1e-12)
    nodes = np.sort(np.linalg.eigvalsh(x_m))
    print(f"  eigenvalues of the truncated x: largest {nodes[-1]:.7f}")
    check("eigenvalues of truncated x = zeros of H_N (Gauss–Hermite nodes)",
          np.max(np.abs(nodes - np.sort(special.roots_hermite(n_lev)[0]))) < 1e-12)

    # --- (b) Hermite functions: orthonormal, and equal to the closed form
    x, h = course.grid(2000, 30.0)
    gram = np.array([[np.sum(course.hermite_function(i, x) * course.hermite_function(j, x)) * h
                      for j in range(6)] for i in range(6)])
    check("ψ_0..ψ_5 orthonormal by quadrature (max dev < 1e-12)", np.max(np.abs(gram - np.eye(6))) < 1e-12)
    xs = np.array([0.3, 1.2, 2.5])
    closed = special.eval_hermite(5, xs) * np.exp(-xs**2 / 2) / np.sqrt(2**5 * math.factorial(5) * np.sqrt(np.pi))
    check("recurrence ψ_5 = (2⁵5!√π)^(−1/2) H_5(x) e^(−x²/2)",
          np.max(np.abs(course.hermite_function(5, xs) - closed)) < 1e-13)

    # --- (c) coherent state α = 2: Poisson statistics, classical motion, ΔxΔp = 1/2
    alpha, n_c = 2.0, 60
    c = course.coherent_state(alpha, n_c)
    nn = np.arange(n_c)
    prob = np.abs(c) ** 2
    mean_n, var_n = prob @ nn, prob @ nn**2 - (prob @ nn) ** 2
    print(f"  coherent state α = {alpha}: ⟨n⟩ = {mean_n:.6f}, Var n = {var_n:.6f}")
    check_close("norm of the truncated coherent state", float(np.sum(prob)), 1.0, 1e-12)
    check("neglected Poisson tail P(n ≥ 60) < 1e-30", stats.poisson.sf(n_c - 1, alpha**2) < 1e-30)
    check_close("⟨n⟩ = |α|²", mean_n, alpha**2, 1e-10)
    check_close("Var n = |α|² (Poisson)", var_n, alpha**2, 1e-10)
    check("P(n) equals the Poisson pmf (scipy.stats)", np.max(np.abs(prob - stats.poisson.pmf(nn, alpha**2))) < 1e-14)
    x_c, p_c = course.oscillator_xp_matrices(n_c)
    print("     t      ⟨x⟩(t)     √2α cos t     Δx·Δp")
    worst_x, worst_u = 0.0, 0.0
    for t in (0.0, 1.0, 2.0, np.pi):
        psi = np.exp(-1j * (nn + 0.5) * t) * c
        ex = course.expectation(x_c, psi).real
        ep = course.expectation(p_c, psi).real
        dx = np.sqrt(course.expectation(x_c @ x_c, psi).real - ex**2)
        dp = np.sqrt(course.expectation(p_c @ p_c, psi).real - ep**2)
        print(f"  {t:6.4f}  {ex:+.6f}   {np.sqrt(2) * alpha * np.cos(t):+.6f}    {dx * dp:.6f}")
        worst_x = max(worst_x, abs(ex - np.sqrt(2) * alpha * np.cos(t)))
        worst_u = max(worst_u, abs(dx * dp - 0.5))
    check("⟨x⟩(t) = √2 α cos t to 1e-12", worst_x < 1e-12)
    check("Δx·Δp = 1/2 at all times to 1e-12 (minimum uncertainty)", worst_u < 1e-12)

    # the same packet on the finite-difference grid: it oscillates without spreading
    xg, hg = course.grid(399, 20.0)
    psi0 = course.coherent_wavefunction(alpha, xg)
    psi_t = course.evolve(course.fd_hamiltonian(xg**2 / 2, hg), psi0, np.pi)
    rho = np.abs(psi_t) ** 2 * hg
    xg_mean = float(rho @ xg)
    xg_width = float(np.sqrt(rho @ xg**2 - xg_mean**2))
    print(f"  grid packet (h = {hg}) after t = π: ⟨x⟩ = {xg_mean:.6f} (off by {xg_mean + 2 * np.sqrt(2):.1e}), "
          f"Δx = {xg_width:.6f} (off by {xg_width - 1 / np.sqrt(2):.1e})")
    check_close("grid ⟨x⟩(π) = −2√2 within 1e-4", xg_mean, -2 * np.sqrt(2), 1e-4)
    check_close("grid Δx(π) = 1/√2 within 1e-4 (no spreading)", xg_width, 1 / np.sqrt(2), 1e-4)

    # --- (d) finite differences reproduce n + 1/2 to O(h²)
    print("  FD levels on [−10, 10]:   h = 0.1         h = 0.05       ratio   predicted error at h = 0.1")
    e1, h1 = course.fd_oscillator_levels(199, 20.0, 4)
    e2, h2 = course.fd_oscillator_levels(399, 20.0, 4)
    for n in range(4):
        exact = n + 0.5
        pred = -h1**2 * (2 * n**2 + 2 * n + 1) / 32
        ratio = (e1[n] - exact) / (e2[n] - exact)
        print(f"    E_{n}:  {e1[n]:.8f}   {e2[n]:.8f}   {ratio:.3f}   {pred:+.6f} (actual {e1[n] - exact:+.6f})")
        check_close(f"E_{n} error ratio when h halves (→ 4)", ratio, 4.0, 0.01)
        check_close(f"E_{n}(h=0.1) − (n + 1/2) = −h²(2n² + 2n + 1)/32", e1[n] - exact, pred, 0.003 * abs(pred))

    exercise_answers()
    big = np.sort(np.linalg.eigvalsh(course.oscillator_xp_matrices(10)[0]))[-1]
    print(f"  1. largest node for N = 10: {big:.6f}")
    check_close("1. largest zero of H_10", big, float(np.max(special.roots_hermite(10)[0])), 1e-12)
    for n_lev2, want in ((5, 13.75), (6, 18.75)):
        xm = course.oscillator_xp_matrices(n_lev2)[0]
        got = np.linalg.matrix_power(xm, 4)[3, 3].real
        print(f"  2. ⟨3|x⁴|3⟩ with N = {n_lev2}: {got:.4f}")
        check_close(f"2. ⟨3|x⁴|3⟩ at N = {n_lev2}", got, want, 1e-12)
    pc = np.abs(course.coherent_state(2.0, 30)) ** 2
    print(f"  3. α = 2: P(3) = {pc[3]:.6f}, P(4) = {pc[4]:.6f}")
    check_close("3. P(3) = 32 e^(−4)/3", pc[3], 32 * math.exp(-4) / 3, 1e-14)
    check_close("3. P(4) = P(3)", pc[4], pc[3], 1e-14)
    check("3. no other n is as probable", np.all(np.delete(pc, [3, 4]) < pc[3] - 0.01))

def chapter_6():
    from scipy import optimize

    # --- (a) potential step, E = 2V₀ (ħ = m = 1, V₀ = 1)
    r, t = course.step_amplitudes(2.0, 1.0)
    big_r, big_t = course.step_coefficients(2.0, 1.0)
    k1, k2 = 2.0, math.sqrt(2.0)
    print(f"  step, E = 2V0: r = {r.real:.6f}, t = {t.real:.6f}, |t|² = {abs(t)**2:.6f}")
    print(f"     R = {big_r:.6f}, T = (k2/k1)|t|² = {big_t:.6f}, R + T = {big_r + big_t:.12f}")
    check_close("T = 4k1k2/(k1 + k2)²", float(big_t), 4 * k1 * k2 / (k1 + k2) ** 2, 1e-14)
    check_close("R + T = 1", float(big_r + big_t), 1.0, 1e-14)
    check("|t|² > 1: dropping the flux factor breaks probability", abs(t) ** 2 > 1.3)

    # --- (b) rectangular barrier, V₀ = 1, a = 1: closed form vs transfer matrices
    print("  barrier V0 = 1, a = 1:     E      closed form    transfer matrix")
    worst, worst_sum = 0.0, 0.0
    for e in (0.2, 0.5, 0.9, 1.5, 2.0, 5.0):
        rr, tt = course.transfer_matrix_scattering(e, [0.0, 1.0], [0.0, 1.0, 0.0])
        tc = float(course.barrier_transmission(e, 1.0, 1.0))
        print(f"                         {e:5.2f}    {tc:.8f}     {tt:.8f}")
        worst, worst_sum = max(worst, abs(tt - tc)), max(worst_sum, abs(rr + tt - 1))
    check("transfer matrix = closed form to 1e-12 at all six energies", worst < 1e-12)
    check("R + T = 1 to 1e-12 at all six energies", worst_sum < 1e-12)
    print("  resonances k2·a = nπ for a = 2:   E_n = V0 + n²π²/(2a²)    T")
    for n in (1, 2, 3):
        e_n = 1.0 + (n * np.pi / 2.0) ** 2 / 2
        tt = course.transfer_matrix_scattering(e_n, [0.0, 2.0], [0.0, 1.0, 0.0])[1]
        print(f"                                    {e_n:9.6f}             {tt:.10f}")
        check_close(f"T = 1 at resonance n = {n}", tt, 1.0, 1e-12)
    rng = np.random.default_rng(1)
    edges = np.cumsum(rng.uniform(0.2, 1.0, 12))
    pots = np.r_[0.0, rng.uniform(-1.0, 2.0, 11), 0.3]
    rr, tt = course.transfer_matrix_scattering(0.8, edges, pots)
    print(f"  random 11-layer stack (seed 1), E = 0.8: R = {rr:.6f}, T = {tt:.6f}")
    check("random stack: R + T = 1 to 1e-12", abs(rr + tt - 1) < 1e-12)

    # --- (c) WKB vs exact for the rectangular barrier at E = V₀/2 (κ = 1)
    print("  WKB at E = V0/2:   a     exact T       exp(−2κa)     exact/WKB")
    for a in (0.5, 1.0, 2.0, 5.0):
        exact = float(course.barrier_transmission(0.5, 1.0, a))
        x = np.linspace(-1.0, a + 1.0, 200001)
        wkb = course.wkb_transmission(0.5, x, np.where((x > 0) & (x < a), 1.0, 0.0))
        print(f"                  {a:4.1f}   {exact:.6e}   {math.exp(-2 * a):.6e}   {exact / math.exp(-2 * a):.4f}")
        check_close(f"exact T = 1/cosh²(κa) at a = {a}", exact, 1 / math.cosh(a) ** 2, 1e-14)
        check_close(f"wkb_transmission on a grid = exp(−2κa) at a = {a}", wkb / math.exp(-2 * a), 1.0, 1e-4)
    check_close("thick-barrier limit: exact/WKB → 16E(V0 − E)/V0² = 4",
                float(course.barrier_transmission(0.5, 1.0, 5.0)) / math.exp(-10.0), 4.0, 1e-3)

    # smooth barrier V₀ sech²(αx): WKB exponent and exact T are both closed forms
    v0, al, e = 1.0, 0.5, 0.5
    k = math.sqrt(2 * e)
    s = math.sqrt(2 * v0 / al**2 - 0.25)
    t_exact = math.sinh(np.pi * k / al) ** 2 / (math.sinh(np.pi * k / al) ** 2 + math.cosh(np.pi * s) ** 2)
    t_wkb_closed = math.exp(-2 * np.pi * (math.sqrt(2 * v0) - k) / al)
    xs = np.linspace(-30.0, 30.0, 600001)
    t_wkb = course.wkb_transmission(e, xs, v0 / np.cosh(al * xs) ** 2)
    xe = np.linspace(-30.0, 30.0, 6001)
    xm = (xe[:-1] + xe[1:]) / 2
    t_stair = course.transfer_matrix_scattering(e, xe, np.r_[0.0, v0 / np.cosh(al * xm) ** 2, 0.0])[1]
    print(f"  V0 sech²(x/2), E = 0.5: exact T = {t_exact:.6e}, 6000-step staircase {t_stair:.6e}, "
          f"WKB {t_wkb:.6e} (exact/WKB {t_exact / t_wkb:.4f})")
    check_close("staircase transfer matrix / exact sech² formula", t_stair / t_exact, 1.0, 1e-5)
    check_close("wkb_transmission / closed-form WKB exponent", t_wkb / t_wkb_closed, 1.0, 1e-6)
    # the factor exact/WKB barely depends on E: it comes from the -1/4 in s
    def sech2_ratio(en):
        kk = math.sqrt(2 * en)
        sh2 = math.sinh(np.pi * kk / al) ** 2
        return sh2 / (sh2 + math.cosh(np.pi * s) ** 2) / math.exp(-2 * np.pi * (math.sqrt(2 * v0) - kk) / al)
    ratios = [sech2_ratio(en) for en in (0.1, 0.3, 0.5)]
    approx = math.exp(np.pi * al / (4 * math.sqrt(2 * v0)))
    print(f"  exact/WKB at E = 0.1, 0.3, 0.5: {ratios[0]:.4f}, {ratios[1]:.4f}, {ratios[2]:.4f};"
          f" exp(pi alpha/(4 sqrt(2 V0))) = {approx:.4f}")
    check("exact/WKB within 0.01 of exp(pi alpha/(4 sqrt(2 V0))) at E = 0.1, 0.3, 0.5",
          max(abs(r - approx) for r in ratios) < 0.01)

    # --- (d) resonant tunneling through two barriers (V₀ = 1, widths 2, gap 3)
    def t_double(en):
        return course.transfer_matrix_scattering(en, [0.0, 2.0, 5.0, 7.0], [0.0, 1.0, 0.0, 1.0, 0.0])[1]
    scan = np.linspace(0.05, 0.6, 1101)
    i = int(np.argmax([t_double(en) for en in scan]))
    res = optimize.minimize_scalar(lambda en: -t_double(en), bracket=(scan[i - 1], scan[i], scan[i + 1]), tol=1e-10)
    t_single = float(course.barrier_transmission(res.x, 1.0, 2.0))
    print(f"  double barrier: first resonance E = {res.x:.6f}, T = {-res.fun:.8f}; "
          f"one barrier alone T = {t_single:.6f}")
    check_close("symmetric double barrier: T = 1 at resonance", -res.fun, 1.0, 1e-8)
    check("two barriers transmit more than one, at resonance", -res.fun > 20 * t_single)

    # --- (e) SI: an electron at 1 eV on a 2 eV, 0.5 nm barrier; the STM gap
    me, hb, ev = course.M_E, course.HBAR, course.EV
    rr, tt = course.transfer_matrix_scattering(1 * ev, [0.0, 0.5e-9], [0.0, 2 * ev, 0.0], mass=me, hbar=hb)
    kappa = math.sqrt(2 * me * ev) / hb
    print(f"  electron, E = 1 eV, V0 = 2 eV, a = 0.5 nm: κ = {kappa * 1e-9:.4f} /nm, T = {tt:.6f}")
    check_close("T = 1/cosh²(κa) in SI", tt, 1 / math.cosh(kappa * 0.5e-9) ** 2, 1e-12)
    ry_a0sq = course.HARTREE_EV / 2 * (course.A0 * 1e10) ** 2       # ħ²/(2m_e) in eV Å²
    kappa_stm = math.sqrt(2 * me * 4.5 * ev) / hb
    print(f"  STM gap, work function 4.5 eV: κ = {kappa_stm * 1e-9:.4f} /nm, "
          f"current falls by e^(2κ·1 Å) = {math.exp(2 * kappa_stm * 1e-10):.3f} per ångström")
    check_close("κ = √(φ/(Ry·a0²)) in 1/Å", kappa_stm * 1e-10, math.sqrt(4.5 / ry_a0sq), 1e-9)

    exercise_answers()
    r_drop, t_drop = course.step_coefficients(1.0, -3.0)
    print(f"  1. drop V0 = −3E: R = {r_drop:.6f}, T = {t_drop:.6f}")
    check_close("1. R = ((1 − 2)/(1 + 2))² = 1/9", float(r_drop), 1 / 9, 1e-14)
    t_top = float(course.barrier_transmission(1.0, 1.0, 1.0))
    t_near = course.transfer_matrix_scattering(1.0 + 1e-7, [0.0, 1.0], [0.0, 1.0, 0.0])[1]
    print(f"  2. E = V0 = 1, a = 1: T = {t_top:.6f} (transfer matrix at E = V0 + 1e-7: {t_near:.6f})")
    check_close("2. barrier_transmission's E = V0 branch: 1/(1 + V0a²/2) = 2/3", t_top, 2 / 3, 1e-14)
    check_close("2. transfer matrix approaches the limit", t_near, 2 / 3, 5e-8)
    half = math.exp(2 * kappa_stm * 0.5e-10)
    print(f"  3. STM: 0.5 Å closer multiplies the current by {half:.3f}")
    check_close("3. factor per 0.5 Å vs exp(2κ·0.5 Å), κ = √(φ/(Ry·a0²))", half,
                math.exp(math.sqrt(4.5 / ry_a0sq) * 1.0), 1e-9)

def chapter_7():
    from scipy import linalg

    # --- (a) spectral theorem and U(t) for a random 6×6 Hermitian H (seed 7)
    h6 = course.random_hermitian(6, seed=7)
    w, v = linalg.eigh(h6)
    eye = np.eye(6)
    print(f"  random Hermitian 6×6 (seed 7): eigenvalues {np.array2string(w, precision=4, floatmode='fixed')}")
    check("completeness: Σ|n⟩⟨n| = 1 to 1e-13", np.max(np.abs(v @ course.dagger(v) - eye)) < 1e-13)
    check("spectral theorem: Σ E_n|n⟩⟨n| = H to 1e-13", np.max(np.abs((v * w) @ course.dagger(v) - h6)) < 1e-13)
    u = course.unitary_propagator(h6, 2.5)
    check("U(2.5) from the eigendecomposition = scipy expm(−iHt) to 1e-12",
          np.max(np.abs(u - linalg.expm(-2.5j * h6))) < 1e-12)
    check("U†U = 1 to 1e-13", np.max(np.abs(course.dagger(u) @ u - eye)) < 1e-13)
    check("U(1)U(1.5) = U(2.5) to 1e-12",
          np.max(np.abs(course.unitary_propagator(h6, 1.0) @ course.unitary_propagator(h6, 1.5) - u)) < 1e-12)
    psi0 = eye[0].astype(complex)
    check("core evolve(H, ψ, t) = U(t)ψ to 1e-12", np.max(np.abs(course.evolve(h6, psi0, 2.5) - u @ psi0)) < 1e-12)

    # --- (b) Rabi oscillations, Ω = 1, Δ = 0.5 (ħ = 1)
    rabi, det = 1.0, 0.5
    hr = course.rabi_hamiltonian(rabi, det)
    ts = np.linspace(0.0, 20.0, 401)
    g = np.array([1.0, 0.0], dtype=complex)
    p_num = np.array([abs(course.evolve(hr, g, t)[1]) ** 2 for t in ts])
    p_formula = course.rabi_probability(ts, rabi, det)
    w_gen = math.sqrt(rabi**2 + det**2)
    t_peak = np.pi / w_gen
    print(f"  Rabi, Ω = {rabi}, Δ = {det}: generalized frequency √(Ω²+Δ²) = {w_gen:.6f}, "
          f"P_max = Ω²/(Ω²+Δ²) = {rabi**2 / w_gen**2:.4f} at t = π/√(Ω²+Δ²) = {t_peak:.6f}")
    check("numerical evolution = Rabi formula on 401 times to 1e-12", np.max(np.abs(p_num - p_formula)) < 1e-12)
    p_peak = abs(course.evolve(hr, g, t_peak)[1]) ** 2
    check_close("evolved P at t = π/√(Ω²+Δ²) = Ω²/(Ω²+Δ²)", p_peak, 0.8, 1e-12)
    p_pi = abs(course.evolve(course.rabi_hamiltonian(1.0, 0.0), g, np.pi)[1]) ** 2
    print(f"  on resonance, a π pulse (Ωt = π): P = {p_pi:.12f}")
    check_close("π pulse on resonance gives full inversion", p_pi, 1.0, 1e-12)

    # --- (c) avoided crossing: H(ε) = [[ε/2, V], [V, −ε/2]], V = 0.3
    vc = 0.3
    eps = np.linspace(-2.0, 2.0, 4001)
    gaps = np.array([np.diff(np.linalg.eigvalsh(np.array([[e / 2, vc], [vc, -e / 2]])))[0] for e in eps])
    lo, hi = course.two_level_energies(eps / 2, -eps / 2, vc)
    print(f"  avoided crossing, V = {vc}: minimum gap {gaps.min():.6f} at ε = 0; "
          f"gap at ε = ±2: {gaps[-1]:.6f}")
    check_close("minimum gap = 2|V|", float(gaps.min()), 2 * vc, 1e-12)
    check("the minimum sits at ε = 0", abs(eps[np.argmin(gaps)]) < 1e-12)
    check("closed-form E₊ − E₋ = numerical gap on all 4001 points", np.max(np.abs(hi - lo - gaps)) < 1e-12)
    check_close("far from the crossing the gap → |ε| (√(4 + 4·0.09) at ε = 2)", float(gaps[-1]),
                math.sqrt(4 + 4 * vc**2), 1e-12)
    check("at ε = 2 the gap is within 5% of the diabatic |ε|", abs(gaps[-1] / 2 - 1) < 0.05)

    # --- (d) the phase of an eigenvector is a convention
    v_h = linalg.eigh(h6)[1]
    w_e, v_e = np.linalg.eig(h6)
    v_e = v_e[:, np.argsort(w_e.real)]
    overlaps = np.abs(np.sum(v_h.conj() * v_e, axis=0))
    check("eigh and eig give the same rays: |⟨v_eigh|v_eig⟩| = 1 for every column",
          np.max(np.abs(overlaps - 1)) < 1e-12)
    check("projectors |v⟩⟨v| agree to 1e-12 (gauge invariant)",
          max(np.max(np.abs(np.outer(v_h[:, j], v_h[:, j].conj()) - np.outer(v_e[:, j], v_e[:, j].conj())))
              for j in range(6)) < 1e-12)
    check("after fix_eigenvector_gauge the vectors agree to 1e-12",
          np.max(np.abs(course.fix_eigenvector_gauge(v_h) - course.fix_eigenvector_gauge(v_e))) < 1e-12)

    exercise_answers()
    p_eq = float(course.rabi_probability(np.pi / math.sqrt(2), 1.0, 1.0))
    p_ev = abs(course.evolve(course.rabi_hamiltonian(1.0, 1.0), g, np.pi / math.sqrt(2))[1]) ** 2
    print(f"  2. Δ = Ω = 1: P_max = {p_eq:.6f} at t = π/√2 = {np.pi / math.sqrt(2):.6f}")
    check_close("2. P_max at Δ = Ω is 1/2 (evolution)", p_ev, 0.5, 1e-12)
    vecs = np.linalg.eigh(np.array([[0.3, 0.3], [0.3, -0.3]]))[1]
    weight = abs(vecs[1, 0]) ** 2
    print(f"  3. ε = 2V: lower state has weight {weight:.6f} on |2⟩")
    check_close("3. weight = (1 + 1/√2)/2", weight, (1 + 1 / math.sqrt(2)) / 2, 1e-12)
    om_si = 2 * np.pi * 1e6                       # Ω/2π = 1 MHz, in rad/s
    p_si = abs(course.evolve(course.rabi_hamiltonian(om_si, 0.0, hbar=course.HBAR), g, 0.5e-6,
                             hbar=course.HBAR)[1]) ** 2
    print(f"  4. Ω/2π = 1 MHz: π pulse = π/Ω = {np.pi / om_si * 1e6:.3f} μs; P after 0.5 μs = {p_si:.10f}")
    check_close("4. SI evolution over 0.5 μs gives full inversion", p_si, 1.0, 1e-12)

def chapter_8():
    import itertools
    from scipy import constants as sc
    from scipy import linalg

    # --- (a) Pauli algebra σᵢσⱼ = δᵢⱼ + i εᵢⱼₖ σₖ, all nine products
    levi = np.zeros((3, 3, 3))
    for perm in itertools.permutations(range(3)):
        levi[perm] = np.linalg.det(np.eye(3)[list(perm)])
    dev = max(np.max(np.abs(course.PAULI[i] @ course.PAULI[j]
                            - (i == j) * course.SIGMA_0
                            - 1j * sum(levi[i, j, k] * course.PAULI[k] for k in range(3))))
              for i in range(3) for j in range(3))
    print(f"  max |σᵢσⱼ − δᵢⱼ − iεᵢⱼₖσₖ| over the 9 products: {dev:.1e}")
    check("Pauli product rule holds exactly", dev == 0.0)
    sx, sy, sz = course.spin_operators()
    check("[S_x, S_y] = iħS_z (ħ = 1), exactly", np.max(np.abs(course.commutator(sx, sy) - 1j * sz)) == 0.0)
    check("S² = (3/4)ħ² · 1, exactly", np.max(np.abs(sx @ sx + sy @ sy + sz @ sz - 0.75 * np.eye(2))) == 0.0)

    # --- (b) states on the Bloch sphere: θ = 60°, φ = 0.4
    th, ph = np.pi / 3, 0.4
    st = course.spin_state(th, ph)
    n_hat = np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])
    n_sigma = sum(c * s for c, s in zip(n_hat, course.PAULI))
    p_up = abs(st[0]) ** 2
    print(f"  |n+⟩ at θ = 60°: P(S_z = +ħ/2) = {p_up:.6f}; Bloch vector {np.array2string(course.bloch_vector(st), precision=6, floatmode='fixed')}")
    check_close("P(+z) = cos²(θ/2)", p_up, math.cos(th / 2) ** 2, 1e-14)
    check("n̂·σ |n+⟩ = +|n+⟩", np.max(np.abs(n_sigma @ st - st)) < 1e-14)
    check("Bloch vector of |n+⟩ is n̂", np.max(np.abs(course.bloch_vector(st) - n_hat)) < 1e-14)

    # --- (c) sequential Stern–Gerlach: prepare +z, filter +x, measure z
    up = np.array([1.0, 0.0], dtype=complex)
    after_x = course.spin_projector(np.pi / 2, 0.0) @ up
    p_x = np.vdot(after_x, after_x).real
    p_down = np.vdot(course.spin_projector(np.pi, 0.0) @ after_x, course.spin_projector(np.pi, 0.0) @ after_x).real
    p_upz = np.vdot(course.spin_projector(0.0, 0.0) @ after_x, course.spin_projector(0.0, 0.0) @ after_x).real
    print(f"  z+ → x filter passes {p_x:.4f}; then z: +z {p_upz:.4f}, −z {p_down:.4f} of the original beam")
    check_close("fraction through the x filter = 1/2", p_x, 0.5, 1e-14)
    check_close("fraction ending as −z = ½·½", p_down, 0.25, 1e-14)
    check("without the x filter, −z fraction = 0 (to 1e-30)",
          float(np.linalg.norm(course.spin_projector(np.pi, 0.0) @ up) ** 2) < 1e-30)

    # --- (d) rotations and the spinor sign
    axis = [1.0, 1.0, 0.0]
    n_ax = np.array(axis) / math.sqrt(2)
    print("  rotation about (1,1,0)/√2:   angle   R₀₀ = cos(angle/2)")
    for ang, want in ((np.pi / 2, math.cos(np.pi / 4)), (2 * np.pi, -1.0), (4 * np.pi, 1.0)):
        r = course.spin_rotation(ang, axis)
        r_exp = linalg.expm(-0.5j * ang * sum(c * s for c, s in zip(n_ax, course.PAULI)))
        print(f"                              {ang / np.pi:3.1f}π     {r[0, 0].real:+.6f}")
        check(f"R({ang / np.pi:.1f}π) = expm(−i angle n̂·σ/2) to 1e-14", np.max(np.abs(r - r_exp)) < 1e-14)
        check_close(f"R({ang / np.pi:.1f}π)₀₀ = cos(angle/2)", r[0, 0].real, want, 1e-14)
    check("R(2π) = −1 to 1e-15", np.max(np.abs(course.spin_rotation(2 * np.pi, axis) + np.eye(2))) < 1e-15)
    check("R_y(θ)|+z⟩ = |n̂(θ, 0)+⟩", np.max(np.abs(course.spin_rotation(th, [0, 1, 0]) @ up - course.spin_state(th, 0.0))) < 1e-15)

    # --- (e) Larmor precession, H = ω S_z, ω = 2π (one period per time unit)
    om = 2 * np.pi
    hz = om * sz
    plus_x = course.spin_state(np.pi / 2, 0.0)
    worst = 0.0
    for t in (0.1, 0.25, 0.5, 0.8):
        b = course.bloch_vector(course.evolve(hz, plus_x, t))
        worst = max(worst, np.max(np.abs(b - [np.cos(om * t), np.sin(om * t), 0.0])))
    check("⟨σ⟩(t) = (cos ωt, sin ωt, 0) to 1e-13", worst < 1e-13)
    one_turn = course.evolve(hz, plus_x, 1.0)
    print(f"  after one Larmor period: Bloch vector back to (1, 0, 0), state ratio ψ(T)/ψ(0) = "
          f"{np.array2string((one_turn / plus_x).real, precision=6, floatmode='fixed')}")
    check("Bloch vector at t = T is (1, 0, 0) to 1e-13", np.max(np.abs(course.bloch_vector(one_turn) - [1, 0, 0])) < 1e-13)
    check("ψ(T) = −ψ(0) after one full precession", np.max(np.abs(one_turn + plus_x)) < 1e-13)
    check("ψ(2T) = +ψ(0) after two", np.max(np.abs(course.evolve(hz, plus_x, 2.0) - plus_x)) < 1e-13)

    # --- (f) gyromagnetic ratios from g-factors (CODATA 2022)
    g_e = sc.physical_constants["electron g factor"][0]
    g_p = sc.physical_constants["proton g factor"][0]
    gam_e = course.gyromagnetic_ratio(g_e, course.MU_B)
    gam_p = course.gyromagnetic_ratio(g_p, course.MU_N)
    f_e = course.larmor_frequency(gam_e, 1.0)
    f_p = course.larmor_frequency(gam_p, 1.0)
    print(f"  electron: g = {g_e:.8f}, γ/2π = {f_e / 1e9:.6f} GHz/T; at 0.35 T: {course.larmor_frequency(gam_e, 0.35) / 1e9:.4f} GHz")
    print(f"  proton:   g = {g_p:.8f}, γ/2π = {f_p / 1e6:.5f} MHz/T; at 3 T: {course.larmor_frequency(gam_p, 3.0) / 1e6:.3f} MHz")
    print(f"  γ_e/γ_p = {gam_e / gam_p:.3f}")
    check_close("electron γ/2π vs CODATA listed value (MHz/T)", f_e / 1e6,
                sc.physical_constants["electron gyromag. ratio in MHz/T"][0], 1e-4)
    check_close("proton γ/2π vs CODATA listed value (MHz/T)", f_p / 1e6,
                sc.physical_constants["proton gyromag. ratio in MHz/T"][0], 1e-7)
    check_close("γ_e/γ_p vs CODATA γ_e/γ_p (listed ratios)", gam_e / gam_p,
                sc.physical_constants["electron gyromag. ratio"][0]
                / sc.physical_constants["proton gyromag. ratio"][0], 1e-5)

    exercise_answers()
    p_tilt = float(abs(np.vdot(course.spin_state(np.radians(120), 0.0), up)) ** 2)
    print(f"  1. analyzer at 120° to +z: P(+) = {p_tilt:.6f}")
    check_close("1. cos²(60°) = 1/4", p_tilt, 0.25, 1e-14)
    n_filters = 9
    state, total = up, 1.0
    for k in range(1, n_filters + 1):
        proj = course.spin_projector(k * np.pi / n_filters, 0.0)
        state = proj @ state
    total = np.vdot(state, state).real
    print(f"  2. {n_filters} filters stepping from +z to −z: transmitted {total:.6f}")
    check_close("2. cos^(2N)(π/2N) with N = 9", total, math.cos(np.pi / (2 * n_filters)) ** (2 * n_filters), 1e-13)
    gam_n = course.gyromagnetic_ratio(sc.physical_constants["neutron g factor"][0], course.MU_N)
    t_neutron = 1 / course.larmor_frequency(gam_n, 0.01)
    print(f"  3. neutron in 10 mT: γ/2π = {course.larmor_frequency(gam_n, 1.0) / 1e6:.4f} MHz/T, "
          f"one 2π precession takes {t_neutron * 1e6:.4f} μs, a 4π one {2 * t_neutron * 1e6:.4f} μs")
    check_close("3. period vs CODATA γ_n/2π (in μs)", t_neutron * 1e6,
                1 / (sc.physical_constants["neutron gyromag. ratio in MHz/T"][0] * 0.01), 1e-6)

def chapter_9():
    from fractions import Fraction

    # --- the algebra for j = 1, 3/2, 2 ----------------------------------------
    print("angular-momentum matrices (units of hbar), basis m = j..-j:")
    for j in (1, 1.5, 2):
        jx, jy, jz = course.angular_momentum_matrices(j)
        err = max(np.abs(course.commutator(jx, jy) - 1j * jz).max(),
                  np.abs(course.commutator(jy, jz) - 1j * jx).max(),
                  np.abs(course.commutator(jz, jx) - 1j * jy).max())
        j2 = jx @ jx + jy @ jy + jz @ jz
        casimir = np.linalg.eigvalsh(j2)
        spec_jx = np.linalg.eigvalsh(jx)
        print(f"  j = {str(Fraction(j)):>3}: dim {jx.shape[0]}, J^2 eigenvalues "
              f"{casimir.min():.6f}..{casimir.max():.6f}, J_x spectrum "
              + " ".join(f"{round(e, 4) + 0.0:+.4f}" for e in spec_jx[::-1]))
        check(f"j = {Fraction(j)}: [J_i, J_j] = i eps_ijk J_k to 1e-13", err < 1e-13)
        check(f"j = {Fraction(j)}: J^2 = j(j+1) = {j * (j + 1):g} times the identity",
              np.abs(j2 - j * (j + 1) * np.eye(jx.shape[0])).max() < 1e-13)
        check(f"j = {Fraction(j)}: J_x has the J_z spectrum j..-j (rotational symmetry)",
              np.allclose(spec_jx[::-1], j - np.arange(jx.shape[0]), atol=1e-12))
    sx, sy, sz = course.angular_momentum_matrices(0.5)
    check("j = 1/2: (J_x, J_y, J_z) = sigma/2 (Chapter 8's Pauli matrices)",
          all(np.allclose(2 * s, p) for s, p in zip((sx, sy, sz), course.PAULI)))

    # --- spherical harmonics: orthonormality and the differential L+ ----------
    gram, labels = course.spherical_harmonic_gram(4)
    dev = np.abs(gram - np.eye(len(labels))).max()
    print(f"spherical harmonics l <= 4: {len(labels)} functions, quadrature "
          f"{4 + 2} x {2 * 4 + 2} points, max |G - I| {'below' if dev < 1e-13 else 'ABOVE'} 1e-13")
    check("(lmax + 1)^2 = 25 harmonics for lmax = 4", len(labels) == 25)
    check("int Y*_lm Y_l'm' dOmega = delta (Gauss-Legendre x trapezoid, exact)", dev < 1e-13)
    th, ph = 0.7, 1.9
    y10 = course.spherical_harmonic(1, 0, th, ph)
    y11 = course.spherical_harmonic(1, 1, th, ph)
    check_close("Y_1^0(0.7, 1.9) = sqrt(3/4pi) cos(theta)", y10.real,
                math.sqrt(3 / (4 * math.pi)) * math.cos(th), 1e-14)
    check("Y_1^1 = -sqrt(3/8pi) sin(theta) e^{i phi} (Condon-Shortley sign)",
          abs(y11 + math.sqrt(3 / (8 * math.pi)) * math.sin(th) * np.exp(1j * ph)) < 1e-14)
    # L+ = e^{i phi}(d/dtheta + i cot(theta) d/dphi) applied by central differences
    l, m, d = 2, 0, 1e-5
    theta = np.linspace(0.3, 2.8, 6)
    y = lambda t, p: course.spherical_harmonic(l, m, t, p)
    dth = (y(theta + d, ph) - y(theta - d, ph)) / (2 * d)
    dph = (y(theta, ph + d) - y(theta, ph - d)) / (2 * d)
    lplus = np.exp(1j * ph) * (dth + 1j / np.tan(theta) * dph)
    ratio = lplus / course.spherical_harmonic(l, m + 1, theta, ph)
    jp, _ = course.angular_momentum_ladders(2)
    print(f"L+ Y_2^0 / Y_2^1 by finite differences: {ratio.real.mean():.8f} "
          f"(matrix element <2,1|L+|2,0> = {jp[1, 2].real:.8f})")
    check_close("differential L+ Y_2^0 = sqrt(6) Y_2^1", ratio.real.mean(), math.sqrt(6), 1e-8)
    check("the matrix element agrees: <2,1|J+|2,0> = sqrt(6)", abs(jp[1, 2] - math.sqrt(6)) < 1e-14)

    # --- the radial equation: 3D isotropic oscillator -------------------------
    print("3D oscillator V = r^2/2 (hbar = m = omega = 1), radial FD, r_max = 10, n = 1500:")
    levels = {}
    for l in range(3):
        w, _, r, h = course.radial_levels_uniform(lambda r: 0.5 * r**2, l, 10.0, 1500, k=3)
        levels[l] = w
        print(f"  l = {l}: " + "  ".join(f"{e:.6f}" for e in w)
              + "   exact " + "  ".join(f"{2 * nr + l + 1.5:.1f}" for nr in range(3)))
        exact = np.array([2 * nr + l + 1.5 for nr in range(3)])
        check(f"l = {l}: E = 2 n_r + l + 3/2 to 1e-4 (h = {h:.5f})", np.abs(w - exact).max() < 1e-4)
    gap = abs(levels[0][1] - levels[2][0])
    print(f"  accidental degeneracy N = 2: E(n_r=1, l=0) - E(n_r=0, l=2) = {gap:.1e}")
    check("l = 0 and l = 2 agree at E = 7/2 to the O(h^2) discretization error", gap < 1e-4)

    # --- where intuition fails: the vector-model cone and Delta L_x -----------
    print("vector model: L can never point along z")
    for l in (1, 2, 10):
        ang = math.degrees(course.vector_model_angle(l, l))
        jx, jy, jz = course.angular_momentum_matrices(l)
        top = np.zeros(2 * l + 1); top[0] = 1                  # |l, m = l>
        dlx = math.sqrt(course.expectation(jx @ jx, top).real - course.expectation(jx, top).real ** 2)
        dly = math.sqrt(course.expectation(jy @ jy, top).real)
        print(f"  l = {l:2d}, m = l: cone angle {ang:.2f} deg, Delta L_x = {dlx:.4f} hbar, "
              f"Delta L_x Delta L_y = {dlx * dly:.4f} hbar^2")
        check_close(f"l = {l}: cone angle arccos(l/sqrt(l(l+1)))", ang,
                    math.degrees(math.atan(1 / math.sqrt(l))), 1e-10)
        check_close(f"l = {l}: Delta L_x = hbar sqrt(l/2)", dlx, math.sqrt(l / 2), 1e-12)
        check_close(f"l = {l}: Robertson bound |<L_z>|/2 = l/2 saturated", dlx * dly, l / 2, 1e-12)

    exercise_answers()
    jx, _, _ = course.angular_momentum_matrices(1)
    w, v = np.linalg.eigh(jx)
    probs = np.abs(v[:, -1]) ** 2
    print(f"  Ex 2: J_x = +1 eigenvector, P(m = 1, 0, -1) = {probs[0]:.4f} {probs[1]:.4f} {probs[2]:.4f}")
    check("Ex 2: P = 1/4, 1/2, 1/4", np.allclose(probs, [0.25, 0.5, 0.25], atol=1e-12))
    jx, _, _ = course.angular_momentum_matrices(2)
    state = np.zeros(5); state[1] = 1                          # |2, m = 1>
    lx2 = course.expectation(jx @ jx, state).real
    print(f"  Ex 3: <L_x^2> in |2,1> = {lx2:.6f} hbar^2")
    check_close("Ex 3: <L_x^2> = (l(l+1) - m^2)/2 = 5/2", lx2, 2.5, 1e-12)
    count = sum(2 * l + 1 for nr in range(4) for l in range(4) if 2 * nr + l == 3)
    print(f"  Ex 4: degeneracy of the 3D oscillator level N = 3: {count}")
    check("Ex 4: (N+1)(N+2)/2 = 10", count == 10)

def chapter_10():
    from scipy import constants as sc
    from scipy import integrate

    # --- scales: Bohr radius and Rydberg energy from the SI formulas ----------
    k_e = 1 / (4 * math.pi * sc.epsilon_0)
    a0_si = course.HBAR**2 / (k_e * course.M_E * course.E_CHARGE**2)
    ry_si = k_e**2 * course.M_E * course.E_CHARGE**4 / (2 * course.HBAR**2) / course.EV
    print(f"Bohr radius a0 = hbar^2/(k_e m_e e^2) = {a0_si * 1e10:.8f} angstrom")
    print(f"Rydberg energy m_e e^4 k_e^2/(2 hbar^2) = {ry_si:.6f} eV; E_1 = {course.hydrogen_energy_ev(1):.6f} eV")
    check_close("a0 from SI constants vs CODATA (angstrom)", a0_si * 1e10, course.A0 * 1e10, 1e-8)
    check_close("R_inf hc vs hartree/2 (eV)", ry_si, course.RYDBERG_EV, 1e-6)
    check_close("R_inf hc vs scipy's Rydberg constant times hc (eV)", course.RYDBERG_EV,
                sc.Rydberg * sc.h * sc.c / sc.eV, 1e-8)
    e1_h = course.hydrogen_energy_ev(1, nuclear_mass=course.M_P)
    print(f"reduced mass: mu/m_e = {course.reduced_mass_factor(course.M_P):.9f}, "
          f"hydrogen E_1 = {e1_h:.6f} eV (shift {e1_h - course.hydrogen_energy_ev(1):+.6f} eV)")
    check_close("hydrogen E_1 = -R_inf hc m_p/(m_p + m_e) (eV)", e1_h,
                -sc.Rydberg * sc.h * sc.c / sc.eV * sc.m_p / (sc.m_p + sc.m_e), 1e-8)
    check_close("He+ (Z = 2, infinite mass) E_1 = 4 x 13.6057 eV", course.hydrogen_energy_ev(1, z=2),
                -4 * sc.Rydberg * sc.h * sc.c / sc.eV, 1e-7)

    # --- spectral lines, vacuum and air ---------------------------------------
    print("lines of hydrogen (Bohr levels with reduced mass):")
    for name, lo, up in (("Lyman alpha", 1, 2), ("Balmer H-alpha", 2, 3), ("Balmer H-beta", 2, 4)):
        lam = course.hydrogen_line_nm(lo, up)
        r_h = sc.Rydberg / (1 + sc.m_e / sc.m_p)
        if lam < 200:                                        # vacuum UV: no air wavelength
            print(f"  {name:15s} {up}->{lo}: vacuum {lam:.3f} nm (vacuum UV: no air wavelength)")
            check_close(f"{name}: 1/lambda = R_H (1/{lo}^2 - 1/{up}^2) with scipy's R_inf (nm)", lam,
                        1e9 / (r_h * (1 / lo**2 - 1 / up**2)), 1e-8)
            try:
                course.air_refractive_index(lam)
                refused = False
            except ValueError:
                refused = True
            check(f"{name}: air_refractive_index refuses {lam:.3f} nm (valid from 200 nm)", refused)
            continue
        n_air = course.air_refractive_index(lam)
        print(f"  {name:15s} {up}->{lo}: vacuum {lam:.3f} nm, standard air {lam / n_air:.3f} nm (n - 1 = {n_air - 1:.4e})")
        check_close(f"{name}: 1/lambda = R_H (1/{lo}^2 - 1/{up}^2) with scipy's R_inf (nm)", lam,
                    1e9 / (r_h * (1 / lo**2 - 1 / up**2)), 1e-8)
        s2 = (1e3 / lam) ** 2                                # Edlen (1966), an older fit
        n_edlen = 1 + 1e-8 * (8342.13 + 2406030 / (130 - s2) + 15997 / (38.9 - s2))
        check_close(f"{name}: air wavelength vs Edlen (1966) (nm)", lam / n_air, lam / n_edlen, 1e-4)

    # --- radial functions: normalization, <r>, nodes --------------------------
    print("radial functions R_nl (atomic units): normalization and <r> by quadrature")
    for n, l in ((1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2)):
        rr = lambda r, p: course.hydrogen_radial_function(n, l, r) ** 2 * r**p
        norm = integrate.quad(rr, 0, np.inf, args=(2,))[0]
        mean_r = integrate.quad(rr, 0, np.inf, args=(3,))[0]
        print(f"  {n}{'spd'[l]}: norm {norm:.10f}, <r> = {mean_r:.8f} a0 "
              f"(closed form {course.hydrogen_mean_radius(n, l):g})")
        check_close(f"{n}{'spd'[l]}: int R^2 r^2 dr = 1", norm, 1.0, 1e-10)
        check_close(f"{n}{'spd'[l]}: <r> = (3n^2 - l(l+1))/2", mean_r, course.hydrogen_mean_radius(n, l), 1e-8)

    # --- the numerical radial solver on a logarithmic grid --------------------
    coulomb = lambda r: -1.0 / r
    print("log-grid radial solver, r in [1e-8, 200] a0: E_nl + 1/(2n^2) (hartree)")
    sols = {}
    for l in range(4):
        e1, u1, r1, dx1 = course.radial_levels_log(coulomb, l, k=4 - l if l < 3 else 1, n=3999)
        e2, u2, r2, dx2 = course.radial_levels_log(coulomb, l, k=4 - l if l < 3 else 1, n=7999)
        sols[l] = e2
        if l == 0:
            e1_1s, e2_1s = e1[0], e2[0]
        exact = -0.5 / np.arange(l + 1, l + 1 + e1.size) ** 2
        rich = (4 * e2 - e1) / 3
        for i in range(e1.size):
            nn = l + 1 + i
            nodes = course.count_radial_nodes(u2[:, i])
            print(f"  {nn}{'spdf'[l]}: dx = {dx1:.5f}: {e1[i] - exact[i]:+.3e}   dx/2: {e2[i] - exact[i]:+.3e}"
                  f"   ratio {(e1[i] - exact[i]) / (e2[i] - exact[i]):.3f}   Richardson {rich[i] - exact[i]:+.2e}"
                  f"   nodes {nodes}")
            check(f"{nn}{'spdf'[l]}: radial nodes = n - l - 1 = {nn - l - 1}", nodes == nn - l - 1)
            if l == 0:      # s waves keep the hard-wall shift 2 r_min/n^3 (see below)
                check_close(f"{nn}s: Richardson E - 2 r_min/n^3 = -1/(2n^2) to 1e-11 hartree",
                            rich[i] - 2e-8 / nn**3, exact[i], 1e-11, digits=12)
            else:
                check_close(f"{nn}{'spdf'[l]}: Richardson E = -1/(2n^2) to 1e-11 hartree",
                            rich[i], exact[i], 1e-11, digits=12)
        wall = 2e-8 / (l + 1) ** 3 if l == 0 else 0.0       # hard wall at r_min (s waves only)
        check_close(f"l = {l}: error ratio for dx -> dx/2, wall shift removed (second order: 4)",
                    (e1[0] - exact[0] - wall) / (e2[0] - exact[0] - wall), 4.0, 0.01, digits=7)
    # the residual after Richardson is the hard wall at r_min: (1/2) u'(0)^2 r_min = 2 r_min/n^3
    check_close("1s residual after Richardson = wall shift 2 r_min = 2e-8 hartree",
                (4 * e2_1s - e1_1s) / 3 + 0.5, 2e-8, 2e-10, digits=7)
    levels = sorted((round(e, 5), 2 * l + 1) for l, es in sols.items() for e in es)
    for n in range(1, 5):
        deg = sum(g for e, g in levels if abs(e + 0.5 / n**2) < 1e-5)
        print(f"  n = {n}: degeneracy from the computed levels (sum of 2l + 1) = {deg}")
        check(f"n = {n}: degeneracy n^2 = {n * n}", deg == n * n)

    # --- where it fails: a uniform grid from r = 0 and the cusp ---------------
    print("uniform grid from r = 0 (h = 0.02, r_max = 30): error E_h - E")
    for l, nn, coeff, label in ((0, 1, 1 / 8, "+h^2/8 (cusp term dominates)"),
                                (1, 2, -1 / 384, "-h^2/384")):
        w, _, _, h = course.radial_levels_uniform(coulomb, l, 30.0, 1499, k=1)
        err = w[0] + 0.5 / nn**2
        print(f"  {nn}{'sp'[l]}: E_h = {w[0]:.8f}, error {err:+.4e}, error/h^2 = {err / h**2:+.5f}, predicted {label}")
        check_close(f"{nn}{'sp'[l]}: uniform-grid error/h^2 vs -(1/24)[int u''^2 - 2Z u'(0)^2]",
                    err / h**2, coeff, 0.01 * abs(coeff))

    exercise_answers()
    # Ex 1: the 2 -> 1 line of He+, with the alpha-particle reduced mass
    m_alpha = sc.physical_constants["alpha particle mass"][0]
    lam_he = course.hydrogen_line_nm(1, 2, z=2, nuclear_mass=m_alpha)
    print(f"  Ex 1: He+ 2->1 line: {lam_he:.4f} nm")
    check_close("Ex 1: 1/lambda = 4 R_inf (3/4)/(1 + m_e/m_alpha) (nm)", lam_he,
                1e9 / (4 * sc.Rydberg * 0.75 / (1 + sc.m_e / m_alpha)), 1e-9)
    # Ex 2: the probability of finding the 1s electron beyond 2 a0: 13 e^-4
    p_out = integrate.quad(lambda r: course.hydrogen_radial_function(1, 0, r) ** 2 * r**2, 2, np.inf)[0]
    print(f"  Ex 2: P(r > 2 a0) in 1s = {p_out:.6f}")
    check_close("Ex 2: P(r > 2a0) = 13 e^-4", p_out, 13 * math.exp(-4), 1e-10)
    # Ex 3: fine structure (Dirac levels) moves the H-alpha components
    def _ch10_dirac(n, j):
        return -0.5 / n**2 * (1 + course.ALPHA**2 / n**2 * (n / (j + 0.5) - 0.75))
    comps = [(0.5, 0.5), (0.5, 1.5), (1.5, 0.5), (1.5, 1.5), (2.5, 1.5)]   # (j upper, j lower)
    bohr = 0.5 / 4 - 0.5 / 9
    lam = course.hydrogen_line_nm(2, 3)
    shifts = [lam * (bohr / (_ch10_dirac(3, ju) - _ch10_dirac(2, jl)) - 1) for ju, jl in comps]
    print(f"  Ex 3: fine-structure shifts of the H-alpha components: {min(shifts):+.4f} to {max(shifts):+.4f} nm")
    a2 = course.ALPHA**2 * lam * 72 / 5                # first order in alpha^2: -lam (72/5) dE_fs
    check_close("Ex 3: 3p3/2 -> 2s1/2 shift = -lam (72/5)(5/128 - 1/216) alpha^2 (nm)",
                min(shifts), -a2 * (5 / 128 - 1 / 216), 1e-6)
    check_close("Ex 3: 3s1/2 -> 2p3/2 shift = -lam (72/5)(1/128 - 1/72) alpha^2 (nm)",
                max(shifts), -a2 * (1 / 128 - 1 / 72), 1e-6)

def chapter_11():
    from scipy import optimize
    from scipy import constants as sc

    # --- Rayleigh-Schrodinger series for H = p^2/2 + x^2/2 + lam x^4 ----------
    order = 25
    size = 4 * order + 2                                 # x^4 reaches 4 quanta per order
    x, _ = course.oscillator_basis_xp(size + 4)
    x4 = np.linalg.matrix_power(x, 4)[:size, :size]
    c = course.rayleigh_schrodinger_series(np.arange(size) + 0.5, x4, order)
    print("RS coefficients of E_0(lam) = sum c_k lam^k (recursion in the number basis):")
    print("  " + "  ".join(f"c{k} = {c[k]:.6g}" for k in range(5)))
    for k, exact in ((1, 3 / 4), (2, -21 / 8), (3, 333 / 16), (4, -30885 / 128)):
        check_close(f"c_{k} (hand calculation / Bender-Wu)", c[k], exact, 1e-9 * abs(exact))
    k = order
    bw = (-1) ** (k + 1) * math.sqrt(6) / math.pi**1.5 * 3**k * math.gamma(k + 0.5) * (1 - 95 / (72 * k))
    print(f"  c{k} = {c[k]:.6e}; Bender-Wu large-order formula {bw:.6e} (ratio {c[k] / bw:.4f})")
    check_close(f"c_{k} / Bender-Wu asymptotics (factorial growth, alternating)", c[k] / bw, 1.0, 0.01, digits=7)

    # --- exact diagonalization vs second order --------------------------------
    print("ground energy: exact diagonalization (100 and 200 states) vs 1/2 + 3lam/4 - 21lam^2/8")
    known = {0.1: 0.559146327, 1.0: 0.803770651}      # literature values
    for lam in (0.01, 0.1, 1.0):
        e100 = course.quartic_oscillator_levels(lam, size=100, k=1)[0]
        e200 = course.quartic_oscillator_levels(lam, size=200, k=1)[0]
        pt2 = 0.5 + 0.75 * lam - 21 / 8 * lam**2
        print(f"  lam = {lam:<5}: exact {e200:.9f}, second order {pt2:.7f}, error {pt2 - e200:+.3e}")
        check(f"lam = {lam}: basis converged (100 vs 200 states agree to 1e-12)", abs(e100 - e200) < 1e-12)
        if lam in known:
            check_close(f"lam = {lam}: E_0 vs the literature value", e200, known[lam], 1e-9)
    e01 = course.quartic_oscillator_levels(0.1, size=200, k=1)[0]
    terms = c * 0.1 ** np.arange(order + 1)
    partial = np.cumsum(terms)
    print("asymptotic series at lam = 0.1: order, term, error of the partial sum")
    for k in range(9):
        print(f"  {k}: {terms[k]:+.6f}  {partial[k] - e01:+.6f}")
    kbest = int(np.argmin(np.abs(terms[1:12]))) + 1
    check("smallest term at k = 3 ~ 1/(3 lam): optimal truncation", kbest == 3)
    check("error of the optimally truncated sum ~ the smallest term (0.0104 < 0.021)",
          abs(partial[2] - e01) < abs(terms[3]) and abs(partial[3] - e01) < abs(terms[3]))
    check("by order 10 the partial sum is off by more than 1 (divergence)", abs(partial[10] - e01) > 1)

    # --- degenerate perturbation theory: linear Stark effect in n = 2 --------
    zmat = course.stark_matrix_n2()
    w = np.linalg.eigvalsh(zmat)
    field = 1e6                                          # V/m
    shift_mev = w.max() * course.A0 * field * 1e3        # e F z in eV is F z numerically
    print(f"n = 2 Stark block: <2s|z|2p0> = {zmat[0, 1]:.6f} a0, eigenvalues of z: "
          + " ".join(f"{round(e, 6) + 0.0:+.6f}" for e in w))
    print(f"  at F = 1e6 V/m the n = 2 level splits by +-3 e F a0 = +-{shift_mev:.4f} meV")
    check_close("<2s|z|2p0> = -3 a0 (closed form)", zmat[0, 1], -3.0, 1e-9)
    check("eigenvalues of z in n = 2: -3, 0, 0, +3 (a0)", np.allclose(w, [-3, 0, 0, 3], atol=1e-9))
    a0_si = sc.hbar**2 * 4 * math.pi * sc.epsilon_0 / (sc.m_e * sc.e**2)     # hbar^2/(k_e m_e e^2)
    check_close("max eigenvalue x e F at 1 MV/m (meV) vs 3 a0 F, a0 = hbar^2/(k_e m_e e^2)", shift_mev,
                3 * a0_si * field * 1e3, 1e-9)

    # --- the variational principle with a Gaussian trial ----------------------
    print("Gaussian trial psi ~ exp(-a x^2):")
    a_q, e_q = course.gaussian_variational_ground(1.0, omega2=0.0)
    e_q_exact = course.quartic_oscillator_levels(1.0, omega2=0.0, size=200, k=1)[0]
    print(f"  H = p^2/2 + x^4:        a* = {a_q:.6f}, E = {e_q:.6f}, exact {e_q_exact:.6f} "
          f"(+{100 * (e_q / e_q_exact - 1):.2f}%)")
    check_close("pure quartic: a* = (3/4)^(1/3)", a_q, 0.75 ** (1 / 3), 1e-7, digits=7)
    check_close("pure quartic: E* = (3/4)^(4/3)", e_q, 0.75 ** (4 / 3), 1e-12)
    check_close("pure quartic: exact E_0 vs the literature value 0.667986259", e_q_exact, 0.667986259, 1e-9)
    a_a, e_a = course.gaussian_variational_ground(0.1)
    print(f"  H = p^2/2 + x^2/2 + 0.1x^4: a* = {a_a:.6f}, E = {e_a:.6f}, exact {e01:.6f} "
          f"(+{100 * (e_a / e01 - 1):.2f}%)")
    check("both trial energies lie above the exact ground energies", e_q > e_q_exact and e_a > e01)
    check("lam = 0.1: dE/da = 1/2 - 1/(8a^2) - 3lam/(8a^3) = 0 at a* (to 1e-7)",
          abs(0.5 - 1 / (8 * a_a**2) - 0.3 / (8 * a_a**3)) < 1e-7)
    # the wave function: good overlap, poor tails
    xg, h, psi, e_grid = course.quartic_ground_state_on_grid(1.0, omega2=0.0)
    trial = (2 * a_q / math.pi) ** 0.25 * np.exp(-a_q * xg**2)
    fid = (np.sum(trial * psi) * h) ** 2
    e2_basis = course.quartic_oscillator_levels(1.0, omega2=0.0, size=200, k=3)[2]
    tail = lambda f: np.sum(f[np.abs(xg) > 2] ** 2) * h
    print(f"  quartic: |<trial|exact>|^2 = {fid:.5f}; Eckart bound 1 - F <= (E - E0)/(E2 - E0) = "
          f"{(e_q - e_q_exact) / (e2_basis - e_q_exact):.5f}")
    print(f"  P(|x| > 2): exact {tail(psi):.3e}, trial {tail(trial):.3e} (x{tail(trial) / tail(psi):.1f})")
    check_close("grid ground state agrees with the basis result", e_grid, e_q_exact, 5e-6)
    check("Eckart: 1 - F <= (E_trial - E0)/(E2 - E0)", 1 - fid <= (e_q - e_q_exact) / (e2_basis - e_q_exact))
    check("the 2% energy error hides a tail probability off by a factor > 10", tail(trial) / tail(psi) > 10)

    # --- helium ---------------------------------------------------------------
    print("helium ground state (hartree, then eV):")
    res = optimize.minimize_scalar(course.helium_variational_energy, bounds=(1, 2), method="bounded",
                                   options={"xatol": 1e-10})
    e_pt1 = course.helium_variational_energy(2.0)
    e_var = course.helium_variational_energy(27 / 16)
    r, dx = course.log_grid(4000)
    zeta = 27 / 16
    rho = (2 * zeta**1.5 * r * np.exp(-zeta * r)) ** 2
    j_num = float(np.sum(rho * course.hartree_potential(r, dx, rho) * r) * dx)
    e_hf1, eps1, _ = course.helium_hartree(n=3999)
    e_hf2, eps2, _ = course.helium_hartree(n=7999)
    e_hf, eps = (4 * e_hf2 - e_hf1) / 3, (4 * eps2 - eps1) / 3
    e_meas = -(24.587387 + 54.417765)                    # NIST ionization energies of He and He+ (eV)
    e_exact = -2.903724377                               # nonrelativistic, infinite nuclear mass
    he = course.HARTREE_EV
    print(f"  first-order perturbation (zeta = 2):   {e_pt1:.6f}  {e_pt1 * he:.2f} eV")
    print(f"  variational zeta* = {res.x:.6f} (27/16):  {e_var:.6f}  {e_var * he:.2f} eV")
    print(f"  <1/r12> at zeta = 27/16 by the Hartree integral: {j_num:.6f} (5 zeta/8 = {5 * zeta / 8:.6f})")
    print(f"  Hartree-Fock on the log grid (Richardson): {e_hf:.7f}  {e_hf * he:.2f} eV, eps_1s = {eps:.5f}")
    print(f"  exact nonrelativistic:                 {e_exact:.6f}  {e_exact * he:.2f} eV")
    print(f"  measured (24.587 + 54.418 eV):        {e_meas / he:.6f}  {e_meas:.3f} eV")
    print(f"  correlation energy E_exact - E_HF = {e_exact - e_hf:.5f} hartree = {(e_exact - e_hf) * he:.3f} eV")
    check_close("variational minimum at zeta = Z - 5/16 = 27/16", res.x, 27 / 16, 1e-7, digits=7)
    check_close("E_var = -(27/16)^2 hartree", e_var, -(27 / 16) ** 2, 1e-14)
    check_close("E_var = -77.49 eV as quoted", e_var * he, -77.49, 0.005)
    check_close("first order = -Z^2 + 5Z/8 = -2.75 hartree (-74.83 eV)", e_pt1 * he, -2.75 * he, 1e-12)
    check_close("<1/r12> = 5 zeta/8 (numerical Hartree integral)", j_num, 5 * zeta / 8, 3e-6)
    check_close("Hartree-Fock limit -2.8616800 hartree (Clementi-Roetti)", e_hf, -2.8616800, 1e-7)
    check("ordering: E_pt1 > E_var > E_HF > E_exact (variational bounds)", e_pt1 > e_var > e_hf > e_exact)
    check_close("measured binding vs exact nonrelativistic (relativity, recoil: < 0.02 eV)",
                e_meas, e_exact * he, 0.02)

    exercise_answers()
    c1 = course.rayleigh_schrodinger_series(np.arange(size) + 0.5, x4, 1, state=1)
    print(f"  Ex 2: first-order shift of n = 1: {c1[1]:.6f} lam")
    check_close("Ex 2: 3(2n^2 + 2n + 1)/4 = 15/4 for n = 1", c1[1], 15 / 4, 1e-12)
    res_h = optimize.minimize_scalar(lambda al: 1.5 * al - 2 * math.sqrt(2 * al / math.pi),
                                     bounds=(0.01, 2), method="bounded", options={"xatol": 1e-10})
    print(f"  Ex 3: Gaussian trial for hydrogen: alpha* = {res_h.x:.6f}, E = {res_h.fun:.6f} hartree")
    check_close("Ex 3: alpha* = 8/(9 pi)", res_h.x, 8 / (9 * math.pi), 1e-7, digits=7)
    check_close("Ex 3: E = -4/(3 pi)", res_h.fun, -4 / (3 * math.pi), 1e-12)
    zeta_h = optimize.minimize_scalar(lambda zt: course.helium_variational_energy(zt, z=1),
                                      bounds=(0.1, 1.5), method="bounded", options={"xatol": 1e-10})
    print(f"  Ex 4: H- with the same trial: zeta* = {zeta_h.x:.6f}, E = {zeta_h.fun:.6f} hartree (H atom: -0.5)")
    check_close("Ex 4: E(H-) = -(11/16)^2", zeta_h.fun, -(11 / 16) ** 2, 1e-12)
    check("Ex 4: the trial does not bind H- (E > -1/2)", zeta_h.fun > -0.5)

def chapter_12():
    from scipy import optimize

    # --- the exchange "force" in a box (L = 1, states n = 1 and 2) ------------
    x, h = course.grid(1200, 1.0, centered=False)
    pi2 = math.pi**2
    d_closed = 1 / 6 - 5 / (8 * pi2)                         # <x^2>_1 + <x^2>_2 - 2 <x>_1 <x>_2
    x12 = -16 / (9 * pi2)                                    # <1|x|2>
    closed = {"distinguishable": d_closed, "boson": d_closed - 2 * x12**2, "fermion": d_closed + 2 * x12**2}
    print("two particles in a box of width L = 1, states n = 1 and n = 2: <(x1 - x2)^2> / L^2")
    for kind in ("distinguishable", "boson", "fermion"):
        psi2 = course.two_particle_box_state(1, 2, x, kind)
        norm = np.sum(psi2**2) * h * h
        sep = course.mean_square_separation(psi2, x, h)
        print(f"  {kind:15s}: {sep:.6f}   rms separation {math.sqrt(sep):.4f} L   (norm {norm:.6f})")
        check_close(f"{kind}: <(x1-x2)^2> vs closed form (grid, h = 1/1201)", sep, closed[kind], 2e-6)
    print(f"  exchange term 2|<1|x|2>|^2 = 2 (16/(9 pi^2))^2 = {2 * x12**2:.6f}")
    psi_f = course.two_particle_box_state(1, 2, x, "fermion")
    check("fermions: psi(x, x) = 0 on the whole diagonal (Pauli)", np.abs(np.diag(psi_f)).max() < 1e-12)
    check("fermions: psi(x2, x1) = -psi(x1, x2)", np.allclose(psi_f.T, -psi_f, atol=1e-13))
    phis = [lambda t, n=n: course.box_orbital(n, t) for n in (1, 2, 3)]
    pts = [0.21, 0.47, 0.83]
    v = course.slater_determinant(phis, pts)
    check("Slater determinant: swapping two particles flips the sign",
          abs(course.slater_determinant(phis, [pts[1], pts[0], pts[2]]) + v) < 1e-14)
    check("Slater determinant with a repeated orbital vanishes",
          abs(course.slater_determinant([phis[0], phis[0], phis[2]], pts)) < 1e-14)

    # --- entanglement: Schmidt decomposition and the partial trace ------------
    print("entanglement of two-qubit states:")
    t = math.pi / 8
    states = {"product |0>|+>": course.kron(np.array([[1], [0]]), np.array([[1], [1]]) / math.sqrt(2)).ravel(),
              "cos(pi/8)|00> + sin(pi/8)|11>": np.array([math.cos(t), 0, 0, math.sin(t)], dtype=complex),
              "singlet": course.singlet_state()}
    expected_s = {"product |0>|+>": 0.0, "cos(pi/8)|00> + sin(pi/8)|11>": None, "singlet": 1.0}
    for name, psi in states.items():
        s, _, _ = course.schmidt_decomposition(psi, (2, 2))
        ent = course.entanglement_entropy(psi, (2, 2))
        rho_a = course.partial_trace(np.outer(psi, psi.conj()), (2, 2), keep=[0])
        lam = np.sort(np.linalg.eigvalsh(rho_a))[::-1]
        purity = np.trace(rho_a @ rho_a).real
        print(f"  {name:30s}: Schmidt s = {s[0]:.6f}, {s[1] + 0.0:.6f}; S = {ent + 0.0:.6f} bits; "
              f"Tr rho_A^2 = {purity:.6f}")
        check(f"{name}: s_k^2 = eigenvalues of the reduced density matrix (partial trace)",
              np.allclose(s**2, lam, atol=1e-13))
        if expected_s[name] is not None:
            check_close(f"{name}: entropy", ent, expected_s[name], 1e-12)
    c2 = math.cos(t) ** 2
    check_close("cos(pi/8)|00> + sin(pi/8)|11>: S = H2(cos^2(pi/8))",
                course.entanglement_entropy(states["cos(pi/8)|00> + sin(pi/8)|11>"], (2, 2)),
                -c2 * math.log2(c2) - (1 - c2) * math.log2(1 - c2), 1e-12)
    rho_singlet = course.partial_trace(np.outer(course.singlet_state(), course.singlet_state().conj()), (2, 2), [1])
    check("singlet: each spin alone is maximally mixed, rho = 1/2", np.allclose(rho_singlet, np.eye(2) / 2, atol=1e-15))

    # --- Bell: CHSH for the singlet vs local hidden variables -----------------
    sing = course.singlet_state()
    for th in (0.0, math.pi / 3, 2 * math.pi / 3):
        check_close(f"singlet E(0, {th:.4f}) = -cos(theta)", course.spin_correlation(sing, 0.0, th), -math.cos(th), 1e-14)
    angles = (0.0, math.pi / 2, math.pi / 4, 3 * math.pi / 4)
    s_q = course.chsh_value(sing, *angles)
    rng = np.random.default_rng(12)
    best = 0.0
    for _ in range(20):
        res = optimize.minimize(lambda a: -abs(course.chsh_value(sing, *a)), rng.uniform(0, math.pi, 4),
                                method="BFGS", options={"gtol": 1e-10})
        best = max(best, -res.fun)
    strategies = course.chsh_local_strategies()
    s_local = max(abs(sv) for _, sv in strategies)
    print(f"CHSH, singlet, a = 0, a' = pi/2, b = pi/4, b' = 3pi/4: S = {s_q:.6f}   |S| = 2 sqrt 2 = {2 * math.sqrt(2):.6f}")
    print(f"  max |S| over all measurement angles (20 seeded BFGS starts): {best:.6f}")
    print(f"  local deterministic strategies: {len(strategies)}, max |S| = {s_local}, "
          f"values taken: {sorted(set(sv for _, sv in strategies))}")
    check_close("|S| at the optimal angles = 2 sqrt 2", abs(s_q), 2 * math.sqrt(2), 1e-13)
    check_close("Tsirelson: no angles do better than 2 sqrt 2", best, 2 * math.sqrt(2), 1e-8, digits=7)
    check("local strategies: max |S| = 2 (S = A(B - B') + A'(B + B'), one bracket is 0)", s_local == 2)
    check("quantum violation: 2 sqrt 2 > 2", abs(s_q) > s_local)

    # --- where intuition fails: no signaling ---------------------------------
    print("no signaling: Bob's state after Alice measures along theta (outcome unknown to Bob)")
    worst = 0.0
    for th in (0.0, 1.0, math.pi / 2, 2.5):
        rho_b, probs, conds = course.bob_state_after_alice_measures(sing, th)
        zb = [course.expectation(course.SIGMA_Z, c).real for c in conds]
        dev = np.abs(rho_b - np.eye(2) / 2).max()
        worst = max(worst, dev)
        print(f"  theta = {th:.4f}: P(+-) = {probs[0]:.4f}, {probs[1]:.4f}; conditional <sigma_z>_B = "
              f"{round(zb[0], 6) + 0.0:+.4f}, {round(zb[1], 6) + 0.0:+.4f}; "
              f"max |rho_B - 1/2| {'< 1e-14' if dev < 1e-14 else f'= {dev:.1e}'}")
        check(f"theta = {th:.4f}: conditional <sigma_z>_B = -cos(theta) for Alice's +1 (to 1e-13)",
              abs(zb[0] + math.cos(th)) < 1e-13)
    check("rho_B = 1/2 for every choice of Alice's axis (deviation < 1e-14)", worst < 1e-14)

    exercise_answers()
    for kind in ("distinguishable", "boson", "fermion"):
        sep = course.mean_square_separation(course.two_particle_box_state(1, 3, x, kind), x, h)
        print(f"  Ex 1: states 1 and 3, {kind:15s}: {sep:.6f}")
        check_close(f"Ex 1: {kind}: 1/6 - 5/(9 pi^2) (no exchange term: <1|x|3> = 0)", sep, 1 / 6 - 5 / (9 * pi2), 2e-6)
    # Ex 3: Bell's own local model, A = sign cos(a - lam), B = -sign cos(b - lam)
    lam = 2 * math.pi * (np.arange(7200) + 0.5) / 7200
    e_lhv = lambda a, b: float(np.mean(-np.sign(np.cos(a - lam)) * np.sign(np.cos(b - lam))))
    a, a2, b, b2 = angles
    s_lhv = e_lhv(a, b) - e_lhv(a, b2) + e_lhv(a2, b) + e_lhv(a2, b2)
    print(f"  Ex 3: local model E(pi/4) = {e_lhv(0, math.pi / 4):+.4f}, S = {s_lhv:+.4f}")
    check_close("Ex 3: E(theta) = -1 + 2 theta/pi at theta = pi/4", e_lhv(0, math.pi / 4), -0.5, 1e-12)
    check_close("Ex 3: the local model reaches |S| = 2 and no more", abs(s_lhv), 2.0, 1e-12)
    e_fermi = sum(n**2 for n in (1, 2, 3))
    print(f"  Ex 4: three spinless fermions in a box: E = {e_fermi} E_1 (bosons: 3 E_1)")
    w = np.linalg.eigvalsh(course.fd_hamiltonian(np.zeros(400), 1 / 401))[:3]
    check_close("Ex 4: sum of the three lowest FD box levels / E_1 = 14", w.sum() / w[0], 14.0, 1e-3)


TITLES = [
    'Why Quantum: Planck, Photons and de Broglie Waves',
    'The Wave Function and the Schrödinger Equation',
    'Observables, Operators and Uncertainty',
    'Square Wells and Bound States',
    'The Harmonic Oscillator',
    'Scattering in One Dimension: Steps, Barriers and Tunneling',
    'Dirac Notation and Two-Level Systems',
    'Spin One-Half',
    'Angular Momentum in Three Dimensions',
    'The Hydrogen Atom',
    'Approximation Methods: Perturbation Theory and the Variational Principle',
    "Identical Particles, Entanglement and Bell's Theorem",
]


def main() -> int:
    for n, title in enumerate(TITLES, start=1):
        print(f"\n=== Chapter {n} — {title}")
        globals()[f"chapter_{n}"]()
    print("\n=============================================")
    print(f" theory scorecard: {PASSED} / {TOTAL} checks passed")
    print("=============================================")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
