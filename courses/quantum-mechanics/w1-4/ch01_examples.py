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
    check_close("mean peak spacing [mm] vs lambda L / d", spacing * 1e3, lam * screen / d * 1e3, 2e-4)

    exercise_answers()
    lam_sun = b / t_sun
    x3 = course.wien_peak_x(3)
    nu_peak = x3 * sc.k * t_sun / sc.h
    lam_nu = sc.c / nu_peak
    print(f"  ex1: Sun (5772 K) B_lambda peak {lam_sun * 1e9:.1f} nm; B_nu peak x = {x3:.6f},"
          f" nu = {nu_peak / 1e12:.1f} THz, c/nu = {lam_nu * 1e9:.0f} nm")
    check_close("ex1: lambda_max(5772 K) [nm]", lam_sun * 1e9, 502.04, 0.01)
    check_close("ex1: x for B_nu vs 3 + W0(-3 e^-3)", x3, 3 + lambertw(-3 * math.exp(-3)).real, 1e-12)
    check_close("ex1: c/nu_max [nm] = (x5/x3) lambda_max", lam_nu * 1e9, lam_sun * 1e9 * x5 / x3, 1e-9)
    lam_n = float(course.de_broglie_wavelength(0.0253, mass=sc.m_n))
    print(f"  ex3: thermal neutron 0.0253 eV: lambda = {lam_n * 1e9:.4f} nm")
    check_close("ex3: neutron lambda [nm] vs h/sqrt(2 m_n K)", lam_n * 1e9,
                sc.h / math.sqrt(2 * sc.m_n * 0.0253 * sc.e) * 1e9, 1e-12)
    check_close("ex3: neutron lambda [nm] vs 0.1798", lam_n * 1e9, 0.1798, 1e-4)
    print(f"  ex4: hc/lambda = 100 eV  ->  lambda = {hc_ev_nm / 100:.2f} nm,"
          f" photon at 100 eV vs electron: ratio {hc_ev_nm / 100 / (lam100 * 1e9):.1f}")
    check_close("ex4: photon/electron wavelength ratio = sqrt(2 mc^2/K)",
                hc_ev_nm / 100 / (lam100 * 1e9), math.sqrt(2 * mc2 / 100), 1e-6)
