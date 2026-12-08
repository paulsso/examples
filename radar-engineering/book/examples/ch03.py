"""ch03.py - the worked examples of Chapter 3, Targets and Radar Cross Section.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form, a hand computation, a second
implementation (Bessel functions by recurrence, a numerical surface
integral, a ray trace) or a seeded Monte Carlo.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import radar

from scipy import integrate, optimize, special

C = 299792458.0                      # m/s, exact (SI definition)
PFA = 1e-6


def db(x):
    return 10.0 * math.log10(x)


# --- independent helpers ------------------------------------------------------
def mie_recurrence(x):
    """sigma/(pi a^2) of a conducting sphere with the spherical Bessel functions
    built by recurrence (Miller's downward recurrence for j_n, upward for y_n),
    not by scipy: a second implementation of the Mie series."""
    nmax = int(x + 4 * x ** (1 / 3) + 2)
    start = nmax + 20 + int(x)
    j = np.zeros(start + 2)
    j[start] = 1e-300
    for n in range(start, 0, -1):
        j[n - 1] = (2 * n + 1) / x * j[n] - j[n + 1]
        if abs(j[n - 1]) > 1e250:
            j[n - 1:] *= 1e-250
    j0, j1 = math.sin(x) / x, math.sin(x) / x**2 - math.cos(x) / x
    j *= (j0 / j[0]) if abs(j0) > abs(j1) else (j1 / j[1])
    y = np.zeros(nmax + 1)
    y[0], y[1] = -math.cos(x) / x, -math.cos(x) / x**2 - math.sin(x) / x
    for n in range(1, nmax):
        y[n + 1] = (2 * n + 1) / x * y[n] - y[n - 1]
    h = j[:nmax + 1] + 1j * y
    total = 0j
    for n in range(1, nmax + 1):
        an = j[n] / h[n]
        bn = (x * j[n - 1] - n * j[n]) / (x * h[n - 1] - n * h[n])   # [x z_n]' = x z_{n-1} - n z_n
        total += (-1) ** n * (2 * n + 1) * (an - bn)
    return abs(total) ** 2 / x**2


def mie_terms_scipy(x, nmax):
    """Mie coefficients a_n, b_n for n = 1..nmax (scipy Bessel functions)."""
    n = np.arange(1, nmax + 1)
    j, jp = special.spherical_jn(n, x), special.spherical_jn(n, x, derivative=True)
    y, yp = special.spherical_yn(n, x), special.spherical_yn(n, x, derivative=True)
    h, hp = j + 1j * y, jp + 1j * yp
    return n, j / h, (j + x * jp) / (h + x * hp)


def po_plate_numeric(a, b, theta, lam, n=4000):
    """Physical-optics RCS of an a x b plate tilted by theta, by the midpoint rule:
    4 pi/lam^2 |cos(theta) * integral of exp(i 2k x sin(theta)) over the plate|^2."""
    x = (np.arange(n) + 0.5) / n * a - a / 2
    integral = np.sum(np.exp(2j * (2 * math.pi / lam) * x * math.sin(theta))) * (a / n) * b
    return 4 * math.pi / lam**2 * abs(math.cos(theta) * integral) ** 2


def trihedral_direction(az_offset_deg):
    """Unit vector towards the radar, rotated by az_offset in azimuth from the
    symmetry axis (1,1,1)/sqrt(3), at the axis' elevation."""
    el = math.asin(1 / math.sqrt(3))
    phi = math.radians(45.0 + az_offset_deg)
    return np.array([math.cos(el) * math.cos(phi), math.cos(el) * math.sin(phi), math.sin(el)])


def plane_basis(d):
    u = np.cross(d, [0.0, 0.0, 1.0])
    u /= np.linalg.norm(u)
    return u, np.cross(d, u)


def clip_polygon(subject, clipper):
    """Sutherland-Hodgman: intersection of two convex polygons (counter-clockwise)."""
    out = list(subject)
    for i in range(len(clipper)):
        a, b = clipper[i], clipper[(i + 1) % len(clipper)]
        inp, out = out, []
        if not inp:
            break
        side = lambda p: (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])  # noqa: E731
        for k in range(len(inp)):
            p, q = inp[k], inp[(k + 1) % len(inp)]
            sp, sq = side(p), side(q)
            if sp >= 0:
                out.append(p)
            if sp * sq < 0:
                t = sp / (sp - sq)
                out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    return out


def polygon_area(poly):
    if len(poly) < 3:
        return 0.0
    x = np.array([p[0] for p in poly])
    y = np.array([p[1] for p in poly])
    return 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def trihedral_area_overlap(d, edge=1.0):
    """Geometric-optics effective area of a triangular trihedral seen from d: the
    overlap of the projected aperture triangle with its point reflection through
    the projected corner (exact polygon clipping)."""
    u, v = plane_basis(d)
    tri = [(edge * u[k], edge * v[k]) for k in range(3)]
    if polygon_area(tri) == 0:
        return 0.0
    # counter-clockwise order
    cross = (tri[1][0] - tri[0][0]) * (tri[2][1] - tri[0][1]) - (tri[1][1] - tri[0][1]) * (tri[2][0] - tri[0][0])
    if cross < 0:
        tri = tri[::-1]
    refl = [(-p[0], -p[1]) for p in tri]
    return polygon_area(clip_polygon(tri, refl))


def trihedral_area_raytrace(d, rng, n=300000, edge=1.0):
    """Effective area by tracing n parallel rays (direction -d) into the three
    faces x=0, y=0, z=0 (triangles of edge `edge`) and counting those that
    leave after three reflections. Returns (area, standard error)."""
    u, v = plane_basis(d)
    proj = np.array([[edge * u[k], edge * v[k]] for k in range(3)] + [[0.0, 0.0]])
    lo, hi = proj.min(axis=0), proj.max(axis=0)
    s = rng.uniform(lo, hi, (n, 2))
    box = float(np.prod(hi - lo))
    p = s[:, :1] * u + s[:, 1:] * v + 3 * edge * d
    dirs = np.tile(-d, (n, 1))
    alive = np.ones(n, bool)
    bounces = np.zeros(n, int)
    for _ in range(5):
        best_t = np.full(n, np.inf)
        best_k = np.full(n, -1)
        for k in range(3):
            with np.errstate(divide="ignore", invalid="ignore"):
                t = -p[:, k] / dirs[:, k]
            q = p + t[:, None] * dirs
            o1, o2 = [j for j in range(3) if j != k]
            inside = (t > 1e-9) & (q[:, o1] >= 0) & (q[:, o2] >= 0) & (q[:, o1] + q[:, o2] <= edge)
            upd = inside & (t < best_t)
            best_t[upd] = t[upd]
            best_k[upd] = k
        hit = alive & (best_k >= 0)
        idx = np.where(hit)[0]
        p[idx] = p[idx] + best_t[idx, None] * dirs[idx]
        dirs[idx, best_k[idx]] *= -1
        bounces[idx] += 1
        alive = hit
    back = (bounces == 3) & np.all(np.abs(dirs - d) < 1e-9, axis=1)
    frac = back.mean()
    return frac * box, math.sqrt(frac * (1 - frac) / n) * box


def swerling_pd_average(mean_snr, dof):
    """Single-pulse P_d of a fluctuating target: the steady-target Marcum Q
    averaged over a Gamma(dof) SNR density (dof = 1: chi-square 2, Swerling 1;
    dof = 2: chi-square 4, Swerling 3)."""
    eta = -math.log(PFA)
    f = lambda p: (float(radar.marcum_q(math.sqrt(2 * p), math.sqrt(2 * eta)))       # noqa: E731
                   * p ** (dof - 1) * math.exp(-p * dof / mean_snr) / math.gamma(dof) * (dof / mean_snr) ** dof)
    return integrate.quad(f, 0, np.inf, limit=200)[0]


# The S-band surveillance radar of Chapter 1.
SBAND = dict(peak_power=1e6, gain_db=40.0, frequency=3e9, bandwidth=1e6, noise_figure_db=3.0, losses_db=6.0)


def main():
    # ==========================================================================
    example("3.1", "Equivalent isotropic area")
    sigma, rng_m = 1.0, 10e3
    ratio = sigma / (4 * math.pi * rng_m**2)
    print(f"isotropic 1 m^2 scatterer at R = 10 km: |E_s|^2/|E_i|^2 = {ratio:.4e} = {db(ratio):.2f} dB")
    CHECK_CLOSE(4 * math.pi * rng_m**2 * ratio, 1.0, 1e-12, "sigma = 4 pi R^2 |Es|^2/|Ei|^2 inverts")
    f0 = 10e9
    lam = C / f0
    area = 1.0
    gain = 4 * math.pi * area / lam**2
    print(f"1 m x 1 m plate at 10 GHz: intercepts A = 1 m^2, reradiates with G = 4 pi A/lam^2 = {gain:.1f} ({db(gain):.2f} dBi)")
    print(f"  sigma = A G = {area * gain:.1f} m^2 = {db(area * gain):.2f} dBsm;  far field beyond 2D^2/lam = {2 * 1.0**2 / lam:.1f} m")
    CHECK_CLOSE(area * gain, float(radar.flat_plate_rcs(1.0, f0)), 1e-9, "A * G = flat_plate_rcs")
    ae = float(radar.effective_aperture(db(gain), f0))
    print(f"  effective aperture of a {db(gain):.2f} dBi antenna at 10 GHz (Chapter 2): {ae:.6f} m^2 = the plate's area")
    CHECK_CLOSE(ae, 1.0, 1e-9, "effective_aperture(G) of a uniform aperture = A")
    CHECK_CLOSE(db(area * gain), 41.46, 0.005, "plate 41.46 dBsm")
    CHECK_CLOSE(db(ratio), -10 * math.log10(4 * math.pi) - 80, 1e-9, "density ratio in dB")

    # ==========================================================================
    example("3.2", "Cross section in the radar equation")
    snr1 = float(radar.radar_equation_snr(rcs=1.0, target_range=100e3, **SBAND))
    rmax1 = float(radar.max_detection_range(13.2, rcs=1.0, **SBAND))
    print(f"S-band radar of Chapter 1, R = 100 km:  sigma = 1 m^2 gives SNR {db(snr1):.2f} dB; R_max(13.2 dB) = {rmax1 / 1e3:.2f} km")
    print("  sigma (m^2)   dBsm    SNR at 100 km   R_max (km)")
    for s in (100.0, 10.0, 1.0, 0.1, 0.01):
        snr = float(radar.radar_equation_snr(rcs=s, target_range=100e3, **SBAND))
        rmax = float(radar.max_detection_range(13.2, rcs=s, **SBAND))
        print(f"  {s:10.2f}  {db(s):+6.1f}     {db(snr):+7.2f} dB      {rmax / 1e3:7.2f}")
        CHECK_CLOSE(db(snr), db(snr1) + db(s), 1e-9, "SNR(dB) = SNR(1 m^2) + sigma(dBsm)")
        CHECK_CLOSE(rmax, rmax1 * s**0.25, 1e-9, "R_max scales as sigma^(1/4)")
    CHECK_CLOSE(db(snr1), 21.99, 0.005, "Chapter 1 SNR 21.99 dB")
    CHECK_CLOSE(rmax1 / 1e3, 165.89, 0.005, "Chapter 1 R_max 165.89 km")

    # ==========================================================================
    example("3.3", "One plate in three bands")
    prev = None
    for f in (3e9, 10e9, 77e9):
        s = float(radar.flat_plate_rcs(1.0, f))
        lam_f = C / f
        print(f"  f = {f / 1e9:4.0f} GHz  lam = {lam_f * 1e3:7.3f} mm  A/lam^2 = {1.0 / lam_f**2:9.0f}  sigma = {db(s):6.2f} dBsm")
        if prev is not None:
            CHECK_CLOSE(db(s) - prev[1], 20 * math.log10(f / prev[0]), 1e-9, "plate sigma grows as f^2")
        prev = (f, db(s))
    d77_3 = db(float(radar.flat_plate_rcs(1.0, 77e9))) - db(float(radar.flat_plate_rcs(1.0, 3e9)))
    print(f"  77 GHz over 3 GHz: {d77_3:+.2f} dB (20 log10 of the frequency ratio)")
    CHECK_CLOSE(d77_3, 20 * math.log10(77 / 3), 1e-9, "20 log10(77/3)")

    # ==========================================================================
    example("3.4", "Scale models")
    full = float(radar.sphere_rcs(1.0, 300e6))
    model = float(radar.sphere_rcs(0.1, 3e9))
    print(f"sphere a = 1 m at 300 MHz: {full:.5f} m^2;  1:10 model a = 10 cm at 3 GHz: {model:.7f} m^2;  ratio {full / model:.6f}")
    CHECK_CLOSE(full / model, 100.0, 1e-9, "sigma(s a, f/s) = s^2 sigma(a, f), s = 10")
    th = math.radians(1.5)
    pf = float(radar.rect_plate_rcs(2.0, 1.0, th, 5e9))
    pm = float(radar.rect_plate_rcs(0.2, 0.1, th, 50e9))
    print(f"2 m x 1 m plate tilted 1.5 deg at 5 GHz: {db(pf):.2f} dBsm;  1:10 model at 50 GHz: {db(pm):.2f} dBsm;  difference {db(pf) - db(pm):.2f} dB")
    CHECK_CLOSE(db(pf) - db(pm), 20.0, 1e-9, "plate model: 20 log10(10) dB")
    ka_full = 2 * math.pi * 1.0 * 300e6 / C
    ka_model = 2 * math.pi * 0.1 * 3e9 / C
    CHECK_CLOSE(ka_full, ka_model, 1e-12, "same ka")
    print(f"both spheres have ka = {ka_full:.4f}: sigma/pi a^2 = {full / math.pi:.5f}")

    # ==========================================================================
    example("3.5", "One square metre, many cross sections")
    f0 = 10e9
    lam = C / f0
    a_sph = 1 / math.sqrt(math.pi)                 # pi a^2 = 1 m^2
    rows = [
        ("plate 1 m x 1 m, head-on", float(radar.flat_plate_rcs(1.0, f0))),
        ("plate 1 m x 1 m, tilted 2 deg", float(radar.rect_plate_rcs(1.0, 1.0, math.radians(2.0), f0))),
        ("plate 1 m x 1 m, tilted 30 deg", float(radar.rect_plate_rcs(1.0, 1.0, math.radians(30.0), f0))),
        ("sphere, pi a^2 = 1 m^2 (a = 56.4 cm)", float(radar.sphere_rcs(a_sph, f0))),
    ]
    print("10 GHz, objects that each present about 1 m^2:")
    for name, s in rows:
        print(f"  {name:38s} {db(s):+7.2f} dBsm  ({s:.4g} m^2)")
    print(f"  plate at its first null, asin(lam/2a) = {math.degrees(math.asin(lam / 2)):.3f} deg: zero (physical optics)")
    CHECK_CLOSE(db(rows[0][1]), 41.46, 0.005, "plate head-on 41.46")
    CHECK_CLOSE(db(rows[1][1]), 22.84, 0.005, "plate at 2 deg 22.84")
    CHECK_CLOSE(rows[3][1], 1.0, 0.01, "sphere of 1 m^2 projected area -> 0 dBsm (optical)")
    # 30 deg: closed form by hand
    x = math.pi * 2 * 1.0 * math.sin(math.radians(30)) / lam
    hand = 4 * math.pi / lam**2 * math.cos(math.radians(30)) ** 2 * (math.sin(x) / x) ** 2
    CHECK_CLOSE(rows[2][1], hand, 1e-9, "30 deg tilt, by hand")

    # ==========================================================================
    example("3.6", "Mie coefficients at ka = 1")
    n, an, bn = radar._sphere_mie_terms(1.0)
    print(f"ka = 1: n_max = int(x + 4 x^(1/3) + 2) = {n[-1]}")
    print("   n     |a_n|          |b_n|          arg a_n (deg)   arg b_n (deg)")
    for k in range(len(n)):
        print(f"  {n[k]:2d}   {abs(an[k]):.4e}    {abs(bn[k]):.4e}    {math.degrees(np.angle(an[k])):+9.4f}       {math.degrees(np.angle(bn[k])):+9.4f}")
    unit = max(float(np.max(np.abs(np.abs(an) ** 2 - an.real))), float(np.max(np.abs(np.abs(bn) ** 2 - bn.real))))
    print(f"  |a_n|^2 = Re a_n and |b_n|^2 = Re b_n for every n: {'yes' if unit < 1e-14 else 'no'} (to 1e-14)")
    CHECK(n[-1] == 7, "n_max = 7 at ka = 1")
    CHECK(bool(np.all(np.abs(np.abs(an) ** 2 - an.real) < 1e-14)), "|a_n|^2 = Re a_n (lossless sphere)")
    CHECK(bool(np.all(np.abs(np.abs(bn) ** 2 - bn.real) < 1e-14)), "|b_n|^2 = Re b_n (lossless sphere)")
    # a_1 for ka = 1 by hand: j_1, y_1 closed forms
    j1 = math.sin(1) - math.cos(1)
    y1 = -math.cos(1) - math.sin(1)
    CHECK_CLOSE(abs(an[0]), abs(j1 / complex(j1, y1)), 1e-12, "a_1 from closed-form j_1, y_1")
    CHECK(bool(np.all(np.diff(np.abs(an)) < 0)), "|a_n| decreases with n")

    # ==========================================================================
    example("3.7", "The Mie series from Rayleigh to optical")
    kas = np.array([0.05, 0.1, 0.2, 0.5, 1.0, 1.028, 2.0, 5.0, 10.0, 20.0, 50.0])
    mie = radar.sphere_rcs_normalized(kas)
    ref = np.array([mie_recurrence(x) for x in kas])
    print("    ka     sigma/pi a^2    9 (ka)^4     region")
    for x, s in zip(kas, mie):
        region = "Rayleigh" if x < 0.5 else ("resonance" if x < 10 else "optical")
        print(f"  {x:6.3f}   {s:12.6g}   {9 * x**4:10.4g}    {region}")
    worst = float(np.max(np.abs(mie / ref - 1)))
    print(f"recurrence implementation agrees to 1e-9 (relative) at every ka: {'yes' if worst < 1e-9 else 'no'}")
    CHECK(worst < 1e-9, "Mie series = independent recurrence implementation to 1e-9")
    trunc, worst_ka = 0.0, None
    for x in kas:
        nn, a2, b2 = mie_terms_scipy(x, int(x + 4 * x ** (1 / 3) + 2) + 20)
        s_more = abs(np.sum((-1.0) ** nn * (2 * nn + 1) * (a2 - b2))) ** 2 / x**2
        dev_t = abs(s_more / float(radar.sphere_rcs_normalized(x)) - 1)
        if dev_t > trunc:
            trunc, worst_ka = dev_t, x
    print(f"20 extra terms change sigma by at most {trunc:.1e} (relative, at ka = {worst_ka:g})")
    CHECK(trunc < 1e-7, "truncation at n_max is converged")

    # ==========================================================================
    example("3.8", "Total scattering and the optical theorem")
    print("    ka     Q_sca = sigma_s/pi a^2    Q_ext (forward amplitude)")
    for x in (0.05, 1.0, 10.0, 100.0):
        q = float(radar.sphere_scattering_efficiency(x))
        nn, a2, b2 = radar._sphere_mie_terms(x)
        qext = 2 / x**2 * float(np.sum((2 * nn + 1) * (a2 + b2).real))
        print(f"  {x:6.2f}   {q:20.6g}    {qext:20.6g}")
        CHECK_CLOSE(qext, q, 1e-12, "extinction = scattering for a lossless sphere")
    q = radar.sphere_scattering_efficiency(np.array([0.05, 100.0]))
    print(f"Q(0.05)/((10/3)(ka)^4) = {q[0] / (10 / 3 * 0.05**4):.5f};  Q(100) = {q[1]:.4f} (-> 2)")
    CHECK_CLOSE(q[0] / (10 / 3 * 0.05**4), 1.0, 1e-3, "Rayleigh total scattering (10/3)(ka)^4")
    CHECK_CLOSE(q[1], 2.0, 0.01, "optical total scattering -> 2")
    CHECK_CLOSE(q[0] / (10 / 3 * 0.05**4), 1.0006, 1e-4, "printed 1.00060")
    CHECK_CLOSE(q[1], 2.0081, 1e-4, "printed 2.0081")

    # ==========================================================================
    example("3.9", "The Rayleigh law and its correction")
    print("induced dipoles: electric alone 4 (ka)^4, magnetic alone (ka)^4, in phase (1 + 1/2)^2 4 (ka)^4 = 9 (ka)^4")
    CHECK_CLOSE((1 + 0.5) ** 2 * 4, 9.0, 1e-15, "(3/2)^2 x 4 = 9")
    CHECK_CLOSE(8 / 3 * (1 + 0.25), 10 / 3, 1e-15, "(8/3)(1 + 1/4) = 10/3")
    n_, a_, b_ = radar._sphere_mie_terms(0.05)
    print(f"ka = 0.05: b_1/a_1 = {(b_[0] / a_[0]).real:+.4f} (dipoles: -2), so a_1 - b_1 = {abs(a_[0] - b_[0]) / abs(a_[0]):.4f} a_1")
    CHECK_CLOSE((b_[0] / a_[0]).real, -2.0, 0.005, "b_1/a_1 -> -2 in the Rayleigh limit")
    xs = np.array([0.05, 0.1, 0.2])
    s = radar.sphere_rcs_normalized(xs)
    dev = s / (9 * xs**4) - 1
    for x, d in zip(xs, dev):
        print(f"  ka = {x:4.2f}: sigma/(9 (ka)^4 pi a^2) - 1 = {d:+.3e}   divided by (ka)^2: {d / x**2:+.4f}")
    print(f"halving ka divides the deviation by {dev[1] / dev[0]:.3f} (a (ka)^2 correction: 4)")
    CHECK_CLOSE(s[0] / (9 * 0.05**4), 1.0, 1e-3, "ka = 0.05 follows 9(ka)^4 to 0.1 %")
    CHECK_CLOSE(dev[1] / dev[0], 4.0, 0.01, "deviation ratio 4: O((ka)^2) correction")
    CHECK(abs(dev[2]) < 0.01, "ka = 0.2 within 1 % of the Rayleigh law")
    CHECK_CLOSE(dev[0], -4.627e-4, 1e-6, "printed deviation at 0.05")

    # ==========================================================================
    example("3.10", "The resonance peak and the creeping wave")
    xs = np.linspace(0.9, 1.2, 3001)
    pk = radar.sphere_rcs_normalized(xs)
    i = int(np.argmax(pk))
    print(f"peak sigma/pi a^2 = {pk[i]:.4f} = {db(pk[i]):+.2f} dB at ka = {xs[i]:.3f}: lambda = {2 * math.pi / xs[i]:.3f} a, circumference {xs[i]:.3f} lambda")
    CHECK_CLOSE(pk[i], mie_recurrence(xs[i]), 1e-9, "peak value, recurrence implementation")
    CHECK_CLOSE(pk[i], 3.6550, 5e-5, "peak 3.6550")
    grid = np.linspace(0.5, 12.5, 24001)
    sg = radar.sphere_rcs_normalized(grid)
    imax = np.where((sg[1:-1] > sg[:-2]) & (sg[1:-1] > sg[2:]))[0] + 1
    imin = np.where((sg[1:-1] < sg[:-2]) & (sg[1:-1] < sg[2:]))[0] + 1
    print("  maxima at ka = " + ", ".join(f"{grid[k]:.3f}" for k in imax[:6]))
    print("  values       " + ", ".join(f"{sg[k]:.3f}" for k in imax[:6]))
    print("  minima at ka = " + ", ".join(f"{grid[k]:.3f}" for k in imin[:6]))
    print("  values       " + ", ".join(f"{sg[k]:.3f}" for k in imin[:6]))
    spacing = float(np.mean(np.diff(grid[imax[1:10]])))
    print(f"mean spacing of maxima 2-10: {spacing:.3f} in ka;  2 pi/(2 + pi) = {2 * math.pi / (2 + math.pi):.3f}")
    CHECK_CLOSE(spacing, 2 * math.pi / (2 + math.pi), 0.02, "maxima spacing ~ 2 pi/(2 + pi) (creeping wave)")
    CHECK(bool(np.all(np.diff(sg[imax[:9]]) < 0)) and bool(np.all(np.diff(sg[imin[:9]]) > 0)),
          "oscillation about 1 decays")

    # ==========================================================================
    example("3.11", "Into the optical region")
    for x in (10.0, 20.0, 50.0, 100.0):
        s_ = float(radar.sphere_rcs_normalized(x))
        print(f"  ka = {x:5.1f}: sigma/pi a^2 = {s_:.6f} ({db(s_):+.3f} dB)")
    CHECK_CLOSE(float(radar.sphere_rcs_normalized(50.0)), 1.0, 0.01, "ka = 50 within 1 % of pi a^2")
    ripple = [float(np.max(np.abs(radar.sphere_rcs_normalized(np.linspace(x0, x0 + 1.3, 1301)) - 1)))
              for x0 in (10.0, 20.0, 50.0)]
    print("  largest |sigma/pi a^2 - 1| over one ripple period near ka = 10, 20, 50: "
          + ", ".join(f"{r:.4f}" for r in ripple))
    CHECK(ripple[0] > ripple[1] > ripple[2], "the creeping-wave ripple decays with ka")
    print(f"  geometrical optics, sphere: pi rho1 rho2 = pi a^2 (relative 1)")

    # ==========================================================================
    example("3.12", "A 10 cm sphere from VHF to X-band")
    a = 0.10
    for f in (100e6, 477e6, 10e9):
        s_ = float(radar.sphere_rcs(a, f))
        print(f"  f = {f / 1e6:7.0f} MHz  ka = {2 * math.pi * a * f / C:7.3f}  sigma = {s_:.4e} m^2 = {db(s_):+7.2f} dBsm")
    print(f"  optical value pi a^2 = {math.pi * a**2:.4e} m^2 = {db(math.pi * a**2):+.2f} dBsm")
    s_lo = [float(radar.sphere_rcs(a, f)) for f in (50e6, 100e6)]
    print(f"  Rayleigh: sigma(100 MHz)/sigma(50 MHz) = {s_lo[1] / s_lo[0]:.3f} (lambda^-4: 16)")
    CHECK_CLOSE(s_lo[1] / s_lo[0], 16.0, 0.01, "lambda^-4 law to the O((ka)^2) correction")
    CHECK_CLOSE(db(float(radar.sphere_rcs(a, 100e6))), -32.67, 0.005, "-32.67 dBsm")
    CHECK_CLOSE(db(float(radar.sphere_rcs(a, 477e6))), -9.42, 0.005, "-9.42 dBsm")
    CHECK_CLOSE(db(float(radar.sphere_rcs(a, 10e9))), -15.19, 0.005, "-15.19 dBsm")
    CHECK_CLOSE(db(float(radar.sphere_rcs(a, 100e6))),
                db(9 * math.pi * (2 * math.pi * 100e6 / C) ** 4 * a**6), 0.2, "100 MHz near Rayleigh value")

    # ==========================================================================
    example("3.13", "A calibration sphere across the radar bands")
    print("  band     f (GHz)     ka     sigma (dBsm)  minus pi a^2   worst over f +- 10 %")
    devs, worst10 = {}, {}
    for band, f in (("VHF", 0.15e9), ("UHF", 0.45e9), ("L", 1.3e9), ("S", 3.0e9), ("C", 5.6e9), ("X", 10e9),
                    ("Ka", 35e9), ("W", 77e9)):
        s_ = float(radar.sphere_rcs(a, f))
        devs[band] = db(s_) - db(math.pi * a**2)
        band_dev = radar.db10(radar.sphere_rcs(a, np.linspace(0.9 * f, 1.1 * f, 801))) - db(math.pi * a**2)
        worst10[band] = float(band_dev[np.argmax(np.abs(band_dev))])
        print(f"  {band:4s}    {f / 1e9:7.2f}   {2 * math.pi * a * f / C:6.2f}     {db(s_):+7.2f}       {devs[band]:+6.2f} dB"
              f"        {worst10[band]:+6.2f} dB")
    CHECK(abs(worst10["L"]) > 1.0, "L-band: more than 1 dB from pi a^2 somewhere within +-10 %")
    CHECK(all(abs(worst10[b]) < 0.35 for b in ("X", "Ka", "W")), "X-band and above within 0.35 dB of pi a^2")
    CHECK(abs(worst10["UHF"]) > 5.0, "UHF (resonance): more than 5 dB")
    CHECK_CLOSE(devs["X"], db(mie_recurrence(2 * math.pi * a * 10e9 / C)), 1e-8, "X-band deviation, recurrence")

    # ==========================================================================
    # ==========================================================================
    example("3.14", "The specular flash of a tilted plate")
    f0 = 10e9
    lam = C / f0
    th = np.radians([0.0, 0.5, 1.0, 2.0])
    po = radar.rect_plate_rcs(1.0, 1.0, th, f0)
    num = np.array([po_plate_numeric(1.0, 1.0, t, lam) for t in th])
    null = math.degrees(math.asin(lam / 2))
    for t, p, q_ in zip(th, po, num):
        print(f"  theta = {math.degrees(t):5.3f} deg:  closed form {db(p):+6.2f} dBsm   surface integral {db(q_):+6.2f} dBsm")
    print(f"  first null at sin(theta) = lam/(2a): {null:.3f} deg")
    CHECK(bool(np.all(np.abs(po - num) <= 1e-5 * num)), "PO closed form = numerical surface integral to 1e-5")
    CHECK_CLOSE(float(radar.rect_plate_rcs(1.0, 1.0, math.asin(lam / 2), f0)), 0.0, 1e-9, "null at asin(lam/2a)")
    CHECK_CLOSE(db(po[1]), 35.92, 0.005, "0.5 deg 35.92")
    CHECK_CLOSE(db(po[2]), 24.06, 0.005, "1 deg 24.06")
    half = optimize.brentq(lambda t: float(radar.rect_plate_rcs(1, 1, t, f0)) / float(po[0]) - 0.5, 1e-6, math.radians(0.8))
    print(f"  half-power half-width {math.degrees(half):.3f} deg; antenna of the same 1 m aperture: {math.degrees(math.asin(0.4429 * lam / 1)):.3f} deg")
    CHECK_CLOSE(math.sin(half) * 2 / lam, 0.4429, 1e-3, "flash half-power at 2a sin(theta)/lam = 0.4429")

    # ==========================================================================
    example("3.15", "Sidelobes of the flash, and a road sign at 77 GHz")
    t1 = math.asin(lam / 2)
    t2 = math.asin(2 * lam / 2)
    res = optimize.minimize_scalar(lambda t: -float(radar.rect_plate_rcs(1, 1, t, f0)), bounds=(t1, t2), method="bounded",
                                   options={"xatol": 1e-12})
    sl = float(radar.rect_plate_rcs(1, 1, res.x, f0))
    u1 = optimize.brentq(lambda u: math.tan(math.pi * u) - math.pi * u, 1.2, 1.49)
    print(f"  first sidelobe at {math.degrees(res.x):.3f} deg: {db(sl):+.2f} dBsm, {db(sl / float(po[0])):+.2f} dB re head-on")
    print(f"  tan(pi u) = pi u: u = {u1:.4f}, sinc^2 = {db((math.sin(math.pi * u1) / (math.pi * u1)) ** 2):+.2f} dB")
    CHECK_CLOSE(2 * math.sin(res.x) / lam, u1, 1e-4, "sidelobe position = root of tan(pi u) = pi u")
    CHECK_CLOSE(db(sl / float(po[0])), db((math.sin(math.pi * u1) / (math.pi * u1)) ** 2 * math.cos(res.x) ** 2), 1e-6,
                "sidelobe level = sinc^2 cos^2")
    lam77 = C / 77e9
    side = 0.6
    s77 = float(radar.rect_plate_rcs(side, side, 0.0, 77e9))
    n77 = math.degrees(math.asin(lam77 / (2 * side)))
    s77_01 = float(radar.rect_plate_rcs(side, side, math.radians(0.1), 77e9))
    print(f"  60 cm x 60 cm sign at 77 GHz: head-on {db(s77):+.2f} dBsm, first null {n77:.3f} deg, 0.1 deg: {db(s77_01):+.2f} dBsm")
    CHECK_CLOSE(s77, 4 * math.pi * side**4 / lam77**2, 1e-9, "sign head-on 4 pi A^2/lam^2")
    print(f"  the sign's far field begins at 2D^2/lam = {2 * side**2 / lam77:.0f} m")
    CHECK_CLOSE(2 * side**2 / lam77, 184.9, 0.001, "far-field distance of the sign")

    # ==========================================================================
    example("3.16", "Three reflections reverse a ray")
    rng = np.random.default_rng(31)
    d = rng.normal(size=3)
    d /= np.linalg.norm(d)
    r = d.copy()
    for k in range(3):
        r[k] = -r[k]
    print(f"  incoming direction {np.array2string(d, precision=4)}  after x, y, z reflections {np.array2string(r, precision=4)}")
    CHECK(bool(np.allclose(r, -d, atol=0)), "three reflections give -d")
    axis = np.ones(3) / math.sqrt(3)
    a_ov = trihedral_area_overlap(axis)
    a_rt, se = trihedral_area_raytrace(axis, np.random.default_rng(32))
    tri_proj = math.sqrt(3) / 2
    print(f"  on the axis, edge 1 m: aperture triangle {tri_proj:.4f} m^2, effective (hexagon) {a_ov:.4f} m^2 = {a_ov / tri_proj:.4f} of it")
    print(f"  ray trace, 300000 rays: {a_rt:.4f} +- {se:.4f} m^2;  a^2/sqrt(3) = {1 / math.sqrt(3):.4f} m^2")
    CHECK_CLOSE(a_ov, 1 / math.sqrt(3), 1e-12, "hexagon overlap = a^2/sqrt(3)")
    CHECK_CLOSE(a_ov / tri_proj, 2 / 3, 1e-12, "hexagon = 2/3 of the triangle")
    CHECK_CLOSE(a_rt, 1 / math.sqrt(3), 3 * se, "ray trace within 3 s.e.")
    CHECK_CLOSE(float(radar.trihedral_rcs(1.0, f0)), float(radar.flat_plate_rcs(1 / math.sqrt(3), f0)), 1e-9,
                "trihedral = plate of area a^2/sqrt(3)")

    # ==========================================================================
    example("3.17", "The trihedral's wide cone")
    peak = trihedral_area_overlap(axis)
    rng = np.random.default_rng(33)
    print("  azimuth off axis   A_eff overlap   ray trace (+- s.e.)   sigma re peak")
    for off in (0, 10, 20, 30, 40):
        dd = trihedral_direction(off)
        ov = trihedral_area_overlap(dd)
        rt, se = trihedral_area_raytrace(dd, rng)
        print(f"     {off:3d} deg          {ov:.4f}        {rt:.4f} +- {se:.4f}        {20 * math.log10(ov / peak):+6.2f} dB")
        CHECK_CLOSE(rt, ov, 3 * se + 1e-12, "ray trace = aperture overlap within 3 s.e.")
    half3 = optimize.brentq(lambda o: 20 * math.log10(trihedral_area_overlap(trihedral_direction(o)) / peak) + 3, 5, 35,
                            xtol=1e-6)
    print(f"  -3 dB at {half3:.1f} deg off axis in azimuth (flat 1 m plate: {math.degrees(half):.3f} deg)")
    rt3, se3 = trihedral_area_raytrace(trihedral_direction(half3), rng)
    CHECK_CLOSE(rt3, peak * 10 ** (-3 / 20), 3 * se3, "ray trace at the -3 dB angle")

    # ==========================================================================
    example("3.18", "Reflectors for X-band SAR and a 77 GHz sensor")
    tri10 = float(radar.trihedral_rcs(1.0, 10e9))
    print(f"  1 m edges at 10 GHz: {db(tri10):.2f} dBsm (1 m^2 plate: {db(float(radar.flat_plate_rcs(1.0, 10e9))):.2f} dBsm, "
          f"difference {db(tri10) - db(float(radar.flat_plate_rcs(1.0, 10e9))):+.2f} dB)")
    CHECK_CLOSE(db(tri10) - db(float(radar.flat_plate_rcs(1.0, 10e9))), -db(3.0), 1e-9, "trihedral/plate = 1/3")
    CHECK_CLOSE(db(tri10), 36.68, 0.005, "36.68 dBsm")
    for f, target in ((10e9, 20.0), (10e9, 40.0), (77e9, 10.0), (77e9, 20.0)):
        lam_f = C / f
        edge = (3 * 10 ** (target / 10) * lam_f**2 / (4 * math.pi)) ** 0.25
        print(f"  {target:4.0f} dBsm at {f / 1e9:3.0f} GHz: edge {edge * 100:6.2f} cm")
        CHECK_CLOSE(db(float(radar.trihedral_rcs(edge, f))), target, 1e-9, "edge inverts trihedral_rcs")
    t77 = float(radar.trihedral_rcs(1.0, 77e9))
    print(f"  the same 1 m reflector at 77 GHz: {db(t77):.2f} dBsm ({db(t77) - db(tri10):+.2f} dB)")
    CHECK_CLOSE(db(t77) - db(tri10), 20 * math.log10(7.7), 1e-9, "f^2 scaling")

    # ==========================================================================
    example("3.19", "A target of many scatterers")
    rng = np.random.default_rng(320)
    n_sc = 20
    xy = np.column_stack([rng.uniform(-7.5, 7.5, n_sc), rng.uniform(-1.5, 1.5, n_sc)])
    lam3 = C / 3e9
    k3 = 2 * math.pi / lam3
    asp = np.radians(np.arange(0.0, 360.0, 0.005))
    rr = np.outer(np.cos(asp), xy[:, 0]) + np.outer(np.sin(asp), xy[:, 1])
    sig = np.abs(np.exp(-2j * k3 * rr).sum(axis=1)) ** 2          # each scatterer 1 m^2
    m = sig.mean()
    nv = sig.var() / m**2
    above = float(np.mean(sig > m))
    print(f"  {n_sc} scatterers of 1 m^2 in a 15 m x 3 m box, S-band, {len(asp)} aspects over 360 deg")
    print(f"  mean sigma {m:.2f} m^2 (sum of the parts: {n_sc}); variance/mean^2 {nv:.3f} (1 - 1/N = {1 - 1 / n_sc:.3f})")
    print(f"  P(sigma > mean) = {above:.3f} (exponential: e^-1 = {math.exp(-1):.3f});  min {db(sig.min()):+.1f} dBsm, max {db(sig.max()):+.1f} dBsm")
    CHECK_CLOSE(m, n_sc, 0.05, "mean RCS = sum of the parts (5 %)")
    CHECK_CLOSE(nv, 1 - 1 / n_sc, 0.1, "normalized variance 1 - 1/N (10 %)")
    CHECK_CLOSE(above, math.exp(-1), 0.03, "exceedance of the mean ~ e^-1")
    CHECK(sig.max() <= n_sc**2 * (1 + 1e-12), "never above N^2 (all in phase)")
    cut = sig[(asp >= math.radians(40)) & (asp <= math.radians(41))]
    print(f"  between 40 and 41 deg of aspect: {db(cut.min()):+.1f} to {db(cut.max()):+.1f} dBsm")

    # ==========================================================================
    example("3.20", "How fast the echo decorrelates")
    L = 15.0
    dth = lam3 / (2 * L)
    df = C / (2 * L)
    print(f"  L = 15 m at 3 GHz: aspect change lam/(2L) = {dth * 1e3:.3f} mrad = {math.degrees(dth):.3f} deg; frequency step c/(2L) = {df / 1e6:.2f} MHz")
    rng = np.random.default_rng(321)
    n_real, n_s = 20000, 30
    x = rng.uniform(-L / 2, L / 2, (n_real, n_s))
    ph = rng.uniform(0, 2 * math.pi, (n_real, n_s))          # phases from the random down-range positions
    e0 = np.exp(1j * ph).sum(axis=1)
    print("  aspect change    field correlation   sinc(2 L sin(dtheta)/lam)")
    for frac in (0.25, 0.5, 1.0):
        dt = frac * dth
        e1 = (np.exp(1j * ph) * np.exp(-2j * k3 * x * math.sin(dt))).sum(axis=1)
        rho = abs(np.mean(e0 * np.conj(e1))) / np.mean(np.abs(e0) ** 2)
        want = abs(np.sinc(2 * L * math.sin(dt) / lam3))
        print(f"   {frac:4.2f} lam/(2L)        {rho:.3f}               {want:.3f}")
        CHECK_CLOSE(rho, want, 0.02, "field correlation = sinc")
    # a car at 77 GHz (Exercise)
    print(f"  car, L = 4.5 m at 77 GHz: lam/(2L) = {lam77 / 9 * 1e3:.3f} mrad = {math.degrees(lam77 / 9):.4f} deg")

    # ==========================================================================
    example("3.21", "One dominant scatterer: chi-square with 4 degrees of freedom")
    ratio_dom = 1 + math.sqrt(2)
    p_rest = 1 / (1 + ratio_dom)
    amp = math.sqrt(ratio_dom / (1 + ratio_dom))
    rng = np.random.default_rng(322)
    nmc = 400000
    z = amp + radar.complex_noise(nmc, p_rest, rng)
    pw = np.abs(z) ** 2
    nv_th = (2 * ratio_dom + 1) / (ratio_dom + 1) ** 2
    print(f"  dominant/rest power ratio 1 + sqrt(2) = {ratio_dom:.4f}: variance/mean^2 = {nv_th:.4f} (chi-square 4: 0.5);"
          f" Monte Carlo {pw.var() / pw.mean()**2:.4f}")
    CHECK_CLOSE(nv_th, 0.5, 1e-12, "(2a+1)/(a+1)^2 = 1/2 at a = 1 + sqrt 2")
    CHECK_CLOSE(pw.var() / pw.mean() ** 2, 0.5, 0.01, "Monte Carlo normalized variance")
    sq = math.sqrt(p_rest / 2)
    print("   x/mean   dominant+rest (exact)   chi-square 4   exponential")
    worst = 0.0
    for xx in (0.1, 0.5, 1.0, 2.0, 3.0):
        ric = float(radar.marcum_q(amp / sq, math.sqrt(xx) / sq))
        chi4 = (1 + 2 * xx) * math.exp(-2 * xx)
        print(f"   {xx:5.1f}       {ric:.4f}              {chi4:.4f}        {math.exp(-xx):.4f}")
        CHECK_CLOSE(float(np.mean(pw > xx)), ric, 0.003, "Monte Carlo tail = Marcum Q")
        worst = max(worst, abs(ric - chi4))
    CHECK(worst < 0.02, "chi-square 4 within 0.02 of the dominant-scatterer tail")

    # ==========================================================================
    example("3.22", "The steady target, single pulse")
    eta = -math.log(PFA)
    s0 = radar.swerling_required_snr_db(0.9, PFA, 0)
    T = float(radar.envelope_threshold(PFA))
    s0lin = 10 ** (s0 / 10)
    rice = integrate.quad(lambda r: float(radar.rician_pdf(r, math.sqrt(2 * s0lin))), T, 40, limit=200)[0]
    print(f"  P_fa = 1e-6: power threshold eta = -ln P_fa = {eta:.4f} (noise power 1); envelope threshold {T:.3f} sigma")
    print(f"  P_d = 0.9 needs SNR {s0:.2f} dB; integral of the Rice density above the threshold at that SNR: {rice:.6f}")
    CHECK_CLOSE(rice, 0.9, 1e-7, "Rice density integral = 0.9")
    CHECK_CLOSE(T, math.sqrt(2 * eta), 1e-12, "T = sqrt(2 eta) sigma")
    CHECK_CLOSE(s0, radar.required_snr_db(0.9, PFA), 1e-9, "Swerling 0 = steady-target required SNR")
    CHECK_CLOSE(s0, 13.18, 0.005, "13.18 dB")

    # ==========================================================================
    example("3.23", "Swerling 1 in closed form")
    s1 = radar.swerling_required_snr_db(0.9, PFA, 1)
    closed = db(math.log(PFA) / math.log(0.9) - 1)
    avg = swerling_pd_average(10 ** (s1 / 10), 1)
    rng = np.random.default_rng(3)
    mc1 = radar.monte_carlo_detection_probability(10 ** (s1 / 10), PFA, 40000, swerling=1, rng=rng)
    se = math.sqrt(0.9 * 0.1 / 40000)
    print(f"  P_d = 0.9, P_fa = 1e-6: S = ln P_fa/ln P_d - 1 = {math.log(PFA) / math.log(0.9) - 1:.3f} = {closed:.2f} dB")
    print(f"  Marcum Q averaged over the exponential SNR density at {s1:.2f} dB: P_d = {avg:.8f}")
    print(f"  Monte Carlo, 40000 trials: P_d = {mc1:.4f} (3 s.e. = {3 * se:.4f})")
    CHECK_CLOSE(s1, closed, 1e-8, "root = closed form")
    CHECK_CLOSE(avg, 0.9, 1e-7, "average of Marcum Q = 0.9")
    CHECK_CLOSE(mc1, 0.9, 3 * se, "Monte Carlo within 3 s.e.")

    # ==========================================================================
    example("3.24", "Swerling 3")
    s3 = radar.swerling_required_snr_db(0.9, PFA, 3)
    avg3 = swerling_pd_average(10 ** (s3 / 10), 2)
    mc3 = radar.monte_carlo_detection_probability(10 ** (s3 / 10), PFA, 40000, swerling=3, rng=rng)
    sb = 10 ** (s3 / 10)
    c_ = 1 + sb / 2
    print(f"  P_d = 0.9 needs {s3:.2f} dB: 1 + S/2 = {c_:.3f}, e^(-eta/(1+S/2)) = {math.exp(-eta / c_):.4f},"
          f" bracket 1 + eta (S/2)/(1+S/2)^2 = {1 + eta * (sb / 2) / c_**2:.4f}")
    print(f"  Marcum Q averaged over the chi-square-4 density: P_d = {avg3:.8f};  Monte Carlo {mc3:.4f} (3 s.e. = {3 * se:.4f})")
    CHECK_CLOSE(avg3, 0.9, 1e-7, "chi-square-4 average = 0.9")
    CHECK_CLOSE(mc3, 0.9, 3 * se, "Monte Carlo within 3 s.e.")
    CHECK_CLOSE(math.exp(-eta / c_) * (1 + eta * (sb / 2) / c_**2), 0.9, 1e-9, "factors multiply to 0.9")
    # the density of the square-law output, Swerling 3, by numerical averaging
    theta = sb / 2
    y0 = 20.0
    dens = integrate.quad(lambda S: math.exp(-(y0 + S) + 2 * math.sqrt(y0 * S) - S / theta)
                          * special.i0e(2 * math.sqrt(y0 * S)) * S / theta**2, 0, np.inf, limit=200)[0]
    CHECK_CLOSE(dens, (1 + y0 * theta / c_) * math.exp(-y0 / c_) / c_**2, 1e-8, "p(y) Laplace-transform result")

    # ==========================================================================
    example("3.25", "Fluctuation loss")
    print("   P_d     Swerling 0   Swerling 1   Swerling 3    loss 1    loss 3")
    table = {}
    for pd in (0.5, 0.8, 0.9, 0.95, 0.99):
        r_ = [radar.swerling_required_snr_db(pd, PFA, c) for c in (0, 1, 3)]
        table[pd] = r_
        print(f"   {pd:4.2f}    {r_[0]:6.2f} dB    {r_[1]:6.2f} dB    {r_[2]:6.2f} dB    {r_[1] - r_[0]:+6.2f}    {r_[2] - r_[0]:+6.2f}")
        CHECK_CLOSE(r_[1], db(math.log(PFA) / math.log(pd) - 1), 1e-8, "Swerling 1 closed form")
    CHECK_CLOSE(table[0.9][1] - table[0.9][0], 7.96, 0.005, "7.96 dB")
    CHECK_CLOSE(table[0.9][2] - table[0.9][0], 4.11, 0.005, "4.11 dB")
    print("  S-band radar of Chapter 1, sigma-bar = 1 m^2, P_d = 0.9:")
    rm = {}
    for c in (0, 1, 3):
        rm[c] = float(radar.max_detection_range(table[0.9][(0, 1, 3).index(c)], rcs=1.0, **SBAND))
        print(f"    Swerling {c}: R_max = {rm[c] / 1e3:6.1f} km")
    CHECK_CLOSE(rm[1] / rm[0], 10 ** (-(table[0.9][1] - table[0.9][0]) / 40), 1e-9, "range ratio = 10^(-loss/40)")
    print(f"    ratio Swerling 1/steady = {rm[1] / rm[0]:.3f} = 10^(-7.96/40)")

    # ==========================================================================
    example("3.26", "When fluctuation helps")
    lo = {c: radar.swerling_required_snr_db(0.3, PFA, c) for c in (0, 1, 3)}
    print(f"  P_d = 0.3: Swerling 0 {lo[0]:.2f} dB, Swerling 1 {lo[1]:.2f} dB, Swerling 3 {lo[3]:.2f} dB")
    CHECK(lo[1] < lo[0] and lo[3] < lo[0], "at P_d = 0.3 fluctuation helps")
    for c in (1, 3):
        gap = lambda pd, c=c: radar.swerling_required_snr_db(pd, PFA, c) - radar.swerling_required_snr_db(pd, PFA, 0)  # noqa: E731
        pc = optimize.brentq(gap, 0.2, 0.9, xtol=1e-10)
        s_c = radar.swerling_required_snr_db(pc, PFA, c)
        steady = float(radar.detection_probability(10 ** (s_c / 10), PFA))
        print(f"  Swerling {c} and steady cross at P_d = {pc:.4f}, SNR {s_c:.2f} dB (steady P_d there {steady:.4f})")
        CHECK_CLOSE(steady, pc, 1e-8, "same SNR, same P_d at the crossover")
    # probability that a Swerling 1 target's SNR exceeds its mean
    print(f"  Swerling 1: P(S > S-bar) = e^-1 = {math.exp(-1):.3f}; P(S > 3 S-bar) = e^-3 = {math.exp(-3):.4f}")

    # ==========================================================================
    example("3.27", "Ten pulses: scan-to-scan against pulse-to-pulse")
    n_p = 10
    eta10 = special.gammainccinv(n_p, PFA)
    s5 = 10 ** (5 / 10)
    p0 = float(radar.detection_probability(s5, PFA, n_p))
    p1 = integrate.quad(lambda x: float(radar.detection_probability(x, PFA, n_p)) * math.exp(-x / s5) / s5, 0, np.inf,
                        limit=200)[0]
    p2 = float(special.gammaincc(n_p, eta10 / (1 + s5)))
    rng = np.random.default_rng(328)
    nmc = 20000
    mc = [radar.monte_carlo_detection_probability(s5, PFA, nmc, n_p, c, rng) for c in (0, 1, 2)]
    print(f"  10 pulses, mean SNR 5 dB per pulse, P_fa = 1e-6 (square-law sum, threshold {eta10:.3f}):")
    for name, p, q_ in (("Swerling 0 (steady)", p0, mc[0]), ("Swerling 1 (one draw per scan)", p1, mc[1]),
                        ("Swerling 2 (a draw per pulse)", p2, mc[2])):
        se_ = math.sqrt(p * (1 - p) / nmc)
        print(f"    {name:31s} P_d = {p:.4f}   Monte Carlo {q_:.4f} (3 s.e. {3 * se_:.4f})")
        CHECK_CLOSE(q_, p, 3 * se_, "Monte Carlo within 3 s.e.")
    CHECK_CLOSE(float(special.gammaincc(n_p, eta10)), PFA, 1e-12, "threshold gives P_fa")
    CHECK(p0 > p2 > p1, "steady > pulse-to-pulse > scan-to-scan")

    # ==========================================================================
    print("\n--- Exercise answers")
    # 3.1
    s_e1 = 4 * math.pi * 5e3**2 * 1e-8
    print(f"3.1  sigma = 4 pi (5 km)^2 (1e-4)^2 = {s_e1:.4f} m^2 = {db(s_e1):.2f} dBsm")
    CHECK_CLOSE(s_e1, math.pi, 1e-12, "3.1 pi m^2")
    # 3.2
    r_e2 = float(radar.max_detection_range(13.2, rcs=0.1, **SBAND))
    print(f"3.2  R_max for -10 dBsm = {r_e2 / 1e3:.2f} km")
    CHECK_CLOSE(r_e2, 165890.6871 * 0.1**0.25, 1e-6, "3.2 165.89 km x 10^(-1/4)")
    # 3.4
    print(f"3.3  1:20 model: full scale = model + {20 * math.log10(20):.2f} dB = {-20 + 20 * math.log10(20):+.2f} dBsm")
    CHECK_CLOSE(db(float(radar.sphere_rcs(2.0, 1e9)) / float(radar.sphere_rcs(0.1, 20e9))), 20 * math.log10(20), 1e-9,
                "3.3 scaling with s = 20")
    # 3.7
    print(f"3.5  terms at ka = 50: {int(50 + 4 * 50 ** (1 / 3) + 2)}; at ka = 100: {int(100 + 4 * 100 ** (1 / 3) + 2)}")
    CHECK(len(radar._sphere_mie_terms(50.0)[0]) == 66, "3.5 66 terms")
    # 3.10 (THEORY Ex 1)
    s_ray = 9 * math.pi * (2 * math.pi / 0.1) ** 4 * 1e-3**6
    mie_1mm = float(radar.sphere_rcs(1e-3, C / 0.1))
    print(f"3.7  ka = {2 * math.pi * 1e-3 / 0.1:.4f}: Rayleigh {s_ray:.4e} m^2 = {db(s_ray):.2f} dBsm; Mie {mie_1mm:.4e} m^2;"
          f" Rayleigh/Mie - 1 = {s_ray / mie_1mm - 1:.2%}")
    CHECK_CLOSE(s_ray / mie_1mm, 1.0, 1e-3, "3.7 Rayleigh vs Mie")
    # 3.11 resonance-peak radius at 77 GHz and 3 GHz
    a77 = 1.028 * (C / 77e9) / (2 * math.pi)
    a3 = 1.028 * (C / 3e9) / (2 * math.pi)
    print(f"3.8  peak radius ka = 1.028: {a77 * 1e3:.3f} mm at 77 GHz, {a3 * 100:.2f} cm at 3 GHz")
    CHECK_CLOSE(float(radar.sphere_rcs_normalized(2 * math.pi * a77 / (C / 77e9))), 3.655, 1e-3, "3.8 at the peak")
    # 3.12 ellipsoid
    ae_, be_, ce_ = 2.0, 1.0, 4.0
    print(f"3.9  ellipsoid 2 x 1 x 4 m along its 4 m axis: pi a^2 b^2/c^2 = {math.pi * ae_**2 * be_**2 / ce_**2:.4f} m^2;"
          f" along its 1 m axis: {math.pi * ae_**2 * ce_**2 / be_**2:.2f} m^2")
    CHECK_CLOSE(math.pi * (ae_**2 / ce_) * (be_**2 / ce_), math.pi / 4, 1e-12, "3.9 pi rho1 rho2")
    # 3.14 rain
    print(f"3.10 (10/3)^4 = {(10 / 3) ** 4:.1f} = {40 * math.log10(10 / 3):.2f} dB")
    s3g = float(radar.sphere_rcs(0.5e-3, 3e9))
    s10g = float(radar.sphere_rcs(0.5e-3, 10e9))
    CHECK_CLOSE(db(s10g / s3g), 40 * math.log10(10 / 3), 0.05, "3.10 Mie ratio for a 0.5 mm sphere")
    print(f"     Mie, 0.5 mm conducting sphere: {db(s10g / s3g):.2f} dB")
    # 3.15
    d_s = db(float(radar.sphere_rcs(0.1, 3e9))) - db(math.pi * 0.01)
    print(f"3.11 10 cm sphere at 3 GHz: {d_s:+.2f} dB from pi a^2")
    CHECK_CLOSE(d_s, devs["S"], 1e-12, "3.11 same as Example 3.13")
    # 30 cm sphere at S-band
    f_ = np.linspace(2.7e9, 3.3e9, 801)
    d30 = radar.db10(radar.sphere_rcs(0.3, f_)) - db(math.pi * 0.09)
    w30 = float(d30[np.argmax(np.abs(d30))])
    print(f"3.11 30 cm sphere, 2.7-3.3 GHz: ka = {2 * math.pi * 0.3 * 3e9 / C:.2f}, worst {w30:+.2f} dB from pi a^2 (10 cm: {worst10['S']:+.2f} dB)")
    CHECK(abs(w30) < abs(worst10["S"]) / 3, "3.11 bigger sphere, smaller ripple")
    # 3.17
    print(f"3.13 sign: half-power half-width {math.degrees(math.asin(0.4429 * lam77 / (2 * side))):.4f} deg")
    hh = optimize.brentq(lambda t: float(radar.rect_plate_rcs(side, side, t, 77e9)) / s77 - 0.5, 1e-7, math.radians(0.18))
    CHECK_CLOSE(math.degrees(hh), math.degrees(math.asin(0.4429 * lam77 / (2 * side))), 2e-3, "3.13 half-power by root")
    # 3.19 (THEORY Ex 3)
    edge30 = (3 * 10 ** 3 * lam**2 / (4 * math.pi)) ** 0.25
    print(f"3.14 30 dBsm trihedral at 10 GHz: edge {edge30:.4f} m")
    CHECK_CLOSE(db(float(radar.trihedral_rcs(edge30, 10e9))), 30.0, 1e-9, "3.14 30 dBsm")
    # 3.23
    car = lam77 / 9
    print(f"3.18 car: {car * 1e3:.3f} mrad; at 20 m that is {car * 20 * 100:.2f} cm of lateral motion")
    # 3.25 (THEORY Ex 2)
    s_e = db(math.log(PFA) / math.log(0.5) - 1)
    print(f"3.19 Swerling 1, P_d = 0.5: {s_e:.2f} dB")
    CHECK_CLOSE(radar.swerling_required_snr_db(0.5, PFA, 1), s_e, 1e-8, "3.19 root")
    # 3.27
    s3_05 = radar.swerling_required_snr_db(0.5, PFA, 3)
    print(f"3.21 Swerling 3, P_d = 0.5: {s3_05:.2f} dB (steady {table[0.5][0]:.2f} dB)")
    CHECK_CLOSE(float(radar.swerling_detection_probability(10 ** (s3_05 / 10), PFA, 3)), 0.5, 1e-9, "3.27")
    CHECK_CLOSE(swerling_pd_average(10 ** (s3_05 / 10), 2), 0.5, 1e-7, "3.21 Marcum average")
    # 3.28
    loss99 = table[0.99][1] - table[0.99][0]
    print(f"3.22 Swerling 1 loss at P_d = 0.99: {loss99:.2f} dB; range factor {10 ** (-loss99 / 40):.3f}")
    r99 = [float(radar.max_detection_range(table[0.99][k], rcs=1.0, **SBAND)) for k in (0, 1)]
    CHECK_CLOSE(r99[1] / r99[0], 10 ** (-loss99 / 40), 1e-9, "3.22 range factor")
    # 3.30 Swerling 2, required SNR for P_d = 0.9 with 10 pulses
    s2_10 = optimize.brentq(lambda sdb: float(special.gammaincc(n_p, eta10 / (1 + 10 ** (sdb / 10)))) - 0.9, -10, 30, xtol=1e-12)
    s0_10 = radar.required_snr_db(0.9, PFA, n_p)
    print(f"3.23 10 pulses, P_d = 0.9: Swerling 2 needs {s2_10:.2f} dB per pulse, steady {s0_10:.2f} dB")
    mc2 = radar.monte_carlo_detection_probability(10 ** (s2_10 / 10), PFA, nmc, n_p, 2, rng)
    CHECK_CLOSE(mc2, 0.9, 3 * math.sqrt(0.09 / nmc), "3.23 Monte Carlo")


main()
sys.exit(book_finish(3))
