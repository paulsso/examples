"""Chapters 1-6 of the quantum-mechanics notebooks (cell lists for gen_notebooks.py)."""

CH1 = dict(
    n=1, slug="ch01-planck-and-photons",
    title="Why Quantum: Planck, Photons and de Broglie Waves",
    anchor="chapter-1--why-quantum-planck-photons-and-de-broglie-waves",
    intro="""\
You will put Planck's law next to the classical Rayleigh–Jeans law and watch
the classical one run away at high frequency, locate Wien's peak and recover
the Stefan–Boltzmann constant from the spectrum, draw Einstein's
stopping-voltage line, and compute de Broglie wavelengths from the
electronvolt to the MeV. The last section builds a two-slit pattern one
particle at a time. Every function comes from `qm.py`, in SI units.""",
    cells=[
("md", """\
## Planck against Rayleigh–Jeans

Equipartition gives every cavity mode `k_B T`, and the number of modes grows
as `ν²`, so the classical radiance `2ν²k_BT/c²` grows without bound. Planck's
quanta freeze out the modes with `hν ≫ k_BT`. The ratio of the two laws is
exactly `(eˣ − 1)/x` with `x = hν/(k_BT)`: right panel."""),
("code", """\
T_sun = 5772.0                                   # K, the Sun's effective temperature
nu = np.linspace(1e12, 1.6e15, 2000)             # Hz

fig, ax = plt.subplots(1, 2, figsize=(12, 4))
for T in (3000.0, 4500.0, T_sun):
    ax[0].plot(nu / 1e12, qm.planck_radiance_nu(nu, T) * 1e8, label=f"Planck, T = {T:.0f} K")
ax[0].plot(nu / 1e12, qm.rayleigh_jeans_radiance_nu(nu, T_sun) * 1e8, "k--",
           label="Rayleigh–Jeans, 5772 K")
ax[0].set_ylim(0, 1.3 * qm.planck_radiance_nu(nu, T_sun).max() * 1e8)
ax[0].set_xlabel("frequency ν (THz)")
ax[0].set_ylabel("B_ν (10⁻⁸ W m⁻² sr⁻¹ Hz⁻¹)")
ax[0].legend()

x = np.logspace(-2, 1.3, 300)                    # x = hν / kT
nu_x = x * qm.K_B * T_sun / qm.H_PLANCK
ratio = qm.rayleigh_jeans_radiance_nu(nu_x, T_sun) / qm.planck_radiance_nu(nu_x, T_sun)
ax[1].loglog(x, ratio, lw=3, alpha=0.5, label="RJ / Planck from qm")
ax[1].loglog(x, np.expm1(x) / x, "k--", label="(eˣ − 1)/x")
ax[1].set_xlabel("x = hν / k_B T")
ax[1].set_ylabel("Rayleigh–Jeans / Planck")
ax[1].legend()
plt.tight_layout()
plt.show()

for xv in (0.01, 1.0, 10.0):
    n = xv * qm.K_B * T_sun / qm.H_PLANCK
    print(f"x = {xv:5}: RJ/Planck = {qm.rayleigh_jeans_radiance_nu(n, T_sun) / qm.planck_radiance_nu(n, T_sun):.6g}")"""),
("md", """\
## Wien's peak and the Stefan–Boltzmann law

Per unit wavelength the peak sits at the root of `x = 5(1 − e^{−x})`,
`x = 4.965…`, so `λ_max T = b = hc/(x k_B) = 2.898 mm K`. The curves below are
each scaled to their own maximum; the dotted lines are `b/T`. Integrating the
spectrum gives `σT⁴`, with `σ` built from `∫x³/(eˣ − 1) dx = π⁴/15`."""),
("code", """\
from scipy import integrate

x5 = qm.wien_peak_x(5)
b = qm.wien_displacement_constant()
print(f"Wien root x = {x5:.10f}, b = {b * 1e3:.7f} mm K")
print(f"B_nu peaks at x = {qm.wien_peak_x(3):.6f} (a different density, a different peak)")

lam = np.linspace(100e-9, 3000e-9, 6000)
fig, ax = plt.subplots(figsize=(8, 4))
for T in (3000.0, 4500.0, T_sun):
    B = qm.planck_radiance_lambda(lam, T)
    line, = ax.plot(lam * 1e9, B / B.max(), label=f"T = {T:.0f} K")
    ax.axvline(b / T * 1e9, color=line.get_color(), ls=":")
    print(f"T = {T:6.0f} K: numerical peak {lam[np.argmax(B)] * 1e9:7.1f} nm, b/T = {b / T * 1e9:7.1f} nm")
ax.set_xlabel("wavelength λ (nm)")
ax.set_ylabel("B_λ / max B_λ")
ax.legend()
plt.show()

sigma = qm.stefan_boltzmann_from_planck()
nu_all = np.linspace(1e9, 4e15, 400001)
flux = np.pi * integrate.trapezoid(qm.planck_radiance_nu(nu_all, T_sun), nu_all)
print(f"integral x^3/(e^x - 1) = {qm.planck_integral():.12f}, pi^4/15 = {np.pi**4 / 15:.12f}")
print(f"sigma = {sigma:.6e} W m^-2 K^-4")
print(f"pi * integral of B_nu at 5772 K = {flux:.6e} W/m^2; sigma T^4 = {sigma * T_sun**4:.6e} W/m^2")"""),
("md", """\
## The photoelectric effect

Einstein's law `eV_s = hν − φ` is a straight line in frequency whose slope is
`h/e`, the same for every metal, with a threshold at `λ = hc/φ`. With
`φ = 2.28 eV` (about that of sodium) the threshold is at 543.8 nm, in the
green; a larger work function moves it into the ultraviolet."""),
("code", """\
lam = np.linspace(120e-9, 700e-9, 1000)
nu = qm.C_LIGHT / lam
fig, ax = plt.subplots(figsize=(8, 4))
for phi in (2.28, 4.5):
    vs = qm.stopping_voltage(lam, phi)
    ax.plot(nu / 1e15, vs, label=f"φ = {phi} eV")
    on = vs > 0
    slope = np.polyfit(nu[on], vs[on], 1)[0]
    print(f"phi = {phi} eV: threshold {1e9 * qm.H_PLANCK * qm.C_LIGHT / (phi * qm.EV):.1f} nm, "
          f"slope e dV/dnu = {slope * qm.E_CHARGE:.6e} J s (h = {qm.H_PLANCK:.6e})")
ax.set_xlabel("frequency ν (PHz)")
ax.set_ylabel("stopping voltage V_s (V)")
ax.legend()
plt.show()
print(f"a 400 nm photon carries {qm.photon_energy_ev(400e-9):.4f} eV")"""),
("md", """\
## Matter waves

`λ = h/p` for an electron of kinetic energy `K`: at 100 eV it is 0.1226 nm,
the spacing of atoms in a crystal, which is why crystals diffract electrons.
The relativistic momentum shortens `λ` by about `K/(4mc²)`; the right panel
compares that estimate with the exact ratio."""),
("code", """\
K = np.logspace(-2, 6, 400)                      # eV
lam_nr = qm.de_broglie_wavelength(K)
lam_r = qm.de_broglie_wavelength(K, relativistic=True)
mc2 = qm.M_E * qm.C_LIGHT**2 / qm.EV             # electron rest energy in eV

fig, ax = plt.subplots(1, 2, figsize=(12, 4))
ax[0].loglog(K, lam_nr * 1e9, label="non-relativistic h/√(2mK)")
ax[0].loglog(K, lam_r * 1e9, "--", label="relativistic")
for k_ev in (54.0, 100.0):
    ax[0].plot(k_ev, qm.de_broglie_wavelength(k_ev) * 1e9, "ko")
ax[0].axhline(0.215, color="gray", ls=":", label="nickel row spacing 0.215 nm")
ax[0].set_xlabel("kinetic energy K (eV)")
ax[0].set_ylabel("λ (nm)")
ax[0].legend()
ax[1].loglog(K, lam_nr / lam_r - 1, label="exact λ_nr/λ_r − 1")
ax[1].loglog(K, K / (4 * mc2), "--", label="K/(4mc²)")
ax[1].set_xlabel("kinetic energy K (eV)")
ax[1].legend()
plt.tight_layout()
plt.show()

for k_ev in (54.0, 100.0):
    lam1 = qm.de_broglie_wavelength(k_ev)
    print(f"K = {k_ev:5.1f} eV: lambda = {lam1 * 1e9:.7f} nm, "
          f"first Davisson-Germer maximum at {np.degrees(np.arcsin(lam1 / 0.215e-9)):.1f} deg")"""),
("md", """\
## Two slits, one particle at a time

The Fraunhofer pattern of two slits is `cos²(πd sinθ/λ)` under the
single-slit envelope; the bright fringes are spaced `Δy = λL/d`. Below, a
HeNe laser (632.8 nm) on slits 0.25 mm apart, with a screen 1 m away. Then
the same pattern is sampled one detection at a time (seeded): each particle
arrives as a dot, and the fringes appear only in the accumulated record."""),
("code", """\
lam, d, L, w = 632.8e-9, 0.25e-3, 1.0, 0.05e-3
y = np.linspace(-12e-3, 12e-3, 4001)
I_two = qm.double_slit_intensity(y, lam, d, L)
I_env = qm.double_slit_intensity(y, lam, d, L, slit_width=w)
print(f"fringe spacing lambda L / d = {qm.fringe_spacing(lam, d, L) * 1e3:.4f} mm")

rng = np.random.default_rng(1)
fig, ax = plt.subplots(1, 4, figsize=(14, 3.2), sharey=False)
ax[0].plot(y * 1e3, I_two, lw=0.8, label="point slits")
ax[0].plot(y * 1e3, I_env, label=f"slit width {w * 1e3:.2f} mm")
ax[0].set_xlabel("screen position y (mm)")
ax[0].legend(fontsize=8)
p = I_env / I_env.sum()
for a, n_hits in zip(ax[1:], (50, 500, 20000)):
    hits = rng.choice(y, size=n_hits, p=p)
    a.hist(hits * 1e3, bins=120, range=(-12, 12), color="k")
    a.set_title(f"{n_hits} particles")
    a.set_xlabel("y (mm)")
plt.tight_layout()
plt.show()"""),
("md", """\
## Try this

- Evaluate `qm.planck_radiance_nu` and `qm.rayleigh_jeans_radiance_nu` at
  `T = 300` K (a room-temperature body) on a grid from 1 to 100 THz: where is
  the peak now, and how large is the Rayleigh–Jeans error there?
- Solve `x = 3(1 − e^{−x})` with `qm.wien_peak_x(3)` and convert the `B_ν`
  peak of the Sun to `c/ν` (THEORY.md, Exercise 1). Why is it not `b/T`?
- Use `qm.de_broglie_wavelength(0.0253, mass=...)` with the neutron mass
  (`scipy.constants.m_n`) for a thermal neutron (Exercise 3).
- Make the slit width `w` approach `d` in the last cell: which fringes vanish
  first?"""),
    ])


CH2 = dict(
    n=2, slug="ch02-schrodinger-equation",
    title="The Wave Function and the Schrödinger Equation",
    anchor="chapter-2--the-wave-function-and-the-schrödinger-equation",
    intro="""\
A free Gaussian packet is propagated exactly by FFT and compared with the
closed form at every step: you will watch it move at the group velocity,
spread as `σ(t) = σ₀√(1 + (ħt/(2mσ₀²))²)`, and develop a chirp in its phase.
Then the probability current, the continuity equation, a real packet that
spreads without moving, and the slow lattice waves of the finite-difference
Hamiltonian. Units `ħ = m = 1` throughout.""",
    cells=[
("md", """\
## A packet that moves and spreads

`free_evolve_fft` multiplies each Fourier component by `e^{−iħk²t/(2m)}`,
which is exact for the free particle. The dotted curves are
`free_gaussian_exact`; they lie on top of the FFT results. The packet starts
with `σ₀ = 1` and `k₀ = 2` on a periodic grid of 4096 points over `L = 200`."""),
("code", """\
n, L = 4096, 200.0
x, dx, k = qm.fft_periodic_grid(n, L)
sigma0, k0 = 1.0, 2.0
psi0 = qm.gaussian_packet(x, sigma0, k0)

fig, ax = plt.subplots(figsize=(10, 3.8))
for t in (0, 2, 5, 10):
    psi = qm.free_evolve_fft(psi0, dx, t)
    ax.plot(x, np.abs(psi)**2, label=f"t = {t}")
    ax.plot(x, np.abs(qm.free_gaussian_exact(x, t, sigma0, k0))**2, "k:", lw=1)
ax.set_xlim(-6, 32)
ax.set_xlabel("x")
ax.set_ylabel("|ψ(x, t)|²")
ax.legend()
plt.show()"""),
("md", """\
## Width, centre and norm

`position_moments` returns the norm, `⟨x⟩` and `Δx` of the evolved packet.
The centre moves at `ħk₀/m`; the width follows `gaussian_width`, slowly at
first and linearly once `t` exceeds the spreading time `τ = 2mσ₀²/ħ`. The
norm stays at 1 to round-off: the propagator is a pure phase in `k`."""),
("code", """\
ts = np.linspace(0, 12, 49)
moments = np.array([qm.position_moments(qm.free_evolve_fft(psi0, dx, t), x) for t in ts])
norm, mean, width = moments.T

fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
ax[0].plot(ts, width, "o", ms=3, label="Δx from the FFT packet")
ax[0].plot(ts, qm.gaussian_width(ts, sigma0), label="σ(t) closed form")
ax[0].plot(ts, ts / (2 * sigma0), "--", label="late-time slope ħΔk/m")
ax[0].set_xlabel("t")
ax[0].legend()
ax[1].plot(ts, mean - k0 * ts, label="⟨x⟩ − ħk₀t/m")
ax[1].plot(ts, norm - 1, label="norm − 1")
ax[1].set_xlabel("t")
ax[1].legend()
plt.tight_layout()
plt.show()
print(f"max |norm - 1| = {np.abs(norm - 1).max():.1e}, "
      f"max |dx - sigma(t)| = {np.abs(width - qm.gaussian_width(ts, sigma0)).max():.1e}")"""),
("md", """\
## The chirp: the phase gradient is a velocity

Writing `ψ = √ρ e^{iS/ħ}` makes `∂ₓS/m` a velocity field. For the spreading
Gaussian it is `v = ħk₀/m + (x − ⟨x⟩)t/(4σ₀⁴ + t²)`: fast components run
ahead. Below, the real part of `ψ` at `t = 10` and the local wave number
read off the unwrapped phase, against that formula."""),
("code", """\
t = 10.0
psi = qm.free_evolve_fft(psi0, dx, t)
inside = np.abs(x - k0 * t) < 2.5 * qm.gaussian_width(t, sigma0)
k_local = np.gradient(np.unwrap(np.angle(psi)), dx)
k_formula = k0 + (x - k0 * t) * t / (4 * sigma0**4 + t**2)

fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
ax[0].plot(x, psi.real, lw=0.8, label="Re ψ")
ax[0].plot(x, np.abs(psi), "k", label="|ψ|")
ax[0].set_xlim(5, 35)
ax[0].set_xlabel("x")
ax[0].legend()
ax[1].plot(x[inside], k_local[inside], lw=3, alpha=0.5, label="∂ₓ(phase) from ψ")
ax[1].plot(x[inside], k_formula[inside], "k--", label="k₀ + (x − k₀t)t/(4σ₀⁴ + t²)")
ax[1].set_xlabel("x")
ax[1].set_ylabel("local wave number")
ax[1].legend()
plt.tight_layout()
plt.show()"""),
("md", """\
## Probability current and continuity

`probability_current` computes `j = (ħ/m) Im(ψ*∂ₓψ)`, with the derivative
taken spectrally. At `t = 3` it equals `ρ v` from the velocity field above,
and `∫ j dx = ⟨p⟩/m = 2`. Central differences give a flux slightly too low.
A *real* packet (`k₀ = 0`) carries no current at all: it spreads in place."""),
("code", """\
t = 3.0
psi = qm.free_evolve_fft(psi0, dx, t)
rho = np.abs(psi)**2
j = qm.probability_current(psi, dx)
v = k0 + (x - k0 * t) * t / (4 * sigma0**4 + t**2)
j_cd = qm.probability_current(psi, dx, spectral=False)
print(f"integral of j: spectral {np.sum(j) * dx:.10f}, central differences {np.sum(j_cd) * dx:.10f}")

dt = 1e-4
drho_dt = (np.abs(qm.free_evolve_fft(psi0, dx, t + dt))**2
           - np.abs(qm.free_evolve_fft(psi0, dx, t - dt))**2) / (2 * dt)
dj_dx = np.gradient(j, dx)

real0 = qm.gaussian_packet(x, sigma0, 0.0)
real5 = qm.free_evolve_fft(real0, dx, 5.0)

fig, ax = plt.subplots(1, 3, figsize=(15, 3.8))
ax[0].plot(x, j, lw=3, alpha=0.5, label="j")
ax[0].plot(x, rho * v, "k--", label="ρ v")
ax[0].set_xlim(-2, 14)
ax[0].legend()
ax[0].set_title("current at t = 3")
ax[1].plot(x, drho_dt, label="∂ρ/∂t")
ax[1].plot(x, -dj_dx, "k--", label="−∂j/∂x")
ax[1].set_xlim(-2, 14)
ax[1].legend()
ax[1].set_title("continuity")
ax[2].plot(x, np.abs(real0)**2, label="real packet, t = 0")
ax[2].plot(x, np.abs(real5)**2, label="t = 5")
ax[2].set_xlim(-12, 12)
ax[2].legend()
ax[2].set_title(f"∫j dx = {np.sum(qm.probability_current(real5, dx)) * dx:.1e}")
plt.tight_layout()
plt.show()"""),
("md", """\
## The naive grid: finite differences run slow

`fd_hamiltonian` has the lattice dispersion `E(k) = ħ²(1 − cos kh)/(mh²)`, so
its waves travel at `ħ sin(kh)/(mh)` instead of `ħk/m`. Evolving the same
packet with the dense finite-difference Hamiltonian at `h = 0.1` puts it at
9.921 instead of 10 at `t = 5`. The sweep shows the lag growing with `h`,
exactly as the lattice group velocity predicts."""),
("code", """\
t = 5.0
fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
hs, lags, preds = [0.05, 0.1, 0.2, 0.3], [], []
for h_target in hs:
    xg, h = qm.grid(int(round(60.0 / h_target)) - 1, 60.0)
    H = qm.fd_hamiltonian(np.zeros_like(xg), h)
    psi_fd = qm.evolve(H, qm.gaussian_packet(xg, sigma0, k0), t)
    mean_fd = np.sum(xg * np.abs(psi_fd)**2) * h / qm.norm_on_grid(psi_fd, h)
    pred = t * np.sin(k0 * h) / h * np.exp(-h**2 / (8 * sigma0**2))
    lags.append(k0 * t - mean_fd)
    preds.append(k0 * t - pred)
    print(f"h = {h:.4f}: <x>(5) = {mean_fd:.6f}, lattice prediction {pred:.6f}, "
          f"norm - 1 = {qm.norm_on_grid(psi_fd, h) - 1:.1e}")
    if h_target == 0.1:
        ax[0].plot(xg, np.abs(psi_fd)**2, label="finite differences, h = 0.1")
        ax[0].plot(xg, np.abs(qm.free_gaussian_exact(xg, t, sigma0, k0))**2, "k--", label="exact")
ax[0].set_xlim(0, 20)
ax[0].legend()
ax[0].set_xlabel("x")
ax[1].plot(hs, lags, "o", label="lag of the FD packet")
ax[1].plot(hs, preds, "k--", label="from ħ sin(kh)/(mh)")
ax[1].set_xlabel("grid spacing h")
ax[1].set_ylabel("10 − ⟨x⟩(5)")
ax[1].legend()
plt.tight_layout()
plt.show()"""),
("md", """\
## Try this

- Double `σ₀`: how does the spreading time change? (It grows as `σ₀²`.)
- Set `k0 = 0` where `psi0` is built (the first plotting cell), re-run the
  cells below it, and confirm that `⟨x⟩` stays at 0 while the packet spreads.
- Take `k0 = 8` with `h = 0.1` in the last cell: the lattice error grows like
  `(kh)²/6`. What spacing keeps the speed within 0.1% (Exercise 4)?
- Superpose two packets moving in opposite directions and watch the
  interference fringes when they overlap."""),
    ])


CH3 = dict(
    n=3, slug="ch03-uncertainty",
    title="Observables, Operators and Uncertainty",
    anchor="chapter-3--observables-operators-and-uncertainty",
    intro="""\
Here the momentum distribution is computed by FFT, the uncertainty product
`Δx·Δp` is followed in time for a spreading Gaussian, and the ground state of
the infinite well is checked against `ħ√(π²/12 − 1/2) = 0.568ħ`. You will see
why one estimate of `Δp` converges at second order and the other only at
first, and what `[x, p] = iħ` becomes on a finite grid. Units `ħ = 1`.""",
    cells=[
("md", """\
## Momentum space

`momentum_distribution` Fourier-transforms `ψ` on the grid, with the phase of
the grid origin and the normalization `Σ|φ|²Δp = 1`. For the Gaussian of
Chapter 2 (`σ₀ = 1`, `k₀ = 2`) it is again a Gaussian, centred at `ħk₀` with
spread `ħ/(2σ₀)`. Free evolution only changes the phases of `φ(p)`, so `Δp`
stays put while `Δx` grows, and the product rises above `ħ/2` as
`√(1 + (t/2)²)/2`."""),
("code", """\
x, dx, _ = qm.fft_periodic_grid(4096, 200.0)
sigma0, k0 = 1.0, 2.0
psi0 = qm.gaussian_packet(x, sigma0, k0)
p, phi = qm.momentum_distribution(psi0, x)
sigma_p = 1 / (2 * sigma0)
phi_exact = (2 * np.pi * sigma_p**2) ** -0.25 * np.exp(-(p - k0)**2 / (4 * sigma_p**2))

ts = np.linspace(0, 10, 41)
dxs, dps = [], []
for t in ts:
    psi = qm.free_evolve_fft(psi0, dx, t)
    dxs.append(qm.position_moments(psi, x)[2])
    dps.append(qm.momentum_spread_fft(psi, x)[1])
dxs, dps = np.array(dxs), np.array(dps)

fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
ax[0].plot(p, np.abs(phi)**2, lw=3, alpha=0.5, label="|φ(p)|² by FFT")
ax[0].plot(p, phi_exact**2, "k--", label="closed form")
ax[0].set_xlim(0, 4)
ax[0].set_xlabel("p (ħ/length)")
ax[0].legend()
ax[1].plot(ts, dxs * dps, "o", ms=3, label="Δx·Δp")
ax[1].plot(ts, np.sqrt(1 + (ts / 2)**2) / 2, label="√(1 + (t/2)²)/2")
ax[1].plot(ts, dps, label="Δp (constant)")
ax[1].axhline(0.5, color="gray", ls=":")
ax[1].set_xlabel("t")
ax[1].legend()
plt.tight_layout()
plt.show()
print(f"t = 0: dx dp = {dxs[0] * dps[0]:.8f}")"""),
("md", """\
## The infinite well: not a Gaussian

The well states are the eigenvectors of `fd_hamiltonian` with `V = 0` on
`[0, 1]`. Their momentum densities peak at `p = 0` for the ground state and
near (inside) `±nπħ/L` for the excited states, and have a heavy tail: the
kinks at the walls make `|φ(p)|² ∝ p⁻⁴`. The product `Δx·Δp`, with `Δp` from `momentum_spread_fd`, follows `ħ√(n²π²/12 − 1/2)`, which is 0.568ħ
for the ground state, 13.6% above the Gaussian's `ħ/2`."""),
("code", """\
n = 399
xb, h = qm.grid(n, 1.0, centered=False)
E, V = qm.eigenstates(qm.fd_hamiltonian(np.zeros(n), h), k=5, h=h)

fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
for m in range(3):
    p, phi = qm.momentum_distribution(V[:, m], xb, pad=16)
    ax[0].loglog(p[p > 0], np.abs(phi[p > 0])**2, lw=0.8, label=f"n = {m + 1}")
pp = np.logspace(1.3, 2.9, 20)
ax[0].loglog(pp, 4 * np.pi / pp**4, "k--", label="∝ p⁻⁴")
ax[0].set_xlim(1, 800)
ax[0].set_ylim(1e-11, 1)
ax[0].set_xlabel("p > 0 (ħ/L)")
ax[0].legend()

levels = np.arange(1, 6)
products = [qm.position_moments(V[:, m], xb)[2] * qm.momentum_spread_fd(V[:, m], h)[1] for m in range(5)]
ax[1].plot(levels, products, "o", ms=8, label="grid, h = 1/400")
ax[1].plot(levels, np.sqrt(levels**2 * np.pi**2 / 12 - 0.5), "k+", ms=12, label="ħ√(n²π²/12 − 1/2)")
ax[1].axhline(0.5, color="gray", ls=":", label="ħ/2")
ax[1].set_xlabel("well state n")
ax[1].set_ylabel("Δx·Δp (ħ)")
ax[1].legend()
plt.tight_layout()
plt.show()
for m in range(2):
    print(f"n = {m + 1}: dx dp = {products[m]:.6f} hbar")"""),
("md", """\
## Two estimates of Δp, two orders of convergence

`momentum_spread_fd` is the kinetic energy of the same finite-difference
operator and converges as `h²`. `momentum_spread_fft` sums `p²|φ(p)|²` up to
the Nyquist momentum `πħ/h`; the `p⁻²` tail beyond it is lost, an error
`∝ h`. On the log-log plot the slopes are 2 and 1."""),
("code", """\
exact = np.sqrt(np.pi**2 / 12 - 0.5)
hs, err_fd, err_fft = [], [], []
for n in (49, 99, 199, 399, 799):
    xb, h = qm.grid(n, 1.0, centered=False)
    _, V = qm.eigenstates(qm.fd_hamiltonian(np.zeros(n), h), k=1, h=h)
    sx = qm.position_moments(V[:, 0], xb)[2]
    hs.append(h)
    err_fd.append(abs(sx * qm.momentum_spread_fd(V[:, 0], h)[1] - exact))
    err_fft.append(abs(sx * qm.momentum_spread_fft(V[:, 0], xb, pad=4)[1] - exact))
hs = np.array(hs)
plt.figure(figsize=(6, 4))
plt.loglog(hs, err_fd, "o-", label="FD kinetic energy")
plt.loglog(hs, err_fft, "s-", label="FFT momentum sum")
plt.loglog(hs, err_fd[0] * (hs / hs[0])**2, "k:", label="∝ h²")
plt.loglog(hs, err_fft[0] * (hs / hs[0]), "k--", label="∝ h")
plt.xlabel("grid spacing h")
plt.ylabel("|Δx·Δp − 0.568…|")
plt.legend()
plt.show()
print("error ratios when h halves: FD", np.round(np.array(err_fd[:-1]) / err_fd[1:], 3),
      " FFT", np.round(np.array(err_fft[:-1]) / err_fft[1:], 3))"""),
("md", """\
## [x, p] on a grid

No finite matrices satisfy `[X, P] = iħ·1`: a commutator has trace zero. With
the central-difference `P` of `fd_momentum_matrix`, `⟨[X, P]⟩ = iħ⟨cos kh⟩`,
close to `iħ` for smooth states and close to `−iħ` for the zigzag modes at
the top of the lattice spectrum. Robertson's inequality still holds for every
state, because its proof needs only Cauchy–Schwarz: the histogram shows
`ΔX·ΔP` divided by the bound for 500 seeded random states."""),
("code", """\
n = 199
xg, h = qm.grid(n, 20.0)
X, P = np.diag(xg), qm.fd_momentum_matrix(n, h)
C = qm.commutator(X, P)
print(f"Tr [X, P] = {np.trace(C):.1e}")

_, modes = qm.eigenstates(qm.fd_hamiltonian(np.zeros(n), h))      # the sine modes, unit vectors
m = np.arange(1, n + 1)
mode_values = [(qm.expectation(C, modes[:, i]) / 1j).real for i in range(n)]

# operator_spread and robertson_bound, with X², P² and [X, P] formed once for 500 states
X2, P2 = X @ X, P @ P
def robertson_ratio(s):
    spread = lambda A, A2: np.sqrt(qm.expectation(A2, s).real - qm.expectation(A, s).real**2)
    return spread(X, X2) * spread(P, P2) / (0.5 * abs(qm.expectation(C, s)))

rng = np.random.default_rng(0)
ratios = []
for _ in range(500):
    s = rng.normal(size=n) + 1j * rng.normal(size=n)
    ratios.append(robertson_ratio(s / np.linalg.norm(s)))
g = qm.gaussian_packet(xg, 1.0, 2.0) * np.sqrt(h)
g /= np.linalg.norm(g)
print(f"lattice Gaussian: <[X,P]>/(i hbar) = {(qm.expectation(C, g) / 1j).real:.8f}, "
      f"Robertson ratio = {qm.operator_spread(X, g) * qm.operator_spread(P, g) / qm.robertson_bound(X, P, g):.6f}")

fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
ax[0].plot(m, mode_values, "o", ms=3, label="⟨[X, P]⟩/(iħ), sine mode m")
ax[0].plot(m, np.cos(m * np.pi / (n + 1)), "k", lw=1, label="cos(mπ/(n + 1))")
ax[0].set_xlabel("mode m")
ax[0].legend()
ax[1].hist(np.log10(ratios), bins=30)
ax[1].set_xlabel("log₁₀ [ΔX·ΔP / (½|⟨[X, P]⟩|)]  (random states)")
plt.tight_layout()
plt.show()
print(f"smallest ratio over 500 random states: {min(ratios):.1f}")"""),
("md", """\
## Try this

- Replace the infinite well by a harmonic potential in the second cell: does
  the ground state reach `ħ/2`?
- In the FFT estimate, try `pad=1` and `pad=16`: padding refines the momentum
  grid but cannot recover the tail beyond the Nyquist momentum.
- Gabor's limit `Δt·Δf ≥ 1/(4π)` is the same inequality for signals; see
  [python-audio](../../python-audio/THEORY.md#9-the-stft-cola-uncertainty-detection-wiener).
  For a window with `σ_t = 10 ms`, what is the smallest `Δf` (Exercise 3)?
- Look for a state with a small Robertson ratio among superpositions of the
  top lattice modes."""),
    ])


CH4 = dict(
    n=4, slug="ch04-square-wells",
    title="Square Wells and Bound States",
    anchor="chapter-4--square-wells-and-bound-states",
    intro="""\
The finite well `V = −V₀` for `|x| < a` is solved two ways: by root finding
on the transcendental equations, graphically and with `brentq`, and as the
eigenvalues of the finite-difference Hamiltonian in a box. You will see the
bound-state count `⌈2z₀/π⌉`, the second-order convergence that a careful
treatment of the edges restores, what a box that is too small does to the
top level, and the delta well as the limit of a narrow deep well.
Units `ħ = m = 1`.""",
    cells=[
("md", """\
## The graphical solution

With `z = a√(2m(E + V₀))/ħ` and `z₀ = a√(2mV₀)/ħ`, even states solve
`z tan z = √(z₀² − z²)` and odd states `−z cot z = √(z₀² − z²)`. Each branch
of the left-hand sides crosses the quarter circle once if `z₀` reaches it.
For `a = 1`, `V₀ = 32` we have `z₀ = 8` and `⌈16/π⌉ = 6` bound states; the
dots are the roots `finite_well_energies` returns."""),
("code", """\
a, v0 = 1.0, 32.0
z0 = qm.finite_well_z0(a, v0)
E_roots = qm.finite_well_energies(a, v0)
z_roots = a * np.sqrt(2 * (E_roots + v0))
print(f"z0 = {z0}, bound states: {len(E_roots)} (ceil(2 z0/pi) = {qm.finite_well_bound_count(z0)})")
print("energies:", np.round(E_roots, 8))

z = np.linspace(1e-3, z0, 6000)
even, odd = z * np.tan(z), -z / np.tan(z)
even[np.abs(even) > 30] = np.nan
odd[np.abs(odd) > 30] = np.nan
plt.figure(figsize=(9, 4))
plt.plot(z, even, label="z tan z (even)")
plt.plot(z, odd, label="−z cot z (odd)")
plt.plot(z, np.sqrt(z0**2 - z**2), "k", label="√(z₀² − z²)")
plt.plot(z_roots, np.sqrt(z0**2 - z_roots**2), "ko")
plt.ylim(0, 12)
plt.xlabel("z")
plt.legend()
plt.show()"""),
("md", """\
## Levels and wave functions

The same well on a grid of 999 points in a box `L = 10`, with the edge points
given the average `−V₀/2`. Each eigenfunction is drawn at the height of its
energy; the horizontal lines are the root-finding energies. The state `n`
has `n − 1` nodes, and the tails outside the well get longer as the energy
approaches 0."""),
("code", """\
L, n = 10.0, 999
x, h = qm.grid(n, L)
V = qm.finite_well_potential(x, a, v0)
E_fd, psi = qm.eigenstates(qm.fd_hamiltonian(V, h), k=6, h=h)

plt.figure(figsize=(9, 5))
plt.plot(x, V, "k", lw=2)
for i in range(6):
    plt.axhline(E_roots[i], color="gray", lw=0.5)
    plt.plot(x, E_fd[i] + 2.2 * psi[:, i] * np.sign(psi[np.argmax(np.abs(psi[:, i])), i]))
plt.xlim(-3, 3)
plt.ylim(-34, 4)
plt.xlabel("x")
plt.ylabel("energy, and ψ shifted to its level")
plt.show()
print("FD (h = 0.01) - root finding:", np.round(E_fd - E_roots, 6))"""),
("md", """\
## How many bound states?

A step every time `z₀` passes a multiple of `π/2`, and never zero: in one
dimension every attractive well binds at least one state, however shallow.
The count below comes from `finite_well_energies` (with `V₀ = ½`, so that
`z₀ = a`)."""),
("code", """\
z0s = np.linspace(0.02, 12, 600)
counts = [len(qm.finite_well_energies(z, 0.5)) for z in z0s]
plt.figure(figsize=(8, 3.5))
plt.plot(z0s, counts, lw=3, alpha=0.5, label="roots found")
plt.plot(z0s, np.ceil(2 * z0s / np.pi), "k--", label="⌈2z₀/π⌉")
plt.xlabel("well strength z₀")
plt.ylabel("bound states")
plt.legend()
plt.show()"""),
("md", """\
## Convergence, and the edge of a step

The three-point stencil has error `h²ψ⁗/12`, so for a smooth potential the
eigenvalues converge as `h²`. A step needs care: sampled naively, the
effective width of the well is uncertain by `O(h)`, and so is the energy.
Averaging the edge point restores second order; on the log-log plot the
slopes are 2 and 1."""),
("code", """\
E0 = E_roots[0]
hs, err_avg, err_naive = [], [], []
for n in (249, 499, 999, 1999):
    e_avg, h = qm.finite_well_fd_energies(a, v0, 10.0, n, k=1)
    e_naive, _ = qm.finite_well_fd_energies(a, v0, 10.0, n, k=1, edge_average=False)
    hs.append(h)
    err_avg.append(e_avg[0] - E0)
    err_naive.append(e_naive[0] - E0)
    print(f"h = {h:.4f}: error with edge = -V0/2 {err_avg[-1]:+.4e}, naive {err_naive[-1]:+.4e}")
hs = np.array(hs)
plt.figure(figsize=(6, 4))
plt.loglog(hs, np.abs(err_avg), "o-", label="edge point = −V₀/2")
plt.loglog(hs, np.abs(err_naive), "s-", label="naive step")
plt.loglog(hs, abs(err_avg[0]) * (hs / hs[0])**2, "k:", label="∝ h²")
plt.loglog(hs, abs(err_naive[0]) * (hs / hs[0]), "k--", label="∝ h")
plt.xlabel("h")
plt.ylabel("|E₀(h) − E₀|")
plt.legend()
plt.show()"""),
("md", """\
## A box that is too small

The Dirichlet walls at `±L/2` must leave room for the tails `e^{−κ|x|}`. As
the box shrinks, the deep levels barely move, but the top level, whose decay
length is the longest, rises through `E = 0` and drops out of the bound
spectrum. At `L = 3` the grid reports five bound states instead of six."""),
("code", """\
boxes = np.linspace(2.4, 12, 49)
levels = np.array([qm.finite_well_fd_energies(a, v0, Lb, int(round(Lb / 0.01)) - 1, k=7)[0]
                   for Lb in boxes])
plt.figure(figsize=(8, 4.5))
for i in range(7):
    plt.plot(boxes, levels[:, i], label=f"level {i}" if i < 6 else "first box state")
for e in E_roots:
    plt.axhline(e, color="gray", ls=":", lw=0.8)
plt.axhline(0, color="k", lw=0.8)
plt.ylim(-33, 6)
plt.xlabel("box length L")
plt.ylabel("eigenvalue (h = 0.01)")
plt.legend(ncol=2, fontsize=8)
plt.show()
e3, _ = qm.finite_well_fd_energies(a, v0, 3.0, 299, k=7)
print(f"L = 3: {int(np.sum(e3 < 0))} negative eigenvalues; level 5 at {e3[5]:+.4f} (true {E_roots[5]:.4f})")"""),
("md", """\
## The delta well as a limit

Shrink the well while holding its area `2aV₀ = α` fixed. A single bound state
survives, and its energy tends to `−mα²/(2ħ²)`, which is −0.5 for `α = 1`."""),
("code", """\
alpha = 1.0
half_widths = np.logspace(0.5, -6, 27)
lowest, number = [], []
for aw in half_widths:
    e = qm.finite_well_energies(aw, alpha / (2 * aw))
    lowest.append(e[0])
    number.append(len(e))
plt.figure(figsize=(7, 3.5))
plt.semilogx(half_widths, lowest, "o-", label="lowest level, area α fixed")
plt.axhline(qm.delta_well_energy(alpha), color="k", ls="--", label="−mα²/(2ħ²)")
plt.xlabel("half-width a")
plt.ylabel("E")
plt.legend()
plt.show()
print("number of bound states as the well narrows:", number)"""),
("md", """\
## Try this

- Make the well shallow (`v0 = 0.5`, `a = 0.2`): there is still one bound
  state. Compare its energy with the weak-well formula of Exercise 2.
- In the convergence cell, apply Richardson's extrapolation
  `(4E(h/2) − E(h))/3` to the edge-averaged values. How many digits do you
  gain? Why does it not help the naive step?
- Put two wells side by side and watch the levels pair up as the barrier
  between them grows.
- An electron in a well 10 eV deep and 1 nm wide: compute `z₀` in SI with
  `qm.finite_well_z0(a, v0, mass=qm.M_E, hbar=qm.HBAR)` (Exercise 3)."""),
    ])


CH5 = dict(
    n=5, slug="ch05-harmonic-oscillator",
    title="The Harmonic Oscillator",
    anchor="chapter-5--the-harmonic-oscillator",
    intro="""\
The oscillator in pictures: Hermite functions in the parabola and the
classical limit at large `n`, the ladder operators truncated to a finite
matrix (where `[a, a†] = 1` must fail), a coherent state that swings like a
classical particle without changing shape, a squeezed packet whose width
breathes, and the finite-difference levels with their predicted errors.
Oscillator units `ħ = m = ω = 1`.""",
    cells=[
("md", """\
## Hermite functions

`hermite_function` evaluates `ψ_n` by the stable three-term recurrence, so
large `n` is no problem. Left: the first six states, each drawn at its energy
`n + ½`. Right: `|ψ₄₀|²` against the classical probability density
`1/(π√(2E − x²))` of a particle with the same energy."""),
("code", """\
x = np.linspace(-5, 5, 1001)
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
ax[0].plot(x, x**2 / 2, "k")
for n in range(6):
    E = qm.oscillator_energy(n)
    ax[0].axhline(E, color="gray", lw=0.5)
    ax[0].plot(x, E + 0.45 * qm.hermite_function(n, x))
ax[0].set_ylim(0, 6.5)
ax[0].set_xlabel("x (√(ħ/mω))")

n = 40
E = qm.oscillator_energy(n)
xc = np.linspace(-10, 10, 4001)
turn = np.sqrt(2 * E)
classical = np.where(np.abs(xc) < turn, 1 / (np.pi * np.sqrt(np.clip(2 * E - xc**2, 1e-12, None))), 0)
ax[1].plot(xc, qm.hermite_function(n, xc)**2, lw=0.8, label="|ψ₄₀|²")
ax[1].plot(xc, classical, "k", label="classical density")
ax[1].set_ylim(0, 0.25)
ax[1].set_xlabel("x")
ax[1].legend()
plt.tight_layout()
plt.show()
print("orthonormality of psi_0..psi_5 (max deviation):",
      np.abs(np.array([[np.sum(qm.hermite_function(i, xc) * qm.hermite_function(j, xc)) * (xc[1] - xc[0])
                        for j in range(6)] for i in range(6)]) - np.eye(6)).max())"""),
("md", """\
## Truncation breaks the commutator

In the first `N` number states `a` is exact, but `a a†` misses the passage
through `|N⟩`, so `[a, a†]` is `1` everywhere except the last diagonal
element, `−(N − 1)`; the trace of a commutator of finite matrices is zero.
The "energy" `(x² + p²)/2` is wrong in the same place. The truncated `x` is
still useful: its eigenvalues are the Gauss–Hermite nodes."""),
("code", """\
N = 10
a, ad = qm.ladder_operators(N)
comm = np.diag(qm.commutator(a, ad)).real
X, P = qm.oscillator_xp_matrices(N)
energy = np.diag((X @ X + P @ P).real / 2)
nodes = np.linalg.eigvalsh(X)
print("diag [a, a+]       =", comm)
print("diag (x^2 + p^2)/2 =", energy)
print("max |eig(x) - Gauss-Hermite nodes| =",
      np.abs(nodes - np.sort(np.polynomial.hermite.hermgauss(N)[0])).max())

fig, ax = plt.subplots(1, 2, figsize=(12, 3.5))
ax[0].bar(np.arange(N), comm)
ax[0].set_title("diagonal of [a, a†], N = 10")
ax[0].set_xlabel("level n")
ax[1].bar(np.arange(N), energy, label="(x² + p²)/2 from truncated x, p")
ax[1].plot(np.arange(N), np.arange(N) + 0.5, "k_", ms=20, mew=2, label="n + ½")
ax[1].set_xlabel("level n")
ax[1].legend()
plt.tight_layout()
plt.show()"""),
("md", """\
## A coherent state

`coherent_state(α, N)` returns the number-basis amplitudes; their squares are
a Poisson distribution with mean and variance `|α|²`. Each `|n⟩` only gains
the phase `e^{−i(n+½)t}`, so the evolution is exact in the number basis:
`⟨x⟩` follows `√2|α| cos t` and `Δx·Δp` stays at `½`. The density map
(right) is `coherent_wavefunction(α e^{−it}, x)`: a packet that swings
between the turning points without changing shape."""),
("code", """\
alpha, N = 2.0, 60
c = qm.coherent_state(alpha, N)
levels = np.arange(N)
log_fact = np.concatenate(([0.0], np.cumsum(np.log(levels[1:]))))
poisson = np.exp(-alpha**2 + levels * np.log(alpha**2) - log_fact)
X, P = qm.oscillator_xp_matrices(N)
ts = np.linspace(0, 2 * np.pi, 121)
mean_x, prod = [], []
for t in ts:
    ct = c * np.exp(-1j * (levels + 0.5) * t)
    mean_x.append(qm.expectation(X, ct).real)
    prod.append(qm.operator_spread(X, ct) * qm.operator_spread(P, ct))
print(f"<n> = {np.sum(levels * abs(c)**2):.6f}, Var n = {np.sum(levels**2 * abs(c)**2) - np.sum(levels * abs(c)**2)**2:.6f}")
print(f"max |dx dp - 1/2| over the period: {np.max(np.abs(np.array(prod) - 0.5)):.1e}")

xs = np.linspace(-6, 6, 301)
tt = np.linspace(0, 4 * np.pi, 200)
density = np.array([np.abs(qm.coherent_wavefunction(alpha * np.exp(-1j * t), xs))**2 for t in tt])

fig, ax = plt.subplots(1, 3, figsize=(15, 3.8))
ax[0].bar(levels[:16], np.abs(c[:16])**2, label="|⟨n|α⟩|²")
ax[0].plot(levels[:16], poisson[:16], "ko", label="Poisson, mean 4")
ax[0].set_xlabel("n")
ax[0].legend()
ax[1].plot(ts, mean_x, "o", ms=3, label="⟨x⟩(t)")
ax[1].plot(ts, np.sqrt(2) * alpha * np.cos(ts), "k", label="√2 α cos t")
ax[1].set_xlabel("t")
ax[1].legend()
ax[2].imshow(density.T, origin="lower", aspect="auto", extent=(0, 4 * np.pi, -6, 6))
ax[2].set_xlabel("t")
ax[2].set_ylabel("x")
plt.tight_layout()
plt.show()"""),
("md", """\
## A squeezed packet breathes

A Gaussian narrower than the ground state, displaced to the same `x₀ = 2√2`,
evolved on the grid (`h = 0.05`) with a single `unitary_propagator` step
applied repeatedly. Its centre still follows the classical orbit (Ehrenfest),
but its width oscillates at `2ω`, while the coherent state keeps
`Δx = 1/√2`."""),
("code", """\
xg, h = qm.grid(399, 20.0)
H = qm.fd_hamiltonian(xg**2 / 2, h)
dt = np.pi / 100
U = qm.unitary_propagator(H, dt)
x0 = 2 * np.sqrt(2)
packets = {"coherent, σ = 1/√2": qm.gaussian_packet(xg, 1 / np.sqrt(2), x0=x0),
           "squeezed, σ = 0.35": qm.gaussian_packet(xg, 0.35, x0=x0)}
times = dt * np.arange(401)
fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
for name, psi in packets.items():
    means, widths = [], []
    for _ in times:
        _, m, s = qm.position_moments(psi, xg)
        means.append(m)
        widths.append(s)
        psi = U @ psi
    ax[0].plot(times, means, label=name)
    ax[1].plot(times, widths, label=name)
ax[0].plot(times, x0 * np.cos(times), "k:", label="x₀ cos t")
ax[0].set_xlabel("t")
ax[0].set_ylabel("⟨x⟩")
ax[0].legend(fontsize=8)
ax[1].set_xlabel("t")
ax[1].set_ylabel("Δx")
ax[1].legend(fontsize=8)
plt.tight_layout()
plt.show()"""),
("md", """\
## Finite-difference levels

The grid Hamiltonian replaces `p²/2` by `(1 − cos ph)/h²`, which lowers level
`n` by about `h²(2n² + 2n + 1)/32`. The errors grow like `n²` and fall by 4
when `h` halves."""),
("code", """\
k = 10
nlev = np.arange(k)
fig, ax = plt.subplots(figsize=(7, 4))
for npts in (199, 399):
    e, h = qm.fd_oscillator_levels(npts, 20.0, k)
    ax.plot(nlev, e - qm.oscillator_energy(nlev), "o", label=f"grid, h = {h:.3f}")
    ax.plot(nlev, -h**2 * (2 * nlev**2 + 2 * nlev + 1) / 32, "k--", lw=1)
ax.set_xlabel("level n")
ax.set_ylabel("E_n(h) − (n + ½)")
ax.legend(title="dashed: −h²(2n² + 2n + 1)/32")
plt.show()
e1, _ = qm.fd_oscillator_levels(199, 20.0, 4)
e2, _ = qm.fd_oscillator_levels(399, 20.0, 4)
print("error ratio when h halves:", np.round((e1 - nlev[:4] - 0.5) / (e2 - nlev[:4] - 0.5), 3))"""),
("md", """\
## Try this

- Compute `⟨3|x⁴|3⟩` from truncated matrices with `N = 5` and `N = 6`
  (Exercise 2). Which basis gives the exact 18.75, and why?
- Use a complex `alpha` such as `2j` in the coherent-state cell: where does
  the packet start, and in which direction does it move?
- Make the squeezed packet *wider* than the ground state. Does its width
  still oscillate at `2ω`?
- Replace `x**2 / 2` by `x**2 / 2 + 0.1 * x**4` in the grid Hamiltonian and
  look ahead to Chapter 11."""),
    ])


CH6 = dict(
    n=6, slug="ch06-tunneling",
    title="Scattering in One Dimension: Steps, Barriers and Tunneling",
    anchor="chapter-6--scattering-in-one-dimension-steps-barriers-and-tunneling",
    intro="""\
Transmission and reflection as functions of energy: the potential step with
and without the flux factor, the rectangular barrier with its transmission
resonances, the transfer-matrix method that handles any staircase potential,
the WKB estimate and how far off it is, resonant tunneling through two
barriers, and two SI examples, an electron at a thin barrier and the
tunneling current of an STM. Units `ħ = m = 1` unless SI is stated.""",
    cells=[
("md", """\
## The step: why the flux factor matters

For a wave incident on `V = V₀θ(x)`, `step_amplitudes` gives `r` and `t`, and
`step_coefficients` the probabilities `R = |r|²` and `T = (k₂/k₁)|t|²`. Above
the step `|t|² > 1`: the slower wave piles up. Dropping the velocity factor
would make "the transmission" exceed one. Below the step `R = 1`. At
`E = 2V₀`, `T = 0.970563`."""),
("code", """\
E = np.linspace(0.01, 5, 1000)                   # in units of V0 = 1
R, T = qm.step_coefficients(E, 1.0)
r, t = qm.step_amplitudes(E, 1.0)
plt.figure(figsize=(8, 4))
plt.plot(E, R, label="R")
plt.plot(E, T, label="T = (k₂/k₁)|t|²")
plt.plot(E, np.abs(t)**2, "--", label="|t|²  (no flux factor)")
plt.plot(E, R + T, "k:", label="R + T")
plt.xlabel("E / V₀")
plt.ylim(0, 2.1)
plt.legend()
plt.show()
R2, T2 = qm.step_coefficients(2.0, 1.0)
print(f"E = 2 V0: R = {R2:.6f}, T = {T2:.6f}, |t|^2 = {abs(qm.step_amplitudes(2.0, 1.0)[1])**2:.6f}")"""),
("md", """\
## The rectangular barrier

`barrier_transmission` is the closed form, with the `sinh²` branch below the
top and the `sin²` branch above. The dots come from
`transfer_matrix_scattering`, which matches `ψ` and `ψ′` at each edge and
knows nothing of the closed form. Above the top, `T = 1` at the resonances
`qa = nπ` (dotted lines for `a = 2`), where the reflections from the two
edges cancel."""),
("code", """\
E = np.linspace(0.02, 14, 2000)
Es = np.linspace(0.13, 13.9, 31)
plt.figure(figsize=(9, 4))
for width in (1.0, 2.0):
    line, = plt.plot(E, qm.barrier_transmission(E, 1.0, width), label=f"closed form, a = {width}")
    tm = [qm.transfer_matrix_scattering(e, [0.0, width], [0.0, 1.0, 0.0])[1] for e in Es]
    plt.plot(Es, tm, "o", color=line.get_color(), ms=4)
for n in (1, 2, 3):
    plt.axvline(1.0 + (n * np.pi / 2.0)**2 / 2, color="gray", ls=":")
plt.axvline(1.0, color="k", lw=0.8)
plt.xlabel("E (V₀ = 1)")
plt.ylabel("T")
plt.legend()
plt.show()
worst = max(abs(qm.transfer_matrix_scattering(e, [0.0, 1.0], [0.0, 1.0, 0.0])[1]
                - qm.barrier_transmission(e, 1.0, 1.0)) for e in Es)
print(f"max |transfer matrix - closed form| (a = 1): {worst:.1e}")"""),
("md", """\
## WKB and its missing prefactor

At `E = V₀/2` (`κ = 1`) the exact transmission is `1/cosh²(κa)`, while WKB
gives `exp(−2κa)`. For a thick barrier the ratio tends to the prefactor
`16E(V₀ − E)/V₀² = 4` that WKB drops at the sharp edges; for a thin one the
error is not even a constant factor. `wkb_transmission` integrates `κ` over
the forbidden part of a sampled potential."""),
("code", """\
widths = np.linspace(0.1, 6, 60)
exact = qm.barrier_transmission(0.5, 1.0, widths)
wkb = []
for w in widths:
    xs = np.linspace(-1.0, w + 1.0, 20001)
    wkb.append(qm.wkb_transmission(0.5, xs, np.where((xs > 0) & (xs < w), 1.0, 0.0)))
wkb = np.array(wkb)
fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
ax[0].semilogy(widths, exact, label="exact")
ax[0].semilogy(widths, wkb, "--", label="WKB exp(−2κa)")
ax[0].set_xlabel("barrier width a")
ax[0].set_ylabel("T at E = V₀/2")
ax[0].legend()
ax[1].plot(widths, exact / wkb)
ax[1].axhline(4, color="k", ls=":", label="16E(V₀ − E)/V₀² = 4")
ax[1].set_xlabel("barrier width a")
ax[1].set_ylabel("exact / WKB")
ax[1].legend()
plt.tight_layout()
plt.show()"""),
("md", """\
## A smooth barrier as a staircase

`V₀ sech²(αx)` has a closed-form transmission. The transfer-matrix method
approximates it by a staircase of 6000 steps and follows the exact curve;
WKB is closer than for the rectangle, but still low by a factor of about
`exp(πα/(4√(2V₀))) = 1.32` at all energies well below the top, because `α` is
not small compared with `√(2mV₀)/ħ`."""),
("code", """\
v0, al = 1.0, 0.5
s = np.sqrt(2 * v0 / al**2 - 0.25)
energies = np.linspace(0.1, 1.6, 300)
kk = np.sqrt(2 * energies)
t_exact = np.sinh(np.pi * kk / al)**2 / (np.sinh(np.pi * kk / al)**2 + np.cosh(np.pi * s)**2)
xe = np.linspace(-30.0, 30.0, 6001)
xm = (xe[:-1] + xe[1:]) / 2
stairs = np.r_[0.0, v0 / np.cosh(al * xm)**2, 0.0]
e_dots = np.linspace(0.15, 1.55, 15)
t_stair = [qm.transfer_matrix_scattering(e, xe, stairs)[1] for e in e_dots]
xs = np.linspace(-30.0, 30.0, 60001)
e_wkb = energies[energies < v0]
t_wkb = [qm.wkb_transmission(e, xs, v0 / np.cosh(al * xs)**2) for e in e_wkb]
plt.figure(figsize=(8, 4))
plt.semilogy(energies, t_exact, label="exact (sech² formula)")
plt.semilogy(e_dots, t_stair, "o", label="6000-step staircase")
plt.semilogy(e_wkb, t_wkb, "--", label="WKB")
plt.xlabel("E (V₀ = 1, α = 0.5)")
plt.ylabel("T")
plt.legend()
plt.show()"""),
("md", """\
## Resonant tunneling

Two barriers of width 2 with a gap of 3. Amplitudes, not probabilities,
multiply: the reflections between the barriers add in phase at the
quasi-bound energies of the well, and there `T` reaches 1 although each
barrier alone passes only a few percent. The dotted curve is the naive
product of the two single-barrier transmissions."""),
("code", """\
def t_double(e):
    return qm.transfer_matrix_scattering(e, [0.0, 2.0, 5.0, 7.0], [0.0, 1.0, 0.0, 1.0, 0.0])[1]

E = np.linspace(0.02, 0.98, 3000)
T2 = np.array([t_double(e) for e in E])
T1 = qm.barrier_transmission(E, 1.0, 2.0)
plt.figure(figsize=(9, 4))
plt.semilogy(E, T2, label="two barriers (transfer matrix)")
plt.semilogy(E, T1, label="one barrier")
plt.semilogy(E, T1**2, "k:", label="T₁·T₂ (probabilities multiplied)")
plt.xlabel("E (V₀ = 1)")
plt.ylabel("T")
plt.legend()
plt.show()
i = np.argmax(T2[E < 0.5])
fine = np.linspace(E[i] - 1e-3, E[i] + 1e-3, 4001)          # refine the first peak
T_fine = np.array([t_double(e) for e in fine])
e_res = fine[np.argmax(T_fine)]
print(f"first resonance at E = {e_res:.6f}: T = {T_fine.max():.8f}; "
      f"one barrier alone {float(qm.barrier_transmission(e_res, 1.0, 2.0)):.6f}")"""),
("md", """\
## Two SI examples

An electron at 1 eV meets a 2 eV barrier: the transmission falls
exponentially with the width (0.5 nm gives 2.4%). In a scanning tunneling
microscope with a 4.5 eV work function the current falls by a factor 8.8 for
each ångström of extra gap."""),
("code", """\
ev, me, hb = qm.EV, qm.M_E, qm.HBAR
widths_nm = np.linspace(0.05, 1.5, 30)
T_si = [qm.transfer_matrix_scattering(1 * ev, [0.0, w * 1e-9], [0.0, 2 * ev, 0.0], mass=me, hbar=hb)[1]
        for w in widths_nm]
kappa_stm = np.sqrt(2 * me * 4.5 * ev) / hb
gap = np.linspace(0, 5, 100)                    # extra gap in angstrom
fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
ax[0].semilogy(widths_nm, T_si, "o-")
ax[0].set_xlabel("barrier width (nm)")
ax[0].set_ylabel("T, electron at 1 eV, V₀ = 2 eV")
ax[1].semilogy(gap, np.exp(-2 * kappa_stm * gap * 1e-10))
ax[1].set_xlabel("extra tip–sample gap (Å)")
ax[1].set_ylabel("relative tunneling current")
plt.tight_layout()
plt.show()
print(f"T(0.5 nm) = {qm.transfer_matrix_scattering(ev, [0.0, 0.5e-9], [0.0, 2 * ev, 0.0], mass=me, hbar=hb)[1]:.6f}; "
      f"STM: factor {np.exp(2 * kappa_stm * 1e-10):.3f} per angstrom")"""),
("md", """\
## Try this

- A step *down*: `qm.step_coefficients(E, -3 * E)` reflects although a
  classical particle never would (Exercise 1).
- Make the double barrier asymmetric (widths 2 and 2.5): how high does the
  first peak still get (Exercise 4)?
- Build a random staircase as in THEORY.md's worked example and check
  `R + T = 1`. Nothing in the algorithm enforces it.
- The time-dependent picture, a wave packet hitting the barrier, is in
  [computational-physics](../../computational-physics/THEORY.md#chapter-12--quantum-dynamics-unitarity-and-transmission)."""),
    ])

CHAPTERS_1_6 = [CH1, CH2, CH3, CH4, CH5, CH6]
