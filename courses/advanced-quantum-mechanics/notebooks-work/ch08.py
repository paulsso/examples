SLUG = "path-integrals"
TITLE = "Path Integrals in Quantum Mechanics"
ANCHOR = "chapter-8--path-integrals-in-quantum-mechanics"
INTRO = r"""
Time slicing done exactly. `aqm.time_sliced_kernel` carries out the
`N − 1` intermediate Fresnel integrals of the sliced path integral in
closed form, so this notebook can watch the oscillator kernel converge to
Mehler's as `ε²`, follow its phase through the caustic at `ωt = π`
(Exercise 3), switch to imaginary time and read the ground-state energy
and the ground-state density off a transfer matrix (Exercises 5 and 7),
and see the midpoint rule beat the prepoint rule for a vector potential
(Exercise 6). Units `ħ = m = ω = 1`.
"""

CELLS = [
    ("md", r"""
## Slicing the oscillator

At `t = 1`, `x_a = 0.3`, the left panel draws the `N`-slice kernel as a
function of `x_b` for a few `N`, against Mehler's kernel
(`aqm.mehler_kernel`). The right panel is the error at `x_b = −0.5`
against `N`: it falls as `1/N²`, the `O(ε²)` of the symmetric splitting.
For the free particle the slices compose exactly, and the printout shows
`K_N = K` for every `N`.
"""),
    ("code", r"""
xa, t = 0.3, 1.0
free = max(abs(aqm.time_sliced_kernel(-0.5, xa, t, n) / aqm.free_propagator(-0.5, xa, t) - 1) for n in range(2, 200))
print(f"free particle: max |K_N/K - 1| over N = 2..199: {free:.1e}")

xb = np.linspace(-2, 2, 201)
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
exact = aqm.mehler_kernel(xb, xa, t)
axes[0].plot(xb, exact.real, "k", lw=2, label="Mehler, Re")
axes[0].plot(xb, exact.imag, "k--", lw=2, label="Mehler, Im")
for n in (2, 4):
    kn = np.array([aqm.time_sliced_kernel(x, xa, t, n, omega=1.0) for x in xb])
    line, = axes[0].plot(xb, kn.real, lw=1, label=f"N = {n}, Re")
    axes[0].plot(xb, kn.imag, "--", lw=1, color=line.get_color())
axes[0].set(xlabel="x_b", ylabel="K(x_b, 1; 0.3, 0)", title="oscillator kernel at t = 1")
axes[0].legend(fontsize=8)

ns = np.array([5, 10, 20, 40, 80, 160, 320, 640])
err = np.array([abs(aqm.time_sliced_kernel(-0.5, xa, t, int(n), omega=1.0) - aqm.mehler_kernel(-0.5, xa, t)) for n in ns])
axes[1].loglog(ns, err, "o-", label="|K_N − K_Mehler|")
axes[1].loglog(ns, err[0] * (ns[0] / ns) ** 2, "k--", lw=0.8, label="∝ 1/N²")
axes[1].set(xlabel="slices N", title="convergence of the sliced path integral")
axes[1].legend()
plt.tight_layout()
plt.show()
print("error ratios N -> 2N:", np.round(err[:-1] / err[1:], 4))
"""),
    ("md", r"""
## Through the caustic

At `ωt = π` every path from `x_a` refocuses at `−x_a`, and the kernel's
prefactor `1/√(sin ωt)` diverges. Past each such focal point the kernel
picks up a factor `e^{−iπ/2}`, the Maslov index. Below, the phase of
`K e^{−iS_cl}` is plotted against `t` for the sliced kernel (`N = 400`)
and for Mehler's formula: it steps from `−π/4` to `−3π/4` and `−5π/4`. The
sliced product finds the steps by itself, through the principal square
roots of its Fresnel integrals. The printout is Exercise 3 at `t = 4`.
"""),
    ("code", r"""
xa, xb = 0.3, -0.5
times = np.concatenate([np.linspace(0.1, np.pi - 0.1, 40), np.linspace(np.pi + 0.1, 2 * np.pi - 0.1, 40),
                        np.linspace(2 * np.pi + 0.1, 3 * np.pi - 0.1, 40)])
s_cl = aqm.oscillator_classical_action(xb, xa, times)
sliced = np.array([aqm.time_sliced_kernel(xb, xa, t, 400, omega=1.0) for t in times])
mehler = aqm.mehler_kernel(xb, xa, times)
phase_sliced = np.unwrap(np.angle(sliced * np.exp(-1j * s_cl)))
phase_mehler = np.unwrap(np.angle(mehler * np.exp(-1j * s_cl)))
print(f"Exercise 3, t = 4: |K_400 - K_Mehler(nu = 1)| = {abs(aqm.time_sliced_kernel(xb, xa, 4.0, 400, omega=1.0) - aqm.mehler_kernel(xb, xa, 4.0)):.1e}")

fig, ax = plt.subplots(figsize=(8, 4))
ax.plot(times / np.pi, phase_mehler / np.pi, "k", lw=2, label="Mehler: −1/4 − ν/2")
ax.plot(times / np.pi, phase_sliced / np.pi, "C1.", ms=4, label="sliced, N = 400")
for k in (1, 2):
    ax.axvline(k, color="gray", ls=":")
ax.set(xlabel="ωt / π", ylabel=r"$\arg(K e^{-iS_{cl}})\,/\,\pi$", title="the Maslov phase of the oscillator kernel")
ax.legend()
plt.show()
"""),
    ("md", r"""
## Imaginary time: E₀ from a transfer matrix

One Euclidean slice is the transfer matrix
`T(x, y) ∝ exp{−[(x − y)²/(2Δτ) + Δτ(V(x) + V(y))/2]}`
(`aqm.euclidean_transfer_matrix`), and its eigenvalues give
`E_n = −ln λ_n/Δτ` (`aqm.transfer_matrix_spectrum`, a 301-point grid on
`[−8, 8]`). For the oscillator the lowest one is exactly the lattice
oscillator's `arccosh(1 + Δτ²/2)/(2Δτ)`, which tends to ½ as
`½ − Δτ²/48`. The right panel shows the four lowest levels: equally
spaced, with a spacing slightly below 1 that tends to 1 as `Δτ → 0`.
"""),
    ("code", r"""
ho = lambda x: 0.5 * x**2
dtaus = np.linspace(0.05, 1.0, 20)
levels = np.array([aqm.transfer_matrix_spectrum(ho, d, k=4)[1] for d in dtaus])
closed = np.arccosh(1 + dtaus**2 / 2) / (2 * dtaus)
for d in (0.4, 0.2, 0.1, 0.05):
    e0 = aqm.transfer_matrix_spectrum(ho, d, k=1)[1][0]
    print(f"dtau = {d:4}: E_0 = {e0:.10f}   arccosh form {np.arccosh(1 + d**2 / 2) / (2 * d):.10f}   E_0 - 1/2 = {e0 - 0.5:+.4e}")
print(f"Exercise 5, dtau = 0.5: E_0 = {aqm.transfer_matrix_spectrum(ho, 0.5, k=1)[1][0]:.5f}, expansion {0.5 - 0.25 / 48:.6f}")

fig, axes = plt.subplots(1, 2, figsize=(11, 4))
axes[0].plot(dtaus, levels[:, 0], "o", label="transfer matrix")
axes[0].plot(dtaus, closed, "k-", lw=1, label="arccosh(1 + Δτ²/2)/(2Δτ)")
axes[0].plot(dtaus, 0.5 - dtaus**2 / 48, "k--", lw=0.8, label="½ − Δτ²/48")
axes[0].set(xlabel="Δτ", ylabel="E₀", title="ground-state energy of the lattice oscillator")
axes[0].legend()
for n in range(4):
    axes[1].plot(dtaus, levels[:, n], "o-", ms=3, label=f"n = {n}")
    axes[1].axhline(n + 0.5, color="gray", ls=":", lw=0.8)
axes[1].set(xlabel="Δτ", ylabel="E_n", title="lowest four levels")
axes[1].legend()
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## The ground state from closed paths (Exercise 7)

The diagonal of `Tᴺ` is the Euclidean kernel `K_E(x, x; β)` with
`β = NΔτ`, and dividing by `Z = Tr Tᴺ` gives a density that tends to
`|ψ₀(x)|²` as `β → ∞`. The left panel shows it at three values of `β`
(dots: `Δτ = 0.025`), against the exact `K_E/Z` from
`aqm.euclidean_oscillator_kernel` (lines). At high temperature it is wide,
a classical thermal cloud; by `β = 10` it is the ground state. The right
panel shows `−ln Z/β` from `aqm.transfer_matrix_partition_function`
approaching `E₀ = ½`.
"""),
    ("code", r"""
x, h = aqm.grid(301, 16.0)
dtau = 0.025
T = aqm.euclidean_transfer_matrix(ho, x, dtau)
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
for beta in (0.5, 2.0, 10.0):
    tn = np.linalg.matrix_power(T, int(round(beta / dtau)))
    dens = np.diag(tn) / (h * np.trace(tn))
    exact = aqm.euclidean_oscillator_kernel(x, x, beta) * 2 * np.sinh(beta / 2)
    line, = axes[0].plot(x, exact, label=f"β = {beta:g}")
    axes[0].plot(x[::6], dens[::6], "o", ms=3, color=line.get_color())
    if beta == 10.0:
        print(f"beta = 10, x = 0: transfer matrix {dens[150]:.6f}, closed form {exact[150]:.6f}, 1/sqrt(pi) = {1 / np.sqrt(np.pi):.6f}")
axes[0].plot(x, np.exp(-x**2) / np.sqrt(np.pi), "k:", label="|ψ₀|²")
axes[0].set(xlabel="x", xlim=(-4, 4), ylabel="K_E(x, x; β) / Z", title="closed paths → ground-state density")
axes[0].legend()

betas = np.linspace(0.5, 12, 24)
z = [aqm.transfer_matrix_partition_function(ho, b, int(round(b / dtau))) for b in betas]
axes[1].plot(betas, -np.log(z) / betas, "o", label="−ln Z / β, transfer matrix")
axes[1].plot(betas, np.log(2 * np.sinh(betas / 2)) / betas, "k-", lw=1, label="exact oscillator")
axes[1].axhline(0.5, color="gray", ls=":")
axes[1].set(xlabel="β", title="free energy per β → E₀")
axes[1].legend()
plt.tight_layout()
plt.show()
print(f"Exercise 4, beta = 2: Tr T^200 at dtau = 0.01: {aqm.transfer_matrix_partition_function(ho, 2.0, 200):.7f}, "
      f"Z = 1/(2 sinh 1) = {1 / (2 * np.sinh(1)):.7f}")
"""),
    ("md", r"""
## Midpoint against prepoint (Exercise 6)

In one dimension `A = λx` is a pure gauge, so the exact kernel is the free
one times `e^{iλ(x_b² − x_a²)/2}`. Evaluated at the midpoint of each
slice, the sliced path integral reproduces this for every `N`. Evaluated
at the prepoint, it gains the factor `(1 − λε)^{−(N−1)/2}` in modulus,
which tends to `e^{λt/2}`, not to 1: the rough paths of the path integral
make the discretization matter.
"""),
    ("code", r"""
xa, xb, t, lam = 0.3, -0.5, 1.0, 1.0
gauge_free = np.exp(1j * lam * (xb**2 - xa**2) / 2) * aqm.free_propagator(xb, xa, t)
ns = np.unique(np.logspace(1, 3, 16).astype(int))
mid = [abs(aqm.time_sliced_kernel(xb, xa, t, int(n), gauge_slope=lam, rule="midpoint") / gauge_free) for n in ns]
pre = [abs(aqm.time_sliced_kernel(xb, xa, t, int(n), gauge_slope=lam, rule="prepoint") / gauge_free) for n in ns]
print(f"N = 1000: midpoint |K/K_exact| = {mid[-1]:.10f}, prepoint {pre[-1]:.5f}, e^(1/2) = {np.exp(0.5):.5f}")

fig, ax = plt.subplots(figsize=(7, 4))
ax.semilogx(ns, mid, "o-", label="midpoint")
ax.semilogx(ns, pre, "s-", label="prepoint")
ax.axhline(np.exp(lam * t / 2), color="gray", ls=":", label=r"$e^{\lambda t/2}$")
ax.set(xlabel="slices N", ylabel="|K_N| / |K_exact|", title="A = λx, λ = t = 1")
ax.legend()
plt.show()
"""),
    ("md", r"""
## Try this

- Exercise 1: integrate the Lagrangian `ẋ²/2 − x²/2` along
  `x_cl(s) = sin s/sin 1` and compare with `aqm.oscillator_classical_action(1, 0, 1)`.
- Put an anharmonic potential `x²/2 + x⁴/4` into the transfer-matrix cell.
  How does `E₀(Δτ)` approach its limit now?
- Replace `V = x²/2` with a double well and plot `K_E(x, x; β)/Z` as `β`
  grows: when does the density split into two peaks?
- Evolve a Gaussian packet with `aqm.evolve` on a grid for `t = π` and
  compare with `−iψ(−x)` (Exercise 3).
"""),
]
