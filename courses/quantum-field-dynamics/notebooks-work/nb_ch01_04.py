"""Notebooks for Chapters 1-4."""

CH1 = {
    "num": 1, "slug": "path-integrals", "title": "Path Integrals for Fields",
    "anchor": "chapter-1--path-integrals-for-fields",
    "intro": """
Every exact result of this chapter is one Gaussian integral, read with
x → φ(x). Here you check it by brute force on a grid, count Wick's pairings,
do Berezin integrals with explicit Grassmann algebra (det A, not
det A^{−1/2}), invert the kernel of a free field on an 8×8 Euclidean lattice
and compare it with the momentum sum, and finally watch one mode of the
Minkowski path integral spiral slowly towards its value, which is why the
next chapter rotates to imaginary time.
""",
    "pairs": [
        ("""
## Bosons and fermions: the Gaussian integral both ways

The left panel sums exp(−½xᵀAx + Jᵀx) over a tensor-product grid for the
3×3 matrix of the worked example and compares with the closed form
(2π)^{N/2} (det A)^{−1/2} exp(½JᵀA⁻¹J). The equal-weight sum (the
trapezoid rule, up to negligible endpoint terms) converges
exponentially for such smooth, decaying integrands. The same grid gives
⟨x⟩ = A⁻¹J and the covariance A⁻¹. The middle panel counts the pairings
`wick_pairings(n)` returns: (n − 1)!!, the number of terms of Wick's
theorem. The right panel does the fermionic version for random,
non-symmetric matrices: the Berezin integral of exp(−θ̄ᵀAθ) lands on the
diagonal, det A, because the Grassmann bilinear sees all of A.
""", r"""
A = np.array([[2, 0.5, 0], [0.5, 1.5, 0.3], [0, 0.3, 1]])
J = np.array([0.3, -0.2, 0.5])
exact = qfd.gaussian_integral_closed(A, J)
z, mean, second = qfd.gaussian_integral_grid(A, J)
G = np.linalg.inv(A)
print(f"Z: closed form {exact:.8f}, grid of 61^3 points {z:.8f}")
print(f"max |<x> - A^-1 J|            = {np.abs(mean - G @ J).max():.1e}")
print(f"max |<xx> - <x><x> - A^-1|    = {np.abs(second - np.outer(mean, mean) - G).max():.1e}")
print("the 3 pairings of 4 fields:", qfd.wick_pairings(4))

points = np.arange(9, 62, 4)
rel_err = [abs(qfd.gaussian_integral_grid(A, J, points=p)[0] / exact - 1) for p in points]
ns = np.arange(2, 13, 2)
pairings = [len(qfd.wick_pairings(n)) for n in ns]
double_factorial = [np.prod(np.arange(n - 1, 0, -2)) for n in ns]

rng = np.random.default_rng(1)
dets, berezin = [], []
for n in (1, 2, 3):
    for _ in range(6):
        M = rng.normal(size=(n, n)) + 1.5 * np.eye(n)
        berezin.append(qfd.grassmann_gaussian(M))
        dets.append(np.linalg.det(M))
B = np.array([[2.0, 1.0], [0.5, 3.0]])
prop = qfd.grassmann_gaussian(B, insert=(0, 1)) / qfd.grassmann_gaussian(B)
print(f"<theta_1 theta-bar_2> = {prop:.8f}, (A^-1)_12 = {np.linalg.inv(B)[0, 1]:.8f}")
X = rng.normal(size=(4, 4))
X = X - X.T
print(f"4 real generators: Pf(A)^2 = {qfd.grassmann_pfaffian(X)**2:.6f}, det A = {np.linalg.det(X):.6f}")

fig, ax = plt.subplots(1, 3, figsize=(14, 3.8))
ax[0].semilogy(points, np.maximum(rel_err, 1e-17), "o-")
ax[0].set(xlabel="grid points per axis", ylabel="relative error of Z",
          title="equal-weight sum on [-10, 10]^3")
ax[1].semilogy(ns, double_factorial, "-", color="0.6", label="(n - 1)!!")
ax[1].semilogy(ns, pairings, "o", label="len(wick_pairings(n))")
ax[1].set(xlabel="number of fields n", ylabel="pairings", title="Wick's theorem")
ax[1].legend()
lim = 1.1 * max(np.abs(dets))
ax[2].plot([-lim, lim], [-lim, lim], color="0.8")
ax[2].plot(dets, berezin, "o")
ax[2].set(xlabel="numpy det A", ylabel="Berezin integral", title="Grassmann Gaussian = det A")
plt.tight_layout()
plt.show()
"""),
        ("""
## The free field on a lattice: the propagator is A⁻¹

On an 8×8 periodic Euclidean lattice the free action is ½φᵀAφ with
A = −Δ_lat + m², a 64×64 matrix. A row of A⁻¹ is the propagator
G(x) = ⟨φ_x φ_0⟩, and it equals the momentum sum
(1/V)Σ_p e^{ip·x}/(m² + p̂²) to rounding. Two unit sources give
W = ½JᵀA⁻¹J = G(0) + G(3, 0): the cross term is one quantum exchanged
between them. The right panel uses the momentum sum on a 64×64 lattice to
show what the mass does: lighter fields correlate farther.
""", r"""
L, m = 8, 0.5
K = qfd.free_field_kernel((L, L), m)          # A = -Δ_lat + m², 64 x 64
G_matrix = np.linalg.inv(K)[0].reshape(L, L)  # G(x) = <φ_x φ_0>
G_momentum = qfd.lattice_propagator_fourier((L, L), m)
print(f"max |A^-1 - momentum sum| = {np.abs(G_matrix - G_momentum).max():.1e}")
print(f"G(0,0) = {G_matrix[0, 0]:.8f}, G(1,0) = {G_matrix[1, 0]:.8f}, G(4,4) = {G_matrix[4, 4]:.8f}")

source = np.zeros((L, L))
source[0, 0] = source[3, 0] = 1.0
W = 0.5 * source.ravel() @ np.linalg.solve(K, source.ravel())
print(f"W = ln Z[J]/Z[0] = {W:.8f};  G(0) + G(3,0) = {G_matrix[0, 0] + G_matrix[3, 0]:.8f}")

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
im = ax[0].imshow(np.fft.fftshift(G_matrix).T, origin="lower", extent=(-4.5, 3.5, -4.5, 3.5))
fig.colorbar(im, ax=ax[0])
ax[0].set(xlabel="x", ylabel="y", title=f"G(x, y) on the {L}x{L} torus, m = {m}")
big = 64
x = np.arange(big // 2)
for mass in (0.1, 0.25, 0.5, 1.0):
    ax[1].semilogy(x, qfd.lattice_propagator_fourier((big, big), mass)[: big // 2, 0], label=f"m = {mass}")
ax[1].set(xlabel="separation x (lattice units)", ylabel="G(x, 0)", title="64x64 lattice")
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## Where it fails: one oscillating mode

Each mode of the free Minkowski path integral contributes
I(L) = ∫_{−L}^{L} e^{ix²/2} dx, whose integrand has modulus 1. On the left,
I(L) spirals in towards √(2π) e^{iπ/4} as L grows, but the spiral closes
only as 2/L (right panel), while ∫|integrand| = 2L grows without bound.
A damping ε, the Feynman iε, makes the integral absolutely convergent: the
damped spiral settles quickly, on √(2π/(ε − i)), a value that depends on ε
until ε → 0 is taken at the end.
""", r"""
I_inf = np.sqrt(2 * np.pi) * np.exp(1j * np.pi / 4)
eps = 0.05
L = np.linspace(0.2, 30, 1500)
undamped = np.array([qfd.fresnel_truncated(l) for l in L])
damped = np.array([qfd.fresnel_truncated(l, eps) for l in L])
I_eps = np.sqrt(2 * np.pi / (eps - 1j))
for l in (5, 10, 20):
    print(f"L = {l:2d}: |I(L) - I(inf)| = {abs(qfd.fresnel_truncated(l) - I_inf):.5f}   2/L = {2 / l:.5f}")

L_log = np.geomspace(1, 1000, 200)
err = np.abs([qfd.fresnel_truncated(l) - I_inf for l in L_log])

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
ax[0].plot(undamped.real, undamped.imag, lw=0.8, label="ε = 0")
ax[0].plot(damped.real, damped.imag, lw=0.8, label=f"ε = {eps}")
ax[0].plot(I_inf.real, I_inf.imag, "k*", ms=12, label="√(2π) e^(iπ/4)")
ax[0].plot(I_eps.real, I_eps.imag, "rx", ms=10, label="√(2π/(ε − i))")
ax[0].set(xlabel="Re I(L)", ylabel="Im I(L)", title="I(L) for L up to 30")
ax[0].set_aspect("equal")
ax[0].legend(fontsize=8)
ax[1].loglog(L_log, err, label="|I(L) − I(∞)|")
ax[1].loglog(L_log, 2 / L_log, "--", label="2/L")
ax[1].loglog(L_log, 2 * L_log, ":", label="∫|integrand| = 2L")
ax[1].set(xlabel="L", title="truncation error against the size of the integrand")
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## Try this

- Exercise 1: the cell below evaluates Z for A = [[2, 1], [1, 2]] and
  J = (1, 0) in closed form and on the grid. Change `A2` and `J2`: the two
  must agree as long as A stays symmetric positive definite. What happens
  if it is not? (The closed form refuses with a `ValueError`; look at the
  grid sum.)
- Exercise 3: one complex boson times one complex fermion pair gives
  Z = 1 for any `a`. Try several values.
- Set `eps` in the previous cell to 0.5 and to 0.005. How far out in L must
  you go before the damped spiral has settled?
- In the lattice cell, set `L = 16` and `m = 0.1`: the correlations wrap
  around the torus.
""", r"""
A2 = np.array([[2.0, 1.0], [1.0, 2.0]])
J2 = np.array([1.0, 0.0])
print(f"closed form {qfd.gaussian_integral_closed(A2, J2):.6f}, grid {qfd.gaussian_integral_grid(A2, J2)[0]:.6f}")

a = 1.7
boson = qfd.gaussian_integral_closed(2 * a * np.eye(2)) / np.pi   # ∫ d²z/π exp(-a z̄z) with z = x + iy: 1/a
fermion = qfd.grassmann_gaussian(np.array([[a]]))                 # ∫ dθ̄ dθ exp(-θ̄ a θ) = a
print(f"boson {boson:.6f} x fermion {fermion:.6f} = {boson * fermion:.6f}")
print("pairings of 8 fields:", len(qfd.wick_pairings(8)))
"""),
    ],
}

CH2 = {
    "num": 2, "slug": "euclidean-lattice", "title": "Euclidean Field Theory and Statistical Mechanics",
    "anchor": "chapter-2--euclidean-field-theory-and-statistical-mechanics",
    "intro": """
After the Wick rotation a field theory is statistical mechanics. This
notebook works with the simplest case, the free field on a 1D Euclidean
lattice (an oscillator in imaginary time): you compare the inverted kernel
with the closed form and the continuum, read the mass off the correlator
as lattice practitioners do, watch the measured mass m̂/a differ from the
bare m at finite spacing, and diagonalize the transfer matrix to find the
oscillator Hamiltonian and its thermal partition function.
""",
    "pairs": [
        ("""
## The two-point function and the effective mass

With m = 1, a = 0.5 and 64 periodic sites, the inverse of the kernel
A = (1/a)(−Δ_lat + m²a²) and the closed form
a cosh(m̂(N/2 − n))/(2 sinh m̂ sinh(Nm̂/2)) agree to rounding. The continuum
correlator e^{−m|x|}/(2m) lies above the lattice one at short distance and
below it farther out, because the lattice decays with the smaller mass
m̂/a: the middle panel shows the ratio. The effective mass ln(G(n)/G(n+1))/a is flat: a free field has one
state in the φ channel. Away from the middle of the torus it equals m̂/a
exactly. Near n = N/2 the wrap-around shows.
""", r"""
m, a, N = 1.0, 0.5, 64
G = np.linalg.inv(qfd.free_field_kernel((N,), m, a))[0]
n = np.arange(N)
G_closed = qfd.lattice_propagator_1d(n, m, a, sites=N)
mhat = qfd.lattice_mass(m, a)
print(f"max |A^-1 - closed form| = {np.abs(G - G_closed).max():.1e}")
print(f"mhat = {mhat:.8f}, mhat/a = {mhat / a:.8f}, xi = a/mhat = {a / mhat:.6f} (continuum 1/m = 1)")

x = n * a
near = x <= 8
continuum = np.exp(-m * x) / (2 * m)
fig, ax = plt.subplots(1, 3, figsize=(15, 4))
ax[0].semilogy(x[near], G[near], "o", ms=4, label="A⁻¹ (64 x 64 inverse)")
ax[0].semilogy(x[near], G_closed[near], "-", label="closed form, periodic")
ax[0].semilogy(x[near], continuum[near], "--", label="continuum e^(−mx)/(2m)")
ax[0].set(xlabel="x = n a", ylabel="G(x)", title=f"m = {m}, a = {a}, N = {N}")
ax[0].legend()
ax[1].plot(x[near], G[near] / continuum[near], "o-", ms=4)
ax[1].axhline(1, color="k", lw=0.6)
ax[1].set(xlabel="x = n a", ylabel="G_lattice / G_continuum", title="lattice against continuum")
for spacing in (1.0, 0.5, 0.25):
    Gs = np.linalg.inv(qfd.free_field_kernel((N,), m, spacing))[0]
    ax[2].plot(np.arange(N // 2) * spacing, qfd.effective_mass(Gs, spacing)[: N // 2], ".",
               label=f"a = {spacing}")
ax[2].axhline(m, color="k", lw=0.8, label="bare m")
ax[2].set(xlabel="n a", ylabel="ln(G(n)/G(n+1))/a", title="effective mass, n < N/2", ylim=(0, 1.2))
ax[2].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## The lattice mass is not the bare mass

The decay rate is m̂/a = (2/a) arcsinh(ma/2) = m − m³a²/24 + 3m⁵a⁴/640 − …
The log-log plot shows the shift m̂/a − m against a, with slope 2 and the
two-term series on top of it. The dots read the same shift off the
effective mass of inverted kernels, the way a simulation would. To keep the
measured mass fixed as a → 0, the bare mass must be tuned,
m(a) = (2/a) sinh(m_phys a/2). For a free field this is a finite O(a²)
correction. In an interacting theory the tuning diverges, and that is
renormalization.
""", r"""
m = 1.0
a_vals = np.geomspace(0.02, 2.0, 60)
shift = qfd.lattice_mass(m, a_vals) / a_vals - m
series = -m**3 * a_vals**2 / 24 + 3 * m**5 * a_vals**4 / 640
a_dots = np.array([1.0, 0.5, 0.25, 0.125])
# enough sites that the wrap-around e^(-N mhat) is negligible: N a = 64
measured = [qfd.effective_mass(np.linalg.inv(qfd.free_field_kernel((int(64 / s),), m, s))[0][:3], s)[0] - m
            for s in a_dots]
for s, d in zip(a_dots, measured):
    print(f"a = {s:5.3f}: mhat/a - m = {d:.8f}")

m_phys = 1.0
bare = 2 / a_vals * np.sinh(m_phys * a_vals / 2)
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].loglog(a_vals, -shift, label="−(m̂/a − m)")
ax[0].loglog(a_vals, -series, "--", label="m³a²/24 − 3m⁵a⁴/640")
ax[0].loglog(a_dots, -np.array(measured), "o", label="from the effective mass")
ax[0].set(xlabel="lattice spacing a", title="lattice-mass shift (m = 1)")
ax[0].legend()
ax[1].plot(a_vals, bare, label="bare m(a) for m̂/a = 1")
ax[1].plot(a_vals, qfd.lattice_mass(bare, a_vals) / a_vals, "--", label="measured m̂/a with that m(a)")
ax[1].set(xlabel="lattice spacing a", title="tuning the bare mass")
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## The transfer matrix: imaginary time has a Hamiltonian

e^{−S} factorizes into T(φ, φ') = exp(−¼M²φ² − ½(φ − φ')² − ¼M²φ'²) per
step. Discretized on 201 field values and diagonalized, its eigenvalues
are √(2π) e^{−m̂(k+½)}: T/√(2π) = e^{−aH} with H an oscillator of frequency
ω = m̂/a, and its eigenvectors (left) are the oscillator's eigenfunctions in
lattice-field units. On the right, the free energy −ln Z/β of N periodic
sites, from the determinant of the N×N kernel, follows the thermal
oscillator exactly and approaches the zero-point energy ω/2 as β = Na
grows: a long imaginary time projects onto the ground state.
""", r"""
m, a = 1.0, 0.5
T, phi = qfd.gaussian_transfer_matrix(m, a)
lam, vec = np.linalg.eigh(T)
lam, vec = lam[::-1], vec[:, ::-1]
mhat = qfd.lattice_mass(m, a)
k = np.arange(4)
print("lambda_k/sqrt(2 pi):   ", np.round(lam[:4] / np.sqrt(2 * np.pi), 8))
print("e^(-mhat (k + 1/2)):   ", np.round(np.exp(-mhat * (k + 0.5)), 8))

omega = mhat / a
sites = np.arange(2, 61, 2)
beta = sites * a
F = -np.array([qfd.lattice_log_partition_1d(s, m, a) for s in sites]) / beta
F_osc = omega / 2 + np.log(1 - np.exp(-beta * omega)) / beta
lnZ_trace = np.log(np.sum((lam / np.sqrt(2 * np.pi)) ** 16))
print(f"N = 16: ln Z from the determinant {qfd.lattice_log_partition_1d(16, m, a):.8f}, "
      f"from Tr T^N {lnZ_trace:.8f}")

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for j in range(4):
    v = vec[:, j] * np.sign(vec[np.argmax(np.abs(vec[:, j])), j])
    ax[0].plot(phi, v / np.sqrt(phi[1] - phi[0]), label=f"k = {j}")
ax[0].set(xlim=(-5, 5), xlabel="φ (lattice-field units)", title="eigenvectors of T")
ax[0].legend()
ax[1].plot(beta, F, "o", ms=4, label="−ln Z/β, determinant")
ax[1].plot(beta, F_osc, "-", label="ω/2 + ln(1 − e^(−βω))/β")
ax[1].axhline(omega / 2, color="k", lw=0.8, ls="--", label="ω/2")
ax[1].set(xlabel="β = N a", title="free energy of the lattice path integral")
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## Try this

- Rerun the notebook with `a = 0.1` and `a = 1.0`. Which curves change, and
  which identities stay exact?
- Exercise 2: what bare mass makes the measured mass m̂/a equal to 1 at
  a = 1? Check your answer with `qfd.lattice_mass`.
- Exercise 1: the cell below computes the correlation length of the 1D
  Ising chain from its 2×2 transfer matrix and compares it with
  1/ln coth K. It is finite at every K, so there is no phase transition in
  one dimension. Evaluate it at K = 0.5.
""", r"""
K = np.linspace(0.05, 2.5, 60)
xi_transfer = [qfd.ising_chain_correlation_length(k) for k in K]
print(f"K = 0.5: xi = {qfd.ising_chain_correlation_length(0.5):.7f} sites")
print(f"bare mass for mhat/a = 1 at a = 1: {2 * np.sinh(0.5):.7f}, check: {qfd.lattice_mass(2 * np.sinh(0.5), 1.0):.7f}")

plt.semilogy(K, xi_transfer, "o", ms=4, label="transfer matrix")
plt.semilogy(K, 1 / np.log(1 / np.tanh(K)), "-", label="1/ln coth K")
plt.xlabel("K = J/(k_B T)")
plt.ylabel("ξ (sites)")
plt.title("1D Ising chain")
plt.legend()
plt.show()
"""),
    ],
}

CH3 = {
    "num": 3, "slug": "generating-functional", "title": "Perturbation Theory from the Generating Functional",
    "anchor": "chapter-3--perturbation-theory-from-the-generating-functional",
    "intro": """
On a single point, φ⁴ theory is the ordinary integral
Z(λ, J) = ∫dx/√(2π) exp(−x²/2 − λx⁴/4! + Jx), and all of the combinatorics
of Feynman diagrams survives without the momentum integrals. Here you
compare the exact coefficients of W = ln Z with the numerical integral,
perform the Legendre transform to the effective action Γ and watch it
approach S + (ħ/2) ln S'' as ħ shrinks, and see the perturbation series
diverge: the best one can do is stop at the smallest term.
""",
    "pairs": [
        ("""
## The exact series against the integral

`zero_dim_series` expands e^{−λx⁴/24} under the Gaussian with
⟨x^{2k}⟩₀ = (2k − 1)!! in exact rational arithmetic, then takes the
logarithm and the Legendre transform. The printed coefficients are the
table of THEORY.md: W = −λ/8 + λ²/12 − …, G₂ = 1 − λ/2 + 2λ²/3, and so on.
The left panel shows the integrand at a few couplings. The right panel
compares W(λ) from quadrature (`zero_dim_w`) with the series truncated at
orders 1, 2 and 3: each order helps at small λ and is overtaken at larger λ.
""", r"""
table = qfd.zero_dim_series(2)
for key in ("W", "G2", "G4", "Gamma2", "Gamma4"):
    print(f"{key:7s}", ", ".join(str(c) for c in table[key]))
s = qfd.zero_dim_series(3)

x = np.linspace(-5, 5, 801)
lams = np.linspace(0.002, 1.5, 80)
W = np.array([qfd.zero_dim_w(l) for l in lams])

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for lam in (0.0, 1.0, 10.0):
    ax[0].plot(x, np.exp(-qfd.zero_dim_action(x, lam)) / np.sqrt(2 * np.pi), label=f"λ = {lam:g}")
ax[0].plot(x, np.exp(-qfd.zero_dim_action(x, 1.0) + 1.0 * x) / np.sqrt(2 * np.pi), "--", label="λ = 1, J = 1")
ax[0].set(xlabel="x", title="integrand of Z(λ, J)")
ax[0].legend()
ax[1].plot(lams, W, "k", lw=2, label="W(λ), quadrature")
for order in (1, 2, 3):
    series = sum(float(s["W"][k]) * lams**k for k in range(order + 1))
    ax[1].plot(lams, series, "--", label=f"series to λ^{order}")
ax[1].set(xlabel="λ", ylabel="W = ln Z", title="connected vacuum diagrams", ylim=(-0.2, 0.02))
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## The effective action and the loop expansion

`zero_dim_effective_action` performs the Legendre transform numerically:
it solves ⟨x⟩_J = φ for J and returns Γ(φ) = Jφ − W(J). Restoring ħ, a
diagram with L loops carries ħ^{L−1}, so (Γ − S)/ħ should approach the
one-loop term ½ ln S''(φ) as ħ → 0. The left panel shows exactly that for
λ = 1. The right panel checks Γ'' = 1/W'': the curvature of Γ is the full
inverse propagator, which is positive everywhere.
""", r"""
lam = 1.0
phis = np.linspace(-2, 2, 41)
S = qfd.zero_dim_action(phis, lam)
S2 = 1 + lam * phis**2 / 2

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for hbar in (1.0, 0.3, 0.1, 0.03):
    gamma = np.array([qfd.zero_dim_effective_action(p, lam, hbar)[0] for p in phis])
    ax[0].plot(phis, (gamma - S) / hbar, label=f"(Γ − S)/ħ, ħ = {hbar}")
ax[0].plot(phis, 0.5 * np.log(S2), "k--", label="½ ln S″(φ)")
ax[0].set(xlabel="φ", title="loop expansion, λ = 1")
ax[0].legend(fontsize=8)

J = np.linspace(-3, 3, 31)
h = 1e-3
phi_of_J = np.array([qfd.zero_dim_w(lam, j, moment=1) for j in J])
W2 = np.array([(qfd.zero_dim_w(lam, j + h) - 2 * qfd.zero_dim_w(lam, j) + qfd.zero_dim_w(lam, j - h)) / h**2
               for j in J])
gamma = np.array([qfd.zero_dim_effective_action(p, lam)[0] for p in phi_of_J])
gamma2 = np.gradient(np.gradient(gamma, phi_of_J), phi_of_J)
ax[1].plot(phi_of_J, 1 / W2, "o", ms=4, label="1/W″(J)")
ax[1].plot(phi_of_J[2:-2], gamma2[2:-2], "-", label="Γ″(φ), finite differences")
ax[1].plot(phis, S2, "--", label="S″(φ) (tree level)")
ax[1].set(xlabel="φ = ⟨x⟩_J", title="Γ″ = 1/W″, ħ = 1")
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## Where it fails: the series is asymptotic

The coefficients of Z(λ) grow like n!(2/3)ⁿ, and the radius of
convergence is zero. The plot shows the relative error of the partial
sums Z_N(λ) against N. For each λ the error first falls, reaches a minimum
near N* ≈ 3/(2λ) (dotted lines), and then grows without bound. At λ = 1 no
partial sum is better than a few per cent. At λ = 0.1 optimal truncation
is excellent, and beyond it the error grows again, without bound.
""", r"""
fig, ax = plt.subplots(figsize=(7, 4.5))
nmax = 40
for lam, c in ((1.0, "C0"), (0.5, "C1"), (0.2, "C2"), (0.1, "C3")):
    exact = np.exp(qfd.zero_dim_w(lam))
    partial = qfd.zero_dim_partial_sums(lam, nmax)
    rel = np.abs(partial / exact - 1)
    best = int(np.argmin(rel))
    print(f"lambda = {lam}: best N = {best} (3/(2 lambda) = {1.5 / lam:.1f}), relative error {rel[best]:.2e}")
    ax.semilogy(np.arange(nmax + 1), rel, "o-", ms=3, color=c, label=f"λ = {lam}")
    ax.axvline(1.5 / lam, color=c, ls=":")
ax.set(xlabel="order N of the partial sum", ylabel="|Z_N/Z − 1|", ylim=(1e-12, 1e6),
       title="zero-dimensional φ⁴: an asymptotic series")
ax.legend()
plt.show()
"""),
        ("""
## Try this

- Exercise 1: `qfd.zero_dim_series(3)["W"][3]` is the λ³ coefficient of W.
  Fit a cubic to W(λ) at small λ and compare.
- Exercise 2: which partial sum is closest to Z(0.2)? Change `lam` below.
- Run the Legendre transform at φ = λ = 1 for shrinking ħ, as below, and
  watch (Γ − S − ħ½ln S'')/ħ² approach the two-loop coefficient 5/162.
""", r"""
lam = 0.2
exact = np.exp(qfd.zero_dim_w(lam))
partial = qfd.zero_dim_partial_sums(lam, 20)
best = int(np.argmin(np.abs(partial - exact)))
print(f"Z({lam}) = {exact:.8f}; best partial sum N = {best}: {partial[best]:.8f}")

phi, lam = 1.0, 1.0
S = float(qfd.zero_dim_action(phi, lam))
one_loop = 0.5 * np.log(1 + lam * phi**2 / 2)
for hbar in (0.1, 0.05, 0.025, 0.0125):
    g = qfd.zero_dim_effective_action(phi, lam, hbar)[0]
    print(f"hbar = {hbar:6.4f}: (Gamma - S - hbar/2 ln S'')/hbar^2 = {(g - S - hbar * one_loop) / hbar**2:.5f}")
print(f"5/162 = {5 / 162:.5f};  exact lambda^3 coefficient of W: {qfd.zero_dim_series(3)['W'][3]}")
"""),
    ],
}

CH4 = {
    "num": 4, "slug": "loops-regularization", "title": "Loops, Divergences and Regularization",
    "anchor": "chapter-4--loops-divergences-and-regularization",
    "intro": """
Loop integrals diverge, and power counting says which ones. This notebook
tabulates the superficial degree of divergence and the mass dimension of
couplings, plots the dimensionally regularized master integral as a
smooth function of d with its poles, compares a hard cutoff with MS-bar
for the one-loop bubble, and shows the failure that makes dimensional
regularization the default for gauge theories: a cutoff gives the photon
a mass.
""",
    "pairs": [
        ("""
## Power counting

For φⁿ theory in d dimensions, D = d − (d − 2)E/2 − [g]V with
[g] = d − n(d − 2)/2. In d = 4, φ⁴ has [g] = 0 and D = 4 − E at every
order: only the two- and four-point functions diverge. In d = 3 the
coupling has positive dimension and D falls with V (super-renormalizable);
in d = 6 it has negative dimension and D grows (non-renormalizable). The
right panel shows [g] for φⁿ against d: each line crosses zero at the
critical dimension d_c = 2n/(n − 2).
""", r"""
V = np.arange(1, 7)
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for d, style in ((3, ":"), (4, "-"), (6, "--")):
    for E, c in ((2, "C0"), (4, "C1")):
        ax[0].plot(V, qfd.superficial_degree(d, E, V), style, color=c, marker="o",
                   label=f"d = {d}, E = {E}")
ax[0].axhline(0, color="k", lw=0.6)
ax[0].set(xlabel="number of vertices V", ylabel="D", title="φ⁴: superficial degree of divergence")
ax[0].legend(fontsize=8, ncol=2)

d = np.linspace(2, 7, 200)
for n in (3, 4, 6, 8):
    ax[1].plot(d, qfd.coupling_mass_dimension(d, n), label=f"φ^{n}: d_c = {2 * n / (n - 2):.3g}")
ax[1].axhline(0, color="k", lw=0.6)
ax[1].set(xlabel="dimension d", ylabel="[g]", title="mass dimension of the coupling", ylim=(-6, 3))
ax[1].legend()
plt.tight_layout()
plt.show()

print("Fermi coupling G_F =", qfd.G_FERMI_GEV2, "GeV^-2: v = (sqrt(2) G_F)^(-1/2) =",
      f"{(np.sqrt(2) * qfd.G_FERMI_GEV2) ** -0.5:.2f} GeV")
"""),
        ("""
## Dimensional regularization: the master integral as a function of d

∫d^dk/(2π)^d (k² + Δ)^{−n} = Γ(n − d/2)Δ^{d/2−n}/((4π)^{d/2}Γ(n)) is a
smooth function of d, with poles where n − d/2 = 0, −1, … The lines show
it for n = 1, 2, 3 and Δ = 1.3. The dots are direct radial quadrature,
possible only where the integral converges (d < 2n), and they sit on the
lines. On the right, (4 − d)·I(d, 2) approaches the residue 1/(8π²) as
d → 4: the logarithmic divergence of the bubble is the pole of Γ(2 − d/2).
""", r"""
delta = 1.3
d = np.linspace(0.05, 7.95, 1600)
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
with np.errstate(all="ignore"):
    for n, c in ((1, "C0"), (2, "C1"), (3, "C2")):
        I = qfd.loop_integral_dimreg(d, n, delta)
        ax[0].plot(d, np.where(np.abs(I) < 0.4, I, np.nan), color=c, label=f"n = {n}")
        dq = np.arange(0.5, 2 * n, 0.5)
        ax[0].plot(dq, [qfd.loop_integral_radial(x, n, delta) for x in dq], "o", color=c)
for pole in (2, 4, 6):
    ax[0].axvline(pole, color="0.8", lw=0.8)
ax[0].set(xlabel="d", ylabel="I(d, n)", title="master integral: formula (lines), radial quadrature (dots)",
          ylim=(-0.4, 0.4))
ax[0].legend()

gap = np.geomspace(1e-4, 1, 40)
residue = gap * qfd.loop_integral_dimreg(4 - gap, 2, 1.0)
ax[1].semilogx(gap, residue, "o-", ms=3, label="(4 − d) I(d, 2), Δ = 1")
ax[1].axhline(1 / (8 * np.pi**2), color="k", ls="--", label="1/(8π²)")
ax[1].set(xlabel="4 − d", title="the pole at d = 4")
ax[1].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## Cutoff against MS-bar, and where a cutoff fails

Left: the bubble at p = 0 with a hard cutoff Λ grows like ln Λ²; MS-bar
at μ = Λ grows the same way, and their difference settles to the constant
−1/(16π²), which a counterterm absorbs. Middle: the MS-bar bubble at
Euclidean momentum p², by Feynman-parameter quadrature, against the
closed form 2 − β ln((β + 1)/(β − 1)) with β = √(1 + 4m²/p²). Right: the
combination P that the Ward identity forces to vanish. For d < 2 it is
zero with no regulator at all. With a 4D cutoff it is −Λ⁴/(32π²(Λ² + m²)),
a photon mass² of order e²Λ².
""", r"""
m = 1.0
Lam = np.geomspace(2, 1e4, 50)
cutoff = qfd.bubble_cutoff(Lam, m)
msbar = np.array([qfd.bubble_msbar(0.0, m**2, l**2) for l in Lam])

p2 = np.geomspace(1e-2, 1e4, 50)
B = np.array([qfd.bubble_msbar(p, m**2, m**2) for p in p2])
b = np.sqrt(1 + 4 * m**2 / p2)
closed = (2 - b * np.log((b + 1) / (b - 1))) / (16 * np.pi**2)

dims = np.array([0.6, 0.9, 1.2, 1.5, 1.8])
P_low = [qfd.vacuum_polarization_zero(x, m) for x in dims]
print("P for d < 2 (no regulator):", np.array2string(np.array(P_low), precision=1))
Lam_P = np.geomspace(1, 300, 30)
P_cut = [qfd.vacuum_polarization_zero(4, m, cutoff=l) for l in Lam_P]

fig, ax = plt.subplots(1, 3, figsize=(15, 4))
ax[0].semilogx(Lam, 16 * np.pi**2 * cutoff, label="cutoff")
ax[0].semilogx(Lam, 16 * np.pi**2 * msbar, label="MS-bar, μ = Λ")
ax[0].semilogx(Lam, 16 * np.pi**2 * (cutoff - msbar), label="difference")
ax[0].axhline(-1, color="k", ls=":", lw=0.8)
ax[0].set(xlabel="Λ/m", ylabel="16π² × bubble at p = 0", title="two regulators, one constant apart")
ax[0].legend()
ax[1].semilogx(p2, 16 * np.pi**2 * B, "o", ms=4, label="Feynman-parameter quadrature")
ax[1].semilogx(p2, 16 * np.pi**2 * closed, "-", label="closed form")
ax[1].set(xlabel="p²/m²", ylabel="16π² B(p²), μ = m", title="MS-bar bubble")
ax[1].legend()
ax[2].loglog(Lam_P, -np.array(P_cut), "o", ms=4, label="−P, 4D cutoff (quadrature)")
ax[2].loglog(Lam_P, Lam_P**4 / (32 * np.pi**2 * (Lam_P**2 + m**2)), "-", label="Λ⁴/(32π²(Λ² + m²))")
ax[2].set(xlabel="Λ/m", title="the photon-mass integral with a cutoff")
ax[2].legend()
plt.tight_layout()
plt.show()
"""),
        ("""
## Try this

- Exercise 1: φ³ in d = 6. Use `field_power=3` and list which n-point
  functions have D ≥ 0.
- Exercise 3: evaluate 16π² B(p²) at p² = 4m², μ = m.
- Exercise 4: at Λ = 100m, compare P + Λ²/(32π²) with m²/(32π²).
- Change the arguments of `feynman_parameter_integral(a, b)`: it should
  always return 1/(ab).
""", r"""
for E, V in ((2, 2), (2, 4), (3, 3), (4, 2)):
    print(f"phi^3, d = 6, E = {E}, V = {V}: D = {qfd.superficial_degree(6, E, V, field_power=3):g}")
print(f"16 pi^2 B(p^2 = 4 m^2) = {16 * np.pi**2 * qfd.bubble_msbar(4.0, 1.0, 1.0):.8f}")
L = 100.0
print(f"P + L^2/(32 pi^2) = {qfd.vacuum_polarization_zero(4, 1.0, cutoff=L) + L**2 / (32 * np.pi**2):.8f}, "
      f"m^2/(32 pi^2) = {1 / (32 * np.pi**2):.8f}")
a, b = 2.0, 5.0
print(f"Feynman parameters: {qfd.feynman_parameter_integral(a, b):.12f} vs 1/(ab) = {1 / (a * b):.12f}")
"""),
    ],
}

NOTEBOOKS = [CH1, CH2, CH3, CH4]
