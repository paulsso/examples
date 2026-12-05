SLUG = "propagators"
TITLE = "Causality, Propagators and the Feynman iε"
ANCHOR = "chapter-4--causality-propagators-and-the-feynman-iε"
INTRO = """
The vacuum correlator `D(x − y) = ⟨0|φ(x)φ(y)|0⟩` is not zero outside the light
cone, but the commutator `[φ(x), φ(y)]` is. This notebook computes the
equal-time correlator by momentum integration, maps the correlator and the
commutator over the `(r, t)` plane, watches the regulated commutator at a
spacelike point go to zero with `ε`, and plots the Feynman, retarded and
advanced Green's functions of a single mode. The units are `m = 1`.
"""

# sections merged into notebook cells (body cells stay within 4-8)
GROUPS = [[0, 1], [2], [3, 4]]

CELLS = [
("md", """
## The equal-time correlator

`qft.wightman_equal_time_numeric(r, m)` integrates `(1/(4π²r))∫(p/E) sin(pr) dp`
numerically; `qft.wightman_function(0, r, m)` is the closed form
`m K₁(mr)/(4π²r)`. At short distance it is the massless `1/(4π²r²)`; beyond one
Compton wavelength it falls like `e^{−mr}`. It never vanishes: the vacuum is
correlated across any spacelike distance.
"""),
("code", """
m = 1.0
r = np.logspace(-1.5, 1.1, 200)
d_closed = qft.wightman_function(0.0, r, m).real
r_pts = np.array([0.1, 0.3, 0.5, 1.0, 2.0, 4.0, 8.0])
d_num = np.array([qft.wightman_equal_time_numeric(x, m) for x in r_pts])
fig, ax = plt.subplots(figsize=(6.5, 4.2))
ax.loglog(r, d_closed, label="m K₁(mr)/(4π²r)")
ax.loglog(r_pts, d_num, "o", label="numerical k-integral")
ax.loglog(r, 1 / (4 * np.pi**2 * r**2), "k--", lw=0.8, label="massless 1/(4π²r²)")
ax.set(xlabel="r (units 1/m)", ylabel="D(r)", ylim=(1e-8, 1e2), title="equal-time correlator")
ax.legend()
plt.show()
for x, num in zip(r_pts, d_num):
    print(f"r = {x:4.1f}: numeric {num:.6e}   closed form {qft.wightman_function(0.0, x, m).real:.6e}")
"""),
("md", """
## Correlator and commutator over space–time

Left: `|D(t − iε, r)|` with a small `ε = 0.05`, which is analytic and smooth
across the light cone. Right: the commutator `⟨0|[φ(t, x), φ(0)]|0⟩`
(`qft.pauli_jordan`), which is `i sgn(t) m J₁(mσ)/(4πσ)` inside the cone and
exactly zero outside. The dashed lines are the light cone `r = |t|`.
"""),
("code", """
t = np.linspace(-4, 4, 321)
rr = np.linspace(0.0, 4, 161)
T, R = np.meshgrid(t, rr, indexing="ij")
dabs = np.abs(qft.wightman_function(T - 0.05j, R, m))
comm = qft.pauli_jordan(T, R, m).imag
fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
im = axes[0].imshow(np.log10(dabs), origin="lower", aspect="auto", extent=[rr[0], rr[-1], t[0], t[-1]],
                    cmap="viridis", vmin=-5, vmax=0)
fig.colorbar(im, ax=axes[0], label="log10 |D(t − iε, r)|")
axes[0].set_title("correlator: nonzero everywhere")
from matplotlib.colors import SymLogNorm
lim = np.max(np.abs(comm))
im = axes[1].imshow(comm, origin="lower", aspect="auto", extent=[rr[0], rr[-1], t[0], t[-1]],
                    cmap="RdBu_r", norm=SymLogNorm(linthresh=1e-3, vmin=-lim, vmax=lim))
fig.colorbar(im, ax=axes[1], label="Im ⟨0|[φ(t, x), φ(0)]|0⟩")
axes[1].set_title("commutator: zero outside the cone")
for ax in axes:
    ax.plot(rr, rr, "k--", lw=0.8)
    ax.plot(rr, -rr, "k--", lw=0.8)
    ax.set(xlabel="r", ylabel="t")
plt.tight_layout()
plt.show()
print("largest |commutator| at spacelike points:", np.max(np.abs(comm[T**2 < R**2])))
"""),
("md", """
## The regulated commutator as ε → 0

`qft.pauli_jordan_numeric(t, r, m, ε)` integrates the commutator over momenta
with a factor `e^{−εE}`. It equals `D(t − iε, r) − D(−t − iε, r)` at every `ε`.
At the spacelike point `(t, r) = (1, 2)` it shrinks linearly with `ε` to zero,
while `D` itself is 2.93 × 10⁻³ there; at the timelike point `(2, 1)` it
converges to `0.02662 i = i J₁(√3)/(4π√3)`.
"""),
("code", """
eps_list = np.array([0.3, 0.2, 0.1, 0.05, 0.03])
space = np.array([qft.pauli_jordan_numeric(1.0, 2.0, m, e) for e in eps_list])
time_ = np.array([qft.pauli_jordan_numeric(2.0, 1.0, m, e) for e in eps_list])
for e, cs, ct in zip(eps_list, space, time_):
    k1 = qft.wightman_function(1 - 1j * e, 2.0, m) - qft.wightman_function(-1 - 1j * e, 2.0, m)
    print(f"eps = {e:4.2f}: C(1, 2) = {cs.imag:+.5e} i (K1 form {complex(k1).imag:+.5e} i)   C(2, 1) = {ct.imag:+.5e} i")
print(f"eps -> 0: C(2, 1) = {complex(qft.pauli_jordan(2.0, 1.0, m)).imag:.5e} i;  D(1, 2) = {qft.wightman_function(1.0, 2.0, m).real:.6e}")

fig, axes = plt.subplots(1, 2, figsize=(11, 4))
axes[0].loglog(eps_list, np.abs(space.imag), "o-")
axes[0].set(xlabel="ε", ylabel="|C(1, 2)|", title="spacelike: → 0 linearly in ε")
axes[1].plot(eps_list, time_.imag, "o-", label="k-integral")
axes[1].axhline(complex(qft.pauli_jordan(2.0, 1.0, m)).imag, color="k", ls="--", label="m J₁(mσ)/(4πσ)")
axes[1].set(xlabel="ε", ylabel="Im C(2, 1)", title="timelike: → the J₁ formula")
axes[1].legend()
plt.tight_layout()
plt.show()
"""),
("md", """
## One mode, three prescriptions

Each spatial mode is an oscillator, and its Green's function
`G(t) = ∫dk₀/(2π) e^{−ik₀t} G̃(k₀)` depends on how the contour passes the poles
at `k₀ = ±ω`. `qft.mode_propagator` gives the three closed forms at finite `ε`;
`qft.mode_propagator_numeric` integrates along the real `k₀` axis with no
contour at all. The Feynman function is symmetric in `t`; the retarded one
lives only at `t > 0`, the advanced one only at `t < 0`. Where the `iε` sits
decides: added to `k₀² − ω²` it gives the time-symmetric Feynman function;
added to `k₀` itself, its sign picks retarded or advanced.
"""),
("code", """
omega, eps = 1.0, 0.1
tt = np.linspace(-8, 8, 400)
fig, axes = plt.subplots(1, 3, figsize=(13, 3.6), sharey=True)
for ax, kind in zip(axes, ("feynman", "retarded", "advanced")):
    g = qft.mode_propagator(tt, omega, eps, kind)
    ax.plot(tt, g.real, label="Re G")
    ax.plot(tt, g.imag, label="Im G")
    pts = np.array([-6.0, -4.0, -2.0, 2.0, 4.0, 6.0])
    num = np.array([qft.mode_propagator_numeric(float(x), omega, eps, kind) for x in pts])
    ax.plot(pts, num.real, "ko", ms=4)
    ax.plot(pts, num.imag, "ks", ms=4, mfc="none")
    ax.set(title=kind, xlabel="t")
axes[0].set_ylabel("G(t), ω = 1, ε = 0.1")
axes[0].legend()
plt.tight_layout()
plt.show()
print("Feynman poles at +-omega', omega' =", np.round(np.sqrt(omega**2 - 1j * eps), 7))
"""),
("md", """
## The Feynman function of a quantum oscillator

For one oscillator (`ω = 1`, unit mass), `⟨0|x(t)x(0)|0⟩ = e^{−iωt}/(2ω)` for
`t > 0`. The cell below computes it from scratch with the module's core: a
finite-difference Hamiltonian on a grid (`qft.grid`, `qft.fd_hamiltonian`,
`qft.eigenstates`), and the sum over intermediate states
`Σ_n |⟨0|x|n⟩|² e^{−i(E_n − E₀)t}`. Only `n = 1` contributes.
"""),
("code", """
x, h = qft.grid(600, 12.0)
energies, states = qft.eigenstates(qft.fd_hamiltonian(0.5 * x**2, h), k=6, h=h)
amp = (states[:, 0] * x * h) @ states            # <0|x|n>
print("|<0|x|n>|^2 for n = 0..5:", np.round(amp**2, 6))
ts = np.linspace(0, 10, 200)
corr = np.array([np.sum(amp**2 * np.exp(-1j * (energies - energies[0]) * s)) for s in ts])
fig, ax = plt.subplots(figsize=(6.5, 3.8))
ax.plot(ts, corr.real, label="Re, grid")
ax.plot(ts, corr.imag, label="Im, grid")
ax.plot(ts, np.cos(ts) / 2, "k:", label="Re, Im of e^{−it}/2")
ax.plot(ts, -np.sin(ts) / 2, "k:")
ax.set(xlabel="t", ylabel="⟨0|x(t)x(0)|0⟩")
ax.legend()
plt.show()
"""),
("md", """
## Try this

- Change `m` and see the correlator's tail change from `e^{−mr}`, while the
  short-distance part stays massless.
- Make `ε` negative in `qft.mode_propagator(…, kind="feynman")`: which time
  direction does the pole prescription now favour?
- Compare `D(10)` with the leading large-distance form
  `(m/(4π²r))√(π/(2mr)) e^{−mr}` and explain the 3.6% difference.
- Shift the oscillator potential to `0.5(x − 1)²` in the last cell: which
  states now contribute to `⟨0|x(t)x(0)|0⟩`?
"""),
]
