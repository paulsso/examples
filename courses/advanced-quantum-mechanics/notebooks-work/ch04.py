SLUG = "golden-rule"
TITLE = "Time-Dependent Perturbation Theory and Fermi's Golden Rule"
ANCHOR = "chapter-4--time-dependent-perturbation-theory-and-fermis-golden-rule"
INTRO = r"""
From a transition probability to a transition rate. This notebook plots
the first-order sinc² line as it narrows and grows, sets first order
against Rabi's exact formula and an integrated Schrödinger equation
(Exercises 1 and 2), lets a level decay into a ladder of 801 states and
shows all three regimes of the golden rule at once: quadratic, exponential
and the revival at the Heisenberg time (Exercise 3). It ends with the
sudden limit of tritium β decay (Exercise 4) and the 2p lifetime. Units
`ħ = 1` except for the atomic numbers, which `aqm.py` computes in SI.
"""

CELLS = [
    ("md", r"""
## The sinc² line

`aqm.first_order_transition_probability(V, Δ, t)` is
`4|V|² sin²(Δt/2)/Δ²`. On the left, `V = 0.01` at three times: the peak
grows as `t²` and the width shrinks as `1/t`. On the right the same curves
are divided by `V²t²` and plotted against `Δt/2`: they collapse onto
`sin²x/x²`, whose half maximum sets the full width `5.5662/t`. The
printout integrates the line for Exercise 1 and compares the area with
`2π|V|²t`.
"""),
    ("code", r"""
V = 0.01
detuning = np.linspace(-1.5, 1.5, 3001)
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
for t in (10, 20, 40):
    p = aqm.first_order_transition_probability(V, detuning, t)
    axes[0].plot(detuning, p, label=f"t = {t}")
    axes[1].plot(detuning * t / 2, p / (V * t) ** 2, label=f"t = {t}")
axes[0].set(xlabel="detuning Δ", ylabel="P(Δ, t)", title="first-order line, V = 0.01")
axes[1].set(xlabel="Δt / 2", ylabel="P / (V t)²", xlim=(-15, 15), title="the same lines, rescaled")
for ax in axes:
    ax.legend()
plt.tight_layout()
plt.show()

from scipy.integrate import trapezoid
t = 50.0
d = np.linspace(-2000, 2000, 1_600_001)
area = trapezoid(aqm.first_order_transition_probability(V, d, t), d)
print(f"Exercise 1: area of the line at t = {t:g}: {area:.6f}   2 pi V^2 t = {2 * np.pi * V**2 * t:.6f}")
x = np.linspace(1.3, 1.5, 200001)
x_half = x[np.argmin(np.abs((np.sin(x) / x) ** 2 - 0.5))]
print(f"sin^2 x / x^2 = 1/2 at x = {x_half:.5f}, so FWHM = 4x/t = {4 * x_half:.4f}/t")
"""),
    ("md", r"""
## First order against the exact answer

Left: on resonance, first order predicts `P = (Vt)²`; Rabi's formula
(`aqm.two_level_exact_transition_probability`) gives `sin²(Vt)`. The dots
integrate the time-dependent Schrödinger equation with
`aqm.integrate_driven_two_level` (`V = 0.05`, `ω = ω_fi = 1`). At the π
pulse, `Vt = π/2`, first order claims `π²/4 = 2.47`. The dotted line marks
where it is 10% too high, Exercise 2's `Vt = 0.5322`. Right: weak,
detuned driving (`V = 0.01`, `Δ = 0.3`), where first order is good to
0.4% at `t = 10`.
"""),
    ("code", r"""
vt = np.linspace(1e-3, np.pi, 4000)
first = aqm.first_order_transition_probability(1.0, 0.0, vt)
exact = aqm.two_level_exact_transition_probability(1.0, 0.0, vt)
x10 = np.interp(1.1, first / exact, vt)
V = 0.05
dots = np.linspace(0.2, 3.0, 8)
tdse = [aqm.integrate_driven_two_level(V, 1.0, 1.0, x / V) for x in dots]
print(f"first order 10% high at Vt = {x10:.4f}, where the exact P = {np.sin(x10)**2:.4f}")
print(f"pi pulse: first order {aqm.first_order_transition_probability(V, 0.0, np.pi / (2 * V)):.6f}, "
      f"exact {aqm.two_level_exact_transition_probability(V, 0.0, np.pi / (2 * V)):.6f}")

V, D = 0.01, 0.3
times = np.linspace(0, 60, 400)
t_dots = np.linspace(5, 60, 12)
tdse_d = [aqm.integrate_driven_two_level(V, D, 0.0, t) for t in t_dots]   # omega = 0, omega_fi = Delta
print(f"V = {V}, Delta = {D}, t = 10: first order {aqm.first_order_transition_probability(V, D, 10):.6f}, "
      f"exact {aqm.two_level_exact_transition_probability(V, D, 10):.6f}, "
      f"integrated {aqm.integrate_driven_two_level(V, D, 0.0, 10):.6f}")

fig, axes = plt.subplots(1, 2, figsize=(11, 4))
ax = axes[0]
ax.plot(vt, first, label="first order (Vt)²")
ax.plot(vt, exact, label="Rabi sin²(Vt)")
ax.plot(dots, tdse, "ko", ms=4, label="integrated TDSE")
ax.axvline(x10, color="gray", ls=":")
ax.set(xlabel="Vt", ylabel="P", ylim=(0, 2.6), title="on resonance")
ax.legend()
ax = axes[1]
ax.plot(times, aqm.first_order_transition_probability(V, D, times), label="first order")
ax.plot(times, aqm.two_level_exact_transition_probability(V, D, times), "--", label="Rabi")
ax.plot(t_dots, tdse_d, "ko", ms=4, label="integrated TDSE")
ax.set(xlabel="t", ylabel="P", title="detuned: V = 0.01, Δ = 0.3")
ax.legend()
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## The golden rule from a ladder of states

A level at `E = 0` couples with `V = 0.03` to 801 levels spaced
`δ = 0.025` (`aqm.discretized_continuum_hamiltonian`), so `ρ = 1/δ = 40`
and `Γ = 2πV²ρ = 0.226195`. `aqm.survival_probability` gives all times
from one diagonalization. On a log scale (left) the decay is a straight
line at the golden-rule rate over ten decades, until it reaches a floor
near `10⁻¹⁰` set by the band edges. At the Heisenberg time
`2π/δ = 251.33` the discreteness of the ladder returns part of the
probability (Exercise 3). At short times (right) the loss is quadratic,
`N V² t²`, not linear: there is no rate yet.
"""),
    ("code", r"""
n, delta, V = 801, 0.025, 0.03
H = aqm.discretized_continuum_hamiltonian(n, delta, V)
psi0 = np.eye(n + 1)[0]
gamma = aqm.golden_rule_rate(V, 1 / delta)
t = np.linspace(0, 320, 3201)
fit_t = np.linspace(2, 20, 50)
ts = np.linspace(0, 0.3, 200)
t_rev = np.linspace(255, 265, 1001)
p_all = aqm.survival_probability(H, psi0, np.concatenate([t, fit_t, ts, t_rev]))   # one diagonalization
p, p_fit, p_short, p_rev = np.split(p_all, np.cumsum([t.size, fit_t.size, ts.size]))
rate = -np.polyfit(fit_t, np.log(p_fit), 1)[0]
print(f"golden rule Gamma = {gamma:.6f}, fitted rate on t in [2, 20] = {rate:.6f}")
print(f"Heisenberg time 2 pi/delta = {2 * np.pi / delta:.2f}; revival peak P = {p_rev.max():.4f} at t = {t_rev[np.argmax(p_rev)]:.2f}")

loss = 1 - p_short
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
axes[0].semilogy(t, p, label="survival |⟨0|ψ(t)⟩|²")
axes[0].semilogy(t, np.exp(-gamma * t), "--", label=r"$e^{-\Gamma t}$")
axes[0].axvline(2 * np.pi / delta, color="gray", ls=":")
axes[0].set(xlabel="t", ylim=(1e-12, 2), title="801-level ladder, V = 0.03")
axes[0].legend()
axes[1].plot(ts, loss, label="1 − P (exact)")
axes[1].plot(ts, n * V**2 * ts**2, "--", label="N V² t²")
axes[1].plot(ts, gamma * ts, ":", label="Γ t")
axes[1].set(xlabel="t", ylim=(0, 0.04), title="short times")
axes[1].legend()
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## The sudden limit: tritium β decay

The nucleus changes from `Z = 1` to `Z = 2` faster than the electron can
respond, so the old 1s state is re-expanded in the new eigenstates.
`aqm.sudden_transition_probability` does the radial overlaps by
quadrature. Only `s` states are reached. The 1s probability is
`(16√2/27)² = 0.7023`, the 2s probability is ¼ (Exercise 4), and the rest
is shared by higher `ns` levels and the continuum.
"""),
    ("code", r"""
levels = np.arange(1, 9)
probs = np.array([aqm.sudden_transition_probability(k, 1, 0, 2, 1) for k in levels])
print(f"closed form (16 sqrt2/27)^2 = {aqm.hydrogenic_1s_overlap(1, 2) ** 2:.6f}")
for k, pk in zip(levels[:4], probs[:4]):
    print(f"  P({k}s) = {pk:.6f}")
print(f"sum over n <= 8: {probs.sum():.6f}; left for n > 8 and the continuum: {1 - probs.sum():.6f}")

r = np.linspace(0, 12, 600)
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
axes[0].bar(levels, probs)
axes[0].set_yscale("log")
axes[0].set(xlabel="n of ³He⁺ (l = 0)", ylabel="probability", title="sudden re-expansion of H 1s")
for k in (1, 2):
    axes[1].plot(r, r**2 * aqm.hydrogenic_radial_wavefunction(k, 0, r, 2.0) ** 2, label=f"{k}s, Z = 2")
axes[1].plot(r, r**2 * aqm.hydrogenic_radial_wavefunction(1, 0, r, 1.0) ** 2, "k--", label="1s, Z = 1 (old)")
axes[1].set(xlabel="r (a₀)", ylabel="r² R²", title="radial densities")
axes[1].legend()
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## The 2p lifetime

Spontaneous emission is the golden rule with the photon density of
states. With `ħω = (3/8)E_h` and the radial integral `128√6/243 a₀`
(`aqm.radial_dipole_integral`, by quadrature), `aqm.spontaneous_emission_rate`
gives `A = 6.27 × 10⁸ s⁻¹` and a lifetime of 1.60 ns, the closed form
`(2/3)⁸α⁵m_ec²/ħ`.
"""),
    ("code", r"""
radial = aqm.radial_dipole_integral(1, 0, 2, 1)
omega = 3 / 8 * aqm.HARTREE_EV * aqm.EV / aqm.HBAR
A = aqm.spontaneous_emission_rate(omega, radial * aqm.A0 / np.sqrt(3))     # |<1s|r|2p m>| = radial/sqrt 3
closed = (2 / 3) ** 8 * aqm.ALPHA**5 * aqm.M_E * aqm.C_LIGHT**2 / aqm.HBAR
print(f"radial integral {radial:.6f} a0 (128 sqrt6/243 = {128 * np.sqrt(6) / 243:.6f})")
print(f"A = {A:.4e} s^-1, closed form {closed:.4e} s^-1, lifetime {1e9 / A:.3f} ns")
"""),
    ("md", r"""
## Try this

- In the ladder cell, double the number of levels at the same spacing and
  watch the fitted rate approach the golden rule: the small excess comes
  from the band edges.
- Change `V` in the ladder to 0.01 and 0.06. Where does the decay stop
  looking exponential before the Heisenberg time?
- Exercise 7: an infinite well of width `L` expands suddenly to `2L`.
  Build both wells with `aqm.grid` and `aqm.fd_hamiltonian` and compute the
  overlaps of the old ground state with the new eigenvectors.
- Exercise 6: rescale `A` for the reduced mass `m_e m_p/(m_e + m_p)` and
  find the Lyman-α wavelength.
"""),
]
