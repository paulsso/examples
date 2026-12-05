SLUG = "open-systems"
TITLE = "Open Quantum Systems and Decoherence"
ANCHOR = "chapter-10--open-quantum-systems-and-decoherence"
INTRO = r"""
A system that leaks into its environment. This notebook evolves density
matrices with the exact exponential of the Lindblad superoperator: a qubit
relaxing and dephasing (`T₁`, `T₂`) and spiralling into its ground state on
the Bloch disk, a driven atom settling into its optical-Bloch steady state
and its power-broadened line (Exercise 4), a cat state losing its
coherence long before its energy (Exercise 6), the quantum Zeno effect
(Exercise 7), and what goes wrong with a negative rate (Exercise 8).
Units `ħ = 1`, rates in units of `Γ = 1/T₁`.
"""

CELLS = [
    ("md", r"""
## T₁, T₂ and the Bloch vector

`aqm.driven_two_level_ops(0, Δ, 1, γ_φ)` gives the jump operators
`σ₋` (`T₁ = 1`) and `√(γ_φ/2) σ_z`. From `|+⟩`, `aqm.lindblad_evolve`
shows the excited population decaying as `e^{−t/T₁}` and the coherence
`|ρ₀₁|` as `e^{−t/T₂}`, with `1/T₂ = 1/(2T₁) + γ_φ`: for `γ_φ = 0.3`,
`T₂ = 1.25`. With a detuning the Bloch vector also precesses, and it
spirals from the equator to the ground state `|0⟩`, at `r_z = 1` (right).
"""),
    ("code", r"""
plus = aqm.pure_density_matrix([1, 1])
times = np.linspace(0.02, 6, 300)
h, jumps = aqm.driven_two_level_ops(0.0, 0.0, 1.0, gamma_phi=0.3)
rho = aqm.lindblad_evolve(plus, h, jumps, times)
pop, coh = rho[:, 1, 1].real, np.abs(rho[:, 0, 1])
t1 = -1 / np.polyfit(times, np.log(pop), 1)[0]
t2 = -1 / np.polyfit(times, np.log(coh), 1)[0]
print(f"fitted T1 = {t1:.6f}, T2 = {t2:.6f}; 1/(1/(2 T1) + gamma_phi) = {1 / (0.5 + 0.3):.6f}")

h_det, jumps_det = aqm.driven_two_level_ops(0.0, 3.0, 1.0, gamma_phi=0.3)
rho_det = aqm.lindblad_evolve(plus, h_det, jumps_det, times)
bloch = np.array([aqm.bloch_vector(r) for r in rho_det])
print("trace kept:", np.allclose(np.trace(rho_det, axis1=1, axis2=2), 1, atol=1e-12),
      "  smallest eigenvalue along the path:", f"{min(np.linalg.eigvalsh(r).min() for r in rho_det):.2e}")

fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
axes[0].semilogy(times, pop, label="ρ₁₁ (excited)")
axes[0].semilogy(times, coh, label="|ρ₀₁|")
axes[0].semilogy(times, 0.5 * np.exp(-times), "k:", lw=0.8)
axes[0].semilogy(times, 0.5 * np.exp(-times / 1.25), "k--", lw=0.8, label=r"$e^{-t/T_1}$, $e^{-t/T_2}$")
axes[0].set(xlabel="t (units of T₁)", title="relaxation and dephasing, γ_φ = 0.3")
axes[0].legend()
phi = np.linspace(0, 2 * np.pi, 200)
axes[1].plot(np.cos(phi), np.sin(phi), "k", lw=0.6)
axes[1].plot(bloch[:, 0], bloch[:, 2], "C2", label="r_x vs r_z, Δ = 3")
axes[1].plot(bloch[:, 1], bloch[:, 2], "C4", alpha=0.6, label="r_y vs r_z")
axes[1].set(xlabel="r_x, r_y", ylabel="r_z", aspect="equal", title="Bloch vector spirals to |0⟩ (r_z = 1)")
axes[1].legend(fontsize=8)
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## The optical Bloch equations

A two-level atom driven at Rabi frequency `Ω` and detuning `Δ`, decaying
at `Γ = 1`. On the left, from the ground state, the excited population
shows damped Rabi oscillations that settle at the steady state. On the
right, `aqm.lindblad_steady_state` traces the line `ρ₁₁(Δ)` for three
drive strengths, against
`(Ω²/4)/(Δ² + Ω²/2 + Γ²/4)` (dashed). The line saturates at ½ and
broadens to `Γ√(1 + 2Ω²/Γ²)`; at `Ω = Γ` the full width is `√3 Γ`
(Exercise 4).
"""),
    ("code", r"""
t = np.linspace(0.05, 12, 240)
ground = np.diag([1.0, 0.0]).astype(complex)
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
for omega in (1.0, 3.0, 10.0):
    h, jumps = aqm.driven_two_level_ops(omega, 0.0, 1.0)
    rho = aqm.lindblad_evolve(ground, h, jumps, t)
    ss = aqm.lindblad_steady_state(h, jumps)[1, 1].real
    line, = axes[0].plot(t, rho[:, 1, 1].real, label=f"Ω = {omega:g}")
    axes[0].axhline(ss, color=line.get_color(), ls=":", lw=0.8)
    print(f"Omega = {omega:4}, Delta = 0: steady rho_11 = {ss:.6f}, formula {(omega**2 / 4) / (omega**2 / 2 + 0.25):.6f}")
axes[0].set(xlabel="t (1/Γ)", ylabel="ρ₁₁", title="damped Rabi oscillations, Δ = 0")
axes[0].legend()

detunings = np.linspace(-6, 6, 121)
for omega in (0.3, 1.0, 3.0):
    rho11 = [aqm.lindblad_steady_state(*aqm.driven_two_level_ops(omega, d, 1.0))[1, 1].real for d in detunings]
    line, = axes[1].plot(detunings, rho11, label=f"Ω = {omega:g}")
    axes[1].plot(detunings, (omega**2 / 4) / (detunings**2 + omega**2 / 2 + 0.25), "--", color=line.get_color(), lw=0.8)
    if omega == 1.0:
        right = detunings >= 0                                   # rho_11 falls on this side
        d_half = np.interp(max(rho11) / 2, np.array(rho11)[right][::-1], detunings[right][::-1])
        print(f"Omega = 1: FWHM from the interpolated half-maximum points {2 * d_half:.3f}; sqrt(3) = {np.sqrt(3):.6f}")
axes[1].set(xlabel="detuning Δ (Γ)", ylabel="steady-state ρ₁₁", title="power broadening")
axes[1].legend()
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## A cat in a leaky cavity

`|α⟩ + |−α⟩` in a cavity with energy decay `L = a`, `γ = 1`, on a
24-photon Fock space. `aqm.cat_coherence` extracts the interference term
`c(t)` from the photon-number parity. It follows
`exp[−2|α|²(1 − e^{−γt})]` (dashed), while the mean photon number falls
only as `e^{−γt}` (black). Doubling `α` quadruples the initial decoherence
rate. For `α = 2` the coherence reaches `1/e` at `γt = 0.13353`, with
7/8 of the photons still there (Exercise 6).
"""),
    ("code", r"""
n_max = 24
a = aqm.cavity_annihilation(n_max)
t = np.linspace(0.005, 1.0, 200)
fig, ax = plt.subplots(figsize=(8, 4.4))
for alpha in (1.0, 1.5, 2.0):
    cat = aqm.cavity_coherent_state(alpha, n_max) + aqm.cavity_coherent_state(-alpha, n_max)
    rho = aqm.lindblad_evolve(aqm.pure_density_matrix(cat), np.zeros((n_max, n_max)), [a], t)
    c = np.array([aqm.cat_coherence(r, alpha * np.exp(-s / 2)) for r, s in zip(rho, t)])
    line, = ax.plot(t, c, label=f"α = {alpha:g}")
    ax.plot(t, np.exp(-2 * alpha**2 * (1 - np.exp(-t))), "--", color=line.get_color(), lw=0.8)
    if alpha == 2.0:
        t_e = -np.log(7 / 8)
        rho_e = aqm.lindblad_evolve(aqm.pure_density_matrix(cat), np.zeros((n_max, n_max)), [a], [t_e])[0]
        n_ratio = aqm.expectation(a.conj().T @ a, rho_e).real / aqm.expectation(a.conj().T @ a, aqm.pure_density_matrix(cat)).real
        print(f"alpha = 2, gamma t = {t_e:.5f}: coherence {aqm.cat_coherence(rho_e, alpha * np.exp(-t_e / 2)):.6f}, "
              f"photon number ratio {n_ratio:.4f}")
ax.plot(t, np.exp(-t), "k", lw=1.5, label=r"energy $e^{-\gamma t}$")
ax.set(xlabel="γt", ylabel="coherence c(t)", title="cat decoherence vs energy decay")
ax.legend()
plt.show()
"""),
    ("md", r"""
## The quantum Zeno effect and a forbidden rate

Left: a Rabi π-rotation that would empty `|0⟩`, interrupted by `N`
projective measurements (`aqm.zeno_survival`). The survival probability
approaches 1 as `cos^{2N}(π/2N) ≈ 1 − π²/(4N)`; it first exceeds 0.99 at
`N = 246` (Exercise 7). Right: the same Lindblad machinery with jump
operator `σ_x` and rate `+1` keeps the smallest eigenvalue of `ρ` at or
above 0. With rate `−1` the generator still preserves trace and
Hermiticity, but the smallest eigenvalue turns negative at once
(Exercise 8): the "state" leaves the Bloch ball.
"""),
    ("code", r"""
ns = np.arange(1, 401)
survival = np.array([aqm.zeno_survival(int(n)) for n in ns])
print(f"P_N for N = 1, 10, 100: {survival[0]:.6f}, {survival[9]:.6f}, {survival[99]:.6f}; "
      f"first N with P >= 0.99: {ns[np.argmax(survival >= 0.99)]}")

t = np.linspace(0.005, 0.3, 60)
rho0 = np.diag([1.0, 0.0]).astype(complex)
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
axes[0].semilogx(ns, survival, ".", ms=3, label="simulated")
axes[0].semilogx(ns, np.cos(np.pi / (2 * ns)) ** (2 * ns), "k-", lw=0.8, label=r"$\cos^{2N}(\pi/2N)$")
axes[0].semilogx(ns, 1 - np.pi**2 / (4 * ns), "k--", lw=0.8, label="1 − π²/(4N)")
axes[0].set(xlabel="measurements N", ylabel="survival in |0⟩", ylim=(0, 1.02), title="Zeno")
axes[0].legend()
for rate, color in [(1.0, "C0"), (-1.0, "C3")]:
    rho = aqm.lindblad_evolve(rho0, np.zeros((2, 2)), [aqm.SIGMA_X], t, rates=[rate])
    axes[1].plot(t, [np.linalg.eigvalsh(r).min() for r in rho], color=color, label=f"rate {rate:+g}")
    if rate < 0:
        r01 = aqm.lindblad_evolve(rho0, np.zeros((2, 2)), [aqm.SIGMA_X], [0.1], rates=[rate])[0]
        print(f"rate -1, t = 0.1: eigenvalues {np.round(np.linalg.eigvalsh(r01), 6)}, trace {np.trace(r01).real:.6f}")
axes[1].axhline(0, color="k", lw=0.6)
axes[1].set(xlabel="t", ylabel="smallest eigenvalue of ρ", title="jump operator σ_x from |0⟩⟨0|")
axes[1].legend()
plt.tight_layout()
plt.show()

ks = aqm.kraus_amplitude_damping(0.3)
transpose = lambda r: r.T
print("Choi eigenvalues, amplitude damping p = 0.3:", np.round(np.linalg.eigvalsh(aqm.choi_matrix(lambda r: aqm.apply_kraus(r, ks), 2)), 6))
print("Choi eigenvalues, transpose:               ", np.round(np.linalg.eigvalsh(aqm.choi_matrix(transpose, 2)), 6))
"""),
    ("md", r"""
## Try this

- Exercise 5: use the jump operators `√(γ(n̄+1)) σ₋` and `√(γn̄) σ₊`
  (`σ₊` is the transpose of `aqm.SIGMA_MINUS`) with `n̄ = 0.5` and find
  the steady state and the eigenvalues of `aqm.lindblad_superoperator`.
- Exercise 1: build the beam-splitter unitary on qubit ⊗ environment and
  get its Kraus operators with `aqm.kraus_from_unitary`. Compare with
  `aqm.kraus_amplitude_damping`.
- In the cat cell, lower `n_max` to 12. When does the truncation start to
  show in `c(t)`?
- Replace the Zeno π-rotation by a 2π rotation (`total_angle`). What does
  a single measurement do now?
"""),
]
