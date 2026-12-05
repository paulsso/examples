SLUG = "quantum-information"
TITLE = "Quantum Information: Qubits, Gates and Algorithms"
ANCHOR = "chapter-11--quantum-information-qubits-gates-and-algorithms"
INTRO = r"""
State vectors as programs. This notebook runs Grover's search and watches
its success probability rise and fall again (Exercise 7), teleports a
thousand random qubits and compares with what Bob gets without Alice's
bits or from a classical strategy (Exercise 4), turns Deutsch–Jozsa into a
measurement of a function's bias, and lets the quantum Fourier transform
find a period (Exercise 8). The gates, circuits and protocols come from
`aqm.py`; qubit 0 is the leftmost tensor factor.
"""

CELLS = [
    ("md", r"""
## Grover's search rises and falls

`aqm.grover_success(n, marked, k)` runs `k` iterations of oracle and
inversion about the mean on the full state vector. For `N = 1024` and one
marked item the simulation (dots) follows `sin²((2k + 1)θ)` with
`sin θ = 1/32`, peaks at `k = 25` with `p = 0.999461` and is back near
zero at `k = 50`. With four marked items (Exercise 7) the rotation is
faster and the optimum comes at `k = 12`.
"""),
    ("code", r"""
ks = np.arange(0, 76)
fig, ax = plt.subplots(figsize=(9, 4.2))
for marked, color in [([377], "C0"), ([3, 377, 600, 1001], "C1")]:
    m = len(marked)
    theta = np.arcsin(np.sqrt(m / 1024))
    sim = [aqm.grover_success(10, marked, int(k)) for k in ks]
    kfine = np.linspace(0, 75, 600)
    ax.plot(kfine, np.sin((2 * kfine + 1) * theta) ** 2, color=color, lw=0.8)
    ax.plot(ks, sim, "o", ms=3, color=color, label=f"M = {m}")
    k_opt = aqm.grover_optimal_iterations(1024, m)
    ax.axvline(k_opt, color=color, ls=":", lw=0.8)
    print(f"M = {m}: k_opt = {k_opt}, p(k_opt) = {aqm.grover_success(10, marked, k_opt):.6f}, "
          f"p(2 k_opt) = {aqm.grover_success(10, marked, 2 * k_opt):.6f}")
ax.set(xlabel="Grover iterations k", ylabel="success probability", title="N = 1024: simulation (dots) and sin²((2k+1)θ)")
ax.legend()
plt.show()
"""),
    ("md", r"""
## Teleportation, and what it beats

`aqm.teleport(ψ)` returns the four measurement branches with Bob's
corrected state. For 1000 random states (seed 11) every branch has
probability ¼ and fidelity 1. The histograms compare two ways to do
without the protocol: Bob ignoring Alice's two bits (his state is then
`I/2`, average fidelity ½), and a classical "measure in Z and re-prepare"
strategy, whose fidelity `cos⁴(θ/2) + sin⁴(θ/2)` averages to ⅔
(Exercise 4).
"""),
    ("code", r"""
rng = np.random.default_rng(11)
states = rng.normal(size=(1000, 2)) + 1j * rng.normal(size=(1000, 2))
states /= np.linalg.norm(states, axis=1, keepdims=True)
f_tele, f_blind, probs = [], [], []
for psi in states:
    branches = aqm.teleport(psi)
    f_tele.append(min(abs(np.vdot(psi, bob)) ** 2 for *_, bob in branches))
    probs.extend(p for _, _, p, _ in branches)
    blind = 0.0
    for m0, m1, p, bob in branches:                 # undo Bob's correction: raw = X^m1 Z^m0 bob
        raw = np.linalg.matrix_power(aqm.SIGMA_X, m1) @ np.linalg.matrix_power(aqm.SIGMA_Z, m0) @ bob
        blind += p * abs(np.vdot(psi, raw)) ** 2
    f_blind.append(blind)
f_classical = np.abs(states[:, 0]) ** 4 + np.abs(states[:, 1]) ** 4
print(f"teleportation: min fidelity {min(f_tele):.12f}, outcome probabilities in [{min(probs):.12f}, {max(probs):.12f}]")
print(f"mean fidelity: Bob ignores the bits {np.mean(f_blind):.4f}, measure-and-prepare {np.mean(f_classical):.4f}")

fig, ax = plt.subplots(figsize=(8, 4))
bins = np.linspace(0, 1, 41)
ax.hist(f_blind, bins=bins, alpha=0.7, label="Bob ignores the bits")
ax.hist(f_classical, bins=bins, alpha=0.7, label="measure in Z, re-prepare")
ax.axvline(1.0, color="k", lw=2, label="teleportation")
ax.set(xlabel="fidelity", ylabel="count", title="1000 random input states (seed 11)")
ax.legend(loc="upper left")
plt.show()
"""),
    ("md", r"""
## Deutsch–Jozsa measures a bias

`aqm.deutsch_jozsa_zero_probability(f)` applies `H^{⊗n}`, the phase oracle
and `H^{⊗n}` and returns the probability of `|0…0⟩`, which is
`(2⁻ⁿ Σ_x (−1)^{f(x)})²`. It is 1 for a constant `f` and 0 for a balanced
one, after a single query. For any other `f` it is the squared bias, so
the cell feeds it random functions of every Hamming weight. The cell also
prints the superdense-coding table (`aqm.superdense_probabilities`): two
classical bits decoded with certainty from one qubit.
"""),
    ("code", r"""
rng = np.random.default_rng(3)
n = 5
weights, p0 = [], []
for w in range(0, 2**n + 1):
    for _ in range(3):
        f = np.zeros(2**n, dtype=int)
        f[rng.choice(2**n, size=w, replace=False)] = 1
        weights.append(w)
        p0.append(aqm.deutsch_jozsa_zero_probability(f))
f3 = {"constant 0": np.zeros(8, int), "balanced, x0": (np.arange(8) >> 2) & 1,
      "balanced, parity": np.array([bin(x).count("1") % 2 for x in range(8)])}
for name, f in f3.items():
    print(f"n = 3, {name:17s}: P(000) = {aqm.deutsch_jozsa_zero_probability(f):.6f}")
print("superdense coding, P[message, outcome]:\n", np.round(aqm.superdense_probabilities(), 12))

w = np.arange(0, 2**n + 1)
fig, ax = plt.subplots(figsize=(7.5, 4))
ax.plot(weights, p0, "o", ms=4, label="simulated, random f")
ax.plot(w, (1 - 2 * w / 2**n) ** 2, "k-", lw=0.8, label="(1 − 2w/N)²")
ax.set(xlabel="Hamming weight w of f (N = 32)", ylabel="P(0…0)", title="one query reads the bias of f")
ax.legend()
plt.show()
"""),
    ("md", r"""
## The quantum Fourier transform finds a period (Exercise 8)

`aqm.qft_circuit(n)` lists `n(n+1)/2` Hadamards and controlled phases and
`⌊n/2⌋` swaps; `aqm.circuit_unitary` multiplies them out, and the result
equals `aqm.qft_matrix(n)`. Applied to a periodic state on 16 basis
states, the QFT concentrates the probability on multiples of `16/r`. For
`r = 4` (Exercise 8) the four peaks are sharp, each with probability ¼.
For `r = 3`, which does not divide 16, the peaks are smeared around
`16k/3`, which is still enough for Shor's continued fractions.
"""),
    ("code", r"""
for nq in range(1, 7):
    u = aqm.circuit_unitary(aqm.qft_circuit(nq), nq)
    print(f"n = {nq}: {len(aqm.qft_circuit(nq)):2d} gates, |circuit - QFT matrix| = {np.max(np.abs(u - aqm.qft_matrix(nq))):.1e}, "
          f"unitary: {np.allclose(u.conj().T @ u, np.eye(2**nq), atol=1e-12)}")

F = aqm.qft_matrix(4)
fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
im = axes[0].imshow(np.angle(F), cmap="twilight")
axes[0].set(title="phase of the 4-qubit QFT matrix", xlabel="k", ylabel="j")
for ax, r in zip(axes[1:], (4, 3)):
    periodic = np.zeros(16, complex)
    periodic[::r] = 1
    periodic /= np.linalg.norm(periodic)
    p = np.abs(F @ periodic) ** 2
    ax.bar(np.arange(16), p)
    for k in range(r):
        ax.axvline(16 * k / r, color="C3", ls=":", lw=0.8)
    ax.set(xlabel="outcome y", ylabel="probability", title=f"QFT of a period-{r} state")
    print(f"period {r}: largest probabilities at y = {np.sort(np.argsort(p)[-r:])}, values {np.round(np.sort(p)[-r:], 6)}")
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## Try this

- Exercise 1: check `HXH = Z`, `T² = S` and `CNOT = (I ⊗ H) CZ (I ⊗ H)`
  with `aqm.GATE_H`, `aqm.GATE_T`, `aqm.GATE_CZ` and `aqm.kron`.
- Exercise 2: use `aqm.GATE_CNOT` as a cloner on `|ψ⟩|0⟩` and plot the
  two-copy fidelity over the Bloch sphere.
- Exercise 3: find the rotation angle of `T·HTH` from the eigenvalues of
  the matrix with its global phase removed.
- Rerun Grover with `M = 3` marked items out of 1024. Is the optimum still
  close to `(π/4)√(N/M)`?
"""),
]
