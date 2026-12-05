SLUG = "density-operators"
TITLE = "Density Operators and the Structure of Quantum Theory"
ANCHOR = "chapter-1--density-operators-and-the-structure-of-quantum-theory"
INTRO = r"""
This notebook draws the qubit's state space and then takes states apart. You
will see purity and entropy as functions of the Bloch radius, two different
ensembles that land on the same point of the Bloch ball, the reduced state
of the singlet and the entanglement of random two-qubit states, the trine
POVM and its Naimark dilation as curves over the Bloch circle, and the
Werner state crossing from separable to entangled (Exercise 7). All the
objects come from `aqm.py`; the numbers it prints for the chapter's worked
example and exercises are the ones THEORY.md checks.
"""

CELLS = [
    ("md", r"""
## The Bloch ball

A qubit state is `ρ = (I + r·σ)/2`, and every scalar that does not depend
on the basis depends only on `|r|`. The left panel plots the purity
`Tr ρ²` and the von Neumann entropy along a radius, from the maximally
mixed centre (entropy `ln 2`) to a pure state on the surface. The point
is Exercise 1's state `r = (0.3, 0, 0.4)`.

The right panel is the `x–z` slice of the ball. A mixture is a point on
the chord between its members. The two ensembles of the Theory section,
`{|0⟩, |1⟩}` with weights `3/4, 1/4` and `{|a⟩, |b⟩}` with weights ½
each, are two different chords that cross at one point: the same `ρ`,
so no experiment can tell them apart.
"""),
    ("code", r"""
radii = np.linspace(0.0, 1.0, 101)
pur = [aqm.purity(aqm.density_from_bloch([0, 0, r])) for r in radii]
ent = [aqm.von_neumann_entropy(aqm.density_from_bloch([0, 0, r])) for r in radii]

r_ex = np.array([0.3, 0.0, 0.4])                      # Exercise 1
rho_ex = aqm.density_from_bloch(r_ex)
print(f"Exercise 1: |r| = {np.linalg.norm(r_ex):.2f}, purity {aqm.purity(rho_ex):.6f}, "
      f"eigenvalues {np.round(np.linalg.eigvalsh(rho_ex), 6)}, S = {aqm.von_neumann_entropy(rho_ex):.7f} nats")

ket0, ket1 = np.array([1, 0]), np.array([0, 1])
ket_a, ket_b = np.array([np.sqrt(3), 1]) / 2, np.array([np.sqrt(3), -1]) / 2
rho1 = aqm.ensemble_density_matrix([0.75, 0.25], [ket0, ket1])
rho2 = aqm.ensemble_density_matrix([0.5, 0.5], [ket_a, ket_b])
print("both ensembles give diag(3/4, 1/4):", np.allclose(rho1, rho2, atol=1e-14),
      "  Bloch vector", np.round(aqm.bloch_vector(rho1), 12))
plus = np.array([1, 1]) / np.sqrt(2)
mix = aqm.ensemble_density_matrix([0.5, 0.5], [ket0, ket1])
print(f"<sigma_x>: equal mixture {aqm.expectation(aqm.SIGMA_X, mix).real:.6f}, "
      f"superposition |+> {aqm.expectation(aqm.SIGMA_X, plus).real:.6f}")

fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
ax = axes[0]
ax.plot(radii, pur, label="purity Tr ρ²")
ax.plot(radii, ent, label="entropy S(ρ), nats")
ax.axhline(np.log(2), color="gray", ls=":", lw=0.8)
ax.plot([np.linalg.norm(r_ex)] * 2, [aqm.purity(rho_ex), aqm.von_neumann_entropy(rho_ex)], "ko")
ax.set(xlabel="Bloch radius |r|", title="mixedness depends only on |r|")
ax.legend()

ax = axes[1]
phi = np.linspace(0, 2 * np.pi, 200)
ax.plot(np.cos(phi), np.sin(phi), "k", lw=0.8)
for (p, q), (s, t), name in [((0.75, 0.25), (ket0, ket1), "{|0>, |1>}"),
                             ((0.5, 0.5), (ket_a, ket_b), "{|a>, |b>}")]:
    ends = np.array([aqm.bloch_vector(aqm.pure_density_matrix(v)) for v in (s, t)])
    ax.plot(ends[:, 0], ends[:, 2], "o-", label=f"ensemble {name}")
r_mix = aqm.bloch_vector(rho1)
ax.plot(r_mix[0], r_mix[2], "k*", ms=14, label="the common ρ")
ax.set(xlabel="r_x", ylabel="r_z", aspect="equal", title="x–z slice of the Bloch ball")
ax.legend(loc="lower left", fontsize=8)
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## The singlet and its halves

The singlet is pure, yet `aqm.partial_trace` gives each half the maximally
mixed state `I/2`, with entropy `ln 2 = 0.693147` nats, one bit. The left
panel sweeps `cos θ|00⟩ + sin θ|11⟩` from a product state to a Bell state
and plots the entanglement entropy from the Schmidt coefficients
(`aqm.entanglement_entropy`). The right panel samples 2000 random
two-qubit states (seeded): almost none are products, and most carry a good
part of the maximal bit. The cell also prints the Schmidt coefficients of
Exercise 3's state and checks a purification.
"""),
    ("code", r"""
rho_a = aqm.partial_trace(aqm.pure_density_matrix(aqm.two_qubit_singlet()), [2, 2], keep=[0])
print("reduced state of the singlet:\n", np.round(rho_a.real, 12))
print(f"S(rho_A) = {aqm.von_neumann_entropy(rho_a):.6f} nats = {aqm.von_neumann_entropy(rho_a, base=2):.6f} bit")

psi3 = np.array([1, 1, 1, 0]) / np.sqrt(3)                 # Exercise 3
s3, _, _ = aqm.schmidt_decomposition(psi3, (2, 2))
print(f"Exercise 3: Schmidt coefficients {np.round(s3, 7)}, S_E = {aqm.entanglement_entropy(psi3, (2, 2)):.7f} nats")

big_psi = aqm.purify(np.diag([0.75, 0.25]))
back = aqm.partial_trace(aqm.pure_density_matrix(big_psi), [2, 2], keep=[0])
print("purification traces back to diag(3/4, 1/4):", np.allclose(back, np.diag([0.75, 0.25]), atol=1e-14))

theta = np.linspace(0, np.pi / 2, 91)
s_theta = [aqm.entanglement_entropy([np.cos(t), 0, 0, np.sin(t)], (2, 2), base=2) for t in theta]
rng = np.random.default_rng(1)
samples = rng.normal(size=(2000, 4)) + 1j * rng.normal(size=(2000, 4))
s_rand = [aqm.entanglement_entropy(v / np.linalg.norm(v), (2, 2), base=2) for v in samples]

fig, axes = plt.subplots(1, 2, figsize=(11, 4))
axes[0].plot(np.degrees(theta), s_theta)
axes[0].set(xlabel="θ (degrees)", ylabel="entanglement entropy (bits)",
            title="cos θ|00⟩ + sin θ|11⟩")
axes[1].hist(s_rand, bins=40, color="C1")
axes[1].set(xlabel="entanglement entropy (bits)", ylabel="count",
            title="2000 random two-qubit states (seed 1)")
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## The trine POVM and its dilation

The trine POVM has three outcomes on a two-dimensional space. For an input
on the `x–z` great circle at polar angle `θ`, `p_k = (1 + cos(θ − θ_k))/3`.
The solid curves are `aqm.povm_probabilities`; the dots are the
computational-basis probabilities of `U(ψ, 0)` in `ℂ³`, where `U` is the
unitary that `aqm.complete_to_unitary` builds around the Naimark isometry.
The vertical lines mark `|0⟩` (Worked example) and `|+⟩` (Exercise 5). The
last lines print the mutual information of Exercise 6 for the trine and the
anti-trine.
"""),
    ("code", r"""
povm = aqm.trine_povm()
V = aqm.naimark_isometry(povm)
U = aqm.complete_to_unitary(V)
print("sum E_k = I:", np.allclose(sum(povm), np.eye(2), atol=1e-14),
      "  V^dag V = I:", np.allclose(V.conj().T @ V, np.eye(2), atol=1e-14),
      "  U unitary:", np.allclose(U.conj().T @ U, np.eye(3), atol=1e-14))

angles = np.linspace(0, 2 * np.pi, 241)
states = aqm.spin_half_along(angles, 0.0)                      # Bloch vector (sin θ, 0, cos θ)
p_povm = np.array([aqm.povm_probabilities(povm, s) for s in states])
p_dilated = np.array([np.abs(U[:, :2] @ s) ** 2 for s in states])
print(f"POVM vs dilation, largest difference over the circle: {np.max(np.abs(p_povm - p_dilated)):.1e}")
for name, th in [("|0>", 0.0), ("|+>", np.pi / 2)]:
    print(f"  input {name}: p = {np.round(aqm.povm_probabilities(povm, aqm.spin_half_along(th, 0.0)), 6)}")

priors = [1 / 3] * 3
for label, m in [("trine", povm), ("anti-trine", aqm.trine_povm(anti=True))]:
    info = aqm.povm_mutual_information(priors, aqm.trine_states(), m)
    print(f"Exercise 6, {label:10s}: I(X;Y) = {info:.7f} bit")

fig, ax = plt.subplots(figsize=(8, 4.2))
for k in range(3):
    line, = ax.plot(np.degrees(angles), p_povm[:, k], label=f"outcome {k}")
    ax.plot(np.degrees(angles[::12]), p_dilated[::12, k], "o", color=line.get_color(), ms=4)
for th in (0, 90):
    ax.axvline(th, color="gray", lw=0.8, ls=":")
ax.set(xlabel="polar angle θ of the input (degrees)", ylabel="probability",
       title="trine POVM (lines) and its Naimark dilation (dots)", xlim=(0, 360))
ax.legend()
plt.show()
"""),
    ("md", r"""
## When is the Werner state entangled?

Exercise 7 mixes the singlet with white noise,
`ρ_W = p|Ψ⁻⟩⟨Ψ⁻| + (1 − p) I/4`. Its purity grows smoothly with `p`, but
the smallest eigenvalue of its partial transpose (`aqm.partial_transpose`)
changes sign at one value of `p`: below it the state is separable, above
it entangled (Peres). Read the threshold off the plot, then compare with
the Answers.
"""),
    ("code", r"""
p = np.linspace(0, 1, 401)
purity_w = [aqm.purity(aqm.werner_state(x)) for x in p]
min_pt = np.array([np.linalg.eigvalsh(aqm.partial_transpose(aqm.werner_state(x), (2, 2))).min() for x in p])
cross = np.flatnonzero(np.diff(np.sign(min_pt)))[0]
p_star = np.interp(0.0, [min_pt[cross + 1], min_pt[cross]], [p[cross + 1], p[cross]])
print(f"smallest partial-transpose eigenvalue changes sign at p = {p_star:.6f}")
print(f"p = 1/2: purity {aqm.purity(aqm.werner_state(0.5)):.4f}, "
      f"smallest PT eigenvalue {np.linalg.eigvalsh(aqm.partial_transpose(aqm.werner_state(0.5), (2, 2))).min():.4f}")

fig, ax = plt.subplots(figsize=(7.5, 4.2))
ax.plot(p, purity_w, label="purity Tr ρ_W²")
ax.plot(p, min_pt, label=r"smallest eigenvalue of $\rho_W^{T_B}$")
ax.axhline(0, color="k", lw=0.8)
ax.axvline(p_star, color="gray", ls=":")
ax.fill_between(p, -0.55, 1.05, where=min_pt < 0, color="C3", alpha=0.08, label="entangled")
ax.set(xlabel="singlet weight p", ylim=(-0.55, 1.05), title="Werner state: purity and the Peres test")
ax.legend()
plt.show()
"""),
    ("md", r"""
## Try this

- Move Exercise 1's Bloch vector to the surface, `|r| = 1`, and watch the
  entropy go to 0.
- Exercise 4: build `(|a⟩|0⟩ + |b⟩|1⟩)/√2` and `aqm.purify(np.diag([0.75, 0.25]))`,
  and find the 2 × 2 unitary on the ancilla that maps one to the other.
- Replace the trine with the four tetrahedron states, `E_k = ½|ψ_k⟩⟨ψ_k|`
  with Bloch vectors at the corners of a regular tetrahedron. Check
  `Σ E_k = I` and build its Naimark dilation in `ℂ⁴`.
- Plot the von Neumann entropy of the Werner state against `p`. Is there
  anything special at the entanglement threshold?
"""),
]
