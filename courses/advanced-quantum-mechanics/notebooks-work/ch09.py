SLUG = "atomic-structure"
TITLE = "Atomic Structure: Fine Structure, Zeeman and Hyperfine Effects"
ANCHOR = "chapter-9--atomic-structure-fine-structure-zeeman-and-hyperfine-effects"
INTRO = r"""
Hydrogen beyond Bohr, one correction at a time. This notebook splits the
`n = 2` fine structure into its kinetic, spin–orbit and Darwin pieces,
follows the 2p levels from the anomalous Zeeman effect to the
Paschen–Back regime (Exercise 4), shows how the static polarizability of
1s is built from bound states and the continuum (Exercise 6), and lines up
the hierarchy of splittings from Lyman-α down to the 21 cm line and the
Lamb shift. Energies are in eV (or frequency units) and fields in tesla;
everything comes from `aqm.py`.
"""

CELLS = [
    ("md", r"""
## The n = 2 fine structure, term by term

`aqm.fine_structure_terms(n, l, j)` returns the relativistic kinetic,
spin–orbit and Darwin shifts. On the left, for the three `n = 2` levels:
`2s₁/₂` and `2p₁/₂` reach the same total by different routes. On the
right, `aqm.fine_structure_energy` for `n = 1, 2, 3`, measured from the
Bohr level: the shift depends on `n` and `j` only, and the exact Dirac
levels (dots, `aqm.dirac_hydrogen_energy`) agree to `O(α⁶)`. The `2p`
splitting is `α⁴mc²/32 = 10.949 GHz = 0.36523 cm⁻¹`.
"""),
    ("code", r"""
mu_ev = 1e6                                            # eV -> micro-eV
to_ghz = aqm.EV / aqm.H_PLANCK / 1e9
names = [("2s1/2", 2, 0, 0.5), ("2p1/2", 2, 1, 0.5), ("2p3/2", 2, 1, 1.5)]
terms = np.array([aqm.fine_structure_terms(n, l, j) for _, n, l, j in names]) * mu_ev
for (name, *_), (rel, so, dar) in zip(names, terms):
    print(f"{name}: relativistic {rel:9.4f}  spin-orbit {so:8.4f}  Darwin {dar:8.4f}  total {rel + so + dar:9.4f} micro-eV")
split = aqm.fine_structure_energy(2, 1.5) - aqm.fine_structure_energy(2, 0.5)
print(f"2p3/2 - 2p1/2 = {split * mu_ev:.4f} micro-eV = {split * to_ghz:.4f} GHz = "
      f"{split * aqm.EV / (aqm.H_PLANCK * aqm.C_LIGHT * 100):.5f} cm^-1")

fig, axes = plt.subplots(1, 2, figsize=(12, 4.3))
width = 0.2
pos = np.arange(3)
for k, label in enumerate(["relativistic", "spin–orbit", "Darwin"]):
    axes[0].bar(pos + (k - 1.5) * width, terms[:, k], width, label=label)
axes[0].bar(pos + 1.5 * width, terms.sum(axis=1), width, color="k", label="total")
axes[0].axhline(0, color="k", lw=0.6)
axes[0].set_xticks(pos, [n for n, *_ in names])
axes[0].set(ylabel="shift (µeV)", title="the three α² corrections, n = 2")
axes[0].legend(fontsize=8)

for n in (1, 2, 3):
    bohr = -aqm.RYDBERG_EV / n**2
    for j in np.arange(0.5, n, 1.0):
        shift = (aqm.fine_structure_energy(n, j) - bohr) * mu_ev
        dirac = (-aqm.dirac_hydrogen_energy(n, j, binding=True) * aqm.MC2_EV - bohr) * mu_ev
        axes[1].hlines(shift, n - 0.3, n + 0.3, color=f"C{int(j - 0.5)}", label=f"j = {j:g}" if n == 3 else None)
        axes[1].plot(n, dirac, "ko", ms=3)
axes[1].set_xticks([1, 2, 3])
axes[1].set(xlabel="n", ylabel="E_nj − E_n (µeV)", title="fine structure (lines) and Dirac (dots)")
axes[1].legend()
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## From Zeeman to Paschen–Back

The 2p manifold in a field is the 6 × 6 matrix
`ξ L·S + μ_B B(L_z + 2S_z)` (`aqm.zeeman_hamiltonian`), with `ξ` set by the
fine-structure splitting. `aqm.zeeman_levels` diagonalizes it. In weak
fields the slopes are `g_J m_j`; in strong fields they are the integers
`m_l + 2m_s`; the crossover is at `B* = ΔE_fs/μ_B = 0.7823 T`. The dashed
curves are Exercise 4's closed form for the two `m_j = ½` levels,
`E/ξ = (x − ½)/2 ± √(((x + ½)/2)² + ½)` with `x = μ_B B/ξ`.
"""),
    ("code", r"""
xi = 2 * split / 3
b_star = split / aqm.MU_B_EV_PER_T
print(f"xi = {xi * mu_ev:.4f} micro-eV, B* = {b_star:.4f} T")
print("slopes in mu_B, weak field (1e-6 T): ", np.round(aqm.zeeman_slopes(1e-6, xi), 4))
print("slopes in mu_B, strong field (1e3 T):", np.round(aqm.zeeman_slopes(1e3, xi), 4) + 0.0)

b = np.linspace(0, 4 * b_star, 300)
levels = aqm.zeeman_levels(b, xi)
x = aqm.MU_B_EV_PER_T * b / xi
fig, ax = plt.subplots(figsize=(8, 4.8))
ax.plot(b / b_star, levels / xi, "C0")
for sign in (1, -1):
    ax.plot(b / b_star, (x - 0.5) / 2 + sign * np.sqrt(((x + 0.5) / 2) ** 2 + 0.5), "C1--", lw=1)
ax.axvline(1, color="gray", ls=":")
ax.set(xlabel="B / B*", ylabel="E / ξ", title="2p in a magnetic field: anomalous Zeeman → Paschen–Back")
plt.show()
"""),
    ("md", r"""
## Stark effect and the polarizability of 1s

`aqm.hydrogen_z_matrix_element(2, 0, 2, 1)` is `⟨2s|z|2p₀⟩ = −3a₀`, the
element that splits `n = 2` linearly in an electric field (Exercise 5).
The ground state shifts only quadratically, `−½α_dℰ²`, with `α_d = 9/2`.
`aqm.polarizability_1s_pseudospectrum` computes `α_d` as a sum over the
`l = 1` eigenstates of a box of 30 `a₀`. The plot shows each state's
contribution against its energy, and the running sum: the bound `p`
states (negative energies) give most of it, but the box states that stand
in for the continuum supply the rest. A sum over bound states alone falls
short.
"""),
    ("code", r"""
z22 = aqm.hydrogen_z_matrix_element(2, 0, 2, 1)
field = 1e5                                                # V/m
stark_ghz = 3 * field * aqm.A0 / aqm.H_PLANCK * aqm.E_CHARGE / 1e9
print(f"<2s|z|2p0> = {z22:.6f} a0; linear Stark shift 3 e E a0 at 1e5 V/m = {stark_ghz:.4f} GHz")

alpha_d, e_k, contrib = aqm.polarizability_1s_pseudospectrum()
bound = e_k < 0
print(f"alpha_d = {alpha_d:.4f} a0^3 (exact 9/2); box states with E < 0 give {contrib[bound].sum():.4f}, "
      f"E > 0 give {contrib[~bound].sum():.4f}")

order = np.argsort(e_k)
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
axes[0].semilogy(e_k[bound], contrib[bound], "o", ms=4, label="E < 0 (bound p)")
axes[0].semilogy(e_k[~bound], contrib[~bound], ".", ms=3, label="E > 0 (box continuum)")
axes[0].set(xlabel="E_k (hartree)", ylabel="2|⟨1s|z|k⟩|²/(E_k − E_1s)", xlim=(-0.6, 5), ylim=(1e-6, 10), title="contributions to α_d")
axes[0].legend()
axes[1].plot(e_k[order], np.cumsum(contrib[order]), ".-", ms=3)
axes[1].axhline(4.5, color="gray", ls=":")
axes[1].axvline(0, color="gray", lw=0.6)
axes[1].set(xlim=(-0.6, 3), xlabel="E_k (hartree)", ylabel="running sum (a₀³)", title="α_d builds up to 9/2")
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## A hierarchy of splittings

The last cell lines up the scales of the chapter on one logarithmic axis,
all for hydrogen: Lyman-α (`¾ Ry`), the `2p` fine-structure splitting,
the 1s hyperfine splitting (`aqm.hydrogen_hyperfine_frequency`) and
Bethe's leading-order 2S Lamb shift (`aqm.lamb_shift_s_leading`, with the
Bethe logarithm 2.8118 of Exercise 8). The printout builds the 21 cm line
step by step: the bare formula from `g_p` and `α` (1421.160 MHz), the
reduced mass (1418.840 MHz), and the electron's anomalous moment
(1420.485 MHz), against the measured 1420.406 MHz.
"""),
    ("code", r"""
bare = aqm.hydrogen_hyperfine_frequency(1, reduced_mass=False, anomaly=False)
reduced = aqm.hydrogen_hyperfine_frequency(1, reduced_mass=True, anomaly=False)
full = aqm.hydrogen_hyperfine_frequency(1)
print(f"21 cm line: bare {bare / 1e6:.3f} MHz, reduced mass {reduced / 1e6:.3f} MHz, with a_e {full / 1e6:.3f} MHz; "
      f"wavelength {aqm.C_LIGHT / full * 100:.3f} cm")
lamb = aqm.lamb_shift_s_leading(2, 2.8118)
print(f"leading-order 2S Lamb shift: {lamb / 1e6:.1f} MHz")

scales = {"Lyman-α (¾ Ry)": 0.75 * aqm.RYDBERG_EV * to_ghz,
          "2p fine structure": split * to_ghz,
          "1s hyperfine (21 cm)": full / 1e9,
          "2S Lamb shift (Bethe)": lamb / 1e9}
fig, ax = plt.subplots(figsize=(8, 3.2))
ax.barh(list(scales)[::-1], list(scales.values())[::-1], color=["C3", "C2", "C1", "C0"])
ax.set_xscale("log")
ax.set(xlabel="frequency (GHz)", title="hydrogen: one gross, three fine scales")
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## Try this

- Exercise 1: compute the `n = 3` intervals `3p₁/₂–3p₃/₂` and
  `3d₃/₂–3d₅/₂` with `aqm.fine_structure_energy` and take their ratio.
- Run the Zeeman cell for a d level (`l = 2`). How many levels are there,
  and what are the weak- and strong-field slopes?
- Exercise 7: scale the measured 21 cm frequency by `1/n³` to predict the
  2s hyperfine line.
- Shrink the box of `aqm.polarizability_1s_pseudospectrum` to 15 `a₀`.
  Which contributions change, and why?
"""),
]
