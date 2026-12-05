SLUG = "clebsch-gordan"
TITLE = "Adding Angular Momenta: Clebsch–Gordan and Wigner–Eckart"
ANCHOR = "chapter-3--adding-angular-momenta-clebschgordan-and-wignereckart"
INTRO = r"""
Clebsch–Gordan tables are the output of one diagonalization. This notebook
draws them as matrices, checks the convention traps of the chapter, reduces
every matrix element of `L` on `(l = 1) ⊗ (s = ½)` to one number per block
(the Wigner–Eckart theorem, with Exercise 7 on the side), and turns the
Landé factors into a weak-field Zeeman pattern, with the true electron
`g_s` of Exercise 6. Everything is built by `aqm.coupled_basis` and its
companions.
"""

CELLS = [
    ("md", r"""
## The Clebsch–Gordan matrix

`aqm.coupled_basis(j1, j2)` returns a real orthogonal matrix: column `k` is
the coupled state `|J M⟩` written in the product basis `|m₁⟩|m₂⟩`. Below
are the tables for `1 ⊗ ½` and `1 ⊗ 1`. Most entries vanish: a column
`|J M⟩` has weight only on the product states with `m₁ + m₂ = M`. The
printout repeats the chapter's selected values, including
`⟨1 1; 1 −1|0 0⟩ = 1/√3 = 0.577350`, and the sign flip when the order of
coupling is reversed.
"""),
    ("code", r"""
def product_labels(j1, j2):
    m1 = j1 - np.arange(int(round(2 * j1)) + 1)
    m2 = j2 - np.arange(int(round(2 * j2)) + 1)
    return [f"{a:+g},{b:+g}" for a in m1 for b in m2]

fig, axes = plt.subplots(1, 2, figsize=(12, 5))
for ax, (j1, j2) in zip(axes, [(1, 0.5), (1, 1)]):
    c, labels = aqm.coupled_basis(j1, j2)
    print(f"{j1} x {j2}: max |C^T C - I| = {np.max(np.abs(c.T @ c - np.eye(len(labels)))):.1e}")
    im = ax.imshow(c, cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(len(labels)), [f"{J:g},{M:+g}" for J, M in labels], rotation=90, fontsize=8)
    ax.set_yticks(range(len(labels)), product_labels(j1, j2), fontsize=8)
    ax.set(xlabel="coupled |J, M⟩", ylabel="product |m₁, m₂⟩", title=f"CG matrix for {j1} ⊗ {j2}")
fig.colorbar(im, ax=axes, shrink=0.8)
plt.show()

for args in [(1, 1, 1, -1, 0, 0), (1, 0, 1, 0, 0, 0), (0.5, 0.5, 0.5, -0.5, 1, 0), (1, 0, 0.5, 0.5, 1.5, 0.5)]:
    print(f"<{args[0]:g} {args[1]:g}; {args[2]:g} {args[3]:g}|{args[4]:g} {args[5]:g}> = {aqm.clebsch_gordan(*args):+.6f}")
print(f"order of coupling: <1 1; 1/2 -1/2|1/2 1/2> = {aqm.clebsch_gordan(1, 1, 0.5, -0.5, 0.5, 0.5):+.6f}, "
      f"<1/2 -1/2; 1 1|1/2 1/2> = {aqm.clebsch_gordan(0.5, -0.5, 1, 1, 0.5, 0.5):+.6f}")
terms = [aqm.wigner_3j(1, 1, 1, m, -m, 0) ** 2 for m in (1, 0, -1)]
print(f"Exercise 4: (1 1 1; 1 -1 0) = {aqm.wigner_3j(1, 1, 1, 1, -1, 0):.6f}, sum of squares over m1 = {sum(terms):.6f}")
"""),
    ("md", r"""
## Wigner–Eckart: one number per block

On `(l = 1) ⊗ (s = ½)`, `L` acts on the first factor, so it is a vector
operator with respect to `J = L + S`. The cell writes its spherical
components (`aqm.spherical_components`) in the coupled basis and divides
every non-zero `⟨J′M′|L_q|JM⟩` by `⟨J M; 1 q|J′ M′⟩/√(2J′+1)`. Each
`(J′, J)` block collapses to one value, the reduced matrix element, plotted
as a function of the element's index. The dashed lines are the projection
theorem's values for the diagonal blocks. The last line answers
Exercise 7 from the matrices.
"""),
    ("code", r"""
lx, ly, lz = (aqm.kron(m, np.eye(2)) for m in aqm.angular_momentum_matrices(1))
c, labels = aqm.coupled_basis(1, 0.5)
L_q = {q: c.T @ op @ c for q, op in aqm.spherical_components(lx, ly, lz).items()}

blocks, forbidden = {}, 0.0
for q, mat in L_q.items():
    for row, (Jp, Mp) in enumerate(labels):
        for col, (J, M) in enumerate(labels):
            cg = aqm.clebsch_gordan(J, M, 1, q, Jp, Mp)
            if abs(cg) > 1e-12:
                blocks.setdefault((Jp, J), []).append(mat[row, col] * np.sqrt(2 * Jp + 1) / cg)
            else:
                forbidden = max(forbidden, abs(mat[row, col]))
print(f"largest element that the CG coefficients forbid: {forbidden:.1e}")
fig, ax = plt.subplots(figsize=(8, 4.2))
for (Jp, J), vals in blocks.items():
    vals = np.real(vals)
    print(f"<{Jp:g}||L||{J:g}> = {vals.mean():+.6f} from {len(vals)} elements, spread {np.ptp(vals):.1e}")
    ax.plot(vals, "o", label=f"⟨{Jp:g}‖L‖{J:g}⟩")
for J, ldotj in [(1.5, 0.5 * (1.5 * 2.5 + 2 - 0.75)), (0.5, 0.5 * (0.75 + 2 - 0.75))]:
    ax.axhline(ldotj / (J * (J + 1)) * np.sqrt(J * (J + 1) * (2 * J + 1)), color="gray", ls="--", lw=0.8)
ax.set(xlabel="matrix element (any M, M′, q)", ylabel="element × √(2J′+1) / CG",
       title="Wigner–Eckart: every block is one number")
ax.legend(ncols=2)
plt.show()

def element(Jp, Mp, q, J, M):
    return L_q[q][labels.index((Jp, Mp)), labels.index((J, M))].real
ratio = element(1.5, -0.5, -1, 1.5, 0.5) / element(1.5, 1.5, 1, 1.5, 0.5)
cg_ratio = aqm.clebsch_gordan(1.5, 0.5, 1, -1, 1.5, -0.5) / aqm.clebsch_gordan(1.5, 0.5, 1, 1, 1.5, 1.5)
print(f"Exercise 7: ratio from the L matrices {ratio:+.6f}, from the CG coefficients {cg_ratio:+.6f}")
"""),
    ("md", r"""
## Landé factors and the anomalous Zeeman pattern

Inside a multiplet, `L + 2S` acts like `g_J J`. The cell first checks this
by projecting `L_z + 2S_z` onto the `J = 3/2` block of `1 ⊗ ½`. It then
draws the weak-field shifts `g_J m_J (μ_B/h) B` of `²S₁/₂`, `²P₁/₂` and
`²P₃/₂` in GHz (`aqm.lande_g_factor`, `aqm.bohr_magneton_frequency`). The
slopes are `g_J m_J`: ±1/3 for `²P₁/₂` and ±2/3, ±2 for `²P₃/₂`, the
pattern Chapter 9 meets again. The printout is Exercise 6: the `m_J = 3/2` shift at 1 T with
`g_s = 2` and with the measured `g_s`.
"""),
    ("code", r"""
sx, sy, sz = (aqm.kron(np.eye(3), m) for m in aqm.angular_momentum_matrices(0.5))
mu_c = c.T @ (lz + 2 * sz) @ c
jz_c = c.T @ (lz + sz) @ c
top = [k for k, (J, M) in enumerate(labels) if J == 1.5]
g_num = np.trace(mu_c[np.ix_(top, top)] @ jz_c[np.ix_(top, top)]).real / np.trace(jz_c[np.ix_(top, top)] @ jz_c[np.ix_(top, top)]).real
print(f"2P_3/2: projected L_z + 2 S_z = g J_z with g = {g_num:.6f}; formula {aqm.lande_g_factor(1.5, 1, 0.5):.6f}")

mu_b = aqm.bohr_magneton_frequency() / 1e9          # GHz per tesla
print(f"mu_B/h = {mu_b:.6f} GHz/T")
for g_s in (2.0, 2.0023193):
    g = aqm.lande_g_factor(1.5, 1, 0.5, g_s=g_s)
    print(f"Exercise 6, g_s = {g_s}: g_J(2P_3/2) = {g:.7f}, m_J = 3/2 shift at 1 T = {g * 1.5 * mu_b:.4f} GHz")

b = np.linspace(0, 1, 11)
fig, ax = plt.subplots(figsize=(7.5, 4.6))
for (name, J, l), color in zip([("²S₁/₂", 0.5, 0), ("²P₁/₂", 0.5, 1), ("²P₃/₂", 1.5, 1)], ["C0", "C1", "C2"]):
    g = aqm.lande_g_factor(J, l, 0.5)
    for k, m in enumerate(np.arange(-J, J + 1)):
        ax.plot(b, g * m * mu_b * b, color=color, label=f"{name}, g_J = {g:.4g}" if k == 0 else None)
ax.set(xlabel="B (T)", ylabel="shift (GHz)", title="weak-field Zeeman shifts g_J m_J μ_B B")
ax.legend()
plt.show()
"""),
    ("md", r"""
## Try this

- Exercise 2: print the columns of `aqm.coupled_basis(1, 0.5)` for
  `|3/2, ½⟩` and `|½, ½⟩` and read off the uncoupled expansion.
- Compare `aqm.coupled_basis(0.5, 1)` with `aqm.coupled_basis(1, 0.5)`:
  which columns change sign, and does `(−1)^{j₁+j₂−J}` predict it?
- Repeat the Wigner–Eckart cell with `S` instead of `L`, or on
  `(l = 2) ⊗ (s = ½)`. Which blocks change, and which reduced elements stay
  zero?
- Check the 3j orthogonality relation
  `Σ_{m₁m₂} (j₁ j₂ j₃; m₁ m₂ m₃)(j₁ j₂ j₃′; m₁ m₂ m₃) = δ_{j₃j₃′}/(2j₃+1)` for
  `j₁ = 3/2`, `j₂ = 2` with `aqm.wigner_3j`.
"""),
]
