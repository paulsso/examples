SLUG = "feynman-diagrams"
TITLE = "Interacting Fields, Wick's Theorem and Feynman Diagrams"
ANCHOR = "chapter-5--interacting-fields-wicks-theorem-and-feynman-diagrams"
INTRO = """
Feynman diagrams are a way of counting Wick contractions. This notebook lets
the module enumerate every contraction of a φ⁴ correlator, group them into
diagrams and read off the symmetry factors, and then draws the diagrams.
In zero dimensions the whole perturbation series is a single integral, so
you can watch the series approach the exact answer, stall at its smallest
term and then run away: the series is asymptotic.
"""

# sections merged into notebook cells (body cells stay within 4-8)
GROUPS = [[0, 1], [2], [3, 4]]

CELLS = [
("md", """
## Counting contractions

`qft.phi4_wick_diagrams(n, E)` enumerates all `(4n + E − 1)!!` Wick contractions
of `⟨φ(x₁)…φ(x_E)(φ⁴)ⁿ⟩`, groups those that give the same graph, and returns
each diagram's weight `1/S = count/(4!ⁿ n!)`. The table lists them: the
figure-eight bubble has `1/S = 1/8`, the tadpole correction to the propagator
`1/2`, and the sunset `1/6`. At each order the vacuum weights add up to `|c_n|`,
the coefficient of the zero-dimensional series below.
"""),
("code", """
from fractions import Fraction
for n, e in ((1, 0), (2, 0), (1, 2), (2, 2), (3, 0)):
    diagrams = qft.phi4_wick_diagrams(n, e)
    total = sum(d["count"] for d in diagrams)
    print(f"n = {n}, E = {e}: {total} contractions -> {len(diagrams)} diagrams")
    for d in diagrams:
        kind = "connected" if d["connected"] else "disconnected"
        print(f"    1/S = {str(d['weight']):>6s}  {kind:12s} " + " ".join(f"{a}-{b}" for a, b in d["edges"]))
    if e == 0:
        print(f"    sum of 1/S = {sum(d['weight'] for d in diagrams)},  |c_{n}| = {abs(qft.phi4_zero_dim_coefficient(n))}")
"""),
("md", """
The connected diagrams, drawn from the module's edge lists (`e` are external
points, `v` vertices; a line from a vertex to itself is a loop). The weights
of the four connected three-vertex vacuum diagrams add up to `11/96`, the
`λ³` coefficient of `ln Z`.
"""),
("code", """
def draw(ax, edges, title):
    nodes = sorted({p for e in edges for p in e})
    ext = [p for p in nodes if p[0] == "e"]
    vert = [p for p in nodes if p[0] == "v"]
    pos = {}
    if ext:
        for i, p in enumerate(ext):
            pos[p] = (-1.5 if i == 0 else 1.5, 0.0)
        side = {p: [] for p in vert}               # x of the externals each vertex touches
        for a, b in edges:
            if a[0] == "e" and b[0] == "v":
                side[b].append(0.4 * pos[a][0])
        floating = 0
        for p in vert:
            if side[p]:
                pos[p] = (float(np.mean(side[p])), 0.0)
            else:
                floating += 1
                pos[p] = (0.0, 0.8 * floating)
    else:
        for i, p in enumerate(vert):
            ang = np.pi / 2 + 2 * np.pi * i / len(vert)
            pos[p] = (0.7 * np.cos(ang), 0.7 * np.sin(ang)) if len(vert) > 1 else (0.0, 0.0)
    centre = np.mean([pos[p] for p in vert], axis=0)
    multiplicity = {}
    for a, b in edges:
        multiplicity[(a, b)] = multiplicity.get((a, b), 0) + 1
    for (a, b), k in multiplicity.items():
        pa = np.array(pos[a])
        if a == b:                                  # k self-loops at one vertex
            out = pa - centre
            base = np.arctan2(out[1], out[0]) if np.linalg.norm(out) > 1e-9 else np.pi / 2
            spread = 1.2 if np.linalg.norm(out) > 1e-9 else np.pi
            for j in range(k):
                ang = base + (j - (k - 1) / 2) * spread
                c = pa + 0.3 * np.array([np.cos(ang), np.sin(ang)])
                ax.add_patch(plt.Circle(c, 0.3, fill=False, color="C0", lw=1.5))
            continue
        pb = np.array(pos[b])
        normal = np.array([-(pb - pa)[1], (pb - pa)[0]])
        normal /= np.linalg.norm(normal)
        for j in range(k):
            bend = (j - (k - 1) / 2) * 0.35
            s = np.linspace(0, 1, 40)[:, None]
            ctrl = (pa + pb) / 2 + bend * normal * 2
            curve = (1 - s)**2 * pa + 2 * s * (1 - s) * ctrl + s**2 * pb
            ax.plot(curve[:, 0], curve[:, 1], color="C0", lw=1.5)
    for p in vert:
        ax.plot(*pos[p], "ko", ms=6)
    for p in ext:
        ax.plot(*pos[p], "s", color="C3", ms=6)
    ax.set_title(title, fontsize=10)
    ax.set_aspect("equal")
    ax.set_xlim(-1.8, 1.8)
    ax.set_ylim(-1.5, 1.5)
    ax.axis("off")

panels = [(n, e, d) for n, e in ((1, 0), (2, 0), (1, 2), (2, 2), (3, 0))
          for d in qft.phi4_wick_diagrams(n, e) if d["connected"]]
fig, axes = plt.subplots(3, 4, figsize=(13, 8))
for ax, (n, e, d) in zip(axes.flat, panels):
    draw(ax, d["edges"], f"n = {n}, E = {e}:  1/S = {d['weight']}")
for ax in axes.flat[len(panels):]:
    ax.axis("off")
plt.tight_layout()
plt.show()
w3 = sum(d["weight"] for d in qft.phi4_wick_diagrams(3, 0) if d["connected"])
print("connected three-vertex vacuum diagrams: sum of 1/S =", w3)
"""),
("md", """
## Zero-dimensional φ⁴: coefficients that grow like n!

`Z(λ) = ∫dx e^{−x²/2 − λx⁴/4!}/√(2π) = Σ c_n λⁿ`, with
`c_n = (−1)ⁿ(4n − 1)!!/(4!ⁿ n!)` (`qft.phi4_zero_dim_coefficient`, exact
fractions). The first few are `1, −1/8, 35/384, −385/3072`. By Stirling
`|c_n| ≈ (2/3)ⁿ n!/(√2 π n)`: factorial growth, so the radius of convergence
is zero.
"""),
("code", """
from math import factorial
ns = np.arange(1, 31)
c = np.array([abs(float(qft.phi4_zero_dim_coefficient(k))) for k in ns])
estimate = np.array([(2 / 3)**k * factorial(int(k)) / (np.sqrt(2) * np.pi * k) for k in ns])
print("c_0..c_3 =", [str(qft.phi4_zero_dim_coefficient(k)) for k in range(4)])
fig, ax = plt.subplots(figsize=(6.5, 4))
ax.semilogy(ns, c, "o", label="|c_n| (exact)")
ax.semilogy(ns, estimate, "k-", lw=0.8, label="(2/3)ⁿ n!/(√2 π n)")
ax.set(xlabel="order n", ylabel="|c_n|", title="the coefficients count diagrams")
ax.legend()
plt.show()
print("|c_n| / estimate at n = 10, 20, 30:", np.round(c[[9, 19, 29]] / estimate[[9, 19, 29]], 4))
"""),
("md", """
## Optimal truncation

The terms `|c_n|λⁿ` shrink until `n* ≈ 3/(2λ)` and then grow. The error of the
partial sums `S_N` (`qft.phi4_zero_dim_partial_sums`) against the exact `Z`
(`qft.phi4_zero_dim_partition_bessel`, checked against quadrature) falls until
`N ≈ n*` and then climbs. At `λ = 0.1` the best truncation is at `n* = 15`, with
an error of `2 × 10⁻⁸`; `qft.phi4_optimal_truncation` finds the smallest term.
"""),
("code", """
fig, ax = plt.subplots(figsize=(7, 4.5))
for lam in (0.05, 0.1, 0.2, 0.5):
    exact = float(qft.phi4_zero_dim_partition_bessel(lam))
    assert abs(exact - float(qft.phi4_zero_dim_partition(lam))) < 1e-12
    sums = qft.phi4_zero_dim_partial_sums(lam, 45)
    n_star, smallest, best = qft.phi4_optimal_truncation(lam)
    line, = ax.semilogy(np.arange(46), np.abs(sums - exact), ".-", label=f"λ = {lam}, n* = {n_star}")
    ax.axvline(n_star, color=line.get_color(), lw=0.8, ls=":")
    print(f"lam = {lam}: Z = {exact:.10f}, n* = {n_star}, smallest term {smallest:.3e}, "
          f"error of S_(n*-1) {abs(best - exact):.2e}")
ax.set(xlabel="order N of the partial sum", ylabel="|S_N − Z|", ylim=(1e-16, 1e2),
       title="an asymptotic series: better, then worse")
ax.legend()
plt.show()
"""),
("md", """
The same story as a function of the coupling. Low orders are excellent at small
`λ`, but at `λ = 1`, where `Z = 0.919` is perfectly finite, the best the series
can do is its first-order term, off by 0.044 (4.8 %).
"""),
("code", """
lams = np.linspace(0.001, 1.5, 200)
z = qft.phi4_zero_dim_partition_bessel(lams)
fig, ax = plt.subplots(figsize=(6.5, 4))
ax.plot(lams, z, "k", lw=2, label="exact Z(λ)")
for order in (1, 2, 3, 5):
    ax.plot(lams, [qft.phi4_zero_dim_partial_sums(l, order)[-1] for l in lams], label=f"S_{order}")
ax.set(xlabel="λ", ylabel="Z", ylim=(0.6, 1.2), title="truncated series vs the exact integral")
ax.legend()
plt.show()
"""),
("md", """
## Try this

- Count the contractions for the four-point function at order `λ²`:
  `qft.phi4_wick_diagrams(2, 4)` should report `11!! = 10395`.
- Check that `ln Z` keeps only connected diagrams: compare the `λ²` coefficient
  `c₂ − c₁²/2` with the connected `n = 2` vacuum weights.
- Push `λ` to 2 in the optimal-truncation cell. What is `n*`, and how good is
  the best partial sum?
- Change `draw` to place external points on a circle and draw the `n = 2`,
  `E = 4` diagrams.
"""),
]
