SLUG = "cfar-clutter"
TITLE = "CFAR Detection and Clutter"
ANCHOR = "chapter-9--cfar-detection-and-clutter"
INTRO = r"""
A threshold must follow the background, which changes from cell to cell.
This notebook runs a fixed threshold, a cell-averaging CFAR and an
ordered-statistic CFAR over a simulated range line with a clutter edge and
neighbouring targets. It plots the CFAR loss against the number of
reference cells and the detection curves that show one target masking
another, and compares the tails of Rayleigh, Weibull and K-distributed
clutter with seeded samples. The last cell lets you retune the detector.
"""

CELLS = [
    ("md", r"""
## A CFAR detector on a clutter scene

A line of 2000 square-law cells: thermal noise of power 1 up to cell 1200,
then Rayleigh clutter 13 dB stronger. Five targets of 20 dB (re the noise)
sit at cells 300, 600 and 606 (two neighbours), 1194 (just before the
clutter edge) and, at 30 dB, at 1500 in the clutter. The fixed threshold
is `ln 10⁶` times the noise power, right for `P_fa = 10⁻⁶` in the clear
region and hopeless in the clutter. `radar.cfar_threshold` slides a window
of 8 + 8 reference cells and 2 + 2 guard cells along the line. CA-CFAR
uses `α = radar.ca_cfar_alpha(16, 1e-6)` = 21.94 (13.41 dB) times the
mean; OS-CFAR uses the 12th smallest cell with `radar.os_cfar_alpha`,
20.95 (13.21 dB). Watch the two neighbours and the target at the edge:
CA-CFAR's average is inflated by the other target or by the clutter, while
the ordered statistic barely moves.
"""),
    ("code", r"""
rng = np.random.default_rng(9)
n_cells, edge = 2000, 1200
background = np.where(np.arange(n_cells) < edge, 1.0, radar.from_db10(13.0))
x = background * np.abs(radar.complex_noise(n_cells, 1.0, rng)) ** 2
targets = {300: 20.0, 600: 20.0, 606: 20.0, 1194: 20.0, 1500: 30.0}
for cell, snr_db in targets.items():
    x[cell] = np.abs(np.sqrt(radar.from_db10(snr_db)) + np.sqrt(background[cell]) * radar.complex_noise(1, 1.0, rng)[0]) ** 2


def run_cfar(x, n_ref=16, n_guard=2, k=12, pfa=1e-6):
    thr = {
        "fixed": np.full(len(x), np.log(1 / pfa)),
        "CA-CFAR": radar.cfar_threshold(x, n_ref, n_guard, radar.ca_cfar_alpha(n_ref, pfa)),
        f"OS-CFAR (k = {k})": radar.cfar_threshold(x, n_ref, n_guard, radar.os_cfar_alpha(n_ref, k, pfa), k=k),
    }
    hits = {name: np.flatnonzero(np.nan_to_num(x > t, nan=False)) for name, t in thr.items()}
    return thr, hits


thr, hits = run_cfar(x)
fig, axes = plt.subplots(2, 1, figsize=(12, 7))
for ax, lim in zip(axes, [(0, n_cells), (560, 650)]):
    ax.plot(radar.db10(x), color="0.6", lw=0.7, label="|x|² (dB re noise)")
    for i, (name, t) in enumerate(thr.items()):
        ax.plot(radar.db10(t), color=f"C{i}", lw=1.5, label=name)
        ax.plot(hits[name], radar.db10(x[hits[name]]) + 1.5 + 1.5 * i, "v", color=f"C{i}", ms=6)
    ax.set(xlim=lim, ylim=(-20, 40), xlabel="range cell", ylabel="dB")
axes[0].set_title("fixed threshold vs CA- and OS-CFAR (triangles: detections)")
axes[1].set_title("zoom: two targets six cells apart")
axes[0].legend(loc="upper left", ncol=4, fontsize=9)
plt.tight_layout()
plt.show()

for name, h in hits.items():
    real = [c for c in targets if c in h]
    print(f"{name:16s}: {len(h):4d} crossings, targets found {real}, false alarms {len(h) - len(real)}")
print(f"alpha CA = {float(radar.ca_cfar_alpha(16, 1e-6)):.4f} ({float(radar.db10(radar.ca_cfar_alpha(16, 1e-6))):.2f} dB), "
      f"OS = {radar.os_cfar_alpha(16, 12, 1e-6):.4f} ({float(radar.db10(radar.os_cfar_alpha(16, 12, 1e-6))):.2f} dB)")
"""),
    ("md", r"""
## CFAR loss and masking

Left: the CFAR loss of `radar.ca_cfar_loss_db(N, 1e-6, 0.9)`, the extra
mean SNR a Swerling 1 target needs behind an `N`-cell CA-CFAR compared with
a known noise level: 9.45 dB for 4 cells, 2.01 dB for 16, 0.48 dB for 64.
Doubling `N` roughly halves it. Right: `P_d` against mean SNR for a
Swerling 1 target. With a second 25 dB target in the reference window
(`interferer_snr`), CA-CFAR drops from 0.9333 to 0.3953 at 25 dB, while
OS-CFAR (`radar.os_cfar_pd_swerling1`, `k = 12`) keeps about 0.91. The
price of OS-CFAR is a slightly larger loss in clean noise, 2.93 dB against
2.01 dB.
"""),
    ("code", r"""
pfa, pd = 1e-6, 0.9
nn = np.arange(4, 65)
fig, axes = plt.subplots(1, 2, figsize=(12, 4.3))
axes[0].plot(nn, radar.ca_cfar_loss_db(nn, pfa, pd), lw=2)
for n in (4, 8, 16, 32, 64):
    axes[0].plot(n, float(radar.ca_cfar_loss_db(n, pfa, pd)), "o", color="C3")
axes[0].set(xlabel="reference cells N", ylabel="CFAR loss (dB)", title="CA-CFAR loss, Swerling 1, P_d = 0.9, P_fa = 1e-6")

s_db = np.linspace(5, 40, 351)
s = radar.from_db10(s_db)
a16 = radar.ca_cfar_alpha(16, pfa)
a_os = radar.os_cfar_alpha(16, 12, pfa)
axes[1].plot(s_db, pfa ** (1 / (1 + s)), "k--", lw=1, label="known noise")
axes[1].plot(s_db, radar.ca_cfar_pd_swerling1(s, a16, 16), color="C0", lw=2, label="CA-CFAR, N = 16")
axes[1].plot(s_db, radar.ca_cfar_pd_swerling1(s, a16, 16, radar.from_db10(25.0)), color="C0", ls=":", lw=2,
             label="CA-CFAR, 25 dB interferer")
axes[1].plot(s_db, radar.os_cfar_pd_swerling1(s, a_os, 16, 12), color="C1", lw=2, label="OS-CFAR, k = 12")
axes[1].axvline(25, color="0.6", lw=0.8)
axes[1].set(xlabel="mean SNR (dB)", ylabel="P_d", title="Swerling 1 target, P_fa = 1e-6")
axes[1].legend(loc="lower right")
for ax in axes:
    ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()

for n in (4, 8, 16, 32, 64):
    print(f"N = {n:2d}: required {float(radar.db10(radar.cfar_swerling1_required_snr(pfa, pd, n))):5.2f} dB, "
          f"loss {float(radar.ca_cfar_loss_db(n, pfa, pd)):.2f} dB")
s25 = radar.from_db10(25.0)
print(f"at 25 dB: CA alone {float(radar.ca_cfar_pd_swerling1(s25, a16, 16)):.4f}, with interferer "
      f"{float(radar.ca_cfar_pd_swerling1(s25, a16, 16, s25)):.4f}; OS alone {float(radar.os_cfar_pd_swerling1(s25, a_os, 16, 12)):.4f}")
"""),
    ("md", r"""
## Heavy-tailed clutter

High-resolution sea clutter is not Rayleigh. The curves are the
probability that the square-law output exceeds `t` times its mean:
`exp(−t)` for Rayleigh, the Weibull tail for shape `c = 1`, and
`radar.k_clutter_exceedance` for K clutter of shape `ν = 1` and `ν = ½`.
The dots are 400,000 seeded samples from `radar.weibull_clutter` and
`radar.k_clutter`. For `P_fa = 10⁻⁶` the threshold must sit at 11.40 dB
above the mean in Rayleigh clutter, 19.80 dB in Weibull `c = 1` and
17.75 dB in K `ν = 1` clutter (`radar.weibull_threshold_ratio`,
`radar.k_clutter_threshold_ratio`). The Weibull `c = 1` and K `ν = ½`
tails coincide (Exercise 4).
"""),
    ("code", r"""
from scipy.special import gamma as gamma_fn

rng = np.random.default_rng(11)
t = np.logspace(-1, np.log10(120), 400)
n_s = 400_000
curves = {
    "Rayleigh": (np.exp(-t), np.abs(radar.complex_noise(n_s, 1.0, rng)) ** 2),
    "Weibull c = 1": (np.exp(-np.sqrt(t * gamma_fn(1 + 2 / 1.0))), np.abs(radar.weibull_clutter(1.0, n_s, rng)) ** 2),
    "K, ν = 1": (radar.k_clutter_exceedance(t, 1.0), np.abs(radar.k_clutter(1.0, n_s, rng)) ** 2),
    "K, ν = 0.5": (radar.k_clutter_exceedance(t, 0.5), np.abs(radar.k_clutter(0.5, n_s, rng)) ** 2),
}
fig, ax = plt.subplots(figsize=(9, 4.8))
grid = np.logspace(-1, 2, 25)
for i, (name, (tail, samples)) in enumerate(curves.items()):
    ax.loglog(t, tail, color=f"C{i}", lw=2, ls="--" if "0.5" in name else "-", label=name)
    emp = np.array([np.mean(samples > g) for g in grid])
    ok = emp > 0
    ax.loglog(grid[ok], emp[ok], "o", color=f"C{i}", ms=4)
ax.axhline(1e-6, color="0.5", ls=":", lw=1)
ax.set(xlabel="threshold / mean power", ylabel="P(|x|² > t)", ylim=(1e-8, 1.5), title="clutter tails (dots: samples)")
ax.legend(loc="lower left")
ax.grid(alpha=0.3, which="both")
plt.tight_layout()
plt.show()

print(f"P_fa = 1e-6 thresholds: Rayleigh {float(radar.db10(radar.weibull_threshold_ratio(1e-6, 2.0))):.2f} dB, "
      f"Weibull c = 1 {float(radar.db10(radar.weibull_threshold_ratio(1e-6, 1.0))):.2f} dB, "
      f"K nu = 1 {float(radar.db10(radar.k_clutter_threshold_ratio(1e-6, 1.0))):.2f} dB, "
      f"K nu = 1/2 {float(radar.db10(radar.k_clutter_threshold_ratio(1e-6, 0.5))):.2f} dB")
"""),
    ("md", r"""
## Try this

Rerun the scene with other settings: fewer reference cells (`n_ref = 4`
and watch the threshold jump around), no guard cells (the target leaks
into its own reference window), a smaller or larger `k`, or a higher
`P_fa` so that false alarms appear. Replace the clutter by K clutter
(`radar.k_clutter`) and see the CA-CFAR's false alarms come back.
"""),
    ("code", r"""
settings = dict(n_ref=8, n_guard=1, k=6, pfa=1e-4)
thr2, hits2 = run_cfar(x, **settings)
plt.figure(figsize=(12, 3.5))
plt.plot(radar.db10(x), color="0.6", lw=0.7)
for i, (name, t) in enumerate(thr2.items()):
    plt.plot(radar.db10(t), color=f"C{i}", lw=1.2, label=name)
plt.ylim(-20, 40)
plt.xlabel("range cell")
plt.ylabel("dB")
plt.title(str(settings))
plt.legend(loc="upper left", ncol=3)
plt.show()
for name, h in hits2.items():
    real = [c for c in targets if c in h]
    print(f"{name:16s}: targets found {real}, false alarms {len(h) - len(real)}")
"""),
]
