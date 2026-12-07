import re, sys
p = sys.argv[1]
s = open(p).read()
F = {1:'01-density-operators.md',2:'02-time-reversal.md',3:'03-clebsch-gordan.md',4:'04-golden-rule.md',
     5:'05-geometric-phases.md',6:'06-scattering.md',7:'07-wkb.md',8:'08-path-integrals.md',
     9:'09-atomic-structure.md',10:'10-open-systems.md',11:'11-quantum-information.md',12:'12-dirac.md'}
def rep(old, new, count=1):
    global s
    n = s.count(old)
    assert n == count, (old, n)
    s = s.replace(old, new)

# --- content fixes ---
rep("`1.4 × 10¹⁰` years, 21.4 decades, to within 1.2 decades, and explains the\nGeiger–Nuttall law.",
    "`1.4 × 10¹⁰` years, 21.4 decades: five of them to within half a decade,\nwhile Po-210, with its closed shell of 126 neutrons, lives 1.6 decades\nlonger than predicted. It also explains the Geiger–Nuttall law.")
rep("extracts the latter to `2 × 10⁻⁵`.", "extracts the latter to `3 × 10⁻⁶`.")
rep("Chapter 10 derives why `T₂ ≤ 2T₁` for any qubit obeying a\nLindblad equation.",
    "Chapter 10 derives why `T₂ ≤ 2T₁` for a qubit relaxing through decay,\nexcitation and dephasing (a phase-covariant Lindblad equation).")
rep("the correction `1/(1 − 4V²/(δW))`\n  brings the prediction",
    "the correction `1/(1 − 4V²/(δB))`, with\n  `B = Nδ` the band width, brings the prediction")
rep("The remainder is recoil, QED and the\n  proton's finite size.",
    "The remainder is a sum of partly\n  cancelling pieces: the relativistic (Breit) correction, +79.9 ppm,\n  higher-order QED, recoil, and the proton's finite size and structure.")
rep("Sakurai and Napolitano divide by\n  `√(2J + 1)` of the ket, and Edmonds adds a phase and writes a 3j symbol.\n  Only quantities such as `|⟨…⟩|²` and energies compare across books.",
    "Sakurai and Napolitano divide by\n  `√(2J + 1)` of the ket; Edmonds writes a phase and a 3j symbol, which\n  defines the same reduced element as this book\n  ([§3.4.2](03-clebsch-gordan.md#342-reduced-matrix-elements-and-their-normalizations)).\n  Mixing conventions is safe only for quantities such as `|⟨…⟩|²` summed\n  into line strengths, and energies.")
rep("- **Model units `ħ = 1` or `ħ = m = 1`** in the model calculations of Chapters 4–7, 10 and 11 (in Chapter 6,\nlengths are in units of the range of the potential). With lengths\n  in a unit `a`, energies are in `ħ²/(ma²)` and times in `ma²/ħ`.",
    "- **Model units `ħ = 1` or `ħ = m = 1`** in the model calculations of\n  Chapters 2–7 and 10 (in Chapter 6, lengths are in units of the range of\n  the potential). With lengths in a unit `a`, energies are in `ħ²/(ma²)`\n  and times in `ma²/ħ`.")
rep("and `γ₅`.", "and `γ⁵`.")
rep("Chapter 5 is a leaf, although\nits phases have relatives in the Maslov phases of Chapters 7 and 8.",
    "Chapter 5 is nearly a leaf: only\nChapters 7 and 9 use it, lightly, and its phases have relatives in the\nMaslov phases of Chapters 7 and 8.")
rep("Chapter 9 quotes one result from Chapter 12,\nthat the Dirac equation gives `g_s = 2`, and can be read first with that\ntaken on trust.",
    "Chapter 9 quotes two results from Chapter 12,\n`g_s = 2` and the exact Dirac–Coulomb levels, and can be read first with\nboth taken on trust.")
old_table = """| 1 Density operators | (none) | 10, 11 |
| 2 Symmetries, time reversal | (none) | 3, (5), (9), (12) |
| 3 Clebsch–Gordan, Wigner–Eckart | 2 | 9, (4), (12) |
| 4 Golden rule | (3) | 5, 10, (6) |
| 5 Geometric phases | 4, (2) | (none) |
| 6 Scattering | (4) | (none) |
| 7 WKB | (none) | 8 |
| 8 Path integrals | 7 | (none) |
| 9 Atomic structure | 3, (2) | 12 |
| 10 Open systems | 1, 4 | (11) |
| 11 Quantum information | 1, (10) | (none) |
| 12 Dirac | 9, (2), (3) | (none) |"""
new_table = """| 1 Density operators | (none) | 10, 11, (2), (6) |
| 2 Symmetries, time reversal | (1) | 3, (5), (6), (8), (9), (12) |
| 3 Clebsch–Gordan, Wigner–Eckart | 2 | 9, (4), (6), (12) |
| 4 Golden rule | (3) | 5, 10, (6), (9) |
| 5 Geometric phases | 4, (2) | (7), (9) |
| 6 Scattering | (1), (2), (3), (4) | (none) |
| 7 WKB | (5) | 8 |
| 8 Path integrals | 7, (2) | (none) |
| 9 Atomic structure | 3, (2), (4), (5) | 12 |
| 10 Open systems | 1, 4 | (11) |
| 11 Quantum information | 1, (10) | (12) |
| 12 Dirac | 9, (2), (3), (11) | (none) |"""
rep(old_table, new_table)

# --- links (A-26) ---
# unwrap "Chapter\nN" and "Chapter\n  N"
rep("against which Chapter\n4 measures", "against which Chapter 4\nmeasures")
rep("in Chapter\n7 returns", "in Chapter 7\nreturns")
rep("(also `X, Y, Z` in Chapter\n  11),", "(also `X, Y, Z` in\n  Chapter 11),")
# protect sister-book references
PROT = {"the integrators (Chapter 3)": "@@P1@@", "Shannon entropy (Chapter 9)": "@@P2@@"}
for k, v in PROT.items(): rep(k, v)
# split code fences
parts = re.split(r'(```.*?```)', s, flags=re.S)
def link_plural(m):
    seq = m.group(1)
    return "Chapters " + re.sub(r'\d+', lambda n: f"[{n.group(0)}]({F[int(n.group(0))]})", seq)
for i in range(0, len(parts), 2):
    t = parts[i]
    t = re.sub(r'(?<!\[)Chapters ((?:\d+(?:–| and |, | or | with ))*\d+)', link_plural, t)
    t = re.sub(r'(?<![\[\w])Chapter (\d+)\b(?!\]|\(|\.md)', lambda m: f"[Chapter {m.group(1)}]({F[int(m.group(1))]})", t)
    parts[i] = t
s = ''.join(parts)
for k, v in PROT.items(): s = s.replace(v, k)
# the T2 link to the exact section
rep("[Chapter 10](10-open-systems.md) derives why `T₂ ≤ 2T₁`",
    "[Chapter 10](10-open-systems.md#1031-relaxation-and-dephasing-of-a-qubit) derives why `T₂ ≤ 2T₁`")
open(p, 'w').write(s)
