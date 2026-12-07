import re, sys
parts = [open(f'part{i}.md').read() for i in (1, 2, 3, 4)]
text = "\n".join(p.rstrip("\n") + "\n" for p in parts)
fixes = [
 ("Chapter 5 built the machinery for correlation functions", "[Chapter 5](05-feynman-diagrams.md) built the machinery for correlation functions"),
 ("the quartic scalar theory of Chapter 5, whose single vertex", "the quartic scalar theory of [Chapter 5](05-feynman-diagrams.md#511-the-free-part-and-the-interaction), whose single vertex"),
 ("Chapters 9 and 10 apply the same formulas to QED.", "[Chapter 9](09-qed-tree-level.md) and [Chapter 10](10-compton-mott-bhabha.md) apply the same formulas to QED."),
 ("the length scale of the `e^{−mr}` tail met in Chapter 1.", "the length scale of the `e^{−mr}` tail met in [Chapter 1](01-why-fields.md#112-compton-wavelengths-and-cross-sections)."),
 ("A second proof differentiates a boost. Along `z` with rapidity `η`,", "A second proof differentiates a boost. Along `z` with rapidity `η` ([§1.2.2](01-why-fields.md#122-boosts-and-rapidity)),"),
 ("In the interaction picture of Chapter 5, `S` is the limit of the Dyson series,", "In the interaction picture of [Chapter 5](05-feynman-diagrams.md#512-the-dyson-series), `S` is the limit of the Dyson series,"),
 ("Chapter 11 computes loops in QED;", "[Chapter 11](11-running-alpha.md#111-where-loops-diverge) computes loops in QED;"),
 ("Chapter 5 computes correlation functions; the S-matrix", "[Chapter 5](05-feynman-diagrams.md#513-the-interacting-vacuum-and-the-gell-mannlow-formula) computes correlation functions; the S-matrix"),
 ("the denominator of the Gell-Mann–Low formula of Chapter 5.", "the denominator of the Gell-Mann–Low formula of [Chapter 5](05-feynman-diagrams.md#533-connected-diagrams-and-vacuum-bubbles)."),
 ("`e⁺e⁻ → μ⁺μ⁻` of Chapter 9, printed for scale", "`e⁺e⁻ → μ⁺μ⁻` of [Chapter 9](09-qed-tree-level.md#931-the-cross-section), printed for scale"),
 ("the shape of `e⁺e⁻ → μ⁺μ⁻` in Chapter 9,", "the shape of `e⁺e⁻ → μ⁺μ⁻` in [Chapter 9](09-qed-tree-level.md#931-the-cross-section),"),
 ("as Chapter 1 anticipated.", "as [Chapter 1](01-why-fields.md#112-compton-wavelengths-and-cross-sections) anticipated. With dimensionless couplings `g₁ = 2m₁g` and `g₂ = 2m₂g`, as for the Yukawa coupling of a scalar to fermions, it is the `−g²e^{−Mr}/(4πr)` quoted there."),
 ("the Gauss–Legendre routine of Chapter 1:", "the Gauss–Legendre routine of [§1.3.2](01-why-fields.md#132-causality-in-quantum-theory):"),
 ("`σ(e⁺e⁻ → μ⁺μ⁻) = 4πα²/(3s)` in Chapter 9.", "`σ(e⁺e⁻ → μ⁺μ⁻) = 4πα²/(3s)` in [Chapter 9](09-qed-tree-level.md#931-the-cross-section)."),
 ("as the zero-dimensional model of Chapter 5 showed", "as the zero-dimensional model of [Chapter 5](05-feynman-diagrams.md#542-factorial-growth-and-dysons-argument) showed"),
 ("Chapters 9 and 10 follow it with spinors and photons,", "[Chapter 9](09-qed-tree-level.md) and [Chapter 10](10-compton-mott-bhabha.md) follow it with spinors and photons,"),
 ("In quartic theory `M = −λ` in every channel; an exchange amplitude has a pole in each, as in Example 6.29.", "In quartic theory `M = −λ` in every channel; an exchange amplitude has a pole in each, as in Example 6.29, and [§10.4.2](10-compton-mott-bhabha.md#1042-the-squared-amplitude-and-crossing) obtains Bhabha scattering from `e⁺e⁻ → μ⁺μ⁻` by crossing."),
]
for a, b in fixes:
    if text.count(a) != 1:
        sys.exit(f"fix not found once: {a[:60]!r} ({text.count(a)})")
    text = text.replace(a, b)
out = open('/tmp/ch06.out').read().split('\n--- Exercise answers')[0]
blocks = {}
for chunk in out.split('\n--- Example ')[1:]:
    num = chunk.split(':', 1)[0]
    body = ('--- Example ' + chunk).rstrip('\n')
    blocks[num] = body
def sub(m):
    return "```text\n" + blocks[m.group(1)] + "\n```"
text, n = re.subn(r"@@OUT (6\.\d+)@@", sub, text)
print("substituted", n, "of", len(blocks))
open('/home/oskar/Projects/examples-wt/books-qft/quantum-field-theory/book/06-scattering.md', 'w').write(text)
open('06-scattering.md', 'w').write(text)
