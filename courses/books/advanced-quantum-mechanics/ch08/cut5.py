import re,glob
def wc(s): return len(re.findall(r"\w+", re.sub(r"</?[A-Za-z][A-Za-z0-9]*(?:\s[^<>]*)?>", " ", s)))
R=[
("""The kernel has units of inverse length, because `ψ(x_b) = ∫Kψ dx_a` must have the same units as `ψ`. `|K|²` is a probability per unit length of `x_b` per unit length of `x_a`, and is not normalizable in either variable, just as a delta function is not.""",
"""`K` has units of inverse length, since `∫Kψ dx_a` must have the units of `ψ`."""),
("""With `t = −iτ`, `e^{−iHt/ħ} = e^{−Hτ/ħ}`, which damps high energies; `H` is bounded below but not above, so only this direction gives a bounded operator for `τ > 0`. In the path integral the same choice makes the weight `e^{−S_E/ħ}` with `S_E ≥ 0` (for `V` bounded below), so the integrals converge.""",
"""`H` is bounded below but not above, so only `e^{−Hτ/ħ}` is bounded for `τ > 0`; in the path integral the same choice gives the weight `e^{−S_E/ħ}` with `S_E` bounded below, and the integrals converge."""),
("""so that times, imaginary times and inverse temperatures `β` are measured in `1/ω` and energies in `ħω`. One exercise uses SI.""","""so that times and inverse temperatures `β` are in `1/ω` and energies in `ħω`; one exercise uses SI."""),
("""The notebook `ch08-path-integrals.ipynb` draws the figures this text describes in words, and the program""","""The notebook `ch08-path-integrals.ipynb` draws the figures described here in words, and the program"""),
]
for p in sorted(glob.glob('part[1-4].md')):
    s=open(p).read(); b0=wc(s)
    for a,b in R:
        if a in s: s=s.replace(a,b)
    open(p,'w').write(s); print(p,b0,wc(s))
