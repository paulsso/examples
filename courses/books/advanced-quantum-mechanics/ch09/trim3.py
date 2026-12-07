import sys
p = sys.argv[1]
L = open(p).read().split('\n')
new = {
"After this chapter you will": "After this chapter you will be able to compute each correction as an expectation value in the right basis, say why that basis is right, and judge when a perturbative formula holds and when you must diagonalize. The chapter builds on the first course's hydrogen atom and perturbation theory (the quantum mechanics book, Chapters 10 and 11) and on this book's Chapter 3, whose coupled basis and projection theorem it puts to work. Chapter 12 derives the fine structure and `g = 2` from the Dirac equation.",
"`(Zα)² = 5.325": "`(Zα)² = 5.325 × 10⁻⁵` for `Z = 1`, `0.036` for `Z = 26` and `0.4507` for `Z = 92`. For hydrogen and iron first order is adequate (the next order is smaller by another factor `(Zα)²`). For uranium the series is useless; one must solve the Dirac equation exactly (Chapter 12), whose `1s` energy `mc²√(1 − (Zα)²)` is not a polynomial in `Zα` at all.",
"No. Each is coupled": "No. `(1, −½)` is coupled by `L₊S₋` to `(0, +½)`, which lies `μ_B B` above it, and is pushed down; `(−1, +½)` is coupled to `(0, −½)` below it and is pushed up. Each shift is about `(ξ/√2)²/(μ_B B) = ξ/(2x)`, so the gap is about `ξ/x`. The program finds the middle levels at `−0.5474ξ` and `−0.4477ξ` for `x = 10` (gap 0.0997) and at `−0.5050ξ`, `−0.4950ξ` for `x = 100` (gap 0.0100).",
"The basis is `|0, −½⟩": "The basis is `|0, −½⟩, |−1, +½⟩`, with diagonal elements `−xξ` and `−ξ/2` and coupling `ξ/√2`, so `E/ξ = (−x − ½)/2 ± √(((x − ½)/2)² + ½)`: the `m_j = ½` result with `x → −x`, as reversing the field must give. At `x = 3/2` the levels are `−1 ± √3/2`, that is `−0.133975ξ` and `−1.866025ξ`, the `−0.1340` and `−1.8660` of Example 9.15.",
"Three regimes appear.": "Three regimes appear. At `10³ V/m` the shift is quadratic: `2s₁/₂` moves by `+0.365 MHz`, as second order predicts. Around `2.76 × 10⁴ V/m`, where `3eℰa₀` equals the Lamb shift, the `2s₁/₂–2p₁/₂` pair crosses over, and by `10⁵ V/m` it splits linearly, but as `±√3 eℰa₀`: `2p₃/₂` is still held off by the fine structure. Only well above `2.85 × 10⁵ V/m`, where `3eℰa₀` exceeds the fine structure, does the full `±3eℰa₀` return; at `10⁶ V/m` the outer half spread is within 1.2% of it.",
"The average excitation energy `k₀`": "The average excitation energy `k₀ = 16.6 Ry` lies deep in the continuum, the lesson of Example 9.19 again. The estimate, `1039.3 MHz`, is 1.8% below the measured `2s₁/₂–2p₁/₂` splitting. Most of the difference is the small negative shift of `2p₁/₂` itself (about `−13 MHz`); the rest is higher orders in `Zα` and `α` and the reduced mass.",
"Bethe (1947) found": "Bethe (1947) found the explanation on a train ride back from the Shelter Island conference where Lamb reported it. Even with no photons present, the quantized field fluctuates, with zero-point energy `ħω/2` in every mode. The fluctuations jiggle the electron, so it samples the Coulomb potential over a small region: a smearing like the Darwin term of §9.1.2, caused by the field rather than by relativity (Welton 1948). It raises `s` states, which have weight at the singular point, and barely affects `p` states. A boat on a choppy sea rides the same average water level but feels the swell, most where the seabed changes fastest.",
}
used = set()
for i, line in enumerate(L):
    for k, v in new.items():
        if line.startswith(k):
            L[i] = v; used.add(k)
assert used == set(new), set(new) - used
open(p, 'w').write('\n'.join(L))
