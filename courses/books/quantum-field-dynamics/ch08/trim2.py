p='/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics/book/08-effective-potential.md'
s=open(p).read()
def para(start, new):
    global s
    assert s.count(start)==1, start[:50]
    i=s.index(start); j=s.index("\n\n", i)
    s=s[:i]+new+s[j:]
def cut_block(start, end_marker="</details>\n"):
    global s
    assert s.count(start)==1, start[:50]
    i=s.index(start); j=s.index(end_marker,i)+len(end_marker)
    s=s[:i]+s[j:].lstrip("\n")
para("The vector's constant differs from the scalar's only", "The vector's constant differs from the scalar's only because dimensional regularization counts polarizations in `d` dimensions: an `ε × (1/ε)` effect, a finite piece left behind by a regulator as it is removed, of the kind Chapter 11 meets as the anomaly.")
para("Differentiating in `d` with respect to `m²`", "Integrate the derivative found in the text: `∫₀^{m²} −(x/32π²)[1/ε − γ + ln 4π + 1 − ln(x/μ²)]dx = −(m⁴/64π²)[1/ε − γ + ln 4π + 3/2 − ln(m²/μ²)]`. (Directly: `½∫ln(k² + m²) = −½Γ(−d/2)(m²)^{d/2}/(4π)^{d/2}` with `Γ(−2 + ε) = ½(1/ε + 3/2 − γ) + O(ε)`.) The pole is proportional to `m⁴ = m₀⁴ + m₀²λφ² + λ²φ⁴/4`: a vacuum-energy, a mass (`∝ λφ²`) and a coupling (`∝ λ²φ⁴`) counterterm, all of the form of the original Lagrangian.")
para("Dimensional regularization hides the divergences in poles.", "Dimensional regularization hides the divergences in poles; a momentum cutoff shows them as powers of `Λ`. Comparing the two separates the physics in `V₁` from the bookkeeping.")
para("The numbers are enormous, of order", "The numbers are of order `Λ⁴ ln Λ²/64π²` and barely move when `m²` quadruples. The physics is a small field-dependent part of a large field-independent number, as in Example 8.4.")
para("The finite-cutoff values approach the universal one", "The finite-cutoff values approach the universal one as `1 − 2m²/Λ²`, a remainder that vanishes as the cutoff is removed: that is what \"regulator independent\" means in practice.")
cut_block("**Exercise 8.9.** Which of the following change")
cut_block("**Exercise 8.12.** Show that the ratio of the scalar-loop")
cut_block("**Exercise 8.15.** Show that `tree/loop` at the minimum")
cut_block("**Exercise 8.25.** Show that the one-loop `Γ/N` in zero dimensions")
open(p,'w').write(s)
