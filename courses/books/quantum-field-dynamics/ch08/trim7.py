import re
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
cut_block("**Exercise 8.5.** A Dirac fermion")
cut_block("**Exercise 8.13.** Show analytically")
para("A massive vector boson in Landau gauge", "A massive vector boson in Landau gauge has `d − 1` polarizations in `d` dimensions, not 3. The extra `−2ε` multiplies the `1/ε` pole and leaves a finite remainder, `(3 − 2ε)·(−m²/32π²)(1/ε) ⊃ +2m²/(32π²)`, which per polarization raises `−1` to `−1/3` in `dV₁/dm²`; after integration `c = 3/2 − 2/3 = 5/6`. A Dirac fermion counts four degrees of freedom with the opposite sign: the Grassmann Gaussian of Chapter 1 gives `det(∂̸ + m)` to the power `+1`, and `det(∂̸ + m) = det(−∂² + m²)²` over four spinor components, so `Γ₁ = −4 × ½ Tr ln(−∂² + m²)`. Fermion zero-point energies are negative. Altogether")
para("Expand the action about the classical field", "Expand the action about the classical field, `φ = φ_c + η`, to second order in `η`. The linear term is cancelled by the source, and the quadratic term is `½∫η S''[φ_c] η`. The Gaussian integral of Chapter 1 gives `(det S'')^{−1/2}`, so")
para("The model is the Abelian Higgs model", "The model is the Abelian Higgs model of the quantum field theory book, §12.3.1, with the mass term switched off.")
para("If the action and the measure are invariant", "If the action and the measure are invariant under a linear transformation of the fields, so is `Γ`: a change of variables carries the symmetry from `S` to `W`, and the Legendre transform from `W` to `Γ`. Chapter 11 shows what happens when the measure is not invariant.")
para("Dimensional regularization hides the divergences", "Dimensional regularization hides divergences in poles; a momentum cutoff shows them as powers of `Λ`. Comparing the two separates physics from bookkeeping.")
s=re.sub(r'(\*\*Exercise 8\.)(\d+)(\.\*\*)', r'\1OLD\2\3', s)
defs=[int(m) for m in re.findall(r'\*\*Exercise 8\.OLD(\d+)\.\*\*', s)]
mp={o:i+1 for i,o in enumerate(defs)}
s=re.sub(r'Exercise 8\.(?:OLD)?(\d+)\b', lambda m: f"Exercise 8.{mp[int(m.group(1))]}", s)
print(mp)
open(p,'w').write(s)
