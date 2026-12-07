p='/home/oskar/Projects/examples-wt/books/quantum-mechanics/book/11-approximation-methods.md'
s=open(p).read()
R=[]
def r(a,b): R.append((a,b))
r("the wells of Chapter 4, the oscillator of Chapter 5, the two-level system of Chapter 7, the hydrogen atom of Chapter 10.",
"the wells of [Chapter 4](04-square-wells.md), the oscillator of [Chapter 5](05-harmonic-oscillator.md), the two-level system of [Chapter 7](07-two-level-systems.md), the hydrogen atom of [Chapter 10](10-hydrogen.md).")
r("and atomic units (hartree, Bohr radius `a₀`) for hydrogen and helium, as in Chapter 10.","and atomic units (hartree, Bohr radius `a₀`) for hydrogen and helium, as in [§10.1.1](10-hydrogen.md#1011-atomic-units).")
r("the two-level formula of Chapter 7, which","the two-level formula of [§7.4.2](07-two-level-systems.md#742-avoided-crossings), which")
r("This is the **level repulsion** behind the avoided crossing of Chapter 7, now seen order by order.","This is the **level repulsion** behind the avoided crossing of §7.4.2, now seen order by order.")
r("with `x = (a + a†)/√2` from Chapter 5,","with `x = (a + a†)/√2` from [§5.2.2](05-harmonic-oscillator.md#522-position-and-momentum-as-matrices),")
r("and `a†|n⟩ = √(n + 1)|n + 1⟩` of Chapter 5.","and `a†|n⟩ = √(n + 1)|n + 1⟩` of [§5.1.2](05-harmonic-oscillator.md#512-ladder-operators).")
r("A truncated product is not the truncation of the product;","A truncated product is not the truncation of the product (compare the truncated commutator of [§5.2.3](05-harmonic-oscillator.md#523-truncation-and-the-commutator));")
r("for excited hydrogen it is linear, because of the `l`-degeneracy of Chapter 10.","for excited hydrogen it is linear, because of the `l`-degeneracy of [§10.2.3](10-hydrogen.md#1023-accidental-degeneracy).")
r("from Chapter 10 (atomic units)","from [§10.2.2](10-hydrogen.md#1022-the-radial-functions) (atomic units)")
r("the angular integral from the spherical harmonics of Chapter 9:","the angular integral from the spherical harmonics of [§9.2.2](09-angular-momentum.md#922-the-spherical-harmonics):")
r("from `qm.random_hermitian` (seed 11) of Chapter 7","from `qm.random_hermitian` (seed 11) of [§7.2.1](07-two-level-systems.md#721-hermitian-operators)")
r("(the uncertainty principle of Chapter 3)","(the uncertainty principle of [§3.3.2](03-uncertainty.md#332-robertsons-inequality))")
r("decays as the WKB form of Chapter 6,","decays as the WKB form of [§6.4.2](06-tunneling.md#642-the-wkb-approximation),")
r("on the logarithmic grid of Chapter 10 with","on the logarithmic grid of [§10.4.1](10-hydrogen.md#1041-the-logarithmic-grid) with")
r("The finite-difference grid of the computational-physics book, §11.2.2, is different:","The finite-difference grid is different ([§5.4.2](05-harmonic-oscillator.md#542-not-variational-and-what-comes-next); the computational-physics book, §11.2.2):")
# trims
r("The chapter is honest about failure, because that is where the physics is. The perturbation series","The chapter is honest about failure. The perturbation series")
r(" After this chapter you will be able to compute energy shifts by hand and to any order by machine, truncate an asymptotic series at the best place, handle degenerate levels, design a variational trial and judge what its energy says about its wave function, and follow helium from first-order perturbation theory to the measured energy.",
" You will learn to compute energy shifts by hand and by machine, truncate an asymptotic series at the best place, handle degeneracy, design variational trials and judge what they say, and follow helium down to its measured energy. [Chapter 12](12-entanglement-and-bell.md) uses first-order perturbation theory again for the exchange energy of two particles.")
r(" Coupled pendulums behave the same way: a weak spring between two of them shifts their frequencies apart by an amount proportional to the square of the coupling and inversely proportional to how different their frequencies were.",
" Weakly coupled pendulums behave the same way: their frequencies move apart by the square of the coupling over the difference of their frequencies.")
r("The ground level is pushed down, almost entirely by level 2 (`−0.0021916` of `−0.0021945`). ","The ground level is pushed down, almost entirely by level 2. ")
r(" A power series for a bridge's sag under load would fail in the same way if it also had to describe a negative load that tears the bridge from its foundations: the series \"knows\" both signs of `λ`, and one of them is catastrophic.",
" The series \"knows\" both signs of `λ`, and one of them is catastrophic, like a bridge's sag expanded in a load that, when negative, tears the bridge from its foundations.")
r(" The notebook draws the terms and errors on a log scale for `λ = 0.02`, 0.05 and 0.1. Each curve is a V bottoming out at `k ≈ 1/(3λ)`; smaller `λ` gives a deeper, later bottom, so a weak perturbation can be computed very accurately, but never exactly, from its series.",
" The notebook plots the errors for `λ = 0.02`, 0.05 and 0.1: each curve is a V bottoming out at `k ≈ 1/(3λ)`, deeper and later for smaller `λ`, but never at zero.")
r(" The field does not create the dipole; it selects, among the degenerate states, the mixtures that already have one. The notebook draws the three lines fanning out from the degenerate level."," The field does not create the dipole; it selects the degenerate mixtures that already have one.")
r("The shifts grow tenfold with the field; at 1 MV/m, a strong laboratory field,","At 1 MV/m, a strong laboratory field,")
for a,b in R:
    assert a in s, a[:70]
    s=s.replace(a,b,1)
open(p,'w').write(s)
