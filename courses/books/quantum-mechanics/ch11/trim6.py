p='/home/oskar/Projects/examples-wt/books/quantum-mechanics/book/11-approximation-methods.md'
s=open(p).read()
R=[]
def r(a,b): R.append((a,b))
r("This sub chapter sets up the perturbation expansion, derives the first- and second-order energies, and shows that the same algebra runs to any order as a recursion. The examples are small, a 2 × 2 matrix, a tilted box and a displaced oscillator, so that every result can be compared with an exact answer.",
"This sub chapter derives the first- and second-order energies and the recursion to any order, on examples small enough to compare with exact answers.")
r("The method is useful only if the first few terms suffice. That needs the perturbation to be small *compared with the gaps between levels*, a condition the second-order formula of Section 11.1.2 makes explicit.",
"The first few terms suffice only if the perturbation is small *compared with the gaps between levels*, as Section 11.1.2 makes explicit.")
r("The last line is `E = ⟨0|H|n⟩` with `⟨0|n⟩ = 1`: in intermediate normalization the exact energy is a matrix element between the unperturbed bra and the exact ket.",
"The last line checks `E = ⟨0|H|n⟩`, which holds in intermediate normalization.")
r(" The function returns `E⁽⁰⁾ … E⁽ᵒʳᵈᵉʳ⁾`, so that `E_n(λ) ≈ Σ_k E⁽ᵏ⁾ λᵏ`."," It returns `E⁽⁰⁾ … E⁽ᵒʳᵈᵉʳ⁾`.")
r("To judge the series we need the exact answer. In the number basis `H` is a matrix; truncating it at `N` states and diagonalizing gives levels that converge as `N` grows. The module's `quartic_oscillator_levels` does this, with the `size + 4` padding of Example 11.7. This is not an approximation of the same kind as perturbation theory: it keeps `λ` exact and truncates the space instead, and Sub chapter 11.4 shows that it approaches the truth from above.",
"To judge the series we need the exact answer. The module's `quartic_oscillator_levels` truncates the matrix of `H` at `N` number states (padded as in Example 11.7) and diagonalizes. Unlike perturbation theory it keeps `λ` exact and truncates the space instead, and Sub chapter 11.4 shows that it approaches the truth from above.")
r(" The notebook plots the three curves (exact, first order, second order) for `0 ≤ λ ≤ 1`: the second-order parabola leaves the exact curve near `λ ≈ 0.1` and dives through zero near `λ = 0.6`.",
" The notebook plots the curves for `0 ≤ λ ≤ 1`: the second-order parabola leaves the exact one near `λ ≈ 0.1` and dives through zero near `λ = 0.6`.")
r("Degeneracy is common: the `l`-degeneracy of hydrogen, the `m`-degeneracy of every rotationally symmetric system and the `x ↔ y` degeneracy of a square box all come from symmetry. Yet the second-order formula divides by `E_n⁰ − E_m⁰`, which is zero for degenerate states. This sub chapter shows what goes wrong, repairs it by diagonalizing the perturbation inside the degenerate subspace, and uses the repair to explain the linear Stark effect of hydrogen.",
"Degeneracy is common, because symmetry is: the `l`-degeneracy of hydrogen, the `m`-degeneracy of rotationally symmetric systems, the `x ↔ y` degeneracy of a square box. Yet the second-order formula divides by `E_n⁰ − E_m⁰`, zero for degenerate states. This sub chapter repairs the theory and uses the repair to explain the linear Stark effect of hydrogen.")
r(" Non-degenerate first order is the special case `d = 1`; here we need the whole block, because the off-diagonal elements are no longer small compared with the zero gap."," Non-degenerate first order is the special case `d = 1`.")
r("Fourteen of the sixteen elements vanish, as the rules predicted, and the surviving pair equals the hand result. The quadrature knows nothing of parity or `L_z`; it simply finds zeros where symmetry demands them.",
"Fourteen of the sixteen elements vanish, as the rules predicted, though the quadrature knows nothing of parity or `L_z`, and the surviving pair equals the hand result.")
r("and it gives `α = 9/2 a₀³` (in atomic units, where `4πε₀ = 1`).","and it gives `α = 9/2` in atomic units (`4πε₀ · 4.5a₀³` in SI).")
r("**Example 11.20** (Stationarity: energy error ~ eps^2, state error ~ eps).","**Example 11.20** (Stationarity: energy error ∝ ε², state error ∝ ε).")
r(" The principle turns a search into a minimization: choose a family of trial states with parameters, compute `⟨H⟩` as a function of them, and minimize."," In practice: choose a family of trial states with parameters, and minimize `⟨H⟩` over them.")
r("Hartree–Fock is the best product state, and it still lies above","Hartree–Fock is the best product of one orbital for both electrons, and it still lies above")
r("The last 0.009 eV comes from the nuclear motion and relativity, outside this book's Hamiltonian.","The last 0.009 eV comes mainly from the nuclear motion and relativity, outside this book's Hamiltonian.")
r("Many observables live in the tails: tunnelling rates (Chapter 6),","Many observables live in the tails: tunnelling rates ([Chapter 6](06-tunneling.md)),")
r(" This section climbs a ladder of approximations towards it, using every method of this chapter."," This section climbs towards it by the methods of this chapter.")
for a,b in R:
    assert a in s, a[:70]
    s=s.replace(a,b,1)
open(p,'w').write(s)
