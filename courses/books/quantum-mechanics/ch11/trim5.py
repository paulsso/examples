p='/home/oskar/Projects/examples-wt/books/quantum-mechanics/book/11-approximation-methods.md'
s=open(p).read()
R=[]
def r(a,b): R.append((a,b))
def cut_para(start, new):
    global s
    i=s.index(start); j=s.index('\n',i)
    s=s[:i]+new+s[j:]
cut_para("Perturbation theory needs a nearby solved problem. The variational principle needs only a guess.",
"The variational principle turns any trial wave function into a guaranteed upper bound on the ground energy, and rewards a better guess with a lower bound. This sub chapter proves it, shows why it gives good energies from mediocre wave functions, warns about what that hides, and ends with helium.")
r("The principle has a one-line proof and three consequences: an upper bound, an error that is quadratic in the wave-function error, and a recipe for improving the bound by adding parameters.",
"The principle has a one-line proof, and its energy error is quadratic in the wave-function error.")
cut_para("with equality only if `|φ⟩` is a ground state. The expectation value",
"with equality only if `|φ⟩` is a ground state. The expectation value is a weighted average of the levels, with weights `|c_n|²`, and an average cannot be lower than its smallest member, as a class's average mark cannot be below its lowest mark. The principle turns a search into a minimization: choose a family of trial states with parameters, compute `⟨H⟩` as a function of them, and minimize.")
r("The program takes a random 6 × 6 Hermitian matrix from `qm.random_hermitian` (seed 11), the `random_hermitian` of Chapter 7, as a Hamiltonian, and evaluates `⟨H⟩` in 20,000 random normalized trial vectors:",
"The program takes a random 6 × 6 Hermitian matrix from `qm.random_hermitian` (seed 11) of Chapter 7 as a Hamiltonian, and evaluates `⟨H⟩` in 20,000 random normalized trial vectors:")
cut_para("Every trial lies between the lowest and highest eigenvalues, as the weighted-average argument requires.",
"Every trial lies between the lowest and highest eigenvalues, as the weighted-average argument requires. But random states average to `Tr H/6`, the middle of the spectrum, and only one in 10,000 comes within 0.5 of `E₀`. The principle guarantees a bound, not a good one; a good bound needs a trial built with physical insight.")
cut_para("An error of order `ε` in the state produces an error of order `ε²` in the energy.",
"An error of order `ε` in the state produces an error of order `ε²` in the energy. The energy is **stationary** at the ground state, as height is at the bottom of a valley: a step `ε` away changes it only by `ε²`. A 10% error in the wave function costs about 1% in the energy. This is the strength of the variational principle and, as Section 11.4.2 shows, its danger.")
cut_para("which the module evaluates as `gaussian_trial_energy`",
"which the module evaluates as `gaussian_trial_energy` and minimizes in `gaussian_variational_ground`. A narrow Gaussian has a large kinetic energy (the uncertainty principle of Chapter 3), a wide one samples the steep walls, and the optimum balances the two. For the pure quartic, `ω = 0` and `λ = 1`, the condition `dE/da = ½ − 3/(8a³) = 0` gives `a³ = 3/4`, and then")
r("Now a real application. For `H","For `H")
cut_para("One parameter gets within 2.0% of the pure quartic's ground energy",
"One parameter gets within 2.0% of the pure quartic's ground energy, from above as promised. At `λ = 0.1` the bound is within 0.21%, an error nine times smaller than second-order perturbation theory's (Example 11.9), with no risk of divergence. At the optimum `⟨T⟩ = 2⟨V⟩`: the **virial theorem** for an `x⁴` potential, which the exact state also obeys, because the best width of any family closed under rescaling balances the two terms as the true state does (Exercise 11.21).")
cut_para("A trial with more parameters can only do better, because the old family",
"A trial with more parameters can only do better, because it contains the old family. The most powerful family is linear: `|φ⟩ = Σ_{j<N} c_j|j⟩` in a fixed basis. Minimizing `⟨H⟩` over the coefficients means finding the lowest eigenvalue of the `N × N` matrix `⟨i|H|j⟩`, so the diagonalizations of Example 11.9 were variational all along. This is the **Rayleigh–Ritz method**: each added basis state enlarges the family, so the lowest eigenvalue falls towards `E₀` but never below it, provided the matrix elements are exact (hence the padding in `quartic_oscillator_levels`).")
cut_para("The bounds fall monotonically to the exact value.",
"The bounds fall monotonically to the exact value. The one-state \"basis\" is a Gaussian with the unoptimized width `a = Ω/2 = 1`, so its `E(1) = 1/2 + 3/16 = 0.6875` lies above Example 11.21. Thirty-three states give twelve digits. The finite-difference grid of the computational-physics book, §11.2.2, is different: it changes the operator rather than restricting the state, and its levels lie *below* the truth.")
r(" The Gaussian has no cusp at the nucleus and too thin a tail, and those are exactly where the Coulomb potential is strongest and the true state decays as `e^{−r}`."," The Gaussian lacks the cusp at the nucleus and has too thin a tail.")
r(" A trial with the wrong shape, a cusp where the true state is smooth, costs far more than a wrong width."," A wrong shape costs far more than a wrong width.")
r("Stationarity is a double-edged sword. Because the energy is insensitive to small errors in the state, a good energy is weak evidence of a good state. This section measures how weak, first globally through the overlap, then locally in the tails.",
"Because the energy is insensitive to small errors in the state, a good energy is weak evidence of a good state. This section measures how weak, globally and in the tails.")
r("The natural global measure of a trial state's quality is its overlap with the exact ground state, the **fidelity** `F = |⟨0|φ⟩|²`, which is 1 for a perfect trial. The energy error bounds the missing fidelity `1 − F`. From the weighted average,",
"The global measure of a trial's quality is its overlap with the exact ground state, the **fidelity** `F = |⟨0|φ⟩|²`. The energy error bounds `1 − F`: from the weighted average,")
r("This is **Eckart's inequality**. For an even trial state the odd levels carry no weight, so `E₁` can be replaced by the first excited *even* level, `E₂`, which gives a tighter bound. The inequality says that a small energy error forces a large overlap, but only in proportion to the gap: a system with a small gap above its ground state can hide a poor state behind a good energy.",
"This is **Eckart's inequality**. For an even trial the odd levels carry no weight, and `E₁` can be replaced by the first excited even level `E₂`. A small energy error forces a large overlap, but only in proportion to the gap: a small gap can hide a poor state behind a good energy.")
r("The Gaussian's fidelity is 0.99842. The infidelity 0.00158 respects Eckart's bound of 0.00333, about half of it. By this global measure the Gaussian is an excellent wave function. (The grid energy",
"The infidelity 0.00158 respects Eckart's bound of 0.00333. By this global measure the Gaussian is an excellent wave function. (The grid energy")
cut_para("A global overlap hides local failures.",
"A global overlap hides local failures. Far from the origin both functions are tiny, so a trial can be wrong there by orders of magnitude at almost no cost in overlap or energy. The Gaussian decays as `e^{−ax²}`. The exact state, where `x⁴ > E`, decays as the WKB form of Chapter 6, `ψ ∝ κ^{−1/2} e^{−∫κ dx}` with `κ = √(2(x⁴ − E))`, which at large `x` behaves as `e^{−√2|x|³/3}`. A cubic beats a quadratic in the exponent, so the Gaussian's tail is far too fat.")
cut_para("The trial puts 10.5 times too much probability beyond",
"The trial puts 10.5 times too much probability beyond `|x| = 2`, and at `x = 3` its density is 80,000 times too large, yet it is only 2% off in energy and 0.16% in overlap. The last line checks the exact tail: WKB with its prefactor matches the grid to 0.6% between `x = 2.5` and 3, while the bare exponential is off by 16% there.")
cut_para("Why does this matter? Many observables live in the tails",
"Many observables live in the tails: tunnelling rates (Chapter 6), the chance of finding an electron far from its nucleus, overlaps between neighbouring atoms in a solid. An energy-optimized trial says little about them, like a suit fitted at the chest and waist only, perfect where it was measured and absurd at the sleeves.")
r("The quartic Hamiltonian commutes with parity, so its eigenstates are even or odd. An even trial has `c_n = 0` for odd `n`, and the lowest level with non-zero weight besides `E₀` is `E₂`.",
"The eigenstates are even or odd, an even trial has `c_n = 0` for odd `n`, and the lowest other level with weight is `E₂`.")
cut_para("Its tail has the right exponent for `b = √2/3`",
"Its tail has the right exponent for `b = √2/3`, so the tail would improve. The energy need not: it is decided by the bulk of the state near the centre, where `e^{−b|x|³}` is too flat. A family containing both, such as `e^{−ax² − b|x|³}`, contains the Gaussian and can only lower the energy.")
cut_para("Helium is the simplest atom that hydrogen's exact solution does not cover",
"Helium is the simplest atom beyond hydrogen's exact solution. Its ground-state energy, the sum of its two ionization energies, is measured to many digits. This section climbs a ladder of approximations towards it, using every method of this chapter.")
cut_para("where `r₁₂ = |r₁ − r₂|` is the distance between the electrons.",
"where `r₁₂ = |r₁ − r₂|`. Without the repulsion `1/r₁₂`, each electron sits in the hydrogen-like `1s` orbital `φ_Z`, with `φ_ζ(r) = √(ζ³/π) e^{−ζr}`, of energy `−Z²/2`, so the unperturbed energy is `−Z² = −4` hartree. Treat `1/r₁₂` as the perturbation. The first-order shift is the average repulsion of two overlapping `1s` clouds, a classic integral, `⟨1/r₁₂⟩ = 5Z/8`, so")
r("The program evaluates the first-order energy with `helium_variational_energy(2.0)` and checks `⟨1/r₁₂⟩` numerically by the Hartree integral of the next topic:",
"The program evaluates `helium_variational_energy(2.0)` and checks `⟨1/r₁₂⟩` by the Hartree integral of the third topic:")
r("Ignoring the repulsion is off by 30 eV. First-order theory recovers most of that, but is still 4.2 eV short of the measured energy. The perturbation is not small (it is about a third of the total), so first order is not the end.",
"Ignoring the repulsion is off by 30 eV. First order recovers most of that but is still 4.2 eV short: the perturbation is over 40% of the total energy, hardly small.")
cut_para("The variational principle improves this with one parameter.",
"Each electron partly shields the nucleus from the other, so each should see a charge smaller than 2. Take the product of two `1s` orbitals with exponent `ζ` as a variational trial. The kinetic energy is `ζ²/2` per electron, the nuclear attraction `−Zζ` per electron, and the repulsion `5ζ/8`:")
r("Setting `ζ = Z` recovers first-order perturbation theory, which is therefore a member of the trial family and must lie higher. The optimum `27/16 = 1.6875 < 2` measures **screening**: each electron sees the nucleus through the other's charge cloud, as if it had charge 1.69.",
"`ζ = Z` is first-order perturbation theory, a member of the family, so it must lie higher. The optimum `27/16 < 2` measures **screening**: each electron sees the nucleus through the other's charge cloud.")
r("The bound improves by 2.66 eV. The parts obey the Coulomb virial theorem, `⟨T⟩ = −E`: the kinetic energy 2.847656 equals minus the total, as it does for the exact state. The repulsion `⟨1/r₁₂⟩ = 5ζ/8` is checked independently by integrating the electrostatic energy of one charge cloud in the potential of the other.",
"The bound improves by 2.66 eV. The kinetic energy equals minus the total, the Coulomb virial theorem `⟨T⟩ = −E` that the exact state also obeys (Exercise 11.25).")
cut_para("Why stop at a hydrogenic shape?",
"Why stop at a hydrogenic shape? Let the common orbital `φ(r)` take *any* radial shape and minimize over all shapes. The condition is a Schrödinger equation for each electron in the nuclear potential plus the electrostatic potential of the other's charge cloud:")
cut_para("The potential depends on the orbital it determines, so the equation is solved by iteration",
"The potential depends on the orbital it determines, so the equation is iterated until input and output agree: a **self-consistent** solution. For `1s²` this **Hartree–Fock** solution is the best state of the form `φ(r₁)φ(r₂)`. The module's `helium_hartree` solves it on the logarithmic grid of Chapter 10 with `radial_levels_log`; its `hartree_potential` gets `V_H` from the radial density `ρ = u²` by Gauss's law, charge inside plus charge outside:")
r("The total energy is `E = 2ε − J`, with `J = ⟨1/r₁₂⟩`. The orbital energy `ε` contains the repulsion once for each electron, so `2ε` counts it twice, and `J` removes the extra copy.",
"The total energy is `E = 2ε − J`, `J = ⟨1/r₁₂⟩`: each orbital energy contains the repulsion, so `2ε` counts it twice.")
r("The extrapolated `−2.8616800` hartree matches the Hartree–Fock limit tabulated by Clementi and Roetti (1974) to `10⁻⁸`. Freeing the orbital's shape gained another 0.38 eV over the one-parameter screening. The orbital energy has a meaning of its own: by Koopmans' theorem, `−ε` approximates the energy needed to remove one electron, here 24.98 eV against the measured 24.59 eV.",
"The extrapolated `−2.8616800` hartree matches the Hartree–Fock limit of Clementi and Roetti (1974) to `10⁻⁸`, 0.38 eV below the screened trial. By Koopmans' theorem, `−ε` approximates the energy to remove one electron: 24.98 eV against the measured 24.59 eV.")
cut_para("Hartree–Fock is the best any product state can do",
"Hartree–Fock is the best product state, and it still lies above the exact non-relativistic energy, `−2.903724` hartree, computed with trial functions that depend explicitly on `r₁₂`. The difference,")
cut_para("is the **correlation energy**.",
"is the **correlation energy**. In a product state each electron moves in the *average* field of the other. Real electrons avoid each other: when one is left of the nucleus, the other prefers the right, and a product state cannot express that. Two dancers who know only each other's average position collide more often than two who watch each other.")
r("The program lines up the ladder, ending with experiment: the sum of the two ionization energies of helium, 24.587 and 54.418 eV:",
"The ladder ends with experiment, the two ionization energies 24.587 and 54.418 eV:")
cut_para("Each rung below the first is an upper bound",
"Each rung below the first is an upper bound, and each lies below the one before, because each trial family contains the previous one. The correlation energy is only 1.4% of the total, but 1.1 eV is a chemical bond energy, so chemistry cannot ignore it. The last 0.009 eV comes from the nuclear motion and relativity, outside this book's Hamiltonian.")
i=s.index("**Exercise 11.26.** Compute the first-order"); j=s.index("## Further reading")
s=s[:i]+s[j:]
for a,b in R:
    assert a in s, a[:70]
    s=s.replace(a,b)
open(p,'w').write(s)
