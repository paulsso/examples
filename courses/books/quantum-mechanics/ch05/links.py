R = {
'p1.md': [
 ("Planck's oscillators, which settled the blackbody problem in Chapter 1,", "Planck's oscillators, which settled the blackbody problem in [§1.1.2](01-planck-and-photons.md#112-plancks-quantum-hypothesis),"),
 ("Chapter 4 found bound states by solving", "[Chapter 4](04-square-wells.md) found bound states by solving"),
 ("the commutator `[x, p] = iħ` of Chapter 3,", "the commutator `[x, p] = iħ` of [§3.3.1](03-uncertainty.md#331-commutators),"),
 ("angular momentum in Chapter 9 is solved", "angular momentum in [§9.1.2](09-angular-momentum.md#912-ladder-operators-and-the-spectrum) is solved"),
 ("the finite-difference levels of Chapter 4 before", "the finite-difference levels of [§4.4.1](04-square-wells.md#441-the-grid-hamiltonian-in-a-box) before"),
 ("important at large amplitude and the subject of Chapter 11.", "important at large amplitude and the subject of [§11.2](11-approximation-methods.md#112-the-anharmonic-oscillator-and-asymptotic-series)."),
 ("the momentum operator of Chapter 3.", "the momentum operator of [§3.2.1](03-uncertainty.md#321-the-momentum-operator)."),
 ("by the uncertainty principle of Chapter 3,", "by the uncertainty principle of [§3.3.2](03-uncertainty.md#332-robertsons-inequality),"),
 ("the confinement energy of the box in Chapter 4.", "the confinement energy of the box in [§4.1.1](04-square-wells.md#411-standing-waves-between-hard-walls)."),
 ("Since `x` and `p` are Hermitian (Chapter 3),", "Since `x` and `p` are Hermitian ([§3.1.1](03-uncertainty.md#311-operators-and-expectation-values)),"),
 ("`fft_periodic_grid` (Chapter 2)", "`fft_periodic_grid` ([§2.3.1](02-schrodinger-equation.md#231-solving-the-free-particle-in-fourier-space))"),
 ("In the label notation that Chapter 7 develops,", "In the label notation that [§7.1.1](07-two-level-systems.md#711-states-as-vectors) develops,"),
 ("with the Chapter 2 and 3 tools `position_moments` and `momentum_spread_fft`", "with the tools `position_moments` and `momentum_spread_fft` of [Chapter 2](02-schrodinger-equation.md) and [§3.4.1](03-uncertainty.md#341-two-estimates-of-the-momentum-spread)"),
 ("Heisenberg's inequality of Chapter 3.", "Heisenberg's inequality of [§3.3.2](03-uncertainty.md#332-robertsons-inequality)."),
 ("`gaussian_packet(x, σ)` (Chapter 2)", "`gaussian_packet(x, σ)` ([§2.3](02-schrodinger-equation.md#23-the-free-gaussian-wave-packet))"),
 ("Chapter 11 turns this calculation into the variational method.", "[§11.4.1](11-approximation-methods.md#1141-an-upper-bound-from-any-trial-state) turns this calculation into the variational method."),
 ("With `ψ₁ = √2 x ψ₀`, apply", "With the ground state `ψ₀ = π^{−1/4}e^{−x²/2}` of [§5.1.3](#513-zero-point-energy) and `ψ₁ = √2 x ψ₀`, apply"),
],
'p2.md': [
 ("as for the finite well of Chapter 4.", "as for the finite well of [§4.2.1](04-square-wells.md#421-inside-outside-and-the-matching-conditions)."),
 ("as the node theorem of Chapter 4 requires.", "as the node theorem of [§4.1.1](04-square-wells.md#411-standing-waves-between-hard-walls) requires."),
 ("The guitar-string picture of the box in Chapter 4 applies", "The guitar-string picture of the box in [§4.1.1](04-square-wells.md#411-standing-waves-between-hard-walls) applies"),
 ("are orthogonal (Chapter 3),", "are orthogonal ([§3.1.1](03-uncertainty.md#311-operators-and-expectation-values)),"),
 ("the evanescent tail that Chapter 4 found outside a finite well, and it makes the tunnelling of Chapter 6 possible.", "the evanescent tail that [§4.2.1](04-square-wells.md#421-inside-outside-and-the-matching-conditions) found outside a finite well, and it makes the tunnelling of [§6.3.1](06-tunneling.md#631-tunnelling-below-the-top) possible."),
 ("Spin, in Chapter 8, lives in two dimensions,", "Spin, in [§8.2.1](08-spin.md#821-products-commutators-and-anticommutators), lives in two dimensions,"),
],
'p3.md': [
 ("by the plane wave `e^{ip₀x}` of Chapter 2.", "by the plane wave `e^{ip₀x}` of [§2.1.2](02-schrodinger-equation.md#212-phase-what-can-and-cannot-be-measured)."),
 ("as the stationary states of Chapter 2 do,", "as the stationary states of [§2.2.3](02-schrodinger-equation.md#223-stationary-states) do,"),
 ("the Chapter 3 helpers `expectation` and `operator_spread`", "the helpers `expectation` and `operator_spread` of [Chapter 3](03-uncertainty.md)"),
 ("this is *Ehrenfest's theorem* (Ehrenfest 1927):", "this is *Ehrenfest's theorem* (Ehrenfest 1927), met in [§3.3.1](03-uncertainty.md#331-commutators):"),
 ("the finite-difference Hamiltonian of Chapter 4 and the time evolution of Chapter 2.", "the finite-difference Hamiltonian of [§4.4.1](04-square-wells.md#441-the-grid-hamiltonian-in-a-box) and the time evolution of [§2.4.2](02-schrodinger-equation.md#242-exact-and-naive-propagation)."),
],
'p4.md': [
 ("where the finite-difference method of Chapter 4 can be checked", "where the finite-difference method of [§4.4.1](04-square-wells.md#441-the-grid-hamiltonian-in-a-box) can be checked"),
 ("as the box of Chapter 4 showed,", "as [§4.4.3](04-square-wells.md#443-the-box-around-the-well) showed for the finite well,"),
 ("which Chapter 11 derives;", "which [§11.1.1](11-approximation-methods.md#1111-expanding-in-a-small-parameter) derives;"),
 ("the eigenfunctions of the infinite well of Chapter 4,", "the eigenfunctions of the infinite well of [§4.1.1](04-square-wells.md#411-standing-waves-between-hard-walls),"),
],
}
for f, lst in R.items():
    s = open(f).read()
    for a, b in lst:
        assert a in s, (f, a)
        s = s.replace(a, b)
    open(f, 'w').write(s)
