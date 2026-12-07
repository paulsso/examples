## 12.3 The Higgs Mechanism

Gauge a symmetry, then hide it, and something remarkable happens: the massless Goldstone boson and the massless gauge boson combine into one massive vector boson. This sub chapter works it out for the simplest case, a complex scalar coupled to electromagnetism, then meets the same mathematics in a superconductor, and finally explains where the Goldstone bosons went.

### 12.3.1 Gauging the U(1)

The complex scalar of Chapter 2 has a global U(1) symmetry, `φ → e^{iα}φ`, whose Noether charge is the particle number. Chapter 8 showed how to make such a symmetry local: replace ordinary derivatives by covariant ones, and add a gauge field that transforms so as to absorb the derivative of the phase.

#### The Abelian Higgs Model

The Lagrangian of the *Abelian Higgs model* (also called scalar electrodynamics with a Mexican-hat potential) is

    ℒ = (D_μφ)*(D^μφ) − V(φ) − ¼F_{μν}F^{μν},     D_μ = ∂_μ + ieA_μ,     V = −μ²|φ|² + λ|φ|⁴.

It is invariant under the local transformation

    φ(x) → e^{iα(x)}φ(x),     A_μ(x) → A_μ(x) − ∂_μα(x)/e,

because `D_μφ` then picks up only the phase: `(∂_μ + ieA_μ − i∂_μα)(e^{iα}φ) = e^{iα}(∂_μφ + i∂_μα φ + ieA_μφ − i∂_μα φ) = e^{iα}D_μφ`. This is the same minimal coupling as for the electron in Chapter 8, with a scalar in place of the Dirac field. Gauge invariance is the freedom to choose a reference phase independently at each point of spacetime, with the gauge field as the bookkeeping device that compares phases at neighbouring points (the connection of the advanced quantum mechanics book, §5.4.2, where the vector potential does exactly this for a charged particle).

The potential, written with `φ = (φ₁ + iφ₂)/√2`, is `−½μ²(φ₁² + φ₂²) + ¼λ(φ₁² + φ₂²)²`: the O(2) Mexican hat of Section 12.1. Its minimum is at `|φ| = v/√2` with `v = μ/√λ`. Now parametrize the field by its modulus and phase about the vacuum,

    φ(x) = (1/√2)(v + h(x)) e^{iπ(x)/v},

with real fields `h` (the radial mode) and `π` (the would-be Goldstone). Then `∂_μφ = (e^{iπ/v}/√2)[∂_μh + i(v + h)∂_μπ/v]`, and

    D_μφ = (e^{iπ/v}/√2) [∂_μh + i(v + h)(∂_μπ/v + eA_μ)].

The phase drops out of the modulus squared:

    |D_μφ|² = ½(∂_μh)² + ½(v + h)²(∂_μπ/v + eA_μ)².

Expanding the second term to quadratic order gives

    ½(∂_μπ)² + ev A^μ∂_μπ + ½e²v² A_μA^μ.

The first piece is the Goldstone's kinetic term. The last is a *mass term* for the gauge field, `½m_A²A_μA^μ` with

    m_A = ev.

The middle piece mixes `A` and `π`, a sign that these are not yet the right variables. The Higgs mode `h` has the mass `m_h = √2μ` of Section 12.1, since the potential is unchanged.

A general gauge-boson mass matrix follows the same way. For a vacuum `Φ₀` and Hermitian generators `X_a` that include their couplings, the term `|D_μΦ|²` with `D_μ = ∂_μ − iΣ_a A^a_μ X_a` contains `Φ₀†X_aX_bΦ₀ A^a_μA^{bμ}`. Only the symmetric part of `X_aX_b` survives the sum over `a, b`, and a real vector field's mass term is `½M²_{ab}A^aA^b`, so

    M²_{ab} = Φ₀†{X_a, X_b}Φ₀,

with `{X, Y} = XY + YX`. This is the formula `qft.gauge_boson_mass_matrix` implements. The sign in front of the coupling is a convention (QED in this book uses `+ie`, the electroweak theory below uses `−ig`) and it drops out of the mass matrix, which is quadratic in the couplings.

**Example 12.16** (The photon mass in the Abelian Higgs model). With one generator `X = e` and `Φ₀ = v/√2`, the formula gives `M² = 2e²·v²/2 = e²v²`. The program calls `qft.gauge_boson_mass_matrix([e * np.eye(1)], [v/√2])`, and repeats it with the vacuum rephased by `e^{0.9i}`:

```text
--- Example 12.16: The photon mass in the Abelian Higgs model
e = 0.3, v = 5.0: M^2 = Phi_0^+ {e, e} Phi_0 = 2 e^2 v^2/2 -> m_A = 1.500000 (e v = 1.5)
vacuum rephased by e^(0.9 i): m_A = 1.500000
```

The mass is `ev = 1.5`, and it does not care which point of the brim the vacuum sits at. That is as it must be: the phase of the vacuum is now a choice of gauge, and a mass is gauge-invariant. The notebook plots `m_A` against `e` for several `v`: straight lines through the origin.

#### Unitary Gauge and Couplings Proportional to Mass

The mixing term disappears with a change of variables, and the gauge freedom provides it. Choose the gauge transformation `α(x) = −π(x)/v`. It removes the phase of `φ` everywhere, so that `φ = (v + h)/√2` is real, and it shifts the gauge field to

    A′_μ = A_μ + ∂_μπ/(ev).

In these variables, which define the *unitary gauge*,

    ℒ = ½(∂h)² − V(h) − ¼F′_{μν}F′^{μν} + ½e²(v + h)² A′_μA′^μ.

The field `π` has disappeared from the Lagrangian entirely. It was never a physical degree of freedom, only the local phase of `φ`, which a gauge transformation can set to zero at every point. What remains is a real scalar `h` of mass `√2μ` and a vector field `A′` of mass `ev`. The would-be Goldstone has become part of the vector field, through `A′ = A + ∂π/(ev)`: in the language that is now standard, the gauge boson has *eaten* the Goldstone boson.

The unitary-gauge Lagrangian also fixes every interaction of `h`. Expanding `½e²(v + h)²A′² = ½m_A²A′² + e²v hA′² + ½e²h²A′²` and the potential `V(h) = λv²h² + λvh³ + ¼λh⁴ + const` shows that

    hAA:  e²v = m_A²/v,     hhAA:  ½e² = m_A²/(2v²),     h³:  λv = m_h²/(2v),     h⁴:  ¼λ = m_h²/(8v²).

At fixed `v`, every coupling of the Higgs boson is proportional to the square of a mass. This is the signature by which the Higgs boson discovered at CERN in 2012 was identified: it couples to each particle in proportion to that particle's mass (for fermions, to the mass itself), so it decays preferentially to the heaviest particles kinematically available.

**Example 12.17** (Couplings proportional to masses). The program fits a quartic polynomial to `qft.mexican_hat_potential` along the radial direction, and differentiates `m_A²(v + h)` from the mass matrix with respect to `h`, for `μ = 2`, `λ = 0.5`, `e = 0.3`:

```text
--- Example 12.17: Couplings proportional to masses
V(v + h) - V(v) = 4.000000 h^2 + 1.414214 h^3 + 0.125000 h^4   (v = 2 sqrt2, m_h^2 = 8.0)
   m_h^2/2 = 4.000000,  m_h^2/(2v) = 1.414214,  m_h^2/(8v^2) = 0.125000
e = 0.3: (1/2) m_A^2(v + h) A^2 = (1/2) m_A^2 A^2 + 0.254558 h A^2 + 0.045000 h^2 A^2;  m_A^2/v = 0.254558, m_A^2/(2v^2) = 0.045000
```

The fitted coefficients reproduce the table of couplings to the printed digits. The cubic and quartic self-couplings of the Higgs are not new parameters: once `m_h` and `v` are known, they are predicted. Measuring the `h³` coupling at the Large Hadron Collider, by producing pairs of Higgs bosons, is one of the main tests of the shape of the potential.

A popular analogy for the Higgs mechanism, used to explain it to a British science minister in 1993, pictures the Higgs field as a crowd at a party. A celebrity entering the room is surrounded by admirers and moves slowly; a nobody passes through unhindered. The celebrity has "acquired mass". The picture conveys one true thing, that mass comes from an interaction with something that fills all space, with stronger interaction meaning more mass. Its limits deserve to be stated as clearly. A crowd exerts *friction*: it slows a moving celebrity down to rest. The Higgs vacuum gives *inertia*, resistance to acceleration, with no drag at all; a massive particle coasts through the vacuum at constant velocity forever. A crowd also has a rest frame, while the Higgs vacuum is Lorentz-invariant: no experiment can tell whether you are at rest relative to it. And the analogy says nothing about the most striking fact, that the gauge boson gains a third polarization. The superconductor of the next section, where the medium does have a rest frame, is the better analogy, because it is the same mathematics. Finally, the Higgs field gives masses to the elementary particles, not to the matter around us: about 99% of the mass of a proton is the energy of the gluon field and quark motion that QCD confines inside it.

#### Exercises

**Exercise 12.18.** Verify that `|D_μφ|²` is invariant under `φ → e^{iα(x)}φ`, `A_μ → A_μ − ∂_μα/e`, and show that in the polar parametrization the transformation is `h → h`, `π → π + vα`. Hence show that `A + ∂π/(ev)` is gauge-invariant.

<details><summary>Answer</summary>

The first part is the computation `D_μφ → e^{iα}D_μφ` above; the phase cancels in `|D_μφ|²`. Multiplying `φ = (v + h)e^{iπ/v}/√2` by `e^{iα}` changes the phase from `π/v` to `π/v + α`, so `π → π + vα` and `h` is unchanged. Then `A + ∂π/(ev) → A − ∂α/e + ∂π/(ev) + v∂α/(ev) = A + ∂π/(ev)`. The massive vector field of unitary gauge is the gauge-invariant combination of the original fields.

</details>

**Exercise 12.19.** Find the `hhAA` coupling for `e = 0.3`, and show that it depends on `e` alone, not on `v` or `λ`.

<details><summary>Answer</summary>

From `½e²(v + h)²A²`, the `h²A²` coefficient is `½e² = 0.045`, as Example 12.17 found numerically. It equals `m_A²/(2v²)` but contains no `v` when written in terms of the coupling: it is the seagull term of scalar electrodynamics, `e²|φ|²A²`, evaluated on the real field `h/√2`.

</details>

**Exercise 12.20.** Count the degrees of freedom of the Abelian Higgs model before and after symmetry breaking.

<details><summary>Answer</summary>

Before: a complex scalar (2 real fields) and a massless photon (2 polarizations, Chapter 8), total 4. After: the real scalar `h` (1) and a massive vector (3 polarizations), total 4. The would-be Goldstone has become the third polarization. A counting that came out differently would signal an error, since a change of variables cannot create or destroy degrees of freedom.

</details>

### 12.3.2 The Superconductor

The Higgs mechanism was understood first, though not under that name, in superconductors. A superconductor expels magnetic fields from its interior (the Meissner effect), and the field that leaks in decays over a characteristic length. In relativistic language the photon inside a superconductor has a mass.

#### The Meissner Effect as a Photon Mass

In a superconductor, electrons bind into Cooper pairs of charge `2e`, and below the critical temperature the pairs condense into a single macroscopic quantum state, described by a complex order parameter `ψ` with a Mexican-hat free energy. This is the Ginzburg–Landau theory, and it is the non-relativistic, static version of the Abelian Higgs model, with `ψ` for `φ` and `2e` for `e`. Inside the condensate the photon obeys, in unitary gauge, the field equation of a massive vector field, `∂_μF^{μν} + m_A²A^ν = 0` (the Proca equation), which follows from varying `−¼F² + ½m_A²A²`. In a static situation its spatial part reads

    ∇ × B = −m_A² A.

This is Ampère's law with the supercurrent `J = −m_A²A`, which is London's equation. Take the curl of both sides and use `∇ · B = 0`, so that `∇ × (∇ × B) = −∇²B`:

    ∇²B = m_A² B.

At the flat surface of a superconductor filling `x > 0`, a field parallel to the surface therefore decays as `B(x) = B(0) e^{−m_A x}`. The *London penetration depth* is the inverse photon mass,

    λ_L = 1/m_A     (= ħ/(m_A c) in ordinary units).

A massless photon would obey `∇²B = 0` and could penetrate a field-free region with a constant or linearly varying field. A massive one cannot reach farther than its Compton wavelength, just as the Yukawa potential of a massive exchanged particle falls off exponentially over its Compton wavelength (Chapter 1). The Meissner effect is the statement that magnetic fields, like the weak force, are short-ranged when the gauge boson is massive.

**Example 12.18** (The penetration depth is the inverse photon mass). The program solves `−B″ + m_A²B = 0` on `[0, 12]` with `B(0) = 1` and `B(12) = 0`. It builds the matrix with `qft.fd_hamiltonian`, whose kinetic term `−(1/2m)d²/dx²` is `−d²/dx²` for `m = ½`, and solves the linear system. It then converts two typical penetration depths into photon masses with `ħc = 197.327 MeV fm`:

```text
--- Example 12.18: The penetration depth is the inverse photon mass
static field in the condensate, -B'' + m_A^2 B = 0 with m_A = 1.5: B(1/m_A) = 0.36788 (e^-1 = 0.36788), decay length 0.66667 (1/m_A = 0.66667)
lambda_L = 50 nm  ->  m_A c^2 = hbar c/lambda_L = 3.9465 eV
lambda_L = 100 nm  ->  m_A c^2 = hbar c/lambda_L = 1.9733 eV
```

The field falls by `e` at `x = 1/m_A`, and the log-slope gives the decay length to five digits. Superconductors have penetration depths of tens to hundreds of nanometres, so the photon inside them weighs a few electronvolts: about `5 × 10⁻¹¹` of the `W` mass, but a mass all the same, produced by the same mechanism.

#### Coherence Length and the Two Types

The Higgs mode has its own length scale. A disturbance of the modulus of the condensate, the `h` field, heals over the distance `1/m_h`. Ginzburg–Landau theory defines the *coherence length* `ξ` so that `m_h = √2/ξ`, and the ratio of the two lengths is the Ginzburg–Landau parameter

    κ = λ_L/ξ = m_h/(√2 m_A).

In the Abelian Higgs model `m_h = √2μ = √(2λ)v` and `m_A = ev`, so `κ = √λ/e`: the vev drops out, and `κ` measures the strength of the scalar self-coupling against the gauge coupling.

The value of `κ` decides how a superconductor responds to a strong magnetic field. Consider a wall between a normal region, where the field has entered and the condensate is destroyed, and a superconducting region. On the superconducting side the condensate recovers over `ξ`, which costs condensation energy, and the field is expelled over `λ_L`, which gains magnetic energy. If `ξ` is longer than `λ_L` (small `κ`), the cost wins: walls have positive energy, and the superconductor expels the field entirely until it fails all at once. That is a *type I* superconductor. If `λ_L` is longer (large `κ`), walls have negative energy, and the field enters as a lattice of thin flux tubes, each carrying one quantum of flux, as Abrikosov showed: a *type II* superconductor. The exact boundary is `κ = 1/√2`, that is, `m_h = m_A`. In particle-physics language: the superconductor is type II when the Higgs boson is heavier than the photon.

**Example 12.19** (Type I or type II?). The program takes `μ = 1`, finds `v` and `m_h` from the O(2) Hessian, `m_A` from the mass matrix, and forms `κ` for two parameter sets:

```text
--- Example 12.19: Type I or type II?
  e     lambda   m_A = e v    m_h = sqrt(2 lambda) v   kappa = m_h/(sqrt2 m_A)   type
  0.5   0.1      1.5811       1.4142                  0.6325                   I
  0.2   0.5      0.2828       1.4142                  3.5355                   II
```

In both rows `m_h = √2μ = 1.4142`, independent of `λ`, because `v` adjusts. The first set has `κ = √0.1/0.5 = 0.63 < 0.71`, a photon slightly heavier than the Higgs: type I. The second has a light photon and `κ = 3.5`: type II. Most technologically useful superconductors, such as those in the magnets of MRI scanners and particle accelerators, are of type II, because the flux-tube state survives to much higher fields.

#### Exercises

**Exercise 12.21.** In the Abelian Higgs model with `e = 0.3` and `λ = 0.1`, find `m_A/m_h`. Which type of superconductor is this?

<details><summary>Answer</summary>

`m_A/m_h = ev/(√(2λ)v) = e/√(2λ) = 0.3/√0.2 = 0.6708`. The Higgs is heavier than the photon, so `κ = m_h/(√2 m_A) = √λ/e = 1.0541 > 1/√2`: type II. The program confirms both numbers from the mass matrix and the Hessian. In words, the coherence length `√2/m_h` is shorter than the penetration depth `1/m_A`, so the field can enter in thin tubes whose cores cost little condensation energy.

</details>

**Exercise 12.22.** What photon mass corresponds to a penetration depth of 100 nm? Conversely, what penetration depth would a photon mass of 1 eV produce?

<details><summary>Answer</summary>

`m_A = ħc/λ_L = 197.327 MeV fm/(10⁸ fm) = 1.9733 eV`. A mass of 1 eV gives `λ_L = ħc/(1 eV) = 197.3 nm`. The handy form is `ħc = 197.327 eV nm`.

</details>

### 12.3.3 Where It Fails: The Goldstones Are Eaten

Goldstone's theorem seemed to promise a massless scalar for every broken generator, and the Abelian Higgs model has none. The theorem has not been violated; its assumptions have. The proof of Section 12.2.1 used a global symmetry, with the same transformation everywhere. A local symmetry turns the would-be Goldstone into a gauge artefact, a field that a choice of gauge removes, and its physical degree of freedom reappears as the longitudinal polarization of the massive vector.

#### Where the Goldstone Went

A massless photon has two polarizations, both transverse to its momentum (Chapter 8). A massive vector boson has three. In its rest frame the three are the three directions of space, rotated into each other by the rest-frame rotations, so they form a spin-1 triplet. For a boson moving along `z` with four-momentum `k = (E, 0, 0, |k|)` and `E² = |k|² + m²`, the two transverse vectors `(0, 1, 0, 0)` and `(0, 0, 1, 0)` survive, and the third is the *longitudinal* polarization

    ε_L = (|k|, 0, 0, E)/m,

fixed by the conditions `k·ε_L = 0` (the Lorenz condition `∂·A = 0`, which follows from the Proca equation) and `ε_L·ε_L = −1`. The three together satisfy the completeness relation

    Σ_λ ε_λ^μ ε_λ^{ν*} = −g^{μν} + k^μk^ν/m²,

the massive version of the photon's polarization sum.

At high energy the longitudinal vector grows. Its components are of order `E/m`, and

    ε_L^μ = k^μ/m + O(m/E).

The leading term is a pure gradient: in position space, `k^μ/m` multiplies a plane wave as `∂^μ(…)/m`. That is precisely the form of the eaten Goldstone in `A′ = A + ∂π/(ev)`. At energies far above `m`, the longitudinal vector boson *behaves like* the Goldstone boson it ate. This is the *Goldstone boson equivalence theorem*: an amplitude with longitudinal `W` or `Z` bosons at high energy equals, up to corrections of order `m/E`, the amplitude with the corresponding Goldstone scalars. It is how the eaten Goldstones make themselves felt in collider physics.

**Example 12.20** (Polarizations of a massive vector). For `m = 1.5` and three momenta the program checks the orthogonality and normalization of `ε_L` with `qft.minkowski_dot`, its approach to `k/m`, the completeness relation, and the rank of the projector `δ^μ_ν − k^μk_ν/m²`:

```text
--- Example 12.20: Polarizations of a massive vector
|k| =     2: k.eps_L = 0, eps_L.eps_L = -1.000000, eps_L^0 = 1.3333, eps_L - k/m = -0.333333(1,0,0,-1)  [-m/(E+|k|) = -0.333333]
|k| =    20: k.eps_L = 0, eps_L.eps_L = -1.000000, eps_L^0 = 13.3333, eps_L - k/m = -0.037447(1,0,0,-1)  [-m/(E+|k|) = -0.037447]
|k| =   200: k.eps_L = 0, eps_L.eps_L = -1.000000, eps_L^0 = 133.3333, eps_L - k/m = -0.003750(1,0,0,-1)  [-m/(E+|k|) = -0.003750]
sum over 3 polarizations = -g + k k/m^2: True; eigenvalues of delta^mu_nu - k^mu k_nu/m^2: 0, 1, 1, 1
```

The difference `ε_L − k/m` is exactly `−m/(E + |k|)` times `(1, 0, 0, −1)`, so it shrinks like `m/(2E)` while `ε_L` itself grows like `|k|/m`. The projector onto physical polarizations has three unit eigenvalues and one zero (the direction `k`): three degrees of freedom, as counted in Exercise 12.20.

#### R_ξ Gauges and Unphysical Goldstones

Unitary gauge makes the particle content obvious, but its propagator for the massive vector,

    −i(g_{μν} − k_μk_ν/m_A²)/(k² − m_A²),

does not fall off at large `k` because of the `k_μk_ν/m_A²` term, which makes loop calculations hard to control. 't Hooft's `R_ξ` gauges are the remedy. Instead of removing `π`, add the gauge-fixing term

    ℒ_gf = −(1/2ξ)(∂_μA^μ − ξ ev π)²,

with a free parameter `ξ`. Expanding the square gives three pieces. The term `−(1/2ξ)(∂·A)²` is the usual covariant gauge fixing of Chapter 8. The cross term `ev π ∂_μA^μ` equals `−ev A^μ∂_μπ` up to a total derivative, and cancels the mixing term `ev A^μ∂_μπ` exactly; that is why the gauge-fixing function was chosen this way. The last piece, `−½ξe²v²π²`, gives the would-be Goldstone a mass

    m_π² = ξ m_A².

The vector propagator becomes

    −i/(k² − m_A²) · [g_{μν} − (1 − ξ)k_μk_ν/(k² − ξm_A²)],

which falls like `1/k²` for any finite `ξ`. The price is that both this propagator and the Goldstone propagator have a pole at `k² = ξm_A²`, a mass that depends on an arbitrary choice and so cannot belong to a physical particle. Partial fractions show how the pieces fit together:

    [g − (1 − ξ)kk/(k² − ξm²)]/(k² − m²) = (g − kk/m²)/(k² − m²) + (kk/m²)/(k² − ξm²).

The first term is the unitary-gauge propagator, with only the physical pole. The second carries the unphysical pole, and in any physical amplitude it cancels against the exchange of the Goldstone (and, in general, of the Faddeev–Popov ghosts, the subject of a second course in quantum field theory). The value of `ξ` interpolates between Landau gauge (`ξ = 0`, a massless Goldstone, as in Goldstone's theorem), Feynman–'t Hooft gauge (`ξ = 1`, everything with mass `m_A` and the simplest propagators), and unitary gauge (`ξ → ∞`, the Goldstone infinitely heavy and gone).

**Example 12.21** (The R_ξ propagator: a physical pole and a gauge pole). The program evaluates both sides of the partial-fraction identity as `4 × 4` matrices at a random off-shell momentum, for `m_A = 1.5` and three values of `ξ`:

```text
--- Example 12.21: The R_xi propagator: a physical pole and a gauge pole
m_A = 1.5, off-shell k^2 = -7.802917
  xi = 0: Goldstone and gauge pole at k^2 = xi m_A^2 = 0.0000 (mass 0.0000); R_xi = unitary + pole term to 1e-12: True
  xi = 1: Goldstone and gauge pole at k^2 = xi m_A^2 = 2.2500 (mass 1.5000); R_xi = unitary + pole term to 1e-12: True
  xi = 3: Goldstone and gauge pole at k^2 = xi m_A^2 = 6.7500 (mass 2.5981); R_xi = unitary + pole term to 1e-12: True
```

The Goldstone "mass" `√ξ m_A` takes any value we like, which is the clearest possible sign that it is not a particle. The physical content, the pole at `m_A²` with three polarizations, is the same in every gauge.

A deeper statement stands behind this. Elitzur (1975) proved that a local symmetry can never be spontaneously broken: the expectation value of any gauge-non-invariant quantity, such as `⟨φ⟩`, vanishes unless a gauge is fixed. The "vev" is therefore a statement about a gauge-fixed description, and "spontaneously broken gauge symmetry" is a convenient name for a phase in which the gauge boson is massive. What is physical is gauge-invariant: the masses, the spectrum, and quantities such as `⟨φ†φ⟩`. The name *Higgs mechanism* is the honest one.

#### Exercises

**Exercise 12.23.** Show in detail that the cross term of `ℒ_gf` cancels the `A`–`π` mixing, and find the mass of `π` in Feynman–'t Hooft gauge for `e = 0.3`, `v = 5`.

<details><summary>Answer</summary>

`−(1/2ξ)(∂·A − ξevπ)² = −(1/2ξ)(∂·A)² + evπ∂_μA^μ − ½ξe²v²π²`. Integrating by parts, `evπ∂_μA^μ = ∂_μ(evπA^μ) − evA^μ∂_μπ`, and the total derivative drops out of the action. The remaining `−evA^μ∂_μπ` cancels the `+evA^μ∂_μπ` from `|D_μφ|²`. With `ξ = 1` the Goldstone mass is `m_A = ev = 1.5`, the same as the vector, as in the second row of Example 12.21.

</details>

**Exercise 12.24.** A longitudinal `W` boson has energy 1 TeV. Estimate the size of the components of `ε_L` and explain why a theory of massive vector bosons *without* a Higgs boson runs into trouble at high energy.

<details><summary>Answer</summary>

`E/m_W = 1000/80.377 = 12.44`, so `ε_L` has components of about 12. An amplitude with two longitudinal bosons in and two out contains four factors of `ε_L`, which naively grows like `(E/m_W)⁴`; gauge cancellations reduce this to `(E/m_W)²`, about 155 here. Without the Higgs boson that growth survives and violates the unitarity limit on partial waves at around a TeV. Exchange of the Higgs boson cancels the remaining growth, which is why a Higgs boson, or something like it, had to appear below about a TeV.

</details>

