## 12.3 The Higgs Mechanism

Gauge a symmetry, then hide it, and the massless Goldstone boson and the massless gauge boson combine into one massive vector boson. This sub chapter works it out for a complex scalar coupled to electromagnetism, meets the same mathematics in a superconductor, and explains where the Goldstone went.

### 12.3.1 Gauging the U(1)

The complex scalar of [§2.3.3](02-classical-fields.md#233-the-u1-charge-of-the-complex-field) has the global symmetry `φ → e^{iα}φ`, with the particle number as its Noether charge. [§8.1.3](08-photons.md#813-minimal-coupling) showed how to make such a symmetry local: replace derivatives by covariant ones, with a gauge field that absorbs the derivative of the phase.

#### The Abelian Higgs Model

The *Abelian Higgs model* is

    ℒ = (D_μφ)*(D^μφ) − V(φ) − ¼F_{μν}F^{μν},     D_μ = ∂_μ + ieA_μ,     V = −μ²|φ|² + λ|φ|⁴,

invariant under `φ → e^{iα(x)}φ`, `A_μ → A_μ − ∂_μα/e`, because then `D_μφ → e^{iα}D_μφ`. Gauge invariance is the freedom to choose a reference phase independently at each point, with the gauge field as the device that compares phases at neighbouring points, as the vector potential does for a charged particle (the advanced quantum mechanics book, §5.4.2). With `φ = (φ₁ + iφ₂)/√2` the potential is the O(2) hat of Section 12.1, so `|φ| = v/√2` at the minimum with `v = μ/√λ`. Parametrize the field by modulus and phase,

    φ(x) = (1/√2)(v + h(x)) e^{iπ(x)/v}.

Then `D_μφ = (e^{iπ/v}/√2)[∂_μh + i(v + h)(∂_μπ/v + eA_μ)]`, and the phase drops out of

    |D_μφ|² = ½(∂_μh)² + ½(v + h)²(∂_μπ/v + eA_μ)².

To quadratic order the second term is `½(∂π)² + evA^μ∂_μπ + ½e²v²A_μA^μ`. The last piece is a mass term `½m_A²A²` with

    m_A = ev,

the middle piece mixes `A` with `π`, and `h` keeps `m_h = √2μ`.

For several gauge fields, `|D_μΦ|²` with `D_μ = ∂_μ − iΣ_a A^a_μX_a` (generators `X_a` including their couplings) contains `Φ₀†X_aX_bΦ₀ A^aA^b`. Only the symmetric part survives the sum, and a real vector's mass term is `½M²_{ab}A^aA^b`, so

    M²_{ab} = Φ₀†{X_a, X_b}Φ₀.

This is `qft.gauge_boson_mass_matrix`. The sign of the coupling (`+ie` in this book's QED, `−ig` in the electroweak theory) drops out, since `M²` is quadratic in the couplings.

**Example 12.14** (The photon mass in the Abelian Higgs model). With `X = e` and `Φ₀ = v/√2`, `M² = 2e²·v²/2 = e²v²`. The program repeats it with the vacuum rephased by `e^{0.9i}`:

```text
--- Example 12.14: The photon mass in the Abelian Higgs model
```

The mass is `ev = 1.5` wherever on the brim the vacuum sits: the phase of the vacuum is now a choice of gauge, and a mass is gauge-invariant. The notebook plots `m_A` against `e`: straight lines through the origin.

#### Unitary Gauge and Couplings Proportional to Mass

Choose the gauge transformation `α = −π/v`. It makes `φ = (v + h)/√2` real everywhere and shifts the gauge field to `A′_μ = A_μ + ∂_μπ/(ev)`. In this *unitary gauge*

    ℒ = ½(∂h)² − V(h) − ¼F′_{μν}F′^{μν} + ½e²(v + h)² A′_μA′^μ.

The field `π` has vanished. It was only the local phase of `φ`, which a gauge transformation sets to zero everywhere, and through `A′ = A + ∂π/(ev)` it now lives inside the massive vector. The gauge boson has *eaten* the Goldstone. Counting degrees of freedom: a complex scalar (2) and a massless photon (2) before, a real scalar (1) and a massive vector (3) after.

The unitary-gauge Lagrangian also fixes every interaction of `h`. Expanding `½e²(v + h)²A′²` and `V(h) = λv²h² + λvh³ + ¼λh⁴ + const`:

    hAA:  e²v = m_A²/v,     hhAA:  ½e² = m_A²/(2v²),     h³:  λv = m_h²/(2v),     h⁴:  ¼λ = m_h²/(8v²).

At fixed `v`, every coupling of the Higgs boson is proportional to a mass squared. That is how the boson discovered at CERN in 2012 was identified: it couples to each particle in proportion to its mass (for fermions, the mass itself).

**Example 12.15** (Couplings proportional to masses). The program fits a quartic to the potential along the radial direction and differentiates `m_A²(v + h)` from the mass matrix, for `μ = 2`, `λ = 0.5`, `e = 0.3`:

```text
--- Example 12.15: Couplings proportional to masses
```

The fitted coefficients reproduce the table. The Higgs self-couplings are not new parameters: once `m_h` and `v` are known, they are predicted, and measuring the `h³` coupling through Higgs pair production tests the shape of the potential.

A popular analogy, used in 1993 to explain the mechanism to a British science minister, pictures the Higgs field as a crowd at a party that clusters around a celebrity and slows her down. It conveys one true thing: mass comes from interacting with something that fills space, more interaction meaning more mass. Its limits are as important. A crowd exerts *friction* and brings a moving body to rest; the Higgs vacuum gives *inertia*, resistance to acceleration, with no drag, and a massive particle coasts forever. A crowd has a rest frame; the Higgs vacuum is Lorentz-invariant. The analogy says nothing about the new longitudinal polarization. And the Higgs field gives masses to elementary particles, not to everyday matter: about 99% of a proton's mass is QCD field energy. The superconductor of the next section, with the same mathematics, is the better picture.

#### Exercises

**Exercise 12.12.** Show that in the polar parametrization the gauge transformation is `h → h`, `π → π + vα`, and hence that `A + ∂π/(ev)` is gauge-invariant.

<details><summary>Answer</summary>

Multiplying `φ = (v + h)e^{iπ/v}/√2` by `e^{iα}` changes the phase to `π/v + α`. Then `A + ∂π/(ev) → A − ∂α/e + ∂π/(ev) + ∂α/e`. The massive vector of unitary gauge is the gauge-invariant combination of the original fields.

</details>

**Exercise 12.13.** Find the `hhAA` coupling for `e = 0.3`, and show that it depends on `e` alone.

<details><summary>Answer</summary>

From `½e²(v + h)²A²` the `h²A²` coefficient is `½e² = 0.045`, as Example 12.15 found. It comes from the seagull term `e²|φ|²A²` of scalar electrodynamics with `|φ|² = (v + h)²/2`, and contains no `v` or `λ`.

</details>

### 12.3.2 The Superconductor

The Higgs mechanism was first understood, under another name, in superconductors, which expel magnetic fields (the Meissner effect). In relativistic language the photon inside a superconductor has a mass.

#### The Meissner Effect as a Photon Mass

Electrons bind into Cooper pairs of charge `2e`, which condense into one macroscopic state with a complex order parameter and a Mexican-hat free energy. This Ginzburg–Landau theory is the static, non-relativistic Abelian Higgs model with `2e` for `e`. Varying `−¼F² + ½m_A²A²` gives the Proca equation `∂_μF^{μν} + m_A²A^ν = 0`, whose static spatial part is

    ∇ × B = −m_A² A,

Ampère's law with the supercurrent `J = −m_A²A`: London's equation. Taking the curl and using `∇ · B = 0`,

    ∇²B = m_A² B,

so a field at the surface of a superconductor filling `x > 0` decays as `e^{−m_A x}`. The *London penetration depth* is the inverse photon mass, `λ_L = 1/m_A` (`ħ/(m_A c)` in ordinary units), just as the Yukawa potential of a massive particle falls off over its Compton wavelength ([§1.1.2](01-why-fields.md#112-compton-wavelengths-and-cross-sections)). Magnetic fields in a superconductor are short-ranged for the same reason the weak force is.

**Example 12.16** (The penetration depth is the inverse photon mass). The program solves `−B″ + m_A²B = 0` on `[0, 12]` with `B(0) = 1`, `B(12) = 0`, using `qft.fd_hamiltonian` with mass `½` so that its kinetic term is `−d²/dx²`, and converts two penetration depths with `ħc = 197.327 MeV fm`:

```text
--- Example 12.16: The penetration depth is the inverse photon mass
```

The field falls by `e` at `x = 1/m_A`. Real penetration depths of tens to hundreds of nanometres mean a photon of a few electronvolts, about `5 × 10⁻¹¹` of the `W` mass, but a mass from the same mechanism.

#### Coherence Length and the Two Types

The Higgs mode has its own length: a disturbance of the condensate's modulus heals over `1/m_h`. Ginzburg–Landau theory defines the *coherence length* `ξ` by `m_h = √2/ξ`, and the Ginzburg–Landau parameter is

    κ = λ_L/ξ = m_h/(√2 m_A) = √λ/e,

using `m_h = √(2λ)v` and `m_A = ev`. At a wall between a normal region (field in, condensate destroyed) and a superconducting one, the condensate recovers over `ξ`, costing condensation energy, while the field is expelled over `λ_L`, gaining magnetic energy. If `ξ` is longer (small `κ`), walls cost energy and the field is expelled completely until superconductivity fails at once: *type I*. If `λ_L` is longer, walls have negative energy and the field enters as a lattice of flux tubes, each carrying one flux quantum, as Abrikosov showed: *type II*. The boundary is `κ = 1/√2`, that is `m_h = m_A`. A superconductor is type II when its Higgs is heavier than its photon.

**Example 12.17** (Type I or type II?). With `μ = 1`, the program takes `v` and `m_h` from the O(2) Hessian and `m_A` from the mass matrix:

```text
--- Example 12.17: Type I or type II?
```

`m_h = √2μ` in both rows, since `v` adjusts to `λ`. The first set has a photon slightly heavier than the Higgs, `κ = 0.63`: type I. The second has a light photon, `κ = 3.5`: type II, the kind used in the magnets of MRI scanners and accelerators, because flux tubes survive to high fields.

#### Exercises

**Exercise 12.14.** In the Abelian Higgs model with `e = 0.3` and `λ = 0.1`, find `m_A/m_h`. Which type of superconductor is this?

<details><summary>Answer</summary>

`m_A/m_h = ev/(√(2λ)v) = e/√(2λ) = 0.6708`. The Higgs is heavier than the photon, `κ = √λ/e = 1.0541 > 1/√2`: type II. The coherence length `√2/m_h` is shorter than the penetration depth `1/m_A`, so flux tubes with small cores are cheap. The program gets both numbers from the mass matrix and the Hessian.

</details>

**Exercise 12.15.** What photon mass corresponds to a penetration depth of 100 nm, and what depth to a photon mass of 1 eV?

<details><summary>Answer</summary>

With `ħc = 197.327 eV nm`: `m_A = 1.9733 eV` for 100 nm, and `λ_L = 197.3 nm` for 1 eV.

</details>

### 12.3.3 Where It Fails: The Goldstones Are Eaten

Goldstone's theorem seemed to promise a massless scalar for every broken generator, and the Abelian Higgs model has none. The proof of Section 12.2.1 assumed a global symmetry. A local symmetry makes the would-be Goldstone a gauge artefact, and its degree of freedom reappears as the longitudinal polarization of the massive vector.

#### Where the Goldstone Went

A massless photon has two transverse polarizations ([§8.1.2](08-photons.md#812-gauge-invariance-and-degrees-of-freedom)); a massive vector has three, the three directions of space in its rest frame. For `k = (E, 0, 0, |k|)` with `E² = |k|² + m²`, the third is the *longitudinal* polarization

    ε_L = (|k|, 0, 0, E)/m,

fixed by `k·ε_L = 0` (the Lorenz condition, which follows from the Proca equation) and `ε_L·ε_L = −1`. Together the three satisfy `Σ_λ ε_λ^μ ε_λ^{ν*} = −g^{μν} + k^μk^ν/m²`. At high energy

    ε_L^μ = k^μ/m + O(m/E),

and the leading term is a pure gradient, `∂^μ(…)/m` in position space, exactly the form of the eaten Goldstone in `A′ = A + ∂π/(ev)`. Far above `m`, the longitudinal vector behaves like the Goldstone it ate. This is the *Goldstone boson equivalence theorem*: amplitudes with longitudinal `W` or `Z` bosons at high energy equal those with the corresponding Goldstone scalars, up to corrections of order `m/E`.

**Example 12.18** (Polarizations of a massive vector). For `m = 1.5` the program checks `ε_L` with `qft.minkowski_dot`, its approach to `k/m`, the completeness relation, and the projector `δ^μ_ν − k^μk_ν/m²`:

```text
--- Example 12.18: Polarizations of a massive vector
```

`ε_L − k/m` is exactly `−m/(E + |k|)(1, 0, 0, −1)`, shrinking like `m/(2E)` while `ε_L` grows like `|k|/m`. The projector has three unit eigenvalues: three physical polarizations.

#### R_ξ Gauges and Unphysical Goldstones

Unitary gauge makes the particle content plain, but its propagator `−i(g_{μν} − k_μk_ν/m_A²)/(k² − m_A²)` does not fall at large `k`, which makes loops hard to control. 't Hooft's `R_ξ` gauges add instead

    ℒ_gf = −(1/2ξ)(∂_μA^μ − ξ ev π)².

At `v = 0` this is the gauge-fixing term of [§8.3.1](08-photons.md#831-feynman-gauge-and-states-of-negative-norm), with the same `ξ`. The cross term `evπ∂_μA^μ` equals `−evA^μ∂_μπ` up to a total derivative and cancels the mixing exactly; the last term gives the would-be Goldstone a mass `m_π² = ξm_A²`. The vector propagator becomes

    −i/(k² − m_A²) · [g_{μν} − (1 − ξ)k_μk_ν/(k² − ξm_A²)],

which falls like `1/k²` for finite `ξ` and reduces at `m_A = 0` to the photon propagator of [§8.3.3](08-photons.md#833-the-photon-propagator). Partial fractions separate its poles:

    [g − (1 − ξ)kk/(k² − ξm²)]/(k² − m²) = (g − kk/m²)/(k² − m²) + (kk/m²)/(k² − ξm²).

The first term is the unitary-gauge propagator with the physical pole. The second has a pole at the gauge-dependent mass `√ξ m_A`, shared by the Goldstone, and in physical amplitudes these unphysical poles cancel (together, in general, with the ghosts of a second course in quantum field theory). Landau gauge `ξ = 0` has a massless Goldstone, as Goldstone's theorem says; Feynman–'t Hooft gauge `ξ = 1` gives everything the mass `m_A`; unitary gauge `ξ → ∞` removes the Goldstone.

**Example 12.19** (The R_ξ propagator: a physical pole and a gauge pole). Both sides of the identity as `4 × 4` matrices at a random off-shell momentum:

```text
--- Example 12.19: The R_xi propagator: a physical pole and a gauge pole
```

A "mass" that takes any value we choose is not a particle's. Behind this lies Elitzur's theorem (Elitzur 1975): a local symmetry cannot be spontaneously broken, and `⟨φ⟩` vanishes unless a gauge is fixed. The vev is a statement about a gauge-fixed description; what is physical are gauge-invariant quantities such as the masses and `⟨φ†φ⟩`. "Higgs mechanism" is the honest name.

#### Exercises

**Exercise 12.16.** Show that the cross term of `ℒ_gf` cancels the `A`–`π` mixing, and find the mass of `π` in Feynman–'t Hooft gauge for `e = 0.3`, `v = 5`.

<details><summary>Answer</summary>

`−(1/2ξ)(∂·A − ξevπ)² = −(1/2ξ)(∂·A)² + evπ∂_μA^μ − ½ξe²v²π²`, and `evπ∂_μA^μ = ∂_μ(evπA^μ) − evA^μ∂_μπ`. The total derivative drops out and `−evA^μ∂_μπ` cancels the `+evA^μ∂_μπ` of `|D_μφ|²`. For `ξ = 1`, `m_π = m_A = 1.5`, as in Example 12.19.

</details>

**Exercise 12.17.** A longitudinal `W` has energy 1 TeV. How large are the components of `ε_L`, and why does a theory of massive vectors without a Higgs boson fail at high energy?

<details><summary>Answer</summary>

`E/m_W = 1000/80.377 = 12.44`. Four factors of `ε_L` make longitudinal `WW` scattering grow naively like `(E/m_W)⁴`; gauge cancellations leave `(E/m_W)²`, about 155. Without the Higgs that growth violates the unitarity bound near a TeV; Higgs exchange cancels it, which is why a Higgs boson, or something like it, had to appear below about a TeV.

</details>

