# Chapter 9 — Quantum Electrodynamics at Tree Level

Quantum electrodynamics (QED) is the theory of electrons, positrons and photons, and of any charged particle insofar as only its charge matters. It is the most precisely tested theory in physics and the simplest interacting gauge theory, the template on which the weak and strong interactions are built. Every ingredient is already on the table: [Chapter 7](07-dirac-field.md) gave the Dirac field with its spinors, spin sums and traces; [Chapter 8](08-photons.md) the photon and the rule `Σε^με^{ν*} → −g^{μν}`; [Chapter 5](05-feynman-diagrams.md) the Feynman diagrams of Wick's theorem; [Chapter 6](06-scattering.md) the road from amplitudes to cross sections. This chapter puts the pieces together.

The first sub chapter derives the interaction `−eψ̄γ^μψA_μ` from a local phase symmetry and reads off the Feynman rules by doing the Wick contractions once, for a real process. The second and third compute that process, `e⁺e⁻ → μ⁺μ⁻`, from start to finish. It has a single diagram, so nothing distracts from the technique: sixteen spin amplitudes, spin sums turned into traces, the massless limit, the cross section `σ = 4πα²/(3s) = 86.85 nb/s[GeV²]`, the `1 + cos²θ` distribution explained by helicity, and the threshold region. The fourth replaces the muon by a quark and obtains `R = N_c Σ Q_q²`, whose measured value showed that quarks come in three colours.

Afterwards you will be able to write the amplitude of any tree-level QED diagram, square and spin-sum it by brute force or with traces, and turn it into a rate at a collider, and you will know where tree level stops being right: for quarks without colour, near the Z, and near threshold. [Chapter 10](10-compton-mott-bhabha.md) applies the same rules to Compton, Mott and Bhabha scattering, where several diagrams interfere; [Chapter 11](11-running-alpha.md) goes to one loop.

Throughout, `ħ = c = 1`, energies are in GeV, the metric is `(+, −, −, −)`. The γ-matrices are in the Dirac representation,

    γ⁰ = ( 1   0 ),   γⁱ = (  0   σⁱ ),   γ⁵ = iγ⁰γ¹γ²γ³ = ( 0  1 ),
         ( 0  −1 )          ( −σⁱ  0  )                   ( 1  0 )

written in 2 × 2 blocks, with `ε^{0123} = +1` wherever a trace with `γ⁵` appears. Spinors are normalized to `ūu = 2m` and `v̄v = −2m`, and one-particle states to `⟨p|q⟩ = 2E_p(2π)³δ³(p − q)`. Charge is in Heaviside–Lorentz units, so `α = e²/4π ≈ 1/137.036`. The chapter uses the `qft.py` functions `qed_cm_kinematics`, `ee_mumu_msq_spinors`, `ee_mumu_msq_traces`, `ee_mumu_msq_massless`, `ee_mumu_dcs`, `ee_mumu_sigma` and `r_ratio`, with [Chapter 7](07-dirac-field.md)'s spinors and [Chapter 6](06-scattering.md)'s phase space. The program `book/examples/ch09.py` checks every number below; the notebook `notebooks/ch09-qed-tree-level.ipynb` draws the distributions.

## 9.1 The Theory and Its Feynman Rules

For QED the Lagrangian is almost forced on us: take the free Dirac and Maxwell Lagrangians and demand that the phase of the electron field may be chosen independently at every point. This sub chapter derives the resulting interaction, extracts the Feynman rules from Wick's theorem, and learns to read a diagram as a formula.

### 9.1.1 Minimal Coupling

The coupling between matter and light could in principle be any Lorentz-invariant product of `ψ`, `ψ̄` and `A_μ`. A symmetry singles out one.

#### The Gauge Principle

The free Dirac Lagrangian of [Chapter 7](07-dirac-field.md), `ℒ = ψ̄(iγ^μ∂_μ − m)ψ`, is unchanged by a constant phase, `ψ → e^{iλ}ψ`, because `ψ̄ → e^{−iλ}ψ̄` and the phases cancel. By Noether's theorem ([§7.2.1](07-dirac-field.md#721-the-lagrangian-and-the-hamiltonian), with the recipe of [§2.3.1](02-classical-fields.md#231-symmetries-and-conserved-currents) and its rotation `e^{−iλ}`) this global symmetry gives the conserved current `j^μ = ψ̄γ^μψ`, up to a conventional sign, and the conserved charge `Q = ∫d³x ψ†ψ`, the number of electrons minus the number of positrons.

Now let the phase depend on position, `ψ → e^{iλ(x)}ψ` (we keep `α` for the fine-structure constant). The mass term is still invariant, but the derivative is not:

    ∂_μ(e^{iλ}ψ) = e^{iλ}(∂_μψ + i(∂_μλ)ψ).

A derivative compares the field at two neighbouring points; if the phase convention differs between them, the comparison picks up the change of convention along with the real change of the field. The remedy is a field that records the convention, a *connection*, and is subtracted out. Define the **covariant derivative** and let the new field shift with the convention:

    D_μ = ∂_μ + ieA_μ,    ψ → e^{iλ(x)}ψ,   A_μ → A_μ − (1/e)∂_μλ.

Then `D_μψ → (∂_μ + ieA_μ − i∂_μλ)(e^{iλ}ψ) = e^{iλ}D_μψ`: the covariant derivative transforms like `ψ` itself, and `ψ̄(iγ^μD_μ − m)ψ` is invariant. The field `A_μ` needs a kinetic term of its own, and the only gauge-invariant, Lorentz-invariant one with two derivatives is the Maxwell term of [§8.1.3](08-photons.md#813-minimal-coupling), `−¼F_{μν}F^{μν}`, unchanged because partial derivatives commute. The result is the QED Lagrangian:

    ℒ = ψ̄(iγ^μD_μ − m)ψ − ¼F_{μν}F^{μν} = ℒ_Dirac + ℒ_Maxwell − e ψ̄γ^μψ A_μ.

The substitution `∂_μ → D_μ` is **minimal coupling**. Picture a country where every town sets its own clocks. Comparing times in two towns needs a table of offsets between neighbours, and with it the comparison works whatever each town chooses. The gauge field is that table for the phase of `ψ`; a gauge transformation resets the clocks and updates the table. If the offsets around a closed loop of towns do not add up to zero, something physical is present: for `A_μ` it is the field strength `F_{μν}`, a flux through the loop. Gauge invariance is a redundancy of description, the one that leaves two physical photon polarizations out of four components in [§8.1.2](08-photons.md#812-gauge-invariance-and-degrees-of-freedom).

Here `e` is the electron's charge, `e = −|e|` as in Peskin and Schroeder (1995); at tree level only `e²` appears. In Heaviside–Lorentz units the Coulomb potential is `e₁e₂/(4πr)` and `α = e²/4π`, so `|e| = √(4πα) = 0.3028`. Each vertex costs a power of `e`, and each closed loop adds two vertices and a `1/(16π²)`, a factor `e²/(16π²) = α/4π` times numbers of order one and logarithms, so diagrams without loops (**tree diagrams**) are accurate to a few tenths of a percent.

**Example 9.1** (Gauge covariance at a point). To see the cancellation work numerically, the program takes a plane-wave spinor `ψ = u(p)e^{−ip·x}` of mass 0.5, an arbitrary smooth `A_μ(x)` and an arbitrary gauge function `λ(x)`, and evaluates both sides of `D′_μψ′ = e^{iλ}D_μψ` at a point, with central-difference derivatives. For contrast it also compares `∂_μψ′` with `e^{iλ}∂_μψ`, which differ by `i(∂_μλ)ψ`:

```text
--- Example 9.1: Gauge covariance at a point
|e| = sqrt(4 pi alpha) = 0.30282212
max |D'psi' - e^(i lambda) D psi| over mu and components: < 1e-8
max |d psi' - e^(i lambda) d psi|  (no gauge field):     0.757
```

The first line is the coupling `|e|` quoted above. With the shifted gauge field the two sides agree to the accuracy of the finite differences; without it they differ by `|∂_μλ||ψ|`, which the program checks.

#### The Current That Photons See

The interaction couples `A_μ` to `J^μ = eψ̄γ^μψ`, `e` times the Noether current of the global phase symmetry ([Chapter 2](02-classical-fields.md)), whose conservation [Chapter 8](08-photons.md) needed for consistent Maxwell equations: the field-theory version of the classical `−J^μA_μ`. For a plane wave `ψ = u(p)e^{−ip·x}` the current is the constant four-vector `ū(p)γ^μu(p)`. A moving charge carries a density proportional to its energy (`2E` with the normalization `ūu = 2m`) and a current along its velocity, so we expect `ūγ^μu = 2p^μ`, the **Gordon identity** at zero momentum transfer, for either spin and for `v` spinors alike.

**Example 9.2** (The current of a plane wave). The program builds `u(p, s)` and `v(p, s)` with `qft.dirac_spinor_u` and `qft.dirac_spinor_v` ([Chapter 7](07-dirac-field.md)'s Dirac-representation spinors) for `m = 0.5` and an arbitrary momentum, and evaluates the currents:

```text
--- Example 9.2: The current of a plane wave
p = (1.392839, 0.3, -0.4, 1.2),  m = 0.5
  s = 0: u-bar gamma u = (+2.785678, +0.600000, -0.800000, +2.400000)
         v-bar gamma v = (+2.785678, +0.600000, -0.800000, +2.400000)
  s = 1: u-bar gamma u = (+2.785678, +0.600000, -0.800000, +2.400000)
         v-bar gamma v = (+2.785678, +0.600000, -0.800000, +2.400000)
2p = (+2.785678, +0.600000, -0.800000, +2.400000)
```

The current is `2p^μ` for each spin: density `2E`, times velocity `p/E` for the space components. In the forward direction spin plays no role; it enters when the particle turns or annihilates. Exercise 9.3 derives the result by hand.

#### Exercises

**Exercise 9.1.** Show that the interaction term `−eψ̄γ^μψA_μ` alone is *not* invariant under the gauge transformation, and that its change cancels the change of the Dirac kinetic term `ψ̄iγ^μ∂_μψ`.

<details><summary>Answer</summary>

Under `ψ → e^{iλ}ψ` the kinetic term changes by `ψ̄iγ^μ(i∂_μλ)ψ = −(∂_μλ)ψ̄γ^μψ`. Under `A_μ → A_μ − ∂_μλ/e` the interaction changes by `−eψ̄γ^μψ(−∂_μλ/e) = +(∂_μλ)ψ̄γ^μψ`. The two changes cancel. Neither term is invariant on its own; only the combination `ψ̄iγ^μD_μψ` is.

</details>

**Exercise 9.2.** Write the Coulomb potential energy of an electron and a proton a distance `r` apart in Heaviside–Lorentz natural units, and evaluate it in eV at `r = 1 Å`, using `ħc = 197.327 MeV·fm`.

<details><summary>Answer</summary>

`V = −e²/(4πr) = −α/r`, and restoring units `V = −αħc/r = −(197.327 MeV·fm)/(137.036 × 10⁵ fm) = −14.40 eV`. This is the familiar `e²/(4πε₀r)` of SI units: Heaviside–Lorentz units are SI units with `ε₀ = 1`.

</details>

**Exercise 9.3.** Use the Dirac equations `p̸u = mu`, `ūp̸ = mū`, `p̸v = −mv` and `v̄p̸ = −mv̄` to show that `ūγ^μu = 2p^μ` and `v̄γ^μv = 2p^μ` for `m ≠ 0`. (Hint: write `γ^μ` sandwiched between spinors as half of `γ^μp̸ + p̸γ^μ`, divided by `±m`.)

<details><summary>Answer</summary>

For `u`: `ūγ^μu = (1/m)ūγ^μp̸u = (1/m)ūp̸γ^μu`, so `ūγ^μu = (1/2m)ū{γ^μ, p̸}u = (1/2m)·2p^μ·ūu = (p^μ/m)(2m) = 2p^μ`, using `{γ^μ, γ^ν} = 2g^{μν}`. For `v`, both Dirac equations carry `−m`: `v̄γ^μv = −(1/2m)v̄{γ^μ, p̸}v = −(p^μ/m)v̄v = −(p^μ/m)(−2m) = 2p^μ`. The negative norm `v̄v = −2m` and the negative mass in the `v` equation cancel, so the antiparticle current points the same way as the particle current, as Example 9.2 shows.

</details>

### 9.1.2 From Wick's Theorem to Feynman Rules

The Feynman rules (Feynman 1949) are not extra postulates: they are what Wick's theorem makes of the Dyson series. The cleanest way to learn them is to do the calculation once, for a real process.

#### The Second-Order Term

Take an electron `p₁` and positron `p₂` in, a muon `p₃` and antimuon `p₄` out. The muon is a second Dirac field `ψ_μ` with the same charge, so `H_I = e(ψ̄_eγ^νψ_e + ψ̄_μγ^νψ_μ)A_ν = H_e + H_μ` (minus `ℒ_int`, which has no time derivatives). By [§5.3.3](05-feynman-diagrams.md#533-connected-diagrams-and-vacuum-bubbles) and [§6.2.3](06-scattering.md#623-what-contributes-to-m) the amplitude comes from the connected, amputated part of

    ⟨μ⁻(p₃)μ⁺(p₄)| T exp(−i∫d⁴z H_I(z)) |e⁻(p₁)e⁺(p₂)⟩.

The first-order term has one vertex, which cannot destroy an electron pair and create a muon pair at once. The second-order term is

    ((−i)²/2!) ∫d⁴x d⁴y ⟨μ⁻μ⁺| T{H_I(x)H_I(y)} |e⁻e⁺⟩.

Expand `(H_e + H_μ)(H_e + H_μ)`. `H_eH_e` cannot produce muons and `H_μH_μ` cannot absorb electrons. The cross terms `H_e(x)H_μ(y)` and `H_μ(x)H_e(y)` are equal after renaming `x ↔ y`, so together they cancel the `1/2!`: the `1/n!` of the Dyson series cancels against the `n!` ways of assigning vertices to their roles. In `φ⁴` ([§5.3.2](05-feynman-diagrams.md#532-symmetry-factors)) a `1/4!` per vertex also cancelled against relabellings of identical lines; the three QED fields at a vertex are all different, so there is no such factor and tree diagrams have no symmetry factors.

**Example 9.3** (Which second-order terms contribute). The counting is simple enough to enumerate:

```text
--- Example 9.3: Which second-order terms contribute
(H_e + H_mu)^2 has 4 ordered terms: H_exH_e, H_exH_mu, H_muxH_e, H_muxH_mu
terms with one electron vertex and one muon vertex: 2
weight 2/2! = 1
```

What remains is `(−i)²∫d⁴x d⁴y ⟨μ⁻μ⁺|T{H_e(x)H_μ(y)}|e⁻e⁺⟩`. Now apply Wick's theorem. The mode expansion of [§7.4.1](07-dirac-field.md#741-mode-expansion-and-the-sign-problem) has `ψ ⊃ a u e^{−ip·x} + b†v e^{ip·x}` and `ψ̄ ⊃ b v̄ e^{−ip·x} + a†ū e^{ip·x}`. So `ψ_e(x)` annihilates the electron, giving `u(p₁)e^{−ip₁·x}`; `ψ̄_e(x)` annihilates the positron, `v̄(p₂)e^{−ip₂·x}`; `ψ̄_μ(y)` creates the muon, `ū(p₃)e^{ip₃·y}`; and `ψ_μ(y)` creates the antimuon, `v(p₄)e^{ip₄·y}`. The photon fields have no external photon to meet, so they contract into the Feynman propagator of [§8.3.3](08-photons.md#833-the-photon-propagator):

    ⟨0|T A_ν(x)A_λ(y)|0⟩ = ∫d⁴q/(2π)⁴ · (−ig_{νλ})/(q² + iε) · e^{−iq·(y−x)}.

(The integrand is even in `q`; this sign makes `q` flow from `x` to `y`.) The `x` integral gives `(2π)⁴δ⁴(p₁ + p₂ − q)`, fixing the photon momentum, and the `y` integral `(2π)⁴δ⁴(q − p₃ − p₄)`, the overall conservation that [§6.1.2](06-scattering.md#612-the-s-matrix-and-the-invariant-amplitude) strips off to define `M`. What is left is

    iM = (−ie)[v̄(p₂)γ^νu(p₁)] · (−ig_{νλ})/q² · (−ie)[ū(p₃)γ^λv(p₄)],   q² = s.

Multiplying out the factors, `(−ie)²(−i) = ie²`, so

    M = (e²/s)[v̄(p₂)γ^μu(p₁)][ū(p₃)γ_μv(p₄)],    s = (p₁ + p₂)².

Every factor has a picture: the brackets are the vertices, `1/s` is the photon line, the spinors are the external legs. That correspondence is the content of the Feynman rules, and Feynman diagrams are bookkeeping for Wick contractions.

#### The Fermion and Photon Propagators

Our process has no internal fermion line, but every process of [Chapter 10](10-compton-mott-bhabha.md) does. Contracting `ψ(x)` with `ψ̄(y)` gives

    ⟨0|T ψ(x)ψ̄(y)|0⟩ = ∫d⁴p/(2π)⁴ · i(p̸ + m)/(p² − m² + iε) · e^{−ip·(x−y)}.

It is the scalar propagator of [§4.3.2](04-propagators.md#432-retarded-feynman-and-advanced) times the matrix `p̸ + m`. On shell, `p̸ + m = Σ_s uū`: the line carries every spin state. Off shell, `(p̸ − m)(p̸ + m) = p̸p̸ − m² = p² − m²`, because `p̸p̸ = p_μp_ν·½{γ^μ, γ^ν} = p²`. So

    i(p̸ + m)/(p² − m²) = i/(p̸ − m),

the inverse of the Dirac operator, as a Green's function must be. The `iε` is the small friction of [§4.3.3](04-propagators.md#433-feynmans-reading-and-the-vacuum) that picks the causal direction: positive frequencies forward in time, negative ones backward.

The photon propagator in Feynman gauge is `−ig_{μν}/(q² + iε)`; in a general covariant gauge the numerator is `−i(g_{μν} − (1 − ξ)q_μq_ν/q²)`, and the extra term drops out of physical amplitudes ([§9.1.3](#913-reading-a-diagram)). The sign makes the spatial, physical components propagate like a scalar; only the timelike one has the "wrong" sign of covariant quantization ([Chapter 8](08-photons.md)).

**Example 9.4** (The fermion propagator inverts the Dirac operator). The program takes an off-shell momentum and `m = 0.4`, builds `p̸` with `qft.feynman_slash`, and checks both identities:

```text
--- Example 9.4: The fermion propagator inverts the Dirac operator
p^2 = 0.4300, m^2 = 0.1600  (off shell)
(pslash - m)(pslash + m) = 0.2700 x identity: max deviation < 1e-14
(pslash - m) S_F(p) = i x identity: True
```

`(p̸ − m)(p̸ + m)` is a multiple of the identity although `p̸` is a full 4 × 4 matrix, so the numerator `p̸ + m` is a convenient way to write `(p̸ − m)⁻¹`.

#### Fermion Signs

Fermion fields anticommute ([§7.4.1](07-dirac-field.md#741-mode-expansion-and-the-sign-problem)), so moving one fermion operator past another costs `−1`. Two consequences show up in the rules:

- **Closed fermion loops** carry a factor `−1` and a trace over spinor indices. To close a loop, the last `ψ̄` must be brought round past an odd number of fermion fields to meet the first `ψ`, which costs one sign; and the matrices around the loop, joined end to end, give a trace.
- **Diagrams that differ by exchanging two identical fermions** carry a relative sign. In Bhabha scattering `e⁻e⁺ → e⁻e⁺` ([§10.4.1](10-compton-mott-bhabha.md#1041-two-diagrams-and-a-fermi-sign)) the s-channel annihilation diagram and the t-channel scattering diagram contract the same external fields in different orders and come with opposite signs.

The overall sign of one amplitude is a convention; only relative signs between diagrams are physical, and `e⁺e⁻ → μ⁺μ⁻` has a single diagram.

**Example 9.5** (Fermion operators anticommute). `qft.jordan_wigner_annihilators(2)` builds two fermion annihilation operators on the four-dimensional Fock space of two modes. Creating two fermions in opposite orders gives:

```text
--- Example 9.5: Fermion operators anticommute
b1+ b2+ |0> = [0. 0. 0. 1.]
b2+ b1+ |0> = [ 0.  0.  0. -1.]
sum = 0.0   |b1+ b1+ |0>| = 0.0
```

The two orderings give the same state with opposite signs, and `(b₁†)²|0⟩ = 0`: the Pauli principle. Wick's theorem for fermions inherits a sign for every exchange.

#### Exercises

**Exercise 9.4.** For Bhabha scattering, `e⁻(p₁)e⁺(p₂) → e⁻(p₃)e⁺(p₄)`, there is only one field. Which contractions of `T{H_e(x)H_e(y)}` contribute, and how many tree diagrams are there?

<details><summary>Answer</summary>

Each vertex must take part in either annihilating (`e⁻e⁺ → γ`) or scattering (`e⁻ → e⁻γ` or `e⁺ → e⁺γ`). Two patterns survive: the s-channel one, where `x` absorbs both incoming particles and `y` emits both outgoing ones, and the t-channel one, where `x` connects `p₁ → p₃` and `y` connects `p₂ → p₄`. Each appears twice (`x ↔ y`), cancelling the `1/2!`. So there are two diagrams, with a relative minus sign from the order of the fermion operators. [Chapter 10](10-compton-mott-bhabha.md) computes them.

</details>

**Exercise 9.5.** A closed loop of four fermion propagators appears in light-by-light scattering. Explain where its factor `−1` comes from, in the language of operator orderings.

<details><summary>Answer</summary>

Write the vertices as `(ψ̄Aψ)(ψ̄Aψ)(ψ̄Aψ)(ψ̄Aψ)` and contract each `ψ` with the next vertex's `ψ̄`. The first three contractions pair adjacent fields; the last pairs the final `ψ` with the first `ψ̄`, which must move past the other seven fermion fields, an odd number of exchanges: `−1`. The spinor indices close into a trace.

</details>

### 9.1.3 Reading a Diagram

A diagram is a formula drawn as a picture. This section collects the rules and checks two of their consequences.

#### External Lines and Spinor Chains

The Feynman rules of QED for `iM`, in Feynman gauge, are:

| Element | Factor |
|---|---|
| vertex | `−ieγ^μ`, four-momentum conserved |
| internal photon of momentum `q` | `−ig_{μν}/(q² + iε)` |
| internal fermion of momentum `p` (along the arrow) | `i(p̸ + m)/(p² − m² + iε)` |
| incoming fermion / outgoing fermion | `u(p)` / `ū(p)` |
| incoming antifermion / outgoing antifermion | `v̄(p)` / `v(p)` |
| incoming photon / outgoing photon | `ε_μ(k)` / `ε*_μ(k)` |
| closed fermion loop | `−1` and a trace |
| loop momentum | `∫d⁴ℓ/(2π)⁴` |

with a relative `−1` between diagrams that differ by exchanging identical fermions. A fermion whose charge is `Q` times the electron's has the vertex `−ieQγ^μ`. The muon has `Q = 1`, so its vertex is the electron's. A quark of electric charge `Q_q` in units of the proton charge (`+2/3` or `−1/3`) has `Q = −Q_q`; since only `Q²` enters `|M|²` at tree level, the sign never matters in this chapter. Quarks are the subject of [§9.4](#94-quarks-colour-and-the-r-ratio).

The fermion arrow follows electron number: into the diagram on an incoming electron, out of it on an incoming positron. The γ-matrices along a line do not commute, and the rule is: **read each fermion line backwards, against the arrow.** Each line becomes a chain `ū…u`, `v̄…u`, `ū…v` or `v̄…v`, a row spinor times matrices times a column spinor: a complex number. Our electron line runs from the incoming electron through the vertex to the incoming positron; read backwards it is `v̄(p₂)γ^μu(p₁)`. The muon line gives `ū(p₃)γ^νv(p₄)`.

Picture the annihilating pair as a pulse of current: `v̄(p₂)γ^μu(p₁)` plays the role of the virtual photon's polarization vector. With zero total momentum and spin along the beam, it should look like the polarization of a spin-1 object with `J_z = ±1`, `ε_± ∝ (0, 1, ±i, 0)`.

**Example 9.6** (The annihilating pair as a circularly polarized source). The program evaluates `v̄(p₂, s₂)γ^μu(p₁, s₁)` at `√s = 20 GeV`, with massless electrons along `±z` and spins quantized along `z` (`s = up` or `dn`). The positron spinor `v(p, s)` of the module describes a positron whose physical spin is `s`:

```text
--- Example 9.6: The annihilating pair as a circularly polarized source
  e- spin up, e+ spin up: v-bar gamma u / (2E) = (+0.000+0.000i, +1.000+0.000i, +0.000+1.000i, +0.000+0.000i)
  e- spin dn, e+ spin dn: v-bar gamma u / (2E) = (+0.000+0.000i, -1.000+0.000i, +0.000+1.000i, +0.000+0.000i)
  e- spin up, e+ spin dn: v-bar gamma u / (2E) = (+0.000+0.000i, +0.000+0.000i, +0.000+0.000i, +0.000+0.000i)
|M|/e^2 for all spins up at theta = 0: 2.000000  (= 1 + cos 0)
```

Both spins up (`J_z = +1`) give `2E(0, 1, i, 0)`, a circularly polarized `J_z = +1` source; both down give the other circular polarization; opposite spins (`J_z = 0`) give nothing, which [§9.3.2](#932-why-1--cos²θ-helicity) explains as conservation of chirality. For muons emitted forward with spins up, `|M| = 2e²`, the value at `θ = 0` of `e²(1 + cos θ)` ([§9.3.2](#932-why-1--cos²θ-helicity)).

#### Gauge Independence

The term `(1 − ξ)q_μq_ν/q²` of the photon propagator contracts with the currents at the two ends of the line, so it vanishes if each current is conserved in momentum space:

    q_μ v̄(p₂)γ^μu(p₁) = v̄(p₂)(p̸₁ + p̸₂)u(p₁) = v̄(p₂)(m − m)u(p₁) = 0,

using the Dirac equations `p̸₁u(p₁) = mu(p₁)` and `v̄(p₂)p̸₂ = −mv̄(p₂)`. This is the **Ward identity** of [§8.3.2](08-photons.md#832-the-ward-identity) in its simplest form: `∂_μJ^μ = 0` becomes `q_μJ^μ = 0`, and every `q_μq_ν` term, and every polarization proportional to `q`, drops out.

**Example 9.7** (Gauge independence of the amplitude). The program evaluates `q_μ v̄γ^μu` for all four electron spin pairs at `√s = 0.5 GeV`, `cos θ = 0.3`, with physical masses, and then recomputes all sixteen amplitudes with the general-gauge propagator for `ξ = 0` (Landau gauge) and `ξ = 3`:

```text
--- Example 9.7: Gauge independence of the amplitude
max |q_mu v-bar gamma^mu u| over the 4 electron spin pairs: < 1e-12
max change of M/e^2 between xi = 1 and xi = 0, 3:          < 1e-12
```

The current is conserved, so the amplitude is independent of `ξ`, and we may use the simplest choice, `ξ = 1`. Were the current not conserved (say, unequal electron and positron masses), the `ξ` dependence would survive and the theory would be inconsistent.

#### Exercises

**Exercise 9.6.** Repeat the argument of the gauge-independence topic for the muon current `ū(p₃)γ^νv(p₄)`, contracted with `q = p₃ + p₄`.

<details><summary>Answer</summary>

`ū(p₃)(p̸₃ + p̸₄)v(p₄) = ū(p₃)(m_μ − m_μ)v(p₄) = 0`, using `ū(p₃)p̸₃ = m_μū(p₃)` and `p̸₄v(p₄) = −m_μv(p₄)`.

</details>

**Exercise 9.7.** In Example 9.6, which current would you predict for an electron with spin down and a positron with spin up? Translate the spins into helicities first.

<details><summary>Answer</summary>

The electron moves along `+z`, so spin down is helicity `−½`: left-handed. The positron moves along `−z`, so spin up along `z` is helicity `−½` as well: also left-handed. The total `J_z` is zero and, as [§9.3.2](#932-why-1--cos²θ-helicity) shows, a vector vertex annihilates a massless pair only when the two helicities are opposite. The current vanishes, like the printed up–down row; the program checks this pair too.

</details>

## 9.2 Electron–Positron Annihilation into Muons: The Squared Amplitude

The process `e⁻e⁺ → μ⁻μ⁺` is the hydrogen atom of QED calculations: one diagram, no identical particles, nothing inessential. It is also the standard candle of electron–positron colliders, against which other rates are quoted. This sub chapter turns `M = (e²/s)[v̄₂γ^μu₁][ū₃γ_μv₄]` into the spin-averaged `|M|²` three ways, by explicit spinors, by numerical traces and by traces done by hand, and checks that they agree.

### 9.2.1 One Diagram, Sixteen Amplitudes

Each of the four particles has two spin states, so there are `2⁴ = 16` amplitudes. This section sets up the kinematics and computes all sixteen.

#### Kinematics in the Centre-of-Mass Frame

In the centre-of-mass (CM) frame, with the electron moving along `+z` and the muon emitted at angle `θ` in the `x–z` plane, each particle has energy `E = √s/2` and

    p₁ = (E, 0, 0, |p_i|),   p₂ = (E, 0, 0, −|p_i|),
    p₃ = (E, |p_f| sin θ, 0, |p_f| cos θ),   p₄ = (E, −|p_f| sin θ, 0, −|p_f| cos θ),

with `|p_i| = √(E² − m_e²)` and `|p_f| = √(E² − m_μ²)`. This is what `qft.qed_cm_kinematics(sqrt_s, m_in, m_out, theta)` returns. The Mandelstam variables of [§6.4.1](06-scattering.md#641-mandelstam-invariants) are `s = (p₁ + p₂)² = 4E²`, `t = (p₁ − p₃)²` and `u = (p₁ − p₄)²`. Expanding `t`,

    t = m_e² + m_μ² − 2p₁·p₃ = m_e² + m_μ² − 2(E² − |p_i||p_f| cos θ),

and `u` is the same with `cos θ → −cos θ`. Only two are independent, since `s + t + u = 2m_e² + 2m_μ²` (Exercise 9.8): `s` is the squared energy available, `−t` the squared momentum handed from the electron to the muon, `−u` the same for the antimuon.

**Example 9.8** (Kinematics in the centre-of-mass frame). At `√s = 0.5 GeV`, `cos θ = 0.3`, with the physical masses from `qft.LEPTON_MASSES_GEV`:

```text
--- Example 9.8: Kinematics in the centre-of-mass frame
  p1 = (+0.250000, +0.000000, +0.000000, +0.249999)   p^2 = 2.611199e-07
  p2 = (+0.250000, +0.000000, +0.000000, -0.249999)   p^2 = 2.611199e-07
  p3 = (+0.250000, +0.216139, +0.000000, +0.067973)   p^2 = 1.116369e-02
  p4 = (+0.250000, -0.216139, -0.000000, -0.067973)   p^2 = 1.116369e-02
s = 0.250000  t = -0.079850  u = -0.147822  GeV^2
s + t + u = 0.02232791 = 2 m_e^2 + 2 m_mu^2 = 0.02232791
```

Each `p²` is its particle's squared mass; `t` and `u` are negative, as they must be at physical angles, and the program checks `t` against the closed form.

#### The Spin Table

The module's `qft.dirac_spinor_u(p3, m, s)` and `qft.dirac_spinor_v(p3, m, s)` give the spinors of [§7.2.2](07-dirac-field.md#722-plane-wave-spinors-u-and-v),

    u(p, s) = ( √(E + m) χ_s,  (σ·p) χ_s/√(E + m) ),    v(p, s) = iγ²u(p, s)*,

with `χ₀ = (1, 0)` (spin up along `z`) and `χ₁ = (0, 1)` (spin down). This `v` describes an antiparticle of physical spin `s`, because charge conjugation, `ψ → iγ²ψ*`, swaps particle and antiparticle without turning the spin. `qft.ee_mumu_msq_spinors` forms, for each spin label, the currents `j_e^μ = v̄(p₂)γ^μu(p₁)` and `j_μ^μ = ū(p₃)γ^μv(p₄)`, contracts them and squares; its inner loop is

```python
amp = e**2 / s * (j_e @ METRIC @ j_m)
total += abs(amp) ** 2
```

with `METRIC` lowering one index; the function returns `total / 4`. The `¼` averages over the four initial spin states of unpolarized beams, and the unmeasured final spins are summed: average over what you do not prepare, sum over what you do not observe.

**Example 9.9** (Sixteen spin amplitudes at 20 GeV). The program prints the full table of `|M|²/e⁴` at `√s = 20 GeV`, `cos θ = 0.6`:

```text
--- Example 9.9: Sixteen spin amplitudes at 20 GeV
  e-  e+  |  mu- mu+:  up,up    up,dn    dn,up    dn,dn    (|M|^2/e^4)
  up  up  |           1.8680   0.2256   0.2256   0.4010
  up  dn  |           0.0000   0.0000   0.0000   0.0000
  dn  up  |           0.0000   0.0000   0.0000   0.0000
  dn  dn  |           0.4010   0.2256   0.2256   1.8680
sum/4 = 1.36007145;  entries below 1e-6: 8
after a boost along y (rapidity 0.7): sum/4 = 1.36007145;  up,up -> up,up entry = 1.5252
```

Half the table vanishes: the rows with opposite spins along `z` have `J_z = 0`, the pairs that Example 9.6 found cannot annihilate (their entries are of order `m_e²/s ~ 10⁻⁹`). Each surviving row sums to about `2.72 = 2(1 + cos²θ)`, so the average is `1.36` up to a muon-mass term ([§9.2.3](#923-three-methods-one-number)). How a row splits over its four entries has no simple meaning, since the muon spins are quantized along `z`, not along the flight direction; [§9.3.2](#932-why-1--cos²θ-helicity) redoes the table with helicities. The spin sum, unlike a single entry, is a Lorentz scalar: the last line boosts all four momenta and finds the sum unchanged while the first entry moves, a useful test of any amplitude code.

#### Exercises

**Exercise 9.8.** Prove `s + t + u = m₁² + m₂² + m₃² + m₄²` for any `1 + 2 → 3 + 4`, using `p₄ = p₁ + p₂ − p₃`.

<details><summary>Answer</summary>

`s + t + u = (p₁ + p₂)² + (p₁ − p₃)² + (p₁ − p₄)² = 3m₁² + m₂² + m₃² + m₄² + 2p₁·(p₂ − p₃ − p₄)`. With `p₃ + p₄ = p₁ + p₂`, the last term is `2p₁·(−p₁) = −2m₁²`, which leaves `m₁² + m₂² + m₃² + m₄²`.

</details>

**Exercise 9.9.** Why is the spin-averaged `|M|²` `¼Σ|M|²` and not `(1/16)Σ|M|²`? What would you compute for a polarized beam of electrons, all with spin up along `z`, colliding with unpolarized positrons?

<details><summary>Answer</summary>

The `¼` is the probability of each initial spin state. The final spins are not averaged, because each final state is a separate outcome and their probabilities add. With polarized electrons, the electron spin is fixed: `½Σ_{s₂,s₃,s₄}|M(up, s₂, s₃, s₄)|²`. In Example 9.9 that is half the first two rows' sum, `½(2.72 + 0) = 1.36`; at this energy only the positron spin up contributes.

</details>

### 9.2.2 Spin Sums and Traces

Sixteen amplitudes are easy for a computer but give numbers, not formulas, and grow fast with more legs. The **trace technique** (Casimir's trick) does the spin sum once and for all.

#### Closing the Spinor Chains into Traces

Write `M = (e²/s) a^μ b_μ` with `a^μ = v̄₂γ^μu₁` and `b_μ = ū₃γ_μv₄`. The complex conjugate of a chain is the reversed chain, because `(v̄₂γ^μu₁)* = u₁†γ^{μ†}γ⁰†v₂ = ū₁γ^μv₂`, using `γ^{μ†} = γ⁰γ^μγ⁰`. So

    |M|² = (e⁴/s²) [v̄₂γ^μu₁][ū₁γ^νv₂] [ū₃γ_μv₄][v̄₄γ_νu₃].

With indices, the first pair is `v̄₂_a γ^μ_{ab} u₁_b ū₁_c γ^ν_{cd} v₂_d`. Summing over `s₁` replaces `u₁_b ū₁_c` by `(p̸₁ + m_e)_{bc}`, by the **completeness relation** of [§7.2.3](07-dirac-field.md#723-spin-sums-and-completeness)

    Σ_s u(p, s)ū(p, s) = p̸ + m,   Σ_s v(p, s)v̄(p, s) = p̸ − m.

Summing over `s₂` replaces `v₂_d v̄₂_a` by `(p̸₂ − m_e)_{da}`. The indices now close, `a → b → c → d → a`, into a trace:

    Σ_{s₁,s₂} [v̄₂γ^μu₁][ū₁γ^νv₂] = Tr[(p̸₂ − m_e)γ^μ(p̸₁ + m_e)γ^ν].

The muon chain closes the same way. With the `¼` average,

    ¼Σ|M|² = (e⁴/4s²) Tr[(p̸₂ − m_e)γ^μ(p̸₁ + m_e)γ^ν] Tr[(p̸₃ + m_μ)γ_μ(p̸₄ − m_μ)γ_ν].

A sum over spin states has become a product of known 4 × 4 matrices: rather than counting votes ballot by ballot, we read the total off a tally sheet, and the completeness relation is that sheet.

**Example 9.10** (Completeness relations). The program checks both relations with `qft.dirac_spin_sum` for `m = 0.7` and an arbitrary momentum:

```text
--- Example 9.10: Completeness relations
max |sum u u-bar - (pslash + m)| = < 1e-14
max |sum v v-bar - (pslash - m)| = < 1e-14
Tr sum u u-bar = 2.800000 = 4m
```

The sign in `p̸ − m` comes from `v̄v = −2m` and is the commonest sign error in hand calculations. `qft.ee_mumu_msq_traces` builds exactly these matrices:

```python
a = feynman_slash(p2) - m_e * one
b = feynman_slash(p1) + m_e * one
c = feynman_slash(p3) + m_mu * one
d = feynman_slash(p4) - m_mu * one
le = np.array([[np.trace(a @ g[m] @ b @ g[n]) for n in range(4)] for m in range(4)])
lm = np.array([[np.trace(c @ g[m] @ d @ g[n]) for n in range(4)] for m in range(4)])
```

and contracts `le^{μν}` with `lm_{μν}`.

#### The Trace Theorems

The traces by hand need a few identities, all from the Clifford algebra `{γ^μ, γ^ν} = 2g^{μν}` (the advanced quantum mechanics book, §12.2.1, and [§7.3.1](07-dirac-field.md#731-the-trace-theorems)) and the cyclicity of the trace:

- `Tr 1 = 4`.
- Odd numbers of γ-matrices trace to zero: insert `1 = γ⁵γ⁵`, anticommute one `γ⁵` through the `n` matrices and cycle it back, giving `Tr = (−1)ⁿ Tr`.
- `Tr γ^μγ^ν = ½Tr{γ^μ, γ^ν} = 4g^{μν}`, by cyclicity.
- `Tr γ^μγ^νγ^ργ^σ = 4(g^{μν}g^{ρσ} − g^{μρ}g^{νσ} + g^{μσ}g^{νρ})`. Anticommute `γ^μ` to the right end and use cyclicity (Exercise 9.10).
- With `γ⁵ = iγ⁰γ¹γ²γ³` and `ε^{0123} = +1`: `Tr γ⁵ = 0`, `Tr γ^μγ^νγ⁵ = 0`, and `Tr γ^μγ^νγ^ργ^σγ⁵ = −4iε^{μνρσ}`.

The sign of the last identity depends on the definitions of `γ⁵` and `ε^{0123}`, on which textbooks differ, so check a book's conventions before borrowing its `γ⁵` traces; a numerical check settles the sign.

**Example 9.11** (The trace theorems, with γ⁵). The program evaluates every trace of two, three and four Dirac-representation γ-matrices, and all 256 traces with `γ⁵`, against the formulas:

```text
--- Example 9.11: The trace theorems, with gamma^5
Tr 1 = 4;  Tr g^m g^n = 4 g^mn: max error < 1e-14
Tr of 3 gammas: max |.| < 1e-14;  Tr of 4 gammas vs 4(gg - gg + gg): max error < 1e-14
Tr g^0 g^1 g^2 g^3 g^5 = +0-4i  = -4i eps^0123 with eps^0123 = +1
all 256 Tr g^m g^n g^r g^s g^5 vs -4i eps^mnrs: max error < 1e-14
```

The `γ⁵` trace is not needed in pure QED, which does not distinguish left from right; it appears with the weak interaction ([§9.4.2](#942-where-tree-level-qed-stops)), and it is where parity violation lives in a trace calculation.

#### Contracting the Two Tensors

Now do the electron trace by hand. Expand `(p̸₂ − m)γ^μ(p̸₁ + m)γ^ν` into four terms. The terms with one `m` have three γ-matrices and trace to zero. The others give

    Tr[p̸₂γ^μp̸₁γ^ν] − m² Tr[γ^μγ^ν] = 4(p₂^μp₁^ν − g^{μν}(p₂·p₁) + p₂^νp₁^μ) − 4m²g^{μν},

so the **electron tensor** is

    L_e^{μν} = 4[p₂^μp₁^ν + p₁^μp₂^ν − g^{μν}(p₁·p₂ + m_e²)],

and the muon tensor is the same with `p₁, p₂, m_e → p₃, p₄, m_μ` (and indices lowered). Both are symmetric, and both are conserved: `q_μL_e^{μν} = 0` with `q = p₁ + p₂` (Exercise 9.11), the Ward identity again. The contraction of two such tensors, `4[a^μb^ν + b^μa^ν − g^{μν}(a·b + m²)]` and `4[c_μd_ν + d_μc_ν − g_{μν}(c·d + M²)]`, takes four lines. Using `g^{μν}g_{μν} = 4`:

    16[ 2(a·c)(b·d) + 2(a·d)(b·c) − 2(a·b)(c·d + M²) − 2(a·b + m²)(c·d) + 4(a·b + m²)(c·d + M²) ]
      = 32[ (a·c)(b·d) + (a·d)(b·c) + M²(a·b) + m²(c·d) + 2m²M² ].

With `a = p₂`, `b = p₁`, `c = p₃`, `d = p₄`, `m = m_e` and `M = m_μ`, and the prefactor `e⁴/(4s²)`,

    ¼Σ|M|² = (8e⁴/s²)[(p₁·p₃)(p₂·p₄) + (p₁·p₄)(p₂·p₃) + m_μ²(p₁·p₂) + m_e²(p₃·p₄) + 2m_e²m_μ²].

This is the **dot-product formula**. Dropping the electron mass, which is negligible at any collider energy, leaves the form quoted in most textbooks, `(8e⁴/s²)[(p₁·p₃)(p₂·p₄) + (p₁·p₄)(p₂·p₃) + m_μ²(p₁·p₂)]`.

**Example 9.12** (Two tensors and their contraction). At `√s = 0.5 GeV`, `cos θ = 0.3`, the program compares the numerical traces with the closed-form tensors, and the full contraction with the bracket:

```text
--- Example 9.12: Two tensors and their contraction
L_e^(mu nu): numerical trace vs 4[p2 p1 + p1 p2 - g(p1.p2 + m_e^2)]: max error < 1e-14
L_mu^(mu nu): numerical trace vs closed form:                       max error < 1e-14
L_e^(mu nu) L_mu,(mu nu) = 0.3131368073 GeV^4
32[(p1.p3)(p2.p4) + (p1.p4)(p2.p3) + m_mu^2 p1.p2 + m_e^2 p3.p4 + 2 m_e^2 m_mu^2] = 0.3131368073
```

Each tensor has dimension GeV² and the contraction GeV⁴; the `1/s²` makes `|M|²` dimensionless, as a `2 → 2` amplitude must be ([Chapter 6](06-scattering.md)).

#### Exercises

**Exercise 9.10.** Fill in the steps of the four-γ trace: show that `γ^μγ^νγ^ργ^σ = 2g^{μν}γ^ργ^σ − 2g^{μρ}γ^νγ^σ + 2g^{μσ}γ^νγ^ρ − γ^νγ^ργ^σγ^μ`, then take the trace.

<details><summary>Answer</summary>

Use `γ^μγ^α = 2g^{μα} − γ^αγ^μ` three times, moving `γ^μ` one place to the right each time. Taking the trace and using `Tr(γ^νγ^ργ^σγ^μ) = Tr(γ^μγ^νγ^ργ^σ)` gives `2Tr(γ^μγ^νγ^ργ^σ) = 2g^{μν}·4g^{ρσ} − 2g^{μρ}·4g^{νσ} + 2g^{μσ}·4g^{νρ}`, which is the theorem.

</details>

**Exercise 9.11.** Show that `q_μL_e^{μν} = 0` for `q = p₁ + p₂`, using only `p₁² = p₂² = m_e²`.

<details><summary>Answer</summary>

`q_μL_e^{μν}/4 = (q·p₂)p₁^ν + (q·p₁)p₂^ν − q^ν(p₁·p₂ + m²)`. With `q·p₂ = p₁·p₂ + m²` and `q·p₁ = m² + p₁·p₂`, this is `(p₁·p₂ + m²)(p₁^ν + p₂^ν − q^ν) = 0`.

</details>

**Exercise 9.12.** Verify the sign `Tr γ⁰γ¹γ²γ³γ⁵ = −4i` printed in Example 9.11 without any matrices, using only `γ⁵ = iγ⁰γ¹γ²γ³` and `(γ⁵)² = 1`.

<details><summary>Answer</summary>

`γ⁰γ¹γ²γ³ = −iγ⁵`, so `Tr(γ⁰γ¹γ²γ³γ⁵) = −i Tr(γ⁵γ⁵) = −i Tr 1 = −4i`. With `ε^{0123} = +1` this is `−4iε^{0123}`, the sign of the trace theorem in this book's convention.

</details>

### 9.2.3 Three Methods, One Number

We now have three independent routes to one number.

#### Spinors, Traces and the Dot-Product Formula

The three share almost nothing: the spinor sum never forms `p̸ ± m`, the traces never see a spinor, and the formula uses only four-vectors. A wrong normalization, a sign in `Σvv̄` or a misplaced metric would make one disagree with the other two.

**Example 9.13** (Three methods, one number). The program compares the three at three energies: just above the muon pair threshold (`√s = 0.22 GeV`, while `2m_μ = 0.2113 GeV`), at an intermediate energy, and at 20 GeV, with both masses kept everywhere:

```text
--- Example 9.13: Three methods, one number
  sqrt(s)  cos(th)   16 spinor amplitudes   numerical traces   dot-product formula
     0.22   -0.70            1.96055655         1.96055655            1.96055655
     0.50    0.30            1.25254723         1.25254723            1.25254723
    20.00    0.60            1.36007145         1.36007145            1.36007145
```

The columns agree to 12 digits. Near threshold the value at `cos θ = −0.7` is 1.96, not `1 + cos²θ = 1.49`: slow muons are emitted nearly isotropically ([§9.3.3](#933-threshold)).

#### The Massless Limit

At energies far above both masses, drop `m_e` and `m_μ`. Then `s = 2p₁·p₂ = 2p₃·p₄`, `t = −2p₁·p₃ = −2p₂·p₄` and `u = −2p₁·p₄ = −2p₂·p₃`, so `p₁·p₃ = p₂·p₄ = −t/2` and `p₁·p₄ = p₂·p₃ = −u/2`, and the dot-product formula becomes

    ¼Σ|M|² = (8e⁴/s²)[t²/4 + u²/4] = 2e⁴(t² + u²)/s².

This is `qft.ee_mumu_msq_massless`. In the CM frame with massless particles, `t = −(s/2)(1 − cos θ)` and `u = −(s/2)(1 + cos θ)`, so

    t² + u² = (s²/4)[(1 − cos θ)² + (1 + cos θ)²] = (s²/2)(1 + cos²θ),

and

    ¼Σ|M|² = e⁴(1 + cos²θ).

The energy has dropped out: without masses QED has no scale.

How good is the massless limit at 20 GeV? With the muon mass kept and the electron mass dropped, the exact result in the CM frame is (Exercise 9.13)

    ¼Σ|M|²/e⁴ = 1 + r + (1 − r)cos²θ = (1 + cos²θ) + r sin²θ,   r = 4m_μ²/s.

The correction `r sin²θ` is positive. A common shortcut, feeding the *massive* `t, u = m_μ² − (s/2)(1 ∓ β cos θ)` into the massless formula, gives `(1 − r/2)² + (1 − r)cos²θ`, *below* `1 + cos²θ` by about `r(1 + cos²θ)`: it misses the exact answer by `2r − r²/4 ≈ 2r`, several times the correction `r sin²θ` it meant to neglect (`2/sin²θ`, 3.1 times at `cos θ = 0.6`), and with the opposite sign.

**Example 9.14** (The massless limit and its mass corrections). At `√s = 20 GeV`, `cos θ = 0.6`:

```text
--- Example 9.14: The massless limit and its mass corrections
20 GeV, cos 0.6:  exact 1.36007145   massless 2(t^2 + u^2)/s^2 1.359848   1 + cos^2 = 1.36
r = 4 m_mu^2/s = 1.1164e-04
exact - (1 + cos^2)          = 7.1449e-05;  r sin^2   = 7.1448e-05
(1 + cos^2) - massless       = 1.5183e-04;  r(1 + cos^2) = 1.5183e-04
exact - massless             = 2.2328e-04;  2r         = 2.2327e-04
gap / (r sin^2) = 3.125 = 2/sin^2 = 3.125
```

Each difference matches its formula, up to electron-mass terms of order `m_e²/s ~ 10⁻⁹` and terms of order `r²`. The effects are unmeasurably small; the lesson is bookkeeping: the massless formula belongs to massless kinematics, and evaluating it on massive kinematics mixes orders.

#### Exercises

**Exercise 9.13.** Starting from the dot-product formula with `m_e = 0`, derive `¼Σ|M|²/e⁴ = 1 + r + (1 − r)cos²θ` in the CM frame.

<details><summary>Answer</summary>

With `E = √s/2`, `|p_f| = βE`: `p₁·p₂ = s/2`, `p₁·p₃ = p₂·p₄ = E²(1 − β cos θ)`, `p₁·p₄ = p₂·p₃ = E²(1 + β cos θ)`. The bracket is `E⁴[(1 − βc)² + (1 + βc)²] + m_μ²s/2 = E⁴(2 + 2β²c²) + m_μ²s/2`. With `E⁴ = s²/16` and `8/s²` in front: `(1 + β²c²) + 4m_μ²/s = 1 + r + (1 − r)c²`.

</details>

**Exercise 9.14.** Estimate the size of the electron-mass terms in the dot-product formula at `√s = 20 GeV`, and explain why Example 9.13 can still distinguish all three methods to 12 digits.

<details><summary>Answer</summary>

They are of relative order `m_e²/s = (0.000511/20)² ≈ 6.5 × 10⁻¹⁰`. The three methods keep `m_e` exactly, so they agree with each other to rounding (`10⁻¹⁵`), far more precisely than the size of the terms. The comparison tests the algebra, not the approximation.

</details>

## 9.3 The Cross Section, Helicity and Threshold

This sub chapter turns `¼Σ|M|²` into cross sections in laboratory units, explains `1 + cos²θ` from angular momentum, and follows the process down to threshold.

### 9.3.1 The Cross Section

The cross section is the target area one beam particle presents to the other: darts thrown at random hit a board of area `σ` at a rate equal to the flux times `σ`.

#### From |M|² to dσ/dΩ

For a `2 → 2` process in the CM frame, [§6.3.3](06-scattering.md#633-the-cm-cross-section-and-laboratory-units) derived

    dσ/dΩ = |M|² |p_f| / (64π² s |p_i|),

with `|M|²` spin-averaged; `|p_f|/|p_i| = 1` for massless particles. With `¼Σ|M|² = e⁴(1 + cos²θ)` and `e² = 4πα`,

    dσ/dΩ = (4πα)²(1 + cos²θ)/(64π²s) = α²(1 + cos²θ)/(4s).

The rate falls as `1/s`, because without masses the only available area is `1/s`, the squared reduced wavelength. Emission along the beam is twice as likely as at right angles. And the distribution is symmetric under `θ → π − θ`: the muon has no preference for following the electron rather than the positron.

**Example 9.15** (The differential cross section at 20 GeV). The program evaluates `qft.ee_mumu_dcs` at `√s = 20 GeV`, `cos θ = 0.6`, and independently feeds `|M|² = e⁴(1 + cos²θ)` into [Chapter 6](06-scattering.md)'s general function `qft.dsigma_domega_cm`:

```text
--- Example 9.15: The differential cross section at 20 GeV
dsigma/dOmega(cos 0.6) = 4.526365e-08 GeV^-2/sr = 17.6247 pb/sr
from |M|^2 |p_f| / (64 pi^2 s |p_i|) with |M|^2 = e^4(1 + cos^2): 17.6247 pb/sr
forward / 90 degrees = 2.0000
```

The two routes agree, with `1 GeV⁻² = 3.894 × 10⁸ pb`.

#### Integrating and Converting Units

The angular integral is elementary: `∫dΩ (1 + cos²θ) = 2π∫_{−1}^{1}(1 + c²)dc = 2π(2 + 2/3) = 16π/3`. So

    σ(e⁺e⁻ → μ⁺μ⁻) = (α²/4s)(16π/3) = 4πα²/(3s).

In laboratory units, multiply by `(ħc)²`: `1 GeV⁻² = (0.1973 GeV·fm)² = 0.03894 fm² = 0.3894 mb`, with `1 barn = 100 fm² = 10⁻²⁸ m²`.

**Example 9.16** (The total cross section in nanobarns). The program computes `ħc` from the SI values of `ħ`, `c` and the electronvolt, forms the conversion constant, and compares the closed form with a numerical angular integral of `dσ/dΩ`:

```text
--- Example 9.16: The total cross section in nanobarns
hbar c = 197.326980 MeV fm;  1 GeV^-2 = (hbar c)^2 = 0.389379 mb
sigma * s = 86.8545 nb GeV^2 (4 pi alpha^2/3);  quad of 1 + cos^2: 86.8545
sigma(sqrt s = 20 GeV) = 0.2171 nb
```

So

    σ = 86.85 nb / s[GeV²],

or 0.2171 nb at `√s = 20 GeV`. A collider's integrated luminosity is quoted in inverse cross section: `1 pb⁻¹` yields one event of a 1 pb process, so at 20 GeV each `pb⁻¹` holds 217 muon pairs.

#### Exercises

**Exercise 9.15.** Compute `σ(e⁺e⁻ → μ⁺μ⁻)` at the Υ(4S), `√s = 10.58 GeV`.

<details><summary>Answer</summary>

`σ = 86.85/10.58² nb = 0.776 nb`, the muon-pair rate at the B factories. An integrated luminosity of `1 ab⁻¹ = 10⁶ pb⁻¹` contains about `7.8 × 10⁸` muon pairs.

</details>

**Exercise 9.16.** Derive `σ = 4πα²/(3s)` from `dσ/dΩ = α²(1 + cos²θ)/(4s)`, and check the conversion `4πα²/3 = 86.85 nb·GeV²` with `α = 1/137.036` and `1 GeV⁻² = 0.38938 mb`.

<details><summary>Answer</summary>

`∫dΩ(1 + cos²θ) = 16π/3`, so `σ = (α²/4s)(16π/3) = 4πα²/(3s)`. Numerically `4π/(3 × 137.036²) = 2.2306 × 10⁻⁴`, and `2.2306 × 10⁻⁴ × 0.38938 × 10⁶ nb = 86.85 nb`.

</details>

**Exercise 9.17.** At what `√s` is `σ = 1 nb`? At what `√s` would it be `1 fb`?

<details><summary>Answer</summary>

`s = 86.85 GeV²`, `√s = 9.320 GeV`. For 1 fb `= 10⁻⁶ nb`, `s = 8.685 × 10⁷ GeV²` and `√s ≈ 9.3 TeV`, where of course the Z and the weak interaction have long since changed the answer.

</details>

### 9.3.2 Why 1 + cos²θ: Helicity

The traces produce `1 + cos²θ` but do not say why. Angular momentum does.

#### Chirality at a Vector Vertex

The chirality projectors of [§7.3.2](07-dirac-field.md#732-charge-conjugation-parity-and-chirality) are `P_L = (1 − γ⁵)/2` and `P_R = (1 + γ⁵)/2`. They split a Dirac field into `ψ = ψ_L + ψ_R`, and a vector coupling never mixes the two. Since `γ⁵` anticommutes with every `γ^μ`, `ψ̄_L = ψ_L†γ⁰ = ψ†P_Lγ⁰ = ψ̄P_R`, and therefore

    ψ̄_Lγ^μψ_R = ψ̄P_Rγ^μP_Rψ = ψ̄γ^μP_LP_Rψ = 0.

So `ψ̄γ^μψ = ψ̄_Lγ^μψ_L + ψ̄_Rγ^μψ_R`: the photon couples left to left and right to right, while a mass term, `ψ̄ψ = ψ̄_Lψ_R + ψ̄_Rψ_L`, mixes them.

For a massless particle, chirality equals helicity, the spin along the direction of motion. With `m = 0` the Dirac equation `α·p u = Eu` and the identity `α^i = γ⁵Σ^i` (with `Σ^i` the 4 × 4 spin matrices) give `γ⁵u = (Σ·p̂)u`, so a right-chiral particle spins clockwise as seen from behind, helicity `+½`. For the antiparticle the relation is reversed: the right-chiral part of the field creates *left*-handed antiparticles, so a right-handed positron sits in a left-chiral spinor `v`. So `e⁻_R` (helicity `+½`) annihilates only with `e⁺_L`, and `e⁻_L` only with `e⁺_R`: the two spins point the same way along the beam, `J_z = ±1`, as Example 9.6 found.

**Example 9.17** (Helicity spinors are chirality eigenstates at high energy). The program builds helicity spinors (with `χ` an eigenvector of `σ·p̂` instead of `σ_z`, and `v = iγ²u*`) at `√s = 20 GeV` and measures how close each is to the predicted chirality `c`:

```text
--- Example 9.17: Helicity spinors are chirality eigenstates at high energy
  spinor        chirality c   |gamma5 psi - c psi| / |psi|
  u(e-, h=+)    +1            5.11e-05
  u(e-, h=-)    -1            5.11e-05
  v(e+, h=+)    -1            5.11e-05
  v(e+, h=-)    +1            5.11e-05
  u(mu-, h=+)   +1            1.06e-02
  v(mu+, h=+)   -1            1.06e-02
m/E for e: 5.11e-05;  for mu: 1.06e-02
```

The departure is exactly `√(2(1 − |p|/E))`, which is `m/E` to leading order: `5 × 10⁻⁵` for the electron, 1% for the muon (`10⁻⁴` in rates). The antiparticle spinors have the opposite chirality to their helicity, as claimed.

#### Four Helicity Amplitudes

With chirality conserved at both vertices, the sixteen helicity amplitudes reduce to four: the initial pair must be `e⁻_Re⁺_L` or `e⁻_Le⁺_R`, and the final pair `μ⁻_Rμ⁺_L` or `μ⁻_Lμ⁺_R`. Each of the four has a definite angular dependence, fixed by angular momentum (next topic):

    |M(e⁻_Re⁺_L → μ⁻_Rμ⁺_L)|² = |M(e⁻_Le⁺_R → μ⁻_Lμ⁺_R)|² = e⁴(1 + cos θ)²,
    |M(e⁻_Re⁺_L → μ⁻_Lμ⁺_R)|² = |M(e⁻_Le⁺_R → μ⁻_Rμ⁺_L)|² = e⁴(1 − cos θ)².

Averaging, `¼·2e⁴[(1 + cos θ)² + (1 − cos θ)²] = e⁴(1 + cos²θ)`. A muon that keeps the electron's handedness prefers to go forward, one with the opposite handedness backward, and the two preferences add up to a symmetric distribution.

**Example 9.18** (Four helicity amplitudes). With massless particles at `cos θ = 0.6`, the program computes all sixteen helicity amplitudes and prints those that are not zero:

```text
--- Example 9.18: Four helicity amplitudes
  e- e+ -> mu- mu+     |M|^2/e^4
  R  L  ->  R   L        2.560000
  R  L  ->  L   R        0.160000
  L  R  ->  R   L        0.160000
  L  R  ->  L   R        2.560000
nonzero: 4 of 16;  (1 + c)^2 = 2.56, (1 - c)^2 = 0.16;  sum/4 = 1.360000
```

Twelve vanish and four are `(1 ± cos θ)²` exactly; Example 9.9, with spins along `z`, had eight nonzero entries. The helicity basis is the natural one.

#### Rotation Functions

Why `1 + cos θ`? The initial `e⁻_Re⁺_L` has `J_z = +1` along the beam (orbital angular momentum has no component along the motion), the photon makes it `|J = 1, J_z = +1⟩`, and the final `μ⁻_Rμ⁺_L` has `J_n = +1` along its own axis `n̂`. The amplitude is their overlap, a rotation matrix element:

    ⟨J = 1, J_n = +1 | J = 1, J_z = +1⟩ = d¹_{1,1}(θ) = (1 + cos θ)/2,

where `d^j_{m′m}(θ) = ⟨j, m′|e^{−iθJ_y}|j, m⟩` (rotations of angular-momentum states are in the quantum mechanics book, §9.1.3). For `μ⁻_Lμ⁺_R`, `J_n = −1` and the amplitude is `d¹_{1,−1}(θ) = (1 − cos θ)/2`. The forward value fixes the normalization: Example 9.6 found `|M| = 2e²` at `θ = 0`, so `M = 2e²d¹_{1,±1}(θ) = e²(1 ± cos θ)`.

This explains the zeros too: `e⁻_Re⁺_L → μ⁻_Lμ⁺_R` vanishes forward, since `J_z = +1` cannot become `J_z = −1` along the same axis.

**Example 9.19** (Rotation functions d¹). The program builds the spin-1 matrix `J_y` in the basis `m = +1, 0, −1`, exponentiates `−iθJ_y` with SciPy at `cos θ = 0.6`, and compares the first row with the closed forms:

```text
--- Example 9.19: Rotation functions d^1
theta = 53.1301 deg (cos = 0.6)
d^1_(1,1)  = 0.800000   (1 + cos)/2 = 0.800000
d^1_(1,-1) = 0.200000   (1 - cos)/2 = 0.200000
d^1_(1,0)  = -0.565685   -sin/sqrt2  = -0.565685
(1 + c)^2 + (1 - c)^2 = 2.72 = 2(1 + c^2) = 2.72
```

The middle entry, `d¹_{1,0}`, belongs to a pair with `J_n = 0`, muons of the *same* helicity, forbidden for massless muons but not for massive ones ([§9.3.3](#933-threshold)).

#### No Forward–Backward Asymmetry

The forward–backward asymmetry compares the number of muons emitted into the hemisphere of the incoming electron with the number emitted into the other:

    A_FB = (σ_F − σ_B)/(σ_F + σ_B),   σ_F = ∫_{cos θ > 0} dσ,   σ_B = ∫_{cos θ < 0} dσ.

In tree-level QED `1 + cos²θ` is even, so `A_FB = 0`: `(1 + cos θ)²` and `(1 − cos θ)²` enter with equal weights because the photon couples equally to both handednesses. The Z does not, and produces an asymmetry: below the pole through γ–Z interference; on the pole the interference vanishes and a small asymmetry from Z exchange alone remains ([§9.4.2](#942-where-tree-level-qed-stops)).

**Example 9.20** (No forward–backward asymmetry). The program integrates the full sixteen-amplitude `|M|²` of `qft.ee_mumu_msq_spinors`, with both masses kept, over each hemisphere at `√s = 0.5 GeV`, using Gauss–Legendre quadrature:

```text
--- Example 9.20: No forward-backward asymmetry
sqrt(s) = 0.5 GeV, masses kept, 16 spinor amplitudes, 20-point Gauss-Legendre per hemisphere
forward 1.4524157520   backward 1.4524157520
A_FB = below 1e-12 in magnitude
```

The masses do not change this: `1 + r + (1 − r)cos²θ` is still even. A nonzero asymmetry here would mean a bug.

#### Exercises

**Exercise 9.18.** Of the 16 helicity amplitudes of the massless process, show that only four are nonzero, and recover `1 + cos²θ` from `(1 ± cos θ)²`.

<details><summary>Answer</summary>

Chirality conservation at the electron vertex leaves only `e⁻_Re⁺_L` and `e⁻_Le⁺_R`, and at the muon vertex only `μ⁻_Rμ⁺_L` and `μ⁻_Lμ⁺_R`: `2 × 2 = 4` combinations. `e⁻_Re⁺_L → μ⁻_Rμ⁺_L` and `e⁻_Le⁺_R → μ⁻_Lμ⁺_R` give `|M|² = e⁴(1 + cos θ)²`; the two that flip the final helicities give `e⁴(1 − cos θ)²`; the other twelve vanish by chirality. Summing the four and averaging over the 4 initial states gives `¼·e⁴·2[(1 + c)² + (1 − c)²] = e⁴(1 + cos²θ)`.

</details>

**Exercise 9.19.** Show that the forward–backward asymmetry `A_FB = (σ_F − σ_B)/(σ_F + σ_B)` vanishes in tree-level QED. What changes near `√s = M_Z`?

<details><summary>Answer</summary>

`1 + cos²θ` is even in `cos θ`, so `σ_F = σ_B` and `A_FB = 0` (to `10⁻¹²` numerically, from the 16 spinor amplitudes in Example 9.20). Near the Z, the Z's couplings differ for left- and right-handed fermions, which weights `(1 + cos θ)²` and `(1 − cos θ)²` differently and produces terms odd in `cos θ`. Below the pole they come mainly from γ–Z interference; on the pole itself the interference vanishes, and the small asymmetry left comes from Z exchange alone.

</details>

### 9.3.3 Threshold

Near `√s = 2m_μ` the muons are slow and their mass reshapes both the rate and the distribution.

#### The Velocity Factor

With `m_e = 0` but `m_μ` kept, `|p_i| = √s/2` and `|p_f| = β√s/2`, with `β = √(1 − 4m_μ²/s)` the speed of each muon in the CM frame. [Chapter 6](06-scattering.md)'s formula and the massive `|M|²` of Exercise 9.13 give

    dσ/dΩ = (α²/4s) β [1 + 4m_μ²/s + (1 − 4m_μ²/s)cos²θ],

and integrating with `∫dΩ[1 + r + (1 − r)cos²θ] = 4π(1 + r) + (4π/3)(1 − r)`, where `r = 4m_μ²/s = 1 − β²`,

    σ = (4πα²/3s) · β(3 − β²)/2.

The factor `β` is phase space, proportional to `|p_f|`; `(3 − β²)/2` runs from 1 at high energy to `3/2` at threshold. Near threshold `σ ≈ (3/2)βσ₀`, `σ₀ = 4πα²/(3s)`: a linear rise in velocity, the signature of an S-wave (the production analogue of the threshold law `δ_l ∝ k^{2l+1}` of the advanced quantum mechanics book, §6.3.3). `qft.ee_mumu_sigma(sqrt_s, m_mu)` implements this.

**Example 9.21** (The threshold factor). At `√s = 0.25 GeV`, just above the threshold `2m_μ = 0.2113 GeV`, the program compares the closed form with an independent number: the angular integral of the sixteen-amplitude `|M|²` (massive muons, massless electrons), fed through [Chapter 6](06-scattering.md)'s general `qft.cross_section_2to2`:

```text
--- Example 9.21: The threshold factor
sqrt(s) = 0.25 GeV: beta = 0.534344
sigma/sigma(m = 0) = beta(3 - beta^2)/2 = 0.725232
sigma from 16 spinor amplitudes, integrated: 1007.834744 nb;  closed form: 1007.834744 nb
```

The integrated spinor amplitudes agree with the closed form to all digits, confirming the phase space, the mass terms and the angular integral together. The cross section here is about a microbarn.

#### From Isotropic to 1 + cos²θ

With a massive muon the vertex can produce same-helicity pairs, with amplitude of order `m/E`. They have `J_n = 0`, so by `d¹_{1,0}` they come with a `sin θ` amplitude. For `e⁻_Re⁺_L`:

    |M(→ μ⁻_Rμ⁺_L)|² = e⁴(1 + cos θ)²,   |M(→ μ⁻_Lμ⁺_R)|² = e⁴(1 − cos θ)²,
    |M(→ μ⁻_Rμ⁺_R)|² = |M(→ μ⁻_Lμ⁺_L)|² = e⁴ r sin²θ,   r = 4m_μ²/s.

Summing and averaging gives `(1 + cos²θ) + r sin²θ`, the massive result. At threshold `r → 1` and `(1 + c)² + (1 − c)² + 2 sin²θ = 4`: isotropic, as an S-wave must be.

**Example 9.22** (From isotropic to 1 + cos²θ). The program evaluates the four massive helicity amplitudes at `√s = 0.25 GeV`, `cos θ = 0.6`, then follows the ratio of forward to sideways emission from just above threshold to 20 GeV, comparing `qft.ee_mumu_dcs` with `2/(1 + r)`, which follows from the formula above:

```text
--- Example 9.22: From isotropic to 1 + cos^2(theta)
sqrt(s) = 0.25 GeV, cos 0.6, e-_R e+_L initial state, r = 4 m_mu^2/s = 0.714476
  mu-_R mu+_L: |M|^2/e^4 = 2.560000   (1 + cos)^2 = 2.560000
  mu-_L mu+_R: |M|^2/e^4 = 0.160000   (1 - cos)^2 = 0.160000
  mu-_R mu+_R: |M|^2/e^4 = 0.457265   r sin^2 = 0.457265
  mu-_L mu+_L: |M|^2/e^4 = 0.457265   r sin^2 = 0.457265
  sqrt(s)    beta     forward/90deg   2/(1 + 4m^2/s)
    0.215  0.1843        1.0173          1.0173
    0.250  0.5343        1.1665          1.1665
    0.500  0.9063        1.6969          1.6969
   20.000  0.9999        1.9998          1.9998
```

The opposite-helicity amplitudes are unchanged by the mass; the same-helicity ones, `r sin²θ`, are large near threshold. The ratio climbs from 1.02 at `√s = 0.215 GeV` to 2. The notebook draws these as a polar plot, a circle at threshold stretching into the peanut `1 + cos²θ`.

#### Exercises

**Exercise 9.20.** At `√s = 1.1 × 2m_μ`, what is `β`, and what fraction of the massless cross section survives?

<details><summary>Answer</summary>

`β = √(1 − 1/1.1²) = √(1 − 1/1.21) = 0.4166`; `β(3 − β²)/2 = 0.5887` of the massless value. The program checks both, and the second also with `qft.ee_mumu_sigma`.

</details>

**Exercise 9.21.** Derive `σ = (4πα²/3s)β(3 − β²)/2` by integrating the massive `dσ/dΩ` over angles.

<details><summary>Answer</summary>

`∫dΩ[1 + r + (1 − r)cos²θ] = 4π(1 + r) + (4π/3)(1 − r) = (4π/3)(4 + 2r)`. Multiplying by `α²β/(4s)` gives `σ = (πα²β/3s)(4 + 2r) = (4πα²/3s)β(1 + r/2)`, and with `r = 1 − β²`, `1 + r/2 = (3 − β²)/2`.

</details>

**Exercise 9.22.** For pair production of spin-0 particles of unit charge (scalar QED), the cross section is `σ = (πα²/3s)β³`. Compare its threshold behaviour and its high-energy limit with the spin-½ result, and explain the power `β³` with angular momentum.

<details><summary>Answer</summary>

At high energy `σ_scalar = σ₀/4`, a quarter of the muon rate; at threshold it vanishes as `β³` instead of `(3/2)β`. Two spinless particles produced by a `J = 1` photon must carry orbital angular momentum `l = 1`, a P-wave, and P-wave production rises as `β^{2l+1} = β³`. Spin-½ pairs can carry the photon's angular momentum in their spins with `l = 0`, an S-wave, rising as `β`.

</details>

## 9.4 Quarks, Colour and the R-Ratio

The calculation applies to any pair of point-like charged fermions, and quarks are such fermions at the short distances where they are produced. This sub chapter predicts the rate of `e⁺e⁻ → hadrons`, finds that it works only if quarks come in three colours, and marks where tree-level QED stops being the whole story.

### 9.4.1 The Parton-Model R

Above a few GeV, `e⁺e⁻` annihilation produces hadrons more often than muon pairs. The parton model explains the rate with the diagram already computed.

#### Changing the Charge

Replace the muon by a quark of charge `Q_q` (`+2/3` for `u, c, t`, `−1/3` for `d, s, b`). Its vertex is the muon's with `e → Q_q e` up to a sign, so for massless quarks

    ¼Σ|M|² = Q_q² e⁴(1 + cos²θ),   σ(e⁺e⁻ → qq̄) = Q_q² · 4πα²/(3s),

per quark of a given colour. The pair is produced within a distance of order `1/√s`, where the quarks are effectively free; only later, at about 1 fm, does the strong interaction turn them into hadrons. This **hadronization** happens with probability one, so it does not change the total, as how the post office sorts a letter does not change how many letters were posted.

Each flavour also comes in `N_c = 3` colours, the charges of quantum chromodynamics (QCD), which the photon does not distinguish: each flavour counts three times.

**Example 9.23** (Quark pairs at the Υ(4S)). At the B-factory energy `√s = 10.58 GeV`, with the exact fractional charges of `qft.QUARK_CHARGES`:

```text
--- Example 9.23: Quark pairs at the Upsilon(4S)
sigma(mu mu) at 10.58 GeV = 0.7759 nb
  u qbar: N_c Q^2 = 4/3   sigma = 1.0346 nb
  d qbar: N_c Q^2 = 1/3   sigma = 0.2586 nb
  s qbar: N_c Q^2 = 1/3   sigma = 0.2586 nb
  c qbar: N_c Q^2 = 4/3   sigma = 1.0346 nb
  udsc continuum: 10/3 x sigma(mu mu) = 2.5864 nb  (no colour: 0.8621 nb)
```

Up-type pairs are four times as frequent as down-type ones (`Q² = 4/9` against `1/9`). The b quark is absent: here `bb̄` is made through the Υ(4S) resonance, a bound state outside the parton model. The continuum, 2.59 nb, is more than three times the muon-pair rate.

#### The R Staircase

The ratio

    R = σ(e⁺e⁻ → hadrons)/σ(e⁺e⁻ → μ⁺μ⁻) = N_c Σ_q Q_q²

is independent of energy between quark thresholds, of `α`, and of hadronization. With u, d, s, `R = 3(4/9 + 1/9 + 1/9) = 2`; above the charm threshold (about 3.7 GeV) `10/3`; above the bottom threshold (about 10.6 GeV) `11/3`; above the top threshold, 5. The measured R against `√s` is a staircase with a step at each threshold and resonance spikes (the J/ψ, ψ(2S) and Υ families) near the steps.

**Example 9.24** (The R staircase). `qft.r_ratio(flavours, n_colours=3)` returns R as a `Fraction`, so that the rational values are exact:

```text
--- Example 9.24: The R staircase
R = N_c sum Q_q^2:
  uds    R = 2     = 2.0000   without colour: 2/3
  udsc   R = 10/3  = 3.3333   without colour: 10/9
  udscb  R = 11/3  = 3.6667   without colour: 11/9
```

R is a pure number fixed by the charges and the number of colours; `N_c = 1` lowers each value by exactly 3.

#### The QCD Correction

At high energy the strong coupling `α_s` is small enough for perturbation theory (asymptotic freedom), and a gluon emitted by either quark, with the matching virtual corrections, gives

    R = N_c Σ_q Q_q² (1 + α_s/π + …).

The coefficient of `α_s/π` is exactly 1, the QCD analogue of the QED factor `1 + 3α/(4π)` with QCD's colour factor `4/3`. As a ratio measured in one detector, R is one of the cleanest measurements of `α_s`; how `α_s` runs with energy belongs to a second course in quantum field theory.

**Example 9.25** (The leading QCD correction). With values of `α_s` typical of `√s ≈ 10 GeV` (0.18, applied to five flavours as just above the bottom threshold) and of `√s ≈ 2 GeV` (0.30, three flavours):

```text
--- Example 9.25: The leading QCD correction
  udscb  alpha_s = 0.18: R = 3.6667 x (1 + alpha_s/pi) = 3.8768
  uds    alpha_s = 0.30: R = 2.0000 x (1 + alpha_s/pi) = 2.1910
```

The correction is 5 to 10 percent, about how far the measured plateaus lie above the parton-model values.

#### Exercises

**Exercise 9.23.** Between the charm and bottom thresholds, what is R including the leading QCD correction `1 + α_s/π`, with `α_s = 0.2`?

<details><summary>Answer</summary>

`R = (10/3)(1 + 0.2/π) = 3.546`.

</details>

**Exercise 9.24.** Explain why hadronization, which is not calculable in perturbation theory, does not spoil the prediction for R, but does spoil a prediction for the rate of `e⁺e⁻ → π⁺π⁻`.

<details><summary>Answer</summary>

R sums over all hadronic final states, and hadronization only redistributes the quark pair among them with total probability one. The rate into `π⁺π⁻` depends on exactly that redistribution; it is described by the pion's electromagnetic form factor, measured or computed non-perturbatively.

</details>

### 9.4.2 Where Tree-Level QED Stops

Two failures of tree level are treated below, the missing colour factor and the Z; two more deserve a mention. Just above threshold the slow muons attract each other, and the exchange of further photons between them adds corrections in powers of `α/β` rather than `α`; summed, they multiply the rate by the Sommerfeld factor `X/(1 − e^{−X})`, `X = πα/β`, and perturbation theory in `α` fails once `β` is as small as `α`. And the incoming electrons radiate before they annihilate, lowering the effective `√s` by amounts that grow with `ln(s/m_e²)`; [Chapter 11](11-running-alpha.md) treats this initial-state radiation.

#### Forgetting Colour

Without colour R comes out `2/3`, `10/9` and `11/9`, a factor 3 below the measured plateaus, which lie close to `2`, `10/3` and `11/3` raised by the QCD correction. The factor 3 in R was one of the first quantitative pieces of evidence that quarks carry a hidden three-valued charge. (Another came from the rate of `π⁰ → γγ`, whose amplitude is proportional to `N_c`; and the Δ⁺⁺ baryon, three up quarks in the same spin and space state, needs an antisymmetric colour wave function to satisfy the Pauli principle.)

**Example 9.26** (What colour does to the hadron rate). The program computes the parton-model hadron cross section at three energies, with and without colour:

```text
--- Example 9.26: What colour does to the hadron rate
  sqrt(s) =  2.0 GeV (uds  ): sigma(hadrons) = 43.4272 nb   without colour 14.4757 nb
  sqrt(s) = 10.0 GeV (udsc ): sigma(hadrons) = 2.8951 nb   without colour 0.9650 nb
  sqrt(s) = 30.0 GeV (udscb): sigma(hadrons) = 0.3539 nb   without colour 0.1180 nb
```

At 2 GeV the hadronic cross section is 43 nb with colour and 14 nb without: not a subtle correction but a factor 3 in every rate. The same `N_c` reappears in the hadronic running of `α`, where quark loops screen the charge in proportion to `N_c Q_q²` ([§11.3.3](11-running-alpha.md#1133-the-running-coupling)).

#### The Z Boson and the Asymmetry

The Z boson, of mass `M_Z = 91.19 GeV`, also couples to electrons and muons, with different strengths for the two chiralities:

    −i(g/cos θ_W)γ^μ(g_L P_L + g_R P_R),   g_L = −½ + sin²θ_W,   g_R = sin²θ_W   (charged leptons),

with `g` the weak coupling and `θ_W` the weak mixing angle. A second diagram, with a Z in place of the photon, has the same helicity structure, so for electron chirality `i` and muon chirality `j` the amplitude is the photon's times a factor:

    M_{ij} = M_γ · [1 + g_i g_j ρ(s)],   ρ(s) = (g²/(e² cos²θ_W)) · s/(s − M_Z²).

With `G_F/√2 = g²/(8M_W²)` and `M_W = M_Z cos θ_W`, `ρ = √2 G_F M_Z² s/(πα(s − M_Z²))`. `LL` and `RR` go with `(1 + cos θ)²`, `LR` and `RL` with `(1 − cos θ)²`; with weights `a_F = |1 + g_L²ρ|² + |1 + g_R²ρ|²` and `a_B = 2|1 + g_Lg_Rρ|²` (Exercise 9.26),

    A_FB = (3/4)(a_F − a_B)/(a_F + a_B).

To first order in `ρ`, `a_F − a_B = 2ρ(g_L − g_R)²` and `a_F + a_B ≈ 4`, so `A_FB ≈ (3/8)ρ(g_L − g_R)²`. Since `g_L − g_R = −½` for any `θ_W`, the weak mixing angle drops out:

    A_FB ≈ (3√2 G_F M_Z²/(32πα)) · s/(s − M_Z²) ≈ −3G_F s/(16√2 πα)   for s ≪ M_Z².

It is negative below the pole (the muon prefers to go backward) and grows like `s`, as a weak effect must: the Z propagator is nearly constant at low energy while the photon's `1/s` falls.

**Example 9.27** (The Z boson and the asymmetry). The leading formula (with `qft.G_FERMI` and `qft.M_Z_GEV`) against the complete tree-level γ + Z expression (`sin²θ_W = 0.2312`, Z width neglected):

```text
--- Example 9.27: The Z boson and the asymmetry
G_F = 1.1663787e-05 GeV^-2, M_Z = 91.1876 GeV
  sqrt(s)   s/(s - M_Z^2)   A_FB leading    A_FB full gamma+Z (sin^2 = 0.2312)
   10.58        -0.01365        -0.0077        -0.0077
   35.00        -0.17277        -0.0969        -0.0965
   58.00        -0.67943        -0.3811        -0.3577
Re 1/(s - M_Z^2 + i M_Z Gamma_Z) at s = M_Z^2: 0.0
```

At the B factories the asymmetry is below 1%; at 35 GeV it is about −10%, the size the PETRA experiments measured in the early 1980s; at 58 GeV, −36%. The leading formula is within a few percent of the complete one at 35 GeV and drifts away as the Z term grows. The last line shows why the interference vanishes on the pole: `1/(s − M_Z² + iM_ZΓ_Z)` is purely imaginary there, and its interference with the real photon amplitude has no real part. The small asymmetry left on the pole comes from Z exchange alone and measures `sin²θ_W`, a different effect from the one at 35 GeV.

#### Exercises

**Exercise 9.25.** If quarks came in `N_c = 4` colours, what would R be with u, d, s? Which value is closer to the measured `R ≈ 2.2–2.3` in the region between 2 and 3 GeV, after the QCD correction?

<details><summary>Answer</summary>

`R = 4 × 2/3 = 8/3 ≈ 2.67` with four colours, against 2 with three. A QCD correction of a few to ten percent raises both, giving roughly 2.1–2.2 for `N_c = 3` and 2.8–2.9 for `N_c = 4`. Three colours fit; four do not. One colour, `2/3`, is far off.

</details>

**Exercise 9.26.** Derive `A_FB = (3/4)(a_F − a_B)/(a_F + a_B)` for `dσ/dΩ ∝ a_F(1 + cos θ)² + a_B(1 − cos θ)²`, and show that `A_FB` lies between `−3/4` and `3/4`.

<details><summary>Answer</summary>

`∫₀¹(1 + c)²dc = 7/3` and `∫₀¹(1 − c)²dc = 1/3`. So `σ_F ∝ (7a_F + a_B)/3` and `σ_B ∝ (a_F + 7a_B)/3`, giving `σ_F − σ_B ∝ 2(a_F − a_B)` and `σ_F + σ_B ∝ 8(a_F + a_B)/3`; the ratio is `(3/4)(a_F − a_B)/(a_F + a_B)`. Since `a_F, a_B ≥ 0`, the ratio lies between `−3/4` (pure `a_B`) and `+3/4` (pure `a_F`).

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- F. Halzen and A. D. Martin, *Quarks and Leptons: An Introductory Course in Modern Particle Physics*, Wiley, 1984.
- F. Mandl and G. Shaw, *Quantum Field Theory*, 2nd ed., Wiley, 2010.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- R. P. Feynman, *Space-Time Approach to Quantum Electrodynamics*, Physical Review, 1949.
