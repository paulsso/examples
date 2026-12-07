# Chapter 9 — Quantum Electrodynamics at Tree Level

Quantum electrodynamics (QED) is the theory of electrons, positrons and photons, and of any charged particle insofar as only its charge matters. It is the most precisely tested theory in physics and the simplest interacting gauge theory, the template on which the weak and strong interactions are built. Every ingredient is already on the table: Chapter 7 gave the Dirac field with its spinors, spin sums and traces; Chapter 8 the photon and the rule `Σε^με^{ν*} → −g^{μν}`; Chapter 5 the Feynman diagrams of Wick's theorem; Chapter 6 the road from amplitudes to cross sections. This chapter puts the pieces together.

The first sub chapter derives the interaction `−eψ̄γ^μψA_μ` from a local phase symmetry and reads off the Feynman rules by doing the Wick contractions once, for a real process. The second and third compute that process, `e⁺e⁻ → μ⁺μ⁻`, from start to finish. It has a single diagram, so nothing distracts from the technique: sixteen spin amplitudes, spin sums turned into traces, the massless limit, the cross section `σ = 4πα²/(3s) = 86.85 nb/s[GeV²]`, the `1 + cos²θ` distribution explained by helicity, and the threshold region. The fourth replaces the muon by a quark and obtains `R = N_c Σ Q_q²`, whose measured value showed that quarks come in three colours.

Afterwards you will be able to write the amplitude of any tree-level QED diagram, square and spin-sum it by brute force or with traces, and turn it into a rate at a collider, and you will know where tree level stops being right: for quarks without colour, near the Z, and near threshold. Chapter 10 applies the same rules to Compton, Mott and Bhabha scattering, where several diagrams interfere; Chapter 11 goes to one loop.

Throughout, `ħ = c = 1`, energies are in GeV and the metric is `(+, −, −, −)`. The γ-matrices are in the Dirac representation,

    γ⁰ = ( 1   0 ),   γⁱ = (  0   σⁱ ),   γ⁵ = iγ⁰γ¹γ²γ³ = ( 0  1 ),
         ( 0  −1 )          ( −σⁱ  0  )                   ( 1  0 )

written in 2 × 2 blocks, with `ε^{0123} = +1` wherever a trace with `γ⁵` appears. Spinors are normalized to `ūu = 2m` and `v̄v = −2m`, and one-particle states to `⟨p|q⟩ = 2E_p(2π)³δ³(p − q)`. Charge is in Heaviside–Lorentz units, so `α = e²/4π ≈ 1/137.036`. The course functions used are in `qft.py`: `qed_cm_kinematics`, `ee_mumu_msq_spinors`, `ee_mumu_msq_traces`, `ee_mumu_msq_massless`, `ee_mumu_dcs`, `ee_mumu_sigma` and `r_ratio`, with Chapter 7's spinor tools and Chapter 6's phase space. The program `book/examples/ch09.py` checks every number below, and the notebook `notebooks/ch09-qed-tree-level.ipynb` draws the distributions.

## 9.1 The Theory and Its Feynman Rules

For QED the Lagrangian is almost forced on us: take the free Dirac and Maxwell Lagrangians and demand that the phase of the electron field may be chosen independently at every point. This sub chapter derives the resulting interaction, extracts the Feynman rules from Wick's theorem, and learns to read a diagram as a formula.

### 9.1.1 Minimal Coupling

The coupling between matter and light could in principle be any Lorentz-invariant product of `ψ`, `ψ̄` and `A_μ`. A symmetry singles out one.

#### The Gauge Principle

The free Dirac Lagrangian of Chapter 7, `ℒ = ψ̄(iγ^μ∂_μ − m)ψ`, is unchanged when the field is multiplied by a constant phase, `ψ → e^{iα}ψ`, because `ψ̄ → e^{−iα}ψ̄` and the two phases cancel. By Noether's theorem (Chapter 2) this global symmetry gives the conserved current `j^μ = ψ̄γ^μψ` and the conserved charge `Q = ∫d³x ψ†ψ`, the number of electrons minus the number of positrons.

Now let the phase depend on position, `ψ → e^{iλ(x)}ψ` (we write the gauge function as `λ` to keep `α` for the fine-structure constant). The mass term is still invariant, but the derivative is not:

    ∂_μ(e^{iλ}ψ) = e^{iλ}(∂_μψ + i(∂_μλ)ψ).

A derivative compares the field at two neighbouring points; if the phase convention differs between them, the comparison picks up the change of convention along with the real change of the field. The remedy is a field that records the convention, a *connection*, and is subtracted out. Define the **covariant derivative** and let the new field shift with the convention:

    D_μ = ∂_μ + ieA_μ,    ψ → e^{iλ(x)}ψ,   A_μ → A_μ − (1/e)∂_μλ.

Then `D_μψ → (∂_μ + ieA_μ − i∂_μλ)(e^{iλ}ψ) = e^{iλ}D_μψ`: the covariant derivative transforms like `ψ` itself, and `ψ̄(iγ^μD_μ − m)ψ` is invariant. The field `A_μ` needs a kinetic term of its own, and the only gauge-invariant, Lorentz-invariant one with two derivatives is the Maxwell term of Chapter 8, `−¼F_{μν}F^{μν}`, unchanged because partial derivatives commute. The result is the QED Lagrangian:

    ℒ = ψ̄(iγ^μD_μ − m)ψ − ¼F_{μν}F^{μν} = ℒ_Dirac + ℒ_Maxwell − e ψ̄γ^μψ A_μ.

The substitution `∂_μ → D_μ` is **minimal coupling**. Picture a country in which every town sets its own clocks. To compare the time of an event in two towns you need a table of offsets between neighbours, and with it the comparison is meaningful whatever each town chooses. The gauge field is that table for the phase of `ψ`; a gauge transformation resets the local clocks and updates the table to match. If the offsets around a closed loop of towns do not add up to zero, something physical is present: for `A_μ` it is the field strength `F_{μν}`, a flux through the loop. Gauge invariance is thus a redundancy of description, the same redundancy that left two physical photon polarizations out of four components in Chapter 8.

Here `e` is the electron's charge. Following Peskin and Schroeder (1995) we let `e` carry its sign, `e = −|e|`, but at tree level only `e²` appears. In Heaviside–Lorentz units the Coulomb potential is `e₁e₂/(4πr)` and `α = e²/4π`, so `e = √(4πα) = 0.3028`. Each vertex costs one power of `e`; the lowest-order diagrams, those without closed loops (**tree diagrams**), are accurate to about `α/π ≈ 0.2%` times logarithms, because each loop adds two vertices and a factor `1/(16π²)`.

**Example 9.1** (Gauge covariance at a point). The cancellation above is algebra, but it is worth seeing it work numerically. The program takes a plane-wave spinor `ψ = u(p)e^{−ip·x}` of mass 0.5, an arbitrary smooth `A_μ(x)` and an arbitrary gauge function `λ(x)`, and evaluates both sides of `D′_μψ′ = e^{iλ}D_μψ` at a point, with central-difference derivatives. For contrast it also compares `∂_μψ′` with `e^{iλ}∂_μψ`, which differ by `i(∂_μλ)ψ`:

```text
@@OUT 9.1@@
```

With the shifted gauge field the two sides agree to the accuracy of the finite differences. Without it they differ by `|∂_μλ||ψ|`, which the program checks.

#### The Current That Photons See

The interaction couples `A_μ` to `J^μ = eψ̄γ^μψ`, `e` times the Noether current of the global phase symmetry (Chapter 2), whose conservation Chapter 8 needed for consistent Maxwell equations: the field-theory version of the classical `−J^μA_μ`. For a plane wave `ψ = u(p)e^{−ip·x}` the current is the constant four-vector `ū(p)γ^μu(p)`. A moving charge carries a density proportional to its energy (`2E` with the normalization `ūu = 2m`) and a current along its velocity, so we expect `ūγ^μu = 2p^μ`, the **Gordon identity** at zero momentum transfer, for either spin and for `v` spinors alike.

**Example 9.3** (The current of a plane wave). The program builds `u(p, s)` and `v(p, s)` with `qft.dirac_spinor_u` and `qft.dirac_spinor_v` (Chapter 7's Dirac-representation spinors) for `m = 0.5` and an arbitrary momentum, and evaluates the currents:

```text
@@OUT 9.3@@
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

For `u`: `ūγ^μu = (1/m)ūγ^μp̸u = (1/m)ūp̸γ^μu`, so `ūγ^μu = (1/2m)ū{γ^μ, p̸}u = (1/2m)·2p^μ·ūu = (p^μ/m)(2m) = 2p^μ`, using `{γ^μ, γ^ν} = 2g^{μν}`. For `v`, both Dirac equations carry `−m`: `v̄γ^μv = −(1/2m)v̄{γ^μ, p̸}v = −(p^μ/m)v̄v = −(p^μ/m)(−2m) = 2p^μ`. The negative norm `v̄v = −2m` and the negative mass in the `v` equation cancel, so the antiparticle current points the same way as the particle current, as Example 9.3 shows.

</details>

### 9.1.2 From Wick's Theorem to Feynman Rules

The Feynman rules are not extra postulates: they are what Wick's theorem makes of the Dyson series. The cleanest way to learn them is to do the calculation once, for a real process.

#### The Second-Order Term

Take an electron `p₁` and positron `p₂` in, a muon `p₃` and antimuon `p₄` out. The muon is a second Dirac field `ψ_μ` with the same charge, so `H_I = e(ψ̄_eγ^νψ_e + ψ̄_μγ^νψ_μ)A_ν = H_e + H_μ` (minus `ℒ_int`, which has no time derivatives). By Chapters 5 and 6 the amplitude comes from the connected, amputated part of

    ⟨μ⁻(p₃)μ⁺(p₄)| T exp(−i∫d⁴z H_I(z)) |e⁻(p₁)e⁺(p₂)⟩.

The first-order term has one vertex, which cannot destroy an electron pair and create a muon pair at once. The second-order term is

    ((−i)²/2!) ∫d⁴x d⁴y ⟨μ⁻μ⁺| T{H_I(x)H_I(y)} |e⁻e⁺⟩.

Expand `(H_e + H_μ)(H_e + H_μ)`. `H_eH_e` cannot produce muons and `H_μH_μ` cannot absorb electrons. The cross terms `H_e(x)H_μ(y)` and `H_μ(x)H_e(y)` are equal after renaming `x ↔ y`, so together they cancel the `1/2!`: the `1/n!` of the Dyson series cancels against the `n!` ways of assigning vertices to their roles. In `φ⁴` (Chapter 5) a `1/4!` per vertex also cancelled against relabellings of identical lines; the three QED fields at a vertex are all different, so there is no such factor and tree diagrams have no symmetry factors.

**Example 9.4** (Which second-order terms contribute). The counting is simple enough to enumerate:

```text
@@OUT 9.4@@
```

What remains is `(−i)²∫d⁴x d⁴y ⟨μ⁻μ⁺|T{H_e(x)H_μ(y)}|e⁻e⁺⟩`. Now apply Wick's theorem. Chapter 7's mode expansion has `ψ ⊃ a u e^{−ip·x} + b†v e^{ip·x}` and `ψ̄ ⊃ b v̄ e^{−ip·x} + a†ū e^{ip·x}`. So `ψ_e(x)` annihilates the electron, giving `u(p₁)e^{−ip₁·x}`; `ψ̄_e(x)` annihilates the positron, `v̄(p₂)e^{−ip₂·x}`; `ψ̄_μ(y)` creates the muon, `ū(p₃)e^{ip₃·y}`; and `ψ_μ(y)` creates the antimuon, `v(p₄)e^{ip₄·y}`. The photon fields have no external photon to meet, so they contract into the Feynman propagator of Chapter 8:

    ⟨0|T A_ν(x)A_λ(y)|0⟩ = ∫d⁴q/(2π)⁴ · (−ig_{νλ})/(q² + iε) · e^{−iq·(y−x)}.

(The integrand is even in `q`; this sign makes `q` flow from `x` to `y`.) The `x` integral gives `(2π)⁴δ⁴(p₁ + p₂ − q)`, fixing the photon momentum, and the `y` integral `(2π)⁴δ⁴(q − p₃ − p₄)`, the overall conservation that Chapter 6 strips off to define `M`. What is left is

    iM = (−ie)[v̄(p₂)γ^νu(p₁)] · (−ig_{νλ})/q² · (−ie)[ū(p₃)γ^λv(p₄)],   q² = s.

Multiplying out the factors, `(−ie)²(−i) = ie²`, so

    M = (e²/s)[v̄(p₂)γ^μu(p₁)][ū(p₃)γ_μv(p₄)],    s = (p₁ + p₂)².

Every factor has a picture: the brackets are the vertices, `1/s` is the photon line, the spinors are the external legs. That correspondence is the content of the Feynman rules, and Feynman diagrams are bookkeeping for Wick contractions.

#### The Fermion and Photon Propagators

Our process has no internal fermion line, but every process of Chapter 10 does. Contracting `ψ(x)` with `ψ̄(y)` gives

    ⟨0|T ψ(x)ψ̄(y)|0⟩ = ∫d⁴p/(2π)⁴ · i(p̸ + m)/(p² − m² + iε) · e^{−ip·(x−y)}.

It is the scalar propagator of Chapter 4 times the matrix `p̸ + m`. On shell, `p̸ + m = Σ_s uū`: the line carries every spin state. Off shell, `(p̸ − m)(p̸ + m) = p̸p̸ − m² = p² − m²`, because `p̸p̸ = p_μp_ν·½{γ^μ, γ^ν} = p²`. So

    i(p̸ + m)/(p² − m²) = i/(p̸ − m),

the inverse of the Dirac operator, as a Green's function must be. The `iε` is Chapter 4's small friction that picks the causal direction: positive frequencies forward in time, negative ones backward.

The photon propagator in Feynman gauge is `−ig_{μν}/(q² + iε)`; in a general covariant gauge the numerator is `−i(g_{μν} − (1 − ξ)q_μq_ν/q²)`, and the extra term drops out of physical amplitudes (§9.1.3). The sign makes the spatial, physical components propagate like a scalar; only the timelike one has the "wrong" sign of covariant quantization (Chapter 8).

**Example 9.5** (The fermion propagator inverts the Dirac operator). The program takes an off-shell momentum and `m = 0.4`, builds `p̸` with `qft.feynman_slash`, and checks both identities:

```text
@@OUT 9.5@@
```

`(p̸ − m)(p̸ + m)` is a multiple of the identity although `p̸` is a full 4 × 4 matrix, so the numerator `p̸ + m` is a convenient way to write `(p̸ − m)⁻¹`.

#### Fermion Signs

Fermion fields anticommute (Chapter 7), so moving one fermion operator past another costs `−1`. Two consequences show up in the rules:

- **Closed fermion loops** carry a factor `−1` and a trace over spinor indices. To close a loop, the last `ψ̄` must be brought round past an odd number of fermion fields to meet the first `ψ`, which costs one sign; and the matrices around the loop, joined end to end, give a trace.
- **Diagrams that differ by exchanging two identical fermions** carry a relative sign. In Bhabha scattering `e⁻e⁺ → e⁻e⁺` (Chapter 10) the s-channel annihilation diagram and the t-channel scattering diagram contract the same external fields in different orders and come with opposite signs.

The overall sign of one amplitude is a convention; only relative signs between diagrams are physical, and `e⁺e⁻ → μ⁺μ⁻` has a single diagram.

**Example 9.6** (Fermion operators anticommute). `qft.jordan_wigner_annihilators(2)` builds two fermion annihilation operators on the four-dimensional Fock space of two modes. Creating two fermions in opposite orders gives:

```text
@@OUT 9.6@@
```

The two orderings give the same state with opposite signs, and `(b₁†)²|0⟩ = 0`: the Pauli principle. Wick's theorem for fermions inherits a sign for every exchange.

#### Exercises

**Exercise 9.4.** For Bhabha scattering, `e⁻(p₁)e⁺(p₂) → e⁻(p₃)e⁺(p₄)`, there is only one field. Which contractions of `T{H_e(x)H_e(y)}` contribute, and how many tree diagrams are there?

<details><summary>Answer</summary>

Each vertex must take part in either annihilating (`e⁻e⁺ → γ`) or scattering (`e⁻ → e⁻γ` or `e⁺ → e⁺γ`). Two patterns survive: the s-channel one, where `x` absorbs both incoming particles and `y` emits both outgoing ones, and the t-channel one, where `x` connects `p₁ → p₃` and `y` connects `p₂ → p₄`. Each appears twice (`x ↔ y`), cancelling the `1/2!`. So there are two diagrams, with a relative minus sign from the order of the fermion operators. Chapter 10 computes them.

</details>

**Exercise 9.5.** Show that `(p̸ + m)/(p² − m²)` and `(p̸ − m)⁻¹` agree by multiplying the first by `p̸ − m` on the *right*. Why is the order of multiplication irrelevant here?

<details><summary>Answer</summary>

`(p̸ + m)(p̸ − m) = p̸p̸ − m² = p² − m²`, the same as `(p̸ − m)(p̸ + m)`, because `p̸` commutes with itself and with the identity. A left inverse of a square matrix is also its right inverse.

</details>

**Exercise 9.6.** A closed loop of four fermion propagators appears in light-by-light scattering. Explain where its factor `−1` comes from, in the language of operator orderings.

<details><summary>Answer</summary>

Write the four vertices as `(ψ̄Aψ)(ψ̄Aψ)(ψ̄Aψ)(ψ̄Aψ)` and contract `ψ` of each vertex with `ψ̄` of the next. The first three contractions pair adjacent fields; the last pairs the final `ψ` with the very first `ψ̄`, which must be moved past the other seven fermion fields, an odd number of exchanges, to stand next to it. That costs `−1`. The spinor indices form a closed chain, which is a trace.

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

with a relative `−1` between diagrams that differ by exchanging identical fermions. A fermion whose charge is `Q` times the electron's has the vertex `−ieQγ^μ`. The muon has `Q = 1`, so its vertex is the electron's. A quark of electric charge `Q_q` in units of the proton charge (`+2/3` or `−1/3`) has `Q = −Q_q`; since only `Q²` enters `|M|²` at tree level, the sign never matters in this chapter. Quarks are the subject of §9.4.

The fermion arrow follows electron number: into the diagram on an incoming electron, out of it on an incoming positron. The γ-matrices along a line do not commute, and the rule is: **read each fermion line backwards, against the arrow.** Each line becomes a chain `ū…u`, `v̄…u`, `ū…v` or `v̄…v`, a row spinor times matrices times a column spinor: a complex number. Our electron line runs from the incoming electron through the vertex to the incoming positron; read backwards it is `v̄(p₂)γ^μu(p₁)`. The muon line gives `ū(p₃)γ^νv(p₄)`.

Picture the annihilating pair as a pulse of current: `v̄(p₂)γ^μu(p₁)` plays the role of the virtual photon's polarization vector. With zero total momentum and spin along the beam, it should look like the polarization of a spin-1 object with `J_z = ±1`, `ε_± ∝ (0, 1, ±i, 0)`.

**Example 9.7** (The annihilating pair as a circularly polarized source). The program evaluates `v̄(p₂, s₂)γ^μu(p₁, s₁)` at `√s = 20 GeV`, with massless electrons along `±z` and spins quantized along `z` (`s = up` or `dn`). The positron spinor `v(p, s)` of the module describes a positron whose physical spin is `s`:

```text
@@OUT 9.7@@
```

Both spins up (`J_z = +1`) give `2E(0, 1, i, 0)`, a circularly polarized `J_z = +1` source; both down give the other circular polarization; opposite spins (`J_z = 0`) give nothing, which §9.3.2 explains as conservation of chirality. For muons emitted forward with spins up, `|M| = 2e²`, the value at `θ = 0` of `e²(1 + cos θ)` (§9.3.2).

#### Gauge Independence

The term `(1 − ξ)q_μq_ν/q²` of the photon propagator contracts with the currents at the two ends of the line, so it vanishes if each current is conserved in momentum space:

    q_μ v̄(p₂)γ^μu(p₁) = v̄(p₂)(p̸₁ + p̸₂)u(p₁) = v̄(p₂)(m − m)u(p₁) = 0,

using the Dirac equations `p̸₁u(p₁) = mu(p₁)` and `v̄(p₂)p̸₂ = −mv̄(p₂)`. This is the **Ward identity** of Chapter 8 in its simplest form: `∂_μJ^μ = 0` becomes `q_μJ^μ = 0`, and every `q_μq_ν` term, and every polarization proportional to `q`, drops out.

**Example 9.8** (Gauge independence of the amplitude). The program evaluates `q_μ v̄γ^μu` for all four electron spin pairs at `√s = 0.5 GeV`, `cos θ = 0.3`, with physical masses, and then recomputes all sixteen amplitudes with the general-gauge propagator for `ξ = 0` (Landau gauge) and `ξ = 3`:

```text
@@OUT 9.8@@
```

The current is conserved, so the amplitude is independent of `ξ`, and we may use the simplest choice, `ξ = 1`. Were the current not conserved (say, unequal electron and positron masses), the `ξ` dependence would survive and the theory would be inconsistent.

#### Exercises

**Exercise 9.7.** Repeat the argument of the gauge-independence topic for the muon current `ū(p₃)γ^νv(p₄)`, contracted with `q = p₃ + p₄`.

<details><summary>Answer</summary>

`ū(p₃)(p̸₃ + p̸₄)v(p₄) = ū(p₃)(m_μ − m_μ)v(p₄) = 0`, using `ū(p₃)p̸₃ = m_μū(p₃)` and `p̸₄v(p₄) = −m_μv(p₄)`.

</details>

**Exercise 9.8.** In Example 9.7, which current would you predict for an electron with spin down and a positron with spin up? Translate the spins into helicities first.

<details><summary>Answer</summary>

The electron moves along `+z`, so spin down is helicity `−½`: left-handed. The positron moves along `−z`, so spin up along `z` is helicity `−½` as well: also left-handed. The total `J_z` is zero and, as §9.3.2 shows, a vector vertex annihilates a massless pair only when the two helicities are opposite. The current vanishes, like the printed up–down row; the program checks this pair too.

</details>

**Exercise 9.9.** Draw the diagram for `e⁺e⁻ → μ⁺μ⁻` and explain why there is no t-channel diagram, in contrast to Bhabha scattering.

<details><summary>Answer</summary>

A t-channel diagram would turn the electron line into a muon line at a vertex. Each vertex, `ψ̄_eγψ_eA` or `ψ̄_μγψ_μA`, conserves electron and muon number separately, so only the s-channel diagram survives.

</details>
