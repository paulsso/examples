
## 9.3 The Cross Section, Helicity and Threshold

This sub chapter turns `¼Σ|M|²` into cross sections in laboratory units, explains `1 + cos²θ` from angular momentum, and follows the process down to threshold.

### 9.3.1 The Cross Section

The cross section is the target area one beam particle presents to the other: darts thrown at random hit a board of area `σ` at the flux times `σ`.

#### From |M|² to dσ/dΩ

For a `2 → 2` process in the CM frame, Chapter 6 derived

    dσ/dΩ = |M|² |p_f| / (64π² s |p_i|),

with `|M|²` spin-averaged; `|p_f|/|p_i| = 1` for massless particles. With `¼Σ|M|² = e⁴(1 + cos²θ)` and `e² = 4πα`,

    dσ/dΩ = (4πα)²(1 + cos²θ)/(64π²s) = α²(1 + cos²θ)/(4s).

The rate falls as `1/s`, because without masses the only available area is `1/s`, the squared reduced wavelength. Emission along the beam is twice as likely as at right angles. And the distribution is symmetric under `θ → π − θ`: the muon has no preference for following the electron rather than the positron.

**Example 9.17** (The differential cross section at 20 GeV). The program evaluates `qft.ee_mumu_dcs` at `√s = 20 GeV`, `cos θ = 0.6`, and independently feeds `|M|² = e⁴(1 + cos²θ)` into Chapter 6's general function `qft.dsigma_domega_cm`:

```text
@@OUT 9.17@@
```

The two routes agree, with `1 GeV⁻² = 3.894 × 10⁸ pb`.

#### Integrating and Converting Units

The angular integral is elementary: `∫dΩ (1 + cos²θ) = 2π∫_{−1}^{1}(1 + c²)dc = 2π(2 + 2/3) = 16π/3`. So

    σ(e⁺e⁻ → μ⁺μ⁻) = (α²/4s)(16π/3) = 4πα²/(3s).

In laboratory units, multiply by `(ħc)²`: `1 GeV⁻² = (0.1973 GeV·fm)² = 0.03894 fm² = 0.3894 mb`, with `1 barn = 100 fm² = 10⁻²⁸ m²`.

**Example 9.18** (The total cross section in nanobarns). The program computes `ħc` from the SI values of `ħ`, `c` and the electronvolt, forms the conversion constant, and compares the closed form with a numerical angular integral of `dσ/dΩ`:

```text
@@OUT 9.18@@
```

So

    σ = 86.85 nb / s[GeV²],

with the often-quoted "86.8 nb" a truncation of 86.85; at `√s = 20 GeV`, 0.2171 nb. A collider's integrated luminosity is quoted in inverse cross section: `1 pb⁻¹` yields one event of a 1 pb process, so at 20 GeV each `pb⁻¹` holds 217 muon pairs. The `1/s` fall is why higher-energy lepton colliders need ever more luminosity.

#### Exercises

**Exercise 9.18.** Compute `σ(e⁺e⁻ → μ⁺μ⁻)` at the Υ(4S), `√s = 10.58 GeV`.

<details><summary>Answer</summary>

`σ = 86.85/10.58² nb = 0.776 nb`, the muon-pair rate at the B factories. An integrated luminosity of `1 ab⁻¹ = 10⁶ pb⁻¹` contains about `7.8 × 10⁸` muon pairs.

</details>

**Exercise 9.19.** Derive `σ = 4πα²/(3s)` from `dσ/dΩ = α²(1 + cos²θ)/(4s)`, and check the conversion `4πα²/3 = 86.85 nb·GeV²` with `α = 1/137.036` and `1 GeV⁻² = 0.38938 mb`.

<details><summary>Answer</summary>

`∫dΩ(1 + cos²θ) = 16π/3`, so `σ = (α²/4s)(16π/3) = 4πα²/(3s)`. Numerically `4π/(3 × 137.036²) = 2.2306 × 10⁻⁴`, and `2.2306 × 10⁻⁴ × 0.38938 × 10⁶ nb = 86.85 nb`.

</details>

**Exercise 9.20.** At what `√s` is `σ = 1 nb`? At what `√s` would it be `1 fb`?

<details><summary>Answer</summary>

`s = 86.85 GeV²`, `√s = 9.320 GeV`. For 1 fb `= 10⁻⁶ nb`, `s = 8.685 × 10⁷ GeV²` and `√s ≈ 9.3 TeV`, where of course the Z and the weak interaction have long since changed the answer.

</details>

### 9.3.2 Why 1 + cos²θ: Helicity

The traces produce `1 + cos²θ` but do not say why. Angular momentum does.

#### Chirality at a Vector Vertex

The chirality projectors of Chapter 7 are `P_L = (1 − γ⁵)/2` and `P_R = (1 + γ⁵)/2`. They split any Dirac field into a left-handed and a right-handed part, `ψ = ψ_L + ψ_R`. A vector coupling never mixes them. Since `γ⁵` anticommutes with `γ⁰` and `γ^μ`, `ψ̄_L = ψ_L†γ⁰ = ψ†P_Lγ⁰ = ψ̄P_R`, and therefore

    ψ̄_Lγ^μψ_R = ψ̄P_Rγ^μP_Rψ = ψ̄γ^μP_LP_Rψ = 0.

So `ψ̄γ^μψ = ψ̄_Lγ^μψ_L + ψ̄_Rγ^μψ_R`: the photon couples left to left and right to right, while a mass term, `ψ̄ψ = ψ̄_Lψ_R + ψ̄_Rψ_L`, mixes them.

For a massless particle, chirality equals helicity, the spin along the direction of motion. With `m = 0` the Dirac equation `α·p u = Eu` and the identity `α^i = γ⁵Σ^i` (with `Σ^i` the 4 × 4 spin matrices) give `γ⁵u = (Σ·p̂)u`, so a right-chiral particle spins clockwise as seen from behind, helicity `+½`. For the antiparticle the relation is reversed: the right-chiral part of the field creates *left*-handed antiparticles, so a right-handed positron sits in a left-chiral spinor `v`. So `e⁻_R` (helicity `+½`) annihilates only with `e⁺_L`, and `e⁻_L` only with `e⁺_R`: the two spins point the same way along the beam, `J_z = ±1`, as Example 9.7 found.

**Example 9.20** (Helicity spinors are chirality eigenstates at high energy). The program builds helicity spinors, with two-component spinors `χ` that are eigenvectors of `σ·p̂` rather than of `σ_z`, and `v = iγ²u*` for antiparticles. At `√s = 20 GeV` it measures how close each is to an eigenvector of `γ⁵` with the predicted chirality `c`:

```text
@@OUT 9.20@@
```

The departure is `√(2(1 − |p|/E)) ≈ m/E` exactly: `5 × 10⁻⁵` for the electron, 1% for the muon (`10⁻⁴` in rates). The antiparticle spinors have the opposite chirality to their helicity, as claimed.

#### Four Helicity Amplitudes

With chirality conserved at both vertices, the sixteen helicity amplitudes reduce to four: the initial pair must be `e⁻_Re⁺_L` or `e⁻_Le⁺_R`, and the final pair `μ⁻_Rμ⁺_L` or `μ⁻_Lμ⁺_R`. Each of the four has a definite angular dependence, fixed by angular momentum (next topic):

    |M(e⁻_Re⁺_L → μ⁻_Rμ⁺_L)|² = |M(e⁻_Le⁺_R → μ⁻_Lμ⁺_R)|² = e⁴(1 + cos θ)²,
    |M(e⁻_Re⁺_L → μ⁻_Lμ⁺_R)|² = |M(e⁻_Le⁺_R → μ⁻_Rμ⁺_L)|² = e⁴(1 − cos θ)².

Averaging, `¼·2e⁴[(1 + cos θ)² + (1 − cos θ)²] = e⁴(1 + cos²θ)`. A muon that keeps the electron's handedness prefers to go forward, one with the opposite handedness backward, and the two preferences add up to a symmetric distribution.

**Example 9.21** (Four helicity amplitudes). With massless particles at `cos θ = 0.6`, the program computes all sixteen helicity amplitudes and prints those that are not zero:

```text
@@OUT 9.21@@
```

Twelve vanish and four are `(1 ± cos θ)²` exactly; Example 9.10, with spins along `z`, had eight nonzero entries. The helicity basis is the natural one.

#### Rotation Functions

Why `(1 + cos θ)` and not some other function? The initial state `e⁻_Re⁺_L` has total angular momentum projection `J_z = +1` along the beam (orbital angular momentum along the direction of motion is zero). The photon has `J = 1`, so the intermediate state is `|J = 1, J_z = +1⟩`. The final pair `μ⁻_Rμ⁺_L`, moving along the direction `n̂` at angle `θ`, has `J_n = +1` along its own axis. The amplitude is the overlap of the two angular-momentum states, which is a rotation matrix element:

    ⟨J = 1, J_n = +1 | J = 1, J_z = +1⟩ = d¹_{1,1}(θ) = (1 + cos θ)/2,

where `d^j_{m′m}(θ) = ⟨j, m′|e^{−iθJ_y}|j, m⟩` (the quantum mechanics book, §9.1.3, introduces rotations of angular-momentum states as `e^{−iϑn̂·J/ħ}`). For the final pair `μ⁻_Lμ⁺_R`, `J_n = −1` and the amplitude is `d¹_{1,−1}(θ) = (1 − cos θ)/2`. The overall factor is fixed by the forward value: Example 9.7 found `|M| = 2e²` at `θ = 0`, so `M = 2e²d¹_{1,±1}(θ) = e²(1 ± cos θ)`.

This explains the zeros too: `e⁻_Re⁺_L → μ⁻_Lμ⁺_R` vanishes forward, since `J_z = +1` cannot become `J_z = −1` along the same axis.

**Example 9.22** (Rotation functions d¹). The program builds the spin-1 matrix `J_y` in the basis `m = +1, 0, −1`, exponentiates `−iθJ_y` with SciPy at `cos θ = 0.6`, and compares the first row with the closed forms:

```text
@@OUT 9.22@@
```

The middle entry, `d¹_{1,0}`, belongs to a pair with `J_n = 0`, muons of the *same* helicity, forbidden for massless muons but not for massive ones (§9.3.3).

#### No Forward–Backward Asymmetry

The forward–backward asymmetry compares the number of muons emitted into the hemisphere of the incoming electron with the number emitted into the other:

    A_FB = (σ_F − σ_B)/(σ_F + σ_B),   σ_F = ∫_{cos θ > 0} dσ,   σ_B = ∫_{cos θ < 0} dσ.

In tree-level QED `1 + cos²θ` is even, so `A_FB = 0`: `(1 + cos θ)²` and `(1 − cos θ)²` enter with equal weights because the photon couples equally to both handednesses. The Z does not, and produces an asymmetry: below the pole through γ–Z interference; on the pole the interference vanishes and a small asymmetry from Z exchange alone remains (§9.4.2).

**Example 9.23** (No forward–backward asymmetry). The program integrates the full sixteen-amplitude `|M|²` of `qft.ee_mumu_msq_spinors`, with both masses kept, over each hemisphere at `√s = 0.5 GeV`, using Gauss–Legendre quadrature:

```text
@@OUT 9.23@@
```

The masses do not change this: `1 + r + (1 − r)cos²θ` is still even. A nonzero asymmetry here would mean a bug.

#### Exercises

**Exercise 9.21.** Of the 16 helicity amplitudes of the massless process, show that only four are nonzero, and recover `1 + cos²θ` from `(1 ± cos θ)²`.

<details><summary>Answer</summary>

Chirality conservation at the electron vertex leaves only `e⁻_Re⁺_L` and `e⁻_Le⁺_R`, and at the muon vertex only `μ⁻_Rμ⁺_L` and `μ⁻_Lμ⁺_R`: `2 × 2 = 4` combinations. `e⁻_Re⁺_L → μ⁻_Rμ⁺_L` and `e⁻_Le⁺_R → μ⁻_Lμ⁺_R` give `|M|² = e⁴(1 + cos θ)²`; the two that flip the final helicities give `e⁴(1 − cos θ)²`; the other twelve vanish by chirality. Summing the four and averaging over the 4 initial states gives `¼·e⁴·2[(1 + c)² + (1 − c)²] = e⁴(1 + cos²θ)`.

</details>

**Exercise 9.22.** Show that the forward–backward asymmetry `A_FB = (σ_F − σ_B)/(σ_F + σ_B)` vanishes in tree-level QED. What changes near `√s = M_Z`?

<details><summary>Answer</summary>

`1 + cos²θ` is even in `cos θ`, so `σ_F = σ_B` and `A_FB = 0` (to `10⁻¹²` numerically, from the 16 spinor amplitudes in Example 9.23). Near the Z, the Z's couplings differ for left- and right-handed fermions, which weights `(1 + cos θ)²` and `(1 − cos θ)²` differently and produces terms odd in `cos θ`. Below the pole they come mainly from γ–Z interference; on the pole itself the interference vanishes, and the small asymmetry left comes from Z exchange alone.

</details>

### 9.3.3 Threshold

Near `√s = 2m_μ` the muons are slow and their mass reshapes both the rate and the distribution.

#### The Velocity Factor

With `m_e = 0` but `m_μ` kept, `|p_i| = √s/2` and `|p_f| = β√s/2`, with `β = √(1 − 4m_μ²/s)` the speed of each muon in the CM frame. Chapter 6's formula and the massive `|M|²` of Exercise 9.16 give

    dσ/dΩ = (α²/4s) β [1 + 4m_μ²/s + (1 − 4m_μ²/s)cos²θ],

and integrating with `∫dΩ[1 + r + (1 − r)cos²θ] = 4π(1 + r) + (4π/3)(1 − r)`, where `r = 4m_μ²/s = 1 − β²`,

    σ = (4πα²/3s) · β(3 − β²)/2.

The factor `β` is phase space, proportional to `|p_f|`; `(3 − β²)/2` runs from 1 at high energy to `3/2` at threshold. Near threshold `σ ≈ (3/2)βσ₀`, `σ₀ = 4πα²/(3s)`: a linear rise in velocity, the signature of an S-wave (the threshold laws of the advanced quantum mechanics book, §6.3.3). `qft.ee_mumu_sigma(sqrt_s, m_mu)` implements this.

**Example 9.24** (The threshold factor). At `√s = 0.25 GeV`, just above the threshold `2m_μ = 0.2113 GeV`, the program compares the closed form with an independent number: the angular integral of the sixteen-amplitude `|M|²` (massive muons, massless electrons), fed through Chapter 6's general `qft.cross_section_2to2`:

```text
@@OUT 9.24@@
```

The integrated spinor amplitudes agree with the closed form to all digits, confirming the phase space, the mass terms and the angular integral together. The cross section here is about a microbarn.

#### From Isotropic to 1 + cos²θ

With a massive muon the vertex can produce same-helicity pairs, with amplitude of order `m/E`. They have `J_n = 0`, so by `d¹_{1,0}` they come with a `sin θ` amplitude. For `e⁻_Re⁺_L`:

    |M(→ μ⁻_Rμ⁺_L)|² = e⁴(1 + cos θ)²,   |M(→ μ⁻_Lμ⁺_R)|² = e⁴(1 − cos θ)²,
    |M(→ μ⁻_Rμ⁺_R)|² = |M(→ μ⁻_Lμ⁺_L)|² = e⁴ r sin²θ,   r = 4m_μ²/s.

Summing and averaging gives `(1 + cos²θ) + r sin²θ`, the massive result. At threshold `r → 1` and `(1 + c)² + (1 − c)² + 2 sin²θ = 4`: isotropic, as an S-wave must be.

**Example 9.25** (From isotropic to 1 + cos²θ). The program evaluates the four massive helicity amplitudes at `√s = 0.25 GeV`, `cos θ = 0.6`, then follows the ratio of forward to sideways emission from just above threshold to 20 GeV, comparing `qft.ee_mumu_dcs` with `2/(1 + r)`, which follows from the formula above:

```text
@@OUT 9.25@@
```

The opposite-helicity amplitudes are unchanged by the mass; the same-helicity ones, `r sin²θ`, are large near threshold. The ratio climbs from 1.02 at `√s = 0.215 GeV` to 2. The notebook draws these as a polar plot, a circle at threshold stretching into the peanut `1 + cos²θ`.

#### Exercises

**Exercise 9.24.** At `√s = 1.1 × 2m_μ`, what is `β`, and what fraction of the massless cross section survives?

<details><summary>Answer</summary>

`β = √(1 − 1/1.1²) = √(1 − 1/1.21) = 0.4166`; `β(3 − β²)/2 = 0.5887` of the massless value. The program checks both, and the second also with `qft.ee_mumu_sigma`.

</details>

**Exercise 9.25.** Derive `σ = (4πα²/3s)β(3 − β²)/2` by integrating the massive `dσ/dΩ` over angles.

<details><summary>Answer</summary>

`∫dΩ[1 + r + (1 − r)cos²θ] = 4π(1 + r) + (4π/3)(1 − r) = (4π/3)(4 + 2r)`. Multiplying by `α²β/(4s)` gives `σ = (πα²β/3s)(4 + 2r) = (4πα²/3s)β(1 + r/2)`, and with `r = 1 − β²`, `1 + r/2 = (3 − β²)/2`.

</details>

**Exercise 9.26.** For pair production of spin-0 particles of unit charge (scalar QED), the cross section is `σ = (πα²/3s)β³`. Compare its threshold behaviour and its high-energy limit with the spin-½ result, and explain the power `β³` with angular momentum.

<details><summary>Answer</summary>

At high energy `σ_scalar = σ₀/4`, a quarter of the muon rate; at threshold it vanishes as `β³` instead of `(3/2)β`. Two spinless particles produced by a `J = 1` photon must carry orbital angular momentum `l = 1`, a P-wave, and P-wave production rises as `β^{2l+1} = β³`. Spin-½ pairs can carry the photon's angular momentum in their spins with `l = 0`, an S-wave, rising as `β`.

</details>
