## 6.3 Rates: Phase Space and Cross Sections

A detector counts events per second. This sub chapter converts `|M|²` into a rate, evaluates the two-body phase space, and specializes to the centre-of-mass frame and laboratory units.

### 6.3.1 From the Amplitude to a Rate

A probability needs the square of the amplitude, and the amplitude multiplies a δ-function. In a finite box and a finite time the square has a clear meaning.

#### Squaring a δ-Function and Counting States

In a box of volume `V`, with the interaction acting for a time `T`, `(2π)³δ³(0) = ∫d³x = V` and `2πδ(0) = T`. So

    |⟨f|iT|i⟩|² = |M|² (2π)⁴δ⁴(P_i − P_f) · VT.

One δ-function enforces conservation; the other becomes the space-time volume in which the collision can happen. This is the field-theory form of the step in Fermi's golden rule from a probability growing like `t` to a constant rate (the advanced quantum mechanics book, §4.3.1).

Now count. In the box, `⟨p|p⟩ = 2E_pV`, and a bin `d³p` holds `V d³p/(2π)³` states. The probability for the normalized state `|k_A k_B⟩` to end in a bin of final momenta is

    P = |⟨f|iT|i⟩|²/(⟨i|i⟩⟨f|f⟩) × ∏_f V d³p_f/(2π)³ = |M|²(2π)⁴δ⁴ VT/(2E_AV · 2E_BV) × ∏_f d³p_f/((2π)³2E_f).

The `V`s of the final particles cancel, leaving

    P/T = |M|² dΠ_n/(V · 2E_A 2E_B),   dΠ_n = ∏_f d³p_f/((2π)³ 2E_f) · (2π)⁴δ⁴(k_A + k_B − Σ_f p_f).

`dΠ_n` is the *Lorentz-invariant phase space*, built from the invariant measure of [§6.1.1](#611-in-and-out-states). The remaining `1/V` says that one `A` must find one `B` in the box. Dividing by the flux of `A` seen by `B`, `|v_A − v_B|/V`, defines the cross section:

    dσ = |M|² dΠ_n / (2E_A 2E_B |v_A − v_B|).

A cross section is the target area a dart sees: hits per second divided by darts per unit area per second. Normalizable wave packets give the same formula without a box (Peskin and Schroeder 1995, Section 4.5).

**Example 6.14** (Squaring a delta function). At finite time the energy δ-function is the line `sin(ωT/2)/(ω/2)`, of height `T` and width about `2π/T`. The program integrates its square:

@@OUT 6.14@@

The area is `2πT`, so `[2πδ(ω)]²` becomes `2πδ(ω)` times the elapsed time. Each spatial direction works the same way with the box length.

#### The Flux Factor

Everything in `dσ` is invariant except `2E_A 2E_B|v_A − v_B|`. For collinear beams along `z`, `E_AE_B|v_A − v_B| = |E_Bp_A^z − E_Ap_B^z|`, an "area" in the `t`–`z` plane that boosts along `z` preserve, as rotations preserve areas. In the centre-of-mass frame,

    4E_A E_B |v_A − v_B| = 4|p_i|(E_A + E_B) = 4|p_i|√s = 4√((p_A·p_B)² − m_A²m_B²).

The last form is manifestly invariant. A cross section is a transverse area, and boosts along the beam do not contract it.

**Example 6.15** (The flux factor in four frames). Masses 1 and 2 GeV at `√s = 10` GeV; the program evaluates `4E_AE_B|v_A − v_B|` with the vector velocity difference in four frames:

@@OUT 6.15@@

The three collinear frames give the invariant 189.83. After a transverse boost the beams are no longer collinear, the naive expression gives 238.27, and only the invariant form is right; colliders with crossing angles apply this correction.

#### Decay Rates

For one unstable particle of mass `M` the same counting, with one `2E` and no flux, gives the *width*

    dΓ = |M|² dΠ_n / (2M)

in its rest frame. In a frame where its energy is `E`, the denominator is `2E` and `Γ_lab = Γ/γ`: time dilation. The lifetime is `τ = ħ/Γ`, the decay length `γβcτ`. For two daughters and a constant `|M|²`, `∫dΠ₂ = |p*|/(4πM)` ([§6.3.2](#632-two-body-phase-space)), and

    Γ(M → 1 + 2) = |p*| |M|² / (8π M²),

which `qft.two_body_decay_width(msq, big_m, m1, m2, identical=False)` evaluates.

**Example 6.16** (A two-body decay width). `Φ` of mass 1 GeV decays to distinguishable scalars through `ℒ ⊃ −μΦχ₁χ₂`, `μ = 0.1` GeV, so `|M|² = μ²`:

@@OUT 6.16@@

For massless daughters `Γ = μ²/(16πM) = 1.989 × 10⁻⁴` GeV, `τ = 3.3 × 10⁻²¹` s. As the daughters approach `2m = M`, the width falls like their velocity `β`: phase space closes. At rapidity 1 the particle travels `sinh(1)·cτ = 1166` fm.

#### Exercises

**Exercise 6.15.** A massless particle of 100 GeV hits a particle of mass 1 GeV at rest. Find `s`, `√s` and the flux factor, and check `4E_Am_B = 2(s − m_B²)`.

<details><summary>Answer</summary>

`s = m_B² + 2E_Am_B = 201` GeV², `√s = 14.1774` GeV. With `|v_A − v_B| = 1`, the flux factor is `4E_Am_B = 400 = 2(s − m_B²)` GeV². Only `√s = 14` GeV is available in the centre-of-mass frame; the rest is motion of the centre of mass, which is why colliders collide beams.

</details>

**Exercise 6.16.** A scalar of mass `M = 1` GeV decays to two massless *identical* scalars through `ℒ ⊃ −(μ/2)Φχ²`, `μ = 0.1` GeV. Find `Γ` and the lifetime.

<details><summary>Answer</summary>

`|M|² = μ²` (the `1/2` cancels the two ways of contracting `χ²`, Exercise 6.11). With `|p*| = M/2` and the identical-particle `1/2` of [§6.4.3](#643-identical-particles), `Γ = μ²/(32πM) = 9.947 × 10⁻⁵` GeV, and `τ = ħ/Γ = 6.62 × 10⁻²¹` s.

</details>

**Exercise 6.17.** Show from `dΓ = |M|²dΠ_n/(2E)` that a moving particle decays at the rate `ΓM/E`.

<details><summary>Answer</summary>

`∫|M|²dΠ_n` is invariant and equals `2MΓ` in the rest frame. Dividing by `2E` gives `Γ M/E = Γ/γ`.

</details>

### 6.3.2 Two-Body Phase Space

For two final particles, four δ-functions act on six momentum components and leave only the direction of emission. The integral has a closed form.

#### The Centre-of-Mass Integral and the Källén Function

In the centre-of-mass frame, `P = (√s, 0)`, `δ³` sets `p₂ = −p₁`, and

    ∫dΠ₂ = ∫ p² dp dΩ/(16π² E₁E₂) δ(√s − E₁ − E₂).

With `δ(f(p)) = δ(p − p*)/|f′(p*)|` and `d(E₁ + E₂)/dp = p/E₁ + p/E₂ = p√s/(E₁E₂)`, the `E₁E₂` cancels:

    ∫dΠ₂ = ∫dΩ |p*|/(16π²√s) = |p*|/(4π√s).

Energy conservation gives `E₁ = (s + m₁² − m₂²)/(2√s)` and `|p*|² = E₁² − m₁² = λ(s, m₁², m₂²)/(4s)`, with the *Källén function*

    λ(a, b, c) = a² + b² + c² − 2ab − 2bc − 2ca,   |p*| = √λ(s, m₁², m₂²)/(2√s),

symmetric in its arguments and zero at threshold. The module's `kallen` is that one line, and `two_body_phase_space(sqrt_s, m1, m2)` returns `cm_momentum(sqrt_s, m1, m2) / (4 * np.pi * sqrt_s)`.

**Example 6.17** (Two-body phase space from the Kallen function). At `√s = 10` GeV with masses 1 and 3 GeV (by hand, `λ = 10⁴ + 1 + 81 − 200 − 18 − 1800 = 8064`), the program compares `|p*|` with a bisection solution of `E₁ + E₂ = √s`:

@@OUT 6.17@@

The phase space is a pure number, as Example 6.5 required for two final particles.

#### A Six-Dimensional Monte Carlo

In a moving frame the shell of allowed `p₁` is not a sphere but an off-centre ellipsoid stretched along the boost, yet the integral must be the same. `two_body_phase_space_mc` tests this by brute force. In a frame where the pair moves along `z` with rapidity `η`, it sets `p₂ = P − p₁`, replaces the energy δ-function by a box of half-width `ε√s`, and samples `p₁` uniformly in a box around the shell:

```python
p1 = lo + (hi - lo) * rng.random((n, 3))
p2 = -p1
p2[:, 2] += big_p
e1 = np.sqrt(m1 * m1 + np.sum(p1**2, axis=1))
e2 = np.sqrt(m2 * m2 + np.sum(p2**2, axis=1))
inside = np.abs(big_e - e1 - e2) < half
f = np.where(inside, 2 * np.pi / (2 * half) / ((2 * np.pi) ** 3 * 4 * e1 * e2), 0.0) * volume
```

The weight is `(2π)⁴/(2π)⁶`, times `1/(4E₁E₂)`, times `1/(2·half)` for the box standing in for the δ-function. The estimate is the mean weight times the sampling volume, with error `std/√n`.

**Example 6.18** (Six-dimensional phase space by Monte Carlo). With `2 × 10⁶` points, seed 5:

@@OUT 6.18@@

Both frames agree with `|p*|/(4π√s)` within the 0.4 % statistical error. In the boosted frame the shell is longer by `cosh η = 1.54` and the weights differ point by point, but the integral does not. The notebook draws the shells.

#### Thresholds and the Massless Limit

For equal masses, `|p*| = (√s/2)β` with `β = √(1 − 4m²/s)`, the particles' velocity, so `∫dΠ₂ = β/(8π)`: zero at threshold, where the particles are produced at rest, and `1/(8π)` at high energy.

**Example 6.19** (Thresholds and the massless limit). `two_body_phase_space` for `m₁ = m₂ = 1` GeV:

@@OUT 6.19@@

At `√s = 2.01` GeV the phase space is a tenth of its limit, at 10 GeV 98 %. For massless particles `∫dΠ₂ = 1/(8π)` at every energy. The `β` is the same as in the loop of Example 6.7 and the width of Example 6.16: all three count the same two-particle states.

#### Exercises

**Exercise 6.18.** Run `qft.two_body_phase_space_mc(10.0, 1.0, 3.0, n=n, seed=7)` with `n = 2 × 10⁵` and `2 × 10⁶`. Predict the ratio of the errors.

<details><summary>Answer</summary>

`√10 = 3.16`, since the error of a mean falls as `1/√n`. The program finds 0.00046 and 0.00014, ratio 3.18.

</details>

**Exercise 6.19.** Show that `∫dΠ₂ = 1/(8π)` for two massless particles, at any `√s`.

<details><summary>Answer</summary>

`λ(s, 0, 0) = s²`, so `|p*| = √s/2` and `∫dΠ₂ = (√s/2)/(4π√s) = 1/(8π) = 0.0398`. `dΠ₂` is dimensionless and there is no other scale.

</details>

**Exercise 6.20.** Derive `E₁ = (s + m₁² − m₂²)/(2√s)` and `|p*| = √λ/(2√s)`.

<details><summary>Answer</summary>

Square `p₂ = P − p₁`: `m₂² = s − 2√sE₁ + m₁²`. Then `4s|p*|² = (s + m₁² − m₂²)² − 4sm₁²`, which expands to `λ(s, m₁², m₂²)`.

</details>

### 6.3.3 The CM Cross Section and Laboratory Units

The flux and the two-body phase space combine into the formula used for every `2 → 2` process in the book.

#### dσ/dΩ in the Centre-of-Mass Frame

With the flux `4|p_i|√s` and `dΠ₂ = |p_f|dΩ/(16π²√s)`,

    dσ/dΩ|_CM = |M|² |p_f| / (64π² s |p_i|),

where `dΩ` is the solid angle of particle 1. For elastic scattering of equal masses, `dσ/dΩ = |M|²/(64π²s)`. `qft.dsigma_domega_cm` evaluates this, and `cross_section_2to2(msq_of_cos, sqrt_s, m_in, m_out, identical_final=False)` integrates `|M|²(cos θ)` over the sphere:

```python
flux = 4 * cm_momentum(sqrt_s, m_in, m_in) * sqrt_s
angular, _ = integrate.quad(lambda c: 2 * np.pi * msq_of_cos(c), -1.0, 1.0, epsabs=0, epsrel=1e-12)
sigma = angular * two_body_phase_space(sqrt_s, m_out, m_out) / (4 * np.pi) / flux
return sigma / 2 if identical_final else sigma
```

The code is the formula: flux, angular integral, phase space per steradian, and the identical-particle factor of [§6.4.3](#643-identical-particles).

**Example 6.20** (The phi^4 differential cross section). `M = −λ`, `λ = 1`, `√s = 10` GeV, `m = 0.5` GeV:

@@OUT 6.20@@

Quartic scattering is isotropic: nothing in the formula depends on the angle.

#### Barns from GeV⁻²

Restoring `ħ` and `c`, an area is `(ħc)²` over an energy squared. With `(ħc)² = 0.03894 GeV²·fm²` and `1 fm² = 10 mb`,

    1 GeV⁻² = 0.3894 mb = 3.894 × 10⁵ nb.

The barn comes from nuclear physics, where `10⁻²⁸ m²` is roughly the size of a heavy nucleus, "as big as a barn".

**Example 6.21** (From GeV^-2 to barns). The program derives the conversion from the CODATA value of `ħc` in `qft.HBARC_MEV_FM` and checks the module's `GEV2_TO_MB`:

@@OUT 6.21@@

The quartic cross section at 10 GeV for `λ = 1` is `38.73 nb` ([§6.4.2](#642-φ⁴-scattering-at-tree-level)). The electromagnetic `e⁺e⁻ → μ⁺μ⁻` of Chapter 9, printed for scale, is 0.869 nb at the same energy.

#### Inelastic Reactions and the 1/v Law

When `|p_f| ≠ |p_i|`, the ratio `|p_f|/|p_i|` controls the threshold behaviour. In an *exothermic* reaction `a a → b b` with `m_b < m_a`, `|p_f|` stays finite as `|p_i| → 0`, so `σ ∝ 1/|p_i|` diverges while the rate `σv_rel` stays finite: the *1/v law* of slow-neutron capture, where a slow projectile simply spends longer near the target. In an *endothermic* reaction, `m_b > m_a`, nothing happens below `√s = 2m_b`, and above it `σ ∝ |p_f| ∝ β_f` rises from zero.

**Example 6.22** (An inelastic reaction and the 1/v law). `a a → b b` with `|M|² = 1` and identical `b`, against `σ = |p_f|/(32πs|p_i|)`:

@@OUT 6.22@@

Exothermic: `σ` grows tenfold per tenfold drop in `|p_i|`, while `σv_rel = |p_f|/(16πsE_a)`, with `v_rel = 2|p_i|/E_a`, settles at `(√3/2)/(64π) = 4.307 × 10⁻³`. Endothermic: `σ` rises from zero with `β_f`. The threshold laws of potential scattering (the advanced quantum mechanics book, §6.3.3) show the same two behaviours.

#### Exercises

**Exercise 6.21.** At what `√s` is the `λ = 1` quartic cross section `λ²/(32πs)` equal to 1 nb?

<details><summary>Answer</summary>

`s = 0.3894 × 10⁶ nb·GeV²/(32π · 1 nb) = 3873` GeV², so `√s = 62.2` GeV.

</details>

**Exercise 6.22.** In the exothermic case of Example 6.22, predict `σ(|p_i| = 0.001)/σ(|p_i| = 0.01)`, and explain the small deviation.

<details><summary>Answer</summary>

About 10, since `σ ∝ 1/|p_i|`. The program gives 10.0003: between the two momenta `s` changes by `1.0 × 10⁻⁴` and `|p_f|` by `−0.7 × 10⁻⁴`, relative, and the two nearly cancel.

</details>

**Exercise 6.23.** For distinguishable massless particles with `|M|² = 1 + cos²θ`, the shape of `e⁺e⁻ → μ⁺μ⁻` in Chapter 9, show that `σ = 1/(12πs)` and evaluate it at `√s = 10` GeV.

<details><summary>Answer</summary>

`σ = (1/(64π²s)) · 2π∫(1 + c²)dc = (1/(64π²s)) · 16π/3 = 1/(12πs) = 2.652582 × 10⁻⁴` GeV⁻² at `s = 100` GeV², as `cross_section_2to2(lambda c: 1 + c**2, 10.0, 0.0, 0.0)` confirms.

</details>

