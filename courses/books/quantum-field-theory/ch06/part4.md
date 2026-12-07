## 6.4 Mandelstam Variables and φ⁴ Scattering

A `2 → 2` amplitude is an invariant function of four momenta, so it depends on them only through invariants. This sub chapter introduces them, completes the quartic calculation, and settles the identical-particle factor.

### 6.4.1 Mandelstam Invariants

Four on-shell momenta and one conservation law leave two independent invariants. Mandelstam's choice is symmetric and physical.

#### Three Invariants, Two Independent

For `1 + 2 → 3 + 4`, define

    s = (p₁ + p₂)²,   t = (p₁ − p₃)²,   u = (p₁ − p₄)².

`s` is the squared centre-of-mass energy; `t` and `u` are the squared four-momenta transferred from particle 1 to particles 3 and 4. With `p₄ = p₁ + p₂ − p₃` (Exercise 6.24),

    s + t + u = m₁² + m₂² + m₃² + m₄²,

so at fixed `s` the remaining freedom is the scattering angle, measured by `t`. Being invariants, `s`, `t` and `u` are the same in every frame, like the side lengths of a triangle that is moved and rotated. `qft.mandelstam_invariants(p1, p2, p3, p4)` computes them with `minkowski_dot`.

**Example 6.23** (Mandelstam invariants in a boosted frame). An event `0.5 + 1.5 → 1.0 + 2.0` GeV at `√s = 7` GeV and `θ = 0.8`, built in the centre-of-mass frame and boosted along `y` with rapidity 0.6:

@@OUT 6.23@@

`E₁` changes from 3.357 to 3.980 GeV, but `s = 49`, `t = −6.333463` and `u = −35.166537` GeV² do not, and `s + t + u = 7.5 = Σm²`.

#### t, u and the Scattering Angle

In the centre-of-mass frame,

    t = m₁² + m₃² − 2E₁E₃ + 2|p_i||p_f| cos θ,

linear in `cos θ` at fixed `s`, with `dt = 2|p_i||p_f| d cos θ`. For elastic scattering of equal masses,

    t = −2p²(1 − cos θ),   u = −2p²(1 + cos θ),

both negative, `−4p² ≤ t ≤ 0`: momentum transfer is spacelike. Since `dΩ = 2π d cos θ`,

    dσ/dt = (π/(|p_i||p_f|)) dσ/dΩ = |M|² / (64π s |p_i|²),

a form built from invariants. The same function `M(s, t, u)` also describes the *crossed* processes: moving particle 2 to the final state as its antiparticle exchanges the roles of `s` and `t`, because a Feynman diagram does not know which external lines are incoming. In quartic theory `M = −λ` in every channel; an exchange amplitude has a pole in each, as in Example 6.29.

**Example 6.24** (t and the scattering angle). Elastic events from `qft.qed_cm_kinematics(10, 0.5, 0.5, θ)` at three angles, then the quartic `dσ/dt` integrated over the physical range:

@@OUT 6.24@@

The range of `t` is `4p² = s − 4m² = 99` GeV², and integrating `dσ/dt` over it gives `λ²/(16πs)`, twice the total cross section of [§6.4.2](#642-φ⁴-scattering-at-tree-level). [§6.4.3](#643-identical-particles) explains the factor two.

#### The Yukawa Potential from t-Channel Exchange

The `t` channel connects field theory to the potentials of quantum mechanics. Let two distinguishable heavy scalars of masses `m₁`, `m₂` exchange a scalar `X` of mass `M_X` through couplings `−(g₁/2)Xφ₁² − (g₂/2)Xφ₂²`. The vertices are `−ig₁` and `−ig₂`, and the single diagram gives

    iM = (−ig₁)(−ig₂) i/(t − M_X²),   M = g₁g₂/(|q|² + M_X²),

where in the non-relativistic limit the energy transfer vanishes and `t = −|q|²`, with `q` the momentum transfer. The Born approximation of potential scattering (the advanced quantum mechanics book, §6.2.1) gives `f(θ) = −(m_red/2π)Ṽ(q)`, with `m_red` the reduced mass and `Ṽ` the Fourier transform of the potential. Comparing `dσ/dΩ = |f|²` with `|M|²/(64π²s)` at `√s ≈ m₁ + m₂` gives `f = M/(8π√s)`, so

    Ṽ(q) = −M/(4m₁m₂) = −(g₁g₂/(4m₁m₂)) · 1/(|q|² + M_X²).

The factor `4m₁m₂` is the relativistic normalization `2m` of each heavy particle's state. Transforming back, `V(r) = −(g₁g₂/(4m₁m₂)) e^{−M_X r}/(4πr)`: an attractive Yukawa potential whose range is the Compton wavelength of the exchanged particle, as Chapter 1 anticipated. Scalar exchange between like particles always attracts, whereas vector exchange, as by the photon, repels like charges (Peskin and Schroeder 1995, Section 4.7).

**Example 6.25** (The Yukawa potential from t-channel exchange). The Fourier integral of `1/(q² + M²)` converges only conditionally, so the program splits off `1/q²`, whose transform is exactly `1/(4πr)`, and transforms the remainder `−M²/(q²(q² + M²))` with the module's `radial_fourier_3d`, the Gauss–Legendre routine of Chapter 1:

@@OUT 6.25@@

The propagator in momentum space is the Yukawa potential in position space, to eight digits from `r = 0.5` to `4`, where it has fallen by a factor of 265.

#### Exercises

**Exercise 6.24.** Prove `s + t + u = Σm_i²`, and check it for random masses, angles and boosts.

<details><summary>Answer</summary>

`s + t + u = 3m₁² + m₂² + m₃² + m₄² + 2p₁·(p₂ − p₃ − p₄)`. Replace `p₃ + p₄` with `p₁ + p₂`: the bracket becomes `−p₁`, giving `−2m₁²`. For 200 random boosted events the program finds `|s + t + u − Σm²|/s < 10⁻¹⁴`.

</details>

**Exercise 6.25.** Derive the expression for `t` in the centre-of-mass frame and `dσ/dt = (π/(|p_i||p_f|)) dσ/dΩ`.

<details><summary>Answer</summary>

`t = m₁² + m₃² − 2p₁·p₃` with `p₁·p₃ = E₁E₃ − |p_i||p_f|cos θ`. Then `dt = 2|p_i||p_f|d cos θ` and `dσ = (dσ/dΩ)2π d cos θ`.

</details>

### 6.4.2 φ⁴ Scattering at Tree Level

Everything is in place for a complete calculation, from Lagrangian to nanobarns.

#### The Total Cross Section

The theory is

    ℒ = ½(∂_μφ)² − ½m²φ² − (λ/4!)φ⁴.

Example 6.11 gave `iM = −iλ`. With `|M|² = λ²` and `|p_f| = |p_i|`, `dσ/dΩ = λ²/(64π²s)`, and the total cross section, with the `1/2` for identical final particles,

    σ = ½ ∫dΩ dσ/dΩ = ½ · 4π · λ²/(64π²s) = λ²/(32πs).

The recipe is the one for every tree-level process: Lagrangian, vertex, diagrams, `|M|²`, phase space, flux. Chapters 9 and 10 follow it with spinors and photons, and the new work there is all in `|M|²`.

**Example 6.26** (The phi^4 total cross section). `σ` for three masses at `√s = 10` GeV:

@@OUT 6.26@@

The result does not depend on the mass at all.

#### Energy Dependence and Dimensional Analysis

The `1/s` fall is forced by dimensions: `[σ] = −2`, `λ` is dimensionless, and far above the mass the only scale is `√s`. Every dimensionless coupling gives `σ ∝ 1/s` at high energy, which is why `σ(e⁺e⁻ → μ⁺μ⁻) = 4πα²/(3s)` in Chapter 9. Less obvious is that the mass drops out even near threshold. It enters only through `|p_f|/|p_i|`, which is one for elastic scattering: the vanishing flux and the vanishing phase space cancel. A dimensionful coupling, as in `gφ³/3!` with `M ~ g²/(q² − m²)`, brings its own scale and a dependence on `s/m²`.

**Example 6.27** (The 1/s fall of the phi^4 cross section). From just above threshold to 1 TeV, `λ = 1`, `m = 0.5` GeV:

@@OUT 6.27@@

`sσ = 3873` GeV²·nb at every energy, and `σ` falls from 1.7 µb to 4 pb. A dimensionless coupling also signals a limit: unitarity bounds each partial wave by an amount that also falls like `1/s`, and a large enough `λ` violates the bound at tree level. Perturbation theory has then failed, as the zero-dimensional model of Chapter 5 showed from another side.

#### Exercises

**Exercise 6.26.** From Example 6.27, predict `σ` for `λ = 0.1` at `√s = 100` GeV.

<details><summary>Answer</summary>

`σ ∝ λ²`: `0.01 × 0.387323 nb = 3.87323 × 10⁻³ nb = 3.87` pb.

</details>

**Exercise 6.27.** As `m → √s/2`, what happens to the flux factor and to the phase space separately, and why does `σ` stay finite?

<details><summary>Answer</summary>

`|p_i| → 0`, so the flux `4|p_i|√s` vanishes; the phase space `∝ |p_f|` vanishes at the same rate, because `|p_f| = |p_i|` for elastic scattering. Their ratio, and `σ`, are mass independent.

</details>

### 6.4.3 Identical Particles

The factor `1/2` for identical final particles is easy to forget and easy to misplace. Here is where it comes from and what it does not apply to.

#### Counting Each Final State Once

In `φφ → φφ`, `|p₃p₄⟩` and `|p₄p₃⟩` are the same state, because `a†_{p₃}a†_{p₄} = a†_{p₄}a†_{p₃}`: bosons are symmetric under exchange (the quantum mechanics book, §12.1.1). Integrating over all directions of `p₃` visits each final state twice, with the labels exchanged, so the total cross section carries `1/2`, and for `n` identical final particles `1/n!`. The same factor belongs in the completeness sum of the optical theorem ([§6.1.3](#613-unitarity-and-the-optical-theorem)) and in the decay of Exercise 6.16. There is none for identical *initial* particles: the in state is one state, and the flux counts collisions of one beam particle with one target particle.

**Example 6.28** (Forgetting the identical-particle factor). The quartic cross section with and without the `1/2`:

@@OUT 6.28@@

Forgetting the `1/2` doubles every rate computed from `σ`, the commonest error in cross-section calculations.

#### Particles Against Events

`dσ/dΩ` has no `1/2`. A detector at angle `θ` registers a particle, whichever label the theory gave it, so `dσ/dΩ` is the rate of particles into `dΩ`, and `∫dΩ dσ/dΩ = 2σ` counts particles. In the centre-of-mass frame the two are back to back, so exactly one lands in the forward hemisphere, and the hemisphere integral counts events. Count people leaving a dance through a door and you get twice the number of couples; count only those leaving on the left, when every couple splits left and right, and you get the couples. `σ` is the rate of events.

**Example 6.29** (Particles against events). Let massless `φ` couple to a scalar `X` of mass 2 GeV through `ℒ ⊃ −(g/2)Xφ²`, `g = 1` GeV. Then `φφ → φφ` proceeds by `X` exchange in all three channels,

    M = −g²[1/(s − M_X²) + 1/(t − M_X²) + 1/(u − M_X²)],

symmetric under `t ↔ u`, that is `θ → π − θ`, as it must be for identical final particles. At `√s = 10` GeV the program computes `σ` with `cross_section_2to2`, checks it by integrating the massless `dσ/dt = |M|²/(16πs²)` over `t`, and integrates `dσ/dΩ` over the sphere and over the forward hemisphere:

@@OUT 6.29@@

Both routes give the same `σ`. The sphere integral is exactly `2σ` and the hemisphere integral exactly `σ`, although the distribution is strongly peaked forward and backward. The rule: no `1/2` in `dσ/dΩ`; a `1/2` in `σ`, or equivalently integrate over half the sphere.

#### Exercises

**Exercise 6.28.** A heavy scalar decays to three identical massless scalars. What factor multiplies `∫|M|²dΠ₃` in the width?

<details><summary>Answer</summary>

`1/3! = 1/6`: the six orderings of the labels describe the same final state.

</details>

**Exercise 6.29.** For the isotropic quartic cross section, what fraction of `∫dΩ dσ/dΩ` lies in the forward hemisphere? Why does that fraction alone not prove that the hemisphere integral counts events?

<details><summary>Answer</summary>

One half, but a flat distribution of distinguishable particles gives one half too. What makes the hemisphere count events is back-to-back kinematics, which puts one particle in each hemisphere for any `|M|²` symmetric under `θ → π − θ`, as Example 6.29 shows for a peaked distribution.

</details>

**Exercise 6.30.** Distinguishable scalars `φ₁`, `φ₂` of equal mass scatter through `ℒ ⊃ −(λ′/4)φ₁²φ₂²`. Find `M(φ₁φ₂ → φ₁φ₂)` and `σ`.

<details><summary>Answer</summary>

The `2·2 = 4` ways of attaching the lines cancel the `1/4`, so `M = −λ′`. There is no `1/2`, and `σ = λ′²/(16πs)`, twice the quartic result at equal coupling: each event now has exactly one `φ₁`.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton University Press, 2010.
- H. Lehmann, K. Symanzik and W. Zimmermann, *Zur Formulierung quantisierter Feldtheorien*, Nuovo Cimento, 1955.
- J. R. Taylor, *Scattering Theory: The Quantum Theory of Nonrelativistic Collisions*, Wiley, 1972.
