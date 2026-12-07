## 6.4 Mandelstam Variables and φ⁴ Scattering

The amplitude of a `2 → 2` process is a Lorentz-invariant function of four momenta, and it can depend on them only through invariants. This sub chapter introduces the three Mandelstam invariants, computes the complete tree-level cross section of quartic scalar theory, and settles the factor that identical particles require.

### 6.4.1 Mandelstam Invariants

Four on-shell momenta with one conservation law leave only two independent invariants. Mandelstam's choice of them is symmetric and has a direct physical meaning.

#### Three Invariants, Two Independent

For `1 + 2 → 3 + 4`, define

    s = (p₁ + p₂)²,   t = (p₁ − p₃)²,   u = (p₁ − p₄)².

`s` is the square of the total energy in the centre-of-mass frame, the energy available for producing particles. `t` is the square of the four-momentum transferred from particle 1 to particle 3, and `u` the momentum transferred from 1 to 4. Expanding the squares and using `p₄ = p₁ + p₂ − p₃` gives the identity (Exercise 6.24)

    s + t + u = m₁² + m₂² + m₃² + m₄².

So only two of the three are independent: at a given `s`, the remaining freedom is the scattering angle, which `t` measures. Because they are invariants, `s`, `t` and `u` take the same values in every frame, which is what makes them the natural arguments of `M`. The module's `mandelstam_invariants(p1, p2, p3, p4)` computes them with `minkowski_dot`.

Mandelstam variables play the role that the lengths of the sides play for a triangle: the triangle can be rotated and moved, and its coordinates change, but its side lengths do not, and they determine it completely.

**Example 6.23** (Mandelstam invariants in a boosted frame). An event with four different masses, `0.5 + 1.5 → 1.0 + 2.0` GeV at `√s = 7` GeV and `θ = 0.8`, is built in the centre-of-mass frame and then boosted along `y` with rapidity 0.6 by `qft.boost_matrix(0.6, (0, 1, 0))`:

@@OUT 6.23@@

The energy of particle 1 changes from 3.357 to 3.980 GeV, and every particle acquires a `y`-momentum, but `s = 49`, `t = −6.333463` and `u = −35.166537` GeV² do not change, and `s + t + u = 7.5 = Σm²` in both frames.

#### t, u and the Scattering Angle

In the centre-of-mass frame, `p₁ = (E₁, p_i)` and `p₃ = (E₃, p_f)`, and

    t = m₁² + m₃² − 2E₁E₃ + 2|p_i||p_f| cos θ.

At fixed `s` the energies and momenta are fixed, so `t` is a linear function of `cos θ`, and `dt = 2|p_i||p_f| d cos θ`. For elastic scattering of equal masses, `E₁ = E₃` and `|p_i| = |p_f| = p`, and

    t = −2p²(1 − cos θ),   u = −2p²(1 + cos θ).

Both are negative in the physical region, `−4p² ≤ t ≤ 0`: momentum transfer is spacelike. `t = 0` is forward scattering and `u = 0` backward scattering. Since `dΩ = 2π d cos θ` after the azimuthal integral, the cross section per unit `t` is

    dσ/dt = (π/(|p_i||p_f|)) dσ/dΩ = |M|² / (64π s |p_i|²),

a form that is invariant under boosts along the beam, because `t` and `s` are invariant.

The same function `M(s, t, u)` describes several processes. If particle 2 is moved from the initial to the final state as its antiparticle, the roles of the invariants are exchanged: the amplitude for `1 + 2 → 3 + 4` evaluated at `s ↔ t` describes `1 + 3̄ → 2̄ + 4`. This *crossing symmetry* follows from the fact that a Feynman diagram does not know which of its external lines are incoming: an outgoing particle of momentum `p` and an incoming antiparticle of momentum `−p` enter the same way. In quartic theory `M = −λ` is the same in every channel. For an exchange interaction, the three channels give poles at different places: in `s` when the exchanged particle can be produced, and in `t` or `u` when it is exchanged. Example 6.28 uses an amplitude with all three.

**Example 6.24** (t and the scattering angle). The program builds elastic events with `qft.qed_cm_kinematics(10, 0.5, 0.5, θ)` at three angles and compares `t` and `u` with the closed forms. It then integrates the quartic `dσ/dt` over the physical range of `t`:

@@OUT 6.24@@

The range of `t` is `4p² = s − 4m² = 99` GeV². Integrating `dσ/dt` over it gives `λ²/(16πs)`, twice the total cross section of [§6.4.2](#642-φ4-scattering-at-tree-level); the next section explains the factor two, which comes from identical particles.

#### Exercises

**Exercise 6.24.** Prove `s + t + u = Σm_i²`. Then check it numerically for random masses, angles and boosts.

<details><summary>Answer</summary>

`s + t + u = 3m₁² + m₂² + m₃² + m₄² + 2p₁·(p₂ − p₃ − p₄)`. Replace `p₃ + p₄` with `p₁ + p₂`: the bracket becomes `−p₁`, and `2p₁·(−p₁) = −2m₁²`. The program draws 200 random events, boosts each in a random direction, and finds `|s + t + u − Σm²|/s` below `10⁻¹⁴`.

</details>

**Exercise 6.25.** Derive `t = m₁² + m₃² − 2E₁E₃ + 2|p_i||p_f|cos θ` and the relation `dσ/dt = (π/(|p_i||p_f|)) dσ/dΩ`.

<details><summary>Answer</summary>

`t = (p₁ − p₃)² = m₁² + m₃² − 2p₁·p₃`, and `p₁·p₃ = E₁E₃ − |p_i||p_f|cos θ`. At fixed `s`, `dt = 2|p_i||p_f| d cos θ`. With `dσ = (dσ/dΩ) 2π d cos θ` (azimuthal symmetry), `dσ/dt = (2π/(2|p_i||p_f|)) dσ/dΩ`.

</details>

### 6.4.2 φ⁴ Scattering at Tree Level

Everything is now in place for a complete calculation: a Lagrangian, its Feynman rule, the amplitude, the cross section in GeV⁻² and in nanobarns.

#### The Total Cross Section

The theory is the real scalar field with

    ℒ = ½(∂_μφ)² − ½m²φ² − (λ/4!)φ⁴.

Example 6.11 gave `iM = −iλ` for `φφ → φφ` at lowest order. Since `|M|² = λ²` and the masses are equal, `|p_f| = |p_i|`, and the formula of [§6.3.3](#633-the-cm-cross-section-and-laboratory-units) gives

    dσ/dΩ|_CM = λ²/(64π²s).

The total cross section integrates over the sphere and includes the factor `1/2` for the two identical final particles, explained in [§6.4.3](#643-identical-particles):

    σ = ½ ∫dΩ dσ/dΩ = ½ · 4π · λ²/(64π²s) = λ²/(32πs).

**Example 6.25** (The phi^4 total cross section). The program evaluates the total quartic cross section `σ = λ²/(32πs)` for three masses at `√s = 10` GeV:

@@OUT 6.25@@

The result depends only on `s`, not on the mass of the particles, a point taken up below.

The recipe used here is the recipe for every tree-level process: write the Lagrangian, read off the vertex, assemble `M` from the diagrams, square, multiply by the phase space, and divide by the flux. Chapters 9 and 10 follow it with spinors and photons, and the only new work there is in `|M|²`.

#### Energy Dependence and Dimensional Analysis

The `1/s` fall is forced by dimensions. A cross section is an area, `[σ] = −2`, and the coupling `λ` is dimensionless. At energies far above the mass, the only scale left is `√s`, so `σ` must be a pure number times `1/s`. Any dimensionless coupling gives cross sections that fall like `1/s` at high energy; this is why, in Chapter 9, `σ(e⁺e⁻ → μ⁺μ⁻) = 4πα²/(3s)`.

What is less obvious is that the mass drops out even near threshold. In Example 6.25 the result is the same for `m = 0`, `0.5` and `2` GeV at `√s = 10` GeV. The mass enters only through `|p_f|/|p_i|` in `dσ/dΩ`, and for elastic scattering that ratio is one. A coupling with dimension would change this. In a theory with `g φ³/3!`, the amplitude `M ~ g²/(q² − m²)` has a scale of its own, and the cross section depends on `s/m²`.

**Example 6.26** (The 1/s fall of the phi^4 cross section). The program evaluates `cross_section_2to2` from just above threshold to 1 TeV with `λ = 1`, `m = 0.5` GeV:

@@OUT 6.26@@

The product `sσ` is the same at every energy, `3873` GeV²·nb. From 1.5 GeV to 1 TeV the cross section falls by almost six orders of magnitude, from 1.7 µb to 4 pb. Even at 1.5 GeV, close to the threshold of 1 GeV, it shows no threshold behaviour, because the reaction is elastic: the `β` of the final phase space cancels the `1/|p_i|` of the flux, as the paragraph above explained.

The dimensionless coupling also signals a limit. At high energy `σ ∝ λ²/s` stays below the bound that unitarity sets on each partial wave, which also falls like `1/s`, only if `λ` is not too large. For a strongly coupled theory, tree-level cross sections violate unitarity, which is a signal that perturbation theory has failed, as the zero-dimensional model of Chapter 5 showed from another side.

#### Exercises

**Exercise 6.26.** Using the table of Example 6.26, predict `σ` for `λ = 0.1` at `√s = 100` GeV without running the program.

<details><summary>Answer</summary>

`σ ∝ λ²`, so `σ = 0.01 × 0.387323 nb = 3.87323 × 10⁻³ nb`, or 3.87 pb.

</details>

**Exercise 6.27.** Explain why the elastic quartic cross section `σ = λ²/(32πs)` does not depend on the mass, while the inelastic cross sections of Example 6.22 do. What happens to the flux factor and to the phase space separately as `m → √s/2`?

<details><summary>Answer</summary>

As `m → √s/2`, `|p_i| → 0` and the flux `4|p_i|√s` vanishes, which would make `σ` diverge; but the final phase space `∝ |p_f|` vanishes at the same rate, because for elastic scattering `|p_f| = |p_i|`. The ratio is mass independent. For inelastic reactions the two momenta differ, and their ratio carries the masses.

</details>

### 6.4.3 Identical Particles

The factor `1/2` for identical final particles is easy to forget and easy to misplace. This section derives it, and shows that the differential cross section and the total cross section count different things.

#### Counting Each Final State Once

In `φφ → φφ`, the out states `|p₃p₄⟩` and `|p₄p₃⟩` are the same state, because the creation operators commute: `a†_{p₃}a†_{p₄}|0⟩ = a†_{p₄}a†_{p₃}|0⟩`. Bosons are symmetric under exchange, as in the quantum mechanics book, §12.1.1. The phase-space integral `∫dΠ₂` over all directions of `p₃` therefore visits every final state twice: once with particle "3" going in direction `n` and "4" going in direction `−n`, and once with the labels reversed. To count each state once, the total cross section carries a factor `1/2`. For `n` identical particles in the final state the factor is `1/n!`, because `n!` orderings of the labels describe the same state.

The same factor appears in the completeness relation used in the optical theorem of [§6.1.3](#613-unitarity-and-the-optical-theorem), and in the decay `Φ → χχ` of Exercise 6.16. It does not appear for identical *initial* particles: the in state is one state whatever its labels, and the flux counts the collisions of one beam particle with one target particle.

**Example 6.27** (Forgetting the identical-particle factor). The program evaluates the cross section with and without the factor `1/2`:

@@OUT 6.27@@

The difference is a factor of two in every rate computed from `σ`. It is the most common error in cross-section calculations, and the argument above is why the `1/2` is right.

#### Particles Against Events

**Example 6.28** (Particles against events). The difference between counting particles and counting events shows up clearly in an angle-dependent amplitude. Let the massless field `φ` couple to a heavier scalar `X` of mass 2 GeV through `ℒ ⊃ −(g/2)Xφ²`, with `g = 1` GeV. Then `φφ → φφ` proceeds by exchange of `X` in all three channels,

    M = −g²[1/(s − M_X²) + 1/(t − M_X²) + 1/(u − M_X²)],

which is symmetric under `t ↔ u`, that is, under `θ → π − θ`, as an amplitude with identical final particles must be. At `√s = 10` GeV the program computes `σ` with `cross_section_2to2` and checks it by integrating `dσ/dt = |M|²/(16πs²)` (the massless form of the `dσ/dt` formula) over `t` instead of the angle. Then it integrates `dσ/dΩ` over the whole sphere and over the forward hemisphere alone:

@@OUT 6.28@@

The total cross section is the same by both routes. The integral of `dσ/dΩ` over the full sphere is exactly `2σ`, and over the forward hemisphere exactly `σ`.

The last two lines say what the two cross sections count. `dσ/dΩ` has no factor `1/2`. A detector at angle `θ` registers a particle, whichever label the theory gave it, and `dσ/dΩ` is the rate at which particles arrive in `dΩ` per unit flux. Each event sends two particles into the sphere, so `∫dΩ dσ/dΩ = 2σ`: the integral counts particles. In the centre-of-mass frame the two particles are back to back, so exactly one of them lands in the forward hemisphere (apart from the set of measure zero at `θ = π/2`), and the hemisphere integral counts each event once. The total cross section `σ` is the rate of *events*.

An analogy is a photographer counting couples leaving a dance. Counting people who walk through the door gives twice the number of couples. Counting only those who leave through the left side, when every couple splits left and right, gives the number of couples. The theory sums over people; the total cross section must count couples.

The failure mode is easy to fall into. Computing `σ` as the integral of `dσ/dΩ` over the full sphere, as one would for distinguishable particles, doubles every rate, as Example 6.27 shows. Computing `dσ/dΩ` from `σ` by including the `1/2` halves the angular distribution that a detector sees. The rule is: no `1/2` in `dσ/dΩ`, and a `1/2` in `σ`, or equivalently integrate over half the sphere.

#### Exercises

**Exercise 6.28.** A heavy scalar decays into three identical massless scalars. What factor must multiply `∫|M|²dΠ₃` in the total width, and why?

<details><summary>Answer</summary>

`1/3! = 1/6`. The `3! = 6` permutations of the labels of three identical particles describe the same final state, and the unrestricted phase-space integral counts each state six times.

</details>

**Exercise 6.29.** For the isotropic quartic cross section, what fraction of `∫dΩ dσ/dΩ` lies in the forward hemisphere? Why does this fraction alone not tell you that the hemisphere integral counts events?

<details><summary>Answer</summary>

One half, because `dσ/dΩ` is constant. The fraction would also be one half for distinguishable particles with a flat distribution. What makes the hemisphere integral count events is the back-to-back kinematics of identical particles: each event puts exactly one particle in each hemisphere, so the hemisphere integral equals `σ` for any `|M|²` symmetric under `θ → π − θ`, as in Example 6.28 where the distribution is strongly peaked forward and backward.

</details>

**Exercise 6.30.** Two distinguishable scalars `φ₁` and `φ₂` of equal mass scatter through `ℒ ⊃ −(λ′/4)φ₁²φ₂²`. Find `M(φ₁φ₂ → φ₁φ₂)` and `σ`, and compare with `φφ → φφ`.

<details><summary>Answer</summary>

The vertex `−iλ′/4` is multiplied by the `2·2 = 4` ways of attaching `φ₁` lines to the two `φ₁` fields and `φ₂` lines to the two `φ₂` fields, so `M = −λ′`. The final particles are distinguishable, there is no `1/2`, and `σ = λ′²/(16πs)`, twice the quartic result at `λ′ = λ`. The angular distribution of `φ₁` is the same flat `λ′²/(64π²s)`, and each event now has exactly one `φ₁`.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton University Press, 2010.
- H. Lehmann, K. Symanzik and W. Zimmermann, *Zur Formulierung quantisierter Feldtheorien*, Nuovo Cimento, 1955.
- J. R. Taylor, *Scattering Theory: The Quantum Theory of Nonrelativistic Collisions*, Wiley, 1972.
