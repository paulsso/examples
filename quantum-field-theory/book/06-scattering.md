# Chapter 6 — Scattering: The S-Matrix, LSZ and Cross Sections

Everything we know about the particles of nature was learned by making them collide and counting what came out. A theory of particles must therefore answer a practical question: two particles approach with known momenta; what is the probability per unit time that they turn into a given set of outgoing particles, and at what angles? The answer is a *cross section* for a collision and a *decay rate* for a single unstable particle, the two numbers that connect quantum field theory to a detector. [Chapter 5](05-feynman-diagrams.md) built the machinery for correlation functions `⟨Ω|T φ(x₁)…φ(x_n)|Ω⟩` as sums of Feynman diagrams. This chapter turns them into measurable numbers.

Three steps lead there. The *S-matrix* is the overlap between an incoming state of free particles prepared in the far past and an outgoing state detected in the far future; stripping off the part in which nothing happens and the momentum δ-function leaves the *invariant amplitude* `M`. The *LSZ reduction formula* of Lehmann, Symanzik and Zimmermann (1955) shows that `M` sits in the correlation functions as the coefficient of a product of poles, so that `iM` is the sum of *amputated, connected* diagrams. Finally, squaring a δ-function, dividing by the flux and integrating over *Lorentz-invariant phase space* converts `|M|²` into a rate.

After the chapter you will be able to compute a tree-level cross section or decay width from a Lagrangian and quote it in nanobarns or seconds, check the Lorentz invariance of phase space by Monte Carlo, use the Mandelstam invariants `s`, `t` and `u`, and avoid the commonest factor-of-two error of the subject, the one for identical particles. The running example is the quartic scalar theory of [Chapter 5](05-feynman-diagrams.md#511-the-free-part-and-the-interaction), whose single vertex gives `M = −λ` and `σ = λ²/(32πs)`. [Chapter 9](09-qed-tree-level.md) and [Chapter 10](10-compton-mott-bhabha.md) apply the same formulas to QED.

Conventions: natural units `ħ = c = 1`, metric `(+, −, −, −)`, energies in GeV. Cross sections come out in GeV⁻², and `1 GeV⁻² = 0.3894 mb` converts them to barns (`1 b = 10⁻²⁸ m²`); `ħc = 197.327 MeV·fm` converts lengths. One-particle states are normalized as in [Chapter 3](03-canonical-quantization.md#331-the-vacuum-and-one-particle-states), `⟨p|q⟩ = 2E_p(2π)³δ³(p − q)`. Only scalar particles appear, so there are no γ-matrices; spinors enter in [Chapter 7](07-dirac-field.md). The program `book/examples/ch06.py` prints and checks every number quoted, using the course module `qft.py`, and the notebook `notebooks/ch06-scattering.ipynb` draws the figures described here in words.

## 6.1 Asymptotic States and the S-Matrix

A collision has a before and an after, and in both the particles are far apart and free. This sub chapter defines the in and out states, the S-matrix and the amplitude `M`, and shows what unitarity says about `M`.

### 6.1.1 In and Out States

A scattering experiment is specified by what happens long before and long after the collision, not during it.

#### Wave Packets Far Apart

A real experiment prepares *wave packets*, superpositions of plane waves localized well enough to be aimed and broad enough that the momentum is sharp. At `t → −∞` two packets approach from far apart; at `t → +∞` the outgoing packets fly toward the detectors. In both limits the particles are farther apart than the range of any force, so they move freely, and the *in states* and *out states* can be labelled by the quantum numbers of free particles: momenta, spins and species.

Think of billiards filmed from the ceiling. The balls roll straight, meet for an instant and roll away straight. Photographs of the beginning and the end show only free motion; the physics of the collision lies entirely in the relation between the two pictures. The S-matrix is that relation.

How good is the separation? A force carried by a particle of mass `m` has the range `ħ/(mc)`, the length scale of the `e^{−mr}` tail met in [Chapter 1](01-why-fields.md#112-compton-wavelengths-and-cross-sections).

**Example 6.1** (The time and length scales of a collision). The program evaluates `qft.compton_wavelength_fm` for the charged pion (139.570 MeV), which carries the longest-range nuclear force, and compares the time to cross two ranges at the speed of light with the flight time to a detector one metre away:

```text
--- Example 6.1: The time and length scales of a collision
range of the pion-exchange force hbar/(m_pi c) = 1.4138 fm
time to cross 2 ranges at v = c: 9.432e-24 s
time to reach a detector 1 m away: 3.336e-09 s   ratio 3.54e+14
```

The collision lasts `10⁻²³` s; the flight to the detector lasts `3.5 × 10¹⁴` times longer. The limits `t → ±∞` are an excellent idealization: detectors see asymptotic free motion.

#### Labelling States by Free Momenta

The asymptotic states are built from the free one-particle states `|p⟩ = √(2E_p) a_p†|0⟩` of [Chapter 3](03-canonical-quantization.md#331-the-vacuum-and-one-particle-states). Their normalization `⟨p|q⟩ = 2E_p(2π)³δ³(p − q)` is Lorentz invariant because the measure `d³p/(2E_p)` is invariant, so `2E_pδ³(p − q)`, which integrates to one against it, is invariant too. One proof writes the measure as an integral over the mass shell,

    d³p/(2E_p) = d⁴p δ(p² − m²) θ(p⁰),

where every factor on the right is invariant under proper Lorentz transformations (Exercise 6.2). A second proof differentiates a boost. Along `z` with rapidity `η` ([§1.2.2](01-why-fields.md#122-boosts-and-rapidity)), `p′_z = p_z cosh η + E sinh η`, the transverse components are unchanged, and with `dE/dp_z = p_z/E`,

    dp′_z/dp_z = cosh η + (p_z/E) sinh η = E′/E,

so `d³p′/E′ = d³p/E`: the momentum-space volume element stretches by the same factor as the energy.

**Example 6.2** (The invariant measure d3p/(2E)). The program boosts an on-shell momentum (`m = 1`, `p_x = 0.3`) with `qft.boost_matrix(0.8, (0, 0, 1))` and differentiates `p′_z` by central differences:

```text
--- Example 6.2: The invariant measure d3p/(2E)
boost along z, rapidity 0.8, m = 1.0:  dp'_z/dp_z (finite difference) against E'/E
     p_z       dp'_z/dp_z      E'/E
   -2.00    0.55014283    0.55014283
    0.00    1.33743495    1.33743495
    0.50    1.72103830    1.72103830
    3.00    2.17620027    2.17620027
```

The Jacobian equals `E′/E` to eight digits, from 0.55 for momenta moving against the boost to 2.18 for momenta moving with it. With the factor `2E_p` in the normalization, every inertial observer counts the states in a momentum bin the same way. Every phase-space integral of this chapter is built from `d³p/((2π)³2E_p)`.

#### Exercises

**Exercise 6.1.** Find the range `ħ/(M_Z c)` of a force carried by the `Z` boson (`M_Z = 91.1876` GeV), in fm and in metres.

<details><summary>Answer</summary>

`197.327 MeV·fm / 91187.6 MeV = 2.164 × 10⁻³ fm = 2.164 × 10⁻¹⁸ m`, about 650 times shorter than the pion range. This is why the weak interaction looks like a contact interaction at low energy.

</details>

**Exercise 6.2.** Show that `∫d⁴p δ(p² − m²)θ(p⁰) f(p) = ∫d³p/(2E_p) f(E_p, p)` for any `f`.

<details><summary>Answer</summary>

At fixed `p`, `p² − m² = (p⁰)² − E_p²` vanishes at `p⁰ = ±E_p`, and `θ(p⁰)` keeps `+E_p`. With `δ(g(p⁰)) = δ(p⁰ − E_p)/|g′(E_p)|` and `g′ = 2p⁰`, the `p⁰` integral gives `f(E_p, p)/(2E_p)`.

</details>

### 6.1.2 The S-Matrix and the Invariant Amplitude

The S-matrix is the table of overlaps between in and out states. A two-level toy shows how it conserves energy, and stripping it down gives `M`.

#### S = U(+∞, −∞)

The amplitude for the in state `|k_A k_B⟩_in` to be found in the out state `|p₁…p_n⟩_out` is their overlap. Since both are labelled like free states, it can be written as a matrix element of one operator between free states,

    _out⟨p₁…p_n|k_A k_B⟩_in = ⟨p₁…p_n| S |k_A k_B⟩.

In the interaction picture of [Chapter 5](05-feynman-diagrams.md#512-the-dyson-series), `S` is the limit of the Dyson series,

    S = U(+∞, −∞) = T exp(−i ∫_{−∞}^{∞} dt H_I(t)),

the same construction as in time-dependent perturbation theory (the advanced quantum mechanics book, §4.1.2): free evolution is removed, and what remains is the change the interaction causes. With no interaction, `S = 1`.

This formula is a heuristic. It assumes that interacting states become free states as the interaction switches off, which is not quite true in field theory: a particle is never free of its cloud of virtual quanta. The LSZ formula of [§6.2](#62-the-lsz-reduction-formula) avoids the assumption and confirms the Feynman rules the naive formula suggests.

**Example 6.3** (The S-matrix of a pulsed two-level system). Take `H₀ = (d/2)σ_z` and a pulse `V(t) = g e^{−t²/τ²}σ_x`, so that `H_I(t) = g e^{−t²/τ²}(σ₊e^{idt} + σ₋e^{−idt})`. The program integrates `i dU/dt = H_I U` from `−8τ` to `+8τ` with an adaptive Runge–Kutta method. With `d = 0` the `H_I` at different times commute, time ordering does nothing, and the exact answer is a rotation by the *pulse area* `θ = gτ√π`, `S = cos θ − i sin θ σ_x`:

```text
--- Example 6.3: The S-matrix of a pulsed two-level system
g = 0.5, tau = 1.0, no detuning: pulse area theta = g tau sqrt(pi) = 0.886227
  S (numerical) = [[0.632339+0.000000i, 0.000000-0.774691i],
                   [0.000000-0.774691i, 0.632339+0.000000i]]
  exact cos(theta) = 0.632339, sin(theta) = 0.774691
  transition probability |S_21|^2 = 0.600147; first-order |T_21|^2 ~ theta^2 = 0.785398
  max |S^dagger S - 1| < 1e-9; max |S - exp(-i theta sigma_x)| < 1e-9
```

The numerical `S` is the exact rotation, and unitary. The transition probability `sin²θ = 0.600` is below the first-order estimate `θ² = 0.785`: at `θ = 0.89` first-order perturbation theory, which does not conserve probability, overshoots.

#### Energy Conservation from an Infinite Time

To first order in `g` the Dyson series gives

    S₂₁ ≈ −i ∫dt g e^{−t²/τ²} e^{−idt} = −i g τ√π e^{−d²τ²/4},

the Fourier transform of the pulse at the level spacing `d`. A short pulse has a broad spectrum and drives transitions that do not conserve the unperturbed energy; a long pulse drives only `d ≈ 0`. As `τ → ∞`, `τ√π e^{−d²τ²/4} → 2πδ(d)`: the height grows like `τ`, the width shrinks like `1/τ`, and the area stays `2π`.

**Example 6.4** (Energy conservation from a long pulse). At `g = 10⁻³` the program compares the numerical `S₂₁` with the first-order formula, then follows the line as `τ` grows:

```text
--- Example 6.4: Energy conservation from a long pulse
first-order amplitude S_21 = -i g tau sqrt(pi) exp(-d^2 tau^2/4), g = 0.001:
   tau    detuning d    S_21/(-i g) numerical    first order
     1       0.0         1.772453               1.772454
     1       2.0         0.652049               0.652049
     4       0.5         2.608170               2.608197
     4       1.0         0.129851               0.129854
  as tau grows the line narrows and its area stays 2 pi:
   tau    peak tau sqrt(pi)   FWHM 4 sqrt(ln 2)/tau   area
      1        1.7725            3.3302          6.283185
      4        7.0898            0.8326          6.283185
     16       28.3593            0.2081          6.283185
```

First order agrees to a few parts in 10⁵, the size of the next correction. From `τ = 1` to 16 the peak grows sixteenfold and the width `4√(ln 2)/τ` shrinks sixteenfold, while the area stays `2π`. In field theory the interaction acts for all time and over all space, and the same mechanism produces `(2π)⁴δ⁴(P_in − P_out)`: time translation invariance gives the energy δ-function, space translation invariance the momentum one. It is the `sinc²` line of the advanced quantum mechanics book, §4.2.2, becoming a δ-function.

#### S = 1 + iT and the Invariant Amplitude

Most of the time the particles miss each other, so separate the part in which nothing happens:

    S = 1 + iT.

Every matrix element of the *transfer matrix* `T` contains the momentum δ-function. Removing it, with conventional factors, defines the *invariant amplitude* `M`:

    ⟨p₁…p_n| iT |k_A k_B⟩ = (2π)⁴ δ⁴(k_A + k_B − Σ_f p_f) · iM(k_A, k_B → p₁, …, p_n).

`M` is Lorentz invariant, because the states and the δ-function are, and it is what Feynman diagrams compute. In quartic scalar theory the lowest order is `iM = −iλ`, independent of the momenta, as [§6.2.2](#622-the-reduction-formula) proves.

The mass dimension of `M` depends only on the number of legs. A state `|p⟩` has dimension `−1` (`2Eδ³` has dimension `1 − 3 = −2`), and `δ⁴` has dimension `−4`, so with `n` external particles

    [M] = 4 − n.

**Example 6.5** (The mass dimension of M). The program tabulates `[M]` against explicit tree-level amplitudes, and adds up dimensions in the rate formulas of [§6.3.1](#631-from-the-amplitude-to-a-rate), with `[dΠ_n] = 2n_f − 4` for `n_f` final particles:

```text
--- Example 6.5: The mass dimension of M
  n legs   [<out|in>]   [delta^4]   [M] = 4 - n   tree-level example
    3         -3          -4            1         phi^3: M = -g, [g] = 1
    4         -4          -4            0         phi^4: M = -lambda, [lambda] = 0
    5         -5          -4           -1         (none in phi^3 or phi^4 at tree level)
    6         -6          -4           -2         phi^4, 2 -> 4: M ~ lambda^2/(p^2 - m^2)
  dimension of sigma for 2 -> n_f and of Gamma for 1 -> n_f:
    n_f = 2: [sigma] = -2, [Gamma] = 1
    n_f = 3: [sigma] = -2, [Gamma] = 1
    n_f = 4: [sigma] = -2, [Gamma] = 1
```

A cubic coupling `g` has dimension 1 and gives `M = −g` with three legs; the quartic `λ` is dimensionless and gives `M = −λ` with four. A cross section is always an area, `[σ] = −2`, and a width an energy, `[Γ] = 1`, whatever the final state. A `2 → 2` amplitude with dimensions is wrong before any number is computed.

#### Exercises

**Exercise 6.3.** Derive `S₂₁ ≈ −igτ√π e^{−d²τ²/4}` from the first-order Dyson term.

<details><summary>Answer</summary>

`S ≈ 1 − i∫dt H_I(t)`, and `⟨2|H_I|1⟩ = g e^{−t²/τ²}e^{−idt}`. Completing the square, `−t²/τ² − idt = −(t + idτ²/2)²/τ² − d²τ²/4`, and the shifted Gaussian integrates to `τ√π`.

</details>

**Exercise 6.4.** Predict `|S₂₁|²/g²` for the weak pulse at `τ = 4`, `d = 1`.

<details><summary>Answer</summary>

`πτ²e^{−d²τ²/2} = 16πe^{−8} = 0.016862`, the square of the first-order value 0.129854 in Example 6.4.

</details>

**Exercise 6.5.** In `d` spacetime dimensions the action is dimensionless. Find the dimensions of `φ`, of `λ₄` in `λ₄φ⁴/4!` and of `λ₆` in `λ₆φ⁶/6!`, for `d = 2, 3, 4, 6`.

<details><summary>Answer</summary>

`[ℒ] = d` and `(∂φ)²` give `[φ] = (d − 2)/2`, so `[λ_n] = d − n(d − 2)/2`. `d = 2`: `0, 2, 2`. `d = 3`: `1/2, 1, 0`. `d = 4`: `1, 0, −2`. `d = 6`: `2, −2, −6`. A coupling of negative dimension makes amplitudes grow with energy; a second course in quantum field theory shows that it is non-renormalizable.

</details>

### 6.1.3 Unitarity and the Optical Theorem

Probability is conserved, so `S` is unitary. This ties the imaginary part of an amplitude to a sum of squared amplitudes.

#### Unitarity: 2 Im T = T†T

If the in and out states are each complete, `S†S = 1`, and with `S = 1 + iT`,

    (1 − iT†)(1 + iT) = 1   ⟹   −i(T − T†) = T†T.

For a diagonal element, inserting a complete set of states on the right,

    2 Im T_aa = Σ_f |T_fa|².

The amplitude for nothing to happen has an imaginary part fixed by the probability for something to happen. Picture the shadow behind an obstacle: the forward beam has lost exactly the flux scattered elsewhere, through interference between the incident and the forward scattered waves (the advanced quantum mechanics book, §6.3.2).

**Example 6.6** (Unitarity: T dagger T = -i(T - T dagger)). For the strong pulse of Example 6.3 the program forms `T = (S − 1)/i`:

```text
--- Example 6.6: Unitarity: T dagger T = -i(T - T dagger)
pulse of Example 6.3: T = (S - 1)/i
  T_11 = +0.000000+0.367661i,  T_21 = -0.774691+0.000000i
  2 Im T_11 = 0.735321;  |T_11|^2 + |T_21|^2 = 0.735321
  max |T^dagger T + i(T - T^dagger)| < 1e-9
```

`2 Im T₁₁ = 2(1 − cos θ)` equals `|T₁₁|² + |T₂₁|²`. The relation is non-linear: a real first-order amplitude cannot satisfy it, and unitarity needs the second order.

#### The Optical Theorem

Take the diagonal element for the state `|k_A k_B⟩`. The left side is `2 Im M(k_Ak_B → k_Ak_B)(2π)⁴δ⁴(0)`. On the right, insert a complete set of multiparticle states with the measure `∏d³p/((2π)³2E)`. Each matrix element brings a `(2π)⁴δ⁴(k_A + k_B − P_f)`; one becomes `(2π)⁴δ⁴(0)` and cancels the left side, the other joins the momentum integrals into the phase-space measure `dΠ_f` of [§6.3](#63-rates-phase-space-and-cross-sections):

    2 Im M(k_Ak_B → k_Ak_B) = Σ_f ∫dΠ_f |M(k_Ak_B → f)|².

With the flux factor `4|p_cm|√s` of [§6.3.3](#633-the-cm-cross-section-and-laboratory-units), the right side is the total cross section, and this is the *optical theorem*,

    Im M(forward) = 2 E_cm |p_cm| σ_tot.

The sum counts each final state once, so for identical particles it includes the `1/2` of [§6.4.3](#643-identical-particles).

The tree amplitude `M = −λ` is real, yet `σ_tot ∝ λ²`. So the amplitude must acquire an imaginary part at order `λ²`, from a loop. [Chapter 11](11-running-alpha.md#111-where-loops-diverge) computes loops in QED; for quartic theory the one-loop amplitude is (Peskin and Schroeder 1995, Section 10.2)

    M = −λ − λ²[V(s) + V(t) + V(u)],   V(p²) = −(1/32π²) ∫₀¹dx [C − log(m² − x(1 − x)p² − iε)],

with `C` a divergent real constant that renormalization removes and that does not affect the imaginary part. For `p² < 4m²` the logarithm's argument is positive and `V` is real. For `s > 4m²` it is negative on an interval of `x` of length `β = √(1 − 4m²/s)`, where `log(−|a| − iε) = log|a| − iπ`. So `Im V(s) = −β/(32π)` and `Im M = λ²β/(32π)`, switching on at the threshold `√s = 2m`. The `iε` of [Chapter 4](04-propagators.md#433-feynmans-reading-and-the-vacuum), which picked the causal direction, here picks the sign.

**Example 6.7** (The optical theorem at order lambda^2). Forward, `t = 0` and `u = 4m² − s < 0`, so only `V(s)` is complex. The program integrates the imaginary part of the logarithm numerically at `ε = 10⁻¹⁰` and compares with `2√s|p|σ_tot` from `qft.cross_section_2to2`:

```text
--- Example 6.7: The optical theorem at order lambda^2
phi^4, lambda = 1.0, m = 1.0 GeV: forward elastic amplitude at one loop
  sqrt(s)    Im M (bubble, Feynman-parameter integral)   2 sqrt(s) |p| sigma_tot    beta/(32 pi)
    2.5        0.00596831                              0.00596831            0.00596831
    4.0        0.00861451                              0.00861451            0.00861451
   10.0        0.00974621                              0.00974621            0.00974621
```

The loop and the tree-level cross section agree to eight digits; both are `λ²β/(32π)`. Cutting the loop puts its two internal lines on shell, and they become the two final particles.

#### Exercises

**Exercise 6.6.** Show from `−i(T − T†) = T†T` that `Im T_aa ≥ 0` and `|S_aa| ≤ 1`.

<details><summary>Answer</summary>

`2 Im T_aa = Σ_f |T_fa|² ≥ 0`. And `(S†S)_aa = Σ_f |S_fa|² = 1`, so `|S_aa|² ≤ 1`. In Example 6.6, `S₁₁ = cos θ = 0.632`.

</details>

**Exercise 6.7.** Evaluate the one-loop `Im M` for `λ = 1`, `m = 1` GeV at `√s = 2.01` GeV. Why must it vanish below threshold?

<details><summary>Answer</summary>

`β = √(1 − 4/2.01²) = 0.0996` and `Im M = β/(32π) = 0.000991`. Below threshold there is no two-particle final state, the sum over states is empty, and unitarity forces `Im M = 0`.

</details>

## 6.2 The LSZ Reduction Formula

[Chapter 5](05-feynman-diagrams.md#513-the-interacting-vacuum-and-the-gell-mannlow-formula) computes correlation functions; the S-matrix needs overlaps of in and out states. The LSZ formula connects them. It works because the interacting field can create a single particle out of the vacuum, and a particle that lives forever produces a pole when the correlator is Fourier transformed.

### 6.2.1 The Interacting Field and Its Pole

The two-point function has a pole at the physical mass, and its residue measures how much of a single particle the field creates.

#### The Free Propagator's Pole

For the free field, [§4.3.2](04-propagators.md#432-retarded-feynman-and-advanced) found

    D̃_F(p) = ∫d⁴x e^{ip·x} ⟨0|T φ(x)φ(0)|0⟩ = i/(p² − m² + iε),

so `(p² − m²)D̃_F → i` as `p² → m²`: a pole with residue `i`. Each spatial mode is an oscillator, and `qft.mode_propagator(t, omega, eps)` gives the Feynman Green's function of one mode,

```python
w = np.sqrt(omega**2 - 1j * eps)
return np.exp(-1j * w * np.abs(t)) / (2 * w)
```

that is, `G(t) = e^{−iω′|t|}/(2ω′)` with `ω′ = √(ω² − iε)`. The small negative imaginary part of `ω′` damps `G(t)` at large `|t|`: the small friction of [Chapter 4](04-propagators.md#433-feynmans-reading-and-the-vacuum) that picks the causal direction.

**Example 6.8** (The free propagator has a pole of residue i). The program Fourier transforms `G(t)` by quadrature at `ε = 0.05`, where the damping is fast enough, and compares with `i/(k₀² − ω² + iε)`; then it shows `(k₀² − ω²)G̃` as `ε → 0`:

```text
--- Example 6.8: The free propagator has a pole of residue i
one mode, omega = 1.0: G(k0) = int dt e^(i k0 t) G(t), G(t) = qft.mode_propagator(t, omega, eps)
  eps = 0.05: numerical Fourier transform against i/(k0^2 - omega^2 + i eps)
   k0       G(k0) numerical            closed form
   0.50   +0.088496-1.327434i      +0.088496-1.327434i
   0.90   +1.295337-4.922280i      +1.295337-4.922280i
   1.00   +20.000000+0.000000i      +20.000000+0.000000i
   1.10   +1.072961+4.506438i      +1.072961+4.506438i
  (k0^2 - omega^2) G(k0) as eps -> 0:
   k0       eps = 1e-2           eps = 1e-4           eps = 1e-6
   0.90   -0.052486+0.997238i   -0.000526+1.000000i   -0.000005+1.000000i
   0.99   -0.401202+0.798391i   -0.005025+0.999975i   -0.000050+1.000000i
```

The numerical transform matches the closed form everywhere, including at the pole, where the finite `ε` caps it at `i/(iε) = 20`. As `ε` shrinks, `(k₀² − ω²)G̃ → i` at every `k₀ ≠ ω`. The residue `i` says that the free field creates exactly one particle with unit amplitude.

#### One Particle Out of Many: the Spectral Picture

In the interacting theory, `φ` acting on `|Ω⟩` creates one particle, three particles, and so on. Insert a complete set of eigenstates of the full Hamiltonian between the fields of `⟨Ω|φ(x)φ(y)|Ω⟩`. Every state of momentum `p` is a boosted state at rest of some invariant mass `μ`, and Lorentz invariance makes each contribution a free two-point function of mass `μ`. The result is the *Källén–Lehmann spectral representation*

    ⟨Ω|T φ(x)φ(y)|Ω⟩ = ∫₀^∞ dμ² ρ(μ²) D_F(x − y; μ²),   ρ(μ²) = Z δ(μ² − m²) + ρ_cont(μ²) ≥ 0.

The one-particle states give the δ-function; the multiparticle states give a continuum from the lowest threshold up. In quartic theory the symmetry `φ → −φ` stops `φ` from creating two particles, so the continuum starts at `μ = 3m`. In momentum space the one-particle term is an isolated pole `iZ/(p² − m² + iε)` at the *physical* mass `m`, and the continuum is smooth near `p² = m²`, with a branch cut from `(3m)²`. The *field-strength renormalization* `Z = |⟨Ω|φ(0)|p⟩|²` is the squared amplitude for `φ` to create one particle. For a canonically normalized field, `[φ, π] = iδ³` implies `∫dμ² ρ = 1`, so `0 ≤ Z ≤ 1`, with `Z = 1` only for a free field.

A struck bell rings with a sharp fundamental, the single particle, over a wash of broadband clatter, the continuum. A microphone that listens long enough picks out the tone, whose strength is `Z`; the clatter never builds a peak.

**Example 6.9** (A pole on top of a continuum). A model with `m = 1`, `Z = 0.9` and a continuum `ρ_cont = c m²√(1 − 9m²/μ²)/μ⁴` above `(3m)²`, where `c = 1.35` satisfies the sum rule (Exercise 6.9). The program evaluates `G(p²) = Z/(p² − m²) + ∫dμ² ρ_cont/(p² − μ²)` below threshold, where no `iε` is needed:

```text
--- Example 6.9: A pole on top of a continuum
spectral density: Z delta(mu^2 - m^2) + continuum from (3m)^2, m = 1.0, Z = 0.9
  continuum weight int rho_c = 0.100000 (closed form 2c/27 = 0.100000);  Z + weight = 1.000000
   p^2 - m^2     (p^2 - m^2) G(p^2)     continuum part of G
   +1e+00       0.894891              -0.005109
   +1e-01       0.899522              -0.004783
   +1e-02       0.899952              -0.004753
   +1e-04       0.900000              -0.004749
   -1e-04       0.900000              -0.004749
   -1e-02       0.900047              -0.004746
```

As `p² → m²` from either side, `(p² − m²)G → Z`. The continuum contributes a finite `−0.0047`, which the factor `p² − m²` kills. The pole isolates the one-particle part of the field.

#### Exercises

**Exercise 6.8.** The retarded propagator is `i/((k₀ + iε)² − ω²)`. Where are its poles, why does `G_R(t)` vanish for `t < 0`, and does its residue at `k₀ = ω` differ from the Feynman one?

<details><summary>Answer</summary>

Both poles are at `±ω − iε`. For `t < 0`, `e^{−ik₀t}` decays in the upper half plane, the contour closes there, and encloses nothing. Near `k₀ = ω` both propagators behave as `i/(2ω(k₀ − ω))`: the residue is fixed by the field normalization, and the `iε` only fixes the boundary condition.

</details>

**Exercise 6.9.** Show that `∫_{9m²}^∞ dμ² c m²√(1 − 9m²/μ²)/μ⁴ = 2c/27`. Which `c` gives `Z = 0.75`?

<details><summary>Answer</summary>

With `u = 9m²/μ²`, `dμ²/μ⁴ = −du/(9m²)`, and the integral is `(c/9)∫₀¹√(1 − u)du = 2c/27`. The sum rule `Z + 2c/27 = 1` gives `c = 27(1 − Z)/2 = 3.375`.

</details>

### 6.2.2 The Reduction Formula

The same mechanism puts a pole in every external momentum of a higher correlator, and the coefficient of the product of poles is the S-matrix element.

#### Poles from the Far Past and Future

Fourier transform a correlator in one argument, `∫d⁴x e^{ip·x}⟨Ω|T φ(x)…|Ω⟩`, and split the `x⁰` integral at `T₊`, later than every other time. For `x⁰ > T₊`, `φ(x)` stands leftmost; insert a complete set of states after it. A one-particle state gives `⟨Ω|φ(x)|λ_q⟩ = √Z e^{−iq·x}`, the `d³x` integral sets `q = p`, and the time integral is

    ∫_{T₊}^∞ dx⁰ e^{i(p⁰ − E_p + iε)x⁰} = i e^{i(p⁰ − E_p)T₊}/(p⁰ − E_p + iε).

With the `1/(2E_p)` of the completeness measure and `p² − m² ≈ 2E_p(p⁰ − E_p)` near the pole, this is `i√Z/(p² − m² + iε)` times the matrix element with an outgoing particle of momentum `p`.

Three points matter. The pole comes from the infinite interval: an integral over a finite time is an entire function of `p⁰`. A multiparticle state has `E_{q₁} + E_{q₂}` in place of `E_p`, which varies continuously at fixed total momentum, and the poles smear into a cut. And the region `x⁰ < T₋` gives the pole of an incoming particle.

**Example 6.10** (Only the infinite tail makes a pole). Let a signal behave as `e^{−iEt}h(t)` for `t > 0`, with a transient `h(t) = 1 + 0.7e^{−t/2}` that dies out as the particles separate. The program computes `F(p⁰) = ∫₀^∞dt e^{i(p⁰ − E)t − εt}h(t)` by Fourier quadrature at `ε = 10⁻⁵`, with `Δ = p⁰ − E`:

```text
--- Example 6.10: Only the infinite tail makes a pole
F(p0) = int_0^inf dt e^(i(p0 - E)t - eps t) h(t), h(t) = 1 + 0.7 e^(-t/2.0) (a transient)
   Delta = p0 - E     (Delta + i eps) F numerical      tail alone    transient alone
   1e-01            +0.134610+1.026936i         +1.000000i     0.137279
   1e-02            +0.013994+1.000294i         +1.000000i     0.013997
   1e-03            +0.001400+1.000017i         +1.000000i     0.001400
```

The tail gives `(Δ + iε)F = i` exactly. The transient gives `0.7i/(Δ + iε + i/2)`, finite at `Δ = 0`, so its share falls in proportion to `Δ`. The residue is `i h(∞)`: it ignores what happened at finite times. This is why LSZ extracts the S-matrix without solving the dynamics of the collision.

#### The Formula and Its Tree-Level Test

Applying this to every field gives the *LSZ reduction formula* (Lehmann, Symanzik and Zimmermann 1955). For outgoing momenta `p₁…p_n` and incoming momenta `k₁…k_l`,

    ∏_f ∫d⁴x_f e^{ip_f·x_f} ∏_i ∫d⁴y_i e^{−ik_i·y_i} ⟨Ω|T φ(x₁)…φ(x_n)φ(y₁)…φ(y_l)|Ω⟩
        ~ ∏_{all legs} i√Z/(p² − m² + iε) · ⟨p₁…p_n|S|k₁…k_l⟩     as every p² → m².

Fourier transform, let every external momentum approach the mass shell, and read off the coefficient of the product of poles, with one `√Z` per leg. Two points are often misread: `m` is the *pole mass*, not the Lagrangian parameter `m₀`, and the poles are those of the *full* propagator of each leg ([§6.2.3](#623-what-contributes-to-m)).

At first order in quartic theory, the four-point correlator is `⟨0|T φ(x₁)…φ(x₄)(−iλ/4!)∫d⁴z φ(z)⁴|0⟩`. The contractions that join each `x_j` to a different leg of the vertex give `∏_j D_F(x_j − z)`; Fourier transforming gives the four poles `i/(p_j² − m²)` and `(2π)⁴δ⁴(Σp)`, with `Z = 1` at this order.

**Example 6.11** (LSZ at tree level: iM = -i lambda). `qft.phi4_wick_diagrams(1, 4)` enumerates every Wick contraction of `⟨φ(x₁)…φ(x₄)(φ⁴)⟩` and groups them into diagrams:

```text
--- Example 6.11: LSZ at tree level: iM = -i lambda
<phi(x1)..phi(x4) (phi^4)> at one vertex: 105 contractions -> 10 diagrams
  fully connected: 1 diagram, 24 contractions, weight 1/S = 1
  amplitude: (-i lambda/4!) x 24 = -i lambda x 1
```

Of the `7!! = 105` contractions, `4! = 24` attach the four external points to the four legs, and they cancel the `1/4!` exactly. The nine other diagrams are disconnected: in six, two external points join directly while the other two pass through a tadpole on the vertex, a correction to one particle's propagation; in three, the external points pair off and the vertex forms a vacuum bubble. None of them is scattering, and none contributes to `M`. So `iM = −iλ`, and the `4!` in `λ/4!` is there to make it so.

#### Exercises

**Exercise 6.10.** Why does a two-particle intermediate state give a branch cut rather than a pole? Where does the cut start if `φ` can create two particles?

<details><summary>Answer</summary>

The time integral gives `i/(p⁰ − E_q − E_{p−q} + iε)`, integrated over `q`. Since `E_q + E_{p−q}` takes every value above its minimum, the poles merge into a cut along the real axis, starting at `p² = 4m²` (at `9m²` in quartic theory, where `φ` creates only odd numbers of particles).

</details>

**Exercise 6.11.** A heavy scalar `Φ` couples to `χ` through `ℒ ⊃ −(μ/2)Φχ²`. Show with LSZ at first order that `M(Φ → χχ) = −μ`.

<details><summary>Answer</summary>

The term `(−iμ/2)∫d⁴z ⟨χ(x₁)χ(x₂)Φ(y)Φ(z)χ(z)χ(z)⟩` has one way to contract `Φ(y)Φ(z)` and two ways to attach `χ(x₁)`, `χ(x₂)` to the two `χ(z)`. The 2 cancels the `1/2`; the three propagators give the poles, and `iM = −iμ`.

</details>

### 6.2.3 What Contributes to M

At higher orders the correlator contains many diagrams. LSZ sorts them: some build the poles, some are the amplitude, some never contribute.

#### Amputated Connected Diagrams

In a diagram, each external point connects to the rest through a chain of propagators and self-energy insertions. Summed to all orders, the corrections on that chain build the full propagator of the leg, whose pole `iZ/(p² − m²)` LSZ removes. Cutting each leg at the last point where it can be separated by cutting one line leaves the *amputated* diagram, and

    iM (2π)⁴δ⁴(Σp) = (√Z)^n × (sum of amputated, connected diagrams with n external legs).

*Connected* means every external point is joined to every other; a diagram in which some particles pass through untouched belongs to the `1` of `S`. *Vacuum bubbles* cancel against the denominator of the Gell-Mann–Low formula of [Chapter 5](05-feynman-diagrams.md#533-connected-diagrams-and-vacuum-bubbles). Feynman diagrams are bookkeeping for Wick contractions, and amputation is bookkeeping too: corrections to a particle's mass and normalization are filed under "the particle", and only genuine scattering under `M`.

**Example 6.12** (Which order-lambda^2 diagrams contribute to M). `qft.phi4_wick_diagrams(2, 4)` enumerates all `11!! = 10395` contractions of `⟨φ(x₁)…φ(x₄)(φ⁴)²⟩`. The program classifies the connected diagrams by the number of external points at each vertex:

```text
--- Example 6.12: Which order-lambda^2 diagrams contribute to M
<phi(x1)..phi(x4) (phi^4)^2>: 10395 contractions -> 44 diagrams, 7 connected
  1/S = 1/2   external-leg correction  e0-v0 e1-v0 e2-v0 e3-v1 v0-v1 v1-v1
  1/S = 1/2   external-leg correction  e0-v0 e1-v0 e2-v1 e3-v0 v0-v1 v1-v1
  1/S = 1/2   bubble (amputated)       e0-v0 e1-v0 e2-v1 e3-v1 v0-v1 v0-v1
  1/S = 1/2   external-leg correction  e0-v0 e1-v1 e2-v0 e3-v0 v0-v1 v1-v1
  1/S = 1/2   bubble (amputated)       e0-v0 e1-v1 e2-v0 e3-v1 v0-v1 v0-v1
  1/S = 1/2   bubble (amputated)       e0-v0 e1-v1 e2-v1 e3-v0 v0-v1 v0-v1
  1/S = 1/2   external-leg correction  e0-v0 e1-v1 e2-v1 e3-v1 v0-v0 v0-v1
  amputated connected: 3 diagrams (s, t, u), 1728 contractions; leg corrections: 4
```

Seven diagrams are connected. Three have two external points at each vertex joined by two lines: the one-loop *bubbles* in the `s`, `t` and `u` channels, pairing (12)(34), (13)(24) and (14)(23), each with `S = 2` from swapping the internal lines. These are the amputated diagrams of Example 6.7. The other four carry a tadpole on one external leg; they shift the mass and do not enter `M`. The remaining 37 diagrams are disconnected or contain vacuum bubbles.

#### Pole Mass, Residue and Leg Corrections

Leg corrections form a geometric series. Call the sum of *one-particle-irreducible* insertions, those that cannot be split by cutting one line, `−iΣ(p²)`. Then

    i/(p² − m₀²) + i/(p² − m₀²)(−iΣ) i/(p² − m₀²) + … = i/(p² − m₀² − Σ(p²)).

The pole, where `p² − m₀² − Σ(p²) = 0`, defines the physical mass `m ≠ m₀`, and expanding near it, `p² − m₀² − Σ ≈ (p² − m²)(1 − Σ′(m²))`, gives the residue

    Z = 1/(1 − Σ′(m²)).

The Lagrangian mass is like the weight read from a scale with an unknown offset; the pole mass is the true weight, and only it is measured.

**Example 6.13** (Pole mass and residue from a self-energy). For `Σ(p²) = σ₀ + σ₁p²` with `m₀ = 1`, `σ₀ = 0.1`, `σ₁ = −0.05`, the program finds the pole by root finding and the residue by numerical differentiation, compares with `m² = (m₀² + σ₀)/(1 − σ₁)` and `Z = 1/(1 − σ₁)`, and sums the geometric series term by term:

```text
--- Example 6.13: Pole mass and residue from a self-energy
Lagrangian mass m0 = 1.0, self-energy Sigma(p^2) = 0.1 + (-0.05) p^2
  pole (root of p^2 - m0^2 - Sigma) at p^2 = 1.047619: pole mass m = 1.023533
  residue Z = 1/(1 - Sigma'(m^2)) = 0.952381
  closed forms: m^2 = (m0^2 + s0)/(1 - s1) = 1.047619, Z = 1/(1 - s1) = 0.952381
  at p^2 = 0.7: geometric series of insertions -2.739726, resummed 1/(p^2 - m0^2 - Sigma) = -2.739726
```

The pole sits at `m = 1.0235`, not at `m₀ = 1`, with residue `Z = 0.952 < 1`. In LSZ the legs are evaluated at this pole, and each contributes `√Z`. At tree level `Z = 1` and `m = m₀`; the difference is the business of renormalization in a second course in quantum field theory.

#### Exercises

**Exercise 6.12.** Show that the `s`-channel bubble of Example 6.12 arises from 576 contractions and has `S = 2`.

<details><summary>Answer</summary>

Choose the vertex carrying `x₁`, `x₂` (2 ways); `x₁`, `x₂` take two of its four legs (`4·3 = 12`), `x₃`, `x₄` two at the other vertex (12); the remaining legs pair across in 2 ways. So `2·12·12·2 = 576`, and `S = 4!²·2!/576 = 2`. The three channels have `1728` of the 10395 contractions.

</details>

**Exercise 6.13.** For `Σ(p²) = 0.1 + 0.2(p² − 1)²` and `m₀ = 1`, find the pole by iteration from `p² = 1`.

<details><summary>Answer</summary>

With `x = p² − 1`, `x = 0.1 + 0.2x²`. Iterating gives `0.1`, `0.102`, `0.10208`; the exact root is `(1 − √0.92)/0.4 = 0.102084`, so `m² = 1.102084`. The first iterate is first-order perturbation theory, `m² ≈ m₀² + Σ(m₀²)`.

</details>

**Exercise 6.14.** A four-point diagram is the tree vertex times a disconnected figure-eight bubble. Why does it not contribute to `M`, although it has four poles?

<details><summary>Answer</summary>

Vacuum bubbles factor out of every correlator as `exp(sum of connected bubbles)`, which the denominator `⟨0|T e^{−i∫H_I}|0⟩` cancels. Physically, the vacuum fluctuates equally whether or not particles scatter.

</details>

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

```text
--- Example 6.14: Squaring a delta function
int d(omega) [sin(omega T/2)/(omega/2)]^2 = 2 pi T:  peak T^2, width ~ 2 pi/T
     T      integral      2 pi T     peak
       1     6.283185    6.283185          1
      10    62.831853   62.831853        100
     100   628.318531  628.318531      10000
```

The area is `2πT`, so `[2πδ(ω)]²` becomes `2πδ(ω)` times the elapsed time. Each spatial direction works the same way with the box length.

#### The Flux Factor

Everything in `dσ` is invariant except `2E_A 2E_B|v_A − v_B|`. For collinear beams along `z`, `E_AE_B|v_A − v_B| = |E_Bp_A^z − E_Ap_B^z|`, an "area" in the `t`–`z` plane that boosts along `z` preserve, as rotations preserve areas. In the centre-of-mass frame,

    4E_A E_B |v_A − v_B| = 4|p_i|(E_A + E_B) = 4|p_i|√s = 4√((p_A·p_B)² − m_A²m_B²).

The last form is manifestly invariant. A cross section is a transverse area, and boosts along the beam do not contract it.

**Example 6.15** (The flux factor in four frames). Masses 1 and 2 GeV at `√s = 10` GeV; the program evaluates `4E_AE_B|v_A − v_B|` with the vector velocity difference in four frames:

```text
--- Example 6.15: The flux factor in four frames
m_A = 1.0, m_B = 2.0, sqrt(s) = 10.0: invariant 4 sqrt((pA.pB)^2 - mA^2 mB^2) = 4|p_i| sqrt(s) = 189.831504
  frame                              4 E_A E_B |v_A - v_B|    invariant form
  CM                                   189.831504          189.831504
  B at rest (lab)                      189.831504          189.831504
  boost along beam, rapidity 0.7       189.831504          189.831504
  boost along x, rapidity 0.7          238.270620          189.831504
```

The three collinear frames give the invariant 189.83. After a transverse boost the beams are no longer collinear, the naive expression gives 238.27, and only the invariant form is right; colliders with crossing angles apply this correction.

#### Decay Rates

For one unstable particle of mass `M` the same counting, with one `2E` and no flux, gives the *width*

    dΓ = |M|² dΠ_n / (2M)

in its rest frame. In a frame where its energy is `E`, the denominator is `2E` and `Γ_lab = Γ/γ`: time dilation. The lifetime is `τ = ħ/Γ`, the decay length `γβcτ`. For two daughters and a constant `|M|²`, `∫dΠ₂ = |p*|/(4πM)` ([§6.3.2](#632-two-body-phase-space)), and

    Γ(M → 1 + 2) = |p*| |M|² / (8π M²),

which `qft.two_body_decay_width(msq, big_m, m1, m2, identical=False)` evaluates.

**Example 6.16** (A two-body decay width). `Φ` of mass 1 GeV decays to distinguishable scalars through `ℒ ⊃ −μΦχ₁χ₂`, `μ = 0.1` GeV, so `|M|² = μ²`:

```text
--- Example 6.16: A two-body decay width
Phi -> chi1 chi2 through -mu Phi chi1 chi2, M = 1.0 GeV, mu = 0.1 GeV, |M|^2 = mu^2:
   m(chi)    |p*|        Gamma (GeV)      Gamma/Gamma(0)   beta = sqrt(1 - 4m^2/M^2)
   0.000    0.500000    1.989437e-04     1.000000         1.000000
   0.300    0.400000    1.591549e-04     0.800000         0.800000
   0.450    0.217945    8.671754e-05     0.435890         0.435890
   0.499    0.031607    1.257601e-05     0.063214         0.063214
  massless daughters: tau = hbar/Gamma = 3.3085e-21 s, c tau = 991.9 fm
  moving with rapidity 1.0: gamma = 1.5431, Gamma_lab = Gamma/gamma = 1.289263e-04 GeV, decay length gamma beta c tau = 1165.7 fm
```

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

```text
--- Example 6.17: Two-body phase space from the Kallen function
sqrt(s) = 10.0 GeV, m1 = 1.0, m2 = 3.0: lambda(s, m1^2, m2^2) = 8064.0 GeV^4
  |p*| = sqrt(lambda)/(2 sqrt s) = 4.489989 GeV;  bisection on E1 + E2 = sqrt(s): 4.489989 GeV (agree to < 1e-12)
  int dPi_2 = |p*|/(4 pi sqrt s) = 0.035730
```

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

```text
--- Example 6.18: Six-dimensional phase space by Monte Carlo
two_body_phase_space_mc, 2e6 points, energy box half-width 1% of sqrt(s), seed 5:
  pair rapidity 0.0: 0.03565 +- 0.00014  (-0.6 sigma, relative error 0.4%)
  pair rapidity 1.0: 0.03567 +- 0.00013  (-0.5 sigma, relative error 0.4%)
  invariant value |p*|/(4 pi sqrt s) = 0.03573
```

Both frames agree with `|p*|/(4π√s)` within the 0.4 % statistical error. In the boosted frame the shell is longer by `cosh η = 1.54` and the weights differ point by point, but the integral does not. The notebook draws the shells.

#### Thresholds and the Massless Limit

For equal masses, `|p*| = (√s/2)β` with `β = √(1 − 4m²/s)`, the particles' velocity, so `∫dΠ₂ = β/(8π)`: zero at threshold, where the particles are produced at rest, and `1/(8π)` at high energy.

**Example 6.19** (Thresholds and the massless limit). `two_body_phase_space` for `m₁ = m₂ = 1` GeV:

```text
--- Example 6.19: Thresholds and the massless limit
equal masses m1 = m2 = 1 GeV: int dPi_2 = beta/(8 pi), beta = sqrt(1 - 4m^2/s)
   sqrt(s)     int dPi_2      beta/(8 pi)   8 pi int dPi_2
      2.01    0.0039640     0.0039640     0.099627
      2.10    0.0121320     0.0121320     0.304911
      3.00    0.0296568     0.0296568     0.745356
     10.00    0.0389848     0.0389848     0.979796
    100.00    0.0397808     0.0397808     0.999800
   1000.00    0.0397887     0.0397887     0.999998
  massless pair at any sqrt(s): 0.0397887 = 1/(8 pi) = 0.0397887
```

At `√s = 2.01` GeV the phase space is a tenth of its limit, at 10 GeV 98 %. For massless particles `∫dΠ₂ = 1/(8π)` at every energy. The `β` is the same as in the loop of Example 6.7 and the width of Example 6.16: all three count the same two-particle states.

#### Exercises

**Exercise 6.18.** Run `qft.two_body_phase_space_mc(10.0, 1.0, 3.0, n=n, seed=7)` with `n = 2 × 10⁵` and `2 × 10⁶`. Predict the ratio of the errors.

<details><summary>Answer</summary>

`√10 = 3.16`, since the error of a mean falls as `1/√n`. The program finds 0.00046 and 0.00014, a ratio of 3.18 from the unrounded errors.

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

```text
--- Example 6.20: The phi^4 differential cross section
phi^4, lambda = 1.0, sqrt(s) = 10.0 GeV, m = 0.5 GeV: |M|^2 = lambda^2 = 1.0
  dsigma/dOmega = 1.58314e-05 GeV^-2 per sr;  lambda^2/(64 pi^2 s) = 1.58314e-05
  = 6.1644 nb per sr, the same at every angle
```

Quartic scattering is isotropic: nothing in the formula depends on the angle.

#### Barns from GeV⁻²

Restoring `ħ` and `c`, an area is `(ħc)²` over an energy squared. With `(ħc)² = 0.03894 GeV²·fm²` and `1 fm² = 10 mb`,

    1 GeV⁻² = 0.3894 mb = 3.894 × 10⁵ nb.

The barn comes from nuclear physics, where `10⁻²⁸ m²` is roughly the size of a heavy nucleus, "as big as a barn".

**Example 6.21** (From GeV^-2 to barns). The program derives the conversion from the CODATA value of `ħc` in `qft.HBARC_MEV_FM` and checks the module's `GEV2_TO_MB`:

```text
--- Example 6.21: From GeV^-2 to barns
hbar c = 197.326980 MeV fm;  (hbar c)^2 = 0.0389379 GeV^2 fm^2
1 fm^2 = 10 mb, so 1 GeV^-2 = 0.389379 mb = 389379.4 nb  (qft.GEV2_TO_MB = 0.389379)
sigma = 9.94718e-05 GeV^-2 = 0.03873 ub = 38.73 nb
for scale: sigma(e+e- -> mu+mu-) at sqrt(s) = 10 GeV = 4 pi alpha^2/(3s) = 0.869 nb
```

The quartic cross section at 10 GeV for `λ = 1` is `38.73 nb` ([§6.4.2](#642-φ⁴-scattering-at-tree-level)). The electromagnetic `e⁺e⁻ → μ⁺μ⁻` of [Chapter 9](09-qed-tree-level.md#931-the-cross-section), printed for scale, is 0.869 nb at the same energy.

#### Inelastic Reactions and the 1/v Law

When `|p_f| ≠ |p_i|`, the ratio `|p_f|/|p_i|` controls the threshold behaviour. In an *exothermic* reaction `a a → b b` with `m_b < m_a`, `|p_f|` stays finite as `|p_i| → 0`, so `σ ∝ 1/|p_i|` diverges while the rate `σv_rel` stays finite: the *1/v law* of slow-neutron capture, where a slow projectile simply spends longer near the target. In an *endothermic* reaction, `m_b > m_a`, nothing happens below `√s = 2m_b`, and above it `σ ∝ |p_f| ∝ β_f` rises from zero.

**Example 6.22** (An inelastic reaction and the 1/v law). `a a → b b` with `|M|² = 1` and identical `b`, against `σ = |p_f|/(32πs|p_i|)`:

```text
--- Example 6.22: An inelastic reaction and the 1/v law
a a -> b b with |M|^2 = 1, identical b (factor 1/2); sigma = |p_f|/(32 pi s |p_i|)
  exothermic, m_a = 1, m_b = 0.5:
     |p_i|        sigma (GeV^-2)    sigma v_rel     closed form
     0.300     6.969988e-03      4.005623e-03    6.969988e-03
     0.100     2.146474e-02      4.271642e-03    2.146474e-02
     0.010     2.153557e-01      4.306898e-03    2.153557e-01
     0.001     2.153628e+00      4.307253e-03    2.153628e+00
  sigma v_rel -> sqrt(3)/2 / (64 pi) = 4.307257e-03 at threshold
  endothermic, m_a = 1, m_b = 1.5 (threshold sqrt(s) = 3):
   sqrt(s)    sigma (GeV^-2)    beta_f = sqrt(1 - 9/s)
    3.001     3.824146e-05      0.025813
    3.010     1.196533e-04      0.081446
    3.100     3.413188e-04      0.251944
    4.000     4.748305e-04      0.661438
```

Exothermic: `σ` grows tenfold per tenfold drop in `|p_i|`, while `σv_rel = |p_f|/(16πsE_a)`, with `v_rel = 2|p_i|/E_a`, settles at `(√3/2)/(64π) = 4.307 × 10⁻³`. Endothermic: `σ` rises from zero with `β_f`. Potential scattering has its own threshold laws (the advanced quantum mechanics book, §6.3.3): there the elastic cross section tends to the constant `4πa²`.

#### Exercises

**Exercise 6.21.** At what `√s` is the `λ = 1` quartic cross section `λ²/(32πs)` equal to 1 nb?

<details><summary>Answer</summary>

`s = 0.3894 × 10⁶ nb·GeV²/(32π · 1 nb) = 3873` GeV², so `√s = 62.2` GeV.

</details>

**Exercise 6.22.** In the exothermic case of Example 6.22, predict `σ(|p_i| = 0.001)/σ(|p_i| = 0.01)`, and explain the small deviation.

<details><summary>Answer</summary>

About 10, since `σ ∝ 1/|p_i|`. The program gives 10.0003: between the two momenta `s` changes by `1.0 × 10⁻⁴` and `|p_f|` by `0.7 × 10⁻⁴`, relative, in the same direction; since `σ ∝ |p_f|/s` the two nearly cancel.

</details>

**Exercise 6.23.** For distinguishable massless particles with `|M|² = 1 + cos²θ`, the shape of `e⁺e⁻ → μ⁺μ⁻` in [Chapter 9](09-qed-tree-level.md#931-the-cross-section), show that `σ = 1/(12πs)` and evaluate it at `√s = 10` GeV.

<details><summary>Answer</summary>

`σ = (1/(64π²s)) · 2π∫(1 + c²)dc = (1/(64π²s)) · 16π/3 = 1/(12πs) = 2.652582 × 10⁻⁴` GeV⁻² at `s = 100` GeV², as `cross_section_2to2(lambda c: 1 + c**2, 10.0, 0.0, 0.0)` confirms.

</details>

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

```text
--- Example 6.23: Mandelstam invariants in a boosted frame
0.5 + 1.5 -> 1.0 + 2.0 GeV at sqrt(s) = 7 GeV, theta = 0.8; event boosted along y, rapidity 0.6
  CM frame  E1 = 3.357143: s = 49.000000, t = -6.333463, u = -35.166537, s + t + u = 7.500000 GeV^2
  boosted   E1 = 3.979776: s = 49.000000, t = -6.333463, u = -35.166537, s + t + u = 7.500000 GeV^2
```

`E₁` changes from 3.357 to 3.980 GeV, but `s = 49`, `t = −6.333463` and `u = −35.166537` GeV² do not, and `s + t + u = 7.5 = Σm²`.

#### t, u and the Scattering Angle

In the centre-of-mass frame,

    t = m₁² + m₃² − 2E₁E₃ + 2|p_i||p_f| cos θ,

linear in `cos θ` at fixed `s`, with `dt = 2|p_i||p_f| d cos θ`. For elastic scattering of equal masses,

    t = −2p²(1 − cos θ),   u = −2p²(1 + cos θ),

both negative, `−4p² ≤ t ≤ 0`: momentum transfer is spacelike. Since `dΩ = 2π d cos θ`,

    dσ/dt = (π/(|p_i||p_f|)) dσ/dΩ = |M|² / (64π s |p_i|²),

a form built from invariants. The same function `M(s, t, u)` also describes the *crossed* processes: exchanging an incoming particle 2 with an outgoing particle 3, each replaced by its antiparticle (`p₂ ↔ −p₃`), exchanges the roles of `s` and `t`, because a Feynman diagram does not know which external lines are incoming. In quartic theory `M = −λ` in every channel; an exchange amplitude has a pole in each, as in Example 6.29, and [§10.4.2](10-compton-mott-bhabha.md#1042-the-squared-amplitude-and-crossing) obtains Bhabha scattering from `e⁺e⁻ → μ⁺μ⁻` by crossing.

**Example 6.24** (t and the scattering angle). Elastic events from `qft.qed_cm_kinematics(10, 0.5, 0.5, θ)` at three angles, then the quartic `dσ/dt` integrated over the physical range:

```text
--- Example 6.24: t and the scattering angle
elastic, equal masses 0.5 GeV, sqrt(s) = 10.0 GeV, |p| = 4.974937 GeV
   theta       t            -2p^2(1 - cos)     u           -2p^2(1 + cos)
   0.000      +0.000000       +0.000000    -99.000000    -99.000000
   1.571     -49.500000      -49.500000    -49.500000    -49.500000
   3.142     -99.000000      -99.000000     +0.000000     +0.000000
  physical region: -4p^2 = -99.000000 <= t <= 0;  4p^2 = s - 4m^2 = 99.000000
  phi^4: dsigma/dt = |M|^2/(64 pi s |p|^2) = 2.009532e-06 GeV^-4;  x 4p^2 = 1.989437e-04 = 2 sigma
```

The range of `t` is `4p² = s − 4m² = 99` GeV², and integrating `dσ/dt` over it gives `λ²/(16πs)`, twice the total cross section of [§6.4.2](#642-φ⁴-scattering-at-tree-level). [§6.4.3](#643-identical-particles) explains the factor two.

#### The Yukawa Potential from t-Channel Exchange

The `t` channel connects field theory to the potentials of quantum mechanics. Let two distinguishable heavy scalars of masses `m₁`, `m₂` exchange a scalar `X` of mass `M_X` through couplings `−(g₁/2)Xφ₁² − (g₂/2)Xφ₂²`. The vertices are `−ig₁` and `−ig₂`, and the single diagram gives

    iM = (−ig₁)(−ig₂) i/(t − M_X²),   M = g₁g₂/(|q|² + M_X²),

where in the non-relativistic limit the energy transfer vanishes and `t = −|q|²`, with `q` the momentum transfer. The Born approximation of potential scattering (the advanced quantum mechanics book, §6.2.1) gives `f(θ) = −(m_red/2π)Ṽ(q)`, with `m_red` the reduced mass and `Ṽ` the Fourier transform of the potential. Comparing `dσ/dΩ = |f|²` with `|M|²/(64π²s)` at `√s ≈ m₁ + m₂` gives `f = M/(8π√s)`, so

    Ṽ(q) = −M/(4m₁m₂) = −(g₁g₂/(4m₁m₂)) · 1/(|q|² + M_X²).

The factor `4m₁m₂` is the relativistic normalization `2m` of each heavy particle's state. Transforming back, `V(r) = −(g₁g₂/(4m₁m₂)) e^{−M_X r}/(4πr)`: an attractive Yukawa potential whose range is the Compton wavelength of the exchanged particle, as [Chapter 1](01-why-fields.md#112-compton-wavelengths-and-cross-sections) anticipated. With dimensionless couplings `g₁ = 2m₁g` and `g₂ = 2m₂g`, as for the Yukawa coupling of a scalar to fermions, it is the `−g²e^{−Mr}/(4πr)` quoted there. Scalar exchange between like particles always attracts, whereas vector exchange, as by the photon, repels like charges (Peskin and Schroeder 1995, Sections 4.7 and 4.8).

**Example 6.25** (The Yukawa potential from t-channel exchange). The Fourier integral of `1/(q² + M²)` converges only conditionally, so the program splits off `1/q²`, whose transform is exactly `1/(4πr)`, and transforms the remainder `−M²/(q²(q² + M²))` with the module's `radial_fourier_3d`, the Gauss–Legendre routine of [§1.4.2](01-why-fields.md#142-a-particle-outside-its-light-cone):

```text
--- Example 6.25: The Yukawa potential from t-channel exchange
V(r) is the Fourier transform of 1/(q^2 + M^2), M = 1.0: qft.radial_fourier_3d on
-M^2/(q^2 (q^2 + M^2)) (absolutely convergent) plus the exact transform 1/(4 pi r) of 1/q^2
     r      numerical       e^(-Mr)/(4 pi r)
    0.5    0.09653235     0.09653235
    1.0    0.02927492     0.02927492
    2.0    0.00538482     0.00538482
    4.0    0.00036438     0.00036438
```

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

The recipe is the one for every tree-level process: Lagrangian, vertex, diagrams, `|M|²`, phase space, flux. [Chapter 9](09-qed-tree-level.md) and [Chapter 10](10-compton-mott-bhabha.md) follow it with spinors and photons, and the new work there is all in `|M|²`.

**Example 6.26** (The phi^4 total cross section). `σ` for three masses at `√s = 10` GeV:

```text
--- Example 6.26: The phi^4 total cross section
  m = 0.0: sigma = 9.94718e-05 GeV^-2 = 38.73 nb   (lambda^2/(32 pi s) = 9.94718e-05)
  m = 0.5: sigma = 9.94718e-05 GeV^-2 = 38.73 nb   (lambda^2/(32 pi s) = 9.94718e-05)
  m = 2.0: sigma = 9.94718e-05 GeV^-2 = 38.73 nb   (lambda^2/(32 pi s) = 9.94718e-05)
```

The result does not depend on the mass at all.

#### Energy Dependence and Dimensional Analysis

The `1/s` fall is forced by dimensions: `[σ] = −2`, `λ` is dimensionless, and far above the mass the only scale is `√s`. Every dimensionless coupling gives `σ ∝ 1/s` at high energy, which is why `σ(e⁺e⁻ → μ⁺μ⁻) = 4πα²/(3s)` in [Chapter 9](09-qed-tree-level.md#931-the-cross-section). Less obvious is that the mass drops out even near threshold. It enters only through `|p_f|/|p_i|`, which is one for elastic scattering: the vanishing flux and the vanishing phase space cancel. A dimensionful coupling, as in `gφ³/3!` with `M ~ g²/(q² − m²)`, brings its own scale and a dependence on `s/m²`.

**Example 6.27** (The 1/s fall of the phi^4 cross section). From just above threshold to 1 TeV, `λ = 1`, `m = 0.5` GeV:

```text
--- Example 6.27: The 1/s fall of the phi^4 cross section
lambda = 1, m = 0.5 GeV
   sqrt(s) (GeV)    sigma (nb)        s x sigma (GeV^2 nb)
        1.5            1721.43      3873.23
       10.0            38.7323      3873.23
      100.0           0.387323      3873.23
     1000.0         0.00387323      3873.23
  s sigma = (1 GeV^-2 in nb)/(32 pi) = 3873.23 GeV^2 nb
```

`sσ = 3873` GeV²·nb at every energy, and `σ` falls from 1.7 µb to 4 pb. A dimensionless coupling also signals a limit: unitarity bounds each partial wave by an amount that also falls like `1/s`, and a large enough `λ` violates the bound at tree level. Perturbation theory has then failed, as the zero-dimensional model of [Chapter 5](05-feynman-diagrams.md#542-factorial-growth-and-dysons-argument) showed from another side.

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

```text
--- Example 6.28: Forgetting the identical-particle factor
phi^4, lambda = 1, sqrt(s) = 10 GeV: with the 1/2 38.73 nb; without it 77.46 nb (twice too large)
```

Forgetting the `1/2` doubles every rate computed from `σ`, the commonest error in cross-section calculations.

#### Particles Against Events

`dσ/dΩ` has no `1/2`. A detector at angle `θ` registers a particle, whichever label the theory gave it, so `dσ/dΩ` is the rate of particles into `dΩ`, and `∫dΩ dσ/dΩ = 2σ` counts particles. In the centre-of-mass frame the two are back to back, so exactly one lands in the forward hemisphere, and the hemisphere integral counts events. Count people leaving a dance through a door and you get twice the number of couples; count only those leaving on the left, when every couple splits left and right, and you get the couples. `σ` is the rate of events.

**Example 6.29** (Particles against events). Let massless `φ` couple to a scalar `X` of mass 2 GeV through `ℒ ⊃ −(g/2)Xφ²`, `g = 1` GeV. Then `φφ → φφ` proceeds by `X` exchange in all three channels,

    M = −g²[1/(s − M_X²) + 1/(t − M_X²) + 1/(u − M_X²)],

symmetric under `t ↔ u`, that is `θ → π − θ`, as it must be for identical final particles. At `√s = 10` GeV the program computes `σ` with `cross_section_2to2`, checks it by integrating the massless `dσ/dt = |M|²/(16πs²)` over `t`, and integrates `dσ/dΩ` over the sphere and over the forward hemisphere:

```text
--- Example 6.29: Particles against events
phi phi -> phi phi by exchange of a scalar X (mass 2.0 GeV, coupling g = 1.0 GeV), massless phi, sqrt(s) = 10.0 GeV
  |M|^2 at cos = 0.9, 0, -0.9: 1.227563e-02, 7.086441e-04, 1.227563e-02 GeV^-4
  sigma (cross_section_2to2, with 1/2)    = 4.740193e-07 GeV^-2
  sigma (1/2 int dsigma/dt dt)            = 4.740193e-07 GeV^-2
  int over the sphere of dsigma/dOmega    = 9.480385e-07 GeV^-2 = 2.000000 sigma (particles)
  int over the forward hemisphere         = 4.740193e-07 GeV^-2 = 1.000000 sigma (events)
```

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
