# Chapter 6 — Scattering: The S-Matrix, LSZ and Cross Sections

Everything we know about the particles of nature was learned by making them collide and counting what came out. A theory of particles must therefore answer a practical question: two particles approach with known momenta; what is the probability per unit time that they turn into a given set of outgoing particles, and at what angles? The answer is a *cross section* for a collision and a *decay rate* for a single unstable particle, the two numbers that connect quantum field theory to a detector. Chapter 5 built the machinery for correlation functions `⟨Ω|T φ(x₁)…φ(x_n)|Ω⟩` as sums of Feynman diagrams. This chapter turns them into measurable numbers.

Three steps lead there. The *S-matrix* is the overlap between an incoming state of free particles prepared in the far past and an outgoing state detected in the far future; stripping off the part in which nothing happens and the momentum δ-function leaves the *invariant amplitude* `M`. The *LSZ reduction formula* of Lehmann, Symanzik and Zimmermann (1955) shows that `M` sits in the correlation functions as the coefficient of a product of poles, so that `iM` is the sum of *amputated, connected* diagrams. Finally, squaring a δ-function, dividing by the flux and integrating over *Lorentz-invariant phase space* converts `|M|²` into a rate.

After the chapter you will be able to compute a tree-level cross section or decay width from a Lagrangian and quote it in nanobarns or seconds, check the Lorentz invariance of phase space by Monte Carlo, use the Mandelstam invariants `s`, `t` and `u`, and avoid the commonest factor-of-two error of the subject, the one for identical particles. The running example is the quartic scalar theory of Chapter 5, whose single vertex gives `M = −λ` and `σ = λ²/(32πs)`. Chapters 9 and 10 apply the same formulas to QED.

Conventions: natural units `ħ = c = 1`, metric `(+, −, −, −)`, energies in GeV. Cross sections come out in GeV⁻², and `1 GeV⁻² = 0.3894 mb` converts them to barns (`1 b = 10⁻²⁸ m²`); `ħc = 197.327 MeV·fm` converts lengths. One-particle states are normalized as in Chapter 3, `⟨p|q⟩ = 2E_p(2π)³δ³(p − q)`. Only scalar particles appear, so there are no γ-matrices; spinors enter in Chapter 7. The program `book/examples/ch06.py` prints and checks every number quoted, using the course module `qft.py`, and the notebook `notebooks/ch06-scattering.ipynb` draws the figures described here in words.

## 6.1 Asymptotic States and the S-Matrix

A collision has a before and an after, and in both the particles are far apart and free. This sub chapter defines the in and out states, the S-matrix and the amplitude `M`, and shows what unitarity says about `M`.

### 6.1.1 In and Out States

A scattering experiment is specified by what happens long before and long after the collision, not during it.

#### Wave Packets Far Apart

A real experiment prepares *wave packets*, superpositions of plane waves localized well enough to be aimed and broad enough that the momentum is sharp. At `t → −∞` two packets approach from far apart; at `t → +∞` the outgoing packets fly toward the detectors. In both limits the particles are farther apart than the range of any force, so they move freely, and the *in states* and *out states* can be labelled by the quantum numbers of free particles: momenta, spins and species.

Think of billiards filmed from the ceiling. The balls roll straight, meet for an instant and roll away straight. Photographs of the beginning and the end show only free motion; the physics of the collision lies entirely in the relation between the two pictures. The S-matrix is that relation.

How good is the separation? A force carried by a particle of mass `m` has the range `ħ/(mc)`, the length scale of the `e^{−mr}` tail met in Chapter 1.

**Example 6.1** (The time and length scales of a collision). The program evaluates `qft.compton_wavelength_fm` for the charged pion (139.570 MeV), which carries the longest-range nuclear force, and compares the time to cross two ranges at the speed of light with the flight time to a detector one metre away:

@@OUT 6.1@@

The collision lasts `10⁻²³` s; the flight to the detector lasts `3.5 × 10¹⁴` times longer. The limits `t → ±∞` are an excellent idealization: detectors see asymptotic free motion.

#### Labelling States by Free Momenta

The asymptotic states are built from the free one-particle states `|p⟩ = √(2E_p) a_p†|0⟩` of Chapter 3. Their normalization `⟨p|q⟩ = 2E_p(2π)³δ³(p − q)` is Lorentz invariant because the measure `d³p/(2E_p)` is invariant, so `2E_pδ³(p − q)`, which integrates to one against it, is invariant too. One proof writes the measure as an integral over the mass shell,

    d³p/(2E_p) = d⁴p δ(p² − m²) θ(p⁰),

where every factor on the right is invariant under proper Lorentz transformations (Exercise 6.2). A second proof differentiates a boost. Along `z` with rapidity `η`, `p′_z = p_z cosh η + E sinh η`, the transverse components are unchanged, and with `dE/dp_z = p_z/E`,

    dp′_z/dp_z = cosh η + (p_z/E) sinh η = E′/E,

so `d³p′/E′ = d³p/E`: the momentum-space volume element stretches by the same factor as the energy.

**Example 6.2** (The invariant measure d3p/(2E)). The program boosts an on-shell momentum (`m = 1`, `p_x = 0.3`) with `qft.boost_matrix(0.8, (0, 0, 1))` and differentiates `p′_z` by central differences:

@@OUT 6.2@@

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

In the interaction picture of Chapter 5, `S` is the limit of the Dyson series,

    S = U(+∞, −∞) = T exp(−i ∫_{−∞}^{∞} dt H_I(t)),

the same construction as in time-dependent perturbation theory (the advanced quantum mechanics book, §4.1.2): free evolution is removed, and what remains is the change the interaction causes. With no interaction, `S = 1`.

This formula is a heuristic. It assumes that interacting states become free states as the interaction switches off, which is not quite true in field theory: a particle is never free of its cloud of virtual quanta. The LSZ formula of [§6.2](#62-the-lsz-reduction-formula) avoids the assumption and confirms the Feynman rules the naive formula suggests.

**Example 6.3** (The S-matrix of a pulsed two-level system). Take `H₀ = (d/2)σ_z` and a pulse `V(t) = g e^{−t²/τ²}σ_x`, so that `H_I(t) = g e^{−t²/τ²}(σ₊e^{idt} + σ₋e^{−idt})`. The program integrates `i dU/dt = H_I U` from `−8τ` to `+8τ` with an adaptive Runge–Kutta method. With `d = 0` the `H_I` at different times commute, time ordering does nothing, and the exact answer is a rotation by the *pulse area* `θ = gτ√π`, `S = cos θ − i sin θ σ_x`:

@@OUT 6.3@@

The numerical `S` is the exact rotation, and unitary. The transition probability `sin²θ = 0.600` is below the first-order estimate `θ² = 0.785`: at `θ = 0.89` first-order perturbation theory, which does not conserve probability, overshoots.

#### Energy Conservation from an Infinite Time

To first order in `g` the Dyson series gives

    S₂₁ ≈ −i ∫dt g e^{−t²/τ²} e^{−idt} = −i g τ√π e^{−d²τ²/4},

the Fourier transform of the pulse at the level spacing `d`. A short pulse has a broad spectrum and drives transitions that do not conserve the unperturbed energy; a long pulse drives only `d ≈ 0`. As `τ → ∞`, `τ√π e^{−d²τ²/4} → 2πδ(d)`: the height grows like `τ`, the width shrinks like `1/τ`, and the area stays `2π`.

**Example 6.4** (Energy conservation from a long pulse). At `g = 10⁻³` the program compares the numerical `S₂₁` with the first-order formula, then follows the line as `τ` grows:

@@OUT 6.4@@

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

@@OUT 6.5@@

A cubic coupling `g` has dimension 1 and gives `M = −g` with three legs; the quartic `λ` is dimensionless and gives `M = −λ` with four. A cross section is always an area, `[σ] = −2`, and a width an energy, `[Γ] = 1`, whatever the final state. A `2 → 2` amplitude with dimensions is wrong before any number is computed.

#### Exercises

**Exercise 6.3.** Derive `S₂₁ ≈ −igτ√π e^{−d²τ²/4}` from the first-order Dyson term.

<details><summary>Answer</summary>

`S ≈ 1 − i∫dt H_I(t)`, and `⟨2|H_I|1⟩ = g e^{−t²/τ²}e^{−idt}`. Completing the square, `−t²/τ² − idt = −(t + idτ²/2)²/τ² − d²τ²/4`, and the shifted Gaussian integrates to `τ√π`.

</details>

**Exercise 6.4.** Predict `|S₂₁|²/g²` for the weak pulse at `τ = 4`, `d = 1`.

<details><summary>Answer</summary>

`πτ²e^{−d²τ²/2} = 16πe^{−8} = 0.016862`, the square of the value 0.129851 in Example 6.4.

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

@@OUT 6.6@@

`2 Im T₁₁ = 2(1 − cos θ)` equals `|T₁₁|² + |T₂₁|²`. The relation is non-linear: a real first-order amplitude cannot satisfy it, and unitarity needs the second order.

#### The Optical Theorem

Take the diagonal element for the state `|k_A k_B⟩`. The left side is `2 Im M(k_Ak_B → k_Ak_B)(2π)⁴δ⁴(0)`. On the right, insert a complete set of multiparticle states with the measure `∏d³p/((2π)³2E)`. Each matrix element brings a `(2π)⁴δ⁴(k_A + k_B − P_f)`; one becomes `(2π)⁴δ⁴(0)` and cancels the left side, the other joins the momentum integrals into the phase-space measure `dΠ_f` of [§6.3](#63-rates-phase-space-and-cross-sections):

    2 Im M(k_Ak_B → k_Ak_B) = Σ_f ∫dΠ_f |M(k_Ak_B → f)|².

With the flux factor `4|p_cm|√s` of [§6.3.3](#633-the-cm-cross-section-and-laboratory-units), the right side is the total cross section, and this is the *optical theorem*,

    Im M(forward) = 2 E_cm |p_cm| σ_tot.

The sum counts each final state once, so for identical particles it includes the `1/2` of [§6.4.3](#643-identical-particles).

The tree amplitude `M = −λ` is real, yet `σ_tot ∝ λ²`. So the amplitude must acquire an imaginary part at order `λ²`, from a loop. Chapter 11 computes loops in QED; for quartic theory the one-loop amplitude is (Peskin and Schroeder 1995, Section 10.2)

    M = −λ − λ²[V(s) + V(t) + V(u)],   V(p²) = −(1/32π²) ∫₀¹dx [C − log(m² − x(1 − x)p² − iε)],

with `C` a divergent real constant that renormalization removes and that does not affect the imaginary part. For `p² < 4m²` the logarithm's argument is positive and `V` is real. For `s > 4m²` it is negative on an interval of `x` of length `β = √(1 − 4m²/s)`, where `log(−|a| − iε) = log|a| − iπ`. So `Im V(s) = −β/(32π)` and `Im M = λ²β/(32π)`, switching on at the threshold `√s = 2m`. The `iε` of Chapter 4, which picked the causal direction, here picks the sign.

**Example 6.7** (The optical theorem at order lambda^2). Forward, `t = 0` and `u = 4m² − s < 0`, so only `V(s)` is complex. The program integrates the imaginary part of the logarithm numerically at `ε = 10⁻¹⁰` and compares with `2√s|p|σ_tot` from `qft.cross_section_2to2`:

@@OUT 6.7@@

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

