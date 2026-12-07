# Chapter 5 — Renormalization of φ⁴ Theory

[Chapter 4](04-loops-regularization.md) ended with a problem. The one-loop correction to the four-point function of `φ⁴` theory is a logarithmically divergent integral, and every regulator, whether a hard cutoff `Λ` or a dimension `d` slightly below four, leaves behind a quantity that grows without bound as the regulator is removed. Yet `φ⁴` theory is a sensible theory: its tree-level cross section is the `λ²/(32πs)` of the quantum field theory book, §6.4.2, and nothing about scattering two scalars at a few times their mass should care what happens at momenta a billion times larger. Renormalization is the reorganization of the theory that makes this intuition precise. The divergence is real, but it never reaches a prediction, because a prediction compares two measurable numbers and the divergence cancels between them.

The chapter carries this out completely at one loop. It splits the action into bare and renormalized parts, computes the tadpole and the bubble in dimensional regularization, and fixes the counterterms by *renormalization conditions*: minimal subtraction, and a momentum-subtraction condition that defines the coupling as a measured amplitude. The β function then appears twice, from the requirement that the bare coupling not depend on the arbitrary scale `μ`, and, with no divergence in sight, as the slope of a measured amplitude against its momentum.

After the chapter you will be able to write the counterterm Lagrangian, evaluate the Euclidean bubble in closed form and continue it across the two-particle threshold, impose MS, MS-bar or momentum-subtraction conditions and convert between them, compute the one-loop β function in three independent ways, and explain why its first two coefficients are scheme independent while the couplings are not. The machinery is the template for the gauge theories of Chapters 9 and 10, and its β function is the input to [Chapter 6](06-renormalization-group.md) and Chapter 7.

The conventions are Euclidean throughout, as in Chapter 2: the action is `S_E = ∫ dᵈx [½(∂φ)² + ½m²φ² + (λ/4!)φ⁴]`, the propagator is `1/(p² + m²)` and the weight is `e^{−S_E}`. Only [§5.2.2](#522-feynman-parameters-and-the-closed-form), where the bubble is continued to physical scattering energies, uses the Minkowski invariant `s = −p_E²`, and it says so. Natural units `ħ = c = 1` are used, and masses, momenta and the scale `μ` are all measured in one unit (usually `m = 1`). Dimensional regularization is in `d = 4 − ε`, the convention of Peskin and Schroeder, where [Chapter 4](04-loops-regularization.md) wrote `d = 4 − 2ε`. The pole that [Chapter 4](04-loops-regularization.md) called `1/ε` is therefore `2/ε` here. The course functions are in the Chapter 5 block of `qfd.py`, the notebook `notebooks/ch05-phi4-renormalization.ipynb` draws the curves described here in words, and the program `book/examples/ch05.py` prints and checks every number quoted below.

## 5.1 Bare and Renormalized Perturbation Theory

The parameters written in a Lagrangian are not, in general, the numbers an experiment measures. This sub chapter makes the distinction formal. It counts how many divergent quantities `φ⁴` theory has, splits the action into a renormalized part and a counterterm part, and works through the simplest one-loop correction, the tadpole, which renormalizes the mass.

### 5.1.1 The Bare Action and Its Rescaling

A divergent integral is not yet a disaster. It becomes one only if infinitely many different divergent numbers must be absorbed, because then the theory has no predictive power left. The first job is to show that `φ⁴` theory in four dimensions has exactly three.

#### Counting the Divergences

[§4.1.1](04-loops-regularization.md#411-loops-lines-and-mass-dimensions) derived the superficial degree of divergence of a Feynman diagram, the power of momentum by which it grows when every loop momentum is scaled up together. For a diagram with `L` loops and `I` internal lines in `d` dimensions it is `D = dL − 2I`, since each loop brings `dᵈk` and each propagator `1/k²`. The topology of a diagram with `V` four-leg vertices and `E` external lines fixes `I` and `L`: each internal line uses two vertex legs and each external line one, so `4V = 2I + E`, and Euler's relation for a connected graph gives `L = I − V + 1`. Eliminating `I` and `L`,

    D = d − ((d − 2)/2) E + (d − 4) V.

In `d = 4` the last term drops out and `D = 4 − E`, whatever the order of perturbation theory. Only two kinds of function can diverge: the two-point function, with `D = 2`, and the four-point function, with `D = 0`. Functions with an odd number of legs vanish identically, because the action is even under `φ → −φ`, and functions with six or more legs converge superficially.

The degree tells more than whether a function diverges. Differentiating a diagram with respect to an external momentum adds a propagator's worth of convergence, lowering `D` by one. So a function with `D = 2` has divergent value, first and second derivatives at zero momentum and convergent derivatives beyond. By rotation invariance its divergent part must be a polynomial of degree two in the external momentum `p` built from `p²` alone: `a + b p²`. The four-point function with `D = 0` has a divergent constant and nothing else. That is three divergent numbers, `a`, `b` and the four-point constant, and the action has exactly three terms whose coefficients can absorb them: the kinetic term `½(∂φ)²` (whose Fourier transform is `½p²φ̃²`), the mass term and the quartic term. That match is what *renormalizable* means.

**Example 5.1** (The divergent vertex functions of φ⁴ in four dimensions). The program evaluates `qfd.superficial_degree(4, E, V)` for up to four vertices and checks each value against `dL − 2I` computed from the topology. It then counts the divergent Taylor coefficients, the even powers of the external momentum up to degree `D`:

```text
--- Example 5.1: The divergent vertex functions of phi^4 in four dimensions
D from power counting, D = d - (d-2)E/2 - [g]V, against D = dL - 2I from the topology (d = 4):
  E = 2: D(V = 1, 2, 3, 4) = 2, 2, 2, 2
  E = 4: D(V = 1, 2, 3, 4) = 0, 0, 0, 0
  E = 6: D(V = 1, 2, 3, 4) = -2, -2, -2, -2
  divergent Taylor terms: E = 2 -> 2 (1 and p^2), E = 4 -> 1 (a constant)
  counterterms needed: 3 (delta_Z, delta_m, delta_lambda)
```

Each row is flat in `V`: the hundredth-order four-point function is no worse than the first, which is the whole content of renormalizability. A `φ⁶` coupling in four dimensions, with `[g] = −2`, makes `D` grow by two at every vertex, and its list of counterterms never closes. [Chapter 6](06-renormalization-group.md) reads the same table from the other end, as a statement about which interactions survive at long distances.

#### The Bare Action

Write the Euclidean action with a subscript `B` on every quantity:

    S_E = ∫ dᵈx [ ½(∂φ_B)² + ½m_B²φ_B² + (λ_B/4!)φ_B⁴ ].

These are the *bare* field, mass and coupling. They are what the path integral of Chapter 1 integrates over, and they are definite numbers once a regulator is fixed. What they are not is measured. An experiment measures a scattering amplitude at some momentum, or a pole in a propagator, and the bare parameters expressed through such measurements depend on the regulator and diverge as it is removed.

A thermometer is a good picture. It reads a voltage, converted to a temperature by a calibration curve; two thermometers built differently have different voltages at the same temperature, and nobody mistakes the voltage for the temperature. The bare parameters are the internal voltages of the theory. Renormalization is the calibration: it fixes them, regulator by regulator, by demanding that a few chosen observables come out at their measured values, and every other observable is then a prediction. The calibration constants, called *counterterms* below, are huge and regulator dependent; the predictions are neither.

In `d = 4 − ε` dimensions the bare coupling has a mass dimension. The action is dimensionless and `dᵈx` has dimension `−d`, so the Lagrangian density has dimension `d`. The kinetic term then gives `[φ] = (d − 2)/2`, and the quartic term gives `[λ_B] = d − 4[φ] = 4 − d = ε`. [Chapter 4](04-loops-regularization.md)'s `coupling_mass_dimension(d, 4)` is this formula.

**Example 5.2** (Dimensions in d = 4 − ε). The program prints the dimensions for three values of `ε`:

```text
--- Example 5.2: Dimensions in d = 4 - eps
  eps = 0.0: d = 4.0, [phi] = 1.00, [m^2] = 2, [lambda_B] = 0.00
  eps = 0.1: d = 3.9, [phi] = 0.95, [m^2] = 2, [lambda_B] = 0.10
  eps = 1.0: d = 3.0, [phi] = 0.50, [m^2] = 2, [lambda_B] = 1.00
```

The mass dimension of the coupling is exactly `ε`. A dimensionless coupling, which is what a logarithm-free expansion needs, is obtained by dividing by a power of some mass, and since nothing in a massless theory supplies one, an arbitrary scale `μ` is introduced: `λ_B = μ^ε × (dimensionless)`. At `d = 3` the coupling has dimension one and the theory is super-renormalizable, with only finitely many divergent diagrams. This is the case Chapter 7 approaches from `d = 4 − ε` when it computes critical exponents in three dimensions.

#### Rescaling to the Renormalized Action

Introduce the renormalized field `φ`, mass `m` and dimensionless coupling `λ` by

    φ_B = Z^{1/2} φ,     Z m_B² = m² + δ_m,     Z² λ_B = μ^ε (λ + δ_λ),     Z = 1 + δ_Z.

Substituting, the action splits into two pieces:

    S_E = ∫ dᵈx [ ½(∂φ)² + ½m²φ² + (μ^ελ/4!)φ⁴ ]
        + ∫ dᵈx [ ½δ_Z(∂φ)² + ½δ_mφ² + (μ^εδ_λ/4!)φ⁴ ].

The first line is the *renormalized action*; the second is the *counterterm action*. The split is an identity for any values of `δ_Z`, `δ_m` and `δ_λ`. Its use is that the counterterms are chosen order by order in `λ`, starting at `O(λ)` for `δ_m` and `O(λ²)` for `δ_λ`, and treated as extra vertices. They cancel the divergences, and the conditions that fix their finite parts define what `m` and `λ` mean.

Why rescale the field? The two-point function has a divergent `p²` term, and only a counterterm proportional to `(∂φ)²` can absorb it. Normalizing the field so that its kinetic term is exactly `½(∂φ)²` gives the renormalized propagator a pole with unit residue, as the LSZ formula of the quantum field theory book, §6.2.2, wants. At one loop in `φ⁴`, `Z` turns out not to be needed ([§5.1.2](#512-one-loop-the-tadpole-and-the-mass)), but the structure must be in place for two loops.

**Example 5.3** (One action, two bookkeepings). To see that the split is pure bookkeeping, the program puts a Gaussian random field on a periodic `4⁴` lattice (lattice units, spacing 1, the discretization of Chapter 2), picks arbitrary counterterms, forms the bare parameters from the definitions above, and evaluates the action both ways:

```text
--- Example 5.3: One action, two bookkeepings
4^4 lattice, Gaussian random field (seed 5); Z = 1.03, delta_m = -0.2, delta_lambda = 0.07
  S_bare[phi_B]          = 502.96872332
  S_ren[phi] + S_ct[phi] = 502.96872332
  of which counterterms  = 1.76381891
```

The two agree to all printed digits, so the weight `e^{−S}` of every configuration, and the path integral, are unchanged. What changes is the organization of perturbation theory: one expands in `λ`, with the counterterms as vertices of order `λ` or `λ²`.

#### Exercises

**Exercise 5.1.** Power-count `φ⁶` theory, `(g/6!)φ⁶`, in `d = 3`. Show that `D` is independent of the number of vertices, list the divergent functions and the counterterms they need, and compare with Example 5.1.

<details><summary>Answer</summary>

`[φ] = 1/2`, so `[g] = 3 − 6/2 = 0` and `D = 3 − E/2` at every order: `D = 2, 1, 0, −1` for `E = 2, 4, 6, 8` (the program checks it with `superficial_degree(3, E, V, field_power=6)`). The two-point function needs `δ_Z` and `δ_m`. The four-point function has `D = 1`, but its linear term would be odd in the momenta and vanishes by rotation invariance, so it needs one constant, a `φ⁴` counterterm, even if the bare action had no `φ⁴` term. The six-point function needs `δ_g`. Four counterterms in all: the theory is renormalizable in three dimensions, as `φ⁴` is in four, provided the action contains every term with `[coupling] ≥ 0`.

</details>

**Exercise 5.2.** Substitute the definitions of `φ`, `m` and `λ` into the bare action and verify the split into renormalized and counterterm actions. Why must `δ_λ` multiply `μ^ε` rather than stand alone?

<details><summary>Answer</summary>

`½(∂φ_B)² = ½Z(∂φ)² = ½(∂φ)² + ½δ_Z(∂φ)²`. `½m_B²φ_B² = ½Zm_B²φ² = ½(m² + δ_m)φ²`. `(λ_B/4!)φ_B⁴ = (Z²λ_B/4!)φ⁴ = (μ^ε(λ + δ_λ)/4!)φ⁴`. The counterterm must have the same dimension as the term it corrects, `ε`; with `λ` and `δ_λ` both dimensionless, the factor `μ^ε` supplies it.

</details>

**Exercise 5.3.** A student argues: "since `λ_B` is the coupling in the Lagrangian, it is the true coupling, and `λ` is a fudge." Give two reasons why this is backwards.

<details><summary>Answer</summary>

First, `λ_B` depends on the regulator: a cutoff and dimensional regularization give different `λ_B` for the same physics, and in either case `λ_B` diverges as the regulator is removed ([§5.4.3](#543-where-it-fails-the-bare-coupling-is-not-the-measured-coupling)), so it cannot be a property of the physics. Second, no experiment measures `λ_B`; experiments measure amplitudes, and `λ` is defined (in the MOM scheme of [§5.3.2](#532-momentum-subtraction-and-scheme-independence), literally) as an amplitude. Bare quantities are intermediate variables, like the internal voltage of a thermometer.

</details>

### 5.1.2 One Loop: The Tadpole and the Mass

The simplest one-loop diagram corrects the propagator. It has one vertex and one internal line that starts and ends there, a closed loop sitting on a line like a tadpole on a stick. It shows every step of renormalization in the simplest setting, and it introduces a divergence of a different kind from the bubble's: quadratic, not logarithmic.

#### The Tadpole in d Dimensions

The Feynman rules of the renormalized action follow from Chapter 3. In Euclidean signature the weight is `e^{−S}`, so each quartic vertex contributes `−μ^ελ` (the `4!` of the coupling cancels against the `4!` ways of attaching four distinct lines), each propagator `1/(k² + m²)`, each loop `∫dᵈk/(2π)ᵈ`, and each diagram its symmetry factor. The counterterms add a quartic vertex `−μ^εδ_λ` and a two-point vertex `−(δ_Z p² + δ_m)`.

The *1PI two-point vertex* `Γ⁽²⁾(p)` is the inverse full propagator, `Γ⁽²⁾ = G⁻¹`, from the generating functional `Γ` of Chapter 3. At tree level it is `p² + m²`. At one loop the only 1PI diagram is the tadpole, with symmetry factor ½ (the two ends of the loop can be swapped), and the counterterm:

    Γ⁽²⁾(p) = p² + m² + (μ^ελ/2) ∫ dᵈk/(2π)ᵈ 1/(k² + m²) + δ_Z p² + δ_m.

The tadpole does not depend on `p`. The external momentum enters the vertex and leaves it again without ever flowing through the loop. That one fact settles the field renormalization at this order: the divergent `p²` term that power counting allowed is absent, so `δ_Z = 0` at one loop. The first momentum-dependent self-energy is the two-loop "sunset" diagram, and with it `δ_Z` and the field's anomalous dimension appear ([§6.1.2](06-renormalization-group.md#612-anomalous-dimensions) quotes `γ = λ²/(12(16π²)²)`).

The loop integral is the master integral of [§4.2.2](04-loops-regularization.md#422-dimensional-regularization) with `n = 1`:

    ∫ dᵈk/(2π)ᵈ 1/(k² + m²) = Γ(1 − d/2) (m²)^{d/2 − 1} / (4π)^{d/2}.

Set `d = 4 − ε`. Then `Γ(1 − d/2) = Γ(−1 + ε/2)`. Near its pole at `−1` the Gamma function behaves as `Γ(−1 + x) = −1/x − 1 + γ_E + O(x)`, with `γ_E = 0.5772…` Euler's constant. The remaining factors combine with `μ^ε` into `(m²)·(4πμ²/m²)^{ε/2}/(16π²) = (m²/16π²)[1 + (ε/2) ln(4πμ²/m²) + O(ε²)]`. Multiplying and keeping terms that survive as `ε → 0`,

    μ^ε ∫ dᵈk/(2π)ᵈ 1/(k² + m²) = (m²/16π²) [ −2/ε − 1 + γ_E − ln 4π + ln(m²/μ²) ] + O(ε).

The pole is the remnant of the quadratic divergence, and its residue is proportional to `m²`: in dimensional regularization a massless tadpole vanishes, because there is no scale for it to be proportional to.

**Example 5.4** (The tadpole near four dimensions). The program evaluates the exact Gamma-function expression with `qfd.loop_integral_dimreg(4 − ε, 1, m²)` at `m = 1`, `μ = 2`, and compares it with the expansion:

```text
--- Example 5.4: The tadpole near four dimensions
mu^eps I(d, 1, m^2) against (m^2/16pi^2)[-2/eps - 1 + gamma - ln 4pi + ln(m^2/mu^2)], m = 1, mu = 2:
  eps =  0.100: exact   -0.15786579   expansion   -0.15413550   difference -3.730e-03
  eps =  0.010: exact   -1.29434198   expansion   -1.29399882   difference -3.432e-04
  eps =  0.001: exact  -12.69266602   expansion  -12.69263198   difference -3.404e-05
```

The integral grows like `1/ε`, but its difference from the expansion falls by ten each time `ε` does: the expansion is right through `O(ε⁰)`, and the residual is the dropped `O(ε)` term. That is the precise sense in which "the pole plus a finite part" describes the regulated integral.

#### The Mass Counterterm and the Physical Mass

Two choices of `δ_m` are standard. *Minimal subtraction* (MS) cancels the pole and nothing else. *Modified minimal subtraction* (MS-bar) cancels the pole together with the constants `−γ_E + ln 4π` that always accompany it:

    δ_m = (λm²/32π²) (2/ε − γ_E + ln 4π)     (MS-bar).

With it, the one-loop two-point vertex is finite:

    Γ⁽²⁾(p) = p² + m² + (λm²/32π²) [ ln(m²/μ²) − 1 ].

The physical mass is the position of the pole of the propagator, the zero of `Γ⁽²⁾` at Euclidean `p² = −m_P²` (Minkowski `p² = m_P²`). Since `Γ⁽²⁾` is `p²` plus a constant,

    m_P² = m² + (λm²/32π²) [ ln(m²/μ²) − 1 ].

So the MS-bar mass `m` is not the physical mass. It is a parameter that depends on `μ`, and the dependence is exactly what keeps `m_P` fixed. Differentiating at fixed `m_P` gives `μ dm²/dμ = γ_m m²` with `γ_m = λ/(16π²)` at this order, the mass anomalous dimension [Chapter 6](06-renormalization-group.md) uses.

**Example 5.5** (The physical mass at one loop). Take `λ = 0.5` and `m(μ = 1) = 1`. The program computes `m_P²`, then runs the mass to `μ = 10` with `m²(10) = m²(1)[1 + (λ/16π²) ln 10]` and recomputes `m_P²` from the new pair `(m(10), μ = 10)`:

```text
--- Example 5.5: The physical mass at one loop
lambda = 0.5, m(mu = 1) = 1: m_P^2 = 0.99841686
  lambda =  0.5: m^2(10) = 1.00729065, m_P^2 from mu = 1: 0.99841686, from mu = 10: 0.99836374, difference -5.31e-05
  lambda = 0.25: m^2(10) = 1.00364532, m_P^2 from mu = 1: 0.99920843, from mu = 10: 0.99919515, difference -1.33e-05
  difference ratio when lambda halves: 3.9984
```

The MS-bar mass changes by 0.7% between `μ = 1` and `μ = 10`, the physical mass by 0.005%, and halving `λ` divides that residue by four: it is `O(λ²)`, the order not computed. A parameter can move with `μ`; a physical quantity computed from it may move only at the first uncomputed order. The coupling repeats the pattern in [§5.3.2](#532-momentum-subtraction-and-scheme-independence).

#### A Quadratic Divergence

Dimensional regularization hides something the tadpole really does. With a hard Euclidean cutoff `|k| < Λ` instead, the integral is elementary. Using `d⁴k = 2π²k³dk` and substituting `u = k²`,

    T_Λ ≡ ∫^Λ d⁴k/(2π)⁴ 1/(k² + m²) = (1/16π²) [ Λ² − m² ln(1 + Λ²/m²) ].

It grows like `Λ²`. To hold `m_P` fixed as `Λ` grows, the bare mass must cancel it: at one loop `m_B² = m_P² − (λ/2)T_Λ`.

**Example 5.6** (A quadratic divergence and fine tuning). The program checks the closed form of `T_Λ` against radial quadrature with `qfd.loop_integral_radial(4, 1, 1, cutoff=Λ)` and computes the bare mass needed for `m_P = 1` at `λ = 0.5`:

```text
--- Example 5.6: A quadratic divergence and fine tuning
cutoff tadpole T = int^Lambda d^4k/(2pi)^4 1/(k^2 + m^2), m = 1; bare mass for m_P = 1 at lambda = 0.5:
  Lambda =     10: T =     0.604032 (radial     0.604032),  m_B^2 =     0.848992
  Lambda =    100: T =    63.267414 (radial    63.267414),  m_B^2 =   -14.816853
  Lambda =   1000: T =  6332.486490 (radial  6332.486490),  m_B^2 = -1582.121622
  Lambda = 1000: lambda Lambda^2/(32 pi^2) = 1583.1435
```

At `Λ = 1000m` the bare mass squared is `−1582`, and the loop adds `+1583` to give the physical `1`. Two numbers of order a thousand cancel to one part in 1600. Push `Λ` up by another factor of `10¹³` and the cancellation becomes one part in `10²⁹`. This is the *fine-tuning* or *hierarchy* problem of an elementary scalar: nothing in `φ⁴` theory protects a light scalar mass from the scale of new physics. The renormalized theory is consistent either way; the puzzle is why nature would choose the bare mass so precisely. In dimensional regularization the `Λ²` is absent, but the puzzle returns as soon as the scalar couples to a heavier particle of mass `M`, whose loop shifts `m²` by an amount of order `λM²`.

#### Exercises

**Exercise 5.4.** Derive the MS-bar counterterm `δ_m` from the expansion of the tadpole, and show that the finite remainder of `Γ⁽²⁾` is `(λm²/32π²)[ln(m²/μ²) − 1]`.

<details><summary>Answer</summary>

`(λ/2) × (m²/16π²)[−2/ε − 1 + γ_E − ln 4π + ln(m²/μ²)] = (λm²/32π²)[−(2/ε − γ_E + ln 4π) + ln(m²/μ²) − 1]`. Choosing `δ_m = (λm²/32π²)(2/ε − γ_E + ln 4π)` cancels the bracketed combination and leaves `(λm²/32π²)[ln(m²/μ²) − 1]`.

</details>

**Exercise 5.5.** Derive the cutoff tadpole `T_Λ` and evaluate it at `Λ = 10m`. Check with `qfd.loop_integral_radial`.

<details><summary>Answer</summary>

`T_Λ = (2π²/(2π)⁴) ∫₀^Λ k³dk/(k² + m²) = (1/8π²) · ½ ∫₀^{Λ²} u du/(u + m²) = (1/16π²)[Λ² − m² ln(1 + Λ²/m²)]`. At `Λ = 10`, `m = 1`: `(100 − ln 101)/16π² = 0.6040318`, and the radial quadrature agrees to `10⁻¹¹`.

</details>

**Exercise 5.6.** Why does the tadpole not contribute to `δ_Z`, and which diagram first does? Would a theory with a cubic interaction `gφ³/3!` have a one-loop `δ_Z`?

<details><summary>Answer</summary>

The tadpole's loop momentum never mixes with the external momentum, so it is a constant. In `φ⁴` the first `p`-dependent self-energy is the two-loop sunset, with three propagators between two vertices. A cubic theory has a one-loop self-energy bubble with two propagators carrying `k` and `k + p`, which depends on `p²`, so `δ_Z ≠ 0` already at one loop.

</details>

## 5.2 The One-Loop Four-Point Function

The four-point vertex is where the coupling lives. This sub chapter computes it: the three channels and their combinatorics, then the bubble in closed form and continued to physical energies.

### 5.2.1 Three Channels and Their Weights

At order `λ²` four external lines can be joined through two vertices in three ways, according to which pair of external lines meets at the same vertex. Each way is a *channel*.

#### The 1PI Vertex at One Loop

The 1PI four-point vertex `Γ⁽⁴⁾` is the fourth derivative of the effective action `Γ[φ]` of Chapter 3. At tree level it is `λ`, the coefficient of `φ⁴/4!` in the action, so `Γ⁽⁴⁾` is literally the *effective quartic coupling*: the strength with which four field quanta interact once all loop corrections are included. At one loop each channel contributes a bubble: two propagators forming a closed loop between the two vertices. The loop momentum `k` runs through one propagator and `k + p` through the other, where `p` is the total momentum entering the vertex pair. Each bubble carries symmetry factor ½, because swapping its two internal lines gives the same diagram:

    Γ⁽⁴⁾(s, t, u) = λ − (λ²/2) [B(s) + B(t) + B(u)] + δ_λ,
    B(p²) = μ^ε ∫ dᵈk/(2π)ᵈ 1/[(k² + m²)((k + p)² + m²)].

The sign follows from the Euclidean weight. Two vertices give `(−λ)²/2!` from expanding `e^{−S_int}`, the combinatorics turn the `1/2!` and the two `1/4!` into the factor ½ per channel, and the vertex is read off with the opposite sign of the amputated four-point function, so the loop enters `Γ⁽⁴⁾` with a minus sign. Read physically, the interaction comes out weaker at small momentum, which is long distance, and stronger at large momentum: the pattern of the screened electric charge in QED. The same sign gives a positive β function in [§5.4](#54-running-decoupling-and-the-meaning-of-the-coupling).

Each bubble has `D = 4 − 2·2 = 0`, a logarithmic divergence, and the divergence is the same constant in every channel because it comes from the region `k → ∞` where the external momentum is negligible. One counterterm `δ_λ` therefore removes all three: that is renormalizability at work, as Example 5.1 promised.

**Example 5.7** (Counting the contractions of the bubble). The factor ½ is easy to get wrong, so the program counts it by brute force. The order-`λ²` term of the four-point function is `(1/2!)(1/4!)²⟨φ₁φ₂φ₃φ₄ φ_x⁴ φ_y⁴⟩`, a Gaussian moment of twelve fields. `qfd.wick_pairings(12)` lists all its Wick pairings, and the program sorts them by the diagram they draw:

```text
--- Example 5.7: Counting the contractions of the bubble
<phi1 phi2 phi3 phi4 (phi_x^4)(phi_y^4)>: 10395 Wick pairings of 12 fields
  s-channel bubble: 576, t: 576, u: 576
  times 1/(2! 4!^2) = 0.5000 per channel
  tadpole on an external leg: 2304 pairings, weight 2.0000
```

The count `576 = 2 × 12 × 12 × 2` has a direct reading: choose which vertex receives lines 1 and 2 (2 ways), attach them to two of its four legs (`4 × 3 = 12`), attach lines 3 and 4 at the other vertex (12), and join the two leftover legs of each vertex crosswise (2 ways). Divided by `2!·4!² = 1152` it is ½. The 2304 external-leg pairings make four diagrams of weight ½ each; they correct a propagator, not the vertex, and are dropped when the external lines are amputated. The rest are disconnected. The quantum field theory book, [§5.3.2](#532-momentum-subtraction-and-scheme-independence), counted symmetry factors as relabellings of a diagram; brute force reaches the same answer without any cleverness.

#### Euclidean Channel Momenta

Take all four external momenta incoming, `p₁ + p₂ + p₃ + p₄ = 0`, and define the squared momenta flowing through the three channels,

    s = (p₁ + p₂)²,     t = (p₁ + p₃)²,     u = (p₁ + p₄)².

In Euclidean space all three are non-negative. Expanding, `s + t + u = 3p₁² + p₂² + p₃² + p₄² + 2p₁·(p₂ + p₃ + p₄)`, and momentum conservation turns the last term into `−2p₁²`. So

    s + t + u = p₁² + p₂² + p₃² + p₄²,

the Euclidean form of the Minkowski identity `s + t + u = Σm²` for on-shell particles. The *symmetric point* `s = t = u = μ²` is a convenient place to define a coupling ([§5.3.2](#532-momentum-subtraction-and-scheme-independence)), and the identity shows it needs `Σp_i² = 3μ²`, for instance `p_i² = 3μ²/4` for each line. Geometrically this is a pretty object: the four momenta have equal lengths and must satisfy `p_i·p_j = −μ²/4` for every pair, which makes the cosine of the angle between any two of them `−1/3`. That is the angle between the lines from the centre of a regular tetrahedron to its corners.

**Example 5.8** (The symmetric point as a tetrahedron). The four alternate corners of a cube, `(1, 1, 1)`, `(1, −1, −1)`, `(−1, 1, −1)` and `(−1, −1, 1)`, form a regular tetrahedron centred at the origin. Scaled by `μ/2` and given a fourth component zero, they are a set of external momenta:

```text
--- Example 5.8: The symmetric point as a tetrahedron
p_i = (mu/2) x vertices of a cube's inscribed tetrahedron (fourth component 0):
  p_i^2 = 0.7500, 0.7500, 0.7500, 0.7500   sum p_i = 0.0
  s = 1.0000, t = 1.0000, u = 1.0000   (mu = 1)
  cos(angle between p_1 and p_2) = -0.333333
  random momenta (seed 55): s + t + u = 31.60582109, sum p_i^2 = 31.60582109
```

The last line checks the identity on random momenta. The symmetric point is not on shell, and need not be: a renormalization condition only has to be a well-defined number, and Euclidean momenta keep every quantity real ([§5.2.2](#522-feynman-parameters-and-the-closed-form) shows what happens otherwise).

#### Exercises

**Exercise 5.7.** Explain the symmetry factor ½ of the bubble as the order of the diagram's automorphism group, and say why the three channels are distinct diagrams and not one diagram counted three times.

<details><summary>Answer</summary>

With the external lines labelled and fixed, the only relabelling of the internal structure that leaves the diagram unchanged is the swap of the two internal propagators. The group has order 2, so the factor is ½. The channels are distinct because the external labels are fixed: in the `s` channel lines 1 and 2 share a vertex, in the `t` channel lines 1 and 3 do, and no relabelling of internal lines maps one onto the other. They also depend on different momenta, `s`, `t` and `u`.

</details>

**Exercise 5.8.** For `N` real fields with interaction `(λ/4!)(φ·φ)²` the vertex is `(λ/3)T_abcd` with `T_abcd = δ_abδ_cd + δ_acδ_bd + δ_adδ_bc`. Show that the three channels together carry the group factor `(N + 8)/9` relative to `N = 1`, so that the one-loop β function becomes `(N + 8)λ²/(3·16π²)`. Evaluate the coefficient for `N = 4`, the Higgs doublet, and translate it to the normalization `λ_H(H†H)²`.

<details><summary>Answer</summary>

The `s`-channel loop contracts two vertices on the internal indices: `Σ_ef T_abef T_efcd = (N + 4)δ_abδ_cd + 2δ_acδ_bd + 2δ_adδ_bc`. Adding the `t` and `u` channels, obtained by permuting `b, c, d`, gives `(N + 8)T_abcd`. For `N = 1`, `T = 3` and the sum is `9T`. With the factor `(λ/3)²` per loop against `λ/3` at tree level, the coefficient `3/(16π²)` becomes `(N + 8)/(3·16π²)`. For `N = 4` it is `12/(48π²) = 1/(4π²) = 0.025330` (the program verifies the tensor identity for `N = 1…4` and calls `qfd.phi4_beta_one_loop(λ, n_components=4)`). With `H†H = ½φ·φ`, `λ_H(H†H)² = (λ/4!)(φ·φ)²` means `λ = 6λ_H`, and `β_{λ_H} = 24λ_H²/(16π²)`, the familiar leading term of the Standard Model Higgs quartic.

</details>

**Exercise 5.9.** Show that at the symmetric point every pair of external momenta has `p_i·p_j = −μ²/4`, and that this is consistent with momentum conservation.

<details><summary>Answer</summary>

`s = (p₁ + p₂)² = p₁² + p₂² + 2p₁·p₂ = 3μ²/2 + 2p₁·p₂ = μ²` gives `p₁·p₂ = −μ²/4`, and the same for every pair by symmetry. Then `p₁·(p₁ + p₂ + p₃ + p₄) = 3μ²/4 − 3μ²/4 = 0`, as conservation requires.

</details>

### 5.2.2 Feynman Parameters and the Closed Form

[§4.3](04-loops-regularization.md#43-feynman-parameters-and-the-bubble-at-nonzero-momentum) evaluated the bubble at nonzero momentum. This section collects what renormalization needs from it: the pole with its exact companions, the finite part and its dependence on `μ`, and one integral in closed form that returns in [§5.4.2](#542-the-mom-β-function-and-decoupling).

#### Combining Denominators

Feynman's identity `1/(AB) = ∫₀¹ dx [xA + (1 − x)B]⁻²` ([§4.3.1](04-loops-regularization.md#431-combining-denominators)) merges the two propagators of the bubble into one squared propagator, and the shift of the loop momentum of [§4.3.2](04-loops-regularization.md#432-shifting-the-loop-momentum), legitimate in dimensional regularization, removes the external momentum from the numerator:

    B(p²) = μ^ε ∫₀¹ dx ∫ dᵈℓ/(2π)ᵈ 1/(ℓ² + Δ)²,     Δ = m² + x(1 − x)p².

The quantity `Δ` plays the role of an effective mass squared: the external momentum has been traded for an `x`-dependent mass. Each value of `x` is a weighted average of the two propagators, and the trick is to average first and integrate the loop second. [Chapter 4](04-loops-regularization.md) checked the identity and the shift in `d = 3`, where everything converges.

Now set `d = 4 − ε`. The master integral with `n = 2` is `Γ(2 − d/2)Δ^{d/2−2}/(4π)^{d/2} = Γ(ε/2)Δ^{−ε/2}/(4π)^{2−ε/2}`. Three expansions finish the job: `Γ(ε/2) = 2/ε − γ_E + O(ε)`, `(4π)^{ε/2} = 1 + (ε/2) ln 4π + …` and `(μ²/Δ)^{ε/2} = 1 + (ε/2) ln(μ²/Δ) + …`. Multiplying,

    B(p²) = (1/16π²) [ 2/ε − γ_E + ln 4π − ∫₀¹ dx ln((m² + x(1 − x)p²)/μ²) ] + O(ε).

The pole `2/ε` is the logarithmic divergence of the bubble, the `ln Λ²` that [§4.2.1](04-loops-regularization.md#421-the-bubble-with-a-hard-cutoff) found with a cutoff, dressed in its standard companions `−γ_E + ln 4π`. Everything that depends on the momentum is finite. In MS-bar the counterterm removes the bracket's first three terms, and what remains is the finite part

    B̄(p²) = −(1/16π²) ∫₀¹ dx ln[(m² + x(1 − x)p²)/μ²],

computed by `qfd.phi4_bubble_msbar(p2, m, mu)` (the same integral as [Chapter 4](04-loops-regularization.md)'s `bubble_msbar`, written in terms of `m` and `μ`).

**Example 5.9** (The bubble near four dimensions). The program evaluates the exact `d`-dimensional bubble at `p² = 10` by integrating `qfd.loop_integral_dimreg(4 − ε, 2, Δ(x))` over the Feynman parameter, subtracts `2/ε − γ_E + ln 4π`, and compares with the MS-bar finite part:

```text
--- Example 5.9: The bubble near four dimensions
16 pi^2 [mu^eps B(p^2) - (2/eps - gamma + ln 4pi)/16pi^2], p^2 = 10, m = mu = 1, d = 4 - eps:
  eps =  0.100: 16pi^2 B =    21.09372323   minus pole and constants -0.86008535
  eps =  0.010: 16pi^2 B =   201.02894774   minus pole and constants -0.92486084
  eps =  0.001: 16pi^2 B =  2001.02263122   minus pole and constants -0.93117736
  MS-bar finite part, phi4_bubble_msbar: -0.93187748;  -J(10) = -0.93187748
```

The full bubble is dominated by its pole, `2/ε = 2000` at `ε = 0.001`, yet what is left after the subtraction converges on `B̄` and misses it by an amount that falls tenfold with `ε`. The constants `−γ_E + ln 4π` are not optional: leave them out and the remainder would converge on a different number, by `1.954`, which is the MS finite part instead of the MS-bar one ([§5.3.1](#531-minimal-subtraction-and-ms-bar)).

#### The Closed Form J

[Chapter 4](04-loops-regularization.md) quoted the closed form of `B̄` and its limits ([§4.3.3](04-loops-regularization.md#433-the-bubble-at-nonzero-momentum)). The derivation is worth doing once, because one of its intermediate integrals returns as the MOM β function. Write `a = p²/m²` and `f(x) = 1 + a x(1 − x)`, and define `J(p²) = ∫₀¹ dx ln f(x)`, so that at `μ = m`, `B̄ = −J/16π²`. Integrate by parts with `x − ½` as the antiderivative of 1, which kills the boundary terms because `ln f` vanishes at both ends:

    J = −∫₀¹ (x − ½) f′/f dx = ∫₀¹ a(1 − 2x)²/(2f) dx.

Since `a(1 − 2x)² = a − 4a x(1 − x) = a + 4 − 4f`, this is `J = −2 + ((a + 4)/2) ∫₀¹ dx/f`. The remaining integral has a quadratic denominator with roots `x± = (1 ± r)/2`, `r = √(1 + 4/a)`, and partial fractions give `∫₀¹ dx/f = (2/(ar)) ln((r + 1)/(r − 1))`. Since `(a + 4)/a = r²`,

    J(p²) = −2 + r ln[(r + 1)/(r − 1)],     r = √(1 + 4m²/p²).

For `p² ≪ m²`, `J ≈ p²/(6m²)`: a heavy loop cannot resolve a soft probe. For `p² ≫ m²`, `J ≈ ln(p²/m²) − 2`: the logarithm that makes the coupling run. And for any `μ`, `16π²B̄ = ln(μ²/m²) − J`: the scale enters only as an additive constant.

**Example 5.10** (Sliding the bubble with mu). The program tabulates `16π²B̄` from `qfd.phi4_bubble_msbar` at three scales, checks the `μ = m` column against `−J` and the other columns against the shift `ln(μ²/m²)`, and checks the partial-fraction integral:

```text
--- Example 5.10: Sliding the bubble with mu
16 pi^2 Bbar(p^2; mu), m = 1:
  p^2 =       1: mu = 1:  -0.15204470   mu = 10:   4.45312548   mu = 100:   9.05829567
  p^2 =     100: mu = 1:  -2.71646729   mu = 10:   1.88870290   mu = 100:   6.49387308
  p^2 =   1e+06: mu = 1: -11.81554019   mu = 10:  -7.21037000   mu = 100:  -2.60519982
  shifts: ln(10^2) = 4.60517019, ln(100^2) = 9.21034037
  int_0^1 dx/(1 + a x(1-x)), a = 100: quadrature 0.0907012940   (2/(a r)) ln((r+1)/(r-1)) = 0.0907012940
```

Changing `μ` slides the whole curve up by `ln(μ²/m²)` without changing its shape, at every momentum. That is what it means for `μ` to be arbitrary: a different `μ` is a different constant added to the same function of momentum, and a counterterm can always absorb a constant. The QED vacuum polarization of the quantum field theory book, §11.3.2, is the same integral with an extra weight `x(1 − x)` from the fermion loop's numerator; its logarithm is what makes `α` run, and this one makes `λ` run.

#### Crossing the Threshold

Everything so far is Euclidean, where `p² ≥ 0` and `f(x) ≥ 1`. Physical scattering has Minkowski invariant `s = −p_E²`, and then `f(x) = 1 − x(1 − x)s/m²` can vanish. For `0 < s < 4m²` it stays positive, `r` becomes imaginary, and the closed form turns into an arctangent, `J = −2 + 2y arctan(1/y)` with `y = √(4m²/s − 1)`. At `s = 4m²` the minimum `f(½) = 1 − s/(4m²)` touches zero: this is the threshold `√s = 2m` for producing two real particles. Above it, `f` is negative on an interval of `x` of length `β = √(1 − 4m²/s)`, the velocity of either particle in the centre-of-mass frame. The Feynman prescription `m² → m² − i0` of the quantum field theory book makes `ln(−|f| − i0) = ln|f| − iπ` there, so

    J(s) = −2 + β ln[(1 + β)/(1 − β)] − iπβ,     s > 4m².

The real part continues the Euclidean function, and the imaginary part switches on at threshold.

**Example 5.11** (Crossing the threshold). The program integrates `ln|f|` piecewise between its zeros and adds `−π` times the length of the negative interval, then compares with the closed forms:

```text
--- Example 5.11: Crossing the threshold
J(s) = int_0^1 dx ln(1 - x(1-x)s/m^2 - i0) at Minkowski s = -p_E^2, m = 1:
  s =   2.0: quadrature -0.42920367 +0.00000000i   closed form -0.42920367 +0.00000000i
  s =   4.0: quadrature -2.00000000 +0.00000000i   closed form -2.00000000 +0.00000000i
  s =   5.0: quadrature -1.56959106 -1.40496295i   closed form -1.56959106 -1.40496295i
  s =  10.0: quadrature -0.40166852 -2.43346721i   closed form -0.40166852 -2.43346721i
  s = 100.0: quadrature +2.49223029 -3.07811959i   closed form +2.49223029 -3.07811959i
  s = 10, lambda = 1: Im M = (lambda^2/32pi^2) pi beta = 0.00770506;  2 sqrt(s) |p| sigma = 0.00770506
```

The Minkowski amplitude is `M = −Γ⁽⁴⁾` continued (tree level `M = −λ`), so the `s`-channel bubble gives `Im M = (λ²/2)(πβ/16π²) = λ²β/(32π)`. The last line compares it with `2√s|p|σ`, the right side of the optical theorem, using the tree-level cross section `σ = λ²/(32πs)`. They agree exactly. This is the calculation of the quantum field theory book, §6.1.3 (Example 6.7), seen from the renormalized vertex: the imaginary part of the loop is the probability of actually producing the two particles that the loop only borrowed. A counterterm is a real constant, so renormalization touches only the real part; the imaginary part is fixed by unitarity.

This is also why [§5.3](#53-renormalization-conditions-and-schemes) defines couplings at Euclidean momenta. Below threshold the vertex is real, and a coupling defined there is a single real number.

#### Exercises

**Exercise 5.10.** Derive the partial-fraction integral `∫₀¹ dx/(1 + a x(1 − x)) = (2/(ar)) ln((r + 1)/(r − 1))`, and evaluate `16π²B̄` at the Euclidean point `p² = 4m²` with `μ = m`.

<details><summary>Answer</summary>

`1 + ax(1 − x) = a(x₊ − x)(x − x₋)` with `x₊ − x₋ = r`, so `1/f = (1/(ar))[1/(x₊ − x) + 1/(x − x₋)]`. Integrating from 0 to 1 gives `(1/(ar))[ln(x₊/(x₊ − 1)) + ln((1 − x₋)/(−x₋))]`, and both logarithms equal `ln((r + 1)/(r − 1))`. At `p² = 4m²`, `r = √2` and `J = −2 + √2 ln((√2 + 1)/(√2 − 1)) = −2 + 2√2 ln(1 + √2)`, so `16π²B̄ = −J = −0.49290096`, as `qfd.phi4_bubble_msbar(4.0)` gives. Note that Euclidean `p² = 4m²` is far from the threshold, which sits at Euclidean `p² = −4m²`.

</details>

**Exercise 5.11.** [§4.3.2](04-loops-regularization.md#432-shifting-the-loop-momentum) found the three-dimensional bubble in closed form, `B₃(p) = arctan(p/2m)/(4πp)`. Evaluate it at `p = 2m`, and explain why its large-`p` behaviour `1/(8p)` contains no logarithm.

<details><summary>Answer</summary>

`B₃(2m) = arctan(1)/(8πm) = (π/4)/(8πm) = 1/(32m)`; the Feynman-parameter quadrature gives `0.03125` at `m = 1`. For `p ≫ m`, `arctan → π/2` and `B₃ → 1/(8p)`, a power. In `d = 3` the coupling has dimension one, so the natural expansion parameter is `λ/p`, which falls with momentum: the theory is super-renormalizable and free at high momentum, and there is no logarithm because there is no divergence to leave one.

</details>

**Exercise 5.12.** Where, as a function of complex `s`, is `J(s)` non-analytic? Why is a coupling defined at Euclidean momenta always real?

<details><summary>Answer</summary>

`J` has a branch cut along real `s > 4m²`, starting at the two-particle threshold; elsewhere it is analytic. Euclidean momenta are `s = −p_E² ≤ 0`, far from the cut, where `f(x) ≥ 1` and the logarithm is real. The cut is the analytic signature of real intermediate states, which only exist at timelike momenta above threshold.

</details>

## 5.3 Renormalization Conditions and Schemes

A counterterm must cancel the pole, but nothing fixes its finite part. Each rule for fixing it is a *renormalization scheme*, and each scheme gives the symbol `λ` a different meaning. This sub chapter imposes two schemes, converts between them, and shows that what they predict agrees.

### 5.3.1 Minimal Subtraction and MS-bar

The simplest rule subtracts as little as possible. It defines a coupling that has no direct experimental meaning, but which makes calculations short.

#### MS and MS-bar

In the *minimal subtraction* (MS) scheme of 't Hooft (1973), the counterterm is the pole alone. Three bubbles each contribute `−(λ²/2)(1/16π²)(2/ε)`, so

    δ_λ = 3λ²/(16π²ε)     (MS).

The *modified* scheme MS-bar (Bardeen, Buras, Duke and Muta 1978) also removes the constants `−γ_E + ln 4π` that always ride along with the pole:

    δ_λ = (3λ²/32π²)(2/ε − γ_E + ln 4π)     (MS-bar).

The two differ by a finite amount of a special kind. Since `ln 4π − γ_E` always appears beside `ln μ²`, removing it is the same as rescaling the arbitrary scale: [§4.2.3](04-loops-regularization.md#423-schemes-ms-ms-bar-and-the-cutoff-compared) showed that the MS bubble at `μ` is the MS-bar bubble at `μ̄ = μ√(4π e^{−γ_E}) = 2.656μ`. Think of two rulers whose zero marks are offset: every length measured with one is the length measured with the other, read at a shifted origin.

For the couplings this means `λ_MS(μ) = λ_MS-bar(μ̄)`. Both schemes must give the same vertex, `λ_MS − (λ_MS²/2)Σ(B̄ + c) = λ_MS-bar − (λ_MS-bar²/2)ΣB̄` with `c = (ln 4π − γ_E)/16π²`, so at one loop `λ_MS = λ_MS-bar + (3/2)c λ²`. Running the MS-bar coupling from `μ` to `μ̄` with the β function of [§5.4](#54-running-decoupling-and-the-meaning-of-the-coupling) adds `(3λ²/16π²) ln(μ̄/μ) = (3λ²/16π²)(ln 4π − γ_E)/2`, the same amount.

**Example 5.12** (MS and MS-bar couplings). Starting from `λ_MS-bar(1) = 0.5`, the program forms the MS coupling at the same scale, compares it with the MS-bar coupling run to `μ̄`, and computes the vertex at `(s, t, u) = (3, 2, 1)` in both schemes:

```text
--- Example 5.12: MS and MS-bar couplings
lambda_MSbar(1) = 0.5: ln 4pi - gamma_E = 1.95380858, mubar/mu = 2.656221
  lambda_MS(1) = lambda + (3/2) lambda^2 (ln 4pi - gamma)/16pi^2 = 0.50463974
  lambda_MSbar(mubar) from one-loop running            = 0.50463974
  Gamma4(3, 2, 1): MS-bar 0.50065416   MS 0.50057985   difference -7.431e-05
```

The MS coupling is 0.9% larger than the MS-bar coupling at the same `μ`, and equal to the MS-bar coupling at `μ̄`. The vertex, a physical quantity, differs between the schemes by `7 × 10⁻⁵`, an `O(λ³)` remainder. MS-bar is the universal choice in practice because its finite parts are the shortest, not because its coupling is more physical.

#### The Pole Cancels in the Vertex

With the MS-bar counterterm the one-loop vertex is

    Γ⁽⁴⁾(s, t, u) = λ − (λ²/2) [B̄(s) + B̄(t) + B̄(u)],

which `qfd.phi4_vertex_one_loop(s, t, u, lam, m, mu)` evaluates:

```python
def phi4_vertex_one_loop(s, t, u, lam, m=1.0, mu=1.0):
    return lam - 0.5 * lam**2 * (phi4_bubble_msbar(s, m, mu) + phi4_bubble_msbar(t, m, mu)
                                 + phi4_bubble_msbar(u, m, mu))
```

No `ε` appears in it. The physical statement is that the full regulated vertex, bubbles plus counterterm, has a finite limit as `ε → 0`, and the limit is this function.

**Example 5.13** (The pole cancels in the vertex). The program builds the regulated vertex at `(s, t, u) = (3, 2, 1)` from the exact `d`-dimensional bubbles, integrating `loop_integral_dimreg(4 − ε, 2, Δ(x))` over the Feynman parameter, with and without the counterterm:

```text
--- Example 5.13: The pole cancels in the vertex
Gamma4(s, t, u) = (3, 2, 1), lambda = 0.5, m = mu = 1, d = 4 - eps:
  eps =  0.100: without counterterm     0.448243   with delta_lambda 0.50037678
  eps =  0.010: without counterterm     0.021045   with delta_lambda 0.50062742
  eps =  0.001: without counterterm    -4.253419   with delta_lambda 0.50065150
  eps -> 0 limit, phi4_vertex_one_loop: 0.50065416
```

Without the counterterm the vertex falls like `−3λ²/(16π²ε) = −0.00475/ε` and has no limit. With it, the vertex settles on `0.50065416`, approaching linearly in `ε`. The counterterm is the recalibration of the instrument: the raw reading drifts without bound as the regulator is removed, and the calibrated reading does not.

#### Exercises

**Exercise 5.13.** Show that the MS counterterm `δ_λ = 3λ²/(16π²ε)` cancels the pole of the three bubbles, and that in MS the finite remainder of each bubble is `B̄ + (ln 4π − γ_E)/16π²`.

<details><summary>Answer</summary>

Each bubble's pole is `2/(16π²ε)`, so the loops contribute `−(λ²/2)·3·2/(16π²ε) = −3λ²/(16π²ε)`, cancelled by `δ_λ`. What remains of each bubble is `(1/16π²)[−γ_E + ln 4π − ∫ln(Δ/μ²)] = B̄ + (ln 4π − γ_E)/16π²`.

</details>

**Exercise 5.14.** Show that for a massless field the MS-bar vertex at the symmetric point is `Γ⁽⁴⁾ = λ + (3λ²/16π²) ln(q/μ) − 3λ²/16π²`. Evaluate it at `q = μ` for `λ = 0.5`.

<details><summary>Answer</summary>

With `m = 0`, `B̄(q²) = −(1/16π²)∫ln(x(1 − x)q²/μ²) = −(1/16π²)[ln(q²/μ²) − 2]`, since `∫₀¹ ln(x(1 − x))dx = −2`. Then `Γ⁽⁴⁾ = λ − (3λ²/2)B̄ = λ + (3λ²/32π²)(ln(q²/μ²) − 2)`. At `q = μ`, `Γ⁽⁴⁾ = λ − 3λ²/16π² = 0.4952506`; the program reproduces it with `m = 10⁻⁴`. The MS-bar coupling is not the amplitude even at `q = μ`.

</details>

### 5.3.2 Momentum Subtraction and Scheme Independence

The MS-bar coupling is a parameter, not an amplitude. The alternative defines the coupling to *be* an amplitude.

#### The Symmetric-Point Condition

In the *momentum-subtraction* (MOM) scheme the condition is

    Γ⁽⁴⁾(μ², μ², μ²) = λ_MOM(μ):

the coupling at scale `μ` is the 1PI vertex at the Euclidean symmetric point of Example 5.8. Any experiment that can determine the four-point vertex at that point measures `λ_MOM` directly, with no reference to dimensional regularization. The function `qfd.phi4_symmetric_vertex(q, lam, m, mu)` gives the vertex at `s = t = u = q²` from an MS-bar coupling, and is therefore `λ_MOM(q)` expressed through `λ_MS-bar(μ)`. At `μ = m` it is `λ + (3λ²/32π²)J(q²)`.

**Example 5.14** (The MOM coupling read off the vertex). With `λ(μ = 1) = 0.5` and `m = 1`:

```text
--- Example 5.14: The MOM coupling read off the vertex
Gamma4 at s = t = u = q^2, lambda(mu = 1) = 0.5, m = 1:
  q =     0.1: Gamma4 = 0.50000395   lambda + (3 lambda^2/32 pi^2) J(q^2) = 0.50000395
  q =     1.0: Gamma4 = 0.50036106   lambda + (3 lambda^2/32 pi^2) J(q^2) = 0.50036106
  q =    10.0: Gamma4 = 0.50645084   lambda + (3 lambda^2/32 pi^2) J(q^2) = 0.50645084
  q =  1000.0: Gamma4 = 0.52805854   lambda + (3 lambda^2/32 pi^2) J(q^2) = 0.52805854
  q =  2000.0: Gamma4 = 0.53135055   lambda + (3 lambda^2/32 pi^2) J(q^2) = 0.53135055
```

Below the mass the effective coupling barely moves. Above it, it grows by about the same amount for each factor of ten in `q`. One theory therefore has a whole family of MOM couplings, one per scale, and quoting "the coupling" means quoting a number and the scale at which it holds. A zoom lens is the picture: the scene is fixed, and `λ_MOM(q)` is the scene at magnification `q`.

#### Converting Between Schemes

Suppose `λ_MOM` has been measured at `q_ref`. The MS-bar coupling that reproduces it satisfies `λ − (3/2)λ²B̄(q_ref²) = λ_MOM`. Solving to second order,

    λ_MS-bar(μ) = λ_MOM + (3/2)λ_MOM² B̄(q_ref²; μ) + O(λ³),

which is `qfd.phi4_msbar_from_mom`. Writing `a = (3/2)B̄(q_ref²)`, the conversion is `λ = λ_MOM + aλ_MOM²`, and substituting back gives `Γ⁽⁴⁾(q_ref) = λ_MOM − 2a²λ_MOM³ − a³λ_MOM⁴`. The conversion is exact to the order it was derived, and its error is visible.

**Example 5.15** (Converting a measured MOM coupling to MS-bar). Take `λ_MOM(10) = 0.5`, `m = 1`, and convert at `μ = q_ref = 10`:

```text
--- Example 5.15: Converting a measured MOM coupling to MS-bar
lambda_MOM(10) = 0.5: (3/2) Bbar(100; mu = 10) = 0.01794053
  lambda_MSbar(10) = 0.50448513   (shift 0.90%)
  Gamma4(q_ref) from lambda_MSbar(10) = 0.49991917, residual -8.082652e-05
  -2 a^2 lambda^3 - a^3 lambda^4 = -8.082652e-05
```

The two couplings of one theory at one scale differ by 0.9%, and neither is wrong: they are two calibrations of the same instrument.

#### Two Schemes, One Prediction

The real test is a prediction. Given `λ_MOM(10) = 0.5`, predict the vertex at `Q = 1000`. In the MOM scheme the answer is `λ_MOM + (3/2)λ_MOM²[B̄(q_ref²) − B̄(Q²)]` (`qfd.phi4_mom_prediction`), in which `μ` cancels. In MS-bar one converts first and then evaluates the vertex. With `b = (3/2)B̄(Q²)` the two answers differ by exactly

    Γ_MS-bar − Γ_MOM = −2abλ³ − a²bλ⁴,

starting at `O(λ³)`. Each answer is correct to `O(λ²)`; they disagree only in the terms neither calculation kept.

**Example 5.16** (Two schemes, one prediction). The program checks the difference formula and halves `λ` twice:

```text
--- Example 5.16: Two schemes, one prediction
lambda_MOM given at q_ref = 10, predict Gamma4 at Q = 1000 (m = 1):
  lambda_MOM =   0.5: lambda_MSbar = 0.50448513  MOM 0.52160771  MS-bar 0.52191627  difference 3.086e-04
  lambda_MOM =  0.25: lambda_MSbar = 0.25112128  MOM 0.25540193  MS-bar 0.25544041  difference 3.848e-05
  lambda_MOM = 0.125: lambda_MSbar = 0.12528032  MOM 0.12635048  MS-bar 0.12635529  difference 4.805e-06
  coupling gap ratio when lambda halves: 4.0000, 4.0000
  prediction gap ratio when lambda halves: 8.0179, 8.0090
```

| quantity | λ_MOM = 0.5 | scaling |
|---|---|---|
| couplings, `λ_MS-bar − λ_MOM` | 0.9% | `λ²` (ratio 4) |
| predictions, `Γ_MS-bar − Γ_MOM` | 0.06% | `λ³` (ratio → 8) |

Scheme dependence is pushed to the first order not computed, as it must be. The ratio `8.0179` exceeds 8 because of the `λ⁴` term and approaches 8 at smaller `λ`. A two-loop calculation would push the discrepancy to `O(λ⁴)`.

#### Universal Coefficients

The β function of a scheme, `β(λ) = μ dλ/dμ`, depends on the scheme too, but not entirely. Let two mass-independent schemes be related by `λ′ = λ + cλ² + dλ³ + …`, and let `β(λ) = aλ² + bλ³ + gλ⁴ + …`. By the chain rule `β′(λ′) = β(λ) dλ′/dλ = (aλ² + bλ³ + gλ⁴)(1 + 2cλ + 3dλ²)`. Re-expressing in `λ′` with the inverse series `λ = λ′ − cλ′² + (2c² − d)λ′³`, the `λ′²` coefficient is `a`, the `λ′³` coefficient is `b + 2ac − 2ac = b`, and the `λ′⁴` coefficient is `g + a(d − c²) − bc`. The first two coefficients are universal, the third is not. Physically, `a` and `b` are fixed by the leading and next-to-leading logarithms of any amplitude, which no reshuffling of the finite constants can change.

**Example 5.17** (The first two coefficients are universal). The program composes the power series numerically, using the one-loop `a = 3/16π²`, the two-loop `b = −(17/3)/(16π²)²` that [Chapter 6](06-renormalization-group.md) uses, `g = 0`, the shift `c` of Example 5.15 and an arbitrary `d`:

```text
--- Example 5.17: The first two coefficients are universal
beta = a lambda^2 + b lambda^3, a = 0.01899772, b = -2.272418e-04;  lambda' = lambda + c lambda^2 + d lambda^3,
  c = 0.017941, d = 1e-03
  beta'(lambda'): a' = 0.01899772, b' = -2.272418e-04, third coefficient 1.695991e-05
  hand formula for the third: g + a(d - c^2) - bc = 1.695991e-05
```

A three-loop coefficient of zero in one scheme has become `1.7 × 10⁻⁵` in the other. Statements such as "the three-loop β function is small" are therefore statements about a scheme. The MOM scheme with a mass is not mass-independent, and its β function depends on `q/m` ([§5.4.2](#542-the-mom-β-function-and-decoupling)), but far above the mass it reduces to this case.

#### Exercises

**Exercise 5.15.** Convert `λ_MOM(100) = 0.5` to `λ_MS-bar(100)` with `m = 1`, and compare with the massless limit.

<details><summary>Answer</summary>

`λ_MS-bar = 0.5 + 0.25 × (3/2)(ln 10⁴ − J(10⁴))/16π² = 0.504745`. In the massless limit `ln(q²/m²) − J → 2` and the shift is `3λ²/16π² = 0.0047494`, giving `0.504749`. It is the constant of Exercise 5.14 with the opposite sign, as it must be.

</details>

**Exercise 5.16.** For on-shell Minkowski scattering, `s + t + u = 4m²`. Show that the on-shell symmetric point `s = t = u = 4m²/3` lies below threshold, and evaluate `J` there.

<details><summary>Answer</summary>

`4m²/3 < 4m²`, so `f(x) = 1 − x(1 − x)s/m² ≥ 1 − 1/3 > 0` and the vertex is real. With `y = √(4m²/s − 1) = √2`, `J = −2 + 2√2 arctan(1/√2) = −0.259160`, which the program confirms by quadrature. Such a point is a legitimate renormalization condition, although `t > 0` is outside the physical scattering region.

</details>

**Exercise 5.17.** Derive the prediction difference `−2abλ³ − a²bλ⁴` of Example 5.16 and evaluate it at `λ = 0.25`.

<details><summary>Answer</summary>

`Γ_MS-bar = λ_s − bλ_s²` with `λ_s = λ + aλ²`, so `Γ_MS-bar = λ + (a − b)λ² − 2abλ³ − a²bλ⁴`. `Γ_MOM = λ + (a − b)λ²` because `B̄(q_ref²) − B̄(Q²)` is independent of `μ`. The difference is `−2abλ³ − a²bλ⁴`. With `a = 0.017941` and `b = −0.068490` it is `3.848 × 10⁻⁵` at `λ = 0.25`.

</details>

**Exercise 5.18.** Show that the third β coefficient changes by `a(d − c²) − bc` under `λ′ = λ + cλ² + dλ³`. Can a scheme be chosen in which all coefficients beyond the second vanish?

<details><summary>Answer</summary>

The derivation is in the text. Since `d` enters the third coefficient linearly with coefficient `a ≠ 0`, one can choose `d` to cancel it, and similarly each higher coefficient with the next term of the series. The resulting 't Hooft scheme has `β = aλ² + bλ³` exactly, at least as a formal power series. It shows that higher coefficients carry no scheme-independent information by themselves.

</details>

## 5.4 Running, Decoupling and the Meaning of the Coupling

The scale `μ` entered as a bookkeeping device in [§5.1.1](#511-the-bare-action-and-its-rescaling), to keep the coupling dimensionless. It does not stay one. Requiring that physics not depend on it produces the β function, and the β function says how the effective strength of the interaction changes with the scale at which it is probed.

### 5.4.1 The β Function from the Bare Coupling

The bare coupling is a property of the regulated theory and knows nothing about `μ`. The renormalized coupling must therefore change with `μ` to compensate.

#### The Bare Coupling Does Not Know μ

At one loop in MS, with `Z = 1`, the definitions of [§5.1.1](#511-the-bare-action-and-its-rescaling) give

    λ_B = μ^ε (λ + aλ²/ε),     a = 3/(16π²).

Apply `μ d/dμ` at fixed `λ_B` and write `β(λ) = μ dλ/dμ`:

    0 = ε μ^ε (λ + aλ²/ε) + μ^ε (1 + 2aλ/ε) β.

The `O(λ)` terms, `ελ + β`, force `β = −ελ + β₀(λ)` with `β₀` of order `λ²`. Substituting, the `O(λ²)` terms are `aλ² − 2aλ² + β₀`, which vanish only if `β₀ = aλ²`. (The leftover `2aλβ₀/ε` is of order `λ³` and is discussed below.) Hence

    β(λ) = −ελ + 3λ²/(16π²) + O(λ³),

and at `d = 4`, `β = 3λ²/(16π²)`: the coupling grows as the scale increases. The pole's residue *is* the β function. In `d = 4 − ε`, `β` has a second zero at `λ* = 16π²ε/3`, the Wilson–Fisher fixed point that [Chapter 6](06-renormalization-group.md) and Chapter 7 use for critical exponents.

The truncated relation `λ + aλ²/ε` does not give `β` exactly. Solving it for `λ(μ)` and differentiating gives `−(ελ + aλ²)/(1 + 2aλ/ε) = −ελ + aλ² − 2a²λ³/ε + …`, with a spurious term of order `λ³/ε`. Two-loop diagrams supply a double pole `a²λ³/ε²` in `λ_B` that removes it, and so on at every order. If `β` were exactly `−ελ + aλ²`, the leading poles would sum to a geometric series, `λ_B μ^{−ε} = λ/(1 − aλ/ε)`, as one checks by differentiating. This is the first of 't Hooft's (1973) consistency conditions: the higher poles are fixed by the simple ones.

**Example 5.18** (The β function from the bare coupling). At `ε = 0.05` the program holds `λ_B` fixed, solves for `λ` at `μ = e^{±h}`, and differentiates numerically, once with the one-loop relation and once with the summed leading poles:

```text
--- Example 5.18: The beta function from the bare coupling
d = 4 - eps, eps = 0.05: lambda_B fixed, beta = mu d lambda/d mu by central difference
  lambda = 0.1: one-loop pole only -0.00482344   leading poles summed -0.00481002   -eps lambda + 3 lambda^2/16pi^2 = -0.00481002
  lambda = 0.5: one-loop pole only -0.02155827   leading poles summed -0.02025057   -eps lambda + 3 lambda^2/16pi^2 = -0.02025057
  d = 4: beta/lambda^2 = 3/(16 pi^2) = 0.01899772;  d = 4 - eps zero at 16 pi^2 eps/3 = 2.631895
```

With the leading poles summed, `β` is exactly `−ελ + 3λ²/16π²`. With the one-loop pole only, it is off by the `λ³/ε` term, small at `λ = 0.1` and 6.5% at `λ = 0.5`. The lesson is that `μ dλ_B/dμ = 0` must be applied order by order, consistently.

#### The Vertex Does Not Know μ

The same coefficient appears from the finite vertex. Each `B̄` contains `+ln μ²/16π²`, so at fixed `λ`,

    μ ∂Γ⁽⁴⁾/∂μ = −(λ²/2) · 3 · 2/(16π²) = −3λ²/(16π²),

independent of `s`, `t`, `u` and `m`. For the vertex, a physical quantity, to be independent of `μ`, the coupling must move: `β ∂Γ⁽⁴⁾/∂λ = β + O(λ³)` must cancel `−3λ²/16π²`, so `β = 3λ²/16π²`. This is the Callan–Symanzik equation of [§6.1.1](06-renormalization-group.md#611-the-scale-nobody-chose) in its simplest form.

**Example 5.19** (The vertex does not know μ). At `(s, t, u) = (3, 2, 1)` the program differentiates the vertex with respect to `μ` at fixed `λ`, then computes it from `(λ(1), μ = 1)` and from `(λ(10), μ = 10)` with `λ(10)` from the one-loop flow:

```text
--- Example 5.19: The vertex does not know mu
(s, t, u) = (3, 2, 1), m = 1: mu dGamma4/dmu at fixed lambda = -0.00474943;  -3 lambda^2/16pi^2 = -0.00474943
  lambda(1) =  0.5: lambda(10) = 0.51118051; Gamma4 with mu = 1: 0.50065416, with mu = 10: 0.50043374, difference -2.20e-04
  lambda(1) = 0.25: lambda(10) = 0.25276422; Gamma4 with mu = 1: 0.25016354, with mu = 10: 0.25013661, difference -2.69e-05
  difference ratio when lambda halves: 8.1860
```

The coupling moves by 2.2% between the two scales; the vertex by 0.04%, and that residue shrinks like `λ³`. The renormalization scale is like the reference point of a surveyor: moving it changes every coordinate, but not the distance between two landmarks.

#### Exercises

**Exercise 5.19.** From `λ_B = μ^ε(λ + aλ²/ε)`, derive `β = −ελ + aλ²`, and show that `λ_B = μ^ελ/(1 − aλ/ε)` gives it with no remainder.

<details><summary>Answer</summary>

The first part is in the text. For the second, with `F(λ) = λ/(1 − aλ/ε)`, `0 = εF + F′β` gives `β = −εF/F′ = −ελ(1 − aλ/ε) = −ελ + aλ²`, exactly.

</details>

**Exercise 5.20.** Find the nontrivial zero of `β` in `d = 4 − ε` for one field and for the `O(N)` model of Exercise 5.8. Evaluate it at `ε = 1` for `N = 1`, and for `N = 4` per unit `ε`. Is perturbation theory reliable there?

<details><summary>Answer</summary>

`λ* = 16π²ε/3 = 52.638ε` for `N = 1`, and `λ* = 3·16π²ε/(N + 8)`, which is `4π²ε = 39.478ε` for `N = 4`. At `ε = 1`, `λ* = 52.6` for `N = 1`. The loop expansion parameter at the fixed point is `λ*/16π² = 3ε/(N + 8)`, which is `1/3` for `N = 1` and `1/4` for `N = 4` at `ε = 1`: useful, but not small. Chapter 7 takes it up.

</details>

**Exercise 5.21.** Show that `μ ∂Γ⁽⁴⁾/∂μ` at fixed `λ` is independent of the momenta and the mass at one loop. Why must that be so for a mass-independent scheme?

<details><summary>Answer</summary>

`μ` enters each `B̄` only as an additive `ln μ²/16π²`, so the derivative is `−(λ²/2)·3·2/16π²` whatever `s, t, u, m`. In a mass-independent scheme the counterterms, and hence the `μ` dependence they introduce, come from the ultraviolet pole, which knows nothing about masses or external momenta.

</details>

### 5.4.2 The MOM β Function and Decoupling

The MS-bar β function was derived from poles. The same information is in the measured amplitude, with an extra lesson: the coupling stops running below the mass of the particles in the loop.

#### The Slope of the Vertex

Differentiate the symmetric-point vertex with respect to `q`. Only `B̄(q²)` depends on it, and `q ∂/∂q ln(m² + x(1 − x)q²) = 2x(1 − x)q²/(m² + x(1 − x)q²)`, so

    q dΓ⁽⁴⁾/dq = (3λ²/16π²) ∫₀¹ dx x(1 − x)q²/(m² + x(1 − x)q²),

which `qfd.phi4_mom_beta(lam, q, m)` evaluates. Since `λ_MOM(q) = Γ⁽⁴⁾(q)`, this is the MOM β function at one loop, with no mention of `ε`. The integrand is `1 − 1/f` with `f` from [§5.2.2](#522-feynman-parameters-and-the-closed-form), so the closed form follows from the integral already done: `q dΓ⁽⁴⁾/dq = (3λ²/16π²)[1 − (2/(ar)) ln((r + 1)/(r − 1))]` with `a = q²/m²`.

**Example 5.20** (The slope of the vertex). The program compares the module's quadrature with the closed form and with a finite difference of `phi4_symmetric_vertex`:

```text
--- Example 5.20: The slope of the vertex
q dGamma4/dq / lambda^2, lambda = 0.5, m = 1  (3/16 pi^2 = 0.01899772):
  q =     0.1: integral 0.00003160   closed form 0.00003160   fraction of 3/16pi^2: 0.0017
  q =     1.0: integral 0.00264414   closed form 0.00264414   fraction of 3/16pi^2: 0.1392
  q =    10.0: integral 0.01727460   closed form 0.01727460   fraction of 3/16pi^2: 0.9093
  q =  1000.0: integral 0.01899720   closed form 0.01899720   fraction of 3/16pi^2: 1.0000
  q = 10: finite difference of Gamma4 / lambda^2 = 0.01727460
```

At `q = m` the slope is 14% of its asymptotic value; at `q = 0.1m`, 0.17%; at `q = 10m`, 91%; and at `q = 1000m` the MS-bar coefficient `3/16π²` is reached to five digits.

#### The β Function from Two Amplitudes

An experimenter needs no derivative. Measure the vertex at two scales far above the mass, and divide the difference by `λ² ln(q₂/q₁)`.

**Example 5.21** (The β function from two amplitudes). With `λ = 0.5`, `m = 1`, at `q = 1000` and `2000`:

```text
--- Example 5.21: The beta function from two amplitudes
Gamma4(q = 1000) = 0.52805854, Gamma4(q = 2000) = 0.53135055
  [Gamma4(2000) - Gamma4(1000)] / (lambda^2 ln 2) = 0.01899743;  3/(16 pi^2) = 0.01899772
  mean of the closed-form slope over ln q: 0.01899743
```

Two amplitudes give `3/16π²` to `3 × 10⁻⁷`; the small deficit is exactly the average of the slope over the interval, which has not quite reached its asymptote. This is the β function measured from two finite amplitudes, not derived from a pole.

#### Decoupling

For `q ≪ m` expand the integrand: `x(1 − x)q²/m²` integrates to `q²/(6m²)`, so the slope vanishes like `(3λ²/16π²)q²/(6m²)`. A particle of mass `m` stops contributing to the running below `m`: the Appelquist–Carazzone (1975) decoupling theorem in its simplest form, and the reason atomic physics does not depend on top quarks except through a few renormalized parameters. The MOM scheme shows decoupling automatically because its coupling is an amplitude. MS-bar is mass-independent, so its `β = 3λ²/16π²` holds even far below `m`, and a heavy particle is handled by hand: below its mass one switches to an effective theory without it, matched to the full theory at `μ ≈ m`. [§6.2.2](06-renormalization-group.md#622-rg-improvement) runs a coupling through such a threshold, and [Chapter 10](10-asymptotic-freedom.md) does the same with quark flavours in QCD.

**Example 5.22** (Decoupling below the mass). The program checks the small-`q` series, scans the mass at fixed `q`, and finds where the slope reaches half its asymptotic value:

```text
--- Example 5.22: Decoupling below the mass
fraction of the asymptotic slope at q << m, against q^2/(6 m^2):
  q/m =   0.1: fraction 1.663340e-03   q^2/(6m^2) = 1.666667e-03   ratio 0.998004
  q/m =  0.01: fraction 1.666633e-05   q^2/(6m^2) = 1.666667e-05   ratio 0.999980
  q = 1, m =  0.1: fraction 0.909299
  q = 1, m =  1.0: fraction 0.139182
  q = 1, m = 10.0: fraction 0.001663
  the slope reaches half its asymptotic value at q = 2.633622 m
```

The ratio approaches 1 as `1 − q²/(5m²)`, the next term of the series. The mass scan reproduces the slope at `q/m = 10`, `1` and `0.1`: the slope depends only on `q/m`. The crossover is broad, centred near `q ≈ 2.6m`, a little above `2m`, where the largest value `q²/4` of the momentum term `x(1 − x)q²` in `Δ` first exceeds `m²`. A zoom lens again: below the mass the heavy particle is out of focus and stops changing the picture.

#### Exercises

**Exercise 5.22.** Evaluate the fraction of the asymptotic slope at `q = 2m` in closed form.

<details><summary>Answer</summary>

`a = 4`, `r = √2`: `1 − (2/(4√2)) ln((√2 + 1)/(√2 − 1)) = 1 − (1/(2√2))·2 ln(1 + √2) = 1 − ln(1 + √2)/√2 = 0.376775`.

</details>

**Exercise 5.23.** Derive the next term of the small-`q` expansion, `q dΓ⁽⁴⁾/dq ≈ (3λ²/16π²)(q²/6m²)(1 − q²/5m²)`.

<details><summary>Answer</summary>

`x(1 − x)a/(1 + x(1 − x)a) = ax(1 − x) − a²x²(1 − x)² + …`, and `∫₀¹ x²(1 − x)² dx = 1/30`. So the integral is `a/6 − a²/30 = (a/6)(1 − a/5)`. The program checks it, with the following term `+3a²/70`.

</details>

**Exercise 5.24.** An MS-bar calculation at `μ = 0.01m` uses `β = 3λ²/16π²`. Is it wrong?

<details><summary>Answer</summary>

Not wrong, but inefficient. Predictions in MS-bar still decouple, because the explicit finite parts of the amplitudes contain `ln(m²/μ²)` terms that cancel the spurious running; but those logarithms are large at `μ ≪ m` and spoil perturbation theory. The cure is the effective theory: integrate out the heavy field, then run with the light fields' β function.

</details>

### 5.4.3 Where It Fails: The Bare Coupling Is Not the Measured Coupling

It is tempting to read `λ` in the Lagrangian as "the" coupling of the theory. With a cutoff instead of dimensional regularization the temptation is stronger, because the cutoff theory looks like a physical system with a bare coupling at the lattice scale. This section shows where that reading leads.

#### The Bare Coupling With a Cutoff

Impose the condition `Γ⁽⁴⁾(0, 0, 0) = λ` at zero momentum, with a hard cutoff `Λ`. At one loop `λ = λ_B − (3λ_B²/2)B_Λ(0)`, where `B_Λ(0) = [ln(1 + Λ²/m²) − Λ²/(Λ² + m²)]/16π²` is the `bubble_cutoff` of [§4.2.1](04-loops-regularization.md#421-the-bubble-with-a-hard-cutoff). Inverting,

    λ_B(Λ) = λ + (3λ²/32π²) ln(Λ²/m²) + finite.

The bare coupling depends on the regulator and grows without bound as `Λ → ∞`. Summing the leading logarithms, which is what the RG of [§6.2.1](06-renormalization-group.md#621-solving-the-flow) does, gives

    1/λ_B = 1/λ − (3/16π²) ln(Λ/m).

**Example 5.23** (The bare coupling with a cutoff). For `λ = 0.5`, `m = 1`:

```text
--- Example 5.23: The bare coupling with a cutoff
condition Gamma4(0, 0, 0) = lambda = 0.5, m = 1, hard cutoff Lambda:
  Lambda =   1e+01: one loop lambda_B = 0.508608   leading logs summed 0.511181
  Lambda =   1e+03: one loop lambda_B = 0.530433   leading logs summed 0.535112
  Lambda =   1e+06: one loop lambda_B = 0.563241   leading logs summed 0.575527
  Lambda =   1e+12: one loop lambda_B = 0.628857   leading logs summed 0.677932
  leading-log lambda_B diverges at ln(Lambda/m) = 16 pi^2/(3 lambda) = 105.2758, Lambda = 5.26e+45 m
```

The bare coupling creeps up logarithmically, and at `Λ ≈ 5 × 10⁴⁵ m` it would be infinite. Nothing measured has changed along the way: every row describes the same `Γ⁽⁴⁾(0) = 0.5`.

#### Triviality

Turn the relation around. Hold the bare coupling fixed at a positive value and let the cutoff grow:

    λ = 1/(1/λ_B + (3/16π²) ln(Λ/μ)) ≤ 16π²/(3 ln(Λ/μ)).

The bound is reached as `λ_B → ∞`. As `Λ → ∞` at any finite, positive `λ_B`, the renormalized coupling goes to zero. Removing the cutoff leaves a free theory. This is the *triviality* of `φ⁴` in four dimensions, proved rigorously by Aizenman (1981) for `d > 4` and by Aizenman and Duminil-Copin (2021) in `d = 4`.

**Example 5.24** (Triviality: the largest renormalized coupling).

```text
--- Example 5.24: Triviality: the largest renormalized coupling
lambda(mu) = 1/(1/lambda_B + (3/16pi^2) ln(Lambda/mu)) at leading log:
  Lambda/mu =   1e+03: lambda_B = 1 -> lambda = 0.883992;  lambda_B -> inf -> lambda_max = 7.620115
  Lambda/mu =   1e+06: lambda_B = 1 -> lambda = 0.792102;  lambda_B -> inf -> lambda_max = 3.810058
  Lambda/mu =   1e+16: lambda_B = 1 -> lambda = 0.588269;  lambda_B -> inf -> lambda_max = 1.428772
  Lambda/mu =  1e+100: lambda_B = 1 -> lambda = 0.186068;  lambda_B -> inf -> lambda_max = 0.228603
```

However strong the interaction at the cutoff, it is weak far below. Read physically, `φ⁴₄` is an effective theory, valid below some scale `Λ`, and the larger the window between `μ` and `Λ`, the weaker the coupling must be. The Higgs sector inherits this as an upper bound on its quartic coupling, and so on the Higgs mass, for a given scale of new physics. Leading-log formulas are not trustworthy near the pole, which is why [§6.2.3](06-renormalization-group.md#623-where-one-loop-fails) adds the two-loop term and finds that the two truncations disagree there; triviality itself is a non-perturbative statement.

The general lesson is the one this chapter began with. Even the finite renormalized couplings are conventions: `λ_MOM(10) = 0.5` and `λ_MS-bar(10) = 0.5045` describe the same theory (Example 5.15). Only amplitudes at specified momenta are measured. The QED analogue is the running of `α` in the quantum field theory book, §11.3.3, where vacuum polarization makes the effective charge grow with momentum; there too the coupling "at a scale" is a convention, and the measured quantities are cross sections.

#### Exercises

**Exercise 5.25.** For `λ = 1` at scale `μ`, find the scale at which the leading-log coupling diverges.

<details><summary>Answer</summary>

`ln(Λ/μ) = 16π²/3 = 52.638`, so `Λ ≈ 7.3 × 10²² μ`, the Landau pole that [Chapter 6](06-renormalization-group.md) quotes.

</details>

**Exercise 5.26.** A colleague says the triviality bound proves `φ⁴` theory is inconsistent. Correct the statement.

<details><summary>Answer</summary>

`φ⁴₄` with a cutoff is perfectly consistent; what fails is the continuum limit with a nonzero coupling. As an effective theory below `Λ` it makes accurate predictions with corrections suppressed by powers of `E/Λ` ([Chapter 6](06-renormalization-group.md)). Triviality bounds the coupling, given `Λ`, or `Λ`, given the coupling.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- G. 't Hooft and M. Veltman, *Regularization and renormalization of gauge fields*, Nuclear Physics B, 1972.
- G. 't Hooft, *Dimensional regularization and the renormalization group*, Nuclear Physics B, 1973.
- W. A. Bardeen, A. J. Buras, D. W. Duke and T. Muta, *Deep-inelastic scattering beyond the leading order in asymptotically free gauge theories*, Physical Review D, 1978.
- T. Appelquist and J. Carazzone, *Infrared singularities and massive fields*, Physical Review D, 1975.
- M. Aizenman and H. Duminil-Copin, *Marginal triviality of the scaling limits of critical 4D Ising and φ⁴₄ models*, Annals of Mathematics, 2021.
- J. C. Collins, *Renormalization*, Cambridge University Press, 1984.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed., Oxford University Press, 2002.
