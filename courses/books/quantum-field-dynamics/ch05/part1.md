# Chapter 5 — Renormalization of φ⁴ Theory

Chapter 4 ended with a problem. The one-loop correction to the four-point function of `φ⁴` theory is a logarithmically divergent integral, and every regulator, whether a hard cutoff `Λ` or a dimension `d` slightly below four, leaves behind a quantity that grows without bound as the regulator is removed. Yet `φ⁴` theory is a sensible theory: its tree-level cross section is the `λ²/(32πs)` of the quantum field theory book, §6.4.2, and nothing about scattering two scalars at a few times their mass should care what happens at momenta a billion times larger. Renormalization is the reorganization of the theory that makes this intuition precise. The divergence is real, but it never reaches a prediction, because a prediction compares two measurable numbers and the divergence cancels between them.

The chapter carries this out completely at one loop. It rewrites the action in terms of bare and renormalized quantities, computes the two one-loop diagrams (the tadpole and the bubble) in dimensional regularization, and fixes the counterterms by *renormalization conditions*, first in minimal subtraction and then by a momentum-subtraction condition that defines the coupling as a measured amplitude. With the finite vertex in hand, the β function appears twice: once from the requirement that the bare coupling not depend on the arbitrary scale `μ`, and once, with no reference to any divergence, as the slope of a measured amplitude against the momentum at which it is measured. Along the way you will see that heavy particles stop the coupling from running below their mass, that two schemes give two different couplings but the same predictions, and that the bare coupling of a cutoff theory is not the coupling anyone measures.

After the chapter you will be able to write the counterterm Lagrangian and its Feynman rules, evaluate the Euclidean bubble in closed form and continue it across the two-particle threshold, impose MS, MS-bar or momentum-subtraction conditions and convert between them, compute the one-loop β function in three independent ways, and explain why the first two coefficients of β are scheme independent while the couplings themselves are not. The machinery is the template for the gauge theories of Chapters 9 and 10. Its β function is the input to Chapter 6, which turns it into a flow, and to Chapter 7, which reads that flow at the critical point of a magnet.

The conventions are Euclidean throughout, as in Chapter 2: the action is `S_E = ∫ dᵈx [½(∂φ)² + ½m²φ² + (λ/4!)φ⁴]`, the propagator is `1/(p² + m²)` and the weight is `e^{−S_E}`. Only §5.2.2, where the bubble is continued to physical scattering energies, uses the Minkowski invariant `s = −p_E²`, and it says so. Natural units `ħ = c = 1` are used, and masses, momenta and the scale `μ` are all measured in one unit (usually `m = 1`). Dimensional regularization is in `d = 4 − ε`, the convention of Peskin and Schroeder, where Chapter 4 wrote `d = 4 − 2ε`. The pole that Chapter 4 called `1/ε` is therefore `2/ε` here. The course functions are in the Chapter 5 block of `qfd.py`, the notebook `notebooks/ch05-phi4-renormalization.ipynb` draws the curves described here in words, and the program `book/examples/ch05.py` prints and checks every number quoted below.

## 5.1 Bare and Renormalized Perturbation Theory

The parameters written in a Lagrangian are not, in general, the numbers an experiment measures. This sub chapter makes the distinction formal. It counts how many divergent quantities `φ⁴` theory has, splits the action into a renormalized part and a counterterm part, and works through the simplest one-loop correction, the tadpole, which renormalizes the mass.

### 5.1.1 The Bare Action and Its Rescaling

A divergent integral is not yet a disaster. It becomes one only if infinitely many different divergent numbers must be absorbed, because then the theory has no predictive power left. The first job is to show that `φ⁴` theory in four dimensions has exactly three.

#### Counting the Divergences

Chapter 4 derived the superficial degree of divergence of a Feynman diagram, the power of momentum by which it grows when every loop momentum is scaled up together. For a diagram with `L` loops and `I` internal lines in `d` dimensions it is `D = dL − 2I`, since each loop brings `dᵈk` and each propagator `1/k²`. The topology of a diagram with `V` four-leg vertices and `E` external lines fixes `I` and `L`: each internal line uses two vertex legs and each external line one, so `4V = 2I + E`, and Euler's relation for a connected graph gives `L = I − V + 1`. Eliminating `I` and `L`,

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

Each row is flat in `V`. The hundredth-order four-point function is no worse than the first, which is the whole content of renormalizability. Compare the non-renormalizable `φ⁶` coupling in four dimensions, whose `[g] = −2` makes `D` grow by two at every vertex: every new order brings divergent functions with more legs and more derivatives, and the list of counterterms never closes. Chapter 6 reads the same table from the other end, as a statement about which interactions survive at long distances.

#### The Bare Action

Write the Euclidean action with a subscript `B` on every quantity:

    S_E = ∫ dᵈx [ ½(∂φ_B)² + ½m_B²φ_B² + (λ_B/4!)φ_B⁴ ].

These are the *bare* field, mass and coupling. They are what the path integral of Chapter 1 actually integrates over and weights with, and they are perfectly definite numbers once a regulator is fixed. What they are not is measured. Nobody has ever measured `λ_B`. An experiment measures a scattering amplitude at some momentum, or a pole in a propagator. To compute those from the bare action, one needs the regulator, and the answer for the bare parameters in terms of measured ones depends on the regulator and diverges as it is removed.

An analogy helps here. A thermometer reads a voltage, and the voltage is converted to a temperature by a calibration curve. Two thermometers built differently have different internal voltages for the same temperature, and nobody thinks of the voltage as the temperature. The bare parameters are the internal voltages of the theory. Renormalization is the calibration: it fixes them, regulator by regulator, by demanding that a few chosen observables come out at their measured values. Every other observable is then a prediction. The calibration constants, called *counterterms* below, are huge and regulator dependent, as the voltage offsets of a badly built thermometer might be. The predictions are neither.

In `d = 4 − ε` dimensions the bare coupling has a mass dimension. The action is dimensionless and `dᵈx` has dimension `−d`, so the Lagrangian density has dimension `d`. The kinetic term then gives `[φ] = (d − 2)/2`, and the quartic term gives `[λ_B] = d − 4[φ] = 4 − d = ε`. Chapter 4's `coupling_mass_dimension(d, 4)` is this formula.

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

The first line is the *renormalized action*, the same `φ⁴` action with the renormalized parameters. The second is the *counterterm action*. Nothing has been done yet: the split is an identity for any values of `δ_Z`, `δ_m` and `δ_λ`. Its use is that the counterterms will be chosen order by order in `λ`, starting at `O(λ)` for `δ_m` and `O(λ²)` for `δ_λ`, so that they can be treated as extra vertices in perturbation theory. Their job is to cancel the divergences, and the conditions that fix their finite parts define what `m` and `λ` mean.

Why rescale the field at all? The two-point function has a divergent `p²` term, and only a counterterm proportional to `(∂φ)²` can absorb it. Normalizing the renormalized field so that its kinetic term is exactly `½(∂φ)²` (plus the counterterm) means the renormalized propagator has a pole with unit residue, which is what the LSZ formula of the quantum field theory book, §6.2.2, wants. The factor `Z` is the price of that normalization. At one loop in `φ⁴` it turns out not to be needed, as §5.1.2 shows, but the structure has to be in place for two loops.

**Example 5.3** (One action, two bookkeepings). To see that the split is pure bookkeeping, the program puts a Gaussian random field on a periodic `4⁴` lattice (lattice units, spacing 1, the discretization of Chapter 2), picks arbitrary counterterms, forms the bare parameters from the definitions above, and evaluates the action both ways:

```text
--- Example 5.3: One action, two bookkeepings
4^4 lattice, Gaussian random field (seed 5); Z = 1.03, delta_m = -0.2, delta_lambda = 0.07
  S_bare[phi_B]          = 502.96872332
  S_ren[phi] + S_ct[phi] = 502.96872332
  of which counterterms  = 1.76381891
```

The two agree to all printed digits. The weight `e^{−S}` of every configuration is unchanged by the bookkeeping, so the path integral is unchanged. What changes is the way perturbation theory is organized: one expands in `λ` with the counterterms as vertices of order `λ` or `λ²`, instead of expanding in `λ_B`.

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

First, `λ_B` depends on the regulator: a cutoff and dimensional regularization give different `λ_B` for the same physics, and in either case `λ_B` diverges as the regulator is removed (§5.4.3), so it cannot be a property of the physics. Second, no experiment measures `λ_B`; experiments measure amplitudes, and `λ` is defined (in the MOM scheme of §5.3.2, literally) as an amplitude. Bare quantities are intermediate variables, like the internal voltage of a thermometer.

</details>

### 5.1.2 One Loop: The Tadpole and the Mass

The simplest one-loop diagram corrects the propagator. It has one vertex and one internal line that starts and ends there, a closed loop sitting on a line like a tadpole on a stick. It shows every step of renormalization in the simplest setting, and it introduces a divergence of a different kind from the bubble's: quadratic, not logarithmic.

#### The Tadpole in d Dimensions

The Feynman rules of the renormalized action follow from Chapter 3. In Euclidean signature the weight is `e^{−S}`, so each quartic vertex contributes `−μ^ελ` (the `4!` of the coupling cancels against the `4!` ways of attaching four distinct lines), each propagator `1/(k² + m²)`, each loop `∫dᵈk/(2π)ᵈ`, and each diagram its symmetry factor. The counterterms add a quartic vertex `−μ^εδ_λ` and a two-point vertex `−(δ_Z p² + δ_m)`.

The *1PI two-point vertex* `Γ⁽²⁾(p)` is the inverse full propagator, `Γ⁽²⁾ = G⁻¹`, from the generating functional `Γ` of Chapter 3. At tree level it is `p² + m²`. At one loop the only 1PI diagram is the tadpole, with symmetry factor ½ (the two ends of the loop can be swapped), and the counterterm:

    Γ⁽²⁾(p) = p² + m² + (μ^ελ/2) ∫ dᵈk/(2π)ᵈ 1/(k² + m²) + δ_Z p² + δ_m.

The tadpole does not depend on `p`. The external momentum enters the vertex and leaves it again without ever flowing through the loop. That one fact settles the field renormalization at this order: the divergent `p²` term that power counting allowed is absent, so `δ_Z = 0` at one loop. The first momentum-dependent self-energy is the two-loop "sunset" diagram, and with it `δ_Z` and the field's anomalous dimension appear (Chapter 6 quotes `γ = λ²/(12(16π²)²)`).

The loop integral is the master integral of Chapter 4 with `n = 1`:

    ∫ dᵈk/(2π)ᵈ 1/(k² + m²) = Γ(1 − d/2) (m²)^{d/2 − 1} / (4π)^{d/2}.

Set `d = 4 − ε`. Then `Γ(1 − d/2) = Γ(−1 + ε/2)`. Near its pole at `−1` the Gamma function behaves as `Γ(−1 + x) = −1/x − 1 + γ_E + O(x)`, with `γ_E = 0.5772…` Euler's constant. The remaining factors combine with `μ^ε` into `(m²)·(4πμ²/m²)^{ε/2}/(16π²) = (m²/16π²)[1 + (ε/2) ln(4πμ²/m²) + O(ε²)]`. Multiplying and keeping terms that survive as `ε → 0`,

    μ^ε ∫ dᵈk/(2π)ᵈ 1/(k² + m²) = (m²/16π²) [ −2/ε − 1 + γ_E − ln 4π + ln(m²/μ²) ] + O(ε).

The pole is the remnant of the quadratic divergence, and its residue is proportional to `m²`. In dimensional regularization a massless tadpole vanishes, because there is no scale for it to be proportional to. The cost of hiding the `Λ²` is that the pole multiplies `m²`.

**Example 5.4** (The tadpole near four dimensions). The program evaluates the exact Gamma-function expression with `qfd.loop_integral_dimreg(4 − ε, 1, m²)` at `m = 1`, `μ = 2`, and compares it with the expansion:

```text
--- Example 5.4: The tadpole near four dimensions
mu^eps I(d, 1, m^2) against (m^2/16pi^2)[-2/eps - 1 + gamma - ln 4pi + ln(m^2/mu^2)], m = 1, mu = 2:
  eps =  0.100: exact   -0.15786579   expansion   -0.15413550   difference -3.730e-03
  eps =  0.010: exact   -1.29434198   expansion   -1.29399882   difference -3.432e-04
  eps =  0.001: exact  -12.69266602   expansion  -12.69263198   difference -3.404e-05
```

The integral itself grows like `1/ε`, but its difference from the expansion falls by ten each time `ε` does. The expansion is therefore right through `O(ε⁰)`, and the residual is the `O(ε)` term that was dropped. That is the precise sense in which "the pole plus a finite part" describes the regulated integral.

#### The Mass Counterterm and the Physical Mass

Two choices of `δ_m` are standard. *Minimal subtraction* (MS) cancels the pole and nothing else. *Modified minimal subtraction* (MS-bar) cancels the pole together with the constants `−γ_E + ln 4π` that always accompany it:

    δ_m = (λm²/32π²) (2/ε − γ_E + ln 4π)     (MS-bar).

With it, the one-loop two-point vertex is finite:

    Γ⁽²⁾(p) = p² + m² + (λm²/32π²) [ ln(m²/μ²) − 1 ].

The physical mass is the position of the pole of the propagator, the zero of `Γ⁽²⁾` at Euclidean `p² = −m_P²` (Minkowski `p² = m_P²`). Since `Γ⁽²⁾` is `p²` plus a constant,

    m_P² = m² + (λm²/32π²) [ ln(m²/μ²) − 1 ].

So the MS-bar mass `m` is not the physical mass. It is a parameter that depends on `μ`, and the dependence is exactly what keeps `m_P` fixed. Differentiating at fixed `m_P` gives `μ dm²/dμ = γ_m m²` with `γ_m = λ/(16π²)` at this order, the mass anomalous dimension Chapter 6 uses.

**Example 5.5** (The physical mass at one loop). Take `λ = 0.5` and `m(μ = 1) = 1`. The program computes `m_P²`, then runs the mass to `μ = 10` with `m²(10) = m²(1)[1 + (λ/16π²) ln 10]` and recomputes `m_P²` from the new pair `(m(10), μ = 10)`:

```text
--- Example 5.5: The physical mass at one loop
lambda = 0.5, m(mu = 1) = 1: m_P^2 = 0.99841686
  lambda =  0.5: m^2(10) = 1.00729065, m_P^2 from mu = 1: 0.99841686, from mu = 10: 0.99836374, difference -5.31e-05
  lambda = 0.25: m^2(10) = 1.00364532, m_P^2 from mu = 1: 0.99920843, from mu = 10: 0.99919515, difference -1.33e-05
  difference ratio when lambda halves: 3.9984
```

The MS-bar mass changes by 0.7% between `μ = 1` and `μ = 10`, while the physical mass computed from it changes by 0.005%. Halving `λ` divides that residue by four: it is `O(λ²)`, the order the one-loop calculation did not compute. The same pattern returns for the coupling in §5.3.3, one order higher. A parameter can move with `μ`; a physical quantity computed from it may move only at the first uncomputed order.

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

At `Λ = 1000m` the bare mass squared is `−1582`, and the loop adds `+1583` to give the physical `1`. Two numbers of order a thousand cancel to one part in 1600. Push `Λ` up by another factor of `10¹³` and the cancellation becomes one part in `10²⁹`. This is the *fine-tuning* or *hierarchy* problem of an elementary scalar: nothing in `φ⁴` theory protects a light scalar mass from the scale of new physics. The renormalized theory is perfectly consistent either way. The puzzle is why nature would choose the bare mass so precisely, and it is one of the reasons the Higgs boson's mass is regarded as a clue rather than a parameter. In dimensional regularization the `Λ²` is simply absent, but the puzzle returns as soon as the theory is coupled to a heavier particle of mass `M`, whose loop shifts `m²` by an amount of order `λM²`.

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
