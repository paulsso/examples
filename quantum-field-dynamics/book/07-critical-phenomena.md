# Chapter 7 — Critical Phenomena and Universality

Heat water in a sealed tube to 374 °C under 218 atmospheres and the boundary between liquid and vapour disappears. Just before it does, the tube turns milky: density fluctuations of every size scatter light. A uniaxial magnet near its Curie point and a mixture of two liquids near its consolute point do the same, and their singular behaviour agrees in detail. The order parameter of each vanishes as `(T_c − T)^β` with `β ≈ 0.326`, and the correlation length diverges as `|T − T_c|^{−ν}` with `ν ≈ 0.630`. The substances have nothing microscopic in common. This chapter explains why they share their exponents, and how to compute them.

The answer is the renormalization group of [Chapter 6](06-renormalization-group.md), read as statistical mechanics. [Chapter 2](02-euclidean-lattice.md) showed that a Euclidean field theory is a classical statistical system, and the Ising model is the lattice version of Euclidean `φ⁴` theory. Near a critical point the correlation length dwarfs the lattice spacing, so only the long-distance behaviour matters, and that is governed by a fixed point of the flow. The exponents are eigenvalues of the flow linearized there, so every Hamiltonian that flows to the same fixed point shares them. That is *universality*: different metals boil alike because, seen from far enough away, they are the same theory.

[§7.1](#71-critical-behaviour-and-its-exponents) defines the exponents and the relations among them. [§7.2](#72-mean-field-theory-and-its-failure) solves mean-field theory, which gets the picture right and the numbers wrong below four dimensions, and shows why. [§7.3](#73-real-space-renormalization) does the renormalization group by hand in real space, exactly for the Ising chain and approximately in two dimensions. [§7.4](#74-universality-and-the-ε-expansion) turns the Wilson–Fisher fixed point of [Chapter 6](06-renormalization-group.md#642-the-wilsonfisher-point-and-universality) into the exponents `ν` and `η` in `d = 4 − ε`. Afterwards you can relate the six critical exponents, compute them in mean field, extract `ν` from a real-space RG map, and compute `ν` and `η` to `O(ε²)` for `O(N)` models. The computational-physics book, Chapter 10, samples the two-dimensional model by Monte Carlo; here we ask *why* the exponents take their values. [Chapter 12](12-lattice-field-theory.md) returns to the lattice with Monte Carlo methods.

Conventions: Ising units `J = k_B = 1`, so `T` is in units of `J/k_B` and `K = J/(k_BT) = 1/T`; lattice quantities in lattice units. [§7.4](#74-universality-and-the-ε-expansion) is Euclidean, in `d = 4 − ε`, with `λφ⁴/4!` and the dimensionless couplings `r = m²/μ²`, `u = λμ^{−ε}` of [Chapter 6](06-renormalization-group.md#641-fixed-points-and-their-linearization). Every number comes from `book/examples/ch07.py`, which uses the module `qfd.py`.

## 7.1 Critical Behaviour and Its Exponents

We set up the Ising model as a field theory, define the exponents of its critical point, and derive the relations that leave only two of them independent.

### 7.1.1 The Ising Model as a Lattice Field Theory

The Ising model is the simplest system with a critical point, and it is a lattice field theory in disguise.

#### Spins, Order and the Critical Point

Put a spin `sᵢ = ±1` on each site of a lattice whose sites have `z` nearest neighbours, with energy

    H = −J Σ_⟨ij⟩ sᵢsⱼ − h Σᵢ sᵢ,

where `⟨ij⟩` runs over nearest-neighbour pairs and `h` is an external field. The partition function `Z = Σ_{s} e^{−H/T}` sums over all `2^N` configurations. The **order parameter** is the magnetization per spin, `m = ⟨s⟩`. At `h = 0`, `H` is symmetric under flipping every spin, so on a finite lattice `m = 0` exactly. The symmetry breaks *spontaneously* only in the thermodynamic limit: take `N → ∞` at small `h > 0`, then let `h → 0⁺`. Below a critical temperature `T_c` the limit is nonzero. The quantum field theory book, §12.1.3, makes the same point about degenerate vacua, which are chosen only in infinite volume.

In the `(T, h)` plane a line of first-order transitions, across which `m` jumps from `−|m|` to `+|m|`, runs along `h = 0` and ends at the **critical point** `(T_c, 0)`. The liquid–gas diagram is the same, with pressure for field and density difference for `m`. Near the critical point the natural variable is the **reduced temperature** `t = (T − T_c)/T_c`, negative in the ordered phase. The **correlation length** `ξ` is the decay length of the connected correlation, `G(r) = ⟨s₀s_r⟩ − ⟨s⟩² ∝ e^{−r/ξ}`. In [§2.3.2](02-euclidean-lattice.md#232-correlation-length-and-the-continuum-limit) it was the inverse of the mass gap; at the critical point it diverges and the field theory becomes massless.

On the square lattice (`z = 4`) the exact critical point is Onsager's (1944),

    T_c = 2/ln(1 + √2) = 2.2691853,    K_c = ½ ln(1 + √2) = 0.4406868.

Kramers and Wannier found it first, from duality: the high-temperature expansion in `tanh K` and the low-temperature expansion in `e^{−2K}` count the same polygons, so the free energy at `K` fixes it at the **dual coupling** `K̃`, `tanh K̃ = e^{−2K}`. A unique transition must sit at the self-dual point, `tanh K_c = e^{−2K_c}`, or `sinh 2K_c = 1` (the computational-physics book, §10.3.1). The duality map returns in [§7.3.2](#732-the-migdalkadanoff-approximation).

**Example 7.1** (critical temperatures of the square lattice). Mean field ([§7.2](#72-mean-field-theory-and-its-failure)) predicts `T_c = zJ = 4`:

```text
--- Example 7.1: Critical temperatures of the square lattice
mean field: T_c = zJ = 4
Onsager:    T_c = 2/ln(1 + sqrt2) = 2.2691853, K_c = 0.4406868
ratio mean field / exact = 1.7627
self-duality: sinh(2K_c) = 1.000000000000000, tanh K_c = 0.4142136, exp(-2K_c) = 0.4142136
```

Mean field puts the transition 76% too high, because it ignores the fluctuations that postpone ordering ([§7.2.3](07-critical-phenomena.md#723-where-mean-field-fails)).

#### From Spins to a Field

Replace each spin by a real variable `φᵢ` with a single-site weight that prefers `φ = ±1` without insisting on it:

    w(φ) = exp[−(λ/4!)(φ² − 1)²] = exp[−λφ⁴/4! + λφ²/12 − λ/24].

As `λ → ∞` the weight concentrates on `±1` and the soft spin becomes an Ising spin. The coupling can be rewritten too: each site lies on `z` bonds, so `Σ_⟨ij⟩(φᵢ² + φⱼ²) = z Σᵢ φᵢ²`, and

    −K Σ_⟨ij⟩ φᵢφⱼ = (K/2) Σ_⟨ij⟩ (φᵢ − φⱼ)² − (Kz/2) Σᵢ φᵢ².

The first term is a lattice gradient, `→ a^{2−d} ∫dᵈx (∂φ)²` on a hypercubic lattice of spacing `a`. The Boltzmann weight is `e^{−S}` with

    S = Σ_x [ (K/2) Σ_μ (φ_{x+μ̂} − φ_x)² + ½ r₀ φ_x² + (λ/4!) φ_x⁴ ],    r₀ = −Kz − λ/6,

the lattice free-field action of [§2.3.1](02-euclidean-lattice.md#231-the-lattice-action-and-its-propagator) plus a quartic interaction: lattice Euclidean `φ⁴` theory. Rescaling `φ = ψ/√K` gives the standard `½(∂ψ)²`, mass term `r₀/K` and coupling `λ/K²`. Temperature moves the mass term, and the critical point is where the renormalized mass vanishes. The Ising model is the point `λ = ∞` of a family of lattice `φ⁴` theories; universality says the whole family has the same exponents. (The Hubbard–Stratonovich transformation reaches the same action, plus higher powers of the field that near four dimensions are irrelevant in the sense of [§6.3.2](06-renormalization-group.md#632-relevant-irrelevant-and-marginal).)

**Example 7.2** (soft spins become Ising spins). For `w = e^{−a(φ² − 1)²}`, `a = λ/24`, the formula `∫₀^∞ e^{−ax⁴ + bx²} dx = (π/4)√(b/2a) e^{b²/8a}[I_{−1/4}(b²/8a) + I_{1/4}(b²/8a)]` with `b = 2a` gives

    Z(a) = (π/2) e^{−a/2} [I_{−1/4}(a/2) + I_{1/4}(a/2)],

and `⟨(φ² − 1)²⟩ = −d ln Z/da`. The program compares both with quadrature, and computes the kurtosis `⟨φ⁴⟩/⟨φ²⟩²`, which is 3 for a Gaussian and 1 for a variable taking only the values `±1`:

```text
--- Example 7.2: Soft spins become Ising spins
 lambda   Z (quadrature)  Z (Bessel)    <(phi^2-1)^2>  closed form   x lambda/12  <phi^4>/<phi^2>^2
     1   4.472515229     4.472515229   5.038435401    5.038435401   0.419870     2.069156
    10   2.664923871     2.664923871   0.676316834    0.676316834   0.563597     1.785865
   100   0.925721532     0.925721532   0.138566601    0.138566601   1.154722     1.155934
  1000   0.275857185     0.275857185   0.012113612    0.012113612   1.009468     1.012225
```

The column `λ⟨(φ² − 1)²⟩/12` tends to 1 by equipartition: deep in a well `a(φ² − 1)² ≈ 4a(φ − 1)²` is one quadratic degree of freedom, with average ½, so `⟨(φ² − 1)²⟩ → 1/(2a) = 12/λ`. The overshoot at `λ = 100` comes from weight that still leaks between the wells, where `(φ² − 1)² ≈ 1`. The kurtosis falls from 2.07, already far from Gaussian, to 1.012: two narrow spikes.

#### Exercises

**Exercise 7.1.** Prove the identity for `−K Σ_⟨ij⟩ φᵢφⱼ` above, and explain why its second term lowers the mass term as `K` grows.

<details><summary>Answer</summary>

Expand `(φᵢ − φⱼ)² = φᵢ² + φⱼ² − 2φᵢφⱼ`, sum over bonds and use `Σ_⟨ij⟩(φᵢ² + φⱼ²) = z Σᵢ φᵢ²`: `Σ_⟨ij⟩φᵢφⱼ = −½ Σ_⟨ij⟩(φᵢ − φⱼ)² + (z/2)Σᵢφᵢ²`; multiply by `−K`. The term `−Kz/2` per site grows with `K = 1/T`: cooling makes a nonzero field cheaper, driving the mass term through zero.

</details>

**Exercise 7.2.** Evaluate the kurtosis of the soft-spin weight at `λ = 1000`, and explain why it measures how Ising-like the variable is.

<details><summary>Answer</summary>

The program gives 1.0122. The kurtosis equals `1 + Var(φ²)/⟨φ²⟩²`, so it is at least 1, with equality only when `φ²` is fixed, as for `φ = ±1`; a Gaussian has 3. It measures how much the length `|φ|` still fluctuates.

</details>

**Exercise 7.3.** Why does the soft-spin action at `h = 0` contain no `φ` or `φ³` term, and what does a field add?

<details><summary>Answer</summary>

`H` is invariant under `sᵢ → −sᵢ` at all sites at once, a `Z₂` symmetry; `w(φ)` and the gradient term are even, so the action is invariant under `φ → −φ` and odd powers cannot appear. The field adds `−h Σᵢ φᵢ`, the source term `∫Jφ` of the generating functional of [§3.1.1](03-generating-functional.md#311-sources-and-the-gaussian-generating-function), which breaks the symmetry explicitly.

</details>

### 7.1.2 Critical Exponents and Scaling Relations

Near `T_c` thermodynamic quantities are powers of `|t|`. The powers are the critical exponents, and only two are independent.

#### Six Exponents

With `t = (T − T_c)/T_c` and field `h`,

    m ∝ (−t)^β           (t < 0, h = 0),
    χ = ∂m/∂h ∝ |t|^{−γ}  (h = 0),
    ξ ∝ |t|^{−ν}          (h = 0),
    C ∝ |t|^{−α}          (h = 0),
    m ∝ |h|^{1/δ}         (t = 0),
    G(r) ∝ r^{−(d−2+η)}   (t = 0),

with `χ` the susceptibility and `C` the specific heat per spin. A free massless field has `G ∝ r^{−(d−2)}`, so the **anomalous dimension** `η` measures the departure of critical correlations from free-field behaviour; [§7.4.1](07-critical-phenomena.md#741-exponents-from-the-wilsonfisher-point) shows that `η = 2γ_φ` at the fixed point, with `γ_φ` the field anomalous dimension of [§6.1.2](06-renormalization-group.md#612-anomalous-dimensions). An exponent is a limit, `β = lim_{t→0⁻} ln m/ln(−t)`, blind to prefactors (amplitudes). Amplitudes can differ above and below `T_c`, and their ratios are universal too (Example 7.8). `α = 0` can mean a jump in `C` or a logarithm.

The two-dimensional Ising exponents are `β = 1/8`, `γ = 7/4`, `ν = 1`, `η = 1/4`, `α = 0` (logarithm) and `δ = 15`. Yang's (1952) magnetization

    M(T) = (1 − sinh⁻⁴(2/T))^{1/8},    T < T_c,

behaves as `(8√2 K_c (−t))^{1/8}` near `T_c` (the computational-physics book, §10.3.2). Reading an exponent off data is harder, because data never reach `t → 0`.

**Example 7.3** (the effective exponent of Yang's magnetization). The **effective exponent** `β_eff = d ln M/d ln(−t)` is the local slope on a log–log plot. The program computes it analytically and by finite differences of `onsager_magnetization`, then fits `log_log_slope` over `−t = 10⁻⁸ … 10⁻⁶`:

```text
--- Example 7.3: The effective exponent of Yang's magnetization
   -t        d ln M/d ln(-t)   (finite difference)
  1e-01     0.1018114         0.1018114
  1e-02     0.1227374         0.1227374
  1e-04     0.1249774         0.1249774
  1e-06     0.1249998         0.1249997
log_log_slope over -t = 1e-8..1e-6: beta = 0.12500
```

At `−t = 0.1` the local slope is 18.5% below 1/8 and reaches it only as `t → 0`. The drift is a **correction to scaling**, `M = A(−t)^β(1 + b(−t) + …)` with non-universal `b`. A fit too far from `T_c` returns something between the exponent and nonsense; experiments must include correction terms, and finite lattices cannot reach very small `|t|` (the computational-physics book, §10.3.3).

#### The Scaling Hypothesis

Widom's **scaling hypothesis** is that the singular free energy per spin is a generalized homogeneous function,

    f_s(t, h) = |t|^{2−α} Φ_±(h/|t|^Δ),

with `Φ₊` above and `Φ₋` below `T_c`. Near the critical point the free energy has no scale of its own: zooming `t` by `b` looks the same if `h` is zoomed by `b^Δ` and `f` by `b^{2−α}`, like a coastline at two magnifications. `2 − α` gives `C ∝ |t|^{−α}`; the **gap exponent** `Δ` is new. Differentiating at `h → 0`,

    m = −∂f_s/∂h ∝ |t|^{2−α−Δ}      ⟹   β = 2 − α − Δ,
    χ = −∂²f_s/∂h² ∝ |t|^{2−α−2Δ}   ⟹   −γ = 2 − α − 2Δ.

Subtracting gives `Δ = β + γ`, and then **Rushbrooke's relation** `α + 2β + γ = 2`. At `t = 0` and finite `h`, `m = −|t|^{2−α−Δ} Φ'(h/|t|^Δ)` cannot depend on `t`, so `Φ'(x) ∝ x^{β/Δ}` at large `x` and `m ∝ h^{β/Δ}`: `δ = Δ/β`, which is **Widom's relation**

    γ = β(δ − 1).

Rushbrooke first proved his relation as an inequality from thermodynamic stability; the hypothesis makes it an equality, and [§7.3.3](#733-fixed-points-and-universality) explains why the hypothesis holds.

**Example 7.4** (three exponent sets and the relations between them). For three dimensions the program takes only `ν = 0.6301` and `η = 0.0364` (Pelissetto and Vicari 2002) and derives `γ = ν(2 − η)`, `α = 2 − 3ν`, `β = (2 − α − γ)/2` and `δ = (d + 2 − η)/(d − 2 + η)`, with the relations of this section and the next:

```text
--- Example 7.4: Three exponent sets and the relations between them
               alpha    beta     gamma    delta    nu       eta    | a+2b+g  b(delta-1)  dnu   nu(2-eta)
mean field     0.0000   0.5000   1.0000   3.0000   0.5000  0.0000 | 2.0000   1.0000   2.0000  1.0000
2D Ising       0.0000   0.1250   1.7500  15.0000   1.0000  0.2500 | 2.0000   1.7500   2.0000  1.7500
3D Ising       0.1097   0.3265   1.2373   4.7893   0.6301  0.0364 | 2.0000   1.2373   1.8903  1.2373
```

Every row satisfies all four relations; for the three-dimensional row by construction, and the test is that its derived `γ`, `β`, `α`, `δ` agree with the directly measured values the same review quotes, 1.2372, 0.3265, 0.110 and 4.789. Mean field needs `d = 4` for hyperscaling ([§7.2.3](07-critical-phenomena.md#723-where-mean-field-fails)).

#### Correlations: Fisher's Relation and Hyperscaling

Differentiating `m = ⟨s₀⟩` with respect to `h` brings down `Σ_r s_r/T`, so

    χ = (1/T) Σ_r [⟨s₀s_r⟩ − ⟨s₀⟩⟨s_r⟩] = (1/T) Σ_r G(r),

the **fluctuation–response relation**: the susceptibility is the integral of the connected correlation, as `W''[J]` is the connected two-point function in [§3.2.2](03-generating-functional.md#322-cumulants-and-the-free-energy). With the scaling form `G(r) = r^{−(d−2+η)} g(r/ξ)` and `r = ξx`,

    χ ∝ ∫ dᵈr r^{−(d−2+η)} g(r/ξ) = ξ^{2−η} ∫ dᵈx x^{−(d−2+η)} g(x),

so `γ = ν(2 − η)`, **Fisher's relation**. Second, at criticality the only length is `ξ`, so the system is like independent blocks of volume `ξᵈ`, each with free energy of order `k_BT`. Then `f_s ∝ ξ^{−d} ∝ |t|^{dν}`, which is **hyperscaling** (Josephson's relation),

    2 − α = dν.

It is the only relation containing `d`, and the only one that can fail: it assumes `ξ` is the *only* length, which above four dimensions is false. The four relations leave two independent exponents, conventionally `ν` and `η`, which [§7.4](#74-universality-and-the-ε-expansion) computes.

**Example 7.5** (Fisher's relation from the correlation function). With `η = 1/4`, `d = 2` and `G = r^{−(d−2+η)} e^{−r/ξ}`, `χ = ∫d²r G = S_d Γ(2 − η) ξ^{2−η}` (`S_d` the area of the unit sphere). The program integrates numerically and fits `ln χ` against `ln ξ`:

```text
--- Example 7.5: Fisher's relation from the correlation function
  xi       chi = int d^2r G (quadrature)   closed form S_d Gamma(2-eta) xi^(2-eta)
      10   3.24731880e+02                  3.24731880e+02
     100   1.82610156e+04                  1.82610156e+04
    1000   1.02689237e+06                  1.02689237e+06
log_log_slope of chi against xi: 1.750000 = 2 - eta = gamma/nu = 7/4
```

The slope is `2 − η = 7/4 = γ/ν` for the two-dimensional model. The shape of `g` changes the prefactor `Γ(2 − η)`, not the exponent.

#### Exercises

**Exercise 7.4.** Check `α + 2β + γ = 2` and `2 − α = dν` for mean field at `d = 4` and for the two-dimensional Ising model.

<details><summary>Answer</summary>

Mean field: `0 + 1 + 1 = 2` and `2 = 4 × ½`. Two-dimensional Ising: `0 + ¼ + 7/4 = 2` and `2 = 2 × 1`.

</details>

**Exercise 7.5.** Find `δ` for the two-dimensional Ising model from Widom's relation, and from `δ = (d + 2 − η)/(d − 2 + η)`. Derive the second formula.

<details><summary>Answer</summary>

Widom: `δ = 1 + γ/β = 1 + 14 = 15`. Rushbrooke and hyperscaling give `2β + γ = dν`, so with Fisher `β = ν(d − 2 + η)/2` and `Δ = β + γ = ν(d + 2 − η)/2`; then `δ = Δ/β = (d + 2 − η)/(d − 2 + η) = 3.75/0.25 = 15`.

</details>

**Exercise 7.6.** At the two-dimensional critical point, by what factor does the spin correlation drop between distance 1 and distance 100? Compare with exponential decay at `ξ = 10`.

<details><summary>Answer</summary>

`G ∝ r^{−1/4}`, so `100^{−1/4} = 0.3162`. At `ξ = 10` the factor `e^{−9.9} ≈ 5 × 10⁻⁵` alone would kill the correlation. At `T_c` nothing switches correlations off.

</details>

## 7.2 Mean-Field Theory and Its Failure

Mean-field theory replaces the fluctuating neighbours of a spin by their average. It predicts a transition with the right qualitative features, and below four dimensions its exponents are wrong. Seeing exactly why is the first step toward the renormalization group.

### 7.2.1 The Curie–Weiss Equation

We derive the self-consistency equation for `m` and read off `β`, `γ` and `δ`.

#### The Self-Consistent Field

Write each spin as its average plus a fluctuation, `sᵢ = m + δsᵢ`. Then

    sᵢsⱼ = m² + m(δsᵢ + δsⱼ) + δsᵢδsⱼ = −m² + m(sᵢ + sⱼ) + δsᵢδsⱼ.

**Mean-field theory** drops `δsᵢδsⱼ`, the product of two fluctuations. Summing over the `Nz/2` bonds,

    H_MF = NzJm²/2 − (zJm + h) Σᵢ sᵢ.

The spins are now independent, each in an effective field `zJm + h`, the external field plus the average pull of its neighbours. A single spin in that field has `⟨s⟩ = tanh((zJm + h)/T)`, and consistency demands that this be the `m` we assumed:

    m = tanh((zJm + h)/T).

This **Curie–Weiss equation** is a fixed-point condition, like a crowd in which each person does what they believe the average person does. At `h = 0` the curve `tanh(zJm/T)` has slope `zJ/T` at the origin and bends below its tangent. For `zJ/T < 1` it meets the line `y = m` only at 0; for `zJ/T > 1` it starts above the line and must cross it again at `±m₀`. The transition is at `T_c^MF = zJ`, 4 on the square lattice. The module's `curie_weiss_magnetization` finds the root by

```python
f = lambda m: m - np.tanh((z * J * m + h) / tt)
if h == 0.0 and tt >= z * J:
    return 0.0
lo = 1e-300 if h == 0.0 else -1.0
return optimize.brentq(f, lo, 1.0, xtol=1e-15, rtol=2e-15, maxiter=500)
```

The lower bracket `1e-300` excludes the root `m = 0`, which below `T_c` is a maximum of the free energy ([§7.2.2](07-critical-phenomena.md#722-landau-theory-and-the-gaussian-fixed-point)).

**Example 7.6** (solving the Curie–Weiss equation). Independently, iterate `m → tanh(4m/T)` from `m = 1`; below `T_c` its slope at the nonzero root is less than 1, so it converges there:

```text
--- Example 7.6: Solving the Curie-Weiss equation
   T     curie_weiss_magnetization   fixed-point iteration   m = tanh(4m/T)?
  1.0   0.9993256730                0.9993256730            0.0e+00
  2.0   0.9575040241                0.9575040241            0.0e+00
  3.0   0.7755163139                0.7755163139            0.0e+00
  3.9   0.2711108609                0.2711108609            0.0e+00
  just above: m(4.001) = 0, just below: m(3.999) = 0.027383
```

The methods agree to ten digits. Order appears sharply at `T = 4`: 0.025% below it, `m` is already 0.027.

#### The Order Parameter and β = ½

Near `T_c`, expand `tanh x = x − x³/3`. With `x = T_c m/T` at `h = 0`,

    m = (T_c/T) m − (T_c/T)³ m³/3   ⟹   m² = 3 (T_c − T) T²/T_c³ ≈ 3(−t),

so **β = ½**. The square root is generic for a free energy analytic in `m`: a quadratic term changing sign, balanced by a positive quartic one, puts the minimum at `m² ∝ −t`.

**Example 7.7** (the mean-field exponent β):

```text
--- Example 7.7: The mean-field exponent beta
beta from m(t), -t = 1e-6..1e-4: 0.49999
m/sqrt(3(-t)) at -t = 1e-6: 1.00000;  exact m^2 = 3(T_c - T)T^2/T_c^3 gives 1.00000
at T = 3.6 (-t = 0.1): m = 0.525430, leading form sqrt(3 * 0.1) = 0.547723
```

The fit gives 0.49999 and the amplitude is 1 to five digits. Ten per cent below `T_c` the leading form is off by 4%, the mean-field version of the corrections to scaling of Example 7.3.

#### Response: γ = 1 and δ = 3

Above `T_c`, linearizing gives `m = (zJm + h)/T`, so `χ = 1/(T − T_c)`: the **Curie–Weiss law**, `γ = 1`. Below `T_c`, differentiating the full equation in `h` gives

    χ = (1 − m²)/(T − zJ(1 − m²)) ≈ 1/(2(T_c − T)),

using `m² ≈ 3(−t)`. The exponent is the same on both sides, and the **amplitude ratio** `χ₊/χ₋` at equal `|t|` is 2: in the ordered phase the field must fight the stiffness of existing order.

**Example 7.8** (the mean-field susceptibility on both sides of `T_c`). The program applies `h = 10⁻⁹`:

```text
--- Example 7.8: The mean-field susceptibility on both sides of T_c
   T       chi = dm/dh (h = 1e-9)   (1-m^2)/(T - 4(1-m^2))   chi |T - T_c|
  3.900          4.775659                 4.775659          0.47757
  3.999        499.761316               499.775006          0.49976
  4.001        999.999998              1000.000000          1.00000
  4.100         10.000000                10.000000          1.00000
gamma from chi(T - T_c), 1e-3..1e-1: 1.00000; chi(T = 4.1) = 10.00000
```

`χ|T − T_c|` tends to 1 above and ½ below, the fitted `γ` is 1, and `χ(4.1) = 10 = 1/(T − zJ)`. The small discrepancy at `T = 3.999` is the nonlinear response to the finite field, which grows as `χ` diverges.

At `T = T_c`, `m = tanh(m + h/T_c)`. With `x = m + h/T_c`, `m = x − x³/3`, so `h/T_c = x³/3 ≈ m³/3` and

    m = (3h/T_c)^{1/3},     δ = 3.

**Example 7.9** (the critical isotherm). The module returns the root with the sign of `h`:

```text
--- Example 7.9: The critical isotherm
   h        m(T_c, h)        (3h/T_c)^(1/3)
  1e-09   9.08560146e-04   9.08560296e-04
  1e-08   1.95743232e-03   1.95743382e-03
  1e-07   4.21714833e-03   4.21716333e-03
  1e-06   9.08545297e-03   9.08560296e-03
slope 1/delta = 0.33333, so delta = 3.0000
```

The slope is `1/δ = 1/3`, and the amplitude agrees up to `O(h^{2/3})` corrections. Widom's relation holds: `γ = β(δ − 1) = ½ × 2 = 1`.

#### Exercises

**Exercise 7.7.** Derive `χ₊/χ₋ = 2` from the expansion `m = (T_c/T)(m + h/T_c) − (T_c/T)³(m + h/T_c)³/3`.

<details><summary>Answer</summary>

Differentiate at `h = 0` to leading order: `χ = (T_c/T)(χ + 1/T_c) − (T_c/T)³m²(χ + 1/T_c)`. Above `T_c`, `m = 0`: `χ(1 − T_c/T) = 1/T`, so `χ₊ = 1/(T − T_c)`. Below, `m² ≈ 3(−t)` and `T_c/T ≈ 1 − t`: `χ(t − 3t) ≈ 1/T_c`, so `χ₋ = 1/(2(T_c − T))`.

</details>

**Exercise 7.8.** Show that `m = tanh(zJm/T)` has no nonzero root for `T ≥ zJ`, and that `dm/dT` is infinite as `T → T_c⁻`.

<details><summary>Answer</summary>

For `m > 0`, `tanh y < y`, so `tanh(zJm/T) < zJm/T ≤ m` when `T ≥ zJ`. Below `T_c`, `m ∝ (T_c − T)^{1/2}`, whose derivative diverges at `T_c`: `m` leaves zero vertically, as any `β < 1` requires.

</details>

**Exercise 7.9.** Compare mean field and Yang on the square lattice at `T = 2`, and at 1% below each theory's own `T_c`. What does the second comparison show?

<details><summary>Answer</summary>

At `T = 2`: 0.9575 against 0.9113, close because both are near saturation. At `0.99 T_c`: mean field `m(3.96) = 0.1725 ≈ √0.03`, Yang `M(0.99 × 2.2692) = 0.6859`. The exponent decides the shape near `T_c`: `0.01^{1/8} = 0.56` is not small, `0.01^{1/2} = 0.1` is.

</details>

### 7.2.2 Landau Theory and the Gaussian Fixed Point

The Curie–Weiss solution minimizes a free energy. Expanded in `m` it is Landau's theory, and with gradients it is the classical action of Euclidean `φ⁴` theory.

#### The Landau Free Energy

`H_MF` factorizes, `Z_MF = e^{−NzJm²/(2T)} [2 cosh((zJm + h)/T)]^N`, so the free energy per spin at trial magnetization `m` is

    f(m) = zJm²/2 − T ln[2 cosh((zJm + h)/T)],

and `∂f/∂m = 0` is the Curie–Weiss equation. (By the Bogoliubov inequality `f(m)` bounds the true free energy from above, so minimizing it is variational.) With `ln cosh y = y²/2 − y⁴/12 + y⁶/45 − …`, at `h = 0`,

    f(m) = −T ln 2 + a m² + b m⁴ + O(m⁶),    a = (zJ/2)(1 − zJ/T),    b = (zJ)⁴/(12T³).

`a` changes sign at `T_c`; `b` stays positive. The landscape deforms from a bowl into a double well with minima at `m² = −a/(2b)`, the potential with the spontaneously broken `φ → −φ` of the quantum field theory book, §12.1.1. Landau's insight was that this form does not depend on Ising details: for any system with an up–down symmetry whose free energy is *analytic* in `m` and `T`, it must begin `a(T)m² + bm⁴ − hm` with `a ∝ t`. All the mean-field exponents follow: `β = ½` from the minimum, `γ = 1` from `χ⁻¹ = 2a`, `δ = 3` from `h = 4bm³` at `a = 0`, and `α = 0` with a jump (Exercise 7.12). That is a universality, but the wrong one: fluctuations make the true free energy non-analytic at `T_c`.

**Example 7.10** (Landau coefficients of the mean-field free energy). At `T = 3.8` the program minimizes `f(m)` and checks that `f(m) − f(0) − am² − bm⁴` is the next term, `−T(zm/T)⁶/45`:

```text
--- Example 7.10: Landau coefficients of the mean-field free energy
T = 3.8: minimum of f(m) at m = 0.37948519; Curie-Weiss root 0.37948521
Landau form: f = -T ln2 + a m^2 + b m^4 with a = (z/2)(1 - z/T) = -0.10526316, b = z^4/(12T^3) = 0.38878359
   m       f(m) - f(0)       a m^2 + b m^4     difference / m^6   -T(zm/T)^6/45 / m^6
  0.02   -4.2043065134e-05   -4.2043057783e-05   -0.11486          -0.11488
  0.10   -1.0138677106e-03   -1.0137532196e-03   -0.11449          -0.11488
Landau minimum sqrt(-a/2b) = 0.367933 = sqrt(3(T_c - T)T^2/T_c^3) = 0.367933
```

The minimizer is the Curie–Weiss root, and the remainder over `m⁶` approaches −0.11488. The quartic minimum, 0.3679, is 3% below the true 0.3795 because `−t = 0.05` is not yet small.

#### Ornstein–Zernike Correlations

To describe correlations, let the order parameter vary and pay for gradients. The **Landau–Ginzburg** free energy

    F[φ] = ∫ dᵈx [ ½(∂φ)² + ½ r φ² + (u/4!) φ⁴ − hφ ],    r ∝ t,

is the Euclidean `φ⁴` action of [Chapter 2](02-euclidean-lattice.md), the continuum limit of the soft-spin action of [§7.1.1](07-critical-phenomena.md#711-the-ising-model-as-a-lattice-field-theory). Above `T_c`, Gaussian fluctuations about `φ = 0` have the free propagator

    G(k) = 1/(k² + ξ⁻²),    ξ⁻² = r ∝ t,

the **Ornstein–Zernike** form. In position space `G(r) = (2π)^{−d/2} (ξr)^{1−d/2} K_{d/2−1}(r/ξ)`, with `K_ν` a modified Bessel function; in three dimensions `G = e^{−r/ξ}/(4πr)`. So `ξ ∝ t^{−1/2}`, **ν = ½**, and at the critical point (`r = 0`) the Coulomb law `G(x) ∝ |x|^{−(d−2)}` gives **η = 0**. Below `T_c` the curvature at the minimum `φ₀² = −6r/u` is `r + uφ₀²/2 = −2r`, so `ξ` is shorter by `√2` at equal `|t|`.

**Example 7.11** (Ornstein–Zernike decay of the 3D lattice propagator). The module's `lattice_propagator_fourier` evaluates `G(x) = V⁻¹ Σ_p e^{ip·x}/(m² + Σ_μ 4 sin²(p_μ/2))` by FFT; the program looks along an axis of a `128³` lattice with `m = 0.2`:

```text
--- Example 7.11: Ornstein-Zernike decay of the 3D lattice propagator
m = 0.2, 128^3 periodic lattice; lattice decay rate 2 arcsinh(m/2) = 0.199668
   r     G(r,0,0)        4 pi r G e^(mhat r)   local rate ln[r G(r)/((r+1) G(r+1))]
    4   9.281188e-03    1.03689              0.21208
    8   2.035651e-03    1.01093              0.20141
   16   2.046722e-04    1.00421              0.19998
   24   2.757623e-05    1.00256              0.19979
```

The prefactor `4πr G e^{m̂r}` tends to 1 and the decay rate to `m̂ = 2 arcsinh(m/2)`, so `G → e^{−r/ξ}/(4πr)` with `ξ = 1/m̂ = 5.008`. The decay rate is the lattice mass of [§2.3.3](02-euclidean-lattice.md#233-where-it-fails-the-lattice-mass-is-not-the-bare-mass), not the bare `m`.

#### Mean Field as the Gaussian Fixed Point

In field-theory language mean field is the **saddle point** of the path integral, the tree level of the loop expansion of [§3.4.1](03-generating-functional.md#341-loops-count-powers-of-ħ), where `Γ[φ] = S[φ] + O(ħ)`. The Landau free energy is the classical potential and Ornstein–Zernike the tree propagator. Gaussian fluctuations change amplitudes, not exponents. The exponents are **engineering dimensions**: `[φ] = (d − 2)/2` and `[r] = 2`, so `ξ = r^{−1/2}` and `G(x) ∝ |x|^{−(d−2)}`. In the language of [§6.4.1](06-renormalization-group.md#641-fixed-points-and-their-linearization) these are the scaling dimensions at the **Gaussian fixed point** `r = u = 0`: `y_t = [r] = 2` gives `ν = 1/y_t = ½`, and `η = 0`. Mean field is right exactly when that fixed point controls the critical behaviour, which the dimension of `u` decides.

**Example 7.12** (scaling dimensions at the Gaussian fixed point). `operator_coupling_dimension(n, k, d)` returns `d − n(d − 2)/2 − k` for the coupling of `∂ᵏφⁿ`:

```text
--- Example 7.12: Scaling dimensions at the Gaussian fixed point
  d   [r] (phi^2)   [u] (phi^4)   phi^4 is     [phi] = (d-2)/2
  2    2.0            2.0         relevant     0.0
  3    2.0            1.0         relevant     0.5
  4    2.0            0.0         marginal     1.0
  5    2.0           -1.0         irrelevant   1.5
  6    2.0           -2.0         irrelevant   2.0
Gaussian exponents: y_t = 2 -> nu = 1/2; eta = 0 for every d
```

`[r] = 2` in every `d`, so mean field gives `ν = ½` everywhere. `[u] = 4 − d`: below four dimensions an infinitesimal `u` grows toward long distances, the Gaussian point is unstable, and another fixed point sets the exponents. Above four, `u` dies away and the Gaussian exponents are exact.

#### Exercises

**Exercise 7.10.** Derive `a` and `b`, and show that `m² = −a/(2b)` equals `3(T_c − T)T²/T_c³`.

<details><summary>Answer</summary>

With `y = zJm/T`, `−T ln 2cosh y = −T ln 2 − (zJ)²m²/(2T) + (zJ)⁴m⁴/(12T³) + …`; adding `zJm²/2` gives `a`. Then `−a/(2b) = (zJ/2)(zJ/T − 1) · 6T³/(zJ)⁴ = 3T²(zJ − T)/(zJ)³`.

</details>

**Exercise 7.11.** Show that the three-dimensional Fourier transform of `1/(k² + m²)` is `e^{−mr}/(4πr)`.

<details><summary>Answer</summary>

The angular integral gives `(1/(2π²r)) ∫₀^∞ k sin(kr)/(k² + m²) dk`. Write it as `(1/(4π²r)) Im ∫_{−∞}^{∞} k e^{ikr}/(k² + m²) dk` and close in the upper half plane around `k = im`: the integral is `iπe^{−mr}`, giving `e^{−mr}/(4πr)`. The program checks the Bessel form against it at `d = 3`.

</details>

**Exercise 7.12.** With `u = −(zJ/2)m²` per spin at `h = 0`, show that the mean-field specific heat jumps from 0 above `T_c` to `3/2` below it.

<details><summary>Answer</summary>

Above, `m = 0` and `C = 0`. Below, `m² ≈ 3(T_c − T)/T_c` and `zJ = T_c`, so `u ≈ −(3/2)(T_c − T)` and `C = du/dT = 3/2`. The program finds 1.4999 by differencing the module's root. The Landau minimum `−a²/(4b)` with `a ≈ (T − T_c)/2`, `b ≈ T_c/12` gives the same.

</details>

### 7.2.3 Where Mean Field Fails

Mean field drops `δsᵢδsⱼ`. We now estimate when that matters, and find that below four dimensions it always does, close enough to `T_c`.

#### The Ginzburg Criterion

Mean field is consistent if the fluctuation of the order parameter is small compared with the order parameter, both taken over a correlation volume `V = ξᵈ`, the size of the regions that move together:

    ⟨(δm̄)²⟩ = V⁻² ∫_V ∫_V dᵈx dᵈy G(x − y) ≈ V⁻¹ ∫_{|r|<ξ} dᵈr G(r).

With `G(r) = ξ^{2−d} g(r/ξ)` and `r = ξx`, the integral is `ξ²` times a number, so `⟨(δm̄)²⟩ ∝ ξ^{2−d}`, while `m² ∝ |t| ∝ ξ⁻²`. The **Ginzburg ratio**

    R = ⟨(δm̄)²⟩/m² ∝ ξ^{4−d} ∝ |t|^{(d−4)/2}

vanishes as `t → 0` for `d > 4` and diverges for `d < 4`: however good mean field is far from `T_c`, inside a **Ginzburg temperature** `t_G` fluctuations dominate. The exponent is universal; `t_G` is not. In a conventional superconductor, rigid over hundreds of nanometres, `t_G` is unmeasurably small and Ginzburg–Landau mean field works; in a magnet or fluid it is of order 1.

**Example 7.13** (the Ginzburg criterion: fluctuations against order). With unit gradient coefficient, `ξ = (−t)^{−1/2}` and `m² = 3(−t)`, the program averages the `d`-dimensional Ornstein–Zernike propagator over a ball of radius `ξ`:

```text
--- Example 7.13: The Ginzburg criterion: fluctuations against order
  d   R(t) at -t = 1e-2, 1e-3, 1e-4           slope    (d-4)/2   int G d^dr (xi = 1)
  2   4.2239e+00  4.2239e+01  4.2239e+02    -1.000    -1.0     1.000000
  3   2.1028e-01  6.6495e-01  2.1028e+00    -0.500    -0.5     1.000000
  4   1.2671e-02  1.2671e-02  1.2671e-02     0.000     0.0     1.000000
  5   8.9679e-04  2.8359e-04  8.9679e-05     0.500     0.5     1.000000
d = 3: the ratio reaches 1 at -t_G = 4.42e-04
```

The slopes are `(d − 4)/2`, and the last column checks `∫dᵈr G = ξ² = χ`. In three dimensions `R` passes 1 at `−t_G = 4.4 × 10⁻⁴`; in two it is already 4 at `−t = 0.01`; in four it never changes.

#### Wrong Temperatures and Wrong Exponents

Mean field always puts `T_c` too high. A spin's neighbours are correlated with it, so the field it sees is partly an echo of its own value; treating that echo as external overcounts the tendency to order. In one dimension the failure is total. A domain wall costs `2J` and can sit at any of `N` places, so its free energy `2J − T ln N` is negative at any `T > 0`: walls proliferate and the chain never orders, with finite `ξ = −1/ln tanh K` ([§2.4.2](02-euclidean-lattice.md#242-partition-functions-and-the-ising-chain)).

**Example 7.14** (mean field in one and two dimensions):

```text
--- Example 7.14: Mean field in one and two dimensions
chain (z = 2): mean field predicts T_c = 2 and m(T = 1.5) = 0.775516
  exact: m = 0 at every T > 0; xi(T = 1.5) = 1.852056 lattice spacings
square lattice: T_c(mean field)/T_c(exact) = 1.7627; beta(mean field)/beta(exact) = 4
  at T = 2: mean field m = 0.9575, Yang M = 0.9113
```

Mean field claims 78% magnetization at `T = 1.5` on a chain whose correlations die within two spacings. On the square lattice `T_c` is 76% high and `β` four times too large. At `T = 2`, deep in the ordered phase, the two agree to about 5%, because fluctuations are rare there.

#### The Upper Critical Dimension

Mean-field exponents do not depend on `d`, so hyperscaling `2 − α = dν` can hold in only one dimension: `2 = d/2`, `d = 4`. This **upper critical dimension** `d_c = 4` is also where `u` is marginal (Example 7.12) and the Ginzburg ratio is constant (Example 7.13): three arguments, one number.

**Example 7.15** (hyperscaling with mean-field exponents):

```text
--- Example 7.15: Hyperscaling with mean-field exponents
  d   2 - alpha   d nu    holds?
  2   2.0         1.0     no
  3   2.0         1.5     no
  4   2.0         2.0     yes
  5   2.0         2.5     no
  6   2.0         3.0     no
```

Below four dimensions the mean-field `ν` is too small (the truth is 1 in two dimensions and 0.630 in three). Above four the mean-field exponents are right, a statement Aizenman (1981) began to prove rigorously for the Ising model, and hyperscaling fails. The blob argument of [§7.1.2](07-critical-phenomena.md#712-critical-exponents-and-scaling-relations) assumed `ξ` is the only length, but the ordered free energy `−a²/(4b)` depends on `u ∝ b`, which flows to zero: a *dangerously irrelevant* variable that sets a second scale. At `d = 4` mean field holds with logarithmic corrections, and Aizenman and Duminil-Copin (2021) proved the scaling limit Gaussian.

#### Exercises

**Exercise 7.13.** Why can a one-dimensional chain with short-range couplings not order at `T > 0`, and why does the argument fail in two dimensions?

<details><summary>Answer</summary>

In 1D a wall is one broken bond, energy `2J`, at any of `N` places: `ΔF = 2J − T ln N < 0` for large `N`. In 2D a wall around a domain of size `L` costs about `2JL`, and the number of such contours grows like `μ^L`, so `ΔF ≈ L(2J − T ln μ) > 0` at low `T`: large domains are suppressed and order survives (Peierls' argument).

</details>

**Exercise 7.14.** Mean field on the simple cubic lattice gives `T_c = 6J`. Compare with the Monte Carlo value `4.5115 J/k_B` (Pelissetto and Vicari 2002). Why is mean field better in 3D than in 2D?

<details><summary>Answer</summary>

The ratio is `6/4.5115 = 1.330`, against 1.763 in 2D. More neighbours average out the field each spin sees, and the Ginzburg ratio `∝ |t|^{(d−4)/2}` diverges more slowly at `d = 3`: the fluctuation region shrinks as `d` grows. The program confirms that `curie_weiss_magnetization(T, z=6)` orders just below 6.

</details>

**Exercise 7.15.** In the units of Example 7.13, find the three-dimensional `t_G`, and explain why it depends on the units while the exponent does not.

<details><summary>Answer</summary>

`R = 0.2103 (−t/10⁻²)^{−1/2}`, so `R = 1` at `−t_G = 10⁻² × 0.2103² = 4.42 × 10⁻⁴`. The prefactor depends on the gradient coefficient and `u`, set here to convenient values; a larger bare correlation length `ξ₀` lowers `t_G` like `ξ₀^{−2d/(4−d)} = ξ₀^{−6}` in three dimensions. The exponent comes from dimensional analysis alone.

</details>

## 7.3 Real-Space Renormalization

Kadanoff's idea was to coarse-grain the lattice itself: sum over some of the spins, and write the result as the same kind of model on a coarser lattice with new couplings. It is Wilson's RG of [§6.3.1](06-renormalization-group.md#631-integrating-out-a-momentum-shell) in position space, like reducing a photograph pixel block by pixel block and asking which features survive. In one dimension it is exact; in two it needs an approximation, which already shows how universality arises.

### 7.3.1 Exact Decimation of the Ising Chain

The chain is the one case where coarse-graining reproduces exactly the same model with a new coupling.

#### Summing Every Second Spin

In the zero-field chain `Z = Σ_{s} Π_i e^{K sᵢsᵢ₊₁}`, each even spin sits between neighbours `s₁` and `s₂`. Summing it out, **decimating** it, gives

    Σ_{s=±1} e^{Ks(s₁+s₂)} = 2 cosh(K(s₁ + s₂)),

which is `2 cosh 2K` for `s₁ = s₂` and 2 for `s₁ = −s₂`. Writing it as `A e^{K's₁s₂}` and matching both cases, `Ae^{K'} = 2 cosh 2K` and `Ae^{−K'} = 2`:

    e^{2K'} = cosh 2K,    A = 2√(cosh 2K),    tanh K' = tanh² K.

Decimating all even spins of an `N`-ring leaves an `N/2`-ring with coupling `K'`, `Z_N(K) = A^{N/2} Z_{N/2}(K')`, with nothing approximated. The module's `decimate_chain(K)` returns `(K', A)`.

**Example 7.16** (decimating an 8-spin ring). The program checks the identity for all `(s₁, s₂)`, then compares `Z₈(K)` from all 256 states (`ising_ring_partition_brute`), from the transfer matrix (`ising_ring_partition`, `(2 cosh K)^N + (2 sinh K)^N`) and from one decimation:

```text
--- Example 7.16: Decimating an 8-spin ring
K = 1: K' = 0.66250137, A = 2 sqrt(cosh 2K) = 3.87927606
  s1 s2   sum_s exp(K s (s1+s2))   A exp(K' s1 s2)
  +1 +1   7.5243913822             7.5243913822
  +1 -1   2.0000000000             2.0000000000
  -1 +1   2.0000000000             2.0000000000
  -1 -1   7.5243913822             7.5243913822
Z_8(K) by 256-state sum = 9160.438723, transfer matrix = 9160.438723, A^4 Z_4(K') = 9160.438723
```

Three routes, one number. The coarse chain is hotter: `K' = 0.6625 < 1`.

#### The Flow and the Correlation Length

In the chain `⟨s₀s_r⟩ = tanh^r K`, a bias compounded along `r` noisy links (the computational-physics book, §10.3.1), so `ξ = −1/ln tanh K`, the closed form of the transfer-matrix `ising_chain_correlation_length` of [§2.4.2](02-euclidean-lattice.md#242-partition-functions-and-the-ising-chain). Decimation preserves correlations exactly: spins `r` apart become `r/2` apart, and `tanh^r K = tanh^{r/2} K'`. In new lattice units the correlation length halves, `ξ(K') = ξ(K)/2`.

Every RG step with scale factor `b` (the `s` of [§6.3.1](06-renormalization-group.md#631-integrating-out-a-momentum-shell), where `b` is the one-loop coefficient) has `ξ → ξ/b`, so a **fixed point** `K* = R(K*)` has `ξ = 0` or `ξ = ∞`. For the chain, `tanh K* = tanh² K*` gives `K* = 0` (infinite temperature) and `K* = ∞` (zero temperature). Every finite `K` flows to 0: no finite-temperature transition, the RG version of the domain-wall argument of [§7.2.3](07-critical-phenomena.md#723-where-mean-field-fails).

**Example 7.17** (the flow of the chain and its correlation length). From `K = 1`, with `ξ` from the closed form and from the transfer-matrix eigenvalues:

```text
--- Example 7.17: The flow of the chain and its correlation length
  step   K          xi = -1/ln tanh K   xi (transfer matrix)   xi_n / xi_{n-1}
  0      1.000000   3.67186093          3.67186093
  1      0.662501   1.83593047          1.83593047             0.500000
  2      0.350061   0.91796523          0.91796523             0.500000
  3      0.113672   0.45898262          0.45898262             0.500000
  4      0.012812   0.22949131          0.22949131             0.500000
  5      0.000164   0.11474565          0.11474565             0.500000
strong coupling: K = 10 -> K' = 9.653426 = K - ln2/2 = 9.653426
```

The ratio is 0.5 at every step, and five steps leave nearly free spins. Near `K = ∞` the flow is slow, `K' ≈ K − ½ ln 2`: the zero-temperature fixed point is only marginally unstable, which is why `ξ ≈ ½e^{2K}` grows exponentially rather than as a power as `T → 0`.

#### The Free Energy from the Flow

The constant `A` carries the free energy of the spins summed out. With `g(K) = lim (1/N) ln Z_N`, the recursion reads

    g(K) = ½ ln A(K) + ½ g(K'),

so `g(K) = Σ_{n=0}^{M−1} 2^{−(n+1)} ln A(K_n) + 2^{−M} g(K_M)`, and `g(K_M) → ln 2` as `K_M → 0`. Each step books the free energy of half the remaining degrees of freedom, as Wilson's momentum-shell RG books a field-independent constant for each shell it integrates out.

**Example 7.18** (the free energy from the flow). From `K = 1`, against the exact `ln(2 cosh K)`:

```text
--- Example 7.18: The free energy from the flow
  terms   sum_n 2^-(n+1) ln A(K_n) + 2^-N ln 2
    1     1.024397867399
    2     1.111913152136
    4     1.126922881945
    8     1.126928011043
   40     1.126928011043
exact ln(2 cosh K) at K = 1: 1.126928011043
```

Eight steps give twelve digits, because the flow reaches `K ≈ 0` quickly and the remainder falls like `2^{−M} K_M²`.

#### Exercises

**Exercise 7.16.** A chain at `K = 2` has what correlation length? How many exact decimations bring `ξ` below one lattice spacing?

<details><summary>Answer</summary>

`ξ = −1/ln tanh 2 = 27.296`. Each step halves it, so `⌈log₂ 27.3⌉ = 5` decimations: `27.3 → 13.6 → 6.8 → 3.4 → 1.7 → 0.85`.

</details>

**Exercise 7.17.** Show that `K' = ½ ln cosh 2K` implies `tanh K' = tanh² K`, and that `K' < K` for `0 < K < ∞`.

<details><summary>Answer</summary>

`tanh K' = (e^{2K'} − 1)/(e^{2K'} + 1) = (cosh 2K − 1)/(cosh 2K + 1) = sinh² K/cosh² K`. Since `0 < tanh K < 1`, `tanh² K < tanh K`, so `K' < K`.

</details>

**Exercise 7.18.** Decimate two of every three spins (`b = 3`). Show that `tanh K' = tanh³ K` and that `ξ` shrinks by 3. Evaluate `K'` for `K = 1`.

<details><summary>Answer</summary>

Write each bond as `cosh K (1 + tanh K sᵢsⱼ)`; summing the two interior spins kills every term except `1 + tanh³K s₁s₂`. So `tanh K' = tanh³ K = 0.4417`, `K' = 0.474396`, and `ξ(K') = −1/(3 ln tanh K) = ξ(K)/3`.

</details>

**Exercise 7.19.** Show that `g(K) = ln(2 cosh K)` satisfies `g(K) = ½ ln A(K) + ½ g(K')`.

<details><summary>Answer</summary>

The claim is `cosh² K' = cosh⁴ K/c` with `c = cosh 2K`. From `e^{2K'} = c`, `cosh² K' = (c + 2 + 1/c)/4 = (c + 1)²/(4c)`, and `cosh² K = (c + 1)/2` gives the same.

</details>

### 7.3.2 The Migdal–Kadanoff Approximation

In two dimensions decimation does not close on nearest-neighbour couplings. The Migdal–Kadanoff approximation forces it to, at a price.

#### Couplings Proliferate in Two Dimensions

Decimate the square lattice on a checkerboard. A removed spin with neighbours `s₁ … s₄` contributes `2 cosh(KS)`, `S = Σsᵢ`, which takes three distinct values for `|S| = 4, 2, 0`, so it needs three parameters:

    2 cosh(KS) = exp[c + g Σ_{i<j} sᵢsⱼ + q s₁s₂s₃s₄].

The pair sum `(S² − 4)/2` is 6, 0, −2 and the four-spin product 1, −1, 1 for `|S| = 4, 2, 0`, so

    ln 2cosh 4K = c + 6g + q,    ln 2cosh 2K = c − q,    ln 2 = c − 2g + q,

with solution `g = ⅛ ln cosh 4K`, `q = ⅛ ln cosh 4K − ½ ln cosh 2K`, `c = ln 2 + ½ ln cosh 2K + ⅛ ln cosh 4K`. The remaining sites form a square lattice rotated by 45°, spacing `√2`. Adjacent corners border two removed sites and get a nearest-neighbour coupling `2g = ¼ ln cosh 4K`; diagonal corners get a next-nearest `g`; each square gets a four-spin `q`. The next step generates still more couplings: the flow lives in an infinite-dimensional space, as Wilson's RG generates every operator the symmetry allows ([§6.3.2](06-renormalization-group.md#632-relevant-irrelevant-and-marginal)).

**Example 7.19** (decimating one site of the square lattice). At `K = K_c` the program fits the three couplings to all 16 configurations by least squares:

```text
--- Example 7.19: Decimating one site of the square lattice
K = K_c = 0.4406868: fit of ln 2cosh(K(s1+s2+s3+s4)) over 16 states, max residual 1.3e-15
  constant   1.00376051   closed form ln2 + (1/2)ln cosh 2K + (1/8)ln cosh 4K = 1.00376051
  each pair  0.13732654   closed form (1/8) ln cosh 4K = 0.13732654
  four-spin  -0.03596026   closed form (1/8) ln cosh 4K - (1/2) ln cosh 2K = -0.03596026
  new nearest-neighbour coupling (two removed sites): 0.274653; next-nearest: 0.137327; four-spin: -0.035960
```

The residual is zero: for one site the three couplings are the complete answer. The next-nearest coupling is half the nearest, so a truncation to nearest neighbours discards a coupling half as large as the one it keeps.

#### Moving Bonds

Migdal and Kadanoff (Kadanoff 1976) keep one coupling by construction: **move bonds** until decimation is one-dimensional. For `b = 2`, shift the vertical bonds of every second column onto the neighbouring retained column, doubling them to `2K`; the emptied columns now sit on horizontal chains, and decimating them turns the horizontal bonds into `½ ln cosh 2K`. Repeat in the other direction: the horizontal bonds double to `ln cosh 2K`, and the vertical chains, whose bonds are `2K`, decimate to `½ ln cosh 4K`. One full step produces both orderings, one per direction:

    double, then decimate:  K' = ½ ln cosh 4K,
    decimate, then double:  K' = ln cosh 2K.

The usual simplification applies one map to both directions; `migdal_kadanoff_2d(K, bond_moving_first)` implements both. In `d` dimensions the doubling becomes `2^{d−1}`.

Bond moving costs nothing in an aligned state and matters little at high temperature; in between it is uncontrolled, with no small parameter. It is exact only on hierarchical ("diamond") lattices built for it. But the map has a nontrivial fixed point. For small `K`, `½ ln cosh 4K ≈ 4K² < K`: weak couplings die. For large `K`, `≈ 2K − ½ ln 2 > K`: strong couplings grow (in 1D it was `K − ½ ln 2`). In between a `K*` flows nowhere: the critical point.

**Example 7.20** (Migdal–Kadanoff fixed points). `rg_fixed_point_1d` finds `K*` by `brentq` and returns `ν = ln 2/ln R'(K*)` ([§7.3.3](07-critical-phenomena.md#733-fixed-points-and-universality)). As a check, the program iterates the inverse map `K = ¼ arccosh(e^{2K'})`, under which the repelling fixed point attracts:

```text
--- Example 7.20: Migdal-Kadanoff fixed points
bond moving first:  K* = 0.304689 (T_c = 3.2820), nu = 1.3383; inverse-map iteration 0.304689
decimating first:   K* = 0.609378 (T_c = 1.6410), nu = 1.3383
exact (Onsager):    K_c = 0.440687 (T_c = 2.2692), nu = 1
```

The two orderings put `T_c` at 3.28 and 1.64, either side of 2.27, with `ν = 1.34` against 1. Migdal–Kadanoff knows that the chain has no transition and the square lattice has one, which mean field does not, but it is not quantitative.

#### Duality of the Two Orderings

With `Dbl(K) = 2K` and `Dec(K) = ½ ln cosh 2K`, `R₁ = Dec ∘ Dbl` and `R₂ = Dbl ∘ Dec = Dbl ∘ R₁ ∘ Dbl⁻¹`. So `K₂* = 2K₁*`, and conjugate maps have the same slope at their fixed points: the same `ν`. More surprisingly, the Kramers–Wannier duality `D`, `tanh D(K) = e^{−2K}`, also conjugates them. With `sinh 2D(K) = 1/sinh 2K`, `cosh 2D(K) = coth 2K` and `tanh(ln y) = (y² − 1)/(y² + 1)`,

    tanh R₂(D(K)) = sinh² 2D/(cosh² 2D + 1) = 1/(cosh² 2K + sinh² 2K) = 1/cosh 4K = e^{−2R₁(K)},

so `D ∘ R₁ = R₂ ∘ D`, and `D` maps the fixed point of `R₁` to that of `R₂`. Hence `D(K*) = 2K*`, i.e. `tanh 2K* = e^{−2K*}`; with `x = e^{−2K*}` this is the cubic

    x³ + x² + x − 1 = 0.

`D` is decreasing and swaps `K*` and `2K*`, so its own fixed point, Onsager's self-dual `K_c`, lies between them. The bracketing is not luck.

**Example 7.21** (the two orderings are dual). The program solves the cubic, computes `R'(K*) = 2 tanh 4K* = 4x/(1 + x²)`, and checks `D ∘ R₁ = R₂ ∘ D`:

```text
--- Example 7.21: The two orderings are dual
real root of x^3 + x^2 + x - 1 = 0: x = 0.5436890127; K* = -ln(x)/2 = 0.3046889317
R'(K*) = 2 tanh 4K* = 4x/(1 + x^2) = 1.6785735; nu = ln2/ln R' = 1.3382658
decimate-first K* = 0.6093778634 = 2 K* = 0.6093778634; its dual 0.6093778634
  K      dual(R1(K))     R2(dual(K))
  0.20   0.9677183451    0.9677183451
  0.30   0.6216648852    0.6216648852
  0.44   0.3475462796    0.3475462796
  0.60   0.1819361027    0.1819361027
```

The fixed point and `ν` follow in closed form, and the conjugation holds to ten digits.

#### Exercises

**Exercise 7.20.** Solve the three matching equations for `g`, `q` and `c`.

<details><summary>Answer</summary>

First minus third: `ln cosh 4K = 8g`. The second gives `c = ln 2cosh 2K + q`; in the third, `0 = ln cosh 2K + 2q − 2g`, so `q = g − ½ ln cosh 2K`, and then `c = ln 2 + ½ ln cosh 2K + ⅛ ln cosh 4K`.

</details>

**Exercise 7.21.** Show that `R₂(K) = 2R₁(K/2)`, and deduce `K₂* = 2K₁*` and `R₂'(K₂*) = R₁'(K₁*)`.

<details><summary>Answer</summary>

`2R₁(K/2) = ln cosh 2K = R₂(K)`. Then `R₂(2K₁*) = 2R₁(K₁*) = 2K₁*`, and differentiating, `R₂'(K) = R₁'(K/2)`.

</details>

**Exercise 7.22.** In three dimensions Migdal–Kadanoff gives `K' = ½ ln cosh 8K` or `K' = 2 ln cosh 2K`. Find both `T_c` and `ν`, and compare with the simple-cubic `T_c = 4.5115` and `ν = 0.630`.

<details><summary>Answer</summary>

`T_c = 15.32` and 3.83, related by `K₂* = 4K₁*`, and `ν = 1.065` for both. The bracket is a factor of four wide and `ν` 70% too large: moving more bonds further makes the approximation worse as `d` grows, and no self-duality pins the bracket in 3D.

</details>

### 7.3.3 Fixed Points and Universality

The exponents come from the flow near its fixed point, and only from there. That is the mechanism of universality.

#### Linearizing at the Fixed Point

Near `K*`, one step gives `δK' = λ δK` with `λ = R'(K*)`. For `λ > 1` the deviation grows: `K` is **relevant**. After `n` steps `δK_n = λⁿ δK₀` while the lattice spacing has grown by `bⁿ`; the flow leaves the fixed point when `δK_n ~ 1`, after `n* = ln(1/δK₀)/ln λ` steps, where `ξ` is a few spacings. In original units

    ξ ≈ b^{n*} = δK₀^{−ln b/ln λ},    ν = ln b/ln λ = 1/y_t,    y_t = ln λ/ln b,

with `δK₀ ∝ t`. The RG eigenvalue `y_t` is the one of [§6.4.1](06-renormalization-group.md#641-fixed-points-and-their-linearization), where the flow was continuous, with rescaling factor `s = e^{ℓ}` (`ℓ = −Δt`). The scaling hypothesis follows too: near the fixed point `t → b^{y_t}t` and `h → b^{y_h}h`, while the free energy per site obeys `f_s(t, h) = b^{−d} f_s(b^{y_t}t, b^{y_h}h)`. Choosing `b = |t|^{−1/y_t}` gives Widom's form with `2 − α = d/y_t` and `Δ = y_h/y_t`. Hyperscaling is built in.

**Example 7.22** (deviations grow by `R'(K*)` per step). From `10⁻⁶` above the Migdal–Kadanoff fixed point:

```text
--- Example 7.22: Deviations grow by R'(K*) per step
  n   K_n (from K* + 1e-6)   delta_n          delta_n / delta_{n-1}
  1   0.3046906103           1.678575e-06     1.678575
  2   0.3046917493           2.817614e-06     1.678575
  3   0.3046936613           4.729582e-06     1.678577
  4   0.3046968707           7.938978e-06     1.678579
  5   0.3047022580           1.332623e-05     1.678583
  6   0.3047113010           2.236927e-05     1.678589
```

The ratio is `R'(K*) = 2^{1/ν}`, drifting only as `δK` grows and curvature enters. Linearization is exact as `δK → 0`, the limit in which exponents are defined.

#### A Two-Coupling Flow and Its Critical Line

Universality needs more than one coupling. Maris and Kadanoff (1978) kept the next-nearest coupling `L` of Example 7.19 and expanded to second order: `¼ ln cosh 4K ≈ 2K²`, `⅛ ln cosh 4K ≈ K²`, and an old next-nearest bond, along the diagonal of an old plaquette, already joins two new nearest neighbours, adding `L`. Dropping the four-spin term and what `L` itself generates, with `b = √2`,

    K' = 2K² + L,    L' = K².

The fixed point solves `K = 3K²`: `(K*, L*) = (1/3, 1/9)`. The linearized map `M = [[4K*, 1], [2K*, 0]]` has eigenvalues `(2 ± √10)/3 = 1.7208` and `−0.3874`. One direction is relevant, with `ν = ln √2/ln 1.7208 = 0.6385`; the other is **irrelevant** (`|λ| < 1`). The points that flow *into* the fixed point form the **critical line**. A model with `L = 0` is critical where the line crosses the `K` axis, one with `L = 0.05` elsewhere; both flow into the same fixed point and leave it, if slightly off the line, along the same relevant direction. So `T_c` depends on the microscopic couplings and `ν` does not.

**Example 7.23** (a two-coupling flow and its critical line). For three `L₀` the program finds `K_c(L₀)` by bisection on the fate of the flow and follows the critical point:

```text
--- Example 7.23: A two-coupling flow and its critical line
fixed point (K*, L*) = (1/3, 1/9) -> (0.3333333333333333, 0.1111111111111111)
stability eigenvalues 1.720759, -0.387426  ((2 +- sqrt10)/3); nu = ln sqrt2 / ln lambda_1 = 0.6385
  L0     K_c(L0)     (K, L) after 4 steps        after 16 steps
  0.00   0.392092    (0.334774, 0.108626)       (0.333333, 0.111111)
  0.05   0.366964    (0.334129, 0.109740)       (0.333333, 0.111111)
  0.10   0.339723    (0.333479, 0.110861)       (0.333333, 0.111111)
T_c(L0 = 0) = 2.5504 against Onsager 2.2692
```

Three different critical couplings, one destination: after 16 steps all sit on `(1/3, 1/9)`. For `L₀ = 0`, `T_c = 2.55` is closer to Onsager than either Migdal–Kadanoff bracket, but `ν = 0.64` is far from 1: the truncation gets the structure right and the numbers wrong. A systematic method is the subject of [§7.4](#74-universality-and-the-ε-expansion).

#### Exercises

**Exercise 7.23.** Derive `ν = ln b/ln λ` from `ξ(K) = b ξ(R(K))`, assuming `ξ ∝ |K − K*|^{−ν}`.

<details><summary>Answer</summary>

`|δK|^{−ν} = b|λδK|^{−ν}`, so `bλ^{−ν} = 1`. For the chain, `R'(0) = 0`: no fixed point at finite `K` is unstable, so no exponent arises.

</details>

**Exercise 7.24.** Show that the critical line passes through `(1/3, 1/9)` with slope `dK_c/dL₀ = −1/λ₁` there.

<details><summary>Answer</summary>

The fixed point flows to itself. Near it the critical line has no component along the relevant direction, measured by the left eigenvector `vᵀM = λ₁vᵀ`; its second column gives `v_K = λ₁v_L`, so the line is `λ₁δK + δL = 0`, slope `−1/λ₁ = −0.5811`. The program finds `K_c(1/9) = 0.333333` and the same slope by bisection.

</details>

**Exercise 7.25.** Evaluate `y₂ = ln|λ₂|/ln b` for `λ₂ = −0.3874`, and relate it to the corrections to scaling of Example 7.3.

<details><summary>Answer</summary>

`y₂ = −2.736`. A deviation along the irrelevant direction shrinks by `|λ₂|` per step, to `|λ₂|⁴ = 0.0225` after four (alternating in sign). A microscopic model starts with such a deviation, so observables carry relative corrections `∝ |t|^{ων}` with `ω = −y₂`: the drift of Yang's effective exponent.

</details>

## 7.4 Universality and the ε-Expansion

Real-space RG shows the mechanism but not the numbers. Wilson and Fisher (1972) treated the dimension as a continuous parameter and expanded about four dimensions, where the Gaussian fixed point is marginal and a new fixed point appears at small coupling.

### 7.4.1 Exponents from the Wilson–Fisher Point

[§6.4.2](06-renormalization-group.md#642-the-wilsonfisher-point-and-universality) found the fixed point and its stability matrix. Here its eigenvalues become exponents.

#### ν from the Thermal Eigenvalue

In `d = 4 − ε`, Euclidean, with `r = m²/μ²` and `u = λμ^{−ε}`, the one-loop flow of [§6.4.2](06-renormalization-group.md#642-the-wilsonfisher-point-and-universality) is

    μ dr/dμ = (−2 + u/16π²) r,    μ du/dμ = −εu + 3u²/(16π²).

`−εu` is the engineering dimension `[u] = 4 − d` of Example 7.12, and `3u²/16π²` the one-loop β function of [§5.4.1](05-phi4-renormalization.md#541-the-β-function-from-the-bare-coupling). Their balance is the **Wilson–Fisher fixed point**

    (r*, u*) = (0, 16π²ε/3),

perturbative because `ε` is small. `r ∝ t` is the temperature, so `r* = 0` is the critical point. The stability matrix there is diagonal,

    M = diag(−2 + u*/16π², −ε + 6u*/16π²) = diag(−(2 − ε/3), +ε).

Flowing to the infrared lowers `μ`, so an eigenvalue `−y` is relevant with RG eigenvalue `y`: `r` is relevant with `y_t = 2 − ε/3`, and `u` irrelevant. As in [§7.3.3](07-critical-phenomena.md#733-fixed-points-and-universality), `ν = 1/y_t`:

    ν = 1/(2 − ε/3) = ½ + ε/12 + O(ε²).

The mass anomalous dimension `γ_m = u/16π²` makes the mass term less relevant than its engineering dimension 2, so `ξ` diverges faster than in mean field.

**Example 7.24** (ν from the thermal eigenvalue). `rg_stability_matrix` differentiates `phi4_beta_epsilon` numerically at `phi4_wilson_fisher_point(ε)`:

```text
--- Example 7.24: nu from the thermal eigenvalue
  eps    eigenvalues of M at (r*, u*)     1/y_t      1/2 + eps/12
  0.1    -1.966667, 0.100000              0.508475   0.508333
  1.0    -1.666667, 1.000000              0.600000   0.583333
d nu/d eps at eps = 1e-3 from the matrix: 0.08335 (1/12 = 0.08333)
```

At `ε = 1`, `1/y_t = 0.6` and the truncated series 0.5833. Both are right to `O(ε)`, and neither knows the `O(ε²)` term, to which two-loop terms of `β_r` contribute. The numerical slope `dν/dε → 1/12` checks the first-order coefficient independently.

#### η from the Anomalous Dimension

At a fixed point, `β(u*) = 0`, the Callan–Symanzik equation of [§6.1.1](06-renormalization-group.md#611-the-scale-nobody-chose) for `n = 2` reads `μ ∂Γ⁽²⁾/∂μ = 2γ* Γ⁽²⁾`, with `γ* = γ_φ(u*)`. Dimensional analysis gives `Γ⁽²⁾ = p² F(p/μ)`, and with `x = p/μ`, `μ∂/∂μ = −x d/dx`:

    −x F'(x) = 2γ* F(x)   ⟹   Γ⁽²⁾ ∝ p^{2−2γ*},   G(p) ∝ p^{−2+2γ*},

whose Fourier transform is `r^{−(d−2+2γ*)}`. So `η = 2γ_φ(u*)`. In `φ⁴` the one-loop self-energy is a momentum-independent tadpole, so `γ_φ` starts at two loops, `λ²/(12(16π²)²)` (`phi4_anomalous_dimension`). At `u*` it is `ε²/108`, and

    η = ε²/54,

small near four dimensions because it starts at second order.

**Example 7.25** (η from the two-loop anomalous dimension):

```text
--- Example 7.25: eta from the two-loop anomalous dimension
  eps    u*/(16 pi^2)   gamma_phi(u*)    2 gamma_phi     eps^2/54
  0.1    0.033333       0.00009259       0.00018519      0.00018519
  1.0    0.333333       0.00925926       0.01851852      0.01851852
```

At `ε = 1`, `γ_φ(u*) = 1/108` and `η = 1/54 = 0.018519`.

#### O(N) Exponents and Two Exact Checks

For `N` components with `(λ/4!)(φ·φ)²`, the β function becomes `(N + 8)λ²/(3·16π²)` (`phi4_beta_one_loop` with `n_components`), so `u* = 3·16π²ε/(N + 8)`, and `γ_m = (N + 2)u/(3·16π²)` gives `y_t = 2 − (N + 2)ε/(N + 8)`. To two loops (Wilson and Fisher 1972; Wilson and Kogut 1974),

    ν = ½ + (N+2)ε/(4(N+8)) + (N+2)(N²+23N+60)ε²/(8(N+8)³),
    η = (N+2)ε²/(2(N+8)²),

which for `N = 1` is `ν = ½ + ε/12 + 7ε²/162`. The module's `epsilon_expansion_exponents(eps, n_components, order)` returns `(ν, η)`. Two limits test it. As `N → ∞` the model becomes the exactly solvable spherical model, `ν = 1/(d − 2) = 1/(2 − ε) = ½ + ε/4 + ε²/8 + …` and `η = 0`; the coefficients do tend to `¼` and `⅛`. At `N = −2`, formally, every correction carries the factor `N + 2`, and to all orders the model has Gaussian exponents.

**Example 7.26** (O(N) exponents and two exact checks):

```text
--- Example 7.26: O(N) exponents and two exact checks
  N        nu (O(eps))  nu (O(eps^2))   eta
  -2       0.500000     0.500000        0.000000
  0        0.562500     0.591797        0.015625
  1        0.583333     0.626543        0.018519
  2        0.600000     0.655000        0.020000
  3        0.613636     0.678437        0.020661
  1000000  0.749999     0.874999        0.000000
N -> infinity: 1/(2 - eps) at eps = 1 is 1; its series to eps^2: 0.875
```

The `N = −2` row is Gaussian and the large-`N` row reproduces `1/(2 − ε)`, whose truncation at `ε²` gives 0.875 against the exact 1 at `ε = 1`: truncating at `ε = 1` is not innocent. `ν` grows with `N`: more components, more soft directions, stronger fluctuations.

#### Exercises

**Exercise 7.26.** Derive `ν = ½ + ε/12 + O(ε²)` from `y_t = 2 − u*/16π²`, and explain why `1/y_t = 0.6` at `ε = 1` is no better than 0.5833.

<details><summary>Answer</summary>

`ν = 1/(2 − ε/3) = ½(1 − ε/6)⁻¹ = ½ + ε/12 + ε²/72 + …`. The `ε²/72` is incomplete: two-loop terms in `β_r` and the shift of `u*` contribute at the same order, and the full coefficient is `7/162`, three times larger.

</details>

**Exercise 7.27.** For `N → ∞` at `d = 3`, compare the `O(ε²)` series with the exact `ν = 1`. What does it suggest about the series at `ε = 1`?

<details><summary>Answer</summary>

`½ + ¼ + ⅛ = 0.875`, 12.5% low, with each later term half the previous. Here the series converges (radius `ε = 2`), but slowly at `ε = 1`; for finite `N` it is only asymptotic (next section), and adding terms cannot make the truncation error small.

</details>

**Exercise 7.28.** From hyperscaling, Fisher and Rushbrooke, show that to first order `α = (4 − N)ε/(2(N + 8))` and `β = ½ − 3ε/(2(N + 8))`.

<details><summary>Answer</summary>

`α = 2 − (4 − ε)(½ + (N+2)ε/(4(N+8))) = ε/2 − (N+2)ε/(N+8) = (4 − N)ε/(2(N+8))`. With `η = O(ε²)`, `γ = 2ν = 1 + (N+2)ε/(2(N+8))`, so `α + γ − 1 = 3ε/(N+8)` and `β = (2 − α − γ)/2 = ½ − 3ε/(2(N+8))`. For `N > 4`, `α < 0`. The program checks both for `N = 1, 2, 3`.

</details>

### 7.4.2 Universality Classes and the Limits of the Expansion

The exponents depend on `d`, `N` and the symmetry, and on nothing else that is short-ranged. We compare with three dimensions and ask how far the expansion can be trusted.

#### ε = 1 Against Three Dimensions

**Example 7.27** (ε = 1 against the three-dimensional Ising model). Against Pelissetto and Vicari (2002):

```text
--- Example 7.27: epsilon = 1 against the three-dimensional Ising model
eps = 1, N = 1: nu = 0.583333 (O(eps)), 0.626543 (O(eps^2)); eta = 0.018519
3D Ising (Pelissetto-Vicari 2002): nu = 0.6301, eta = 0.0364
errors: nu -7.4% and -0.6%; eta / eta_3D = 0.509
```

At first order `ν` is 7% low; the `ε²` term brings it within 0.6% of 0.630. `η` is half its true value. For an expansion in a parameter equal to 1 this is remarkable.

Every system in three dimensions whose order parameter is one real number with an up–down symmetry and short-range forces flows to this `N = 1` fixed point: uniaxial magnets, the liquid–gas critical point (order parameter: density difference), binary alloys and liquid mixtures. They are different metals boiling alike. `N = 2` is the XY class, planar magnets and the superfluid transition of helium-4, whose order parameter is a complex wavefunction; isotropic magnets are `N = 3`; and polymers in a good solvent are `N = 0`, since de Gennes showed that self-avoiding walks are the `N → 0` limit of the `O(N)` model. Long-range forces, which change the propagator, change the class.

#### All Six Exponents

**Example 7.28** (all six exponents at first order in ε). The relations of [§7.1.2](07-critical-phenomena.md#712-critical-exponents-and-scaling-relations) give, for `N = 1`, `α = ε/6`, `β = ½ − ε/6`, `γ = 1 + ε/6`, `δ = 3 + ε`; the program checks the coefficients by applying the relations to `ν(ε)` at small `ε`:

```text
--- Example 7.28: All six exponents at first order in epsilon
  exponent   O(eps), N = 1, eps = 1   3D Ising (from nu, eta)
  alpha      0.1667                   0.1097
  beta       0.3333                   0.3265
  gamma      1.1667                   1.2373
  delta      4.0000                   4.7893
  nu         0.5833                   0.6301
  eta        0.0000                   0.0364
```

Every exponent moves from mean field in the right direction by roughly the right amount; `β = 1/3` is about 2% above 0.3265, while `α` and `δ` need higher orders.

#### An Asymptotic Series

For finite `N` the `ε`-expansion does not converge. Perturbative coefficients grow factorially, as for the zero-dimensional `φ⁴` integral of [§3.4.2](03-generating-functional.md#342-the-series-is-asymptotic), whose series has zero radius of convergence because at negative coupling the integral does not exist. An asymptotic series has an optimal truncation, and different truncations of it give different, equally justified numbers.

**Example 7.29** (two truncations of one series). With `ν = ½(1 + aε + bε²)`, `a = 1/6`, `b = 7/81`, expanding the inverse gives `1/ν = 2(1 − aε + (a² − b)ε²) = 2 − ε/3 − 19ε²/162`, equivalent to `O(ε²)`:

```text
--- Example 7.29: Two truncations of one series
nu  = 1/2 + eps/12 + 7 eps^2/162 at eps = 1:          0.626543
1/nu = 2 - eps/3 - 19 eps^2/162 at eps = 1, inverted: 0.645418
spread 0.0189; 3D Ising 0.6301; conformal bootstrap 0.62997
remainder of the 1/nu series scales as eps^3.001
```

The spread, 0.019, is about five times the error of the `ν` series itself. Here the two bracket the truth, with no guarantee. Quantitative values need resummation (Borel transforms with conformal mapping, using the known large-order growth) or other methods: Monte Carlo with finite-size scaling, high-temperature series, and the conformal bootstrap, which constrains the operator dimensions of the fixed point as a conformal field theory and gives `ν = 0.62997` (Kos, Poland, Simmons-Duffin and Vichi 2016).

#### Stability Above and Below Four Dimensions

The ε-expansion also gives the RG half of [§7.2.3](07-critical-phenomena.md#723-where-mean-field-fails): the `u` eigenvalue is `−ε` at the Gaussian point and `+ε` at Wilson–Fisher.

**Example 7.30** (stability of the Gaussian and Wilson–Fisher points). Relevant directions at `ε = 1` (`d = 3`) and `ε = −1` (`d = 5`):

```text
--- Example 7.30: Stability of the Gaussian and Wilson-Fisher points
  eps    point            u*/(16 pi^2)   eigenvalues      relevant directions
  +1    Gaussian         +0.000000      -2.000000, -1.000000   2
  +1    Wilson-Fisher    +0.333333      -1.666667, +1.000000   1
  -1    Gaussian         +0.000000      -2.000000, +1.000000   1
  -1    Wilson-Fisher    -0.333333      -2.333333, -1.000000   2
```

Below four dimensions the Gaussian point has two relevant directions, so it needs two parameters tuned; the Wilson–Fisher point has one, the temperature, and is reached by every model with `u > 0` once `T = T_c`. Above four the roles swap: Wilson–Fisher moves to `u* < 0`, where the potential is unbounded below, and the Gaussian point has one relevant direction, so mean field is exact. At `ε = 0` the points merge and `u` is marginal, the origin of the logarithms in four dimensions and of the triviality of `φ⁴₄` ([§6.2.3](06-renormalization-group.md#623-where-one-loop-fails)). Two fixed points passing through each other and exchanging stability is a transcritical bifurcation, like the fixed points 0 and `1 − 1/r` of the logistic map at `r = 1`.

#### Exercises

**Exercise 7.29.** Evaluate the `O(ε²)` exponents for `N = 2` (XY, superfluid helium) at `ε = 1`. The three-dimensional values are `ν ≈ 0.672` and `η ≈ 0.038`.

<details><summary>Answer</summary>

`ν = ½ + 1/10 + 11/200 = 0.6550` and `η = 4/200 = 0.0200`. `ν` is 2.5% low and `η` about half the truth, the pattern of `N = 1`.

</details>

**Exercise 7.30.** For `N = 0` (self-avoiding walks) evaluate `ν` at `ε = 1`, and compare with Flory's `3/(d + 2) = 3/5` and the Monte Carlo 0.5876.

<details><summary>Answer</summary>

`ν = ½ + 1/16 + 15/512 = 0.5918`, 0.7% high; Flory's 0.6 is 2% high. A polymer of `n` monomers has radius `∝ n^{0.588}`, between a random walk (`n^{1/2}`) and a rod (`n`).

</details>

**Exercise 7.31.** Compare `ν` for `N = 3` at `O(ε²)` with the Heisenberg value 0.711. Why does the truncation get worse as `N` grows, even though `N → ∞` is solvable?

<details><summary>Answer</summary>

`ν = 0.6784`, 4.6% low. The true `ν` moves toward 1 as `N` grows, while the `O(ε²)` truncation cannot exceed 0.875, so its error grows with the distance of `ν` from ½. A `1/N` expansion about the spherical model is the complementary tool.

</details>

## Further reading

- K. G. Wilson and M. E. Fisher, *Critical exponents in 3.99 dimensions*, Physical Review Letters, 1972.
- K. G. Wilson and J. Kogut, *The renormalization group and the ε expansion*, Physics Reports, 1974.
- L. P. Kadanoff, *Notes on Migdal's recursion formulas*, Annals of Physics, 1976.
- H. J. Maris and L. P. Kadanoff, *Teaching the renormalization group*, American Journal of Physics, 1978.
- A. Pelissetto and E. Vicari, *Critical phenomena and renormalization-group theory*, Physics Reports, 2002.
- F. Kos, D. Poland, D. Simmons-Duffin and A. Vichi, *Precision islands in the Ising and O(N) models*, Journal of High Energy Physics, 2016.
- J. Cardy, *Scaling and Renormalization in Statistical Physics*, Cambridge University Press, 1996.
- M. Kardar, *Statistical Physics of Fields*, Cambridge University Press, 2007.
- N. Goldenfeld, *Lectures on Phase Transitions and the Renormalization Group*, Addison-Wesley, 1992.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed., Oxford University Press, 2002.
