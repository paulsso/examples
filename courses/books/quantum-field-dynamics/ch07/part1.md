# Chapter 7 — Critical Phenomena and Universality

Heat water in a sealed tube to 374 °C under 218 atmospheres and the boundary between liquid and vapour disappears. Just before it does, the tube turns milky: density fluctuations of every size scatter light. A uniaxial magnet near its Curie point and a mixture of two liquids near its consolute point do the same, and their singular behaviour agrees in detail. The order parameter of each vanishes as `(T_c − T)^β` with `β ≈ 0.326`, and the correlation length diverges as `|T − T_c|^{−ν}` with `ν ≈ 0.630`. The substances have nothing microscopic in common. This chapter explains why they share their exponents, and how to compute them.

The answer is the renormalization group of [Chapter 6](06-renormalization-group.md), read as statistical mechanics. [Chapter 2](02-euclidean-lattice.md) showed that a Euclidean field theory is a classical statistical system, and the Ising model is the lattice version of Euclidean `φ⁴` theory. Near a critical point the correlation length dwarfs the lattice spacing, so only the long-distance behaviour matters, and that is governed by a fixed point of the flow. The exponents are eigenvalues of the flow linearized there, so every Hamiltonian that flows to the same fixed point shares them. That is *universality*: different metals boil alike because, seen from far enough away, they are the same theory.

Section 7.1 defines the exponents and the relations among them. Section 7.2 solves mean-field theory, which gets the picture right and the numbers wrong below four dimensions, and shows why. Section 7.3 does the renormalization group by hand in real space, exactly for the Ising chain and approximately in two dimensions. Section 7.4 turns the Wilson–Fisher fixed point of Chapter 6 into the exponents `ν` and `η` in `d = 4 − ε`. Afterwards you can relate the six critical exponents, compute them in mean field, extract `ν` from a real-space RG map, and compute `ν` and `η` to `O(ε²)` for `O(N)` models. The computational-physics book, Chapter 10, samples the two-dimensional model by Monte Carlo and compares it with Onsager's solution; here we ask *why* the exponents take the values they do. [Chapter 12](12-lattice-field-theory.md) returns to the lattice with Monte Carlo methods.

Conventions: Ising units `J = k_B = 1`, so `T` is in units of `J/k_B` and `K = J/(k_BT) = 1/T`; lattice quantities in lattice units. Section 7.4 is Euclidean, in `d = 4 − ε`, with `λφ⁴/4!` and the dimensionless couplings `r = m²/μ²`, `u = λμ^{−ε}` of Chapter 6. Every number comes from `book/examples/ch07.py`, which uses the module `qfd.py`.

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

Kramers and Wannier found it first, from duality: the high-temperature expansion in `tanh K` and the low-temperature expansion in `e^{−2K}` count the same polygons, so the free energy at `K` fixes it at the **dual coupling** `K̃`, `tanh K̃ = e^{−2K}`. A unique transition must sit at the self-dual point, `tanh K_c = e^{−2K_c}`, or `sinh 2K_c = 1` (the computational-physics book, §10.3.1). The duality map returns in Section 7.3.

**Example 7.1** (critical temperatures of the square lattice). Mean field (Section 7.2) predicts `T_c = zJ = 4`:

```text
@@7.1@@
```

Mean field puts the transition 76% too high, because it ignores the fluctuations that postpone ordering ([§7.2.3](07-critical-phenomena.md#723-where-mean-field-fails)).

#### From Spins to a Field

Replace each spin by a real variable `φᵢ` with a single-site weight that prefers `φ = ±1` without insisting on it:

    w(φ) = exp[−(λ/4!)(φ² − 1)²] = exp[−λφ⁴/4! + λφ²/12 − λ/24].

As `λ → ∞` the weight concentrates on `±1` and the soft spin becomes an Ising spin. The coupling can be rewritten too: each site lies on `z` bonds, so `Σ_⟨ij⟩(φᵢ² + φⱼ²) = z Σᵢ φᵢ²`, and

    −K Σ_⟨ij⟩ φᵢφⱼ = (K/2) Σ_⟨ij⟩ (φᵢ − φⱼ)² − (Kz/2) Σᵢ φᵢ².

The first term is a lattice gradient, `→ a^{2−d} ∫dᵈx (∂φ)²` on a hypercubic lattice of spacing `a`. The Boltzmann weight is `e^{−S}` with

    S = Σ_x [ (K/2) Σ_μ (φ_{x+μ̂} − φ_x)² + ½ r₀ φ_x² + (λ/4!) φ_x⁴ ],    r₀ = −Kz − λ/6,

the lattice free-field action of [§2.3.1](02-euclidean-lattice.md#231-the-lattice-action-and-its-propagator) plus a quartic interaction: lattice Euclidean `φ⁴` theory. Rescaling `φ = ψ/√K` gives the standard `½(∂ψ)²`, mass term `r₀/K` and coupling `λ/K²`. Temperature moves the mass term, and the critical point is where the renormalized mass vanishes. The Ising model is the point `λ = ∞` of a family of lattice `φ⁴` theories; universality says the whole family has the same exponents. (The Hubbard–Stratonovich transformation reaches the same action, plus higher powers of the field that near four dimensions are irrelevant in the sense of Chapter 6.)

**Example 7.2** (soft spins become Ising spins). For `w = e^{−a(φ² − 1)²}`, `a = λ/24`, the formula `∫₀^∞ e^{−ax⁴ + bx²} dx = (π/4)√(b/2a) e^{b²/8a}[I_{−1/4}(b²/8a) + I_{1/4}(b²/8a)]` with `b = 2a` gives

    Z(a) = (π/2) e^{−a/2} [I_{−1/4}(a/2) + I_{1/4}(a/2)],

and `⟨(φ² − 1)²⟩ = −d ln Z/da`. The program compares both with quadrature, and computes the kurtosis `⟨φ⁴⟩/⟨φ²⟩²`, which is 3 for a Gaussian and 1 for a variable taking only the values `±1`:

```text
@@7.2@@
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
@@7.3@@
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

Rushbrooke first proved his relation as an inequality from thermodynamic stability; the hypothesis makes it an equality, and Section 7.3 explains why the hypothesis holds.

**Example 7.4** (three exponent sets and the relations between them). For three dimensions the program takes only `ν = 0.6301` and `η = 0.0364` (Pelissetto and Vicari 2002) and derives `γ = ν(2 − η)`, `α = 2 − 3ν`, `β = (2 − α − γ)/2` and `δ = (d + 2 − η)/(d − 2 + η)`, with the relations of this section and the next:

```text
@@7.4@@
```

Every row satisfies all four relations; for the three-dimensional row by construction, and the test is that its derived `γ`, `β`, `α`, `δ` agree with the directly measured values the same review quotes, 1.2372, 0.3265, 0.110 and 4.789. Mean field needs `d = 4` for hyperscaling ([§7.2.3](07-critical-phenomena.md#723-where-mean-field-fails)).

#### Correlations: Fisher's Relation and Hyperscaling

Differentiating `m = ⟨s₀⟩` with respect to `h` brings down `Σ_r s_r/T`, so

    χ = (1/T) Σ_r [⟨s₀s_r⟩ − ⟨s₀⟩⟨s_r⟩] = (1/T) Σ_r G(r),

the **fluctuation–response relation**: the susceptibility is the integral of the connected correlation, as `W''[J]` is the connected two-point function in [§3.2.2](03-generating-functional.md#322-cumulants-and-the-free-energy). With the scaling form `G(r) = r^{−(d−2+η)} g(r/ξ)` and `r = ξx`,

    χ ∝ ∫ dᵈr r^{−(d−2+η)} g(r/ξ) = ξ^{2−η} ∫ dᵈx x^{−(d−2+η)} g(x),

so `γ = ν(2 − η)`, **Fisher's relation**. Second, at criticality the only length is `ξ`, so the system is like independent blocks of volume `ξᵈ`, each with free energy of order `k_BT`. Then `f_s ∝ ξ^{−d} ∝ |t|^{dν}`, which is **hyperscaling** (Josephson's relation),

    2 − α = dν.

It is the only relation containing `d`, and the only one that can fail: it assumes `ξ` is the *only* length, which above four dimensions is false. The four relations leave two independent exponents, conventionally `ν` and `η`, which Section 7.4 computes.

**Example 7.5** (Fisher's relation from the correlation function). With `η = 1/4`, `d = 2` and `G = r^{−(d−2+η)} e^{−r/ξ}`, `χ = ∫d²r G = S_d Γ(2 − η) ξ^{2−η}` (`S_d` the area of the unit sphere). The program integrates numerically and fits `ln χ` against `ln ξ`:

```text
@@7.5@@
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
