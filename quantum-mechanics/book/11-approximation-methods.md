# Chapter 11 — Approximation Methods: Perturbation Theory and the Variational Principle

Almost every problem this book has solved exactly is a special case: the wells of [Chapter 4](04-square-wells.md), the oscillator of [Chapter 5](05-harmonic-oscillator.md), the two-level system of [Chapter 7](07-two-level-systems.md), the hydrogen atom of [Chapter 10](10-hydrogen.md). Add a small `x⁴` term to the oscillator's spring, put hydrogen in an electric field, or add a second electron to make helium, and no closed form exists. Two general strategies handle such problems, and they remain the working tools of atomic, molecular and solid-state physics.

**Perturbation theory** applies when the Hamiltonian `H` differs from a solved one `H₀` by a small piece `λV`. The energies and states of `H` are expanded in powers of `λ`, with coefficients built from the known states of `H₀`. The **variational principle** needs only a guess: any trial wave function gives an energy above the true ground energy, so the lowest of many trials is the best bound. One method works from a nearby exact answer, the other from a guess, and the last section uses both on helium.

The chapter is honest about failure. The perturbation series of the anharmonic oscillator has *zero* radius of convergence. Degenerate levels make the series meaningless until the perturbation is diagonalized in the degenerate subspace, which explains the linear Stark effect of hydrogen. A variational energy good to 2% can hide a wave-function tail wrong by a factor of ten. You will learn to compute energy shifts by hand and by machine, truncate an asymptotic series at the best place, handle degeneracy, design variational trials and judge what they say, and follow helium down to its measured energy. [Chapter 12](12-entanglement-and-bell.md) uses first-order perturbation theory again for the exchange energy of two particles.

The units are `ħ = m = ω = 1` for the oscillators and the box (box width `L = 1`), and atomic units (hartree, Bohr radius `a₀`) for hydrogen and helium, as in [§10.1.1](10-hydrogen.md#1011-atomic-units). The book's program `book/examples/ch11.py` calls the course module `qm.py`, prints every number this chapter quotes and checks each against an independent value. The notebook `notebooks/ch11-approximation-methods.ipynb` draws the figures described here in words.

## 11.1 Non-Degenerate Perturbation Theory

This sub chapter derives the first- and second-order energies and the recursion to any order, on examples small enough to compare with exact answers.

### 11.1.1 Expanding in a Small Parameter

A small change to a Hamiltonian makes a small change to its energies. This section makes "small" precise and reads off the leading correction.

#### Small Changes to a Solved Problem

Suppose we know every eigenvalue and eigenvector of a Hamiltonian `H₀`,

    H₀ |n⁰⟩ = E_n⁰ |n⁰⟩,      n = 0, 1, 2, …,

and we want those of `H = H₀ + λV`. The operator `V` is the **perturbation**, and `λ` is a bookkeeping parameter for its strength: `λ = 0` is the solved problem. The superscript `⁰` marks unperturbed quantities. Here we assume that the level `E_n⁰` is **non-degenerate**: no other state of `H₀` has the same energy. [§11.3](#113-degenerate-perturbation-theory) removes that assumption.

As for any Taylor series, if the eigenvalue `E_n(λ)` and the eigenvector `|n(λ)⟩` depend smoothly on `λ`, we may write

    E_n = E_n⁰ + λE⁽¹⁾ + λ²E⁽²⁾ + …,      |n⟩ = |n⁰⟩ + λ|n⁽¹⁾⟩ + λ²|n⁽²⁾⟩ + …,

where `E⁽ᵏ⁾` is the **k-th order energy correction** and `|n⁽ᵏ⁾⟩` the k-th order correction to the state. The superscript in parentheses is an order, not a power. Think of tuning a guitar string: a small turn of the peg raises every harmonic in proportion to the turn, and perturbation theory computes the proportionality constants without re-solving the string.

The first few terms suffice only if the perturbation is small *compared with the gaps between levels*, as [§11.1.2](#1112-second-order-and-the-recursion) makes explicit.

**Example 11.1** (A two-level system: exact energy against second order). The smallest test is the 2 × 2 Hamiltonian

    H = [[0, λ], [λ, 1]],

with `H₀ = diag(0, 1)` and `V = [[0, 1], [1, 0]]`. The exact ground energy is `E₀ = (1 − √(1 + 4λ²))/2`, the two-level formula of [§7.4.2](07-two-level-systems.md#742-avoided-crossings), which `qm.two_level_energies(0, 1, λ)` evaluates. Expanding the square root, `√(1 + 4λ²) = 1 + 2λ² − 2λ⁴ + …`, gives `E₀ = −λ² + λ⁴ − …`. The first-order term is zero, because `V` has no diagonal elements, and the second-order term is `−λ²`. The program compares the two:

```text
--- Example 11.1: A two-level system: exact energy against second order
H = [[0, lam], [lam, 1]]: exact ground energy vs E0 + lam^2 E2 = -lam^2
  lam = 0.05: exact -0.00249378  second order -0.00250000  error -6.22e-06  lam^4 = 6.25e-06
  lam = 0.1 : exact -0.00990195  second order -0.01000000  error -9.80e-05  lam^4 = 1.00e-04
  lam = 0.3 : exact -0.08309519  second order -0.09000000  error -6.90e-03  lam^4 = 8.10e-03
```

The error (second order minus exact) is almost exactly `−λ⁴`, minus the first term left out, so halving `λ` cuts it sixteenfold: the error of a correct truncated series scales as the first neglected power. At `λ = 0.3` the coupling is no longer small against the gap of 1, and the error has grown to 8% of the shift.

#### Collecting Powers of λ

Insert both expansions into `H|n⟩ = E_n|n⟩` and multiply out:

    (H₀ + λV)(|n⁰⟩ + λ|n⁽¹⁾⟩ + λ²|n⁽²⁾⟩ + …) = (E_n⁰ + λE⁽¹⁾ + λ²E⁽²⁾ + …)(|n⁰⟩ + λ|n⁽¹⁾⟩ + …).

The equation holds for every small `λ`, so the terms of each power of `λ` must balance separately:

    λ⁰:   H₀|n⁰⟩ = E_n⁰|n⁰⟩,
    λ¹:   H₀|n⁽¹⁾⟩ + V|n⁰⟩ = E_n⁰|n⁽¹⁾⟩ + E⁽¹⁾|n⁰⟩,
    λ²:   H₀|n⁽²⁾⟩ + V|n⁽¹⁾⟩ = E_n⁰|n⁽²⁾⟩ + E⁽¹⁾|n⁽¹⁾⟩ + E⁽²⁾|n⁰⟩.

The zeroth-order equation is the solved problem. The others share one pattern, which for order `k` reads

    (E_n⁰ − H₀) |n⁽ᵏ⁾⟩ = V|n⁽ᵏ⁻¹⁾⟩ − Σ_{j=1..k} E⁽ʲ⁾ |n⁽ᵏ⁻ʲ⁾⟩.

Each equation has the unknowns of its own order on the left and only lower orders on the right, so the hierarchy is solved one rung at a time, like a ladder climbed from the bottom.

The state corrections are not unique yet, because any multiple of an eigenvector is an eigenvector. We fix the freedom by **intermediate normalization**:

    ⟨n⁰|n⁽ᵏ⁾⟩ = 0   for k ≥ 1,   equivalently   ⟨n⁰|n⟩ = 1.

Every correction is orthogonal to the unperturbed state, which keeps a fixed component 1. The exact `|n⟩` is then not normalized, but it can be at the end.

Now take the inner product of the order-`k` equation with `⟨n⁰|`. On the left, `⟨n⁰|(E_n⁰ − H₀) = 0`, because `H₀` is Hermitian and `⟨n⁰|` is its eigenbra. On the right, every `⟨n⁰|n⁽ᵏ⁻ʲ⁾⟩` vanishes except the one with `k − j = 0`, which is 1. What survives is

    E⁽ᵏ⁾ = ⟨n⁰|V|n⁽ᵏ⁻¹⁾⟩.

The energy at order `k` needs only the state at order `k − 1`: this is the engine of the method.

**Example 11.2** (The first-order state correction). In the two-level model of Example 11.1, the first-order equation with `E⁽¹⁾ = 0` reads `(0 − H₀)|0⁽¹⁾⟩ = V|0⁰⟩ = |1⟩`. With `H₀|1⟩ = |1⟩` this gives `|0⁽¹⁾⟩ = −|1⟩`. The ground state through first order is `|0⟩ − λ|1⟩`. The exact eigenvector in intermediate normalization is `|0⟩ + c|1⟩`, and its first row, `λc = E₀`, gives `c = E₀/λ`:

```text
--- Example 11.2: The first-order state correction
lam = 0.1: ground state = |0> + c|1> with c = -0.09901951
  first order: c = -lam/(E1 - E0) = -0.10000000; difference +9.80e-04 (lam^3 = 1e-03)
  energy from the state: E = lam*c = -0.00990195 (exact -0.00990195)
```

The first-order state is right to `λ³`, the next term of `c = −λ + λ³ − …`. The last line checks `E = ⟨0|H|n⟩`, which holds in intermediate normalization.

#### The First-Order Energy

For `k = 1` the result is the most used formula of the chapter:

    E⁽¹⁾ = ⟨n⁰|V|n⁰⟩.

The first-order shift is the **expectation value of the perturbation in the unperturbed state**. To first order the state does not rearrange itself: it samples the new potential with its old density, `E⁽¹⁾ = ∫|ψ_n⁰(x)|² V(x) dx`. A ship that takes on a little cargo sinks by an amount set by its existing waterline; only larger loads change how it sits in the water.

**Example 11.3** (A box with a tilted floor: the first-order shift). Put a particle in the box `[0, 1]` and tilt its floor, `V = λx`. This is a charged particle in a uniform electric field. Every unperturbed density `|ψ_n|² = 2 sin²(nπx)` is symmetric about the centre `x = ½`, so `⟨n|x|n⟩ = ½` for every level, and first-order theory predicts that all levels rise by `λ/2`. The program checks this with the course's finite-difference Hamiltonian `qm.fd_hamiltonian` on 2,000 points, at `λ = 1`:

```text
--- Example 11.3: A box with a tilted floor: the first-order shift
box [0, 1], V = lam x, lam = 1, grid of 2000 points:
  n   E_n(0)       E_n(1)       shift      first order <n|x|n>
  1   4.934801   5.432607   0.497806   0.500000
  2   19.739193   20.239847   0.500654   0.500000
  3   44.413138   44.913528   0.500390   0.500000
```

The shifts agree with `½` to 0.5%. The differences are not grid error, since both columns use the same grid. They are second order, and the ground state moves *less* than `½` while the excited states move *more*, a pattern Example 11.5 explains.

#### Exercises

**Exercise 11.1.** Expand `(1 − √(1 + 4λ²))/2` to order `λ⁸` and identify the coefficient of `λ⁴`. Example 11.6 obtains the same numbers from the perturbation recursion.

<details><summary>Answer</summary>

With `u = 4λ²`, `√(1 + u) = 1 + u/2 − u²/8 + u³/16 − 5u⁴/128 + …`. Then `(1 − √(1 + 4λ²))/2 = −λ² + λ⁴ − 2λ⁶ + 5λ⁸ − …`. The fourth-order coefficient is `+1`, and the coefficients 1, 1, 2, 5 are the Catalan numbers with alternating signs.

</details>

**Exercise 11.2.** In Example 11.3, explain without computing why `⟨n|x|n⟩ = ½` for every `n`. Would the same hold for the perturbation `V = λx²`?

<details><summary>Answer</summary>

Each density `2 sin²(nπx)` is symmetric under `x → 1 − x`, and so its mean position is the centre of the box. For `V = x²` the symmetry does not help, because `x²` is not antisymmetric about `½`. The first-order shift is `⟨x²⟩_n = 1/3 − 1/(2n²π²)`, which depends on `n`.

</details>

**Exercise 11.3.** An electron sits in a box of width `L = 1 nm` in a field `F = 10⁷ V/m`, so `V = eFx`. Restore units in Example 11.3 and Example 11.5 to find the first- and second-order shifts of the ground level. The energy unit is `ħ²/(mL²)`.

<details><summary>Answer</summary>

The first order is `eFL/2 = 5.00 meV`. The second order is `E⁽²⁾(eFL)²/(ħ²/(mL²))`, with the dimensionless `E⁽²⁾ = −0.0021945` of Example 11.5, `eFL = 0.01 eV` and `ħ²/(mL²) = 0.0762 eV`. It is `−2.88 × 10⁻⁶ eV`. The ground level itself is `π²/2 × 0.0762 = 0.376 eV`, so this field is a small perturbation.

</details>

### 11.1.2 Second Order and the Recursion

Second order lets the state respond to the perturbation, and the response carries the most important qualitative fact of perturbation theory: levels repel.

#### The Second-Order Energy

To use `E⁽²⁾ = ⟨n⁰|V|n⁽¹⁾⟩` we need `|n⁽¹⁾⟩`. Expand it in the unperturbed states; intermediate normalization removes the `|n⁰⟩` component, so `|n⁽¹⁾⟩ = Σ_{m≠n} a_m |m⁰⟩`. Project the first-order equation onto `⟨m⁰|` with `m ≠ n`. The left side gives `(E_n⁰ − E_m⁰) a_m`, the right side `⟨m⁰|V|n⁰⟩ − E⁽¹⁾⟨m⁰|n⁰⟩ = ⟨m⁰|V|n⁰⟩`. Hence

    |n⁽¹⁾⟩ = Σ_{m≠n} |m⁰⟩ ⟨m⁰|V|n⁰⟩ / (E_n⁰ − E_m⁰),

and inserting this into `E⁽²⁾ = ⟨n⁰|V|n⁽¹⁾⟩`,

    E⁽²⁾ = Σ_{m≠n} |⟨m⁰|V|n⁰⟩|² / (E_n⁰ − E_m⁰).

The numerator says that the perturbation must *connect* the two states: a state `V` cannot reach from `|n⁰⟩` does not contribute. The denominator says that distant levels matter less, and it gives the smallness condition promised in [§11.1.1](#1111-expanding-in-a-small-parameter): the expansion makes sense only if `|λ⟨m⁰|V|n⁰⟩| ≪ |E_n⁰ − E_m⁰|` for every pair, the coupling small *compared with the gap*. For a degenerate level some denominators vanish and the formula fails outright ([§11.3](#113-degenerate-perturbation-theory)). Weakly coupled pendulums behave the same way: their frequencies move apart by the square of the coupling over the difference of their frequencies.

**Example 11.4** (The second-order energy of a displaced oscillator). Add a linear term to the oscillator: `H = p²/2 + x²/2 + λx`. Completing the square, `x²/2 + λx = (x + λ)²/2 − λ²/2`: the same parabola moved to `x = −λ` and lowered by `λ²/2`, so `E₀ = ½ − λ²/2` exactly. In perturbation theory, with `x = (a + a†)/√2` from [§5.2.2](05-harmonic-oscillator.md#522-position-and-momentum-as-matrices), `x|0⟩ = |1⟩/√2`, so only `m = 1` is connected to the ground state, and `E⁽¹⁾ = ⟨0|x|0⟩ = 0`. Then `E⁽²⁾ = (1/√2)²/(½ − 3/2) = −½`. The program builds `x` and `p` with `qm.oscillator_basis_xp` and diagonalizes `H` in 60 number states:

```text
--- Example 11.4: The second-order energy of a displaced oscillator
H = p^2/2 + x^2/2 + lam x; terms |<m|x|0>|^2/(E0 - Em):
  m = 1: <m|x|0> = 0.707107, term -0.500000
  m = 2: <m|x|0> = 0.000000, term -0.000000
  m = 3: <m|x|0> = 0.000000, term -0.000000
  lam = 0.1: diagonalization 0.4950000000, 1/2 - lam^2/2 = 0.4950000000
  lam = 0.5: diagonalization 0.3750000000, 1/2 - lam^2/2 = 0.3750000000
```

Second order is exact here, even at `λ = 0.5`, and all higher orders vanish, because a linear force moves a parabola without changing its shape. Most perturbations are not so obliging.

#### Level Repulsion

Look at the signs in `E⁽²⁾`. The numerator is never negative, and the denominator `E_n⁰ − E_m⁰` is negative when `|m⁰⟩` lies above `|n⁰⟩`. So every level above `n` pushes it *down*, and every level below pushes it *up*, and whatever `n` gains from `m`, `m` loses to `n`. Coupled levels push each other apart. This is the **level repulsion** behind the avoided crossing of [§7.4.2](07-two-level-systems.md#742-avoided-crossings), now seen order by order.

For the ground state every other level lies above, so every term is negative:

    E⁽²⁾ ≤ 0   for a non-degenerate ground state.

Second order always lowers the ground state, or leaves it unchanged if `V` connects it to nothing: the state adjusts its shape to the new potential, and adjustment only helps. A ball in a valley that is reshaped first feels the change of height at its old position (first order), then rolls to the new lowest point (second order). It can never lose by rolling.

**Example 11.5** (Level repulsion in the tilted box). For the box of Example 11.3, `⟨m|x|n⟩ = −8mn/(π²(m² − n²)²)` when `m + n` is odd, and zero when it is even (`m ≠ n`). The program sums 20,000 terms and compares with the closed form `E⁽²⁾_n = (n²π² − 15)/(24n⁴π⁴)`. The last column shows the terms from the nearest levels below and above:

```text
--- Example 11.5: Level repulsion in the tilted box
box [0, 1], V = lam x: E_n^(2) by the sum over states vs closed form (n^2 pi^2 - 15)/(24 n^4 pi^4)
  n = 1: E2 = -0.0021945  closed form -0.0021945  neighbours: -0.0021916
  n = 2: E2 = +0.0006544  closed form +0.0006544  neighbours: +0.0021916  -0.0015338
  n = 3: E2 = +0.0003899  closed form +0.0003899  neighbours: +0.0015338  -0.0011407
  grid, lam = 1: E_1 - E_1(0) - 1/2 = -0.0021943  (E2 = -0.0021945)
  grid, lam = 1: E_2 - E_2(0) - 1/2 = +0.0006542  (E2 = +0.0006544)
  fourth order (recursion in 600 box states): +1.777e-07 (n = 1), -1.721e-07 (n = 2)
```

The ground level is pushed down, almost entirely by level 2. Level 2 is pushed up by level 1 more than it is pushed down by level 3, because the gap below is smaller (`3π²/2` against `5π²/2`), and so it rises on balance. The term level 2 receives from level 1 is exactly minus the term level 1 receives from level 2: the repulsion is mutual. The grid shifts minus `½` agree with `E⁽²⁾` to `2 × 10⁻⁷`, and that residual is the fourth-order term, which the recursion of the next topic computes in 600 box states. There is no third order: reflecting the box, `x → 1 − x`, turns `λx` into `λ − λx`, so `E_n(λ) − λ/2` is even in `λ`.

#### The Recursion to Any Order

The general equation of [§11.1.1](#1111-expanding-in-a-small-parameter) is a recipe a computer can follow to any order. In a basis where `H₀` is diagonal, the order-`k` equation is solved by dividing each component by `E_n⁰ − E_m⁰`, with the component along `|n⁰⟩` set to zero. The module's `rayleigh_schrodinger_series` does exactly this (the method is **Rayleigh–Schrödinger perturbation theory**):

```python
def rayleigh_schrodinger_series(h0_diag, v, order, state=0):
    h0 = np.asarray(h0_diag, dtype=float)
    e0 = h0[state]
    denom = e0 - h0
    denom[state] = np.inf                      # Q: project out the unperturbed state
    psi = [np.eye(h0.size)[state]]
    energies = [e0]
    for k in range(1, order + 1):
        energies.append(float(psi[0] @ v @ psi[k - 1]))
        rhs = v @ psi[k - 1] - sum(energies[j] * psi[k - j] for j in range(1, k + 1))
        psi.append(rhs / denom)
    return np.array(energies)
```

Each pass reads off `E⁽ᵏ⁾ = ⟨n⁰|V|n⁽ᵏ⁻¹⁾⟩`, forms the right-hand side of the order-`k` equation and divides by the energy differences. Setting `denom[state]` to infinity is a compact projector `Q = 1 − |n⁰⟩⟨n⁰|`. It returns `E⁽⁰⁾ … E⁽ᵒʳᵈᵉʳ⁾`.

**Example 11.6** (The recursion to high order: Catalan numbers). Run the recursion on the two-level model to order 12:

```text
--- Example 11.6: The recursion to high order: Catalan numbers
rayleigh_schrodinger_series for H = [[0, lam], [lam, 1]], orders 0-12:
  +0 +0 -1 +0 +1 +0 -2 +0 +5 +0 -14 +0 +42
  even orders 2k + 2: (-1)^(k+1) x Catalan(k) = -1, 1, -2, 5, -14, 42
  lam = 0.2: partial sum to order 12 -0.03851646, exact -0.03851648
  lam = 0.45: partial sum to order 12 -0.17156480, exact -0.17268120
```

The coefficients are the Catalan numbers `C_k = (2k)!/(k!(k + 1)!)` with alternating signs, the Taylor coefficients of the exact `(1 − √(1 + 4λ²))/2`. The Catalan numbers grow like `4ᵏ`, so the series converges for `4λ² < 1`, that is `|λ| < ½`. At `λ = 0.2` twelve orders give eight digits; at `λ = 0.45`, near the edge, they are off in the third.

Why exactly `½`? The square root vanishes at `λ = ±i/2`, where the two eigenvalues coincide (such points are called *exceptional points*; on the real axis the levels only repel). A power series converges in the largest disc about `λ = 0` free of points where the function stops being analytic. The lesson generalizes: *the radius of convergence of a perturbation series is set by the nearest complex `λ` at which something goes wrong*. [§11.2.2](#1122-a-series-with-zero-radius-of-convergence) meets a series for which something goes wrong arbitrarily close to zero.

#### Exercises

**Exercise 11.4.** For the displaced oscillator of Example 11.4, show with ladder operators that `|0⁽¹⁾⟩ = −|1⟩/√2`, and check that `|0⟩ − λ|1⟩/√2` is the first-order expansion of the shifted ground state `ψ₀(x + λ)`.

<details><summary>Answer</summary>

From the formula for `|n⁽¹⁾⟩`, the only term is `m = 1`: `|1⟩(1/√2)/(½ − 3/2) = −|1⟩/√2`. On the other hand, `ψ₀(x + λ) ≈ ψ₀ + λψ₀′`, and `ψ₀′ = −xψ₀ = −ψ₁/√2`, because `ψ₀ ∝ e^{−x²/2}` and `xψ₀ = ψ₁/√2`. The two agree.

</details>

**Exercise 11.5.** Prove that for the ground state `|E⁽²⁾| ≤ (⟨V²⟩ − ⟨V⟩²)/(E₁⁰ − E₀⁰)`, with expectation values in `|0⁰⟩`. Evaluate the bound for the tilted box and compare it with `E⁽²⁾ = −0.0021945`.

<details><summary>Answer</summary>

Every denominator satisfies `|E₀⁰ − E_m⁰| ≥ E₁⁰ − E₀⁰`, so `|E⁽²⁾| ≤ Σ_{m≠0} |V_m0|²/(E₁⁰ − E₀⁰)`. By completeness, `Σ_{m≠0} |V_m0|² = ⟨V²⟩ − ⟨V⟩²`, the variance of `V`. For the box, `⟨x²⟩ − ⟨x⟩² = 1/12 − 1/(2π²) = 0.032673` and the gap is `3π²/2`, so the bound is `0.0022070`, against `|E⁽²⁾| = 0.0021945`. It is tight because level 2 dominates the sum.

</details>

## 11.2 The Anharmonic Oscillator and Asymptotic Series

Real springs are not perfectly linear, and the leading correction to a symmetric potential is quartic. This sub chapter uses `H = p²/2 + x²/2 + λx⁴` as the standard test of perturbation theory: two orders by hand, the recursion to order 25, and exact diagonalization as referee. The referee reveals the most surprising fact of the chapter: the series diverges for every `λ ≠ 0`, and yet it is useful.

### 11.2.1 The Quartic Perturbation by Hand

In the number basis, `x⁴` is a polynomial in `a` and `a†`, and its matrix elements need only the ladder rules `a|n⟩ = √n|n − 1⟩` and `a†|n⟩ = √(n + 1)|n + 1⟩` of [§5.1.2](05-harmonic-oscillator.md#512-ladder-operators).

#### x⁴ Acting on the Ground State

In oscillator units, `x = (a + a†)/√2`, so `x⁴ = (a + a†)⁴/4`. Apply `a + a†` to `|0⟩` four times, collecting terms as you go:

    (a + a†)|0⟩ = |1⟩,
    (a + a†)²|0⟩ = |0⟩ + √2|2⟩,
    (a + a†)³|0⟩ = |1⟩ + √2(√2|1⟩ + √3|3⟩) = 3|1⟩ + √6|3⟩,
    (a + a†)⁴|0⟩ = 3(|0⟩ + √2|2⟩) + √6(√3|2⟩ + 2|4⟩) = 3|0⟩ + 6√2|2⟩ + 2√6|4⟩.

Dividing by 4,

    x⁴|0⟩ = ¼(3|0⟩ + 6√2|2⟩ + 2√6|4⟩).

Only even states appear: `|0⟩` and `x⁴` are even, so `x⁴` cannot connect `|0⟩` to an odd state. This is a **selection rule**, a matrix element that symmetry forces to vanish. And `x⁴` reaches at most four quanta up the ladder, so `k` applications reach states up to `4k`, which fixes the basis the recursion needs.

**Example 11.7** (x⁴ acting on the ground state). The module function `qm.oscillator_basis_xp(size)` returns the matrices of `x` and `p` in the first `size` number states. Its docstring warns that products such as `x⁴` are exact only in the upper-left block, so build them at `size + 4` and truncate. The program does it both ways:

```text
--- Example 11.7: x^4 acting on the ground state
components of x^4|0> (x = (a + a+)/sqrt(2)):
  <0|x^4|0> = 0.75000000
  <1|x^4|0> = 0.00000000
  <2|x^4|0> = 2.12132034
  <3|x^4|0> = 0.00000000
  <4|x^4|0> = 1.22474487
  <5|x^4|0> = 0.00000000
  built at size 6 without padding: <4|x^4|4> = 23.250000 (exact 30.750000)
```

The components are `3/4`, `6√2/4 = 2.1213` and `2√6/4 = 1.2247`, the odd ones zero. The last line shows the trap. In a basis that stops at `|5⟩`, paths such as `|4⟩ → |5⟩ → |6⟩ → |5⟩ → |4⟩` are missing, and `⟨4|x⁴|4⟩` comes out 23.25 instead of `(6·4² + 6·4 + 3)/4 = 30.75`. A truncated product is not the truncation of the product (compare the truncated commutator of [§5.2.3](05-harmonic-oscillator.md#523-truncation-and-the-commutator)); padding by four states, the reach of `x⁴`, fixes the block we keep.

#### First and Second Order

With the components in hand, both corrections are one line each. First order is the diagonal element,

    E⁽¹⁾ = ⟨0|x⁴|0⟩ = 3/4.

Second order sums over the two states `x⁴` connects to, `|2⟩` at energy `5/2` and `|4⟩` at `9/2`:

    E⁽²⁾ = −(6√2/4)²/2 − (2√6/4)²/4 = −9/4 − 3/8 = −21/8.

The quartic term stiffens the spring, so the energy rises at first order; the state then narrows to avoid the steep walls, which lowers it at second order: level repulsion from `|2⟩` and `|4⟩`.

**Example 11.8** (First and second order for the quartic oscillator). The program evaluates the two terms, then runs `rayleigh_schrodinger_series` in 102 number states, enough for order 25:

```text
--- Example 11.8: First and second order for the quartic oscillator
E1 = <0|x^4|0> = 0.750000
E2 = -2.250000 (m = 2) -0.375000 (m = 4) = -2.625000
recursion: c0 = 0.5  c1 = 0.75  c2 = -2.625  c3 = 20.8125  c4 = -241.2890625
fractions: 1/2, 3/4, -21/8, 333/16, -30885/128
```

The recursion reproduces the hand calculation and continues it. The series begins

    E₀(λ) = ½ + (3/4)λ − (21/8)λ² + (333/16)λ³ − (30885/128)λ⁴ + …,

and the program checks each coefficient against the exact fraction. The coefficients alternate in sign and grow fast: 0.5, 0.75, 2.6, 20.8, 241.

#### Exact Diagonalization as the Referee

To judge the series we need the exact answer. The module's `quartic_oscillator_levels` truncates the matrix of `H` at `N` number states (padded as in Example 11.7) and diagonalizes. Unlike perturbation theory it keeps `λ` exact and truncates the space instead, and [§11.4](#114-the-variational-principle) shows that it approaches the truth from above.

**Example 11.9** (Exact diagonalization as the referee). The program diagonalizes in 100 and 200 states, and compares with the first- and second-order sums:

```text
--- Example 11.9: Exact diagonalization as the referee
ground energy of p^2/2 + x^2/2 + lam x^4: basis of 100 and 200 states vs second order
  lam = 0.01: exact 0.507256205  first 0.507500  second 0.5072375  error -1.870e-05  |E100 - E200| < 1e-12: True
  lam = 0.1 : exact 0.559146327  first 0.575000  second 0.5487500  error -1.040e-02  |E100 - E200| < 1e-12: True
  lam = 1.0 : exact 0.803770651  first 1.250000  second -1.3750000  error -2.179e+00  |E100 - E200| < 1e-12: True
```

The 100- and 200-state results agree to `10⁻¹²` and match the literature to the nine digits printed. Second order is excellent at `λ = 0.01` (error `2 × 10⁻⁵`, about the third-order term `20.8λ³`), fair at `λ = 0.1` (2% low), and absurd at `λ = 1`, where it predicts a *negative* ground energy for a sum of positive operators. The notebook plots the curves for `0 ≤ λ ≤ 1`: the second-order parabola leaves the exact one near `λ ≈ 0.1` and dives through zero near `λ = 0.6`.

#### Exercises

**Exercise 11.6.** Derive the components of `x⁴|0⟩` yourself, as in the first topic, and from them `E⁽²⁾ = −21/8`.

<details><summary>Answer</summary>

`(a + a†)⁴|0⟩ = 3|0⟩ + 6√2|2⟩ + 2√6|4⟩`, divided by 4. The energy denominators are `½ − 5/2 = −2` and `½ − 9/2 = −4`. Then `E⁽²⁾ = −(6√2/4)²/2 − (2√6/4)²/4 = −9/4 − 3/8 = −21/8`.

</details>

**Exercise 11.7.** Show that the first-order shift of oscillator level `n` is `3λ(2n² + 2n + 1)/4`, and evaluate it for `n = 1`. Check your answer with `rayleigh_schrodinger_series(..., state=1)`.

<details><summary>Answer</summary>

Only the terms of `(a + a†)⁴` with two `a` and two `a†` return to `|n⟩`. There are six orderings, and their sum is `⟨n|(a + a†)⁴|n⟩ = 6n² + 6n + 3`. So `⟨n|x⁴|n⟩ = (6n² + 6n + 3)/4` and `E⁽¹⁾ = 3λ(2n² + 2n + 1)/4`. For `n = 1` this is `15λ/4`, and the recursion with `state=1` returns 3.75. The shift grows like `n²`, so the series gets worse as `n` rises.

</details>

**Exercise 11.8.** At what `λ` does the second-order approximation `½ + 3λ/4 − 21λ²/8` cross zero? Why is a zero crossing proof that the approximation has failed, without consulting the exact answer?

<details><summary>Answer</summary>

Solving `21λ²/8 − 3λ/4 − ½ = 0` gives `λ = 0.60208`. For `λ ≥ 0` the Hamiltonian is a sum of operators with non-negative expectation values, so its ground energy is positive.

</details>

### 11.2.2 A Series with Zero Radius of Convergence

This section measures how fast the coefficients grow, explains why with an argument of Dyson's, and shows how to use a series that does not converge.

#### Factorial Growth

Bender and Wu (1969, 1973) worked out how the coefficients `c_k` of `E₀(λ) = Σ c_k λᵏ` behave at large `k`:

    c_k ≈ (−1)^{k+1} (√6/π^{3/2}) 3ᵏ Γ(k + ½) [1 − 95/(72k)].

`Γ(k + ½)` grows like a factorial, so `|c_k|` grows like `3ᵏ k!` and the ratio of successive coefficients is about `−3k`. In a convergent series, such as the geometric series, that ratio settles to a constant `r` and the radius of convergence is `1/|r|`. Here it grows without bound: for any `λ` the ratio of successive terms, about `3kλ`, eventually exceeds 1. The series converges for no `λ ≠ 0`; its **radius of convergence is zero**.

**Example 11.10** (Factorial growth of the coefficients). The program prints every fifth coefficient of Example 11.8's recursion, its ratio to the previous one, and the Bender–Wu prediction for `c₂₅`:

```text
--- Example 11.10: Factorial growth of the coefficients
  k    c_k              c_k/c_(k-1)   -3k
   5   +3.580980e+03     -14.841    -15
  10   -2.447894e+10     -29.367    -30
  15   +1.900817e+18     -43.931    -45
  20   -7.694000e+26     -58.771    -60
  25   +1.085523e+36     -73.699    -75
c25 = 1.085523e+36; Bender-Wu 1.089779e+36; ratio 0.9961
```

The ratios track `−3k`, the signs alternate, and `c₂₅ ≈ 10³⁶` lies within 0.4% of the asymptotic formula: a matrix recursion and an analytic large-order formula agree on a 36-digit number.

#### Dyson's Argument

Why should a harmless-looking series diverge? Dyson (1952) answered, originally for quantum electrodynamics, without any calculation. If `Σ c_k λᵏ` converged in some disc `|λ| < R`, then `E₀(λ)` would be analytic there, smooth for small *negative* `λ` too. But for `λ < 0` the potential `x²/2 − |λ|x⁴` turns over and falls to `−∞`: a particle can tunnel out of the central well and slide away, and there is no ground state at all. The physics at `λ = −0.001` differs qualitatively from that at `+0.001`, so `E₀(λ)` cannot be analytic at `λ = 0`, and no disc of convergence exists. The series "knows" both signs of `λ`, and one of them is catastrophic, like a bridge's sag expanded in a load that, when negative, tears the bridge from its foundations.

**Example 11.11** (Dyson's argument: a convergent series and a divergent one). Compare a perturbation that does *not* change character at small negative `λ`. Stiffening the spring, `V = x²/2`, gives `E₀ = √(1 + λ)/2`. For `λ < 0` the spring is softer but still a spring, until it vanishes at `λ = −1`, so the series should converge for `|λ| < 1`. The program runs the recursion on both perturbations:

```text
--- Example 11.11: Dyson's argument: a convergent series and a divergent one
V = x^2/2 (spring stiffened): E0 = sqrt(1 + lam)/2
  c_k: +0.500000000  +0.250000000  -0.062500000  +0.031250000  -0.019531250  +0.013671875  -0.010253906
  c_k/c_(k-1) for k = 2..6: -0.250  -0.500  -0.625  -0.700  -0.750  -> -1: radius 1
V = x^4: |c_k|^(1/k) = 5.14  10.94  16.54  22.10  27.63
```

For the stiffened spring the coefficients are the binomial series of `½(1 + λ)^{1/2}`, with ratios `(3/2 − k)/k → −1`: radius 1, exactly where the physics breaks. For `x⁴` the root test `|c_k|^{1/k}`, whose inverse would be the radius, grows without bound.

#### Optimal Truncation

A divergent series is not useless: its partial sums approach the exact answer, for a while. The series is **asymptotic**: at *fixed order* `K` the error vanishes faster than `λ^K` as `λ → 0`. Convergence is a different promise, that at *fixed `λ`* the error vanishes as `K → ∞`. An asymptotic series keeps the first and breaks the second.

The terms `c_k λᵏ` shrink while `3kλ < 1` and grow afterwards, so they are smallest near `k ≈ 1/(3λ)`. **Optimal truncation** stops the sum just before the smallest term; for an alternating series the error is then about the size of that term. A navigator's corrections for wind and current improve a dead-reckoning fix at first, but piling on ever more uncertain corrections makes it worse. The skill is in knowing when to stop.

**Example 11.12** (Optimal truncation at λ = 0.1). At `λ = 0.1` the rule predicts the smallest term near `k = 1/0.3 ≈ 3`. The program lists each term and the error of the partial sum through that term:

```text
--- Example 11.12: Optimal truncation at lam = 0.1
order k, term c_k lam^k, error of the partial sum (exact 0.559146327):
  0: +0.500000  -0.059146
  1: +0.075000  +0.015854
  2: -0.026250  -0.010396
  3: +0.020812  +0.010416
  4: -0.024129  -0.013713
  5: +0.035810  +0.022097
  6: -0.063983  -0.041886
  7: +0.132973  +0.091088
  8: -0.314482  -0.223395
  10: partial-sum error -1.838
```

The terms shrink until `k = 3` and grow from `k = 4` on. The partial sums are best at second or third order, with errors of `±0.0104`, half the smallest term, and then oscillate with growing amplitude. By tenth order the "answer" is off by 1.8, more than three times the energy. This is not a numerical accident: the coefficients are exact. The notebook plots the errors for `λ = 0.02`, 0.05 and 0.1: each curve is a V bottoming out at `k ≈ 1/(3λ)`, deeper and later for smaller `λ`, but never at zero.

#### Exercises

**Exercise 11.9.** Predict the optimal order and the best accuracy of the series at `λ = 0.05`, then check with the recursion and `quartic_oscillator_levels(0.05, size=200, k=1)`.

<details><summary>Answer</summary>

`1/(3λ) ≈ 6.7`, so the smallest term should be near `k = 6` or 7. The program finds it at `k = 6`, of size `1.0 × 10⁻³`. The sum through `k = 5` has error `5.1 × 10⁻⁴` against the exact `E₀ = 0.532642755`. Halving `λ` from 0.1 to 0.05 improved the best accuracy twentyfold, but it remains finite.

</details>

**Exercise 11.10.** Exact diagonalization and perturbation theory use the same matrices. Why does one converge and the other not?

<details><summary>Answer</summary>

Diagonalization keeps `λ` exact, and its convergence depends on how well `N` number states represent the true state, which decays rapidly. Perturbation theory expands about `λ = 0`, and its convergence depends on the analytic structure of `E₀(λ)` in the complex `λ` plane, which Dyson's argument shows is singular at `λ = 0`.

</details>

## 11.3 Degenerate Perturbation Theory

Degeneracy is common, because symmetry is: the `l`-degeneracy of hydrogen, the `m`-degeneracy of rotationally symmetric systems, the `x ↔ y` degeneracy of a square box. Yet the second-order formula divides by `E_n⁰ − E_m⁰`, zero for degenerate states. This sub chapter repairs the theory and uses the repair to explain the linear Stark effect of hydrogen.

### 11.3.1 When the Denominators Vanish

The fix for degeneracy is simple to state: before expanding, choose the unperturbed states that the perturbation prefers.

#### The Failure of the Non-Degenerate Formula

Take two levels a gap `D` apart, coupled by `g` (Example 11.1 had `D = 1`). The second-order shift of the lower level is `−g²/D`; the exact one is `(D − √(D² + 4g²))/2`. As `D → 0` the formula blows up, while the exact shift tends to `−g`, finite and *linear* in the coupling. The natural expansion variable is `g/D`, and it is no longer small.

**Example 11.13** (Second order breaks down as two levels merge). The program fixes `g = 0.1` and shrinks the gap:

```text
--- Example 11.13: Second order breaks down as two levels merge
H = [[0, g], [g, D]], g = 0.1: ground shift, exact vs second order -g^2/D
  D = 1.0  : exact -0.009902  second order -0.010000  ratio 1.010
  D = 0.1  : exact -0.061803  second order -0.100000  ratio 1.618
  D = 0.01 : exact -0.095125  second order -1.000000  ratio 10.512
  D = 0.001: exact -0.099501  second order -10.000000  ratio 100.501
```

At `D = 10g` second order is good to 1%; at `D = g` it is off by 62%; below that it is meaningless, while the exact shift settles at `−g = −0.1`. No number of higher orders rescues the expansion. Two identically tuned pendulums coupled by a spring behave the same way: they form in-phase and out-of-phase normal modes, equal mixtures of both pendulums, whose frequencies split *linearly* with the coupling.

#### Diagonalize Inside the Degenerate Subspace

The pendulum picture contains the cure. When states are degenerate, *any* combination of them is an equally good unperturbed state, and the perturbation decides which combinations survive. Let the level `E⁰` be `d`-fold degenerate, with orthonormal states `|1⟩, …, |d⟩` spanning the **degenerate subspace**, and let the zeroth-order state be `|ψ⁰⟩ = Σ_a c_a |a⟩`, with coefficients to be found. Project the first-order equation of [§11.1.1](#1111-expanding-in-a-small-parameter) onto a degenerate `⟨b|`. The left side vanishes, because `⟨b|` is an eigenbra of `H₀` with eigenvalue `E⁰`, and what remains is

    Σ_a ⟨b|V|a⟩ c_a = E⁽¹⁾ c_b,      b = 1, …, d.

This is a `d × d` matrix eigenvalue problem:

- the **first-order shifts** are the eigenvalues of the matrix `W_ba = ⟨b|V|a⟩` of the perturbation restricted to the degenerate subspace;
- the **correct zeroth-order states**, called the *good states*, are its eigenvectors.

In the good basis `W` is diagonal, so the dangerous terms `⟨b|V|a⟩/(E⁰ − E⁰)` have zero numerators and drop out. If the eigenvalues of `W` are distinct, the degeneracy is *lifted* at first order, and non-degenerate theory works from there on, with the rest of the subspace excluded from the sums. If some coincide, the degeneracy survives first order. Non-degenerate first order is the special case `d = 1`.

**Example 11.14** (Diagonalize inside the degenerate subspace). A three-level model with `H₀ = diag(0, 0, 1)` has a doubly degenerate ground level. Take the perturbation

    V = [[0.2, 0.5, 0.3], [0.5, −0.4, 0.1], [0.3, 0.1, 0.0]].

Its restriction to the degenerate pair is `[[0.2, 0.5], [0.5, −0.4]]`, with eigenvalues `−0.1 ± √0.34`. The program compares them with the exact eigenvalues of `H₀ + λV` divided by `λ`:

```text
--- Example 11.14: Diagonalize inside the degenerate subspace
H0 = diag(0, 0, 1); V restricted to the degenerate pair: [[0.2, 0.5], [0.5, -0.4]]
  first-order shifts (eigenvalues of the block): -0.683095 +0.483095
  closed form -0.1 -+ sqrt(0.34): -0.683095 +0.483095
  lam = 1e-02: exact (E - 0)/lam = -0.683132 +0.482128
  lam = 1e-03: exact (E - 0)/lam = -0.683099 +0.482999
  diagonal elements alone (wrong basis): +0.200000 -0.400000
```

The exact shifts per unit `λ` converge to the block eigenvalues, with an error that falls tenfold with `λ`: the second-order correction. The last line is the common mistake: the diagonal elements of the original basis, as non-degenerate theory would use them, are wrong at first order, and no smallness of `λ` cures them.

#### Symmetry Picks the Good States

A physicist would rather *know* the good states in advance, and symmetry often tells. Suppose a Hermitian operator `A` commutes with both `H₀` and `V`, and the degenerate states can be chosen as eigenstates of `A` with distinct eigenvalues `α_a`. Then

    0 = ⟨a|[A, V]|b⟩ = (α_a − α_b)⟨a|V|b⟩,

so `⟨a|V|b⟩ = 0` whenever `α_a ≠ α_b`, and the eigenstates of `A` are the good states. The working rule: *label the degenerate states by a symmetry the perturbation respects*; `V` cannot mix different labels. (The labels must be distinct: `A = 1` commutes with everything and selects nothing.)

**Example 11.15** (A square box with V = λxy: symmetry picks the good states). In the unit square, `E = (n_x² + n_y²)π²/2` and `ψ_{n_x n_y} = 2 sin(n_xπx) sin(n_yπy)`. The first excited level is doubly degenerate, `(1, 2)` and `(2, 1)`. Perturb by `V = λxy`; the matrix elements factor into box integrals:

    ⟨12|xy|12⟩ = ⟨1|x|1⟩⟨2|y|2⟩ = ¼,      ⟨12|xy|21⟩ = ⟨1|x|2⟩⟨2|y|1⟩ = (16/(9π²))².

The block `[[¼, s], [s, ¼]]`, `s = 256/(81π⁴)`, has eigenvalues `¼ ± s` and eigenvectors `(|12⟩ ± |21⟩)/√2`. Symmetry predicted them: `xy` is unchanged by swapping `x` and `y`, so the good states are symmetric or antisymmetric under the swap. The program checks on a 120 × 120 finite-difference grid:

```text
--- Example 11.15: A square box with V = lam x y: symmetry picks the good states
<1|x|2> = -16/(9 pi^2) = -0.180127; first-order shifts of the (1,2)/(2,1) pair: 1/4 -+ <1|x|2>^2
  closed form: 0.217554 0.282446
  grid 120 x 120, lam = 1e-3: 0.217554 0.282445
  ground (1,1), non-degenerate: 0.249999 (1/4)
  exchange symmetry <psi(x,y)|psi(y,x)>: lower -1.000000, upper +1.000000
```

The pair splits by `2s = 0.065` per unit `λ`, while the non-degenerate ground state shifts by `⟨xy⟩ = ¼`, and the grid eigenvectors are exactly antisymmetric (lower) and symmetric (upper). Which goes up has a picture. The symmetric combination vanishes along the anti-diagonal `x + y = 1` and puts its lobes near `(¼, ¼)` and `(¾, ¾)`, where `xy` averages about 0.31. The antisymmetric one vanishes on the diagonal and sits near `(¼, ¾)` and `(¾, ¼)`, where `xy ≈ 0.19`.

#### Exercises

**Exercise 11.11.** In Example 11.14, compute the good zeroth-order states, and explain why the third state does not affect the first-order shifts.

<details><summary>Answer</summary>

For the eigenvalue `0.483`, the first row `(0.2 − 0.483)c₁ + 0.5c₂ = 0` gives `c₂/c₁ = 0.566`. For `−0.683` it gives `c₂/c₁ = −1.766`. After normalization the good states are `0.870|1⟩ + 0.493|2⟩` (shift `+0.483λ`) and `0.493|1⟩ − 0.870|2⟩` (shift `−0.683λ`). The third state lies at a finite distance 1, so its coupling enters through a term `|V_3a|²/(0 − 1)`, second order in `λ`.

</details>

**Exercise 11.12.** In the square box with `V = λxy`, the level `(1, 3)`/`(3, 1)` is also doubly degenerate. Predict its first-order splitting, then check with the grid.

<details><summary>Answer</summary>

The off-diagonal element is `⟨1|x|3⟩⟨3|y|1⟩`, and `⟨1|x|3⟩ = 0` because `1 + 3` is even: both box states are symmetric about `x = ½`, and `x − ½` is antisymmetric. The diagonal elements are `⟨1|x|1⟩⟨3|y|3⟩ = ¼`. So both states shift by `¼` and the degeneracy is *not* lifted at first order. The grid gives `0.250000` for both. The splitting appears only at second order.

</details>

### 11.3.2 The Linear Stark Effect in Hydrogen

An atom in a uniform electric field `F` along `z` acquires the potential energy `V = eFz` (the field's electrostatic potential is `φ = −Fz`, and the electron's charge is `−e`, so its potential energy is `(−e)φ = eFz`). The resulting shift is the **Stark effect**. For most atoms it is quadratic in `F`; for excited hydrogen it is linear, because of the `l`-degeneracy of [§10.2.3](10-hydrogen.md#1023-accidental-degeneracy).

#### Selection Rules from Parity and L_z

The `n = 2` level is fourfold degenerate (without spin): `2s`, `2p₀`, `2p₊₁`, `2p₋₁`, all at `−1/8` hartree. Degenerate theory needs the 4 × 4 matrix of `z` there, and two rules say which elements vanish.

- **Parity.** Inversion `r → −r` sends `z` to `−z`, and a state of angular momentum `l` has parity `(−1)^l`. So `⟨a|z|b⟩` vanishes unless `a` and `b` have *opposite* parity: `⟨2s|z|2s⟩ = ⟨2p|z|2p⟩ = 0`.
- **Rotations about z.** `z` commutes with `L_z`, so by the theorem of [§11.3.1](#1131-when-the-denominators-vanish) it cannot connect different `m`. Only `⟨2s|z|2p₀⟩` survives.

The one surviving element factors into a radial and an angular integral. With `R₂₀ = (1/√2)(1 − r/2)e^{−r/2}` and `R₂₁ = r e^{−r/2}/(2√6)` from [§10.2.2](10-hydrogen.md#1022-the-radial-functions) (atomic units), and `z = r cos θ`,

    ∫₀^∞ R₂₀ R₂₁ r³ dr = (1/(4√3)) ∫₀^∞ (1 − r/2) r⁴ e^{−r} dr = (1/(4√3))(4! − 5!/2) = −3√3,
    ⟨Y₀₀|cos θ|Y₁₀⟩ = 1/√3,

so `⟨2s|z|2p₀⟩ = −3a₀`. The sign follows the sign conventions of the radial functions; only the magnitude is physical.

**Example 11.16** (Selection rules in the n = 2 shell). The module builds the matrix from `hydrogen_z_matrix_element`, which computes the radial integral by quadrature from `hydrogen_radial_function` and the angular integral from the spherical harmonics of [§9.2.2](09-angular-momentum.md#922-the-spherical-harmonics):

```python
def stark_matrix_n2():
    basis = [(2, 0, 0), (2, 1, 0), (2, 1, 1), (2, 1, -1)]
    return np.array([[hydrogen_z_matrix_element(*a, *b) for b in basis] for a in basis])
```

```text
--- Example 11.16: Selection rules in the n = 2 shell
matrix of z in (2s, 2p0, 2p+1, 2p-1), units a0:
  +0.000000 -3.000000 +0.000000 +0.000000
  -3.000000 +0.000000 +0.000000 +0.000000
  +0.000000 +0.000000 +0.000000 +0.000000
  +0.000000 +0.000000 +0.000000 +0.000000
radial integral -3 sqrt3 = -5.196152, angular 1/sqrt3 = 0.577350, product -3.000000
```

Fourteen of the sixteen elements vanish, as the rules predicted, though the quadrature knows nothing of parity or `L_z`, and the surviving pair equals the hand result.

#### The Splitting of n = 2

Diagonalizing is now a 2 × 2 problem in the `2s`, `2p₀` corner. The eigenvalues of `z` are `−3a₀, 0, 0, +3a₀`, so the level splits into three:

    E = −1/8 hartree + eFa₀ × (−3, 0, 0, +3).

The shifted states are `(2s ± 2p₀)/√2`; the `2p±1` states do not move at first order.

**Example 11.17** (The linear Stark splitting of n = 2). The program diagonalizes the matrix and converts to millielectronvolts (`eFa₀` in eV is `F a₀` with `F` in V/m and `a₀` in m):

```text
--- Example 11.17: The linear Stark splitting of n = 2
eigenvalues of z (a0): -3.000000 +0.000000 +0.000000 +3.000000
  z = -3 a0: state = +0.707107 2s +0.707107 2p0
  z = +3 a0: state = +0.707107 2s -0.707107 2p0
  F = 1e+05 V/m: shifts +-3 e F a0 = +-0.0159 meV
  F = 1e+06 V/m: shifts +-3 e F a0 = +-0.1588 meV
  F = 1e+07 V/m: shifts +-3 e F a0 = +-1.5875 meV
  permanent dipole 3 e a0 = 2.5435e-29 C m = 7.625 D
```

At 1 MV/m, a strong laboratory field, the outer components move by `±0.1588 meV`. The good states have a lovely interpretation. The mixture `(2s + 2p₀)/√2` has `⟨z⟩ = −3a₀`: its charge cloud is centred three Bohr radii below the nucleus. It is an atom with a **permanent electric dipole moment** `3ea₀`, 7.6 debye (1 D = `3.336 × 10⁻³⁰ C m`), about four times that of a water molecule. A permanent dipole in a field has energy `−d·F`, linear in `F`. The field does not create the dipole; it selects the degenerate mixtures that already have one.

#### The Ground State: a Quadratic Effect

The `1s` ground state is non-degenerate, so its first-order shift is `eF⟨1s|z|1s⟩`, which parity makes zero. More generally, a non-degenerate state of a Hamiltonian with inversion symmetry has definite parity and no permanent dipole moment. The leading shift is second order:

    E⁽²⁾ = e²F² Σ_{m≠1s} |⟨m|z|1s⟩|² / (E_1s − E_m) = −½ α F²,

which defines the **polarizability** `α`: the field must *induce* a dipole `αF` by mixing in `p` states, and an induced dipole has energy `−½αF²`. The sum runs over all `p` states, bound and unbound, and is awkward to evaluate. A better way is to solve the first-order equation itself, `(H₀ − E_1s)|ψ⁽¹⁾⟩ = −z|1s⟩` (with `⟨1s|z|1s⟩ = 0`), as a differential equation. Because `z|1s⟩` has the angular shape of `Y₁₀`, so does `ψ⁽¹⁾`, which leaves one radial equation in the `l = 1` channel. Its exact solution (the method is Dalgarno and Lewis's) is `ψ⁽¹⁾ = −(r + r²/2) cos θ ψ_1s` in atomic units, and it gives `α = 9/2` in atomic units (`4πε₀ · 4.5a₀³` in SI).

**Example 11.18** (The ground state: no linear effect, a quadratic one). The program solves the radial first-order equation `[−½ d²/dr² + 1/r² − 1/r + ½]u = −r u_1s/√3` as a sparse linear system on a uniform grid, with `u_1s = 2r e^{−r}`. It reads off `E⁽²⁾ = ⟨1s|z|ψ⁽¹⁾⟩` and compares the shape of the solution with the closed form:

```text
--- Example 11.18: The ground state: no linear effect, a quadratic one
|<1s|z|1s>| < 1e-12 a0: True (parity)
first-order equation solved on a grid (20000 points to r = 40 a0): E2 = -2.250000 F^2, alpha = 4.500001 a0^3
  psi1 radial shape r^2 (1 + r/2) e^-r: max deviation 1.5e-07
  <1s|z|2p0> = 0.744936 a0; the 2p0 term alone gives alpha = 2|z12|^2/(E2 - E1) = 2.9596 (66%)
  at F = 1e6 V/m: 1s shift -2.32e-07 meV, n = 2 splitting +-0.1588 meV, ratio 6.9e+05
```

The polarizability comes out `4.5000` to six digits. The largest single term of the sum over states, from `2p₀`, gives only 66% of it; the rest comes from higher `p` states and the continuum of ionized states, which solving the equation includes automatically. At 1 MV/m the quadratic shift of `1s` is about 700,000 times smaller than the linear splitting of `n = 2`: degeneracy turns a tiny second-order effect into a large first-order one.

#### Exercises

**Exercise 11.13.** Why can the hydrogen ground state have no linear Stark effect? Would a hydrogen atom in its `2s` state, in a field too weak to mix in anything but `2p₀`, show one?

<details><summary>Answer</summary>

`⟨1s|z|1s⟩ = 0` by parity, and `1s` has no degenerate partner of opposite parity to mix with. The shift is second order, `−½αF²`, with `α = 9/2` in atomic units. The `2s` state is degenerate with `2p₀` (in the non-relativistic theory), so it does show a linear effect: it is not a good state in the field and splits into `(2s ± 2p₀)/√2`, which move by `∓3eFa₀`.

</details>

**Exercise 11.14.** Real hydrogen's `n = 2` level is not exactly degenerate: fine structure, whose size [§10.3.2](10-hydrogen.md#1032-lines-in-vacuum-and-in-air) computed (Example 10.17), lifts `2p₃/₂` by about `4.5 × 10⁻⁵ eV` above the pair `2s₁/₂`, `2p₁/₂`, which the Lamb shift separates by only about `4.4 × 10⁻⁶ eV`. Estimate the field above which the Stark splitting `6eFa₀` exceeds the fine-structure interval, and say what happens below it.

<details><summary>Answer</summary>

`6eFa₀ = 4.53 × 10⁻⁵ eV` gives `F ≈ 1.4 × 10⁵ V/m`. Above it the linear effect applies. Well below it the splitting acts as a gap `D` in the sense of Example 11.13, the coupling `3eFa₀` is small compared with it, and the shifts become quadratic, about `(3eFa₀)²/D`. The pair `2s₁/₂`, `2p₁/₂` stays degenerate under fine structure, so its mixing stays linear down to about `1.4 × 10⁴ V/m`, a field ten times weaker, and turns quadratic only below that.

</details>

## 11.4 The Variational Principle

The variational principle turns any trial wave function into a guaranteed upper bound on the ground energy, and rewards a better guess with a lower bound. This sub chapter proves it, shows why it gives good energies from mediocre wave functions, warns about what that hides, and ends with helium.

### 11.4.1 An Upper Bound from Any Trial State

The principle has a one-line proof, and its energy error is quadratic in the wave-function error.

#### The Bound and Its Proof

Let `|φ⟩` be any normalized state, the **trial state**. Expand it in the exact eigenstates of `H`, `|φ⟩ = Σ_n c_n|n⟩`, with `Σ|c_n|² = 1`. Then

    ⟨φ|H|φ⟩ − E₀ = Σ_n |c_n|² E_n − E₀ Σ_n |c_n|² = Σ_n |c_n|² (E_n − E₀) ≥ 0.

Every term is non-negative, because no `E_n` lies below the ground energy. Hence

    ⟨φ|H|φ⟩ ≥ E₀   for every normalized |φ⟩,

with equality only if `|φ⟩` is a ground state. The expectation value is a weighted average of the levels, with weights `|c_n|²`, and an average cannot be lower than its smallest member, as a class's average mark cannot be below its lowest mark. In practice: choose a family of trial states with parameters, and minimize `⟨H⟩` over them.

**Example 11.19** (Random trial states never beat the ground energy). The program takes a random 6 × 6 Hermitian matrix from `qm.random_hermitian` (seed 11) of [§7.2.1](07-two-level-systems.md#721-hermitian-operators) as a Hamiltonian, and evaluates `⟨H⟩` in 20,000 random normalized trial vectors:

```text
--- Example 11.19: Random trial states never beat the ground energy
6 x 6 random Hermitian H (seed 11): E0 = -3.516758, E5 = +1.796181, Tr H/6 = -0.617971
20000 random normalized trials: min <H> = -3.065952, mean -0.624127, max +1.507929
  fraction within 0.5 of E0: 0.0001
```

Every trial lies between the lowest and highest eigenvalues, as the weighted-average argument requires. But random states average to `Tr H/6`, the middle of the spectrum, and only one in 10,000 comes within 0.5 of `E₀`. The principle guarantees a bound, not a good one; a good bound needs a trial built with physical insight.

#### Stationarity: Why Crude Trials Give Good Energies

Suppose the trial state is the ground state plus a small error, `|φ⟩ ∝ |0⟩ + ε|χ⟩`, with `|χ⟩` normalized and orthogonal to `|0⟩`. Then `|c₀|² = 1/(1 + ε²)` and the excited weights add up to `ε²/(1 + ε²)`, so

    ⟨H⟩ − E₀ = ε² ⟨χ|H − E₀|χ⟩ / (1 + ε²) = O(ε²).

An error of order `ε` in the state produces an error of order `ε²` in the energy. The energy is **stationary** at the ground state, as height is at the bottom of a valley: a step `ε` away changes it only by `ε²`. A 10% error in the wave function costs about 1% in the energy. This is the strength of the variational principle and, as [§11.4.2](#1142-good-energy-poor-wave-function) shows, its danger.

**Example 11.20** (Stationarity: energy error ∝ ε², state error ∝ ε). Take the oscillator, `H = p²/2 + x²/2`, and the trial `|0⟩ + ε|2⟩`, normalized. With `E₂ − E₀ = 2`, the energy error is `2ε²/(1 + ε²)`:

```text
--- Example 11.20: Stationarity: energy error ~ eps^2, state error ~ eps
oscillator, trial |0> + eps|2> (normalized):
  eps = 0.1 : state error |phi - psi0| = 0.099627, energy error 0.01980198 (2 eps^2/(1 + eps^2) = 0.01980198)
  eps = 0.01: state error |phi - psi0| = 0.010000, energy error 0.00019998 (2 eps^2/(1 + eps^2) = 0.00019998)
```

Dividing the state error by ten divides the energy error by a hundred.

#### A Gaussian Trial for the Quartic Oscillator

For `H = p²/2 + ω²x²/2 + λx⁴` a natural trial is the Gaussian `φ ∝ e^{−ax²}`, with the width parameter `a` to be optimized. Its expectation values are standard Gaussian integrals: `⟨p²⟩ = a`, `⟨x²⟩ = 1/(4a)` and `⟨x⁴⟩ = 3/(16a²)`. Hence

    E(a) = a/2 + ω²/(8a) + 3λ/(16a²),

which the module evaluates as `gaussian_trial_energy` and minimizes in `gaussian_variational_ground`. A narrow Gaussian has a large kinetic energy (the uncertainty principle of [§3.3.2](03-uncertainty.md#332-robertsons-inequality)), a wide one samples the steep walls, and the optimum balances the two. For the pure quartic, `ω = 0` and `λ = 1`, the condition `dE/da = ½ − 3/(8a³) = 0` gives `a³ = 3/4`, and then

    E* = (3/4)^{4/3} = 0.681420.

**Example 11.21** (A Gaussian trial for the quartic oscillator). The exact energies come from `quartic_oscillator_levels`, which for the pure quartic uses a basis of frequency `Ω = 2λ^{1/3}`:

```text
--- Example 11.21: A Gaussian trial for the quartic oscillator
H = p^2/2 + x^4: a* = 0.908560, E* = 0.681420, exact 0.667986 (+2.01%)
  (3/4)^(1/3) = 0.908560, (3/4)^(4/3) = 0.681420
  <T> = a/2 = 0.454280, <V> = 3/(16a^2) = 0.227140
H = p^2/2 + x^2/2 + 0.1 x^4: a* = 0.610598, E* = 0.560307, exact 0.559146 (+0.21%)
```

One parameter gets within 2.0% of the pure quartic's ground energy, from above as promised. At `λ = 0.1` the bound is within 0.21%, an error nine times smaller than second-order perturbation theory's (Example 11.9), with no risk of divergence. At the optimum `⟨T⟩ = 2⟨V⟩`: the **virial theorem** for an `x⁴` potential, which the exact state also obeys, because the best width of any family closed under rescaling balances the two terms as the true state does (Exercise 11.17).

#### Many Parameters: the Basis as a Variational Family

A trial with more parameters can only do better, because it contains the old family. The most powerful family is linear: `|φ⟩ = Σ_{j<N} c_j|j⟩` in a fixed basis. Minimizing `⟨H⟩` over the coefficients means finding the lowest eigenvalue of the `N × N` matrix `⟨i|H|j⟩`, so the diagonalizations of Example 11.9 were variational all along. This is the **Rayleigh–Ritz method**: each added basis state enlarges the family, so the lowest eigenvalue falls towards `E₀` but never below it, provided the matrix elements are exact (hence the padding in `quartic_oscillator_levels`).

**Example 11.22** (Many parameters: the basis as a variational family). For the pure quartic in a basis of frequency `Ω = 2`:

```text
--- Example 11.22: Many parameters: the basis as a variational family
H = p^2/2 + x^4 in the first N oscillator states (Omega = 2):
  N =  1: E = 0.687500000   above exact by 1.95e-02
  N =  3: E = 0.680159736   above exact by 1.22e-02
  N =  5: E = 0.668530268   above exact by 5.44e-04
  N =  9: E = 0.668030820   above exact by 4.46e-05
  N = 17: E = 0.667986318   above exact by 5.85e-08
  N = 33: E = 0.667986259   above exact by 6.29e-13
```

The bounds fall monotonically to the exact value. The one-state "basis" is a Gaussian with the unoptimized width `a = Ω/2 = 1`, so its `E(1) = 1/2 + 3/16 = 0.6875` lies above Example 11.21. Thirty-three states give twelve digits. The finite-difference grid is different ([§5.4.2](05-harmonic-oscillator.md#542-not-variational-and-what-comes-next); the computational-physics book, §11.2.2): it changes the operator rather than restricting the state, and its levels lie *below* the truth.

#### Exercises

**Exercise 11.15.** Use the trial `e^{−αr²}` for the hydrogen ground state (atomic units). With `⟨T⟩ = 3α/2` and `⟨−1/r⟩ = −2√(2α/π)`, find `α*` and the bound on `E₀`.

<details><summary>Answer</summary>

`E(α) = 3α/2 − 2√(2α/π)`. Setting `dE/dα = 3/2 − √(2/(πα)) = 0` gives `α* = 8/(9π) = 0.282942`, where `E = −4/(3π) = −0.424413` hartree, 15% above the exact `−½`. The Gaussian lacks the cusp at the nucleus and has too thin a tail.

</details>

**Exercise 11.16.** Use the trial `ψ = √a e^{−a|x|}` for the harmonic oscillator `p²/2 + x²/2`. Show that `E(a) = a²/2 + 1/(4a²)` and find the bound.

<details><summary>Answer</summary>

`⟨p²⟩ = a²` (the kink at the origin contributes nothing extra, because `ψ′` jumps but `|ψ′|²` stays finite) and `⟨x²⟩ = 1/(2a²)`. The minimum is at `a⁴ = ½`, with `E = 1/√2 = 0.707107`, 41% above the exact `½`. A wrong shape costs far more than a wrong width.

</details>

**Exercise 11.17.** Show that for any trial family `φ_s(x) = s^{−1/2}φ(x/s)` and `H = p²/2 + |x|^q`, the optimal `s` satisfies `2⟨T⟩ = q⟨V⟩`. Check it for Example 11.21.

<details><summary>Answer</summary>

Rescaling gives `⟨T⟩_s = T₁/s²` and `⟨V⟩_s = V₁s^q`. Setting the derivative with respect to `s` to zero gives `−2T₁/s³ + qV₁s^{q−1} = 0`, so `2⟨T⟩ = q⟨V⟩`. For `q = 4`: `⟨T⟩ = 2⟨V⟩`, and Example 11.21 has `0.454280 = 2 × 0.227140`.

</details>

### 11.4.2 Good Energy, Poor Wave Function

Because the energy is insensitive to small errors in the state, a good energy is weak evidence of a good state. This section measures how weak, globally and in the tails.

#### Overlap and Eckart's Inequality

The global measure of a trial's quality is its overlap with the exact ground state, the **fidelity** `F = |⟨0|φ⟩|²`. The energy error bounds `1 − F`: from the weighted average, `⟨H⟩ − E₀ = Σ_{n≥1}|c_n|²(E_n − E₀) ≥ (E₁ − E₀)Σ_{n≥1}|c_n|² = (E₁ − E₀)(1 − F)`, so

    1 − F ≤ (⟨H⟩ − E₀) / (E₁ − E₀).

This is **Eckart's inequality**. For an even trial the odd levels carry no weight, and `E₁` can be replaced by the first excited even level `E₂`. A small energy error forces a large overlap, but only in proportion to the gap: a small gap can hide a poor state behind a good energy.

**Example 11.23** (Overlap and Eckart's inequality). The exact pure-quartic ground state comes from `quartic_ground_state_on_grid`, which diagonalizes the course's finite-difference Hamiltonian on 3,000 points of `[−6, 6]`:

```text
--- Example 11.23: Overlap and Eckart's inequality
pure quartic levels: E0 = 0.667986, E1 = 2.393644, E2 = 4.696795
grid ground state (3000 points, L = 12): E0 = 0.667985
|<trial|exact>|^2 = 0.99842, infidelity 0.00158
Eckart bound (E* - E0)/(E2 - E0) = 0.00333; with E1 instead: 0.00778
```

The infidelity 0.00158 respects Eckart's bound of 0.00333. By this global measure the Gaussian is an excellent wave function. (The grid energy lies `1.5 × 10⁻⁶` below the basis value, the finite-difference error that the computational-physics book, §11.2.2, explains.)

#### The Tails

A global overlap hides local failures. Far from the origin both functions are tiny, so a trial can be wrong there by orders of magnitude at almost no cost in overlap or energy. The Gaussian decays as `e^{−ax²}`. The exact state, where `x⁴ > E`, decays as the WKB form of [§6.4.2](06-tunneling.md#642-the-wkb-approximation), `ψ ∝ κ^{−1/2} e^{−∫κ dx}` with `κ = √(2(x⁴ − E))`, which at large `x` behaves as `e^{−√2|x|³/3}`. A cubic beats a quadratic in the exponent, so the Gaussian's tail is far too fat.

**Example 11.24** (The tails: where the Gaussian is wrong). The program compares densities at a few points and the probability of finding the particle beyond `|x| = 2`:

```text
--- Example 11.24: The tails: where the Gaussian is wrong
P(|x| > 2): exact 1.320e-05, trial 1.381e-04 (x10.5)
  x     exact |psi|^2   trial |psi|^2   ratio
  0.0   7.0575e-01      7.6053e-01      1.08
  1.0   1.4019e-01      1.2283e-01      0.876
  2.0   8.2967e-05      5.2511e-04      6.33
  3.0   7.2661e-13      5.9415e-08      8.18e+04
  psi(3)/psi(2.5): grid 4.0415e-03, WKB 4.0158e-03, exp(-sqrt2 (3^3 - 2.5^3)/3) = 4.6905e-03
```

The trial puts 10.5 times too much probability beyond `|x| = 2`, and at `x = 3` its density is 80,000 times too large, yet it is only 2% off in energy and 0.16% in overlap. The last line checks the exact tail: WKB with its prefactor matches the grid to 0.6% between `x = 2.5` and 3, while the bare exponential is off by 16% there.

Many observables live in the tails: tunnelling rates ([Chapter 6](06-tunneling.md)), the chance of finding an electron far from its nucleus, overlaps between neighbouring atoms in a solid. An energy-optimized trial says little about them, like a suit fitted at the chest and waist only, perfect where it was measured and absurd at the sleeves.

#### Exercises

**Exercise 11.18.** Repeat Eckart's argument for an even trial state, and explain why `E₂` may replace `E₁`. Which bound does the program print with `E₁`, and why is it weaker?

<details><summary>Answer</summary>

The eigenstates are even or odd, an even trial has `c_n = 0` for odd `n`, and the lowest other level with weight is `E₂`. Then `⟨H⟩ − E₀ ≥ (E₂ − E₀)(1 − F)`. With `E₁` the denominator is smaller, `1.73` against `4.03`, so the bound `0.00778` is weaker than `0.00333`.

</details>

**Exercise 11.19.** Would a trial `e^{−b|x|³}` improve the tail? Would it necessarily improve the energy?

<details><summary>Answer</summary>

Its tail has the right exponent for `b = √2/3`, so the tail would improve. The energy need not: it is decided by the bulk of the state near the centre, where `e^{−b|x|³}` is too flat. A family containing both, such as `e^{−ax² − b|x|³}`, contains the Gaussian and can only lower the energy.

</details>

### 11.4.3 Helium: From Perturbation Theory to Experiment

Helium is the simplest atom beyond hydrogen's exact solution. Its ground-state energy, the sum of its two ionization energies, is measured to many digits. This section climbs towards it by the methods of this chapter.

#### First-Order Perturbation Theory

In atomic units the helium Hamiltonian, with nuclear charge `Z = 2` and the nucleus treated as infinitely heavy, is

    H = −½∇₁² − ½∇₂² − Z/r₁ − Z/r₂ + 1/r₁₂,

where `r₁₂ = |r₁ − r₂|`. Without the repulsion `1/r₁₂`, each electron sits in the hydrogen-like `1s` orbital `φ_Z`, with `φ_ζ(r) = √(ζ³/π) e^{−ζr}`, of energy `−Z²/2`, so the unperturbed energy is `−Z² = −4` hartree. Treat `1/r₁₂` as the perturbation. The first-order shift is the average repulsion of two overlapping `1s` clouds, a classic integral, `⟨1/r₁₂⟩ = 5Z/8`, so

    E ≈ −Z² + 5Z/8 = −2.75 hartree.

**Example 11.25** (Helium at first order). The program evaluates `helium_variational_energy(2.0)` and checks `⟨1/r₁₂⟩` by the Hartree integral of the third topic:

```text
--- Example 11.25: Helium at first order
E(0) = -Z^2 = -4 hartree = -108.85 eV (no repulsion)
<1/r12> at zeta = Z = 2: 5Z/8 = 1.250 hartree = 34.01 eV
first order: -2.750000 hartree = -74.83 eV; measured -79.005 eV
  <1/r12> by the Hartree integral on the log grid: 1.250002
```

Ignoring the repulsion is off by 30 eV. First order recovers most of that but is still 4.2 eV short: the perturbation is over 40% of the total energy, hardly small.

#### Screening: the Best Exponent

Each electron partly shields the nucleus from the other, so each should see a charge smaller than 2. Take the product of two `1s` orbitals with exponent `ζ` as a variational trial. The kinetic energy is `ζ²/2` per electron, the nuclear attraction `−Zζ` per electron, and the repulsion `5ζ/8`:

    E(ζ) = ζ² − 2Zζ + 5ζ/8,      dE/dζ = 0  ⇒  ζ* = Z − 5/16 = 27/16,      E* = −(27/16)² = −2.847656 hartree.

`ζ = Z` is first-order perturbation theory, a member of the family, so it must lie higher. The optimum `27/16 < 2` measures **screening**: each electron sees the nucleus through the other's charge cloud.

**Example 11.26** (Screening: the best exponent). The program minimizes `helium_variational_energy` numerically and checks the parts:

```text
--- Example 11.26: Screening: the best exponent
zeta* = 1.687500 (27/16 = 1.687500), E* = -2.847656 hartree = -77.49 eV
  parts at zeta*: kinetic 2.847656, nuclear -6.750000, repulsion 1.054688
  <1/r12> by the Hartree integral: 1.054689 (5 zeta/8 = 1.054688)
```

The bound improves by 2.66 eV. The kinetic energy equals minus the total, the Coulomb virial theorem `⟨T⟩ = −E` that the exact state also obeys (Exercise 11.21).

#### Hartree–Fock: the Best Single Orbital

Why stop at a hydrogenic shape? Let the common orbital `φ(r)` take *any* radial shape and minimize over all shapes. The condition is a Schrödinger equation for each electron in the nuclear potential plus the electrostatic potential of the other's charge cloud:

    [−½∇² − Z/r + V_H(r)] φ = ε φ,      V_H(r) = ∫ |φ(r′)|² / |r − r′| d³r′.

The potential depends on the orbital it determines, so the equation is iterated until input and output agree: a **self-consistent** solution. For `1s²` this **Hartree–Fock** solution is the best state of the form `φ(r₁)φ(r₂)`. The module's `helium_hartree` solves it on the logarithmic grid of [§10.4.1](10-hydrogen.md#1041-the-logarithmic-grid) with `radial_levels_log`; its `hartree_potential` gets `V_H` from the radial density `ρ = u²` by Gauss's law, charge inside plus charge outside:

```python
def hartree_potential(r, dx, density):
    w = density * r * dx                                    # ρ dr on the log grid
    inner = np.cumsum(w) - w / 2
    outer = np.cumsum((w / r)[::-1])[::-1] - w / (2 * r)
    return inner / r + outer
```

The total energy is `E = 2ε − J`, `J = ⟨1/r₁₂⟩`: each orbital energy contains the repulsion, so `2ε` counts it twice.

**Example 11.27** (Hartree–Fock: the best single orbital). The grid error is `O(dx²)`, so the program runs two grids and combines them by Richardson's extrapolation, `(4E_fine − E_coarse)/3`:

```text
--- Example 11.27: Hartree-Fock: the best single orbital
helium_hartree, 4000 intervals: E = -2.8616836, eps = -0.917955
helium_hartree, 8000 intervals: E = -2.8616809, eps = -0.917955
Richardson (4 E_8000 - E_4000)/3: E_HF = -2.8616800 hartree = -77.87 eV, eps_1s = -0.91796
  Koopmans: -eps_1s = 24.98 eV vs measured first ionization 24.59 eV
```

The extrapolated `−2.8616800` hartree matches the Hartree–Fock limit of Clementi and Roetti (1974) to `10⁻⁸`, 0.38 eV below the screened trial. By Koopmans' theorem, `−ε` approximates the energy to remove one electron: 24.98 eV against the measured 24.59 eV.

#### Correlation Energy and Experiment

Hartree–Fock is the best product of one orbital for both electrons, and it still lies above the exact non-relativistic energy, `−2.903724` hartree, computed with trial functions that depend explicitly on `r₁₂`. The difference,

    E_corr = E_exact − E_HF = −0.04204 hartree = −1.144 eV,

is the **correlation energy**. In a product state each electron moves in the *average* field of the other. Real electrons avoid each other: when one is left of the nucleus, the other prefers the right, and a product state cannot express that. Two dancers who know only each other's average position collide more often than two who watch each other.

**Example 11.28** (Correlation energy and the measured energy). The ladder ends with experiment, the two ionization energies 24.587 and 54.418 eV:

```text
--- Example 11.28: Correlation energy and the measured energy
  zeroth order (no repulsion)  -4.000000 hartree  -108.846 eV
  first order, zeta = 2        -2.750000 hartree   -74.831 eV
  variational, zeta = 27/16    -2.847656 hartree   -77.489 eV
  Hartree-Fock                 -2.861680 hartree   -77.870 eV
  exact nonrelativistic        -2.903724 hartree   -79.014 eV
  measured                     -2.903386 hartree   -79.005 eV
correlation energy E_exact - E_HF = -0.04204 hartree = -1.144 eV
measured - exact nonrelativistic = +0.0092 eV
```

Each rung below the first is an upper bound, and each lies below the one before, because each trial family contains the previous one. The correlation energy is only 1.4% of the total, but 1.1 eV is a chemical bond energy, so chemistry cannot ignore it. The last 0.009 eV comes mainly from the nuclear motion and relativity, outside this book's Hamiltonian.

#### Exercises

**Exercise 11.20.** Apply the helium trial with `Z = 1` to the hydride ion H⁻. Does it predict a bound ion?

<details><summary>Answer</summary>

`ζ* = 1 − 5/16 = 11/16` and `E = −(11/16)² = −0.472656` hartree. This is above the `−0.5` hartree of a hydrogen atom plus a free electron at rest, so the trial predicts no bound H⁻. Yet H⁻ is bound. A product of identical orbitals cannot describe one tight and one loose electron, which is the correlation that binds it.

</details>

**Exercise 11.21.** Show that at `ζ*` the kinetic energy equals `−E*` for any `Z`, and explain why the same holds for the exact state.

<details><summary>Answer</summary>

`⟨T⟩ = ζ²` and `E* = −ζ*²`, since `E(ζ) = ζ² − (2Z − 5/8)ζ` is minimal at `ζ* = Z − 5/16`, where `E* = ζ*² − 2ζ*·ζ* = −ζ*²`. For any Hamiltonian in which every potential term is Coulombic (scaling as `1/r`), rescaling the exact state cannot lower its energy, and the same argument as Exercise 11.17 gives `2⟨T⟩ = −⟨V⟩`, hence `⟨T⟩ = −E`.

</details>

## Further reading

- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press, 2018.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- R. Shankar, *Principles of Quantum Mechanics*, 2nd ed., Springer, 1994.
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic Theory*, 3rd ed., Pergamon Press, 1977.
- C. M. Bender and T. T. Wu, *Anharmonic oscillator*, Physical Review, 1969.
- C. M. Bender and T. T. Wu, *Anharmonic oscillator. II. A study of perturbation theory in large order*, Physical Review D, 1973.
- F. J. Dyson, *Divergence of perturbation theory in quantum electrodynamics*, Physical Review, 1952.
- E. Clementi and C. Roetti, *Roothaan–Hartree–Fock atomic wavefunctions*, Atomic Data and Nuclear Data Tables, 1974.
- C. M. Bender and S. A. Orszag, *Advanced Mathematical Methods for Scientists and Engineers*, McGraw-Hill, 1978.
