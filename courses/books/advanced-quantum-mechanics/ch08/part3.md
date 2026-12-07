
## 8.3 Imaginary Time and Statistical Mechanics

Sums of phases cancel, and a computer must resolve every oscillation. Replace `t` by `−iτ` and every phase becomes a positive weight, so that the path integral becomes a Boltzmann sum over the configurations of a chain. This sub chapter makes the rotation (Section 8.3.1), builds the transfer matrix (Section 8.3.2), and extracts ground states and tunnelling splittings (Section 8.3.3). Units are `ħ = m = ω = 1`, with `k_B = 1`, so `β = 1/T`.

### 8.3.1 Rotating to Imaginary Time

#### The Euclidean Action

Put `t = −iτ` with `τ` real. The evolution operator becomes `e^{−Hτ/ħ}`, a real, positive operator that damps each energy component by `e^{−E_nτ/ħ}` instead of turning its phase. In the action, `dt = −i dτ` and `ẋ = i dx/dτ`, so

    iS/ħ = (i/ħ)∫(½mẋ² − V)dt  →  −(1/ħ)∫(½m(dx/dτ)² + V)dτ = −S_E/ħ.

The **Euclidean action** `S_E` has kinetic and potential terms of the *same* sign. For `V ≥ 0` it is positive, so the weight `e^{−S_E/ħ}` lies between 0 and 1 and favours smooth paths where `V` is small. "Euclidean" refers to the metric: `t → −iτ` (a Wick rotation) turns the Minkowski interval into a Euclidean one.

The free Euclidean slice `√(m/(2πħε)) e^{−m(Δx)²/(2ħε)}` is the transition density of a random walk with step variance `ħε/m`, so the Euclidean free path integral is Brownian motion, and with a potential it is Brownian motion with a killing rate `V/ħ`. That the imaginary-time Schrödinger equation, a heat equation with a sink, is solved by an average over Brownian paths is the **Feynman–Kac formula** (Kac 1949).

The two forms compare as follows:

| | Real time | Imaginary time |
|---|---|---|
| operator | `e^{−iHt/ħ}`, unitary | `e^{−Hτ/ħ}`, positive |
| path weight | `e^{iS/ħ}`, modulus 1 | `e^{−S_E/ħ}`, between 0 and 1 |
| free slice | Fresnel, oscillating | Gaussian, a random-walk step |
| what it computes | dynamics, interference | ground state, thermodynamics |
| mathematical status | limit of slices only | a true (Wiener) integral |

**Example 8.13** (The Euclidean kernel as a sum over levels). The oscillator's Euclidean kernel is Mehler's with `sin → sinh` and `cos → cosh`, as `euclidean_oscillator_kernel` returns. Inserting energy eigenstates, it must equal `Σ_n e^{−τ(n+½)}ψ_n(x_b)ψ_n(x_a)`. The program sums 81 Hermite functions, computed by their three-term recurrence, and checks that the kernel is positive on a `241 × 241` grid:

```text
--- Example 8.13: The Euclidean kernel as a sum over levels
  tau    x_b    x_a    closed form K_E      sum over 80 levels   all positive
  0.5   -0.5   +0.3   0.2868618141         0.2868618141         yes
  0.5   +0.0   +0.0   0.5526516684         0.5526516684
  3.0   -0.5   +0.3   0.1046700630         0.1046700630         yes
  3.0   +0.0   +0.0   0.1260440250         0.1260440250
tau = 3, x = 0: K_E = 0.126044; ground-state term e^(-3/2) psi_0(0)^2 = 0.125888
```

The closed form and the spectral sum agree to ten digits. At `τ = 3` the ground-state term alone gives 99.9% of `K_E(0, 0)`, since the excited terms are suppressed by `e^{−2τ}` or more. Long imaginary time filters out everything but the ground state.

#### The Partition Function from Closed Paths

Set `τ = βħ` and close the paths, `x(0) = x(βħ)`, by integrating the diagonal of the kernel. The result is the partition function of statistical mechanics:

    Z(β) = Tr e^{−βH} = ∫ K_E(x, x; βħ) dx = ∮ Dx e^{−S_E/ħ} = Σ_n e^{−βE_n}.

A quantum particle at temperature `T` is a closed loop of imaginary-time length `βħ`, a "ring polymer" of beads tied by springs. At high temperature the ring is short and shrinks to a point: the particle is classical. At low temperature it is long and floppy and explores the ground-state wave function. For the oscillator, `Z = Σe^{−β(n+½)} = 1/(2 sinh(β/2))`, and the mean energy is `⟨E⟩ = −∂ ln Z/∂β = ½ coth(β/2)`.

**Example 8.14** (The partition function from closed paths). At `β = 2`, the program computes `Z` three ways: the closed form, the sum over levels, and the trace of the Euclidean kernel by quadrature. It then differentiates `ln Z` numerically:

```text
--- Example 8.14: The partition function from closed paths
beta = 2 (hbar omega = 1):
  Z = 1/(2 sinh 1) = 0.42545906   sum of e^(-beta E_n) = 0.42545906   integral of K_E(x, x; beta) dx = 0.42545906
  <E> = coth(1)/2 = 0.65651764   -d ln Z/d beta (finite difference) = 0.65651764
  <E> = 1/2 + 1/(e^beta - 1) = 0.5 + 0.15651764: zero point plus Bose occupation
```

`Z = 0.42546` and `⟨E⟩ = 0.65652`. The last line is the zero-point energy plus Planck's occupation `1/(e^β − 1)` (the quantum mechanics book, §1.1.2), recovered from closed loops.

#### Exercises

**Exercise 8.17.** Show that `Z → 1/β` (with `ħω = 1`) at high temperature, the classical partition function `∫dx dp e^{−βH}/(2πħ)`, and find the first quantum correction. Evaluate at `β = 0.1`.

<details><summary>Answer</summary>

`2 sinh(β/2) = β(1 + β²/24 + …)`, so `Z = (1/β)(1 − β²/24 + …)`. Classically, `∫dx dp e^{−β(p² + x²)/2}/(2π) = (2π/β)/(2π) = 1/β`. At `β = 0.1`: `Z = 9.99583`, against `10(1 − 0.01/24) = 9.99583`.

</details>

**Exercise 8.18.** Why `t = −iτ` and not `t = +iτ`?

<details><summary>Answer</summary>

`H` is bounded below but not above, so only `e^{−Hτ/ħ}` is bounded for `τ > 0`; in the path integral the same choice gives the weight `e^{−S_E/ħ}` with `S_E` bounded below, and the integrals converge. The opposite rotation gives `e^{+S_E/ħ}`, and every integral diverges. The damping `δ` of Example 8.2 is an infinitesimal step of the same rotation.

</details>

### 8.3.2 The Transfer Matrix

#### One Slice as a Matrix

On a grid of points `x_i` with spacing `h`, one Euclidean slice of length `Δτ` is a matrix:

    T_ij = h √(m/(2πħΔτ)) exp{−[m(x_i − x_j)²/(2Δτ) + Δτ(V(x_i) + V(x_j))/2]/ħ}.

The sliced path integral over closed paths is then a trace, `Z ≈ Tr Tᴺ` with `NΔτ = βħ`. This is the method of Creutz and Freedman (1981). `T` is real, symmetric and positive, so it has real eigenvalues `λ_0 > λ_1 > …`, and

    Z = Σ_n λ_nᴺ,     E_n(Δτ) = −(ħ/Δτ) ln λ_n.

The name comes from the Ising model, whose partition function the computational-physics book, §10.1.2, wrote as the trace of a power of a row-to-row transfer matrix. Here the rows are time slices and the spins are positions: a quantum particle is a classical chain in one more dimension. The module builds `T` from the formula:

```python
kin = mass * (x[:, None] - x[None, :]) ** 2 / (2 * dtau)
return h * np.sqrt(mass / (2 * np.pi * hbar * dtau)) * np.exp(
    -(kin + dtau * (v[:, None] + v[None, :]) / 2) / hbar)
```

and `transfer_matrix_spectrum` diagonalizes it on 301 points of `[−8, 8]`.

**Example 8.15** (E_0 from the transfer matrix). For the oscillator, the lowest eigenvalue gives `E₀(Δτ)`, compared here with a closed form derived in the next topic:

```text
--- Example 8.15: E_0 from the transfer matrix
Euclidean transfer matrix, V = x^2/2, grid 301 points on [-8, 8]:
   dtau    E_0 = -ln(lambda_0)/dtau   arccosh(1 + dtau^2/2)/(2 dtau)   E_0 - 1/2    ratio
   0.40   0.4967252759               0.4967252759                   -3.2747e-03
   0.20   0.4991703945               0.4991703945                   -8.2961e-04   3.9473
   0.10   0.4997919007               0.4997919007                   -2.0810e-04   3.9866
   0.05   0.4999479313               0.4999479313                   -5.2069e-05   3.9966
```

The transfer matrix gives `E₀` to ten digits of the closed form, and `E₀ − ½` falls by 4 per halving of `Δτ`: at `Δτ = 0.05` it is `−5.2069 × 10⁻⁵`, against `−Δτ²/48 = −5.2083 × 10⁻⁵`. The grid adds no visible error, since the rectangle rule is spectrally accurate for the smooth Gaussian kernel; in real time it would have to resolve oscillations of wavelength `2πħε/(m|Δx|)`.

#### The Lattice Oscillator in Imaginary Time

The closed form comes from the same argument as Section 8.2.2. One Euclidean slice of the oscillator has the exponent `−[(1/(2Δτ) + Δτ/4)(x² + y²) − xy/Δτ]`, and the Euclidean Mehler kernel of a lattice oscillator has `−Mω̃[(x² + y²) cosh ω̃Δτ − 2xy]/(2 sinh ω̃Δτ)`. Matching gives

    cosh(ω̃Δτ) = 1 + ω²Δτ²/2,     M = m sinh(ω̃Δτ)/(ω̃Δτ).

So `T` *is* the Euclidean propagator of an oscillator of frequency `ω̃`, and its eigenvalues are exactly `e^{−(n+½)ω̃Δτ}`. Every level of the lattice is `E_n(Δτ) = (n + ½)ħω̃`, and

    E₀(Δτ) = (ħ/(2Δτ)) arccosh(1 + ω²Δτ²/2) = ħω/2 − ħω³Δτ²/48 + O(Δτ⁴).

In imaginary time the lattice frequency is *lower* than `ω` (`ω̃ = ω(1 − ω²Δτ²/24 + …)`); in real time it was higher. Both follow from one formula, `cos → cosh` under the rotation.

**Example 8.16** (The whole lattice ladder at a coarse step). At `Δτ = 0.5` the corrections are large enough to see in every level:

```text
--- Example 8.16: The whole lattice ladder at a coarse step
dtau = 0.5: omega~ = arccosh(1.125)/0.5 = 0.98986585
   n    E_n (transfer matrix)   (n + 1/2) omega~   n + 1/2
   0    0.49493292              0.49493292         0.5
   1    1.48479877              1.48479877         1.5
   2    2.47466462              2.47466462         2.5
   3    3.46453046              3.46453046         3.5
E_0 = 0.49493;  1/2 - dtau^2/48 = 0.494792;  with + 3 dtau^4/1280: 0.494938
spacing E_1 - E_0 = 0.989866: even, but below 1
```

`E₀(0.5) = arccosh(1.125) = 0.49493`, against `0.494792` from the `Δτ²` term; the `Δτ⁴` term is visible (Exercise 8.20). The ladder is perfectly even, with spacing `ω̃ = 0.98987`: an exact oscillator of a slightly wrong frequency.

#### Exercises

**Exercise 8.19.** The 301-point grid has `h = 0.053`. Run `transfer_matrix_spectrum` at `Δτ = 0.001`. What goes wrong, and why?

<details><summary>Answer</summary>

The program finds `E₀ = −1.27` instead of `0.5000`. The Gaussian `e^{−(x_i − x_j)²/(2Δτ)}` has width `√Δτ = 0.032`, smaller than `h`, so the rectangle rule no longer integrates it: its relative error is of order `e^{−2π²Δτ/h²} ≈ 9 × 10⁻⁴`, and dividing `ln λ` by the tiny `Δτ` amplifies that into an `O(1)` error in the energy. The rule of thumb is `h ≲ √Δτ/2`: refining in time requires refining in space.

</details>

**Exercise 8.20.** Find the `Δτ⁴` term of `E₀(Δτ)` and evaluate the expansion at `Δτ = 0.5`.

<details><summary>Answer</summary>

`cosh 2a = 1 + 2 sinh²a`, so `arccosh(1 + u²/2) = 2 asinh(u/2) = u − u³/24 + 3u⁵/640 − …`, using `asinh z = z − z³/6 + 3z⁵/40`. Dividing by `2u`: `E₀ = ½ − u²/48 + 3u⁴/1280 − …`. At `u = 0.5`: `0.5 − 0.0052083 + 0.0001465 = 0.494938`, within `5 × 10⁻⁶` of the exact `0.494933`.

</details>

### 8.3.3 Ground States and Tunnelling from Long Imaginary Times

#### E₀ from the Partition Function

As `β → ∞`, `Z = e^{−βE₀}(1 + e^{−β(E₁−E₀)} + …)`, so

    E₀ = −lim_{β→∞} (1/β) ln Z.

The free energy per `β` tends to the ground-state energy, with a correction that decays as the Boltzmann factor of the gap. For the oscillator, `−ln Z/β = ½ + ln(1 − e^{−β})/β` exactly.

**Example 8.17** (E_0 from the partition function). The program computes `Z = Tr Tᴺ` with `transfer_matrix_partition_function` at `Δτ = 0.025`:

```text
--- Example 8.17: E_0 from the partition function
   beta   N    Z = Tr T^N (dtau = 0.025)   exact Z          -ln(Tr T^N)/beta   exact -ln Z/beta
    1.0   40    9.59544410e-01             9.59517376e-01   0.041297           0.041325
    2.0   80    4.25473611e-01             4.25459064e-01   0.427276           0.427293
    5.0  200    8.26472881e-02             8.26418349e-02   0.498635           0.498648
   10.0  400    6.73913037e-03             6.73825292e-03   0.499982           0.499995
   20.0  800    4.54117535e-05             4.53999299e-05   0.499987           0.500000
beta = 2, dtau = 0.01: Tr T^200 = 0.4254614 = lattice 1/(2 sinh(beta omega~/2)) = 0.4254614; Z = 0.4254591
```

The free energy approaches `½` as the excited states freeze out; at `β = 20` the transfer matrix gives the lattice `E₀(0.025) = ½ − 0.025²/48 = 0.499987`. At `β = 2` with 200 slices, `Tr T²⁰⁰ = 0.4254614` is exactly the lattice oscillator's `1/(2 sinh(βω̃/2))`, and differs from `Z = 0.4254591` by `O(Δτ²)`.

#### The Ground-State Density

The diagonal of the Euclidean kernel, divided by `Z`, is the probability density of finding the particle at `x` in thermal equilibrium:

    K_E(x, x; βħ)/Z = Σ_n e^{−βE_n}|ψ_n(x)|² / Σ_n e^{−βE_n}  →  |ψ₀(x)|²   as β → ∞.

In path language, it is the fraction of closed loops that pass through `x`. For the oscillator at `x = 0`, `K_E(0, 0; β) = 1/√(2π sinh β)`, and the ratio is `√(tanh(β/2)/π)`, which tends to `1/√π`.

**Example 8.18** (The ground-state density from closed paths). The program forms `Tᴺ` from the eigenvectors of `T` at `Δτ = 0.025`, reads its middle diagonal element, and compares with the closed form and with the classical Boltzmann density `√(β/2π)e^{−βx²/2}` at `x = 0`:

```text
--- Example 8.18: The ground-state density from closed paths
  beta   K_E(0,0)/Z closed form   transfer matrix (dtau = 0.025)   classical sqrt(beta/(2 pi))
   0.5   0.279213                 0.279221                         0.282095
   2.0   0.492365                 0.492380                         0.564190
  10.0   0.564164                 0.564186                         1.261566
beta -> infinity: |psi_0(0)|^2 = 1/sqrt(pi) = 0.564190
```

At `β = 10` the density is `0.564164` in closed form and `0.564186` from the transfer matrix, close to `1/√π = 0.564190`. At high temperature quantum and classical agree to 1%. At low temperature the classical density sharpens without limit, while the quantum one stops at `1/√π`: the loop cannot shrink below the zero-point size.

#### Tunnelling as an Imaginary-Time Path

In the double well `V = (x² − a²)²/(8a²)` of Chapter 7 (minima at `±a`, curvature 1 there, barrier `a²/8`), the two lowest levels are split by tunnelling. In imaginary time the potential enters `S_E` with a plus sign, so the stationary paths of `S_E` are classical motions in the *inverted* potential `−V`. In `−V` the minima become hilltops, and there is a path that leaves one hilltop at `τ = −∞` and arrives at the other at `τ = +∞`, with zero Euclidean energy, `½(dx/dτ)² = V`. For this potential it is the **instanton** or kink `x(τ) = a tanh(τ/2)`, and its action is

    S₀ = ∫(½ẋ² + V)dτ = ∫√(2V) dx = 2a²/3.

The splitting is proportional to `e^{−S₀/ħ}`. The dilute-instanton calculation of Chapter 7 gives `ΔE = (4a/√π)e^{−2a²/3}[1 − 71/(72S₀) + …]`. The transfer matrix gives the splitting directly as `E₁ − E₀ = −ln(λ₁/λ₀)/Δτ`, with no assumption about the path.

**Example 8.19** (Tunnelling as an imaginary-time path). For `a = 3`, the program integrates the kink's action, diagonalizes the transfer matrix (`Δτ = 0.05`, 401 points on `[−10, 10]`), and compares with `grid_energies` and the instanton formula:

```text
--- Example 8.19: Tunnelling as an imaginary-time path
double well V = (x^2 - a^2)^2/(8 a^2), a = 3: kink x(tau) = a tanh(tau/2)
Euclidean action of the kink: 6.00000000   S_0 = 2a^2/3 = 6.00000000
splitting E_1 - E_0: transfer matrix (dtau = 0.05) 0.013544   grid 0.013546
instanton (4a/sqrt pi) e^(-2a^2/3) = 0.016782;  with (1 - 71/(72 S_0)): 0.014024
E_0: transfer matrix 0.460339   grid 0.460383
```

The kink's action is `S₀ = 6`. The transfer matrix finds the splitting `0.013544`, against `0.013546` on a grid. The leading instanton formula is 24% high at this modest barrier, and its correction brings it within 4%; the transfer matrix contains every path and needs no such series.

#### Exercises

**Exercise 8.21.** Use `transfer_matrix_spectrum` for `H = p²/2 + x⁴` (`length=10.0`, `n_points=401`) at `Δτ = 0.02` and `0.01`, and Richardson-extrapolate. Compare with `grid_energies`.

<details><summary>Answer</summary>

The program finds `E₀ = 0.667916` and `0.667969`, and `(4 × 0.667969 − 0.667916)/3 = 0.667986`, equal to the grid value `0.667986`. Scaling `x = 2^{−1/6}y` turns `p²/2 + x⁴` into `2^{−2/3}(p_y² + y⁴)`, and the known ground energy `1.0603621` of `p² + y⁴` gives `2^{−2/3} × 1.0603621 = 0.667986`.

</details>

**Exercise 8.22.** Estimate the oscillator's gap `E₁ − E₀` from the partition function alone at `β = 10`.

<details><summary>Answer</summary>

`Z e^{βE₀} − 1 = e^{−βΔ} + e^{−2βΔ} + … ≈ e^{−βΔ}`, so `Δ ≈ −ln(Z e^{β/2} − 1)/β`. With `Z = 1/(2 sinh 5)` this gives `0.999995`; the small deficit is the `e^{−2βΔ}` term. Path-integral Monte Carlo codes extract gaps this way.

</details>
