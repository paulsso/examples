
## 5.2 Landau–Zener Transitions

A narrow avoided crossing is the generic place where the adiabatic theorem fails: a slow sweep carries the system around the bend, a fast one straight through. For the two-level model of a crossing the probability of jumping the gap is known exactly, and this sub chapter checks it by integrating the Schrödinger equation.

### 5.2.1 The Avoided Crossing as a Switch

The quantum mechanics book, §7.4.2, drew the avoided crossing as a static picture. Here the parameter is swept in time.

#### Diabatic and Adiabatic States

The model is

    H(t) = (αt/2)σ_z + Vσ_x,

with a **sweep rate** `α` (energy per unit time) and a constant **coupling** `V`. Without the coupling, `|↑⟩` and `|↓⟩` are eigenstates with energies `±αt/2`, two lines crossing at `t = 0`. These **diabatic** states keep their physical character (spin up, an electron on the left atom) through the crossing. With the coupling, the instantaneous eigenvalues are

    E_± = ±½√(α²t² + 4V²),

two branches of a hyperbola separated by at least `2V`. Their eigenvectors are the **adiabatic** states. Far before the crossing the lower adiabatic state is `|↑⟩` (whose energy `αt/2` is the lower one for `t < 0`); far after, it is `|↓⟩`. The lower adiabatic state changes its character while its energy stays smooth.

So the crossing is a switch. A slow sweep converts `|↑⟩` into `|↓⟩` along the lower adiabatic state; this **rapid adiabatic passage** inverts spins and atomic populations robustly, whatever the exact sweep rate. A fast sweep leaves the system in `|↑⟩`, which after the crossing is the *upper* adiabatic state: it has jumped the gap. Picture two straight roads crossing at grade, the diabatic states, replaced by two curved ramps that never touch, the adiabatic ones. A car taking the curve at a sensible speed follows it onto the other road; one going much too fast goes straight on.

**Example 5.7** (Diabatic and adiabatic states). The program diagonalizes `H(t)` for `α = 1`, `V = 0.5` at several times and prints the energies, the gap and the weight of the lower adiabatic state on `|↑⟩`, which should be `(1 − αt/√(α²t² + 4V²))/2`:

```text
--- Example 5.7: Diabatic and adiabatic states
H = (alpha t/2) sigma_z + V sigma_x, alpha = 1, V = 0.5
     t     E-          E+        gap      weight of lower state on |up>
   -4.0  -2.061553  +2.061553  4.123106   0.985071
   -1.0  -0.707107  +0.707107  1.414214   0.853553
   +0.0  -0.500000  +0.500000  1.000000   0.500000
   +1.0  -0.707107  +0.707107  1.414214   0.146447
   +4.0  -2.061553  +2.061553  4.123106   0.014929
```

The gap is smallest at the crossing, `2V = 1`. At `t = −4` the lower state is 98.5% `|↑⟩`, at `t = +4` 98.5% `|↓⟩`; the change of character happens in a window of a few `V/α` (Exercise 5.7), and only there must the sweep be slow.

#### The Adiabatic Parameter at the Crossing

Apply the adiabatic condition of [§5.1.2](05-geometric-phases.md#512-the-adiabatic-condition) at the narrowest point. At `t = 0`, `H = Vσ_x`, with eigenstates `|±⟩ = (|↑⟩ ± |↓⟩)/√2` and the gap `E₊ − E₋ = 2V`. The rate of change is `Ḣ = (α/2)σ_z`, and `σ_z` exchanges `|+⟩` and `|−⟩`, so `|⟨−|Ḣ|+⟩| = α/2`. The adiabatic parameter at the crossing is

    η = ħ(α/2)/(2V)² = ħα/(8V²).

The sweep is slow when `η ≪ 1`, that is `V² ≫ ħα/8`. The rule compares `α` with `V²/ħ`, not with `V`, because the dangerous region itself lasts only about `2V/α` (Exercise 5.8).

**Example 5.8** (The adiabatic parameter at the crossing). The program computes `η` from the eigenvectors of `H(0)` for `V = 0.5`, `α = 1`, and the probability of jumping the gap in the form `e^{−π/(4η)}` that [§5.2.2](05-geometric-phases.md#522-the-landauzener-formula) derives:

```text
--- Example 5.8: The adiabatic parameter at the crossing
V = 0.5, alpha = 1, t = 0: gap = 1.000000, |<-|dH/dt|+>| = 0.500000
  eta = |<-|dH/dt|+>|/gap^2 = 0.500000   (alpha/(8V^2) = 0.500000)
  P = exp(-pi/(4 eta)) = 0.207880   (exp(-2 pi V^2/alpha) = 0.207880)
  eta = 0.1: P = exp(-pi/0.4) = 3.8820e-04
```

At `η = 0.5` the system jumps 21% of the time; at `η = 0.1`, `3.88 × 10⁻⁴`. A factor of 5 in `η` buys a factor of more than 500 in the failure, a steepness the next section explains.

#### Exercises

**Exercise 5.7.** Derive the weight `(1 − αt/√(α²t² + 4V²))/2` of the lower adiabatic state on `|↑⟩`. At what times is it 90% and 10%? How long is this window for `V = 0.5`, `α = 1`?

<details><summary>Answer</summary>

Write `H = ½E n̂·σ` with `E = √(α²t² + 4V²)` and `n̂ = (2V, 0, αt)/E`, of polar angle `ϑ` with `cos ϑ = αt/E`. The lower eigenstate is anti-aligned, `(sin ϑ/2, −cos ϑ/2)`, with weight `sin²(ϑ/2) = (1 − αt/E)/2` on `|↑⟩`. It is 0.9 where `αt/E = −0.8`, that is `αt = −8V/3`, and 0.1 at `αt = +8V/3`. The window lasts `16V/(3α) = 2.6667` for `V = 0.5`, `α = 1`; the program checks the weight `0.9` at `αt = −8V/3`.

</details>

**Exercise 5.8.** Let `Δ = 2V` be the minimum gap and `τ_c = Δ/α` the time the diabatic energies take to change by `Δ`, a measure of how long the system spends in the crossing region. Show that the Landau–Zener exponent is `2πV²/(ħα) = (π/2)Δτ_c/ħ`, and interpret this as a comparison of two times.

<details><summary>Answer</summary>

`(π/2)Δ²/(ħα) = (π/2)(4V²)/(ħα) = 2πV²/(ħα)`; for `V = 0.5`, `α = 1` the program confirms `0.207880`. `Δτ_c/ħ` is the time spent in the crossing region in units of `ħ/Δ`, the natural period the gap allows. A system that spends many of its own periods in the dangerous region adjusts and follows; one that spends a fraction of a period there cannot.

</details>

### 5.2.2 The Landau–Zener Formula

The model can be solved exactly, and the two limits of the solution show why neither adiabatic nor ordinary perturbation theory could have found it.

#### Zener's Result and the Fast Limit

Zener (1932) solved the model from `t = −∞` to `+∞` with parabolic-cylinder functions; Landau, Stückelberg and Majorana found the result independently the same year. The probability of staying in the initial diabatic state, that is of jumping the gap, is

    P = exp(−2πV²/(ħ|α|)).

In terms of the adiabatic parameter at the crossing, `2πV²/(ħα) = 2π/(8η) = π/(4η)`, so

    P = e^{−π/(4η)}.

Every derivative of `e^{−π/(4η)}` vanishes as `η → 0`, so its Taylor series about `η = 0` is identically zero (Exercise 5.10). Adiabatic theory, improved order by order in the slowness, predicts zero failure at every order; the true failure is **exponentially small**, beyond any power series. Tunneling through a thick barrier, `e^{−2∫κ dx}`, behaves the same way, and Landau–Zener can be viewed as tunneling in time; the WKB treatment of barriers in [§7.4.1](07-wkb.md#741-transmission-through-a-barrier) is built for such exponents.

A fast sweep is accessible to the first-order perturbation theory of [§4.2.1](04-golden-rule.md#421-first-order-amplitudes), with `Vσ_x` as the perturbation. The amplitude to leave `|↑⟩` is

    c_↓ = −(i/ħ) ∫ V e^{iαt²/(2ħ)} dt,

since the diabatic phase difference is `(1/ħ)∫αt dt = αt²/(2ħ)`. The Fresnel integral `∫e^{iαt²/(2ħ)} dt = √(2πħ/α) e^{iπ/4}` gives

    1 − P ≈ |c_↓|² = (V/ħ)² (2πħ/α) = 2πV²/(ħα).

This is the first term of the exact `1 − e^{−x}` in `x = 2πV²/(ħα)`: good for `x ≪ 1`, absurd for `x > 1`, where it exceeds 1. Zener's formula interpolates between the two failed expansions.

**Example 5.9** (The fast limit and first-order perturbation theory). The program checks the Fresnel integral with `scipy.special.fresnel`, tabulates the exact transition probability against the first-order one, and integrates one fast sweep:

```text
--- Example 5.9: The fast limit and first-order perturbation theory
|int exp(i alpha t^2/2) dt|^2 = (2 pi/alpha) x 1.00000  (Fresnel integrals)
  x = 2 pi V^2/alpha   1 - P = 1 - e^-x   first order = x   ratio
       0.01             0.009950           0.01      1.0050
       0.10             0.095163           0.10      1.0508
       0.50             0.393469           0.50      1.2707
       1.00             0.632121           1.00      1.5820
       2.00             0.864665           2.00      2.3130
       5.00             0.993262           5.00      5.0339
  integrated, V = 0.04, alpha = 1: 1 - P = 0.010003; x = 0.010053; 1 - e^-x = 0.010003
```

First order is 0.5% too high at `x = 0.01`, 58% at `x = 1`, and at `x = 5` it predicts a probability of 5. Perturbation theory fails exactly where the transition becomes likely. The integrated sweep at `V = 0.04` agrees with `1 − e^{−x}` to all printed digits.

#### Integrating Through the Crossing

For `H = b·σ` with constant `b` the propagator is a spinor rotation, `exp(−i dt b·σ) = cos(|b|dt) − i sin(|b|dt) b̂·σ` (the quantum mechanics book, §8.4.2). `aqm.two_level_step_propagators` builds a stack of them:

```python
c = np.cos(mag * dt)[:, None, None]
s = (np.sin(mag * dt) / safe)[:, None, None]
bs = np.einsum("ni,ijk->njk", b, np.array(PAULI))
return c * SIGMA_0[None] - 1j * s * bs
```

With `b` at each step's midpoint the method is second-order accurate (the lowest-order Magnus integrator), and every step is exactly unitary. `aqm.landau_zener_numerical` lays the steps on `[−T, T]`, multiplies them, and projects:

```python
dt = 2 * t_max / n_steps
tm = -t_max + dt * (np.arange(n_steps) + 0.5)
field = np.column_stack([np.full(n_steps, coupling), np.zeros(n_steps),
                         0.5 * sweep_rate * tm])
u = _ordered_product(two_level_step_propagators(field, dt))
```

The field vector is `(V, 0, αt/2)`. The function starts in the lower adiabatic state at `−T` and returns the population of the upper adiabatic state at `+T`, which continues the initial diabatic state.

**Example 5.10** (Integrating through the crossing). With `α = 1`, `T = 80` and 160000 steps of `dt = 0.001`, for three couplings:

```text
--- Example 5.10: Integrating through the crossing
alpha = 1, t in [-80, 80], 160000 exact midpoint steps; P = upper adiabatic population
     V    P numerical    exp(-2 pi V^2/alpha)   difference
   0.1    0.93910144     0.93910137         +7.4e-08
   0.3    0.56808322     0.56808361         -3.9e-07
   0.5    0.20787805     0.20787958         -1.5e-06
  halving dt changes P by   +2.9e-11  -1.6e-10  -6.1e-10
  T = 160: P - formula      +2.1e-08  +3.4e-08  -2.0e-07
```

The integration agrees with Zener's formula to about `10⁻⁶`. Halving the step changes `P` by less than `10⁻⁹`, while doubling the interval shrinks the differences about tenfold: they come from the finite interval, since Zener's formula describes a sweep from `−∞` to `+∞`.

#### Reading Out the Result

Why project on adiabatic states rather than measure `|↑⟩` at the end? At time `T` the upper adiabatic state still has an amplitude of about `V/(αT)` on `|↓⟩` (Exercise 5.7). The final state superposes the two adiabatic states, with weights `P` and `1 − P` and a relative phase growing like `αT²/2`, so its `|↑⟩` population carries an interference term of size about `2√(P(1 − P)) V/(αT)`, oscillating with `T` and decaying only as `1/T`. The adiabatic populations have no such term.

**Example 5.11** (Reading out in the diabatic basis). For `V = 0.3`, `α = 1`, the program integrates over `[−T, T]` for three values of `T` and reads out both ways:

```text
--- Example 5.11: Reading out in the diabatic basis
V = 0.3, alpha = 1, dt = 0.001, start in the lower adiabatic state at -T
     T    P adiabatic    P diabatic = |<up|psi(T)>|^2   diabatic - exp(-2 pi V^2)   2 sqrt(P(1-P)) V/(alpha T)
    20    0.568106       0.582201                    +1.41e-02                   1.49e-02
    40    0.568080       0.561215                    -6.87e-03                   7.43e-03
    80    0.568083       0.564583                    -3.50e-03                   3.72e-03
```

The adiabatic read-out is within `3 × 10⁻⁵` of `e^{−2π · 0.09} = 0.568084` already at `T = 20`. The diabatic one is off by `10⁻²`, with an error whose sign varies with `T` and whose size halves each time `T` doubles, just inside the estimate of the last column. Choosing the right basis costs nothing and gains more than two orders of magnitude.

#### Exercises

**Exercise 5.9.** For `V = 0.2` and `α = 0.5` (`ħ = 1`), find the Landau–Zener probability. At what sweep rate does a system with this coupling end in either adiabatic state with probability ½? Check both with `aqm.landau_zener_numerical`.

<details><summary>Answer</summary>

`P = exp(−2π · 0.04/0.5) = e^{−0.503} = 0.6049`. `P = ½` when `2πV²/(ħα) = ln 2`, so `α = 2πV²/ln 2 = 0.3626`. Integrating over `[−160, 160]` with 320000 steps, the program finds `0.604922` and `0.500000`.

</details>

**Exercise 5.10.** Show that every derivative of `f(η) = e^{−π/(4η)}` tends to zero as `η → 0⁺`, so that the Taylor series of `P` about `η = 0` vanishes identically. Compare `P` with `η⁵` at `η = 0.1`, `0.05` and `0.02`.

<details><summary>Answer</summary>

By induction the `k`-th derivative is `p_k(1/η) e^{−π/(4η)}` with a polynomial `p_k`, since differentiating `p(1/η)e^{−π/(4η)}` gives `[−p′(1/η)/η² + p(1/η)π/(4η²)]e^{−π/(4η)}`. With `s = 1/η → ∞`, a polynomial in `s` times `e^{−πs/4}` tends to zero, so every derivative vanishes at `0⁺`. Numerically `P/η⁵` is `38.8` at `η = 0.1`, `0.482` at `η = 0.05` (`P = e^{−5π} = 1.507 × 10⁻⁷`) and `2.8 × 10⁻⁹` at `η = 0.02` (`P = 8.8 × 10⁻¹⁸`).

</details>

**Exercise 5.11.** The sweep of Example 5.10 with `V = 0.3` is repeated ten times more slowly and ten times faster. Predict `P` in both cases, and say which approximation (adiabatic or first-order perturbation theory) describes each.

<details><summary>Answer</summary>

At `α = 0.1`, `P = e^{−5.655} = 3.50 × 10⁻³` and `η = 0.139`: nearly adiabatic. At `α = 10`, `P = e^{−0.05655} = 0.9450` (the program's integration agrees), so `1 − P = 0.0550`, within 3% of the first-order `x = 0.0565`: nearly sudden. The original sweep (`P = 0.568`) is in neither regime.

</details>
