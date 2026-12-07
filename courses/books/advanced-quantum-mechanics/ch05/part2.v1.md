
## 5.2 Landau–Zener Transitions

A narrow avoided crossing is the generic place where the adiabatic theorem fails. Two levels approach, repel, and separate again; a slow sweep carries the system around the bend, a fast one carries it straight through. This sub chapter treats the two-level model of such a crossing, for which the probability of jumping the gap is known exactly, and checks the formula by integrating the Schrödinger equation.

### 5.2.1 The Avoided Crossing as a Switch

The quantum mechanics book, §7.4.2, introduced the avoided crossing as a static picture: two levels as functions of a parameter. Here the parameter is swept in time, and the question is which level the system ends up in.

#### Diabatic and Adiabatic States

The model is

    H(t) = (αt/2)σ_z + Vσ_x,

with a **sweep rate** `α` (energy per unit time) and a constant **coupling** `V`. Without the coupling, the basis states `|↑⟩` and `|↓⟩` are eigenstates with energies `±αt/2`, two straight lines that cross at `t = 0`. These are the **diabatic** states: they keep their physical character (spin up, an electron on the left atom, a molecule in the covalent configuration) through the crossing. With the coupling, the instantaneous eigenvalues are

    E_± = ±½√(α²t² + 4V²),

two branches of a hyperbola separated by at least `2V`. Their eigenvectors are the **adiabatic** states. Far before the crossing the lower adiabatic state is `|↑⟩` (whose energy `αt/2` is the lower one for `t < 0`); far after, it is `|↓⟩`. The lower adiabatic state changes its character while its energy stays smooth.

So the crossing is a switch with two settings. If the sweep is slow, the system follows the lower adiabatic state and is converted from `|↑⟩` into `|↓⟩`. This is **rapid adiabatic passage**, a standard way to invert a spin or an atomic population robustly: the result does not depend on the exact sweep rate or coupling, as long as the sweep is slow enough. If the sweep is fast, the system has no time to respond and stays in `|↑⟩`, which after the crossing is the *upper* adiabatic state: it has jumped the gap.

A road junction is a fair picture. Two straight roads that cross at grade are the diabatic states. Replace the crossing by two curved ramps that never touch, and you have the adiabatic states: a car on the lower ramp that follows the curve ends up on the other road. A car taking the curve at a sensible speed follows it; one going much too fast goes straight on, onto the road it was already on. The width of the curve plays the role of `V`, and how sharp the curve feels depends on both its width and the speed.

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

The gap is smallest at the crossing, `2V = 1`, and grows to nearly `|αt|` away from it. At `t = −4` the lower state is 98.5% `|↑⟩`; at `t = +4` it is 98.5% `|↓⟩`. The change of character happens in a window of a few `V/α` around the crossing (Exercise 5.7). This window is where the sweep has to be slow; elsewhere the gap is wide and the adiabatic condition is easily met.

#### The Adiabatic Parameter at the Crossing

Apply the adiabatic condition of §5.1.2 at the narrowest point. At `t = 0`, `H = Vσ_x`, with eigenstates `|±⟩ = (|↑⟩ ± |↓⟩)/√2` and the gap `E₊ − E₋ = 2V`. The rate of change is `Ḣ = (α/2)σ_z`, and `σ_z` exchanges `|+⟩` and `|−⟩`, so `|⟨−|Ḣ|+⟩| = α/2`. The adiabatic parameter at the crossing is

    η = ħ(α/2)/(2V)² = ħα/(8V²).

The sweep is slow when `η ≪ 1`, that is, when `V² ≫ ħα/8`: the coupling must be large compared with the geometric mean of `ħ` and the sweep rate. The rule does not compare `α` with `V`, nor with `V/ħ`; it compares `α` with `V²/ħ`, because the dangerous region is itself only about `2V/α` long in time (Exercise 5.8).

**Example 5.8** (The adiabatic parameter at the crossing). The program computes `η` from the eigenvectors of `H(0)` for `V = 0.5`, `α = 1`, and the probability of jumping the gap in the form `e^{−π/(4η)}` that §5.2.2 derives:

```text
--- Example 5.8: The adiabatic parameter at the crossing
V = 0.5, alpha = 1, t = 0: gap = 1.000000, |<-|dH/dt|+>| = 0.500000
  eta = |<-|dH/dt|+>|/gap^2 = 0.500000   (alpha/(8V^2) = 0.500000)
  P = exp(-pi/(4 eta)) = 0.207880   (exp(-2 pi V^2/alpha) = 0.207880)
  eta = 0.1: P = exp(-pi/0.4) = 3.8820e-04
```

At `η = 0.5` the system jumps the gap 21% of the time, so this sweep is neither adiabatic nor sudden. At `η = 0.1` the jump probability is `3.88 × 10⁻⁴`: reducing the adiabatic parameter by a factor of 5 reduces the failure by a factor of more than 500. That steepness is the subject of the next section.

#### Exercises

**Exercise 5.7.** Derive the weight `(1 − αt/√(α²t² + 4V²))/2` of the lower adiabatic state on `|↑⟩`. At what times is it 90% and 10%? How long is this window for `V = 0.5`, `α = 1`?

<details><summary>Answer</summary>

Write `H = ½E n̂·σ` with `E = √(α²t² + 4V²)` and the unit vector `n̂ = (2V, 0, αt)/E`, which makes the polar angle `ϑ` with `cos ϑ = αt/E`. The lower eigenstate is anti-aligned with `n̂`, `(sin ϑ/2, −cos ϑ/2)` (the quantum mechanics book, §8.3.1), so its weight on `|↑⟩` is `sin²(ϑ/2) = (1 − cos ϑ)/2 = (1 − αt/E)/2`. The weight is 0.9 where `αt/E = −0.8`, that is `α²t²(1 − 0.64) = 0.64 · 4V²`, or `αt = −8V/3`; by symmetry it is 0.1 at `αt = +8V/3`. The window lasts `16V/(3α)`, which is `2.6667` for `V = 0.5`, `α = 1`. The program checks that the weight at `αt = −8V/3` is exactly `0.9`.

</details>

**Exercise 5.8.** Let `Δ = 2V` be the minimum gap and `τ_c = Δ/α` the time the diabatic energies take to change by `Δ`, a measure of how long the system spends in the crossing region. Show that the Landau–Zener exponent is `2πV²/(ħα) = (π/2)Δτ_c/ħ`, and interpret this as a comparison of two times.

<details><summary>Answer</summary>

`(π/2)Δτ_c/ħ = (π/2)Δ²/(ħα) = (π/2)(4V²)/(ħα) = 2πV²/(ħα)`. The program confirms that `exp(−(π/2)Δτ_c)` equals `e^{−π/2} = 0.207880` for `V = 0.5`, `α = 1`. The product `Δτ_c/ħ` is the time spent in the crossing region divided by `ħ/Δ`, the period of the fastest oscillation the gap allows. If the system spends many of its own natural periods in the dangerous region, it has time to adjust and follows the adiabatic state; if it spends a fraction of one period there, it cannot. This is the adiabatic condition with the factor `π/2` supplied by the exact solution.

</details>

### 5.2.2 The Landau–Zener Formula

The model of §5.2.1 can be solved exactly. The solution gives the probability of jumping the gap in closed form, and its two limits show why neither adiabatic perturbation theory nor ordinary time-dependent perturbation theory could have found it.

#### Zener's Result and the Fast Limit

Zener (1932) solved `iħψ̇ = Hψ` for `H = (αt/2)σ_z + Vσ_x` from `t = −∞` to `+∞` in terms of parabolic-cylinder functions; Landau, Stückelberg and Majorana found the same result independently in the same year. The probability that a system starting in a diabatic state is still in that diabatic state at the end, which is the probability of having jumped the gap between the adiabatic states, is

    P = exp(−2πV²/(ħ|α|)).

In terms of the adiabatic parameter at the crossing, `2πV²/(ħα) = 2π/(8η) = π/(4η)`, so

    P = e^{−π/(4η)}.

This function is remarkable at small `η`. Every derivative of `e^{−π/(4η)}` with respect to `η` vanishes as `η → 0`, so its Taylor series about `η = 0` is identically zero (Exercise 5.10). The adiabatic approximation, improved order by order in the slowness, would predict *zero* failure at every order. The true failure is not zero but **exponentially small**, beyond the reach of any power series. The same thing happens in tunneling, where the transmission through a thick barrier `e^{−2∫κ dx}` is invisible to any order of perturbation theory in the barrier; the WKB method of Chapter 7 is built to capture such exponents, and Landau–Zener can be viewed as tunneling in time.

The opposite limit, a fast sweep, is accessible to the first-order time-dependent perturbation theory of Chapter 4. Treat `Vσ_x` as the perturbation of the diabatic Hamiltonian `(αt/2)σ_z`. The amplitude to leave `|↑⟩` for `|↓⟩` is

    c_↓ = −(i/ħ) ∫ V e^{iαt²/(2ħ)} dt,

because the phase difference of the diabatic states is `(1/ħ)∫(E_↑ − E_↓)dt = (1/ħ)∫αt dt = αt²/(2ħ)`. The integral is a Fresnel integral, `∫e^{iαt²/(2ħ)} dt = √(2πħ/α) e^{iπ/4}`, so

    1 − P ≈ |c_↓|² = (V/ħ)² (2πħ/α) = 2πV²/(ħα).

This is the first term of the expansion of the exact `1 − e^{−x}` in `x = 2πV²/(ħα)`. It is good when `x ≪ 1` and absurd when `x > 1`, where it exceeds 1. Perturbation theory in `V` is exact at first order in `x`; adiabatic theory is exact at every order in `η` and still misses everything. Zener's formula interpolates between the two.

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

At `x = 0.01` first order is 0.5% too high, at `x = 0.1` 5%, and at `x = 1` it overestimates by 58%. By `x = 5` it predicts a probability of 5 for an event whose true probability is 0.993. Perturbation theory fails exactly where the transition becomes likely, as Chapter 4 warned about any first-order probability that is not small. The integrated sweep at `V = 0.04` agrees with `1 − e^{−x}` to all printed digits.

#### Integrating Through the Crossing

The module integrates the Schrödinger equation for this Hamiltonian with a method that is exact for each step's frozen Hamiltonian. For `H = b·σ` with constant `b`, the propagator is a rotation of the spinor, `exp(−i dt b·σ) = cos(|b|dt) − i sin(|b|dt) b̂·σ` (the quantum mechanics book, §8.4.2). `aqm.two_level_step_propagators` builds a whole stack of them at once:

```python
c = np.cos(mag * dt)[:, None, None]
s = (np.sin(mag * dt) / safe)[:, None, None]
bs = np.einsum("ni,ijk->njk", b, np.array(PAULI))
return c * SIGMA_0[None] - 1j * s * bs
```

Evaluating `b` at the midpoint of each step makes the method second-order accurate in the step (it is the lowest-order Magnus integrator), and each step is exactly unitary, so the norm is conserved to round-off however long the integration. `aqm.landau_zener_numerical` lays the steps on `[−T, T]`, multiplies them, and projects:

```python
dt = 2 * t_max / n_steps
tm = -t_max + dt * (np.arange(n_steps) + 0.5)
field = np.column_stack([np.full(n_steps, coupling), np.zeros(n_steps),
                         0.5 * sweep_rate * tm])
u = _ordered_product(two_level_step_propagators(field, dt))
```

The field vector is `(V, 0, αt/2)` because `H = b·σ` with `b_x = V` and `b_z = αt/2`. The function starts in the lower adiabatic state at `−T` and returns the population of the upper adiabatic state at `+T`, the state that continues the initial diabatic one.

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

Over a factor of 4.5 in the probability, the integration agrees with Zener's formula to about `10⁻⁶`. The last two lines locate the remaining differences. Halving the step changes `P` by less than `10⁻⁹`, so the step is not the limit. Doubling the interval shrinks the differences by roughly an order of magnitude, so they come from the finite interval: Zener's formula describes a sweep from `−∞` to `+∞`, and at `T = 80` the system is still slowly settling into its asymptotic states.

#### Reading Out the Result

The read-out deserves a second look. Why project on adiabatic states at `±T` rather than simply measure `|↑⟩` at the end? At a finite time the adiabatic states still contain a small admixture of the other diabatic state. From the mixing angle of Exercise 5.7, the upper adiabatic state at time `T` has an amplitude of about `V/(αT)` on `|↓⟩`. The final state is a superposition of the two adiabatic states with weights `P` and `1 − P` and a relative phase that grows like `αT²/2`. Its population of `|↑⟩` therefore contains an interference term of size about `2√(P(1 − P)) V/(αT)`, which oscillates rapidly with `T` and dies away only as `1/T`. The adiabatic populations contain no such term: they become constant as soon as the system has left the crossing region.

**Example 5.11** (Reading out in the diabatic basis). For `V = 0.3`, `α = 1`, the program integrates over `[−T, T]` for three values of `T` and reads out both ways:

```text
--- Example 5.11: Reading out in the diabatic basis
V = 0.3, alpha = 1, dt = 0.001, start in the lower adiabatic state at -T
     T    P adiabatic    P diabatic = |<up|psi(T)>|^2   diabatic - exp(-2 pi V^2)   2 sqrt(P(1-P)) V/(alpha T)
    20    0.568106       0.582201                    +1.41e-02                   1.49e-02
    40    0.568080       0.561215                    -6.87e-03                   7.43e-03
    80    0.568083       0.564583                    -3.50e-03                   3.72e-03
```

The adiabatic read-out is within `3 × 10⁻⁵` of `e^{−2π · 0.09} = 0.568084` already at `T = 20`. The diabatic read-out is off by more than `10⁻²` at `T = 20`, with an error that changes sign from one `T` to the next and halves each time `T` doubles, just inside the estimate of the last column. To get four correct digits from the diabatic populations one would need `T` of order `10⁴`. Choosing the right basis for the question costs nothing and gains two orders of magnitude.

#### Exercises

**Exercise 5.9.** For `V = 0.2` and `α = 0.5` (`ħ = 1`), find the Landau–Zener probability. At what sweep rate does a system with this coupling end in either adiabatic state with probability ½? Check both with `aqm.landau_zener_numerical`.

<details><summary>Answer</summary>

`P = exp(−2π · 0.04/0.5) = e^{−0.503} = 0.6049`. `P = ½` when `2πV²/(ħα) = ln 2`, that is `α = 2πV²/ln 2 = 0.3626`. Integrating over `[−160, 160]` with 320000 steps (the slower sweep needs a longer interval to reach its asymptotic states), the program finds `0.604922` and `0.500000`. A sweep at `α = 0.3626` is a quantum coin flip: a 50/50 beam splitter between the two diabatic states, used for instance in Landau–Zener–Stückelberg interferometry, where two such passages form an interferometer.

</details>

**Exercise 5.10.** Show that every derivative of `f(η) = e^{−π/(4η)}` tends to zero as `η → 0⁺`, so that the Taylor series of `P` about `η = 0` vanishes identically. Compare `P` with `η⁵` at `η = 0.1`, `0.05` and `0.02`.

<details><summary>Answer</summary>

By induction, the `k`-th derivative has the form `p_k(1/η) e^{−π/(4η)}` with a polynomial `p_k`: differentiating `p(1/η)e^{−π/(4η)}` gives `[−p′(1/η)/η² + p(1/η)π/(4η²)]e^{−π/(4η)}`, again a polynomial in `1/η` times the exponential. With `s = 1/η → ∞`, any polynomial in `s` times `e^{−πs/4}` tends to zero. So all derivatives vanish at `0⁺`, and the Taylor series is `0 + 0·η + 0·η² + …`. Numerically, `P/η⁵` is `38.8` at `η = 0.1`, `0.482` at `η = 0.05` and `2.8 × 10⁻⁹` at `η = 0.02` (`P = 8.8 × 10⁻¹⁸`): for small enough `η`, `P` falls below any power. At `η = 0.05`, `P = e^{−5π} = 1.507 × 10⁻⁷`.

</details>

**Exercise 5.11.** The sweep of Example 5.10 with `V = 0.3` is repeated ten times more slowly and ten times faster. Predict `P` in both cases, and say which approximation (adiabatic or first-order perturbation theory) describes each.

<details><summary>Answer</summary>

At `α = 0.1`, `P = exp(−2π · 0.09/0.1) = e^{−5.655} = 3.50 × 10⁻³`, and `η = 0.1/(8 · 0.09) = 0.139`: the sweep is nearly adiabatic, and the system follows the adiabatic state 99.65% of the time. At `α = 10`, `P = e^{−0.05655} = 0.9450`, so `1 − P = 0.0550`, close to the first-order `x = 0.0565`: the sweep is nearly sudden, and perturbation theory is good to 3%. The program integrates the fast case and finds `0.9450`. The original sweep (`P = 0.568`) is in neither regime, and only the exact formula describes it.

</details>
