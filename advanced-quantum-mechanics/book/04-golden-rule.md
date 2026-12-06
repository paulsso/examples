# Chapter 4 — Time-Dependent Perturbation Theory and Fermi's Golden Rule

Most of what we know about atoms, nuclei and solids comes from watching them change: a spectral line is an atom jumping between levels, a half-life is a nucleus leaking into a continuum of decay products. Stationary perturbation theory (the quantum mechanics book, §11.1) answers a static question: how far does a level move when the Hamiltonian changes a little? This chapter answers the dynamical one: if a system starts in an eigenstate of `H₀` and a perturbation acts, how fast does probability flow into the other states?

The answer comes in three layers. The *interaction picture* strips off the known evolution under `H₀`, and the *Dyson series* expands what remains in powers of the perturbation. The first-order amplitude of a periodic drive is the `sinc²` line, a resonance whose height grows as `t²` while its width shrinks as `1/t`. When the final states form a continuum, this growing, narrowing line sweeps up a fixed density of states, and the probability of leaving the initial state grows linearly in time, at the rate given by **Fermi's golden rule**, `Γ = (2π/ħ)|V_fi|²ρ(E_f)`.

The chapter spends as much effort on where the golden rule fails as on where it works. A level coupled to a ladder of 801 states, solved exactly, shows every regime in one run: a quadratic loss before any rate exists, exponential decay at the golden-rule rate (to 0.7%, and to `10⁻⁵` once the band edges are accounted for), and a revival at the Heisenberg time. Two applications in real units close the chapter: tritium β decay, which changes the nuclear charge faster than the electron can follow (the *sudden* limit), and spontaneous emission, which gives the 1.60 ns lifetime of hydrogen's 2p state.

After this chapter you will be able to use the Dyson series, compute first-order transition probabilities and judge when they can be trusted, derive the golden rule and test its conditions, compute sudden-limit probabilities, and calculate an Einstein `A` coefficient. The chapter prepares three later ones: the adiabatic limit of [Chapter 5](05-geometric-phases.md#51-the-adiabatic-theorem) is the opposite of the sudden one, the Born approximation of [Chapter 6](06-scattering.md#621-scattering-as-a-fourier-transform) is the golden rule for scattering, and the decay rates of [Chapter 10](10-open-systems.md#102-the-lindblad-master-equation) are golden-rule rates promoted to a master equation. Model calculations use `ħ = 1`, so energies and frequencies are the same numbers; [§4.4.1](#441-the-sudden-limit) uses atomic units and [§4.4.2](#442-spontaneous-emission) SI units. The program `book/examples/ch04.py` produces and checks every number quoted below, and the notebook `notebooks/ch04-golden-rule.ipynb` draws the figures described in words.

## 4.1 The Interaction Picture and the Dyson Series

The Hamiltonian is split into a part we can solve and a part we cannot, `H = H₀ + V(t)`. [§4.1.1](#411-removing-the-known-motion) removes the known motion under `H₀`; [§4.1.2](#412-the-dyson-series-and-time-ordering) expands what remains in powers of `V`, with the time ordering that makes the expansion correct.

### 4.1.1 Removing the Known Motion

The eigenstates `|n⟩` of `H₀`, with energies `E_n`, are known. Without `V` each would only turn its phase; with `V`, probability moves between them. We look at the system from a frame that turns along with `H₀`, so that only the movement caused by `V` remains.

#### Three Pictures of One Evolution

In the **Schrödinger picture** the state carries all the time dependence; in the **Heisenberg picture** the operators do. The **interaction picture** (or Dirac picture) splits the difference. Define

    |ψ_I(t)⟩ = e^{iH₀t/ħ} |ψ(t)⟩,      V_I(t) = e^{iH₀t/ħ} V(t) e^{−iH₀t/ħ}.

The state is "un-rotated" by the free evolution, and the perturbation is rotated by it. Differentiate the first definition and use the Schrödinger equation:

    iħ ∂_t|ψ_I⟩ = −H₀ e^{iH₀t/ħ}|ψ⟩ + e^{iH₀t/ħ}(H₀ + V)|ψ⟩ = e^{iH₀t/ħ} V e^{−iH₀t/ħ} |ψ_I⟩,

because `H₀` commutes with its own exponential and the two `H₀` terms cancel. So

    iħ ∂_t|ψ_I(t)⟩ = V_I(t) |ψ_I(t)⟩.

This is an exact Schrödinger equation with `V_I(t)` in place of `H`. If `V = 0`, `|ψ_I⟩` does not move; every change of `|ψ_I⟩` is caused by the perturbation.

Picture a cyclist on a merry-go-round. Seen from the ground (the Schrödinger picture), the cyclist goes around fast and drifts slowly toward the centre. Seen from the platform (the interaction picture), only the slow drift is left, and the drift is what we want. The price is that forces look different from the rotating platform: `V` becomes `V_I(t)`, which turns at the frequencies of `H₀`.

The matrix elements make this concrete. Between eigenstates of `H₀`,

    ⟨m|V_I(t)|n⟩ = e^{iE_m t/ħ} ⟨m|V(t)|n⟩ e^{−iE_n t/ħ} = V_mn(t) e^{iω_mn t},      ω_mn = (E_m − E_n)/ħ.

A static coupling becomes a coupling that turns at the *Bohr frequency* `ω_mn` of the pair. Transitions happen easily only when something cancels that rotation: this is the origin of resonance.

| | Schrödinger | Interaction | Heisenberg |
|---|---|---|---|
| state | `U(t)|ψ(0)⟩` | `U_I(t)|ψ(0)⟩`, slow | fixed |
| operators | fixed | rotated by `H₀` | rotated by `H` |
| equation | `iħ∂_t ψ = Hψ` | `iħ∂_t ψ_I = V_I ψ_I` | `dA/dt = (i/ħ)[H, A]` |
| natural for | numerics | perturbation theory | conservation laws |

The pictures give identical probabilities, since `|⟨n|ψ_I⟩| = |⟨n|ψ⟩|`; they differ only in how the phases are booked.

**Example 4.1** (The interaction picture of a static coupling). Take `H₀ = diag(0, 1)` and the static coupling `V = λσ_x` with `λ = 0.1`. The rule above predicts `⟨1|V_I(t)|0⟩ = λe^{it}`, so that

    V_I(t) = λ [[0, e^{−it}], [e^{it}, 0]] = λ (σ_x cos t + σ_y sin t):

a "field" of fixed length `λ` turning about the `z` axis at the Bohr frequency 1. The program computes `e^{iH₀t}Ve^{−iH₀t}` with a matrix exponential at `t = 2.5` and compares. It also evaluates the commutator of `V_I` at two times a quarter turn apart:

```text
--- Example 4.1: The interaction picture of a static coupling
H0 = diag(0, 1), V = 0.1 sigma_x, t = 2.5
  V_I(t)[1,0] = -0.080114+0.059847i   lam e^(i t) = -0.080114+0.059847i
  V_I(t) = lam (sigma_x cos t + sigma_y sin t) to 0e+00
  ||[V_I(0), V_I(pi/2)]|| = 0.020000 (2 lam^2 = 0.020000)
```

The static coupling has become a rotating one, which at different times does not commute with itself: `[λσ_x, λσ_y] = 2iλ²σ_z`. That fact is why [§4.1.2](#412-the-dyson-series-and-time-ordering) needs a time-ordered exponential. It also shows that a two-level atom with a static coupling, seen from the frame of `H₀`, is a spin in a rotating magnetic field; Example 4.4 uses this the other way round.

#### Equations for the Amplitudes

Expand the interaction-picture state in the eigenstates of `H₀`, `|ψ_I(t)⟩ = Σ_n c_n(t)|n⟩`. The coefficients are the amplitudes `c_n = ⟨n|ψ_I⟩ = e^{iE_n t/ħ}⟨n|ψ⟩`, and their squared moduli are the occupation probabilities. Projecting the interaction-picture equation on `⟨m|` gives a set of coupled ordinary differential equations,

    iħ ċ_m(t) = Σ_n V_mn(t) e^{iω_mn t} c_n(t).

This is still exact: the Schrödinger equation in the basis of `H₀`, with the fast phases `e^{−iE_n t/ħ}` removed. The right-hand side has size `‖V‖`, so the amplitudes change on the slow time scale `ħ/‖V‖`, while Schrödinger-picture amplitudes turn at the level energies, which carry no physics (they depend on the zero of energy). Two runners on a track, one slightly faster, make the same point: following each runner means tracking quick laps, following their *separation* means watching a slowly growing gap.

**Example 4.2** (Slow amplitudes). Put the two levels at `E = 5` and `6` and couple them by `V = 0.1σ_x`. The program integrates the amplitude equations with an adaptive Runge–Kutta solver, compares the final excited probability with `exp(−iHt)` applied directly, and records the largest rate of change of the amplitudes in each picture:

```text
--- Example 4.2: Slow amplitudes
E = (5, 6), V = 0.1 sigma_x, t = 10.0
  P_f from the interaction-picture amplitudes 0.03299301, from exp(-iHt) 0.03299301
  max |dc/dt|: interaction picture 0.1000, Schroedinger picture 5.0000
```

The pictures agree to the printed digits. The interaction-picture amplitudes never change faster than `‖V‖ = 0.1`, while the Schrödinger amplitudes turn fifty times faster, at the level energy. The slow equation is the one we can expand in `V`.

#### Exercises

**Exercise 4.1.** Show that `V_I(t)` is Hermitian whenever `V(t)` is, and that the interaction-picture evolution therefore conserves the norm `Σ_n |c_n|²`.

<details><summary>Answer</summary>

`V_I† = e^{iH₀t/ħ} V† e^{−iH₀t/ħ} = V_I`, since `(e^{iH₀t/ħ})† = e^{−iH₀t/ħ}`. Then `d⟨ψ_I|ψ_I⟩/dt = (i/ħ)⟨ψ_I|(V_I† − V_I)|ψ_I⟩ = 0`.

</details>

**Exercise 4.2.** Suppose `[H₀, V] = 0`, with `V` static. Show that no transitions between eigenstates of `H₀` occur, whatever the size of `V`, and explain the result in the merry-go-round picture.

<details><summary>Answer</summary>

If `V` commutes with `H₀`, then `V_I(t) = V`, and the basis `|n⟩` can be chosen to diagonalize both (even within degenerate levels). Then `V_mn = 0` for `m ≠ n`, so `iħċ_m = V_mm c_m`: each amplitude only changes its phase. A force symmetric under the platform's rotation cannot push the cyclist across it; it only shifts the energies.

</details>

### 4.1.2 The Dyson Series and Time Ordering

The interaction-picture Hamiltonian `V_I(t)` changes in time, so the solution is not simply `exp(−(i/ħ)∫V_I dt)`. This section shows what replaces it.

#### Iterating the Integral Equation

Write `|ψ_I(t)⟩ = U_I(t)|ψ_I(0)⟩`. The evolution operator obeys `iħ ∂_t U_I = V_I(t) U_I` with `U_I(0) = 1`. Integrating once turns the differential equation into an integral equation that contains its own initial condition:

    U_I(t) = 1 − (i/ħ) ∫₀ᵗ dt₁ V_I(t₁) U_I(t₁).

The unknown appears on both sides. Substitute the whole right-hand side for `U_I(t₁)` inside the integral, and repeat:

    U_I(t) = 1 − (i/ħ)∫₀ᵗ dt₁ V_I(t₁) + (−i/ħ)² ∫₀ᵗ dt₁ ∫₀^{t₁} dt₂ V_I(t₁)V_I(t₂) + …

This is the **Dyson series**. The `k`-th term has `k` factors of `V` at ordered times `t ≥ t₁ ≥ … ≥ t_k ≥ 0`. It reads as a story: the system evolves freely, is kicked by `V` at `t_k`, evolves freely, is kicked again, and so on, and the amplitude sums over all numbers and times of kicks. Each kick costs a factor `−iV/ħ`; truncating after the first few is **time-dependent perturbation theory**.

To first order, starting in `|i⟩`, the amplitude to be found in `|f⟩ ≠ |i⟩` is

    c_f(t) = −(i/ħ) ∫₀ᵗ ⟨f|V(t′)|i⟩ e^{iω_fi t′} dt′,      ω_fi = (E_f − E_i)/ħ.

It is the Fourier transform of the matrix element over the window `[0, t]` at the Bohr frequency: a transition happens when the perturbation has a frequency component at `ω_fi`.

At second order, the amplitude to *stay* in `|i⟩` gains a term that grows linearly in `t`. For a static `V`,

    c_i⁽²⁾(t) = (−i/ħ)² Σ_n |V_ni|² ∫₀ᵗ dt₁ e^{iω_in t₁} ∫₀^{t₁} dt₂ e^{iω_ni t₂} ≈ −(it/ħ) Σ_{n≠i} |V_ni|²/(E_i − E_n) + (bounded terms),

where the estimate keeps the part of the inner integral that cancels the outer phase (Exercise 4.4). Such an unbounded term is called **secular**. It is the start of `e^{−iE⁽²⁾t/ħ}`, with `E⁽²⁾` the second-order energy shift of the stationary theory: time-dependent perturbation theory expresses energy shifts as accumulating phases.

**Example 4.3** (The Dyson series order by order). Take the two-level Hamiltonian of the quantum mechanics book's Example 11.1, `H = [[0, λ], [λ, 1]]`, with `H₀ = diag(0, 1)` and `V = λσ_x`, and start in `|0⟩`. The first two terms can be integrated by hand (`ħ = 1`, `ω = 1`):

    c_f⁽¹⁾(t) = −iλ∫₀ᵗ e^{it′}dt′ = −λ(e^{it} − 1),
    c_i⁽²⁾(t) = −λ² ∫₀ᵗ dt₁ e^{−it₁} (e^{it₁} − 1)/i = iλ²t − λ²(1 − e^{−it}).

The secular term `iλ²t` is `−iE⁽²⁾t` with `E⁽²⁾ = −λ²`, the shift that the quantum mechanics book's Example 11.1 found. The program compares the truncated series with the exact `U_I = e^{iH₀t}e^{−iHt}` at `t = 10`, halving `λ` twice:

```text
--- Example 4.3: The Dyson series order by order
H = [[0, lam], [lam, 1]], start in |0>, t = 10.0
    lam   |c_f - c_f(1)|   |c_i - 1 - c_i(2)|
  0.100   1.0145e-02       4.0362e-03
  0.050   1.2094e-03       2.5626e-04
  0.025   1.4923e-04       1.6082e-05
  ratios on halving lam: 8.39, 8.10 (first order); 15.75, 15.93 (second order)
```

Each truncation is wrong by the first term it leaves out: the first-order amplitude misses the `λ³` term, so its error falls eightfold when `λ` is halved, and the second-order survival amplitude misses the `λ⁴` term and falls sixteenfold. The real expansion parameters are `λ` against the gap and `λ²t` against 1. Secular terms grow with `t` and eventually ruin any truncation: a first warning that finite order cannot describe long times.

#### Time Ordering

If the operators `V_I(t)` at different times commuted, the Dyson series would sum to an ordinary exponential. The second-order term would be

    ∫₀ᵗ dt₁ ∫₀^{t₁} dt₂ V_I(t₁)V_I(t₂) = ½ (∫₀ᵗ V_I dt′)²,

because the triangle `t₂ < t₁` is half the square and, for commuting factors, the other half gives the same integrand. The `k`-th term would be `(1/k!)(−(i/ħ)∫V_I)ᵏ`, and the series would be `exp(−(i/ħ)∫₀ᵗ V_I dt′)`.

In general the factors do not commute, and the order of the kicks matters. Dyson's **time-ordering operator** `T` rearranges any product so that later times stand to the left; with it, each term can be written over the full square divided by `k!`, and

    U_I(t) = T exp(−(i/ħ) ∫₀ᵗ V_I(t′) dt′).

This is shorthand for "expand the exponential, then order each product in time". Its practical content is a warning: you cannot add up the perturbation and then exponentiate. Socks then shoes is not shoes then socks, although the "total" clothing is the same.

**Example 4.4** (Why the time ordering matters). Example 4.1 showed that a static coupling looks, in the interaction picture, like a field of fixed length turning at the Bohr frequency. Take that field strong, `H(t) = b(σ_x cos ωt + σ_y sin ωt)` with `b = 0.5` and `ω = 1`, start with the spin up, and follow it for one full turn, `t = 2π`. Three answers are compared. The first is exact: in a frame that turns with the field, the Hamiltonian becomes static, `bσ_x − (ω/2)σ_z`, and `U(t) = e^{−iωtσ_z/2}e^{−i(bσ_x − ωσ_z/2)t}`. The second is a brute-force time-ordered product of 20,000 short steps, each a matrix exponential at the midpoint time. The third ignores the ordering and exponentiates the integral of `H`:

```text
--- Example 4.4: Why the time ordering matters
H(t) = 0.5 (sigma_x cos t + sigma_y sin t), one full turn t = 2 pi, start in |up>
  rotating-frame closed form P_flip = 0.464554
  time-ordered product of 20000 steps P_flip = 0.464554
  naive exp(-i integral H dt) P_flip = 0.000000
```

Over a full turn the field's integral is exactly zero, so the naive answer is "nothing happens"; in truth the spin flips with probability 0.46. Each push rotates the spin about a different axis, and rotations about different axes do not cancel even when the axes average to zero. The time-ordered product reproduces the closed form to `10⁻⁸`, and for a field of fixed direction, `H(t) = f(t)σ_x`, the program confirms that the naive exponential is exact. The closed form is Rabi's formula with coupling `b` and detuning `ω`: by Example 4.1, this rotating field *is* the static problem `[[0, b], [b, ω]]` seen in the interaction picture.

#### Exercises

**Exercise 4.3.** For a commuting perturbation `V_I(t) = f(t)A`, check the identity `∫₀ᵗ dt₁ ∫₀^{t₁} dt₂ f(t₁)f(t₂) = ½(∫₀ᵗ f)²` for `f = cos t` at `t = 1.7`, by quadrature and by hand.

<details><summary>Answer</summary>

By hand, `∫₀^{t₁} cos t₂ dt₂ = sin t₁`, so the double integral is `∫₀ᵗ cos t₁ sin t₁ dt₁ = ½ sin²t`. That equals `½(∫₀ᵗ cos)² = ½ sin²t`. At `t = 1.7` both give 0.4916995481, and the program's two-dimensional quadrature agrees to `10⁻¹⁰`.

</details>

**Exercise 4.4.** Show that for a static perturbation and a non-degenerate initial level, the secular part of `c_i⁽²⁾(t)` is `−iE⁽²⁾t/ħ` with `E⁽²⁾ = Σ_{n≠i}|V_ni|²/(E_i − E_n)`.

<details><summary>Answer</summary>

The inner integral is `∫₀^{t₁} e^{iω_ni t₂} dt₂ = (e^{iω_ni t₁} − 1)/(iω_ni)`. Multiplying by `e^{iω_in t₁} = e^{−iω_ni t₁}` gives `(1 − e^{−iω_ni t₁})/(iω_ni)`. Its first part is constant, and integrating over `t₁` gives `t/(iω_ni)`; the second part oscillates and gives a bounded term. So the secular part is `(−i/ħ)² Σ_n |V_ni|² t/(iω_ni) = (it/ħ²) Σ_n |V_ni|²/ω_ni`, using `−1/i = i`. With `ħω_ni = E_n − E_i`, this is `(it/ħ) Σ_n |V_ni|²/(E_n − E_i) = −iE⁽²⁾t/ħ`, the second-order energy of the quantum mechanics book, §11.1.2. (A diagonal `V_ii` gives a first-order secular term `−iV_iit/ħ` in the same way.)

</details>

**Exercise 4.5.** In Example 4.4, make the field weak, `b = 0.05`. What is the flip probability after one full turn, and why does first-order perturbation theory predict exactly zero?

<details><summary>Answer</summary>

The first-order amplitude is `−i∫₀^{2π}⟨↓|H|↑⟩dt = −ib∫₀^{2π}e^{it}dt = 0`, so first order gives zero: the turning field has no Fourier component at zero frequency after a whole turn, just as a static coupling detuned by `ω` gives no first-order transition after a whole Bohr period (Example 4.5). The exact value is `P = b²/(b² + ¼)·sin²(2π√(b² + ¼))`. With `√(b² + ¼) ≈ ½ + b²`, the sine is `sin(π + 2πb²) ≈ −2πb²`, so `P ≈ 4b²·(2πb²)² = 16π²b⁶ = 2.47 × 10⁻⁶`; the program finds `2.431 × 10⁻⁶`. The probability is of sixth order in `b`: it comes from the third-order amplitude, which the vanishing first order exposes.

</details>

## 4.2 Harmonic Perturbations and the Two-Level Benchmark

The first-order formula is now applied to a constant coupling switched on at `t = 0` and to a coupling oscillating at frequency `ω`, like a light wave acting on an atom. [§4.2.1](#421-first-order-amplitudes) computes the amplitudes, [§4.2.2](#422-the-sinc-squared-line) studies the `sinc²` line they produce, and [§4.2.3](#423-first-order-against-rabis-formula) tests first order against Rabi's exact formula.

### 4.2.1 First-Order Amplitudes

Every first-order amplitude is a sum of terms `(e^{iΔt} − 1)/Δ`, where `Δ` is a mismatch between the Bohr frequency and a frequency of the perturbation. Small mismatches give large amplitudes.

#### A Constant Coupling Switched On

Let `V` be constant for `t > 0` and zero before. Then

    c_f(t) = −(i/ħ)V_fi ∫₀ᵗ e^{iω_fi t′}dt′ = −(V_fi/ħω_fi)(e^{iω_fi t} − 1),
    P_{i→f}(t) = |c_f|² = (4|V_fi|²/ħ²) sin²(ω_fi t/2)/ω_fi².

The probability oscillates between 0 and `4|V_fi|²/(ħω_fi)²` with the Bohr period; nothing accumulates. The sudden switch-on has thrown the system out of the new ground state, which contains an admixture `V_fi/(E_i − E_f)` of `|f⟩`, and the old state beats between the new eigenstates. The maximum of `P` is four times the admixture squared, because the amplitude swings from `0` to twice its mean. A pendulum hanging at rest when a steady sideways wind starts to blow does the same: it swings about the new, tilted equilibrium, reaching twice the tilt, and returns to vertical each period.

The formula is the module's `first_order_transition_probability(coupling, detuning, t)` with detuning `ω_fi`: a constant coupling is a harmonic perturbation of frequency zero.

**Example 4.5** (A constant coupling switched on at t = 0). For `H = [[0, 0.05], [0.05, 1]]`, the exact answer is the two-level formula of the quantum mechanics book, §7.4.1: a static coupling `λ` with energy difference 1 is a Rabi problem with detuning 1, `P = (4λ²/(1 + 4λ²)) sin²(√(1 + 4λ²) t/2)`. The program compares it with first order at the first three half periods:

```text
--- Example 4.5: A constant coupling switched on at t = 0
H = [[0, 0.05], [0.05, 1.0]] from t = 0, start in |0>
  t =  3.1416: first order 0.010000   exact 0.009900
  t =  6.2832: first order 0.000000   exact 0.000002
  t =  9.4248: first order 0.010000   exact 0.009896
  largest P: first order 4 lam^2 = 0.010000, exact 4 lam^2/(1 + 4 lam^2) = 0.009901
```

First order gets the size right to 1% (the relative error is `4λ²`), but the exact oscillation runs at `√(1 + 4λ²) = 1.005`, so the peaks slowly drift apart: the second-order energy shift of Example 4.3 again, as a phase error.

#### Absorption, Emission and the Rotating Wave

Now let the perturbation oscillate. A real perturbation with one frequency can always be written as

    V(t) = F e^{−iωt} + F† e^{iωt},      ω > 0,

for some operator `F`; a field `E₀ cos ωt` coupling through the dipole `−d·E` has `F = −d·E₀/2`. The first-order amplitude has two terms:

    c_f(t) = −(1/ħ)[F_fi (e^{i(ω_fi − ω)t} − 1)/(ω_fi − ω) + (F†)_fi (e^{i(ω_fi + ω)t} − 1)/(ω_fi + ω)].

If `E_f > E_i`, the first term is resonant at `ω ≈ ω_fi`: the system **absorbs** a quantum `ħω`. If `E_f < E_i`, the second term is resonant at `ω ≈ ω_if`: **stimulated emission**. The other term is *anti-resonant* (counter-rotating). Keeping only the resonant term is the **rotating-wave approximation** of the quantum mechanics book, §7.4.1, and for absorption it gives

    P_{i→f}(t) = (|F_fi|²/ħ²) sin²(Δt/2)/(Δ/2)²,      Δ = ω_fi − ω.

This is the module's `first_order_transition_probability(coupling, detuning, t)`, with `coupling = |F_fi|/ħ`.

It is the rule for pushing a child on a swing: pushes timed with the swing add up, pushes out of step help on one half-cycle and hinder on the next. The resonant term turns slowly, at `Δ`; the anti-resonant one turns at `ω_fi + ω ≈ 2ω` and averages away.

**Example 4.6** (Resonant and anti-resonant terms). A two-level system with `ω_fi = 1` is driven by `V(t) = 2F cos(ωt)σ_x`, with `F = 0.001` and `ω = 0.98`, for `t = 50`. The program evaluates both first-order terms, the first-order probability with and without the anti-resonant term, and the exact answer from integrating the Schrödinger equation with the full cosine (no rotating-wave approximation):

```text
--- Example 4.6: Resonant and anti-resonant terms
V(t) = 2 F cos(wt) sigma_x, F = 0.001, w_fi = 1.0, w = 0.98, t = 50.0
  |resonant term| = 0.047943   |anti-resonant term| = 0.000700
  first order, both terms 2.278806e-03; resonant term only 2.298488e-03
  integrated Schroedinger equation (no RWA) 2.276877e-03
```

The resonant term is 68 times larger than the anti-resonant one, which can never exceed `2F/(ω_fi + ω) ≈ 0.001`. Dropping it still changes the probability by about 1%, because the two amplitudes interfere and the cross term is linear in the small one. With both terms, first order matches the exact integration to 0.08%, the size of the higher orders. For optical transitions, with `ω` some `10⁵` times the coupling, the rotating-wave approximation is far better (the first course measured the Bloch–Siegert shift in its Example 7.18).

#### Exercises

**Exercise 4.6.** Show that, at first order and in the rotating-wave approximation, the probability of stimulated emission `f → i` at detuning `Δ` equals the probability of absorption `i → f`. Which property of `V` does this rely on?

<details><summary>Answer</summary>

Starting in the upper state `|f⟩`, the resonant term has matrix element `(F†)_if = ⟨f|F|i⟩* = F_fi*` and denominator `ω_if + ω = −Δ`, so `|c_i|² = (|F_fi|²/ħ²) sin²(Δt/2)/(Δ/2)²`, identical to absorption. The equality uses only the Hermiticity of `V`. It is the microscopic form of the equality of Einstein's `B` coefficients for absorption and stimulated emission.

</details>

**Exercise 4.7.** Switch the constant coupling on slowly, `V(t) = V e^{ηt}` for `−∞ < t ≤ 0`, with `η > 0` small. Compute `c_f(0)` at first order and interpret the result for `η → 0`. Compare with the exact admixture for `λ = 0.05`, `ω_fi = 1`.

<details><summary>Answer</summary>

`c_f(0) = −(i/ħ)V_fi∫_{−∞}^0 e^{(η + iω_fi)t′}dt′ = −(i/ħ)V_fi/(η + iω_fi) → V_fi/(E_i − E_f)` as `η → 0`: exactly the first-order admixture of `|f⟩` in the perturbed eigenstate, a quarter of the maximum of Example 4.5 in probability. A slow switch-on carries the state into the new eigenstate without exciting oscillations (the adiabatic limit of [Chapter 5](05-geometric-phases.md#512-the-adiabatic-condition)). For `λ = 0.05` the admixture is `λ² = 0.002500` at first order; the exact ground eigenvector contains `(1 − 1/√(1 + 4λ²))/2 = 0.002481` of `|1⟩`.

</details>

### 4.2.2 The Sinc-Squared Line

In the rotating-wave approximation the probability is a function of the detuning `Δ` and the time `t`:

    P(Δ, t) = (|V|²/ħ²) sin²(Δt/2)/(Δ/2)² = (|V|²t²/ħ²) · sin²x/x²,      x = Δt/2.

The function `sin²x/x²` is the shape of the absorption line at time `t`, and its behaviour in time is the key to the golden rule.

#### Height, Width and Area

The height, at `Δ = 0`, is `|V|²t²/ħ²`. The line first vanishes at `Δ = ±2π/t`, so its width shrinks as `1/t`. With `dΔ = 2dx/t` and `∫ sin²x/x² dx = π`,

    ∫ P dΔ = (|V|²t²/ħ²)(2/t) π = 2π|V|²t/ħ².

The area grows *linearly* in time: height `t²` times width `1/t`. The line is turning into a delta function of growing weight. The reason is that on resonance every instant adds to the amplitude in phase, while a detuning `Δ` dephases the contributions after a time `1/Δ`. The narrowing is the energy–time uncertainty relation: a perturbation that has acted for a time `t` is a wave train with a frequency spread `~1/t`. A musician tuning against a reference tone knows it: the smaller the mismatch, the longer one must listen to hear even one beat.

The full width at half maximum (FWHM) follows from `sin²x/x² = ½`, solved by a root finder at `x = 1.39156`: the width in `Δ` is `4x/t = 5.5662/t`.

**Example 4.7** (Height, width and area of the sinc^2 line). This is Exercise 1 of the course's theory companion. With `V = 0.01` (`ħ = 1`), the program measures the peak, the full width (by a root finder on the line itself) and the area (by the trapezoid rule over `|Δ| < 400`, plus the analytic tails `4V²/D`) at three times:

```text
--- Example 4.7: Height, width and area of the sinc^2 line
sin^2 x / x^2 = 1/2 at x = 1.39156: FWHM = 4x/t = 5.5662/t
     t   peak V^2 t^2   FWHM        area     2 pi V^2 t
    10   0.010000      0.556623   0.006283   0.006283
    20   0.040000      0.278311   0.012566   0.012566
    50   0.250000      0.111325   0.031416   0.031416
```

Doubling `t` quadruples the peak, halves the width and doubles the area. The notebook plots the lines, then divides `P` by `V²t²` and plots against `Δt/2`: they collapse onto the single curve `sin²x/x²`.

#### The Line Becomes a Delta Function

In the sense of integrals against smooth functions,

    sin²(Δt/2)/(Δ/2)² → 2πt δ(Δ)      for t → ∞.

Integrated against a function `g(Δ)` that varies slowly on the scale `1/t`, the line gives `2πt g(0)`. The line need only be narrow compared with the structure of what it is integrated against: this is the condition the golden rule will need.

**Example 4.8** (The line becomes a delta function). Integrate the line against a Lorentzian weight of half width `a`, `g(Δ) = (a/π)/(a² + Δ²)`, which plays the role of a smooth distribution of final states. Partial fractions and two standard integrals give a closed form for the ratio of the exact integral to the delta-function limit:

    ∫P g dΔ / (2π|V|²t g(0)) = 1 − (1 − e^{−at})/(at).

The program evaluates the integral by quadrature for `a = 0.5` at three times:

```text
--- Example 4.8: The line becomes a delta function
weight g = Lorentzian of half width a = 0.5; ratio = integral(P g) / (2 pi V^2 t g(0))
     t    a t    ratio (quadrature)   1 - (1 - e^{-at})/(at)
     10      5    0.801348             0.801348
     50     25    0.960000             0.960000
    250    125    0.992000             0.992000
```

The quadrature reproduces the closed form. The limit is reached only as `1 − 1/(at)`: 20% off at `at = 5`, 0.8% off at `at = 125`. The slow approach comes from the line's tails, which fall only as `1/Δ²`.

#### Exercises

**Exercise 4.8.** A laser pulse of duration `t = 1 μs` drives a transition. What is the full width at half maximum of the first-order line, in hertz?

<details><summary>Answer</summary>

The width in angular frequency is `5.5662/t`. In ordinary frequency it is `5.5662/(2πt) = 5.5662/(2π × 10⁻⁶ s) = 0.886 MHz`. This transit-time broadening, independent of the laser's own linewidth, is why precision spectroscopy uses long interaction times.

</details>

**Exercise 4.9.** What fraction of the area of `sin²x/x²` lies in the central lobe, `|x| < π`?

<details><summary>Answer</summary>

Numerical quadrature gives `∫_{−π}^{π} sin²x/x² dx = 0.9028π`, so 90.3% of the area lies in the central lobe and almost 10% in the side lobes. The side lobes decay as `1/x²`, which is why the delta-function limit of Example 4.8 is approached as slowly as `1/(at)`.

</details>

### 4.2.3 First Order Against Rabi's Formula

The driven two-level system in the rotating-wave approximation is exactly solvable (the quantum mechanics book, §7.4.1), a clean benchmark for first order.

#### Weak Driving

The course module writes the driven two-level Hamiltonian, after the rotating-wave approximation, as `H = [[0, Ve^{iωt}], [V*e^{−iωt}, ω_fi]]` (`ħ = 1`). Its exact solution from `c = (1, 0)` is **Rabi's formula**,

    P_{i→f}(t) = (4|V|²/W²) sin²(Wt/2),      W = √(Δ² + 4|V|²),

which `two_level_exact_transition_probability(coupling, detuning, t)` evaluates (the first course writes it with the Rabi frequency `Ω = 2|V|`). The module's `integrate_driven_two_level` integrates the time-dependent Schrödinger equation with an adaptive Runge–Kutta method (DOP853), an independent check that does not use the closed form.

Expanding in `V`: `4|V|²/W² = (4|V|²/Δ²)(1 − 4|V|²/Δ² + …)` and `sin²(Wt/2) = sin²(Δt/2) + O(|V|²t)`, so the leading term is the first-order line. For `Δ = 0`, `sin²(|V|t) = |V|²t² − |V|⁴t⁴/3 + …`, whose first term is again first order. First order is Rabi's formula to order `|V|²`, with corrections of relative size `|V|²/Δ²` or `|V|²t²`.

**Example 4.9** (Weak detuned driving: first order against Rabi). With `V = 0.01`, `Δ = 0.3` and `t = 10`, the program computes all three:

```text
--- Example 4.9: Weak detuned driving: first order against Rabi
V = 0.01, Delta = 0.3, t = 10: first order 0.004422, exact (Rabi) 0.004405, integrated TDSE 0.004405
  first order / exact = 1.003981
```

The integration confirms Rabi's formula to `10⁻⁸`. First order is 0.4% high, of the size `4V²/Δ² = 0.0044`: excellent for weak, detuned driving.

#### Where First Order Fails

On resonance, first order gives `P = |V|²t²` against the exact `sin²(|V|t)`. The quadratic growth cannot go on, since a probability cannot exceed 1: first order is a small-`P` expansion, and a small `V` does not make `P` small if one waits long enough. What it misses is the *depletion* of the initial state. It assumes `c_i = 1` throughout, pumping amplitude from a source that is in reality running dry. Pouring from a full jug into a glass, "flow × time" predicts the level well while the glass is nearly empty, and absurdly once it predicts more water than the jug held.

**Example 4.10** (The pi pulse). A resonant drive with `V = 0.05` applied for `t = π/(2V) = 31.42` is a π pulse: it inverts the population exactly. The program computes:

```text
--- Example 4.10: The pi pulse
V = 0.05, Delta = 0.0, t = 31.42: first order 2.467401, exact (Rabi) 1.000000, integrated TDSE 1.000000
  pi^2/4 = 2.467401
```

First order predicts a "probability" of `π²/4 = 2.47`. The weak coupling is no protection, because the small parameter is `Vt`, and a π pulse has `Vt = π/2`. A *rate* derived at first order therefore describes only the early stage of a process; extending it to long times needs an argument that [§4.3.2](#432-a-level-decaying-into-a-ladder) supplies for decay into a continuum.

#### Exercises

**Exercise 4.10.** On resonance, at what value of `Vt` does first order overestimate `P` by 10%? What is the exact probability there?

<details><summary>Answer</summary>

Solve `(Vt)²/sin²(Vt) = 1.1`. A root finder gives `Vt = 0.5322`. The series `x²/sin²x ≈ 1 + x²/3` gives the estimate `x = √0.3 = 0.5477`. The exact probability there is `sin²(0.5322) = 0.2575`. First order is already 10% too high when only a quarter of the population has moved: "small `P`" means `P` well below ¼, not merely below 1.

</details>

**Exercise 4.11.** For the weak detuned drive of Example 4.9 (`V = 0.01`, `Δ = 0.3`), first order oscillates at `Δ` and the exact probability at `W`. Compute `W − Δ`, compare it with `2V²/Δ`, and find the time after which the two oscillations are half a period out of step. What physical effect does first order miss?

<details><summary>Answer</summary>

`W − Δ = √(0.09 + 0.0004) − 0.3 = 6.659 × 10⁻⁴`, against `2V²/Δ = 6.667 × 10⁻⁴`. The oscillations are half a period out of step after `t = π/(W − Δ) ≈ 4718`. First order misses the shift of the two levels by the drive (each moves by `V²/Δ`, in opposite directions), the AC Stark or light shift: a secular error like that of Example 4.3, invisible at short times and decisive at long ones.

</details>

## 4.3 Fermi's Golden Rule

A single final state gives an oscillating probability. A continuum gives something new: a constant rate, and exponential decay. [§4.3.1](#431-from-a-probability-to-a-rate) derives the rate, [§4.3.2](#432-a-level-decaying-into-a-ladder) tests it on an exactly solvable ladder of 801 states, and [§4.3.3](#433-where-the-golden-rule-fails) maps out where it holds.

### 4.3.1 From a Probability to a Rate

Integrated against a density of final states, the linearly growing area of the `sinc²` line of [§4.2.2](#422-the-sinc-squared-line) becomes a probability that grows linearly in time.

#### Summing the Line over a Continuum

Let the final states form a continuum with **density of states** `ρ(E)`, the number of states per unit energy. Under a constant perturbation, the probability of having left `|i⟩` is a sum that becomes an integral:

    P_{i→any}(t) = Σ_f |V_fi|²/ħ² · sin²(Δ_f t/2)/(Δ_f/2)² = ∫ dE_f ρ(E_f) |V_fi|²/ħ² · sin²(Δt/2)/(Δ/2)²,

with `Δ = (E_f − E_i)/ħ` (for a harmonic perturbation, `Δ = (E_f − E_i)/ħ − ω` and `F_fi` replaces `V_fi`). With `dE_f = ħ dΔ`, and `ρ|V_fi|²` slowly varying over the line width `~1/t`, the line acts as `2πt δ(Δ)` (Example 4.8) and

    P_{i→any}(t) = (ħρ|V_fi|²/ħ²) · 2πt = (2π/ħ)|V_fi|² ρ(E_i) t.

The probability grows linearly, at the constant rate

    Γ = (2π/ħ) |V_fi|² ρ(E_f),      E_f = E_i (+ ħω for absorption).

This is **Fermi's golden rule**. Dirac (1927) derived it in his theory of the emission and absorption of radiation, and Fermi (1950) called it "Golden Rule No. 2" in his nuclear physics lectures. The module's `golden_rule_rate(coupling, density_of_states, hbar=1.0)` evaluates it.

Said another way: each final state alone would oscillate as in Example 4.5, but their energies differ, so at time `t` only states within `~ħ/t` of `E_i` are still filled coherently. That window narrows as `1/t` while the probability in each state inside it grows as `t²`, and the product grows as `t`.

The golden rule is a **leaky bucket**. Coupling to one final state is two buckets joined by a pipe, and the water sloshes back and forth (Rabi oscillation). A continuum is a hole into an infinite floor: the many final states, each with its own phase, never stay in step, and what leaves does not return. The size of the hole is `|V|²ρ`, the coupling times the number of ways out.

| | one final state | continuum of final states |
|---|---|---|
| short times | `P ≈ |V|²t²/ħ²` | `P ≈ Σ_f |V_fi|²t²/ħ²` |
| later | oscillates (Rabi) | grows linearly, rate `Γ` |
| long times | returns to the start | `P_surv = e^{−Γt}` ([§4.3.2](#432-a-level-decaying-into-a-ladder)) |
| analogy | two buckets and a pipe | a leaky bucket |

**Example 4.11** (The three scales of the ladder model). [§4.3.2](#432-a-level-decaying-into-a-ladder) couples a level at `E = 0` with `V = 0.03` to 801 levels spaced `δ = 0.025`, a discretized continuum of density `ρ = 1/δ = 40`. The derivation needs the line to be wider than the spacing (so the sum is an integral) and narrower than the band `B = Nδ` (so `ρ|V|²` is constant across it). The program evaluates the rate and the scales:

```text
--- Example 4.11: The three scales of the ladder model
V = 0.03, spacing delta = 0.025, rho = 1/delta = 40, 801 levels, band B = N delta = 20.025
  golden rule Gamma = 2 pi V^2 rho = 0.226195, lifetime 1/Gamma = 4.4210
  scales: delta = 0.025  <<  Gamma = 0.2262  <<  B = 20.025
  times:  1/B = 0.0499  <<  1/Gamma = 4.4210  <<  Heisenberg time 2 pi/delta = 251.33
  line width at t = 1/Gamma: 5.5662 Gamma = 1.2590
```

At the lifetime `t = 1/Γ` the line is 1.26 wide: fifty spacings wide, so it sees a smooth distribution, and sixteen times narrower than the band, so it sees a flat one. The golden rule should hold from `t ≈ 1/B` to the **Heisenberg time** `2π/δ`, when the ladder's discreteness becomes visible; [§4.3.3](#433-where-the-golden-rule-fails) visits both ends.

#### Counting States

Densities of states come from counting. A particle in a cubic box of side `L` with hard walls has wave vectors `k = (π/L)(n_x, n_y, n_z)` with positive integers `n_i`. The number of states with `|k| < K` is the number of integer points in an octant of radius `R = KL/π`, approximately its volume:

    N(K) ≈ (1/8)(4π/3)(KL/π)³ = 𝒱K³/(6π²),      𝒱 = L³.

With `E = ħ²k²/2m`, differentiating gives `ρ(E) = dN/dE = 𝒱mk/(2π²ħ²)`, growing as `√E`. For photons, `ω = ck` with two polarizations, so `N(ω) = 𝒱ω³/(3π²c³)`; per unit volume and ordinary frequency this is `8πν²/c³`, the mode density behind Planck's law (the quantum mechanics book, §1.1.1). The volume always cancels in the end: `ρ` grows as `𝒱` while a matrix element to a box-normalized plane wave shrinks as `1/√𝒱`. The box is a bookkeeping device, like a numerical grid, that makes the continuum countable.

**Example 4.12** (Counting states in a box). The program counts the positive integer triples inside a sphere of radius `R = 100`, and compares with the octant volume and with Weyl's two-term law, which subtracts the points that the hard walls exclude (those on the coordinate planes, `n_i = 0`):

```text
--- Example 4.12: Counting states in a box
positive integer triples with nx^2 + ny^2 + nz^2 <= R^2, R = 100:
  count 511776   octant volume pi R^3/6 = 523599   with the wall term - 3 pi R^2/8: 511818
  relative difference: octant -0.0226, with wall term -0.000082
```

The volume overestimates the count by 2.3%, which is `9/(4R)`: the wall term is a surface correction of relative size `1/R`, and with it the count agrees to `8 × 10⁻⁵`. For green light in a 1 cm box, `R = 2L/λ ≈ 4 × 10⁴`, and the volume term alone is exact for all practical purposes.

#### Exercises

**Exercise 4.12.** Restore all constants in the golden rule and check its dimensions. Then explain why the golden rule contains `|V|²` and not `|V|`.

<details><summary>Answer</summary>

`[|V|²ρ/ħ] = energy² × (1/energy)/(energy × time) = 1/time`. The rule contains `|V|²` because a probability is the square of an amplitude linear in `V`. Halving the coupling quadruples the lifetime, which is why weakly coupled (forbidden, metastable) states live so long.

</details>

**Exercise 4.13.** Show that a free particle in two dimensions has a constant density of states, `ρ = mA/(2πħ²)` for area `A`. Check the counting by the lattice points in a quarter disc.

<details><summary>Answer</summary>

The number of states with `|k| < K` in a square of side `L` with hard walls is the number of positive integer points in a quarter disc of radius `R = KL/π`, about `πR²/4 = AK²/(4π)`. With `K² = 2mE/ħ²`, `N(E) = mAE/(2πħ²)`, whose derivative is the constant `mA/(2πħ²)`. For `R = 400` the program counts 125,256 points, against `πR²/4 − R = 125,264` (the `−R` is the two-dimensional wall term).

</details>

### 4.3.2 A Level Decaying into a Ladder

The derivation made three approximations: first order, a smooth continuum, and a long-but-not-too-long time. An exactly solvable model shows which matter.

#### The Ladder Model

The module builds the Hamiltonian of a single level `|0⟩` coupled with the same matrix element `V` to `N` equally spaced levels `E_k = kδ`, `k = −(N − 1)/2, …, (N − 1)/2`:

```python
def discretized_continuum_hamiltonian(n_levels, spacing, coupling, level_energy=0.0):
    e = spacing * (np.arange(n_levels) - (n_levels - 1) / 2)
    h = np.diag(np.concatenate([[level_energy], e])).astype(float)
    h[0, 1:] = coupling
    h[1:, 0] = coupling
    return h
```

The "arrowhead" matrix is the simplest model of an excited atom coupled to photon modes, or a molecular state coupled to the vibrational levels of another (the setting of Bixon and Jortner 1968). `survival_probability(hamiltonian, psi0, times)` computes `P(t) = |⟨0|e^{−iHt}|0⟩|²` from one diagonalization, `⟨0|e^{−iHt}|0⟩ = Σ_n |⟨n|0⟩|²e^{−iE_n t}`, exact to rounding at every time.

**Example 4.13** (A level decaying into 801 states). The program computes `P(t)` at 201 times in `[0, 20]` and fits a straight line to `ln P` on `t ∈ [2, 20]`:

```text
--- Example 4.13: A level decaying into 801 states
ladder: 801 levels, spacing 0.025, V = 0.03: golden rule 2 pi V^2 rho = 0.226195, fitted decay rate (t in [2, 20]) 0.227836 (+0.73%)
```

The decay is exponential at the golden-rule rate to 0.73%; the notebook shows a straight line in `ln P` over ten decades. A formula derived for small probabilities describes the decay down to `P = 10⁻¹⁰`. The next topic explains why, the one after explains the 0.73%.

#### Exponential Decay Beyond First Order

First order predicts `P_surv = 1 − Γt`, negative for `t > 1/Γ`; the exponential `e^{−Γt}` is its resummation, found by Weisskopf and Wigner (1930) in their theory of natural linewidths.

Write the amplitude equations of [§4.1.1](#411-removing-the-known-motion) for the ladder, with `E₀ = 0`:

    i ċ₀ = Σ_k V e^{−iE_k t} c_k,      i ċ_k = V e^{iE_k t} c₀.

Integrate the second equation, `c_k(t) = −iV∫₀ᵗ e^{iE_k t′}c₀(t′)dt′`, and substitute into the first. The ladder amplitudes are eliminated, and an exact equation for `c₀` alone remains:

    ċ₀(t) = −∫₀ᵗ K(t − t′) c₀(t′) dt′,      K(s) = Σ_k V² e^{−iE_k s}.

The **memory kernel** `K(s)` says how much the amplitude at an earlier time still affects its rate of change. For a flat band of width `B` and density `ρ`, `K(s) = V²ρ∫_{−B/2}^{B/2}e^{−iεs}dε = 2V²ρ sin(Bs/2)/s`, a spike of height `NV²` and width `~1/B` around `s = 0` whose area is `2πV²ρ = Γ`. If `c₀` changes slowly on the time scale `1/B`, the kernel acts as `Γδ(t − t′)`, and the delta function at the end of the integration range counts half:

    ċ₀ = −(Γ/2) c₀,      c₀(t) = e^{−Γt/2},      P_surv = e^{−Γt}.

No assumption about small `P` was made, only that the continuum *forgets* quickly: its memory time `1/B` is short compared with `1/Γ`. This **Markov approximation** is why the exponential holds far beyond first order. The loss at each moment is proportional to what is left, as the flow from a leaky bucket is proportional to the water above the hole.

**Example 4.14** (Exponential decay beyond first order). The program evaluates the exact survival at `Γt = 0.5, 1, 2, 4`, against the golden-rule exponential, a refined exponential explained in the next topic, and first order:

```text
--- Example 4.14: Exponential decay beyond first order
  Gamma t    exact P    e^(-Gamma t)   Z^2 e^(-Gamma' t)   first order 1 - Gamma t
    0.5    0.613090   0.606531       0.613124          +0.500000
    1.0    0.370584   0.367879       0.370534          +0.000000
    2.0    0.135361   0.135335       0.135328          -1.000000
    4.0    0.018062   0.018316       0.018051          -3.000000
  Z^2 = 1/(1 - c)^2 = 1.014539, Gamma' = Gamma/(1 - c) = 0.227833
```

First order is absurd beyond `Γt = 1`. The golden-rule exponential is within 1.5% at every time; the refined form `Z²e^{−Γ′t}`, derived next, is within 0.06%.

#### The Self-Energy and the Band Edges

The exponential and its corrections are clearest in the **resolvent** `(z − H)⁻¹` at complex energy `z`. Eliminating the ladder (the Laplace transform of the memory equation) gives

    G(z) = ⟨0|(z − H)⁻¹|0⟩ = 1/(z − E₀ − Σ(z)),      Σ(z) = Σ_k V²/(z − E_k).

`Σ(z)` is the **self-energy**, the level's energy shift due to the ladder. The amplitude is `⟨0|e^{−iHt}|0⟩ = (i/2π)∫dE e^{−iEt}G(E + i0⁺)`, and a pole of `G` at `z_p = E_p − iΓ_p/2` gives `Z e^{−iE_p t}e^{−Γ_p t/2}`, with the **residue** `Z = 1/(1 − Σ′(z_p))`.

For an infinite ladder, `Σ_k 1/(z − kδ) = (π/δ)cot(πz/δ)`. A few spacings above the real axis `cot → −i`, so `Σ = −iπV²/δ = −iΓ/2`, the pole is at `−iΓ/2`, `Z = 1`, and the amplitude is exactly `e^{−Γt/2}`: the golden rule is exact for the infinite ladder, until time resolves the spacing.

The finite ladder lacks the levels beyond `±B/2`. Each would have contributed `V²/(z − E_k) ≈ −V²/E_k − V²z/E_k²`; the first terms cancel in pairs `±E_k`, the second do not, and removing them gives

    Σ(z) − (−iΓ/2) ≈ +2V²ρ z ∫_{B/2}^{∞} dε/ε² = (4V²/(δB)) z ≡ c z.

The pole condition `z + iΓ/2 − cz = 0` moves the pole to `−iΓ/(2(1 − c))`, so the decay rate becomes `Γ′ = Γ/(1 − c)`, and the residue becomes `Z = 1/(1 − c)`. The survival probability in the exponential regime is `Z²e^{−Γ′t}`. That is the refined column of Example 4.14.

**Example 4.15** (The self-energy and the band edges). The program sums `Σ(z)` over the 801 levels at two complex energies near the band centre, compares with `−iΓ/2 + cz`, and compares the corrected rate with the fit of Example 4.13:

```text
--- Example 4.15: The self-energy and the band edges
c = 4 V^2/(delta B) = 0.007191
  Sigma(0.1+0.1i) = +0.0007191-0.1123782i   -i Gamma/2 + c z = +0.0007191-0.1123782i
  Sigma(0.5+0.2i) = +0.0035971-0.1116557i   -i Gamma/2 + c z = +0.0035955-0.1116591i
  band-corrected rate Gamma/(1 - c) = 0.227833, fitted 0.227836, ratio 1.000012
```

The self-energy is `−iΓ/2 + cz` to all printed digits near the centre (further out, a term of order `z³` appears in the sixth decimal), and the corrected rate matches the fit to `1.2 × 10⁻⁵`. The 0.73% is a property of this continuum, a band whose missing tails pull on the level, not an error of the golden rule. Self-energies and poles are the language in which a course in quantum field theory computes decay rates and level shifts.

#### Exercises

**Exercise 4.14.** Evaluate `c = 4V²/(δB)` for the model, and use it to predict the excess of the fitted rate over the golden rule, and the intercept of the fitted line `ln P` at `t = 0`.

<details><summary>Answer</summary>

`c = 4 × 0.0009/(0.025 × 20.025) = 0.007191`, so `Γ/(1 − c) = 1.00724Γ`, an excess of 0.72% against the fitted 0.73%. The fitted line extrapolates to `ln Z² = −2 ln(1 − c) = 0.0144` at `t = 0`: the exponential regime lies above `e^{−Γt}` by `Z² = 1.0145`, because the decay starts quadratically and loses less at first.

</details>

**Exercise 4.15.** Predict the fitted rate for a ladder of 1601 levels at the same spacing and coupling, and check with the module.

<details><summary>Answer</summary>

Doubling the band halves `c` to 0.003598, predicting an excess of 0.36%. With `discretized_continuum_hamiltonian(1601, 0.025, 0.03)` the fitted rate is 0.227012, against `Γ/(1 − c) = 0.227011`. The golden rule is the limit `B → ∞` at fixed density.

</details>

**Exercise 4.16.** Move the level off the band centre, to `E₀ = 5` (`level_energy=5.0`). Show that the level is shifted by `Re Σ(E₀) = V²ρ ln((B/2 + E₀)/(B/2 − E₀))`, and compare with the module.

<details><summary>Answer</summary>

For real `E` in a flat band, `Re Σ(E)` is the principal value `V²ρ P∫dε/(E − ε) = V²ρ ln((B/2 + E)/(B/2 − E)) = 0.036 × ln(15.0125/5.0125) = 0.039490`. The level is pushed up, away from the larger part of the band (levels repel). Fitting the phase of the computed amplitude on `[2, 15]` gives 0.039864, and the rate is `1.0097Γ`; both carry the factor `1/(1 − Σ′(E₀)) = 1.00967`, with `Σ′ = V²ρ(1/(B/2 + E₀) + 1/(B/2 − E₀))`, which predicts 0.039872. A level shifted by its coupling to a continuum is the mechanism of the Lamb shift ([§9.4.2](09-atomic-structure.md#942-the-lamb-shift)).

</details>

### 4.3.3 Where the Golden Rule Fails

The exponential law holds after the continuum has forgotten the start, `t ≫ 1/B`, and before it reveals its discreteness, `t ≪ 2π/δ`. The ladder shows both ends, and what happens when the coupling closes the window.

#### Before the Rate: Quadratic Loss

At times shorter than the memory time `1/B`, the kernel `K(s)` has not yet decayed from its initial value `K(0) = Σ_k V² = NV²`, and `c₀ ≈ 1`. The memory equation gives `ċ₀ ≈ −NV²t`, so `c₀ ≈ 1 − NV²t²/2` and

    1 − P_surv ≈ NV² t² = (ΔH)² t²/ħ²,

where `(ΔH)² = Σ_k V²` is the energy variance of the initial state. This is general, since `⟨0|e^{−iHt}|0⟩ = 1 − i⟨H⟩t − ⟨H²⟩t²/2 + …`: every survival probability starts quadratically, and an exponential, with slope `−Γ` at `t = 0`, is impossible at the very start. A car starting from rest covers distance as `t²` before it reaches cruising speed.

**Example 4.16** (Before the rate: quadratic loss). The program compares the exact loss with the quadratic law and with the golden-rule `Γt` at three short times:

```text
--- Example 4.16: Before the rate: quadratic loss
      t     1 - P      N V^2 t^2   Gamma t
   0.02   0.000288   0.000288   0.004524
   0.05   0.001789   0.001802   0.011310
   0.10   0.006996   0.007209   0.022619
  N V^2 t^2 = Gamma t at t = Gamma/(N V^2) = 2 pi/B = 0.3138
```

At `t = 0.05 = 1/B` the loss is the quadratic `NV²t²`, six times smaller than `Γt`: there is no rate yet. The laws cross at `t = 2π/B = 0.31`. The quadratic start underlies the **quantum Zeno effect** (Misra and Sudarshan 1977) of [§10.4.2](10-open-systems.md#1042-the-quantum-zeno-effect): measurements repeated faster than `1/B` keep resetting the system to the quadratic regime, slowing or freezing the decay.

#### After the Heisenberg Time: Revivals

The ladder's kernel `K(s) = V²Σ_k e^{−ikδs}` is periodic with period `T = 2π/δ`, the Heisenberg time: at `s = T` all the phases are back in step and the memory returns. To see the consequence, expand the cotangent for `Im z > 0`, `cot w = −i(1 + 2Σ_{n≥1}e^{2inw})`, so with `w = πz/δ`,

    Σ(z) = −i(Γ/2)(1 + 2Σ_{n≥1} e^{inTz}).

Each factor `e^{inTz}` is a delay by `nT` in time. Expanding `G = 1/(z + iΓ/2 + iΓΣ_n e^{inTz})` in powers of the delay terms and transforming back gives, for `T < t < 2T` (Bixon and Jortner 1968),

    ⟨0|e^{−iHt}|0⟩ = e^{−Γt/2} − Γ(t − T) e^{−Γ(t−T)/2}.

The first term is the original decay, by now negligible; the second is an echo starting at `t = T`. Its square `Γ²(t − T)²e^{−Γ(t−T)}` peaks at `t = T + 2/Γ` with height `(2/e)² = 0.5413`. A choir whose singers hold equally spaced pitches loses its chord into noise, but after one beat period every singer is back in phase and the chord sounds again.

**Example 4.17** (The revival at the Heisenberg time). This is Exercise 3 of the course's theory companion. The program finds the revival of the 801-level ladder, compares the amplitude with the formula on `[T, 1.5T]`, and repeats with twice the band:

```text
--- Example 4.17: The revival at the Heisenberg time
Heisenberg time 2 pi/delta = 251.33; just before it P = 1.41e-09
  801 levels: revival peak P = 0.5493 at t = 260.04
  picket fence: P = (2/e)^2 = 0.5413 at t = T + 2/Gamma = 260.17
  max |amplitude - picket-fence formula| on [T, 1.5 T]: 0.0067
  1601 levels: revival peak P = 0.5453 at t = 260.10
```

Having decayed to `10⁻⁹`, the level returns to 55% occupation. The finite ladder is 1.5% above the infinite-ladder prediction, and doubling the band halves the difference. Every "continuum" of a finite system has a Heisenberg time; for a small molecule or a quantum dot it can be short enough for a decayed state to come back.

#### From Weak to Strong Coupling

Two numbers decide whether the golden-rule window exists. The decay must finish before the Heisenberg time, `ΓT = (2πV/δ)² ≫ 1`: a coupling larger than the spacing. And the decaying level's width must be narrow compared with the band, `Γ ≪ B`.

**Example 4.18** (From weak to strong coupling). The program repeats the decay for four couplings, fitting `ln P` on `t ∈ [0.25/Γ, 2.5/Γ]` (cut at `0.8T`), and also reports how much of `|0⟩`'s weight lies in eigenstates outside the band:

```text
--- Example 4.18: From weak to strong coupling
     V      Gamma     Gamma T   Gamma/B   fit/Gamma   weight outside band
  0.005   0.006283      1.58   0.0003    1.0002      0.0000
  0.030   0.226195     56.85   0.0113    1.0072      0.0000
  0.060   0.904779    227.40   0.0452    1.0282      0.0000
  0.300  22.619467   5684.89   1.1296    0.4326      0.4476
```

For `V = 0.005` the decay before `T` is still exponential at the golden-rule rate, but only 79% has decayed when the echo arrives. For `V = 0.03` and `0.06` the golden rule holds, with the band correction growing as `V²`. For `V = 0.3`, `Γ` exceeds the band, the fitted "rate" is meaningless, and 45% of the initial state sits in two eigenstates pushed outside the band, which never decay: a strongly coupled level forms bound "dressed" states instead of leaking away.

| regime | condition | survival |
|---|---|---|
| memory | `t ≲ 1/B` | `1 − (ΔH)²t²/ħ²` |
| golden rule | `1/B ≪ t ≪ 2π/δ` | `e^{−Γt}` |
| revivals | `t ≳ 2π/δ` | echoes at `T, 2T, …` |
| strong coupling | `Γ ≳ B` | partial, non-exponential |

#### Exercises

**Exercise 4.17.** Predict the second revival, for `2T < t < 3T`, and compare with the 801-level ladder.

<details><summary>Answer</summary>

Collect the terms of `G` with the factor `e^{2iTz}`: `−iΓe^{2iTz}G₀²` (from `n = 2`) and `(−iΓ)²e^{2iTz}G₀³` (the `n = 1` term twice), with `G₀ = 1/(z + iΓ/2)`. Transforming back with `s = t − 2T`, `G₀² → −is e^{−Γs/2}` and `G₀³ → −(s²/2)e^{−Γs/2}`, so the amplitude is `(−Γs + Γ²s²/2)e^{−Γs/2}`. With `x = Γs`, `P = x²(1 − x/2)²e^{−x}`, whose maxima satisfy `x² − 6x + 4 = 0`, `x = 3 ± √5`. The larger peak, at `x = 3 + √5`, has `P = 0.3819` at `t = 2T + 5.236/Γ = 525.80`. The ladder gives 0.3875 at 525.55. The echo of an echo is weaker and broader, and has a small precursor at `x = 3 − √5`.

</details>

**Exercise 4.18.** Measure the ladder's level every `τ = 0.05` for a total time 5 (100 measurements), each measurement projecting it back onto `|0⟩` or not. Estimate the survival, and compare with the unobserved decay.

<details><summary>Answer</summary>

Each interval is in the quadratic regime, with survival `1 − 0.001789` (Example 4.16), so after 100 intervals `P = (1 − 0.001789)¹⁰⁰ = 0.836`. Unobserved, the level survives with `P(5) = 0.325 ≈ Z²e^{−5Γ′}`. The effective rate, `−ln(0.836)/5 = 0.036`, is six times smaller than `Γ′ = 0.228`. As `τ → 0`, `(1 − (ΔH)²τ²)^{t/τ} → 1`: the quantum Zeno effect of [§10.4.2](10-open-systems.md#1042-the-quantum-zeno-effect).

</details>

**Exercise 4.19.** An excited atom in free space decays by emitting a photon. Which of the conditions of this section are satisfied, and how well?

<details><summary>Answer</summary>

The photon continuum has no spacing (`T → ∞`) and no nearby edge: the "band" is the scale on which `|V|²ρ ∝ ω³` changes, of order `ω` itself. For hydrogen 2p, `Γ/ω ≈ 4 × 10⁻⁸` (Example 4.24), so the golden-rule window spans more than seven decades in time. The quadratic regime lasts about an optical period, and departures from the exponential law, though they exist, are very hard to observe.

</details>

## 4.4 Sudden Changes and Spontaneous Emission

[§4.4.1](#441-the-sudden-limit) treats a strong change made so fast that the state cannot respond. [§4.4.2](#442-spontaneous-emission) applies the golden rule to the modes of the electromagnetic field and computes the lifetime of excited hydrogen.

### 4.4.1 The Sudden Limit

If a change is strong but fast, an approximation without any expansion takes over.

#### Sudden and Adiabatic

Let the Hamiltonian change from `H_old` to `H_new` over a time `τ`. The propagator of the change differs from the identity (up to a phase) by terms of order `ΔE τ/ħ`, with `ΔE` the spread of energies involved. If `τ ≪ ħ/ΔE`, the state is unchanged, and it is re-expanded in the new eigenstates:

    P_n = |⟨n_new|ψ_old⟩|².

This is the **sudden approximation**. The opposite, a change slow compared with `ħ` over the smallest gap, is the **adiabatic** limit of [Chapter 5](05-geometric-phases.md#51-the-adiabatic-theorem), in which the state follows the instantaneous eigenstate. The magician's tablecloth trick is sudden; carrying the table slowly across the room is adiabatic.

| | sudden | adiabatic |
|---|---|---|
| condition | `τ ≪ ħ/ΔE` | `τ ≫ ħ/(gap)` |
| state during the change | frozen | follows the eigenstate |
| result | `P_n = |⟨n_new|ψ_old⟩|²` | stays in level `n` |
| energy | `⟨H_new⟩` in the old state | `E_n` of the new level |

**Example 4.19** (An infinite well doubles its width suddenly). This is Exercise 7 of the course's theory companion. The ground state of a well of width `L`, `ψ = (2/L)^{1/2}sin(πx/L)`, is expanded in the eigenstates `φ_n = L^{−1/2}sin(nπx/2L)` of the doubled well. With `u = πx/L`,

    ⟨φ₁|ψ⟩ = (√2/π)∫₀^π sin u sin(u/2) du = (√2/π)(4/3),      P₁ = 32/(9π²) = 0.360253.

For `n = 2`, `φ₂ = L^{−1/2}sin(πx/L)` is `ψ/√2` on `[0, L]`, so `⟨φ₂|ψ⟩ = 1/√2` and `P₂ = ½`. The program takes eigenvectors of the finite-difference Hamiltonians on a 999-point grid (`grid`, `fd_hamiltonian` and `eigenstates` of the module):

```text
--- Example 4.19: An infinite well doubles its width suddenly
old ground state of [0, 1] expanded in the eigenstates of [0, 2] (grid of 999 points)
  P(n=1) = 0.360251   32/(9 pi^2) = 0.360253
  P(n=2) = 0.500000   1/2
  P(n=3) = 0.129692   P(n=4) = 1.16e-24   sum over n <= 40: 0.999991
```

Half the probability lands in the *excited* state `n = 2`, whose shape inside the old well is the old ground state. For even `n = 2m ≥ 4`, `φ_n` restricted to `[0, L]` is an excited state of the old well, orthogonal to `ψ`, so `P_n = 0`. The odd states share the rest, `P_n = 32/(π²(4 − n²)²)`, so `P₃ = 0.1297`. A slow expansion leaves the particle in `n = 1` with probability 1.

#### Tritium Beta Decay

In tritium β decay, `³H → ³He⁺ + e⁻ + ν̄`, the nuclear charge jumps from `Z = 1` to `Z = 2` around the 1s electron. With `ψ_{1s,Z} = (Z³/π)^{1/2}e^{−Zr}` (atomic units, lengths in `a₀`),

    ⟨1s, Z′|1s, Z⟩ = 4(ZZ′)^{3/2}∫₀^∞ r²e^{−(Z+Z′)r}dr = (2√(ZZ′)/(Z + Z′))³ = 16√2/27,      P(1s) = 0.7023.

The module computes the closed form with `hydrogenic_1s_overlap(z1, z2)` and the probability by radial quadrature with `sudden_transition_probability(n_new, n_old, l, z_new, z_old)`, built on `hydrogenic_radial_wavefunction(n, l, r, z)`.

**Example 4.20** (Tritium beta decay in the sudden limit). The program checks the overlap and estimates how sudden the change is, for a β electron of 5 keV (the spectrum ends at 18.6 keV):

```text
--- Example 4.20: Tritium beta decay in the sudden limit
tritium -> 3He+: <1s,Z=2|1s,Z=1> = 0.838052, P(1s) closed form 0.702332, quadrature 0.702332
  a 5 keV electron: v/c = 0.1389, v = 19.0 atomic units of speed
  time to cross a0: 1.271e-18 s = 0.0525 atomic time units (2.4189e-17 s)
```

The β electron, at 19 atomic units of speed against 1–2 for the bound electron, leaves in a twentieth of the atomic time `ħ/E_h`: the sudden approximation is excellent. In 70% of decays the ion is born in its ground state, otherwise excited or ionized. Only `s` states are reached: the change of `Z` is spherically symmetric, so `⟨n l m|1s⟩` contains `∫Y_{lm}*Y_{00}dΩ = δ_{l0}δ_{m0}`, whatever the degeneracy of the new levels.

#### Energy Bookkeeping

The sudden limit conserves the *state*, not the energy. The mean energy afterwards is `⟨ψ_old|H_new|ψ_old⟩`, and its excess over the new ground state was given to the system by the change.

**Example 4.21** (The energy given to the electron). This is Exercise 5 of the course's theory companion. With `H_new = T − 2/r`, the mean energy in the old 1s state is `⟨T⟩ − 2⟨1/r⟩`. The program computes both expectation values by quadrature, with `⟨T⟩ = ½∫|R′|²r²dr`:

```text
--- Example 4.21: The energy given to the electron
in the old state: <T> = 0.500000, <1/r> = 1.000000; <H_new> = <T> - 2<1/r> = -1.500000 hartree
  above the He+ ground state -2: 0.500000 hartree = 13.6057 eV
```

The mean energy is `−1.5 E_h`, half a hartree above the He⁺ ground state: on average 13.6 eV goes to the electron, all of it carried by the 30% of decays that excite or ionize. It is taken from the β electron and antineutrino, which is why precision measurements of the neutrino mass at the end of the tritium spectrum must correct for the final states of the daughter ion.

#### Exercises

**Exercise 4.20.** For the doubled well of Example 4.19, compare the mean energy after a sudden expansion with the final energy after a slow one.

<details><summary>Answer</summary>

Inside `[0, L]` the two Hamiltonians are the same operator and the old state vanishes outside, so `⟨H_new⟩ = E_old = π²/2` (`ħ = m = L = 1`; the grids give 4.934786 for both). The sudden expansion does no work: the wall leaves faster than the particle can push on it. A slow expansion ends in the new ground state, at `π²/8`, a quarter of `E_old`: the particle does work on the moving wall, like a gas on a slow piston.

</details>

**Exercise 4.21.** Find the probability that tritium β decay leaves ³He⁺ in its 2s state.

<details><summary>Answer</summary>

In atomic units, `ψ_{2s}(Z = 2) = π^{−1/2}(1 − r)e^{−r}` and `ψ_{1s}(Z = 1) = π^{−1/2}e^{−r}`. The overlap is `4∫₀^∞(1 − r)r²e^{−2r}dr = 4(¼ − ⅜) = −½`, so `P(2s) = ¼` (`sudden_transition_probability(2, 1, 0, 2, 1)` gives 0.250000), and `P(1s) + P(2s) = 0.952332`. The `ns` states up to `n = 8` take 0.9725; the rest goes to higher states and the continuum.

</details>

### 4.4.2 Spontaneous Emission

An isolated excited atom decays even in the dark. A classical field cannot cause this, since zero field is no perturbation; a quantized field can.

#### Why the Vacuum Makes Atoms Decay

Each mode of the field in a box of volume `𝒱` is a harmonic oscillator (the quantum mechanics book, §5.1.2), whose electric field is `√(ħω/(2ε₀𝒱))(a ε e^{ik·r} − h.c.)` with polarization `ε`; the atom couples through `H′ = e r·E`. Emission into an empty mode has the matrix element `⟨1|a†|0⟩ = 1`: the vacuum's zero-point fluctuations do the "stimulating". With `n` photons present, emission goes as `n + 1` and absorption as `n`; a classical field is the large-`n` limit, where the "+1" is invisible.

Per mode, `|V_fi|² = (ħω/(2ε₀𝒱))e²|ε·r_fi|²`, and one polarization has `𝒱ω²dΩ/(8π³ħc³)` modes per unit energy in a solid angle `dΩ`, so the volume cancels. The two polarizations perpendicular to `k̂` give `|r_fi|² − |k̂·r_fi|²`, which integrates over directions to `(8π/3)|r_fi|²`. The rate is

    A = (2π/ħ)(ħω e²/(2ε₀))(ω²/(8π³ħc³))(8π/3)|r_fi|² = ω³ e²|⟨f|r|i⟩|²/(3πε₀ħc³).

This is the **Einstein A coefficient**, `spontaneous_emission_rate(omega, dipole_length)` in the module (SI units). Its `ω³` makes ultraviolet transitions fast and microwave ones slow.

**Example 4.22** (The angular factor 1/3). For hydrogen 2p → 1s, `⟨1s|r|2p m⟩` factorizes into a radial integral and the angular integral `⟨Y₀₀|r̂|Y_{1m}⟩`. The program computes the three Cartesian components of the angular integral for each `m` by Gauss–Legendre quadrature in `cos θ` and the trapezoid rule in `φ`:

```text
--- Example 4.22: The angular factor 1/3
  m    |<Y00|x/r|Y1m>|^2   |<Y00|y/r|Y1m>|^2   |<Y00|z/r|Y1m>|^2   sum
  +1   0.166667            0.166667            0.000000            0.333333
  +0   0.000000            0.000000            0.333333            0.333333
  -1   0.166667            0.166667            0.000000            0.333333
```

Each `m` radiates differently, but the total is `1/3` for every `m`, as it must be: the sublevels are related by rotations and the vacuum is isotropic. It is an instance of the Wigner–Eckart theorem of [§3.3.2](03-clebsch-gordan.md#332-the-wignereckart-theorem).

#### The 2p Lifetime

For 2p → 1s, `ħω = (3/8)E_h`, the difference between `−½` and `−⅛` hartree. The radial integral, with `R₁₀ = 2e^{−r}` and `R₂₁ = r e^{−r/2}/(2√6)`, is `(1/√6)∫r⁴e^{−3r/2}dr = (1/√6)·4!/(3/2)⁵ = 128√6/243 a₀`. With the angular factor, `|⟨1s|r|2p m⟩|² = 2¹⁵/3¹⁰ a₀²`. Substituting `ω = (3/8)α²m_ec²/ħ`, `a₀ = ħ/(m_ecα)` and `e²/(4πε₀) = αħc`, everything collapses to

    A = (4/3)αω³|r|²/c² = (2/3)⁸ α⁵ m_ec²/ħ.

**Example 4.23** (The 2p lifetime of hydrogen). The program computes the radial integral by quadrature (`radial_dipole_integral(1, 0, 2, 1)`), the rate in SI units, and the closed form:

```text
--- Example 4.23: The 2p lifetime of hydrogen
2p -> 1s: radial integral 1.290266 a0 (closed 128 sqrt6/243 = 1.290266), omega = 1.550302e+16 rad/s
  |<1s|r|2p m>|^2 = 0.554929 a0^2 (2^15/3^10 = 0.554929)
  A = 6.2683e+08 s^-1, (2/3)^8 alpha^5 m c^2/hbar = 6.2683e+08 s^-1, lifetime 1.595 ns
```

The lifetime is 1.60 ns. In atomic units `A = (2/3)⁸α³`, so the 2p state lives `(3/2)⁸α⁻³ ≈ 6.6 × 10⁷` atomic times: the coupling to light is weak, and the atom is small compared with the wavelength it emits. Exercise 4.23 adds the reduced mass.

#### The Natural Linewidth

A state that decays as `e^{−At}` in probability has an amplitude `e^{−iE t/ħ}e^{−At/2}`, whose Fourier transform is a Lorentzian of full width `ħA` in energy: the **natural linewidth** of Weisskopf and Wigner (1930). In frequency the full width is `A/2π`.

**Example 4.24** (The natural linewidth of Lyman-alpha). The program converts the rate and the transition frequency:

```text
--- Example 4.24: The natural linewidth of Lyman-alpha
A/2 pi = 99.76 MHz, lambda = 2 pi c/omega = 121.50 nm (4/(3 R_inf) = 121.50 nm)
  line frequency omega/2 pi = 2.4674e+15 Hz, quality factor omega/A = 2.473e+07
  fractional width A/omega = 4.043e-08; (2/3)^8 alpha^3 / (3/8) = 4.043e-08
```

Lyman-α, at 121.50 nm for an infinitely heavy nucleus, is 99.76 MHz wide: the atom is an oscillator with a quality factor of 25 million. The fractional width is the golden-rule window of Exercise 4.19. In a gas, Doppler broadening is usually far larger.

#### Exercises

**Exercise 4.22.** Use the ratio of spontaneous to stimulated emission, `(n + 1) : n` per mode, to explain why a laser needs population inversion but a light bulb does not.

<details><summary>Answer</summary>

Into a mode with `n` photons, an excited atom emits at a rate proportional to `n + 1` and a ground-state atom absorbs at a rate proportional to `n`, with equal coefficients (Exercise 4.6). Amplifying the mode needs more emission than absorption, so more atoms up than down: inversion. A light bulb emits spontaneously into many modes with `n ≪ 1`, where the "+1" dominates.

</details>

**Exercise 4.23.** Correct `A` and the Lyman-α wavelength for the finite proton mass.

<details><summary>Answer</summary>

With the reduced mass `μ = m_em_p/(m_e + m_p)` (the quantum mechanics book, §10.3.1), energies scale as `μ`, so `ω → (μ/m_e)ω`, and lengths as `1/μ`, so `|r|² → (m_e/μ)²|r|²`. Then `A ∝ ω³|r|² ∝ μ`: `A = 6.2683 × 10⁸ × (μ/m_e) = 6.2649 × 10⁸ s⁻¹`. The wavelength scales as `1/μ`: `λ = 121.50 nm × (m_e/μ) = 121.57 nm`, the observed Lyman-α wavelength to the digits shown. Fine structure ([§9.1](09-atomic-structure.md#91-the-fine-structure-of-hydrogen)) splits the line into two components 11 GHz apart, a hundred times the natural width.

</details>

**Exercise 4.24.** Compute the partial rate of the Lyman-β transition 3p → 1s. Is it the full decay rate of 3p?

<details><summary>Answer</summary>

`ħω = (1 − 1/9)/2 E_h = (4/9)E_h`. With `R₃₁ = (8/(27√6))r(1 − r/6)e^{−r/3}`, the radial integral is `(16/(27√6))∫(r⁴ − r⁵/6)e^{−4r/3}dr = 81/(64√6) = 0.516689 a₀`, which `radial_dipole_integral(1, 0, 3, 1)` confirms. Then `A(3p → 1s) = A(2p → 1s) × (32/27)³ × (0.516689/1.290266)² = 1.6734 × 10⁸ s⁻¹`, 0.267 of the 2p rate. It is not the full rate, because 3p can also decay to 2s (Balmer-α), and the lifetime is the inverse of the sum of all partial rates.

</details>

## Further reading

- P. A. M. Dirac, *The quantum theory of the emission and absorption of radiation*, Proceedings of the Royal Society of London A, 1927.
- V. Weisskopf and E. Wigner, *Berechnung der natürlichen Linienbreite auf Grund der Diracschen Lichttheorie*, Zeitschrift für Physik, 1930.
- E. Fermi, *Nuclear Physics*, University of Chicago Press, 1950.
- M. Bixon and J. Jortner, *Intramolecular radiationless transitions*, Journal of Chemical Physics, 1968.
- B. Misra and E. C. G. Sudarshan, *The Zeno's paradox in quantum theory*, Journal of Mathematical Physics, 1977.
- L. Allen and J. H. Eberly, *Optical Resonance and Two-Level Atoms*, Wiley, 1975.
- H. A. Bethe and E. E. Salpeter, *Quantum Mechanics of One- and Two-Electron Atoms*, Springer, 1957.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Wiley, 1977.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
