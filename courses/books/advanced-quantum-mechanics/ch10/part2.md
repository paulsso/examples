
## 10.2 The Lindblad Master Equation

A channel describes one interval of time; dynamics needs a family `Φ_t` and an equation that generates it. This sub chapter derives that equation, shows how the module solves it exactly, and shows what goes wrong when its one essential condition, non-negative rates, is violated.

### 10.2.1 From Kraus Steps to a Generator

The derivation rests on one physical assumption about the environment and one mathematical step: expanding a short-time channel to first order.

#### The Markov Approximation

An environment carries information away from the system. If it is large and its correlations decay fast, the information never comes back, and what the system does next depends only on its present state. This is the **Markov approximation**: the environment is a river that carries away whatever falls in, not a pond whose ripples return. Then evolving for `t` and then for `s` is the same as evolving for `t + s`:

    Φ_{t+s} = Φ_s ∘ Φ_t,      Φ₀ = id.

A family with this property is a **dynamical semigroup** ("semi" because `Φ_t` has no inverse channel), and its members are exponentials of one generator, `Φ_t = e^{𝓛t}`, as unitaries are `e^{−iHt}`. The requirement is that the environment's correlation time be short compared with `1/γ`. Breuer and Petruccione (2002) derive the master equation from microscopic models under these conditions (the Born–Markov and rotating-wave approximations).

**Example 10.7** (The semigroup law for amplitude damping). Two amplitude-damping channels with decay probabilities `p₁` and `p₂` multiply the excited population by `(1 − p₁)(1 − p₂)` and the coherence by the square root of that, so their composition is amplitude damping with `1 − p = (1 − p₁)(1 − p₂)`. A semigroup with this law must have `1 − p = e^{−γt}`. The program checks the composition, then compares the Lindblad propagator for `L = σ₋` at `γt = −ln(1 − p)` with the Kraus channel of Example 10.1:

```text
@@10.7@@
```

The beam-splitter unitary of Example 10.1, with `p = 0.3`, is the exact one-step channel of continuous decay over `γt = 0.356675`. Decay probability per step compounds, exactly as radioactive survival probabilities multiply.

#### Deriving the Lindblad Form

Consider one short step `dt` of a semigroup. The channel differs from the identity by `O(dt)`, so one Kraus operator is close to `I` and the others are small. Write the most general such set as

    K₀ = I − (iH + ½ Σ_k γ_k L_k†L_k) dt,      K_k = √(γ_k dt) L_k   (k ≥ 1),

with `H` Hermitian. The square roots in `K_k` are forced: `K_k ρ K_k†` must be of order `dt`, so `K_k` is of order `√dt`. The anti-Hermitian part of `K₀`'s correction is called `−iH dt`, and its Hermitian part is fixed by completeness: `K₀†K₀ + Σ_k K_k†K_k = I − Σγ_k L_k†L_k dt + Σγ_k L_k†L_k dt + O(dt²) = I + O(dt²)`. Applying the step to `ρ` and keeping first order,

    ρ + dρ = K₀ρK₀† + Σ_k K_kρK_k†
           = ρ − i[H, ρ]dt − ½Σ_k γ_k{L_k†L_k, ρ}dt + Σ_k γ_k L_kρL_k† dt.

Dividing by `dt` gives the **Lindblad** or **GKSL master equation** (ħ = 1):

    dρ/dt = −i[H, ρ] + Σ_k γ_k (L_k ρ L_k† − ½{L_k†L_k, ρ}).

The first term is the von Neumann equation; `H` may include energy shifts caused by the environment (the Lamb shift is one). The `L_k` are the **jump operators** and the `γ_k ≥ 0` their rates. The term `L_kρL_k†` is the "jump": `σ₋` takes `|1⟩` to `|0⟩`. The anticommutator is the "no-jump" backaction: seeing no jump slightly reduces the weight of the states from which jumps occur. Picture a leaky bucket: water leaves through the hole (the jump term) and the level drops accordingly (the anticommutator), two entries in the books for the same water, which is why the trace is conserved.

Gorini, Kossakowski and Sudarshan and, independently, Lindblad proved the converse: a semigroup `e^{𝓛t}` is CPTP for all `t ≥ 0` if and only if its generator can be written in this form with all `γ_k ≥ 0`.

**Example 10.8** (One Kraus step of length dt). For `H = σ_x/2` and `L = σ₋` (`γ = 1`), write `M = iH + ½L†L`, so `K₀ = I − M dt`. The program applies the two-operator step to `|+⟩⟨+|` and compares with the exact propagator `e^{𝓛 dt}` for three step sizes. It also measures how badly the step violates completeness:

```text
@@10.8@@
```

The one-step error falls by 4 when `dt` halves: it is `O(dt²)`, and the Kraus step is a first-order method. The completeness defect is exactly `M†M dt²`, so the step is a channel only to first order. This is why the module exponentiates the generator instead, as [§10.2.2](#1022-the-superoperator-and-its-exponential) explains.

#### Rates from the Golden Rule

The rates `γ_k` are not free parameters: for weak coupling they are the golden-rule rates of [§4.3.1](04-golden-rule.md#431-from-a-probability-to-a-rate), `Γ = 2π|V|²ρ(E)`, the rate at which the bucket leaks into a continuum. For spontaneous emission the continuum is the photon modes, and the rate is the Einstein coefficient

    A = ω³|d|²/(3πε₀ħc³),      d = e⟨f|r|i⟩   (SI).

**Example 10.9** (The rate of a Lindblad term from the golden rule). For hydrogen `2p → 1s`, `ħω = (3/8)E_h` and `|⟨1s|r|2p m⟩|² = 2¹⁵/3¹⁰ a₀²` for each `m`, which collapses to `A = (2/3)⁸α⁵m_ec²/ħ`. The program evaluates `spontaneous_emission_rate` with the radial integral from `radial_dipole_integral`:

```text
@@10.9@@
```

The Lindblad description of hydrogen `2p` is `L = σ₋` with `γ = 6.2683 × 10⁸ s⁻¹`, `T₁ = 1.595 ns`. The ratio `ω/γ = 2.47 × 10⁷` justifies the Markov approximation: the vacuum field forgets in about an optical period, `1/ω`, ten million times faster than the atom decays. The same ratio makes the rotating-wave approximation excellent.

#### Exercises

**Exercise 10.7.** Show that the Lindblad generator is unchanged by the shift `L → L + c` (`c` a complex number) together with `H → H − (iγ/2)(c*L − cL†)`. What does this say about the split between "Hamiltonian" and "dissipative" parts?

<details><summary>Answer</summary>

Expand both pieces. The jump term gains `c*Lρ + cρL† + |c|²ρ`, and the anticommutator term loses `½(cL†ρ + cρL† + c*Lρ + c*ρL) + |c|²ρ`. The difference is `½c*(Lρ − ρL) − ½c(L†ρ − ρL†) = ½[c*L − cL†, ρ]`. Multiplied by `γ`, this is `−i[ΔH, ρ]` with `ΔH = (iγ/2)(c*L − cL†)`, a Hermitian operator, and the shifted Hamiltonian `H − ΔH` cancels it. So the split of a generator into a commutator and a dissipator is not unique; only the whole generator is physical, and a jump operator can always be made traceless by such a shift. The program checks the invariance for a random `3 × 3` example.

</details>

**Exercise 10.8.** Show directly from the master equation that `d Tr ρ/dt = 0` and that `ρ` stays Hermitian.

<details><summary>Answer</summary>

`Tr[H, ρ] = 0`, and by cyclicity `Tr(LρL†) = Tr(L†Lρ) = ½Tr{L†L, ρ}`, so each dissipator is traceless. For Hermiticity, take the adjoint of the right-hand side: `(−i[H, ρ])† = −i[H, ρ]` when `H` and `ρ` are Hermitian, `(LρL†)† = LρL†`, and `{L†L, ρ}† = {L†L, ρ}`. With real rates the right-hand side is Hermitian, so `ρ` remains so. Neither property needs `γ_k ≥ 0`; positivity does, as [§10.2.3](#1023-when-a-generator-is-not-lindblad) shows.

</details>

**Exercise 10.9.** What is the probability that a hydrogen atom prepared in `2p` is still excited after 1 ns? When would a Markovian description of this decay fail?

<details><summary>Answer</summary>

`e^{−γt} = e^{−1/1.595} = 0.5343`. The Markov description fails when the environment's spectrum varies on the scale of the linewidth: at times shorter than an optical period (where decay starts quadratically, [§10.4.2](#1042-the-quantum-zeno-effect)), or in a high-finesse cavity whose mode is narrower than `γ`, where the photon returns and the decay oscillates (vacuum Rabi oscillations).

</details>

### 10.2.2 The Superoperator and Its Exponential

The master equation is linear in `ρ`. A linear equation for a matrix is a linear equation for the vector of its entries, so it can be solved with the matrix exponential.

#### Vectorizing the Density Matrix

Stack the `d²` entries of `ρ` row by row into a vector, `vec(ρ) = ρ.reshape(-1)`. For row-major stacking, a product `AρB` becomes `(A ⊗ Bᵀ)vec(ρ)`: the row index of `ρ` is acted on by `A`, the column index by `Bᵀ`. Every term of the master equation is of this form, so

    vec(dρ/dt) = 𝓛 vec(ρ),
    𝓛 = −i(H ⊗ I − I ⊗ Hᵀ) + Σ_k γ_k [L_k ⊗ L_k* − ½ L_k†L_k ⊗ I − ½ I ⊗ (L_k†L_k)ᵀ].

The matrix `𝓛` is the **Liouvillian** or **superoperator**, of size `d² × d²`. The module's `lindblad_superoperator` is these lines:

```python
sup = -1j * (np.kron(h, eye) - np.kron(eye, h.T))
for g, l in zip(rates, jump_ops):
    ll = dagger(l) @ l
    sup += g * (np.kron(l, l.conj()) - 0.5 * np.kron(ll, eye) - 0.5 * np.kron(eye, ll.T))
```

Trace preservation has a neat form: `Tr ρ = vec(I)ᵀvec(ρ)`, so `d Tr ρ/dt = 0` for all `ρ` means `vec(I)ᵀ𝓛 = 0`. The vectorised identity is a left null vector of the Liouvillian, and a steady state is a right null vector.

**Example 10.10** (Superoperator against the direct right-hand side). The program checks the vec identity on random matrices, and then compares `𝓛 vec(ρ)` with `lindblad_rhs`, which evaluates the master equation directly on matrices, for a random four-level model (a random Hamiltonian and three random jump operators):

```text
@@10.10@@
```

The two forms agree to rounding, and `vec(I)ᵀ𝓛` vanishes. The `16 × 16` Liouvillian of a four-level system is small; the superoperator of a 24-level cavity is `576 × 576`, still easy.

#### Exact Exponential Versus Runge–Kutta

The solution is `vec ρ(t) = e^{𝓛t} vec ρ(0)`. The module's `lindblad_propagator` computes `e^{𝓛t}` with SciPy's `expm`, and `lindblad_evolve` applies it at a list of times, reusing one propagator for equal steps. Because `e^{𝓛t}` is exactly the channel `Φ_t`, the result is CPTP for every step size. A Runge–Kutta step replaces `e^{𝓛h}` by a polynomial (for RK4, the degree-4 Taylor polynomial). It keeps the trace exactly, since every power of `𝓛` is annihilated by `vec(I)ᵀ`, but it is a channel only approximately.

**Example 10.11** (Two hundred exact steps of a random model). The random model of Example 10.10 starts in a random pure state and runs 200 steps of `dt = 0.05` with `lindblad_evolve`. The program monitors trace, Hermiticity and the smallest eigenvalue, compares the endpoint with SciPy's adaptive integrator `solve_ivp` applied to `lindblad_rhs`, and compares it with the steady state:

```text
@@10.11@@
```

The trace stays 1 and `ρ` Hermitian to `10⁻¹²`; the smallest eigenvalue never goes below zero (its minimum over the run is `0.0025`). The purity falls from 1 to 0.3175, the purity of the model's unique steady state: the random environment has erased all memory of the initial state.

**Example 10.12** (An RK4 step that leaves the state space). For pure decay from `|1⟩` with `L = σ₋`, `γ = 1`, one RK4 step of size `x = γ dt` multiplies the excited population by `R(−x) = 1 − x + x²/2 − x³/6 + x⁴/24` instead of `e^{−x}`, and puts the rest in the ground state:

```text
@@10.12@@
```

At `x = 0.1` RK4 is accurate to `10⁻⁷`; at `x = 1` and `2` it is inaccurate but still a state. At `x = 3`, `R = 1.375`: the excited population exceeds 1 and the ground population is `−0.375`, with the trace still exactly 1. The step leaves the state space as soon as `R(−x) > 1`, beyond the RK4 stability limit `x = 2.785294` found in the computational-physics book, §3.2.1. The exact exponential has no such limit, which matters for stiff problems with fast and slow rates.

#### Exercises

**Exercise 10.10.** How large is the superoperator for the cavity of [§10.4.1](#1041-a-cat-in-a-leaky-cavity) with `n_max = 24` Fock states, and how much memory does it take as a dense complex matrix? What happens at `n_max = 100`?

<details><summary>Answer</summary>

`d² = 576`, so `𝓛` is `576 × 576` with `576² = 331,776` complex entries of 16 bytes: 5.3 MB. At `n_max = 100` it is `10⁴ × 10⁴`, or 1.6 GB, and its dense exponential costs about `10¹²` operations. Large open systems are therefore simulated with sparse methods or with stochastic wave functions (quantum trajectories), which store only a `d`-vector.

</details>

**Exercise 10.11.** Evaluate the RK4 factor at `γ dt = 2.5`, and show that `R(−x) > 0` for all `x`, so that in Example 10.12 the excited population never becomes negative, only the ground population.

<details><summary>Answer</summary>

`R(−2.5) = 1 − 2.5 + 3.125 − 2.604167 + 1.627604 = 0.6484375`. `R(−x)` is the degree-4 Taylor polynomial of `e^{−x}`; by Taylor's theorem with remainder, `e^{−x} = R(−x) − e^{−ξ}x⁵/120` for some `ξ` between 0 and `x`, so `R(−x) > e^{−x} > 0` for `x > 0`, and for `x < 0` every term is positive. The ground population `1 − R(−x)` becomes negative exactly when `R(−x) > 1`, beyond `x = 2.785294`. The program checks the value and the positivity on a grid.

</details>

**Exercise 10.12.** Show that a steady state `ρ_ss` satisfies `𝓛 vec(ρ_ss) = 0`, and explain how `lindblad_steady_state` finds it when `𝓛` is singular.

<details><summary>Answer</summary>

`dρ/dt = 0` means `𝓛 vec(ρ) = 0`. Since `vec(I)ᵀ𝓛 = 0`, `𝓛` is always singular. The module appends the row `vec(I)ᵀ` with right-hand side 1 (the condition `Tr ρ = 1`), solves the stacked system by least squares and symmetrises the result. For a unique steady state the stacked matrix has full column rank and the solution is exact.

</details>

### 10.2.3 When a Generator Is Not Lindblad

The theorem of Gorini, Kossakowski, Sudarshan and Lindblad has two halves, and the second half, that a generator not of Lindblad form gives non-physical evolution, deserves examples. Hermiticity and unit trace are not enough.

#### A Negative Rate

The function `lindblad_superoperator` accepts any real rates, so it can build generators that are not Lindblad. The simplest has one jump operator `σ_x` with rate `−1`. For `ρ = (I + zσ_z)/2`, `σ_xρσ_x = (I − zσ_z)/2` and `σ_x†σ_x = I`, so the dissipator gives `γ(σ_xρσ_x − ρ) = −γzσ_z`, that is `ż = −2γz`. With `γ = −1`, `ż = +2z`: the Bloch vector grows.

**Example 10.13** (A negative rate pushes an eigenvalue below zero). Starting from `|0⟩⟨0|` (`z = 1`) for `t = 0.1`:

```text
@@10.13@@
```

With rate `+1`, `z = e^{−0.2} = 0.818731` and both eigenvalues `(1 ± z)/2` are positive. With rate `−1`, `z = e^{0.2} = 1.221403` and the eigenvalues are `1.110701` and `−0.110701`, although the trace is 1 and `ρ` Hermitian. The Bloch vector has left the ball. A pure state sits on the boundary, so any outward push is immediately fatal; a mixed state has some room (Exercise 10.13).

#### Positive but Not Completely Positive

A subtler failure occurs when a negative rate is hidden among positive ones. Take the three Pauli jump operators with rates `(γ_x, γ_y, γ_z)`. Since `σ_iσ_jσ_i = −σ_j` for `i ≠ j`, the Bloch components decay independently, at

    Γ_x = 2(γ_y + γ_z),   Γ_y = 2(γ_x + γ_z),   Γ_z = 2(γ_x + γ_y).

With `γ = (−0.3, 1, 1)` all three decay rates are positive, `(4, 1.4, 1.4)`. The ball is squeezed into an ellipsoid inside itself, so every qubit state goes to a state: the evolution is positive. Is it a channel?

**Example 10.14** (Positive but not completely positive). The program propagates for `t = 0.1`, samples 2000 pure input states, and computes the Choi matrix and the action on half of a Bell state:

```text
@@10.14@@
```

Every single-qubit input gives a valid output, yet the Choi matrix has eigenvalue `−0.0342` and half a Bell pair goes to a matrix with eigenvalue `−0.0171`. These are `2p_x` and `p_x`, with the Pauli-channel weight `p_x = (1 + λ_x − λ_y − λ_z)/4`, `λ_i = e^{−Γ_i t}`. The map is positive but not CP. The CP condition is a triangle inequality on the decay rates, `Γ_x ≤ Γ_y + Γ_z` and permutations, which is exactly `γ_x ≥ 0` (Exercise 10.14). The environment of a qubit cannot know whether the qubit is entangled with something else, so its dynamics must be CP.

This is not an academic worry. Approximate master equations that are not of Lindblad form, such as the high-temperature Caldeira–Leggett equation of quantum Brownian motion, can drive `ρ` slightly out of the positive cone at short times. They remain useful in their regime, but a negative eigenvalue in a simulation is then a symptom of the approximation, not physics.

#### Exercises

**Exercise 10.13.** Repeat Example 10.13 from the mixed state `z(0) = 0.5`. When does the smallest eigenvalue reach zero?

<details><summary>Answer</summary>

`z(t) = 0.5 e^{2t}`, and the smallest eigenvalue `(1 − z)/2` vanishes when `z = 1`, at `t = ln 2/2 = 0.346574`. A mixed state survives a negative rate for a while, because it starts inside the ball; a pure state fails immediately. The program checks the eigenvalue at that time.

</details>

**Exercise 10.14.** For the Pauli generator of Example 10.14, show that the triangle inequalities `Γ_i ≤ Γ_j + Γ_k` hold for all permutations if and only if all `γ_i ≥ 0`. Why does positivity of the map only require `Γ_i ≥ 0`?

<details><summary>Answer</summary>

`Γ_y + Γ_z − Γ_x = 2(γ_x + γ_z) + 2(γ_x + γ_y) − 2(γ_y + γ_z) = 4γ_x`, and cyclically, so the inequalities hold exactly when all `γ_i ≥ 0`, the GKSL condition. Positivity needs only that the ellipsoid with semi-axes `e^{−Γ_i t}` fit in the ball, that is every `Γ_i ≥ 0`. The gap between the two conditions holds the positive but not CP evolutions. The program checks three rate triples.

</details>
