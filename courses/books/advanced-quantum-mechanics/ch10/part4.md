
## 10.4 Decoherence and the Quantum Zeno Effect

The last sub chapter turns from rates to two consequences of openness that bear on the foundations of quantum mechanics. Decoherence explains why superpositions of macroscopically different states are never seen, without changing the Schrödinger equation. The Zeno effect shows that frequent observation, itself a kind of environment, can freeze a system's evolution.

### 10.4.1 A Cat in a Leaky Cavity

A single mode of light in a cavity with leaky mirrors is the cleanest model of decoherence: everything can be computed and much has been measured. With energy decay rate `γ`, the master equation has `H = 0` (in the frame of the mode) and `L = √γ a`, with `a` the annihilation operator of the quantum mechanics book, §5.1.2.

#### Coherent States Are Pointer States

A coherent state `|α⟩` is an eigenstate of `a` (the quantum mechanics book, §5.3.1). Under `L = √γ a` it stays coherent and pure, with a shrinking amplitude:

    |α⟩ → |α e^{−γt/2}⟩.

The reason is the beam splitter of Example 10.1 once more. A leaky mirror is a beam splitter between the cavity and the outside, and a coherent state on a beam splitter gives a product of coherent states, `|α⟩|0⟩_E → |α√(1−p)⟩|α√p⟩_E`, with `1 − p = e^{−γt}`. No entanglement is created, so the cavity stays pure. States that the environment leaves unentangled are the **pointer states** of Zurek (2003); the environment continually "measures" the system in their basis and selects them (einselection). They are the states that look classical: a definite field amplitude, losing energy smoothly like a damped classical oscillator.

**Example 10.22** (A coherent state stays coherent). The program evolves `|α = 2⟩` on a Fock space truncated at `n_max = 24` (built with `cavity_annihilation` and `cavity_coherent_state`) for `γt = 0.5`:

```text
@@10.22@@
```

The fidelity with `|2e^{−0.25}⟩ = |1.557602⟩` and the purity are both 1 to eight digits, and the mean photon number is `4e^{−0.5}`. The truncation discards a weight `10⁻¹¹`. The last line is the contrast: a superposition of `|2⟩` and `|−2⟩`, after the same time, has purity 0.501, almost exactly that of an equal mixture of two orthogonal states.

#### The Interference Term of a Cat

Now superpose two coherent states of opposite phase, the "Schrödinger cat" `|α⟩ + |−α⟩` (normalised). By the beam-splitter picture each branch hands the environment its own coherent state:

    |α⟩ + |−α⟩ → |β⟩|ε⟩_E + |−β⟩|−ε⟩_E,      β = αe^{−γt/2},   ε = α√(1 − e^{−γt}).

Tracing out the environment, the cross terms `|β⟩⟨−β|` are multiplied by the overlap `⟨−ε|ε⟩ = e^{−2|ε|²}`. So the cavity state is, up to normalisation,

    ρ ∝ |β⟩⟨β| + |−β⟩⟨−β| + c(t)(|β⟩⟨−β| + |−β⟩⟨β|),
    c(t) = exp[−2|α|²(1 − e^{−γt})] ≈ exp(−2|α|²γt).

The environment has acquired a "which-branch" record: a few photons whose phase reveals whether the cavity field was `+α` or `−α`. As soon as these records are distinguishable, the interference between the branches is gone, even though the observer never looks at them.

To measure `c(t)`, the module's `cat_coherence(rho, alpha_t)` uses photon-number parity `P = (−1)^{a†a}`, which maps `|β⟩` to `|−β⟩`. With `e = ⟨β|−β⟩ = e^{−2β²}`, the parity of the state above is `R = (e + c)/(1 + ce)`, which is solved for `c`. Parity is also how the experiment of Brune et al. (1996) and its successors read out cat states: a stream of atoms probes the cavity field.

**Example 10.23** (Cat coherence for three sizes). The program evolves cats with `α = 1, 1.5, 2` for `γt = 0.1` with one propagator, extracts `c` from the parity, and confirms it with a second method, the matrix elements `⟨β|ρ|−β⟩` and `⟨β|ρ|β⟩`:

```text
@@10.23@@
```

All three agree with `exp[−2α²(1 − e^{−0.1})]`. The mean decoherence rates are `2α²γ` times `(1 − e^{−0.1})/0.1 = 0.9516`, so doubling `α` quadruples the rate. In the same time the energy has fallen only to `e^{−0.1} = 0.905` of its initial value.

#### Decoherence Long Before Dissipation

The decoherence rate `2|α|²γ` can be written `γD²/2`, where `D = 2|α|` is the phase-space distance between the branches. It grows as the square of the separation, while energy decays at `γ` regardless. A superposition of macroscopically different states loses its coherence long before anything else happens. That is why superpositions of a live and a dead cat are never seen: not because quantum mechanics fails at large scales, but because a large object leaves a record in its environment almost instantly (Zurek 2003). A whisper is lost in a crowd, and the more the two versions of the message differ, the faster.

**Example 10.24** (Decoherence long before dissipation). For `α = 2`, the coherence falls to `1/e` when `2·4·(1 − e^{−γt}) = 1`:

```text
@@10.24@@
```

`γt = −ln(7/8) = 0.13353`, and at that moment the photon number has fallen only to `7/8 = 0.875` of its initial value. The short-time estimate `1/(2|α|²) = 0.125` is already close. With only four photons the cat decoheres about eight times faster than it loses energy; with `10²³` "photons" the ratio is astronomical.

#### Exercises

**Exercise 10.21.** A cavity has an energy lifetime `1/γ = 160 μs` and holds a cat with `|α|² = 10` photons. Estimate its decoherence time.

<details><summary>Answer</summary>

`1/(2|α|²γ) = 160 μs/20 = 8 μs`, twenty times shorter than the energy lifetime. Measuring decoherence requires probing the field on a time scale shorter than this, which is what the atom-by-atom parity measurements in a high-finesse microwave cavity achieve.

</details>

**Exercise 10.22.** Derive `c(t)` directly from the master equation, without the environment picture. Use the unnormalised coherent states `‖β⟩ = e^{βa†}|0⟩`, for which `a‖β⟩ = β‖β⟩`, and the ansatz `ρ = Σ_{s,s′=±} f_{ss′}(t) ‖sβ⟩⟨s′β‖` with `β(t) = αe^{−γt/2}`.

<details><summary>Answer</summary>

Since `d‖sβ⟩/dt = sβ̇ a†‖sβ⟩ = −(γ/2) a†a‖sβ⟩`, the time dependence of `β` produces exactly the terms `−(γ/2)(a†aρ + ρa†a)` of the master equation. What remains is the jump term, `γ aρa† = γ Σ ss′β² f_{ss′} ‖sβ⟩⟨s′β‖`. Hence `ḟ_{ss′} = γss′β² f_{ss′}`: the diagonal weights grow as `+γβ²`, the off-diagonal ones shrink as `−γβ²`. Converting to normalised states multiplies every term by the same factor `e^{β²}`, so the relative coherence `c = f_{+−}/f_{++}` obeys `ċ/c = −2γβ²(t) = −2γα²e^{−γt}`. Integrating, `ln c = −2α²(1 − e^{−γt})`, the result of the environment picture.

</details>

**Exercise 10.23.** How large must `|α|²` be for the coherence to drop to 1% while 99% of the energy remains?

<details><summary>Answer</summary>

99% of the energy means `1 − e^{−γt} = 0.01`. Then `exp(−2|α|² × 0.01) = 0.01` gives `|α|² = ln 100/0.02 = 230.26`. A field of a few hundred photons, small by everyday standards, already loses its quantum coherence while it has hardly lost any energy.

</details>

### 10.4.2 The Quantum Zeno Effect

"A watched pot never boils" is false for pots, but almost true for quantum systems. Repeated measurement can stop a quantum transition, an effect named after Zeno's paradox of the arrow (Misra and Sudarshan 1977).

#### Quadratic Survival at Short Times

Let a system start in `|ψ⟩` and evolve under `H`. The survival amplitude is `⟨ψ|e^{−iHt}|ψ⟩ = 1 − i⟨H⟩t − ½⟨H²⟩t² + …`, and its squared modulus is

    P(t) = 1 − (ΔH)²t² + O(t⁴),      (ΔH)² = ⟨H²⟩ − ⟨H⟩².

There is no linear term. Exponential decay `e^{−Γt}`, which starts linearly, is therefore never exact at the shortest times; it emerges after the environment's correlation time, as the golden rule of [Chapter 4](04-golden-rule.md) assumes.

**Example 10.25** (Quadratic survival at short times). For `H = (Ω/2)σ_x` and `|ψ⟩ = |0⟩`, `(ΔH)² = Ω²/4` and the exact survival is `cos²(Ωt/2) = 1 − Ω²t²/4 + Ω⁴t⁴/48 − …`:

```text
@@10.25@@
```

The difference from the quadratic formula scales as `t⁴`, with coefficient approaching `1/48 = 0.020833`.

#### An Interrupted Rabi Rotation

Now let a resonant drive perform a π-rotation, which would take `|0⟩` to `|1⟩`, but interrupt it with `N` projective measurements of `{|0⟩, |1⟩}` at equal intervals. After each interval of rotation angle `π/N`, the system survives in `|0⟩` with probability `cos²(π/2N)` and is projected back onto `|0⟩`. Each measurement resets the clock to the quadratic start. Thus

    P_N = cos^{2N}(π/2N) ≈ (1 − π²/(4N²))^N ≈ 1 − π²/(4N) → 1.

The module's `zeno_survival(n_measurements)` simulates exactly this: `N` rotations by `π/N` about `x`, each followed by the projector onto `|0⟩`.

**Example 10.26** (An interrupted Rabi π-rotation). The program compares the simulation with the closed form and the large-`N` estimate:

```text
@@10.26@@
```

One measurement at the end finds the system in `|1⟩` with certainty. Ten measurements keep it in `|0⟩` with probability 0.780546, a hundred with 0.975627, close to `1 − π²/400 = 0.97533`. The smallest `N` with `P_N ≥ 0.99` is 246. The estimate `π²/(4 × 0.01) = 246.7` lands within one because the next term of the expansion, `+π⁴/(32N²)`, is positive. Itano et al. (1990) observed the effect with trapped ions, interrupting an RF transition with laser probe pulses.

#### Zeno from Strong Dephasing

Measurements whose results are discarded form a channel that dephases in the measured basis, and frequent measurement becomes, in the limit, continuous dephasing at a rate `γ_φ`. So the Zeno effect should appear for `H = (Ω/2)σ_x` and `L = √(γ_φ/2)σ_z`. In the Bloch variables of [§10.3.2](#1032-the-optical-bloch-equations) the equations are `v̇ = −γ_φv − Ωw` and `ẇ = Ωv`. When `γ_φ ≫ Ω`, the coherence follows the populations, `v ≈ −Ωw/γ_φ`, and the inversion obeys `ẇ = −(Ω²/γ_φ)w`: the transition rate `Ω²/γ_φ` falls as the measurement gets stronger. The exact slow eigenvalue of the `(v, w)` system is `(γ_φ − √(γ_φ² − 4Ω²))/2`.

**Example 10.27** (Zeno from strong dephasing). The program finds the slowest non-zero decay rate of `−𝓛` (built with `driven_two_level_ops(Ω, 0, 0, gamma_phi)`) and compares it with the closed form and the adiabatic estimate:

```text
@@10.27@@
```

At `γ_φ = 50Ω` the transfer rate is `0.020008Ω` instead of an oscillation at `Ω`, and after `t = 10/Ω` the excited population is 0.0905 instead of the undamped `sin²(5) = 0.92`. Watching the qubit fifty times per Rabi period nearly freezes it. Population moves only through the coherence (`ẇ = Ωv`), and a coherence destroyed as fast as it builds up cannot carry population.

#### Exercises

**Exercise 10.24.** Generalise `P_N` to a total rotation angle `θ`, and evaluate it for `θ = π/2`, `N = 200`.

<details><summary>Answer</summary>

`P_N = cos^{2N}(θ/2N) ≈ 1 − θ²/(4N)`. For `θ = π/2`, `N = 200`: `P = cos⁴⁰⁰(π/800) = 0.996920`, against the estimate `1 − π²/3200 = 0.996916`. The program checks both with `zeno_survival(200, total_angle=π/2)`.

</details>

**Exercise 10.25.** In Example 10.27, for which `γ_φ` is the slowest decay rate largest, and what is it? Interpret the result.

<details><summary>Answer</summary>

For `γ_φ < 2Ω` the eigenvalues of the `(v, w)` block are complex with real part `γ_φ/2`, which grows with `γ_φ`; for `γ_φ > 2Ω` they are real and the slow one, `(γ_φ − √(γ_φ² − 4Ω²))/2`, decreases. The maximum is at critical damping, `γ_φ = 2Ω`, with rate `Ω`. Beyond it, more dephasing slows the dynamics: that is the Zeno regime. The program finds the maximum numerically at `γ_φ = 2.0000Ω`.

</details>

**Exercise 10.26.** Why does frequent observation not visibly slow down the spontaneous decay of hydrogen `2p`?

<details><summary>Answer</summary>

The quadratic regime lasts only about the inverse bandwidth of the continuum, for optical emission an optical period, `1/ω ~ 10⁻¹⁶ s`. Measurements would have to come faster than that, and they would themselves inject large energies. At intermediate rates the decay can even speed up (the anti-Zeno effect). The Zeno effect is seen in driven transitions like Example 10.26, where the quadratic regime lasts a whole Rabi period.

</details>

## Further reading

- H.-P. Breuer and F. Petruccione, *The Theory of Open Quantum Systems*, Oxford University Press, 2002.
- M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum Information*, Cambridge University Press, 2000.
- G. Lindblad, "On the generators of quantum dynamical semigroups", *Commun. Math. Phys.* 48, 119–130 (1976).
- V. Gorini, A. Kossakowski and E. C. G. Sudarshan, "Completely positive dynamical semigroups of N-level systems", *J. Math. Phys.* 17, 821–825 (1976).
- M.-D. Choi, "Completely positive linear maps on complex matrices", *Linear Algebra Appl.* 10, 285–290 (1975).
- L. Allen and J. H. Eberly, *Optical Resonance and Two-Level Atoms*, Wiley, 1975.
- W. H. Zurek, "Decoherence, einselection, and the quantum origins of the classical", *Rev. Mod. Phys.* 75, 715–775 (2003).
- M. Brune et al., "Observing the Progressive Decoherence of the 'Meter' in a Quantum Measurement", *Phys. Rev. Lett.* 77, 4887–4890 (1996).
- B. Misra and E. C. G. Sudarshan, "The Zeno's paradox in quantum theory", *J. Math. Phys.* 18, 756–763 (1977).
- W. M. Itano, D. J. Heinzen, J. J. Bollinger and D. J. Wineland, "Quantum Zeno effect", *Phys. Rev. A* 41, 2295–2300 (1990).
