
## 10.3 Relaxation, Dephasing and the Driven Atom

The qubit is the simplest open system and the most measured one. Two numbers, `T₁` and `T₂`, summarise how any qubit, from a nuclear spin to a superconducting circuit, loses its quantum state. Adding a drive turns the same equations into the optical Bloch equations of a laser-driven atom.

### 10.3.1 Relaxation and Dephasing of a Qubit

This section solves the master equation of a qubit with decay and dephasing, explains the inequality `T₂ ≤ 2T₁`, and adds a finite-temperature bath.

#### Energy Relaxation

With `H = 0` and one jump operator `L = σ₋`, rate `γ = 1/T₁`, the master equation in components reads

    ρ̇₁₁ = −γρ₁₁,   ρ̇₀₀ = +γρ₁₁,   ρ̇₀₁ = −(γ/2)ρ₀₁.

The first line follows from `σ₋ρσ₊ = ρ₁₁|0⟩⟨0|` and `σ₊σ₋ = |1⟩⟨1|`. The excited population decays as `e^{−t/T₁}`, and the coherence decays at half that rate, as in the discrete channel of Example 10.2; `T₁` is the **energy relaxation time** (or longitudinal relaxation time, a name from nuclear magnetic resonance, where `z` is along the field).

**Example 10.15** (Fitting T₁). The program evolves `|1⟩⟨1|` with `lindblad_evolve` at 40 times between 0.1 and 4, and fits a straight line to `ln ρ₁₁`:

```text
@@10.15@@
```

The populations are `e^{−1}, e^{−2}, e^{−4}` to 12 digits, and the fit returns `T₁ = 1` exactly, as it must for a pure exponential.

#### Pure Dephasing

A second process scrambles the phase without exchanging energy: a fluctuating level splitting, a collision that leaves the atom in its level but kicks its phase. It is modelled by `L₂ = √(γ_φ/2) σ_z`. Its dissipator is `(γ_φ/2)(σ_zρσ_z − ρ)`, which leaves the diagonal alone and multiplies the coherence by `−2 × γ_φ/2 = −γ_φ`. With both processes, the coherence decays at

    1/T₂ = 1/(2T₁) + γ_φ,

where `T₂` is the **coherence** or transverse relaxation time. Dephasing is a whisper lost in a crowd: the message (the relative phase) is still there in each copy, but every listener in the crowd hears it with a different random delay, and the average over the crowd is silence.

**Example 10.16** (Fitting T₂ with pure dephasing). With `T₁ = 1` and `γ_φ = 0.3`, the program fits the excited population starting from `|1⟩` and `|ρ₀₁|` starting from `|+⟩`:

```text
@@10.16@@
```

`T₁` is untouched by dephasing, and `T₂ = 1/(0.5 + 0.3) = 1.25`.

#### Why T₂ Cannot Exceed 2T₁

Without pure dephasing, `T₂ = 2T₁`. Dephasing can only shorten `T₂`. Could some other environment lengthen it? No, and the reason is positivity. Start in `|+⟩` and let the qubit relax to its ground state. The Bloch vector is `(e^{−t/T₂}, 0, 1 − e^{−t/T₁})`, and its length must not exceed 1:

    |r|² = e^{−2t/T₂} + (1 − e^{−t/T₁})² ≤ 1.

At late times `|r|² ≈ 1 − 2e^{−t/T₁} + e^{−2t/T₂}`, and this stays below 1 only if `e^{−2t/T₂}` falls at least as fast as `2e^{−t/T₁}`, that is `2/T₂ ≥ 1/T₁`. A coherence that outlived half the population decay would push the Bloch vector out through the north pole.

For a general qubit generator with phase-covariant form (jumps `σ₋` and `σ₊` at rates `γ↓`, `γ↑`, and dephasing `γ_φ`), the population relaxes at `1/T₁ = γ↓ + γ↑` and the coherence at `1/T₂ = (γ↓ + γ↑)/2 + γ_φ`. Each Lindblad term with non-negative rate adds a non-negative amount to `1/T₂ − 1/(2T₁)`, so `T₂ ≤ 2T₁` holds for every Lindblad qubit of this form. It is the triangle inequality of Example 10.14 in another guise.

**Example 10.17** (T₂ = 2T₁ without dephasing, and why not more). The program fits `T₂` with `L = σ₋` alone, then tabulates `|r|²` for the real `T₂ = 2T₁` and for a hypothetical `T₂ = 2.5T₁`:

```text
@@10.17@@
```

For `T₂ = 2T₁`, `|r|² = 1 − e^{−t} + e^{−2t} < 1` at all times. The hypothetical qubit with `T₂ = 2.5T₁` crosses the sphere at `t = 3.3799 T₁` (the root of `e^{0.2t} = 2 − e^{−t}`, found by two methods) and is unphysical afterwards. A real qubit with `T₂` close to `2T₁` is one whose pure dephasing has been nearly eliminated.

#### A Qubit in a Thermal Bath

At temperature `T` the bath can also give energy to the qubit. With mean thermal photon number `n̄ = 1/(e^{ħω/kT} − 1)` at the qubit frequency, the golden-rule rates are `γ(n̄ + 1)` for emission (spontaneous plus stimulated) and `γn̄` for absorption, so `L₁ = √(γ(n̄+1)) σ₋` and `L₂ = √(γn̄) σ₊`.

**Example 10.18** (A qubit in a thermal bath). The steady state balances the two flows, `γ(n̄ + 1)ρ₁₁ = γn̄ρ₀₀`, which is **detailed balance**, and gives `ρ₁₁ = n̄/(2n̄ + 1)`. The coherences decay at half the total rate, `γ(2n̄ + 1)/2`, and the population difference at `γ(2n̄ + 1)`. For `n̄ = 0.5`, `γ = 1`:

```text
@@10.18@@
```

The steady population is 0.25, and `ρ₁₁/ρ₀₀ = n̄/(n̄ + 1) = 1/3 = e^{−ħω/kT}`, the Boltzmann factor at `ħω/kT = ln 3`. The eigenvalues of `−𝓛` are the decay rates: 0 for the steady state, 1 twice for the coherences, 2 for the populations. Heat speeds up relaxation, but to a mixed state.

#### Exercises

**Exercise 10.15.** A superconducting qubit has `T₁ = 100 μs` and `T₂ = 150 μs`. Find the pure dephasing rate and time `T_φ = 1/γ_φ`.

<details><summary>Answer</summary>

`γ_φ = 1/T₂ − 1/(2T₁) = 1/150 − 1/200 = 1/600 μs⁻¹ = 0.001667 μs⁻¹`, so `T_φ = 600 μs`. The bound `T₂ ≤ 2T₁ = 200 μs` is respected.

</details>

**Exercise 10.16.** A 5 GHz qubit sits at 50 mK. Find `ħω/kT`, `n̄` and the thermal excited population.

<details><summary>Answer</summary>

`hf/kT = 6.626 × 10⁻³⁴ × 5 × 10⁹/(1.381 × 10⁻²³ × 0.05) = 4.7992`. Then `n̄ = 1/(e^{4.7992} − 1) = 0.00830` and `ρ₁₁ = n̄/(2n̄ + 1) = 0.00817`, the same as the two-level Boltzmann population `e^{−x}/(1 + e^{−x})`. About 0.8% of the time the qubit is found excited before any operation, which is why such qubits are often actively reset.

</details>

**Exercise 10.17.** Derive the Bloch equations of a relaxing, dephasing qubit, `ṙ_x = −r_x/T₂`, `ṙ_y = −r_y/T₂`, `ṙ_z = −(r_z − 1)/T₁`, and solve them from `|+⟩`. Check against the master equation with `T₁ = 1`, `γ_φ = 0.3` at `t = 0.7`.

<details><summary>Answer</summary>

`r_x + i r_y = 2ρ₁₀` decays at `1/T₂`, and `r_z = 1 − 2ρ₁₁` with `ρ̇₁₁ = −ρ₁₁/T₁` gives `ṙ_z = (1 − r_z)/T₁`. From `|+⟩`: `r_x = e^{−t/T₂}`, `r_y = 0`, `r_z = 1 − e^{−t/T₁}`. At `t = 0.7` these are `e^{−0.56}` and `1 − e^{−0.7}`, which the program confirms with `lindblad_evolve`.

</details>

### 10.3.2 The Optical Bloch Equations

A laser drives a two-level atom while the atom decays by spontaneous emission. The quantum mechanics book, §7.4.1, solved the driven atom without decay and found Rabi oscillations; adding the decay gives damped Rabi oscillations and a steady state.

#### The Driven, Damped Atom

In the frame rotating at the laser frequency, with Rabi frequency `Ω` and detuning `Δ = ω_L − ω₀`, the module's `driven_two_level_ops(rabi, detuning, gamma)` returns

    H = −Δ|1⟩⟨1| + (Ω/2)σ_x,      L = √Γ σ₋.

In terms of `u = 2 Re ρ₀₁`, `v = 2 Im ρ₀₁` and the inversion `w = ρ₁₁ − ρ₀₀`, the master equation becomes the **optical Bloch equations**,

    u̇ = −(Γ/2)u + Δv,
    v̇ = −(Γ/2)v − Δu − Ωw,
    ẇ = −Γ(w + 1) + Ωv.

They are the Bloch equations of a spin precessing about the field `(Ω, 0, −Δ)` and relaxing toward `w = −1` (the ground state), with `T₁ = 1/Γ` and `T₂ = 2/Γ`.

**Example 10.19** (Damped Rabi oscillations). With `Ω = 5Γ` on resonance, the program evolves `|0⟩` with `lindblad_evolve` and, as an independent check, integrates the three Bloch equations above with `solve_ivp`:

```text
@@10.19@@
```

The two methods agree to `10⁻⁸`. For the first fraction of a Rabi period the population follows the undamped `sin²(Ωt/2)`, reaching 0.79 instead of 0.99 at `t = 0.6`; afterwards the oscillations are damped at a rate of order `3Γ/4` and the atom settles at `ρ₁₁ = 0.490196`, half-excited. At `Ω = Γ` the same evolution ends at `1/3` by `t = 40`.

#### The Steady State

Set the time derivatives to zero. The first two equations give `u` and `v` in terms of `w`; inserting `v` in the third and solving gives

    ρ₁₁ = (Ω²/4) / (Δ² + Ω²/2 + Γ²/4).

**Example 10.20** (The steady-state line). The program compares `lindblad_steady_state` with this formula and with the null vector of the `3 × 3` Bloch system:

```text
@@10.20@@
```

On resonance with `Ω = Γ` the atom spends a third of its time excited; a detuning of one linewidth `Γ` reduces that to `1/7 = 0.142857`. At `Ω = 10Γ` it is within 0.5% of saturation, and at `Ω = 0.1Γ` the population is `0.009804`, close to the weak-drive estimate `Ω²/Γ² = 0.01`.

#### Saturation and Power Broadening

As `Ω → ∞` the population tends to `½`: a strong drive cycles the atom so fast that it is equally likely to be in either level. A two-level atom cannot be inverted in steady state, which is why lasers need three or four levels. The line `ρ₁₁(Δ)` is a Lorentzian reaching half its maximum at `Δ² = Ω²/2 + Γ²/4`, so its full width at half maximum is

    FWHM = Γ√(1 + 2Ω²/Γ²),

wider than the natural width `Γ`. This is **power broadening** (Allen and Eberly 1975): a strong drive shortens the time the atom spends in either level and so blurs the energy.

**Example 10.21** (Saturation and power broadening). The program finds the steady state at `Ω = 1000Γ` and locates the half-maximum points by root finding:

```text
@@10.21@@
```

At `Ω = 1000Γ`, `ρ₁₁ = 0.49999975`, which is `0.500000` to six digits. At `Ω = Γ` the width is `√3 Γ = 1.732051Γ`, and at `Ω = 10Γ` it is 14 times the natural width.

#### Exercises

**Exercise 10.18.** Show that for a weak drive, `Ω ≪ Γ`, the steady state is `ρ₁₁ ≈ Ω²/(Γ² + 4Δ²)`, a Lorentzian of width `Γ`. Compare with the exact values at `Ω = 0.1Γ`.

<details><summary>Answer</summary>

Drop `Ω²/2` from the denominator: `ρ₁₁ ≈ (Ω²/4)/(Δ² + Γ²/4) = Ω²/(Γ² + 4Δ²)`, FWHM `Γ`, the natural line. At `Ω = 0.1Γ`, `Δ = 0` the estimate is 0.01 and the exact value 0.009804; the relative error, `Ω²/(2(Δ² + Γ²/4)) = 2%`, shrinks with detuning. The program checks the 2% agreement at three detunings.

</details>

**Exercise 10.19.** Find the steady-state coherence `ρ₀₁` at `Ω = Γ`, `Δ = 0`, and show that the steady state is mixed. What is the maximum photon scattering rate?

<details><summary>Answer</summary>

On resonance the first Bloch equation gives `u = 0`, the second `v = −2Ωw/Γ`, and the third `w = −Γ²/(Γ² + 2Ω²) = −1/3`. So `v = 2/3` and `ρ₀₁ = (u + iv)/2 = i/3`, purely imaginary, as the program finds. Then `|ρ₀₁|² = 1/9`, while `ρ₀₀ρ₁₁ = (2/3)(1/3) = 2/9`; a pure state would have equality, so the steady state is mixed, with purity `Tr ρ² = 4/9 + 1/9 + 2/9 = 7/9`. The atom scatters photons at `Γρ₁₁`, at most `Γ/2` in saturation: about `3 × 10⁸` photons per second for the hydrogen `2p` level of Example 10.9.

</details>

**Exercise 10.20.** With additional dephasing `γ_φ`, the coherence decays at `Γ₂ = Γ/2 + γ_φ`. Show that the steady state is `ρ₁₁ = R/(Γ + 2R)` with pumping rate `R = Ω²Γ₂/(2(Δ² + Γ₂²))`, and evaluate it for `Ω = Γ`, `Δ = 0`, `γ_φ = Γ/2`.

<details><summary>Answer</summary>

Solve the coherence equation in steady state and insert it in the population equation; it becomes a rate equation, `ρ̇₁₁ = −Γρ₁₁ − R(ρ₁₁ − ρ₀₀)`, with `R` as given. Setting `ρ̇₁₁ = 0` with `ρ₀₀ = 1 − ρ₁₁` gives `ρ₁₁ = R/(Γ + 2R)`. At `γ_φ = 0` this reduces to the formula of Example 10.20. For `Ω = Γ = 1`, `Γ₂ = 1`, `R = ½` and `ρ₁₁ = 0.5/2 = 0.25`: dephasing broadens the line and lowers its peak from `1/3` to `1/4`. The program checks the formula at three parameter sets.

</details>
