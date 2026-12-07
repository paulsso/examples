
## 12.4 Where the One-Particle Picture Breaks

The Dirac equation fixed the density but kept the negative energies, which for slow electrons only show up as small corrections such as the Darwin term. This sub chapter finds three places where they cannot be ignored.

### 12.4.1 The Klein Paradox

The quantum mechanics book (its §6.2.1) found partial reflection above a potential step and total reflection below it. Klein (1929) redid the calculation with the Dirac equation and found something new for a step higher than `E + m`.

#### Matching Spinors at a Step

A spin-up electron of energy `E` moves along `z` towards `V(z) = V₀θ(z)`. By Exercise 12.13 the spin stays up, and only components 1 and 3 are involved. On the left, with `k = √(E² − m²)`, the incident and reflected spinors are `(1, 0, ±k/(E + m), 0)`. On the right the kinetic energy is `E − V₀`, the momentum `q` obeys `q² = (E − V₀)² − m²`, and the spinor is `(1, 0, q/(E − V₀ + m), 0)`.

The Dirac equation is first order in `z`, so at a finite step `ψ` is continuous but its derivative is not: one condition per component instead of Schrödinger's "`ψ` and `ψ′`". With reflected amplitude `b` and transmitted amplitude `c`,

    1 + b = c,    (k/(E + m))(1 − b) = c q/(E − V₀ + m).

With `r = (q/k)(E + m)/(E − V₀ + m)` these give `c = 2/(1 + r)` and `b = (1 − r)/(1 + r)`. The current `ψ†α_zψ` of a spinor `(1, 0, a, 0)` is `2 Re a`, so

    R = ((1 − r)/(1 + r))²,    T = 4r/(1 + r)²,    R + T = 1.

This is the Schrödinger step `R = ((k − q)/(k + q))²` with `q/k` replaced by `r`; the extra factor comes from the small components. The sign of `q²` gives three regimes. For `V₀ < E − m` the wave propagates on the right. For `E − m < V₀ < E + m` the energy lies in the right-hand gap, the wave is evanescent and `R = 1`. For `V₀ > E + m`, `q` is real again with `E − V₀ < −m`: the energy lies in the right-hand *negative-energy continuum*. This is the *Klein zone*.

The course's `dirac_step_coefficients(energy, v0, m, branch)` instead takes the spinors as eigenvectors of the 4×4 Hamiltonian on each side and solves the matching numerically, so the closed form is an independent check.

**Example 12.22** (Matching spinors at a low step). This is the theory text's sixth exercise. With `m = 1`, `E = 2`, `k = √3`. For `V₀ = 0.5`, `q = √1.25` and `r = (q/k)(3/2.5)`; for `V₀ = 2`, `(E − V₀)² < m²`. The program computes both and compares a Schrödinger step of the same kinetic energy and height:

<<OUT 12.22>>

Below the gap the Dirac particle reflects less, 1.6% against 2.9%. Its momentum ratio alone, `q/k = 0.645`, is further from 1 than the Newtonian `0.707`, but the spinor factor `1.2` brings `r` to `0.775`: the small components soften the step. At `V₀ = 2` the reflection is total. 

#### The Klein Zone

In the Klein zone the sign of `q` is not obvious. A phase moving right means `q > 0`. But in the negative-energy continuum the group velocity `d(E − V₀)/dq = −q/√(q² + m²)` is opposite to `q`, as for the negative-energy waves of Example 12.3, so a packet leaving the step has `q < 0`. Since `E − V₀ + m < 0`, the two choices give opposite signs of `r`:

- *phase-velocity choice*, `q > 0`: `r < 0`, so `R > 1` and `T < 0`;
- *group-velocity choice*, `q < 0`: `r > 0`, so `0 < R < 1` and `T > 0`.

Both satisfy `R + T = 1`, which only says that current is conserved.

**Example 12.23** (The Klein zone). This is worked example (d) of the theory text: `m = 1`, `E = 2`, `V₀ = 5`, where `|q| = √8` and `(E + m)/(E − V₀ + m) = −3/2`, so `|r| = √(8/3) × 1.5 = √6`:

<<OUT 12.23>>

With the group-velocity choice a step two and a half times the total energy passes 82% of the current; with the phase-velocity choice it reflects 566% and the transmitted current flows towards the step. A Schrödinger wall has become a doorway, or an amplifier.

#### A Step Too High to Stop Anything

As `V₀ → ∞`, `|q| ≈ V₀ ≈ −(E − V₀ + m)`, so `r → (E + m)/k = √((E + m)/(E − m))`, independent of `V₀`: the transmission tends to a constant.

**Example 12.24** (Scanning the step height). The program scans `V₀` across the three regimes for `E = 2`, `m = 1`, with the group-velocity choice:

<<OUT 12.24>>

Below `V₀ = 1` reflection grows with the step, as in the quantum mechanics book; in the gap the step is a perfect mirror; past `V₀ = 3` it becomes transparent again, more and more so, with `T → 4√3/(1 + √3)² = 0.928`.

The resolution uses Dirac's picture of the negative-energy states as all filled, the *Dirac sea* of §12.4.3. A step higher than `2m` lifts the sea on the right until its top, `V₀ − m`, rises above the bottom of the positive continuum on the left, `+m`. Filled states on the right then face empty states on the left at the same energy, electrons leave the sea, and their holes are positrons. The step creates pairs, and the "transmitted" current is the flow of that process, which a one-particle calculation can only mimic.

#### Exercises

**Exercise 12.20.** Show that for `E − m ≪ m` and `V₀ ≪ m` the Dirac `R` reduces to the Schrödinger one. Check it for `E − m = 0.001`, `V₀ = 0.0005`.

<details><summary>Answer</summary>

Then `(E + m)/(E − V₀ + m) → 1`, so `r → q/k`, with `k² ≈ 2m(E − m)` and `q² ≈ 2m(E − V₀ − m)`, the Newtonian momenta; `R` becomes `((k − q)/(k + q))²`. The program gives 0.029416 (Dirac) against 0.029437 (Schrödinger), a relative difference of `7 × 10⁻⁴`, of order `(E − m)/m`.

</details>

**Exercise 12.21.** For `m = 1` and `E = 1.2`, where do the three regimes begin? Find `R` and `T` at `V₀ = 5` with the group-velocity choice.

<details><summary>Answer</summary>

Propagating for `V₀ < 0.2`, evanescent for `0.2 < V₀ < 2.2`, Klein zone beyond `2.2`. At `V₀ = 5`, `k = √0.44`, `|q| = √(3.8² − 1) = √13.44` and `(E + m)/(E − V₀ + m) = −2.2/2.8`; with `q < 0`, `r = (√13.44/√0.44)(2.2/2.8) = 4.342481`, so `R = 0.391428` and `T = 0.608572`. The slower particle is transmitted less than the one of Example 12.23.

</details>

### 12.4.2 Zitterbewegung

The current is `ψ†αψ`, so `α` is the velocity operator. Following it leads to a trembling motion that Schrödinger named *Zitterbewegung*.

#### A Velocity Whose Eigenvalues Are ±c

The Heisenberg equation gives `dx/dt = i[H, x] = α`, since `H` is linear in `p`; in momentum space, where `x = i∂/∂p`, this reads `∂H/∂p = α`. Each `α_i` has eigenvalues `±1`, so a measurement of a velocity component gives `±c`, and the components do not commute. This is less absurd than it sounds: measuring velocity sharply means measuring position at two close times, and localizing an electron below its Compton wavelength brings in negative-energy components. In a state built from positive energies alone, `α` acts as `p/E` (§12.2.2).

Think of a sailing boat tacking into the wind: at every instant it moves at full speed on one of two diagonal headings, and its progress is the slower average of the zigzag. The Dirac electron's instantaneous velocity is `±c`, its average the group velocity, and the zigzag is interference between its positive- and negative-energy parts.

**Example 12.25** (A velocity whose eigenvalues are ±c). The program finds the eigenvalues of `α_z`, checks `∂H/∂p_z = α_z` by a finite difference, and splits the spinor `(1, 0, 0, 0)` at `p = 0.75 ẑ`, `m = 1` with the projectors `P±`:

<<OUT 12.25>>

Once it moves, the spinor `(1, 0, 0, 0)` is 90% positive and 10% negative energy, with weights `(1 ± m/E)/2`. Its mean velocity is the weighted average of `±p/E`, namely `mp/E² = 0.48`, not the group velocity 0.6: the negative-energy admixture drifts backwards.

#### The Trembling Motion

In the spin-up sector `β` acts as `σ_z` and `α_z` as `σ_x`, so `H = pσ_x + mσ_z`: a spin ½ in a "field" `(p, 0, m)`. The state `(1, 0)` is a Bloch vector along `z` that precesses about `n̂ = (p, 0, m)/E` at angular frequency `2E`, as a qubit does on the Bloch sphere of [§11.1.1](11-quantum-information.md#1111-qubits-and-registers) and a spin in a magnetic field in the quantum mechanics book (its §8.4.1). The velocity `⟨α_z⟩ = ⟨σ_x⟩` is the `x` component of the precessing vector: a constant part `(n̂·ẑ)n̂_x = mp/E²` and a rotating part `−(mp/E²) cos 2Et`. So

    ⟨v_z⟩(t) = (mp/E²)(1 − cos 2Et),    ⟨z⟩(t) = (mp/E²)(t − sin(2Et)/2E):

a drift at `mp/E²` with a tremble of amplitude `mp/2E³` at frequency `2E`. The course's `zitterbewegung_velocity(p, m, times)` ignores the two-level picture and evolves the four-component spinor with the core's exact propagator:

```python
h = dirac_hamiltonian([0, 0, p], m)
psi0 = np.array([1, 0, 0, 0], dtype=complex)
return np.array([np.real(expectation(az, evolve(h, psi0, t))) for t in np.atleast_1d(times)])
```

**Example 12.26** (Zitterbewegung of the spinor (1, 0, 0, 0)). This is the theory text's seventh exercise. The amplitude `mp/2E³` is largest where `E² = 3p²`, at `p = m/√2`, where `E = √(3/2) m` and the amplitude is `1/(3√3) = 0.192450` in units of `1/m`. The program checks the evolution against the closed form, scans the amplitude, and integrates the velocity:

<<OUT 12.26>>

The velocity swings between 0 and `0.943c` about `0.471c` at `2E = 2.449m`, and the integrated velocity reproduces `⟨z⟩` to `10⁻⁷`, the trapezoidal error. No positive-energy state trembles (Exercise 12.23).

#### Electron Scales

In ordinary units the frequency is `2mc²/ħ` and the amplitude of order `ħ/2mc`, half the reduced Compton wavelength.

**Example 12.27** (Zitterbewegung scales for the electron). The program evaluates them with CODATA constants:

<<OUT 12.27>>

The period is `4 × 10⁻²¹ s`; the length `ħ/2mc` is `2/α = 274` times smaller than the Bohr radius, and the largest amplitude is 0.074 pm. Nobody has watched an electron tremble, though trapped-ion simulations with a tiny Dirac-like gap have shown the effect. In atoms its trace is the Darwin term of §12.3.2.

#### Exercises

**Exercise 12.22.** Derive `⟨z⟩(t)` from `⟨v_z⟩(t)`, and show that the drift `mp/E²` is the average of `±p/E` weighted by the energy content of `(1, 0, 0, 0)`.

<details><summary>Answer</summary>

Integrating from `⟨z⟩(0) = 0` gives `(mp/E²)(t − sin(2Et)/2E)`. The positive-energy weight is `⟨ψ|P₊|ψ⟩ = (1 + H₁₁/E)/2 = (1 + m/E)/2`, so the weighted velocity is `(p/E)[(1 + m/E) − (1 − m/E)]/2 = mp/E²`; for `p = 0.75`, 0.9, 0.1 and 0.48 (Example 12.25). The cross terms between the bands average to zero over a period: they are the tremble.

</details>

**Exercise 12.23.** Evolve a positive-energy eigenspinor at `p = 0.75 ẑ` and show that `⟨α_z⟩` does not oscillate.

<details><summary>Answer</summary>

An eigenstate only gains a phase `e^{−iEt}`, so `⟨α_z⟩ = p/E = 0.6` for all time; the program finds 0.600000 at `t = 0, 1, 2.5`. Any superposition within the positive band moves at its average group velocity. Zitterbewegung is interference between the bands.

</details>

### 12.4.3 From Wave Equation to Field

A step above `2mc²`, a state localized within `ħ/mc` and a nucleus with `Zα > 1` all ask for particles to be created.

#### The Dirac Sea and Its Scales

Dirac filled every negative-energy state: the vacuum is a full sea, invisible because uniform, stable by the exclusion principle. Lifting an electron out leaves a hole that behaves as a particle of positive energy and charge: the positron, predicted this way and found by Anderson in cosmic rays in 1932. The sea fails for bosons, which obey no exclusion principle. Field theory keeps the predictions and discards the sea: the field operator creates positrons where the wave equation had negative-energy solutions, every particle has positive energy, and the Klein–Gordon density becomes the charge of particles and antiparticles (§12.1.2).

**Example 12.28** (The scales where one particle is not enough). The program evaluates the pair threshold, the Compton length, and the *critical field* that does work `mc²` on an electron across one Compton length, with its magnetic counterpart:

<<OUT 12.28>>

A sharp step of `2mc² = 1.022 MeV` over a few Compton lengths needs about `10¹⁸ V/m`, far beyond static laboratory fields, which is why the Klein paradox stayed a thought experiment. At the same field strength a uniform field makes the vacuum itself produce pairs, as Schwinger computed in 1951. The critical magnetic field, `4.4 × 10⁹ T`, is where the Landau levels of §12.3.1 become relativistic.

#### What a Field Theory Adds: g − 2

Measurements in the late 1940s found `g` slightly above 2, and Schwinger (1948) computed the leading correction from the electron's coupling to the quantized field:

    a_e = (g − 2)/2 = α/2π + C₂(α/π)² + …,    C₂ = −0.328479.

The series is known to the fifth order in `α/π`, and theory and experiment now agree to better than a part in `10¹²` of `g`.

**Example 12.29** (g = 2 against experiment). This is the theory text's eighth exercise. The program compares Dirac, Schwinger and the two-loop result with the CODATA anomaly:

<<OUT 12.29>>

Schwinger's term is 0.15% above the measured anomaly; the two-loop term brings the difference to `1.5 × 10⁻⁸`, and higher orders close the rest. The Dirac value is the leading term of the most precisely tested prediction in physics. Every correction comes from what a one-particle equation cannot describe, photons emitted and reabsorbed and the vacuum briefly turning into pairs: the subject of a course in quantum field theory, which begins with the free Dirac field.

#### Exercises

**Exercise 12.24.** What fraction of the gap between Schwinger's term and the measured `a_e` does the two-loop term remove?

<details><summary>Answer</summary>

`α/2π − a_e = 1.7576 × 10⁻⁶` and the two-loop term is `−1.7723 × 10⁻⁶`. It overshoots, leaving `−1.5 × 10⁻⁸`, 0.84% of the gap, so it removes about 99%. The three-loop term, `1.181241(α/π)³ = 1.48 × 10⁻⁸`, accounts for nearly all the rest.

</details>

**Exercise 12.25.** The critical field scales as `m²`. How much larger is it for the muon, and what does that mean for the muon's one-particle description?

<details><summary>Answer</summary>

`(m_μ/m_e)² = 42753`, so the muon's critical field is `5.657 × 10²² V/m`. Every failure of this sub chapter is set by the particle's own mass: the muon's Compton length is 207 times shorter, its Zitterbewegung 207 times faster and smaller, and its pair threshold `2m_μc² = 211.3 MeV`. A heavier particle stays a good one-particle object up to correspondingly stronger fields and shorter distances.

</details>

## Further reading

- P. A. M. Dirac, *The quantum theory of the electron*, Proceedings of the Royal Society of London A, 1928.
- C. G. Darwin, *The wave equations of the electron*, Proceedings of the Royal Society of London A, 1928.
- W. Gordon, *Die Energieniveaus des Wasserstoffatoms nach der Diracschen Quantentheorie des Elektrons*, Zeitschrift für Physik, 1928.
- O. Klein, *Die Reflexion von Elektronen an einem Potentialsprung nach der relativistischen Dynamik von Dirac*, Zeitschrift für Physik, 1929.
- J. Schwinger, *On quantum-electrodynamics and the magnetic moment of the electron*, Physical Review, 1948.
- J. D. Bjorken and S. D. Drell, *Relativistic Quantum Mechanics*, McGraw-Hill, 1964.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- H. A. Bethe and E. E. Salpeter, *Quantum Mechanics of One- and Two-Electron Atoms*, Springer, 1957.
- B. Thaller, *The Dirac Equation*, Springer, 1992.
