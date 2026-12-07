# Chapter 2 — The Wave Function and the Schrödinger Equation

[Chapter 1](01-planck-and-photons.md#142-one-particle-at-a-time) ended with a puzzle. Electrons sent one at a time through two slits land at single points on a screen, like particles, yet the points pile up into interference fringes, like a wave. Something passes through both slits and adds with a phase, and something else arrives at one place. This chapter gives that something a name and an equation. The name is the *wave function* `ψ(x, t)`, a complex number at every point of space. The equation is Schrödinger's, which says how `ψ` changes in time. Together they replace Newton's `F = ma` for everything small.

The chapter answers four questions. What does `ψ` mean? Where does the equation come from? What does a free particle do? And how does probability flow?

By the end you will be able to compute probabilities from a wave function, tell which of its phases are physical, separate the Schrödinger equation into stationary states, derive how a free packet spreads, compute the probability current, and propagate a packet on a grid, exactly by FFT or approximately by finite differences with an error you can predict. Chapter 3 turns the phase gradient into the momentum operator and the spreading into the uncertainty principle; Chapters 4 and 5 solve the eigenvalue problem `Hφ = Eφ` of Section 2.2.3; Chapter 6 uses the current of Sub chapter 2.4 to define transmission.

Units are `ħ = m = 1` in every grid calculation, as the docstrings of the course module `qm.py` say; Examples 2.7 and 2.18 and a few exercises use SI units, and say so. The program `book/examples/ch02.py` prints and checks every number below, and the notebook `notebooks/ch02-schrodinger-equation.ipynb` draws the pictures described here in words.

## 2.1 The Wave Function and the Born Rule

Classical mechanics describes a particle by two numbers, a position and a velocity. Quantum mechanics describes it by a whole function. Section 2.1.1 reads the modulus of that function, which gives probabilities. Section 2.1.2 reads its phase, which gives none directly but steers everything.

### 2.1.1 Probability from the Wave Function

The wave function `ψ(x, t)` assigns a complex number to every point `x` at every instant `t`. Everything that can be known about the particle is in it. The first task is to learn to read it.

#### A Complex Number at Every Point

Picture a wave function as an arrow (a phasor, as in AC circuit theory) planted at every point of the line: its length is the modulus `|ψ|`, its direction the phase. Where the arrows are long the particle is likely to be found. Where they turn quickly as `x` advances, the particle has a large momentum (Section 2.1.2).

Born (1926) gave the rule that connects `ψ` to experiment. If the position is measured at time `t`, the probability of finding the particle in `[x, x + dx]` is

    P(x ≤ X ≤ x + dx) = |ψ(x, t)|² dx.

So `ρ = |ψ|² = ψ*ψ` is a *probability density*, a probability per unit length. The particle is found somewhere with certainty, so

    ∫ |ψ(x, t)|² dx = 1   (over the whole line),

and a wave function that satisfies this is *normalized*. In one dimension `ψ` has units of `(length)^{−1/2}`.

The rule does not say where any single particle will land; it says how often, in many identical experiments, it lands in each interval. That is the double slit of [§1.4.2](01-planck-and-photons.md#142-one-particle-at-a-time): each electron makes one dot, and the dots accumulate into `|ψ|²`. A rain-probability map is a fair analogy: a smooth field, while tomorrow it either rains at your house or not. `|ψ|²` is not a picture of a smeared-out particle.

The course builds its first wave function with `gaussian_packet`:

```python
def gaussian_packet(x, sigma0, k0=0.0, x0=0.0):
    x = np.asarray(x, dtype=float)
    return (2 * np.pi * sigma0**2) ** -0.25 * np.exp(-(x - x0) ** 2 / (4 * sigma0**2) + 1j * k0 * x)
```

In formulas, `ψ(x, 0) = (2πσ₀²)^{−1/4} exp(−(x − x₀)²/(4σ₀²) + ik₀x)`. The modulus is a Gaussian bump at `x₀`. The factor `e^{ik₀x}` is pure phase: it turns the arrows at the rate `k₀` per unit length. The `4σ₀²` is chosen so that `|ψ|² ∝ exp(−(x − x₀)²/(2σ₀²))` is the normal distribution with standard deviation `σ₀`.

**Example 2.1** (A normalized Gaussian on a grid). The chapter's standard packet has `σ₀ = 1` and `k₀ = 2`, sampled on `fft_periodic_grid(4096, 200.0)`: 4096 points covering `[−100, 100)`. The function `position_moments` returns the norm `Σ|ψ_j|² dx`, the mean `⟨x⟩` and the spread `Δx`, the standard deviation of `|ψ|²`:

@@2.1@@

The norm is one, the spread is `σ₀`, and the peak density is that of a normal distribution; a plain Riemann sum is this accurate because the Gaussian is smooth and dies out long before the grid ends. The value `k₀ = 2` appears nowhere: none of these quantities sees the phase.

#### The Born Rule for an Interval

For a finite interval the probabilities of its pieces add:

    P(a ≤ X ≤ b) = ∫_a^b |ψ(x, t)|² dx.

For the Gaussian this is an integral of a normal density, and with `erf(z) = (2/√π)∫₀^z e^{−s²} ds` it gives `P(|X| ≤ cσ₀) = erf(c/√2)`.

**Example 2.2** (The Born rule for an interval). The program integrates `|ψ|²` of the standard packet with `scipy.integrate.quad`:

@@2.2@@

These are the 68–95–99.7 numbers of statistics, with a physical reading: of a thousand electrons prepared in this state, about 683 are found within one unit of the origin and one or two beyond `x = 3`. The probability does not express ignorance of a position the particle already had; Chapter 12 shows, with Bell's theorem, that no such hidden position reproduces all the predictions.

Two mistakes are common. One is to integrate `ψ` instead of `|ψ|²`; the result is a complex number with no probabilistic meaning. The other is to compute `ψ²` without the conjugate. The density is always `ψ*ψ`, real and non-negative.

#### Normalizable States

Not every function can be a wave function. `∫|ψ|² dx` must be finite, so that a constant can scale it to one. Such functions are *square-integrable*, and they form the space `L²` that Chapter 7 treats as a vector space. Because the Schrödinger equation contains `∂²ψ/∂x²`, physical states are also continuous, with continuous slopes except at infinite steps of the potential. Decay at large `|x|` is necessary but not sufficient: the density must fall off fast enough for its integral to converge.

**Example 2.3** (Normalizable and non-normalizable). The program integrates three candidate densities, `e^{−2|x|}`, `1/(1 + x²)` and `1/√(1 + x²)`, over `[−L, L]`:

@@2.3@@

The first is already normalized. The second converges to `π`, so `(1 + x²)^{−1/2}/√π` is a legitimate state despite its long tails. The third grows like `2 ln(2L)`, adding about `2 ln 10 = 4.6` for every tenfold increase of `L`, and no constant can normalize it.

The plane wave `e^{ikx}` is the most important non-normalizable function: its density is 1 everywhere. It describes a beam filling all space, not one particle. We use plane waves constantly as building blocks (Sub chapter 2.3) and idealized beams (Chapter 6), but a real particle is a normalizable superposition of them, a wave packet. Alternatively one puts the system in a large box of length `L` and normalizes there, `ψ = e^{ikx}/√L`.

#### Exercises

**Exercise 2.1.** Find the constant `A > 0` that normalizes `ψ(x) = A x e^{−x²/2}` on the whole line. (This is the first excited state of the oscillator of Chapter 5, in its natural units.)

<details><summary>Answer</summary>

`∫x² e^{−x²} dx = √π/2`, so `A² √π/2 = 1` and `A = (2/√π)^{1/2} = 1.0622519`. The program checks the normalization by quadrature.

</details>

**Exercise 2.2.** Using Example 2.2, find the probability that the standard packet is found between `x = 1` and `x = 2`. Why can you use the numbers for symmetric intervals?

<details><summary>Answer</summary>

The density is even about 0, so `P(1 < X < 2) = [P(|X| < 2) − P(|X| < 1)]/2 = (0.95449974 − 0.68268949)/2 = 0.1359051`. The program confirms this by direct quadrature.

</details>

**Exercise 2.3.** In SI units, what are the units of `ψ` for one particle in one dimension? In three dimensions? Why can't `ψ` itself be a probability?

<details><summary>Answer</summary>

`|ψ|² dx` is dimensionless, so `ψ` has units `m^{−1/2}` in one dimension and `m^{−3/2}` in three. A probability must be real and non-negative; `ψ` is complex with an arbitrary global phase (Section 2.1.2), so only a phase-independent quantity like `|ψ|²` can be a frequency of outcomes.

</details>

### 2.1.2 Phase: What Can and Cannot Be Measured

The Born rule uses only `|ψ|`, and it is tempting to conclude that the phase carries no physics. That is half right. A constant added to the angle of every arrow is invisible. Everything else about the phase, its differences from place to place and from component to component, is physical.

#### A Global Phase Changes Nothing

Multiply a wave function by a constant of modulus one, `ψ → e^{iα}ψ`. Every arrow turns by the same angle, and `|e^{iα}ψ|² = |ψ|²` everywhere. Because the Schrödinger equation is linear (Section 2.2.2), `e^{iα}ψ(t)` is a solution whenever `ψ(t)` is, so the phase rides along forever. Every measurable quantity is an integral `∫ψ*(…)ψ dx` (Chapter 3), in which `e^{−iα}` and `e^{iα}` cancel. A state is therefore a *ray*, not a vector: the whole family `{e^{iα}ψ}` is one physical state. Think of a clock whose numerals have been rubbed off: you can read the angle between two hands, but not the time, and turning the whole dial changes nothing you can read.

**Example 2.4** (A global phase changes nothing). The program evolves the standard packet to `t = 3` (with `free_evolve_fft`, Section 2.3.1), multiplies it by `e^{1.234i}`, and compares everything it can compute:

@@2.4@@

At `x ≈ 6` the two complex numbers differ, yet the norm, moments, current, momentum distribution and the state two time units later agree to round-off. Two arrays in the computer, one physical state.

#### Relative Phase Is Physical

Things change as soon as a state is a sum of parts. For `ψ = (φ₁ + e^{iα}φ₂)/√2`, `α` is a *relative* phase, and

    |ψ|² = ½(|φ₁|² + |φ₂|²) + Re(φ₁* φ₂ e^{iα}).

The last term, the *interference term*, depends on `α`. In the double slit, the relative phase of the waves from the two slits places the fringes.

The cleanest test uses the infinitely deep box of Chapter 4, on `[0, L]`, whose two lowest states are `φ_n = √(2/L) sin(nπx/L)`. `φ₁` is a single arch; `φ₂` is positive on the left half and negative on the right. Adding them piles amplitude on the left; subtracting them (`α = π`) piles it on the right.

**Example 2.5** (Relative phase moves the particle). With `L = 1`, the program integrates the density of `(φ₁ + e^{iα}φ₂)/√2`:

@@2.5@@

The weights `|c₁|² = |c₂|² = ½` are the same in every row, yet with `α = 0` the particle is on the left half 92% of the time, and with `α = π` on the right half 92% of the time. In formulas, `⟨x⟩ = L/2 + x₁₂ cos α` with `x₁₂ = ∫xφ₁φ₂ dx = −16L/(9π²)`, and `P_left = ½ + (4/(3π)) cos α`. Section 2.2.3 shows that time evolution turns `α` steadily, so the particle sloshes from side to side. Two arrows of equal length add to twice the length or cancel, depending only on the angle between them: that is all of interference, and why the phase cannot be thrown away.

#### The Phase Gradient Carries Momentum

The other physical part of the phase is its change from point to point. A plane wave `e^{ik₀x}` has a phase growing by `k₀` per unit length, and de Broglie's `p = ħk` gives it momentum `ħk₀`. The rate at which the arrows turn along `x` is the momentum.

For a general state the mean momentum is

    ⟨p⟩ = ∫ ψ*(x) (−iħ ∂ψ/∂x) dx,

which [Chapter 3](03-uncertainty.md#321-the-momentum-operator) derives as the expectation value of the operator `p̂ = −iħ∂/∂x`. Write `ψ = g(x) e^{ik₀x}` with a real envelope `g`. Then `−iħψ′ = ħk₀ψ − iħg′e^{ik₀x}`, and

    ⟨p⟩ = ħk₀ ∫ g² dx − iħ ∫ g g′ dx = ħk₀ − (iħ/2)[g²]_{−∞}^{∞} = ħk₀.

The envelope contributes nothing; the momentum is all in the phase gradient.

**Example 2.6** (The phase gradient carries momentum). The program computes `⟨p⟩` (units `ħ = 1`) by the derivative formula, with the derivative taken by FFT, and from the momentum distribution of `momentum_spread_fft` (Chapter 3). The last row uses the envelope `sech(x)/√2` with `k₀ = −1.5`:

@@2.6@@

Multiplying any real envelope by `e^{ik₀x}` gives exactly `ħk₀`, whatever its shape and sign. A real wave function cannot carry a mean momentum; Section 2.3.2 shows that a real packet spreads without moving, and Section 2.4.1 that it carries no net current.

#### Exercises

**Exercise 2.4.** Show that `⟨x⟩`, `Δx` and `⟨p⟩` are unchanged when `ψ` is replaced by `e^{iα}ψ` with constant real `α`. What changes if `α` depends on `x`?

<details><summary>Answer</summary>

Each is an integral of `ψ*(…)ψ`; with constant `α` the factors cancel, also under `∂/∂x`. If `α = α(x)`, the derivative gives an extra term: `⟨p⟩ → ⟨p⟩ + ħ∫|ψ|² α′(x) dx`. A position-dependent phase is physical; it changes the momentum.

</details>

**Exercise 2.5.** For the box state of Example 2.5, find `α` such that `P_left = 0.75`. Can any `α` put the particle on the left half with certainty?

<details><summary>Answer</summary>

`½ + (4/(3π)) cos α = 0.75` gives `cos α = 3π/16 = 0.589`, `α = ±0.941`. The largest value is `½ + 4/(3π) = 0.9244`, at `α = 0`. Certainty needs more states: a state confined to the left half is a sum of infinitely many box states.

</details>

**Exercise 2.6.** Show that `⟨p⟩ = 0` for every real normalizable `ψ`.

<details><summary>Answer</summary>

For real `ψ`, `⟨p⟩ = −iħ∫ψψ′ dx = −(iħ/2)[ψ²]_{−∞}^{∞} = 0`. A real wave function has no phase gradient (its phase is 0 or `π`), so nothing carries momentum; the `k₀ = 0` row of Example 2.6 is this case.

</details>

