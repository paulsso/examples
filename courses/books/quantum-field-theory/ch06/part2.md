## 6.2 The LSZ Reduction Formula

Chapter 5 computes correlation functions; the S-matrix needs overlaps of in and out states. The LSZ formula connects them. It works because the interacting field can create a single particle out of the vacuum, and a particle that lives forever produces a pole when the correlator is Fourier transformed.

### 6.2.1 The Interacting Field and Its Pole

The two-point function has a pole at the physical mass, and its residue measures how much of a single particle the field creates.

#### The Free Propagator's Pole

For the free field, Chapter 4 found

    D̃_F(p) = ∫d⁴x e^{ip·x} ⟨0|T φ(x)φ(0)|0⟩ = i/(p² − m² + iε),

so `(p² − m²)D̃_F → i` as `p² → m²`: a pole with residue `i`. Each spatial mode is an oscillator, and `qft.mode_propagator(t, omega, eps)` gives the Feynman Green's function of one mode,

```python
w = np.sqrt(omega**2 - 1j * eps)
return np.exp(-1j * w * np.abs(t)) / (2 * w)
```

that is, `G(t) = e^{−iω′|t|}/(2ω′)` with `ω′ = √(ω² − iε)`. The small negative imaginary part of `ω′` damps `G(t)` at large `|t|`: the small friction of Chapter 4 that picks the causal direction.

**Example 6.8** (The free propagator has a pole of residue i). The program Fourier transforms `G(t)` by quadrature at `ε = 0.05`, where the damping is fast enough, and compares with `i/(k₀² − ω² + iε)`; then it shows `(k₀² − ω²)G̃` as `ε → 0`:

@@OUT 6.8@@

The numerical transform matches the closed form everywhere, including at the pole, where the finite `ε` caps it at `i/(iε) = 20`. As `ε` shrinks, `(k₀² − ω²)G̃ → i` at every `k₀ ≠ ω`. The residue `i` says that the free field creates exactly one particle with unit amplitude.

#### One Particle Out of Many: the Spectral Picture

In the interacting theory, `φ` acting on `|Ω⟩` creates one particle, three particles, and so on. Insert a complete set of eigenstates of the full Hamiltonian between the fields of `⟨Ω|φ(x)φ(y)|Ω⟩`. Every state of momentum `p` is a boosted state at rest of some invariant mass `μ`, and Lorentz invariance makes each contribution a free two-point function of mass `μ`. The result is the *Källén–Lehmann spectral representation*

    ⟨Ω|T φ(x)φ(y)|Ω⟩ = ∫₀^∞ dμ² ρ(μ²) D_F(x − y; μ²),   ρ(μ²) = Z δ(μ² − m²) + ρ_cont(μ²) ≥ 0.

The one-particle states give the δ-function; the multiparticle states give a continuum from the lowest threshold up. In quartic theory the symmetry `φ → −φ` stops `φ` from creating two particles, so the continuum starts at `μ = 3m`. In momentum space the one-particle term is an isolated pole `iZ/(p² − m² + iε)` at the *physical* mass `m`, and the continuum is smooth near `p² = m²`, with a branch cut from `(3m)²`. The *field-strength renormalization* `Z = |⟨Ω|φ(0)|p⟩|²` is the squared amplitude for `φ` to create one particle. For a canonically normalized field, `[φ, π] = iδ³` implies `∫dμ² ρ = 1`, so `0 ≤ Z ≤ 1`, with `Z = 1` only for a free field.

A struck bell rings with a sharp fundamental, the single particle, over a wash of broadband clatter, the continuum. A microphone that listens long enough picks out the tone, whose strength is `Z`; the clatter never builds a peak.

**Example 6.9** (A pole on top of a continuum). A model with `m = 1`, `Z = 0.9` and a continuum `ρ_cont = c m²√(1 − 9m²/μ²)/μ⁴` above `(3m)²`, where `c = 1.35` satisfies the sum rule (Exercise 6.9). The program evaluates `G(p²) = Z/(p² − m²) + ∫dμ² ρ_cont/(p² − μ²)` below threshold, where no `iε` is needed:

@@OUT 6.9@@

As `p² → m²` from either side, `(p² − m²)G → Z`. The continuum contributes a finite `−0.0047`, which the factor `p² − m²` kills. The pole isolates the one-particle part of the field.

#### Exercises

**Exercise 6.8.** The retarded propagator is `i/((k₀ + iε)² − ω²)`. Where are its poles, why does `G_R(t)` vanish for `t < 0`, and does its residue at `k₀ = ω` differ from the Feynman one?

<details><summary>Answer</summary>

Both poles are at `±ω − iε`. For `t < 0`, `e^{−ik₀t}` decays in the upper half plane, the contour closes there, and encloses nothing. Near `k₀ = ω` both propagators behave as `i/(2ω(k₀ − ω))`: the residue is fixed by the field normalization, and the `iε` only fixes the boundary condition.

</details>

**Exercise 6.9.** Show that `∫_{9m²}^∞ dμ² c m²√(1 − 9m²/μ²)/μ⁴ = 2c/27`. Which `c` gives `Z = 0.75`?

<details><summary>Answer</summary>

With `u = 9m²/μ²`, `dμ²/μ⁴ = −du/(9m²)`, and the integral is `(c/9)∫₀¹√(1 − u)du = 2c/27`. The sum rule `Z + 2c/27 = 1` gives `c = 27(1 − Z)/2 = 3.375`.

</details>

### 6.2.2 The Reduction Formula

The same mechanism puts a pole in every external momentum of a higher correlator, and the coefficient of the product of poles is the S-matrix element.

#### Poles from the Far Past and Future

Fourier transform a correlator in one argument, `∫d⁴x e^{ip·x}⟨Ω|T φ(x)…|Ω⟩`, and split the `x⁰` integral at `T₊`, later than every other time. For `x⁰ > T₊`, `φ(x)` stands leftmost; insert a complete set of states after it. A one-particle state gives `⟨Ω|φ(x)|λ_q⟩ = √Z e^{−iq·x}`, the `d³x` integral sets `q = p`, and the time integral is

    ∫_{T₊}^∞ dx⁰ e^{i(p⁰ − E_p + iε)x⁰} = i e^{i(p⁰ − E_p)T₊}/(p⁰ − E_p + iε).

With the `1/(2E_p)` of the completeness measure and `p² − m² ≈ 2E_p(p⁰ − E_p)` near the pole, this is `i√Z/(p² − m² + iε)` times the matrix element with an outgoing particle of momentum `p`.

Three points matter. The pole comes from the infinite interval: an integral over a finite time is an entire function of `p⁰`. A multiparticle state has `E_{q₁} + E_{q₂}` in place of `E_p`, which varies continuously at fixed total momentum, and the poles smear into a cut. And the region `x⁰ < T₋` gives the pole of an incoming particle.

**Example 6.10** (Only the infinite tail makes a pole). Let a signal behave as `e^{−iEt}h(t)` for `t > 0`, with a transient `h(t) = 1 + 0.7e^{−t/2}` that dies out as the particles separate. The program computes `F(p⁰) = ∫₀^∞dt e^{i(p⁰ − E)t − εt}h(t)` by Fourier quadrature at `ε = 10⁻⁵`, with `Δ = p⁰ − E`:

@@OUT 6.10@@

The tail gives `(Δ + iε)F = i` exactly. The transient gives `0.7i/(Δ + iε + i/2)`, finite at `Δ = 0`, so its share falls in proportion to `Δ`. The residue is `i h(∞)`: it ignores what happened at finite times. This is why LSZ extracts the S-matrix without solving the dynamics of the collision.

#### The Formula and Its Tree-Level Test

Applying this to every field gives the *LSZ reduction formula* (Lehmann, Symanzik and Zimmermann 1955). For outgoing momenta `p₁…p_n` and incoming momenta `k₁…k_l`,

    ∏_f ∫d⁴x_f e^{ip_f·x_f} ∏_i ∫d⁴y_i e^{−ik_i·y_i} ⟨Ω|T φ(x₁)…φ(x_n)φ(y₁)…φ(y_l)|Ω⟩
        ~ ∏_{all legs} i√Z/(p² − m² + iε) · ⟨p₁…p_n|S|k₁…k_l⟩     as every p² → m².

Fourier transform, let every external momentum approach the mass shell, and read off the coefficient of the product of poles, with one `√Z` per leg. Two points are often misread: `m` is the *pole mass*, not the Lagrangian parameter `m₀`, and the poles are those of the *full* propagator of each leg ([§6.2.3](#623-what-contributes-to-m)).

At first order in quartic theory, the four-point correlator is `⟨0|T φ(x₁)…φ(x₄)(−iλ/4!)∫d⁴z φ(z)⁴|0⟩`. The contractions that join each `x_j` to a different leg of the vertex give `∏_j D_F(x_j − z)`; Fourier transforming gives the four poles `i/(p_j² − m²)` and `(2π)⁴δ⁴(Σp)`, with `Z = 1` at this order.

**Example 6.11** (LSZ at tree level: iM = -i lambda). `qft.phi4_wick_diagrams(1, 4)` enumerates every Wick contraction of `⟨φ(x₁)…φ(x₄)(φ⁴)⟩` and groups them into diagrams:

@@OUT 6.11@@

Of the `7!! = 105` contractions, `4! = 24` attach the four external points to the four legs, and they cancel the `1/4!` exactly. The nine other diagrams are disconnected: some external points join directly, with no vertex, and belong to the `1` of `S = 1 + iT`. So `iM = −iλ`, and the `4!` in `λ/4!` is there to make it so.

#### Exercises

**Exercise 6.10.** Why does a two-particle intermediate state give a branch cut rather than a pole? Where does the cut start if `φ` can create two particles?

<details><summary>Answer</summary>

The time integral gives `i/(p⁰ − E_q − E_{p−q} + iε)`, integrated over `q`. Since `E_q + E_{p−q}` takes every value above its minimum, the poles merge into a cut along the real axis, starting at `p² = 4m²` (at `9m²` in quartic theory, where `φ` creates only odd numbers of particles).

</details>

**Exercise 6.11.** A heavy scalar `Φ` couples to `χ` through `ℒ ⊃ −(μ/2)Φχ²`. Show with LSZ at first order that `M(Φ → χχ) = −μ`.

<details><summary>Answer</summary>

The term `(−iμ/2)∫d⁴z ⟨χ(x₁)χ(x₂)Φ(y)Φ(z)χ(z)χ(z)⟩` has one way to contract `Φ(y)Φ(z)` and two ways to attach `χ(x₁)`, `χ(x₂)` to the two `χ(z)`. The 2 cancels the `1/2`; the three propagators give the poles, and `iM = −iμ`.

</details>

### 6.2.3 What Contributes to M

At higher orders the correlator contains many diagrams. LSZ sorts them: some build the poles, some are the amplitude, some never contribute.

#### Amputated Connected Diagrams

In a diagram, each external point connects to the rest through a chain of propagators and self-energy insertions. Summed to all orders, the corrections on that chain build the full propagator of the leg, whose pole `iZ/(p² − m²)` LSZ removes. Cutting each leg at the last point where it can be separated by cutting one line leaves the *amputated* diagram, and

    iM (2π)⁴δ⁴(Σp) = (√Z)^n × (sum of amputated, connected diagrams with n external legs).

*Connected* means every external point is joined to every other; a diagram in which some particles pass through untouched belongs to the `1` of `S`. *Vacuum bubbles* cancel against the denominator of the Gell-Mann–Low formula of Chapter 5. Feynman diagrams are bookkeeping for Wick contractions, and amputation is bookkeeping too: corrections to a particle's mass and normalization are filed under "the particle", and only genuine scattering under `M`.

**Example 6.12** (Which order-lambda^2 diagrams contribute to M). `qft.phi4_wick_diagrams(2, 4)` enumerates all `11!! = 10395` contractions of `⟨φ(x₁)…φ(x₄)(φ⁴)²⟩`. The program classifies the connected diagrams by the number of external points at each vertex:

@@OUT 6.12@@

Seven diagrams are connected. Three have two external points at each vertex joined by two lines: the one-loop *bubbles* in the `s`, `t` and `u` channels, pairing (12)(34), (13)(24) and (14)(23), each with `S = 2` from swapping the internal lines. These are the amputated diagrams of Example 6.7. The other four carry a tadpole on one external leg; they shift the mass and do not enter `M`. The remaining 37 diagrams are disconnected or contain vacuum bubbles.

#### Pole Mass, Residue and Leg Corrections

Leg corrections form a geometric series. Call the sum of *one-particle-irreducible* insertions, those that cannot be split by cutting one line, `−iΣ(p²)`. Then

    i/(p² − m₀²) + i/(p² − m₀²)(−iΣ) i/(p² − m₀²) + … = i/(p² − m₀² − Σ(p²)).

The pole, where `p² − m₀² − Σ(p²) = 0`, defines the physical mass `m ≠ m₀`, and expanding near it, `p² − m₀² − Σ ≈ (p² − m²)(1 − Σ′(m²))`, gives the residue

    Z = 1/(1 − Σ′(m²)).

The Lagrangian mass is like the weight read from a scale with an unknown offset; the pole mass is the true weight, and only it is measured.

**Example 6.13** (Pole mass and residue from a self-energy). For `Σ(p²) = σ₀ + σ₁p²` with `m₀ = 1`, `σ₀ = 0.1`, `σ₁ = −0.05`, the program finds the pole by root finding and the residue by numerical differentiation, compares with `m² = (m₀² + σ₀)/(1 − σ₁)` and `Z = 1/(1 − σ₁)`, and sums the geometric series term by term:

@@OUT 6.13@@

The pole sits at `m = 1.0235`, not at `m₀ = 1`, with residue `Z = 0.952 < 1`. In LSZ the legs are evaluated at this pole, and each contributes `√Z`. At tree level `Z = 1` and `m = m₀`; the difference is the business of renormalization in a second course in quantum field theory.

#### Exercises

**Exercise 6.12.** Show that the `s`-channel bubble of Example 6.12 arises from 576 contractions and has `S = 2`.

<details><summary>Answer</summary>

Choose the vertex carrying `x₁`, `x₂` (2 ways); `x₁`, `x₂` take two of its four legs (`4·3 = 12`), `x₃`, `x₄` two at the other vertex (12); the remaining legs pair across in 2 ways. So `2·12·12·2 = 576`, and `S = 4!²·2!/576 = 2`. The three channels have `1728` of the 10395 contractions.

</details>

**Exercise 6.13.** For `Σ(p²) = 0.1 + 0.2(p² − 1)²` and `m₀ = 1`, find the pole by iteration from `p² = 1`.

<details><summary>Answer</summary>

With `x = p² − 1`, `x = 0.1 + 0.2x²`. Iterating gives `0.1`, `0.102`, `0.10208`; the exact root is `(1 − √0.92)/0.4 = 0.102084`, so `m² = 1.102084`. The first iterate is first-order perturbation theory, `m² ≈ m₀² + Σ(m₀²)`.

</details>

**Exercise 6.14.** A four-point diagram is the tree vertex times a disconnected figure-eight bubble. Why does it not contribute to `M`, although it has four poles?

<details><summary>Answer</summary>

Vacuum bubbles factor out of every correlator as `exp(sum of connected bubbles)`, which the denominator `⟨0|T e^{−i∫H_I}|0⟩` cancels. Physically, the vacuum fluctuates equally whether or not particles scatter.

</details>

