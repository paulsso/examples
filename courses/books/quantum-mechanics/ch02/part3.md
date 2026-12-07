## 2.3 The Free Gaussian Wave Packet

A free particle, `V = 0`, is classically the dullest system there is: it moves in a straight line at constant speed. Quantum mechanically it already shows the main features of the theory. Its packet moves at the classical velocity, but it also spreads, at a rate fixed by the momentum uncertainty it was born with. The Gaussian packet can be solved in closed form, which makes it the standard against which the course's numerics are checked.

### 2.3.1 Solving the Free Particle in Fourier Space

The free equation is awkward in position space and trivial in momentum space, where the second derivative is a multiplication. This section switches, solves, and switches back.

#### Each Plane Wave Turns Its Own Phase

Any normalizable `ψ(x)` is a superposition of plane waves, its Fourier integral:

    ψ(x) = (1/√(2π)) ∫ ψ̃(k) e^{ikx} dk,    ψ̃(k) = (1/√(2π)) ∫ ψ(x) e^{−ikx} dx.

Each plane wave evolves by `e^{−iω(k)t}` (Section 2.2.1), so by linearity

    ψ̃(k, t) = ψ̃(k, 0) e^{−iħk²t/(2m)}.

That is the complete solution. `|ψ̃(k, t)|` never changes: with no force, no momentum changes. Only the relative phases change, faster for larger `k`, so components that started in step drift out of step, and that drift moves and spreads the packet.

The Fourier transform of the Gaussian packet (with `x₀ = 0`) is a Gaussian centred at `k₀`:

    ψ̃(k, 0) = (2σ₀²/π)^{1/4} exp(−σ₀²(k − k₀)²).

Its density has standard deviation `Δk = 1/(2σ₀)`, so `Δp = ħ/(2σ₀)` and `Δx Δp = ħ/2` at `t = 0`. A narrow packet in space is broad in momentum, and vice versa. Chapter 3 proves that no state does better than `ħ/2`: Heisenberg's uncertainty relation, which the Gaussian saturates. A drum hit is the acoustic version: a short click contains a wide band of frequencies, while a pure tone must last a long time.

**Example 2.15** (The momentum distribution does not change). `momentum_distribution` (Chapter 3) returns `ψ̃` on a momentum grid by FFT, and `momentum_spread_fft` its mean and spread. The program compares the standard packet at `t = 0` and `t = 10`:

@@2.15@@

At `t = 10` the packet is five times wider in position, yet its momentum distribution is untouched. `σ₀Δp = ½` (in units of `ħ`) is the minimum of Chapter 3; after spreading, `ΔxΔp` exceeds it by `σ(t)/σ₀`, because position and momentum have become correlated (the chirp of Section 2.3.2).

#### The Closed Form

Multiply `ψ̃(k, 0)` by `e^{−iħk²t/(2m)}` and invert. The integrand is the exponential of a quadratic in `k`:

    −σ₀²(k − k₀)² − iħk²t/(2m) + ikx = −(σ₀² + iħt/(2m)) k² + (2σ₀²k₀ + ix) k − σ₀²k₀².

The Gaussian integral `∫e^{−ak² + bk} dk = √(π/a) e^{b²/(4a)}` holds for complex `a` with positive real part. With `a = σ₀s_t`,

    s_t = σ₀ (1 + iħt/(2mσ₀²)),

completing the square gives the closed form that the module codes as `free_gaussian_exact`:

    ψ(x, t) = (2πσ₀²)^{−1/4} √(σ₀/s_t) exp( −(x − x₀ − ħk₀t/m)²/(4σ₀ s_t) + ik₀x − iħk₀²t/(2m) ).

The Gaussian is centred at `x₀ + ħk₀t/m`: it moves at the group velocity. The width parameter `σ₀s_t` is complex, and the real part of `1/(4σ₀s_t)` gives the density

    |ψ(x, t)|² = (2πσ(t)²)^{−1/2} exp(−(x − x₀ − ħk₀t/m)²/(2σ(t)²)),

with the width

    σ(t) = σ₀ √(1 + (ħt/(2mσ₀²))²).

The imaginary part puts a quadratic term into the phase, the chirp of Section 2.3.2. The factor `√(σ₀/s_t)` keeps the norm at one as the packet widens, and `e^{−iħk₀²t/(2m)}` is the phase `e^{−iEt/ħ}` of the central plane wave.

**Example 2.16** (The closed form solves the Schrödinger equation). A long derivation deserves an independent check. The program estimates `∂ψ/∂t` of the closed form at `t = 4` by a central difference with step `10⁻⁴`, computes `∂²ψ/∂x²` spectrally, and measures how far `i∂_tψ + ½∂²_xψ` is from zero (`ħ = m = 1`):

@@2.16@@

The residual, `2 × 10⁻⁸`, is the `O(dt²)` error of the time difference: with `dt = 10⁻³` it is a hundred times larger, as the program checks. The centre is at `k₀t = 8`, the width is `σ(4) = √5`, and the peak density has fallen by exactly `σ₀/σ(4)`: the same probability over a wider bump.

#### Group Velocity and Spreading

The centre moves at `ħk₀/m = p/m`, the classical velocity, a first instance of Ehrenfest's theorem (Chapter 3).

The width grows. Define the *spreading time*

    τ = 2mσ₀²/ħ.

For `t ≪ τ`, `σ(t) ≈ σ₀(1 + t²/(2τ²))`: the growth is quadratic and slow. For `t ≫ τ`, `σ(t) ≈ ħt/(2mσ₀) = (ħΔk/m)t`: the width grows linearly, at the velocity spread `Δv = Δp/m`. The late-time picture is classical: a cloud of particles leaving a small region with velocities spread by `Δv` has width `Δv·t`, and the quantum packet behaves like that cloud, with `Δv` fixed by the uncertainty relation. The narrower the start, the faster the late spreading, so the narrowest packet at a given time is not the one that starts narrowest (Exercise 2.20).

The course propagates on the grid with `free_evolve_fft`, which applies exactly the phase factor above to each discrete Fourier component:

```python
def free_evolve_fft(psi, dx, t, mass=1.0, hbar=1.0):
    k = 2 * np.pi * np.fft.fftfreq(len(psi), dx)
    return np.fft.ifft(np.exp(-1j * hbar * k**2 * t / (2 * mass)) * np.fft.fft(psi))
```

Transform, multiply by a phase, transform back: no time step, any `t` in one call. Section 2.4.2 explains when this is the continuum answer.

**Example 2.17** (Free Gaussian packet, FFT propagation). The standard packet (`σ₀ = 1`, `k₀ = 2`, so `τ = 2`) is propagated to four times and compared with `gaussian_width` and with the closed form at every grid point:

@@2.17@@

The centre moves at `ħk₀/m = 2`. The width follows `σ(t)` to all printed digits: `√2` at `t = τ`, `√7.25` at `t = 5`, `√26` at `t = 10`. The norm changes only at round-off, because the propagator is a pure phase in `k`, and the FFT agrees with the closed form at all 4096 points to `10⁻¹³`. A fast Fourier transform and a page of algebra give the same complex numbers.

#### Exercises

**Exercise 2.16.** Compute `ψ̃(k)` for the Gaussian packet and show that `|ψ̃|²` has standard deviation `Δk = 1/(2σ₀)`.

<details><summary>Answer</summary>

`ψ̃(k) = (2π)^{−1/2}(2πσ₀²)^{−1/4} ∫exp(−x²/(4σ₀²) − i(k − k₀)x) dx = (2π)^{−1/2}(2πσ₀²)^{−1/4} √(4πσ₀²) e^{−σ₀²(k−k₀)²} = (2σ₀²/π)^{1/4} e^{−σ₀²(k−k₀)²}`. Its square is `∝ exp(−(k − k₀)²/(2Δk²))` with `2Δk² = 1/(2σ₀²)`, so `Δk = 1/(2σ₀)`, as Example 2.15 shows.

</details>

**Exercise 2.17.** Predict `⟨x⟩` and `Δx` of the standard packet at `t = 20`. Then run `free_evolve_fft`, and explain why the agreement is now only about `10⁻⁶`.

<details><summary>Answer</summary>

`⟨x⟩ = 40` and `σ(20) = √101 = 10.049876`. The box ends at `x = 100`, six widths from the centre, and the far tail, about `e^{−18}` in density, has wrapped round the periodic box (Section 2.4.2), slightly shifting the moments.

</details>

**Exercise 2.18.** In the standard packet, the crests of `Re ψ` and the envelope `|ψ|` move at different speeds. Which is faster, and by how much? What would an animation of `Re ψ` show?

<details><summary>Answer</summary>

The envelope moves at the group velocity `ħk₀/m = 2`, the central crests at the phase velocity `ħk₀/(2m) = 1`. Crests are born at the front of the packet, drift backward through it, and die out at the trailing edge. Deep-water wave groups show the opposite, crests outrunning the group; the ratio is set by the dispersion relation.

</details>

### 2.3.2 Spreading, Chirp and the Classical Limit

The width formula explains why electrons are quantum objects and dust grains are not, and the phase of the closed form explains how a packet spreads: not by diffusion, but by sorting its components by speed.

#### The Spreading Time

At `t = τ = 2mσ₀²/ħ` the width has grown by `√2`. `τ` grows with the mass, since a heavier particle has a smaller velocity spread for the same momentum spread, and with the *square* of the width, since a wider packet has a smaller momentum spread and more width to double. For an electron `ħ/m ≈ 1.16 × 10⁻⁴ m²/s`, so `τ` is about 17 seconds times the square of `σ₀` in millimetres.

**Example 2.18** (Spreading times in SI units). The program evaluates `τ` for an electron localized to 0.1 nm (an atom's size) and to 1 μm, and for a C₆₀ fullerene (720 u) localized to 10 nm, and checks with `gaussian_width` in SI units that `σ(τ) = √2 σ₀`:

@@2.18@@

An electron squeezed to the size of an atom spreads in less than a femtosecond, faster than one period of visible light, so it cannot be pictured as a little ball at a point. Bound states (Chapters 4, 5, 10) escape spreading because the potential pulls the components back. A fullerene, 1.3 million times heavier than an electron, keeps a 10 nm shape for microseconds, long enough for the experiments of Arndt et al. (1999), which sent such molecules through a grating and saw interference. A macroscopic grain (Exercise 2.19) would take longer than human history.

#### The Chirp

How does a packet whose momentum distribution never changes manage to spread? Write `ψ = √ρ e^{iS/ħ}`. The phase gradient is a momentum (Section 2.1.2), so `v(x, t) = (1/m)∂S/∂x` is a local velocity field. For the spreading Gaussian, the imaginary part of `1/(4σ₀s_t)` gives (`ħ = m = 1`)

    v(x, t) = ħk₀/m + (x − ⟨x⟩) σ̇/σ,    σ̇/σ = t/(4σ₀⁴ + t²).

The front runs faster than the centre, the back slower, like runners who start together at different speeds and end up sorted with the fastest in front. A wave whose local wave number changes linearly along it is *chirped*, after the rising pitch of a bird's call. The factor `σ̇/σ` is the relative expansion rate of a uniformly expanding cloud, and at late times it tends to `1/t`: every part has travelled from the origin at its own constant velocity, `v = x/t`.

**Example 2.19** (The chirp: fast components run ahead). At `t = 10` the program reads the local wave number `∂S/∂x` off the closed form at the centre and one width on either side, and across the packet from the unwrapped phase of the FFT result:

@@2.19@@

One width behind the centre the local momentum is 1.51; one width ahead, 2.49. The mean is still `k₀ = 2`, and the spread of 0.49 across one width is the momentum spread `Δk = 0.5` laid out in space. At late times the momentum distribution is mapped onto position, as a prism spreads white light into a spectrum. The notebook's plot of `Re ψ` at `t = 10` shows the wavelength shortening from back to front.

#### A Real Packet Spreads in Place

Set `k₀ = 0`. Then `ψ` is real, and for any real `ψ`, `ψ̃(−k) = ψ̃(k)*`, so the momentum distribution is symmetric: as many components move left as right. The packet cannot go anywhere, but it can spread, its left-moving part going left and its right-moving part going right.

**Example 2.20** (A real packet spreads in place). The program evolves the real Gaussian to `t = 5` and reports its moments, mean momentum, the symmetry of its momentum distribution, and the probability current `j` (defined in Section 2.4.1; here it is enough that `j` measures the flow of probability, positive to the right):

@@2.20@@

The centre stays at zero and the width grows exactly as for the moving packet: spreading does not depend on `k₀`. At `t = 0` the current vanishes everywhere, because a real `ψ` has no phase gradient. By `t = 5` the packet has a chirp, the right half flows right and the left half left, and the local current reaches 0.0417, yet the total is zero. To move a packet, the complex factor `e^{ik₀x}` is required.

#### Exercises

**Exercise 2.19.** How long does a Gaussian packet take to double its width? Evaluate for an electron with `σ₀ = 1 nm` and for a 1 μg grain with `σ₀ = 1 μm`.

<details><summary>Answer</summary>

`σ(t) = 2σ₀` when `1 + (t/τ)² = 4`, at `t = √3 τ = 2√3 mσ₀²/ħ`. Electron: 29.9 fs. The grain: `2√3 × 10⁻⁹ kg × 10⁻¹² m² / 1.0546 × 10⁻³⁴ J s = 3.3 × 10¹³ s`, about `1.04 × 10⁶` years. Quantum spreading of everyday objects is real but irrelevant; collisions with air molecules and thermal photons dominate by enormous factors.

</details>

**Exercise 2.20.** An electron is to be detected 1 μs after it is prepared, and its position then should be as sharply predictable as possible. What initial width should be prepared, and what width results? (Minimize `σ(t)² = σ₀² + (ħt/(2mσ₀))²` over `σ₀`.)

<details><summary>Answer</summary>

The minimum is at `σ₀² = ħt/(2m)`, that is `τ = t`, where `σ(t)² = ħt/m`. Numerically `σ₀ = 7.608 μm` and `σ(t) = √2 σ₀ = 10.760 μm`. A narrower start spreads faster and a wider one starts too wide. This trade-off limits how well the future position of any free mass can be predicted.

</details>

**Exercise 2.21.** Take as initial state `free_gaussian_exact` at `t = −5` (with `σ₀ = 1`, `k₀ = 2`). Predict its width now and after free evolution for a time 5. What does its phase look like?

<details><summary>Answer</summary>

Its width is `σ(5) = √7.25 = 2.692582`, and after a time 5 it reaches the minimum `σ₀ = 1.000000` (the program checks both). Its chirp has the opposite sign: the back has the larger local wave number, so the fast back catches up with the slow front, and the packet focuses before spreading again. Spreading is reversible (Example 2.9); this is a spreading packet run backward.

</details>

