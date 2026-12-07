# Chapter 7 — The WKB Approximation and Semiclassical Physics

Most potentials have no exact solution. The quartic well `x⁴`, the Coulomb barrier that holds an alpha particle inside a nucleus, the double well of the ammonia molecule: none of them yields to the ladder operators or power series that solved the oscillator and hydrogen in a first course. Numerical diagonalization gives their levels to any accuracy, but it gives numbers, not understanding. It cannot say why a half-life depends exponentially on the inverse square root of the decay energy, or why the levels of `x⁴` grow like `n^{4/3}`. The WKB approximation, named after Wentzel, Kramers and Brillouin (1926), answers questions of that kind. It builds the wave function from classical mechanics: the local momentum `p(x) = √(2m(E − V(x)))` sets the local wavelength, the time a classical particle spends near `x` sets the amplitude, and quantization becomes a condition on the area of the classical orbit in phase space.

The method is an expansion in `ħ`, or equivalently in the ratio of the de Broglie wavelength to the length over which the potential changes. Think of a wave travelling down a slowly tapering waveguide. If the guide narrows gently, the wave adjusts its wavelength to the local width and hardly reflects at all. Only where the guide changes abruptly, on the scale of one wavelength, does the simple picture fail. WKB is exactly this picture for matter waves, and its weak spots are the places where the "guide" closes off: the classical turning points, where `p = 0` and the local wavelength is infinite. Most of the chapter is about what happens there. An exact local solution, the Airy function, bridges each turning point and fixes a phase of `π/4` that turns the old quantum condition of Bohr and Sommerfeld into the correct `∮p dx = 2πħ(n + ½)`.

After this chapter you will be able to write down the WKB wave function in allowed and forbidden regions and judge where it holds; connect the two through a turning point; quantize a one-dimensional well with the correct Maslov index for smooth turning points and hard walls; recognize the potentials for which the rule is exact (the oscillator, Morse, and hydrogen with Langer's correction); estimate tunnelling rates through a barrier and apply them to alpha decay; and compute tunnelling splittings in a double well, knowing which of the competing formulas to trust. Every result is checked against an exact answer, so the chapter measures how good semiclassics is, not just what it predicts: the 18% error of the quartic ground state, the `(n + ½)⁻²` decay of that error, and the factor `√(e/π)` by which the textbook double-well formula misses even for very deep barriers.

The first course met WKB briefly, as the tunnelling exponent `exp(−2∫κ dx)` of the quantum mechanics book, §6.4.2, applied there to a smooth barrier and to Gamow's model of alpha decay. This chapter derives the full approximation, including the amplitude and the connection formulas that the first course left to "a second course". The double-well splitting at the end reappears in Chapter 8, where the instanton is a classical path in imaginary time inside the path integral. The units are `ħ = m = 1` in the model problems, atomic units for hydrogen, MeV and fm for nuclei, and SI wherever a physical constant appears. The course module `aqm.py` provides the semiclassical tools (`wkb_action`, `turning_points`, `bohr_sommerfeld_energies`, `grid_energies`, `double_well_splitting_wkb`, `double_well_splitting_instanton`, `gamow_exponent`), and the book's program `book/examples/ch07.py` checks every number quoted below. The notebook `notebooks/ch07-wkb.ipynb` draws the figures described in words here.

## 7.1 The Semiclassical Wave Function

The first sub chapter derives the WKB wave function as the first two terms of an expansion of the phase in powers of `ħ`, interprets each term physically, and then asks the question every approximation must answer: where does it hold? The answer is a single dimensionless number, the rate of change of the local wavelength.

### 7.1.1 The Phase Expansion

A plane wave `e^{ipx/ħ}` solves the Schrödinger equation exactly when the potential is constant. When the potential varies slowly, the natural guess is a wave whose momentum varies with position. This section turns the guess into a systematic expansion.

#### The Phase Ansatz

Write the stationary Schrödinger equation in one dimension as

    ψ″ + (p(x)²/ħ²) ψ = 0,    p(x)² = 2m(E − V(x)).

Where `E > V` the particle is classically allowed and `p` is real. Where `E < V` it is classically forbidden and `p` is imaginary. Every solution can be written as `ψ = e^{iS(x)/ħ}` with a complex function `S`, because the exponential of a complex function can take any nonzero complex value. Substituting, `ψ′ = (iS′/ħ)ψ` and `ψ″ = [(iS′/ħ)² + iS″/ħ]ψ`, so the Schrödinger equation becomes an exact, nonlinear, first-order equation for `S′`:

    S′² − iħ S″ = p(x)².

Nothing has been approximated yet. The point of the rewriting is that `ħ` now appears explicitly, multiplying a single term. If `ħ` were zero, the equation would be `S′² = p²`, which is the Hamilton–Jacobi equation of classical mechanics: `S` is the classical action, and its gradient is the momentum. Quantum mechanics enters through the term `−iħS″`, which is small when `S′` changes slowly. The WKB approximation expands `S` in powers of `ħ`,

    S = S₀ + ħS₁ + ħ²S₂ + …,

and keeps the first two terms. This is the same strategy as geometrical optics, where the eikonal (the phase of a light wave) obeys a ray equation when the wavelength is short compared with the scale on which the refractive index changes. Here the refractive index is `p(x)`, and the rays are classical trajectories.

How good is the result? A clean way to find out is to substitute the approximate wave function back into the equation and measure what is left over. For `ψ = p^{−1/2} e^{(i/ħ)∫p dx}` (the form derived in the next topic), a direct differentiation gives

    ψ″ = [−p²/ħ² + (3/4)(p′/p)² − p″/(2p)] ψ.

The first term is what the equation needs. The other two are the residual. Relative to `p²/ħ²` it is

    ε(x) = ½ ƛ ƛ″ − ¼ ƛ′²,    ƛ(x) = ħ/p(x),

where `ƛ` is the local reduced wavelength (the wavelength divided by `2π`). The residual involves only derivatives of `ƛ`: when the wavelength is constant the approximation is exact, and when it changes slowly the error is small.

**Example 7.1** (How well the WKB form solves a ramp). Take the linear potential `V = x` with `E = 0` (`ħ = m = F = 1`), so the allowed region is `x < 0` and `p = √(−2x)`. Then `ƛ = (−2x)^{−1/2}`, `ƛ′ = (−2x)^{−3/2}`, `ƛ″ = 3(−2x)^{−5/2}`, and the residual is `ε = (3/2 − 1/4)(2|x|)^{−3} = 5/(32|x|³)`. The program builds the complex WKB function `p^{−1/2} exp(−i(−2x)^{3/2}/3)` and differentiates it twice by finite differences, independently of the formula:

```text
@@7.1@@
```

The numerical residual matches `5/(32|x|³)` at every point. On this ramp `ε = (5/4)(dƛ/dx)²` exactly, so the last column, the rate of change of the wavelength, controls the error. At `x = −4`, four units from the turning point, the WKB function solves the equation to 0.24%. At `x = −½` the residual exceeds 1, and the "approximation" is no longer one. The turning point at `x = 0` is where `ε` diverges.

#### Order by Order: S₀ and S₁

Collect powers of `ħ` in `S′² − iħS″ = p²`. At order `ħ⁰`,

    S₀′² = p²,    so    S₀ = ±∫p dx.

At order `ħ¹`, `2S₀′S₁′ − iS₀″ = 0`, so `S₁′ = iS₀″/(2S₀′) = (i/2)(p′/p)`, which integrates to

    S₁ = (i/2) ln p.

Then `e^{iS/ħ} = e^{iS₀/ħ} e^{iS₁} = p^{−1/2} e^{±(i/ħ)∫p dx}`, and the general WKB solution is a combination of the two signs:

    ψ(x) ≈ C₊ p^{−1/2} e^{(i/ħ)∫p dx} + C₋ p^{−1/2} e^{−(i/ħ)∫p dx}.

The two terms have distinct physical meanings. The phase `(1/ħ)∫p dx` accumulates one radian per reduced wavelength: it counts the wiggles of the wave. The amplitude `p^{−1/2}` makes `|ψ|² ∝ 1/p`, and `1/p = 1/(mv)` is proportional to the time `dx/v` a classical particle spends in the interval `dx`. A particle slows down as it climbs toward a turning point, lingers there, and races through the bottom of the well; the WKB density, averaged over the fast wiggles, reproduces exactly that classical probability. The amplitude is not an arbitrary choice either. The probability current of a single exponential is `j = (ħ/m) Im(ψ*ψ′) = |C₊|²/m`, independent of `x`: the factor `p^{−1/2}` is precisely what makes the current constant, as it must be in a stationary state (Exercise 7.1). A wave that slows down must pile up, like cars at a narrowing of a motorway, so that the flow is the same everywhere.

The comparison with the first course is worth making explicit. The quantum mechanics book, §5.2.1, compared `|ψ₄₀|²` of the oscillator with the classical density `1/(π√(A² − x²))` and found that the local average of the quantum density follows the classical one. WKB explains why: for large `n`, `|ψ|²` *is* the classical density times a rapidly oscillating `cos²` whose average is ½.

**Example 7.2** (The amplitude as time spent). For `V = x⁴` the fraction of time a classical particle spends in the central half `|x| < b/2` of its orbit (`b` the turning point) does not depend on the energy, because the potential is a power law: with `x = b sin φ`, `dx/p ∝ dφ/√(1 + sin²φ)`, and the fraction is a ratio of two fixed integrals. The program computes it, and the quantum probabilities of the same region from finite-difference eigenstates on 4000 points of `[−4, 4]`:

```text
@@7.2@@
```

The classical fraction is 0.38383, a little above the oscillator's `1/3` of the quantum mechanics book, Example 5.10, because the walls of `x⁴` are steeper and the particle spends less time turning around. The ground state (0.583) piles its probability into the middle, the opposite of classical behaviour. At `n = 10` the quantum fraction is within 0.002 of the classical one and at `n = 20` within 0.01: it oscillates about the classical value as nodes move in and out of the region, with a swing that shrinks as the nodes crowd together. The last column is the probability outside the classical region, which no classical particle visits. It shrinks with `n`, but slowly. The evanescent tail extends about one Airy length `ℓ` beyond `b` (Section 7.2.1), and for `x⁴` the density at `b` turns out to be the same for every level (Example 7.17), so the leakage scales like `ℓ ∝ 1/b`: from `n = 10` to `n = 20` it falls by 1.2493, against `b₂₀/b₁₀ = 1.2498`.

#### Forbidden Regions

In a forbidden region `p = i|p|`, and the two exponentials become real:

    ψ(x) ≈ D₊ |p|^{−1/2} e^{(1/ħ)∫|p| dx} + D₋ |p|^{−1/2} e^{−(1/ħ)∫|p| dx}.

One grows and one decays. For a bound state outside the outermost turning point only the decaying branch is allowed, since the growing one cannot be normalized. Writing `κ = |p|/ħ`, the decaying solution is `κ^{−1/2} exp(−∫κ dx)`, the full form of the tunnelling exponent of the quantum mechanics book, §6.4.2, which had derived the exponential alone. The prefactor `κ^{−1/2}` is the forbidden-region counterpart of the classical amplitude, and it matters, as the next example shows.

**Example 7.3** (The oscillator's tail). The oscillator ground state `ψ₀ = π^{−1/4} e^{−x²/2}` has `E = ½`, a turning point at `x = 1`, and `κ = √(x² − 1)` beyond it. The integral is elementary, `∫₁ˣ √(t² − 1) dt = ½[x√(x² − 1) − arccosh x]`. The program compares the exact ratio `ψ(x)/ψ(3)` with the WKB ratio and with the bare exponential that omits `κ^{−1/2}`:

```text
@@7.3@@
```

Over a range in which the wave function falls by six orders of magnitude, WKB stays within 2% of the exact tail, while the bare exponential is off by 42% at `x = 6`. The bare exponential misses exactly the factor `(κ(6)/κ(3))^{1/2} = (35/8)^{1/4}`. The ground state is the worst case for WKB inside the well, yet its tail is described well, because far from the turning point the wavelength-change criterion is easily satisfied: `κ` grows steadily and its relative change over one decay length `1/κ` shrinks like `x⁻²`.

#### Exercises

**Exercise 7.1.** Show that the current of `ψ = C p^{−1/2} e^{(i/ħ)∫p dx}` is `j = |C|²/m`, independent of `x`, and explain why a different power of `p` in the amplitude would violate the continuity equation.

<details><summary>Answer</summary>

`ψ′ = [ip/ħ − p′/(2p)]ψ`, so `ψ*ψ′ = |ψ|²[ip/ħ − p′/(2p)]` and `Im(ψ*ψ′) = |ψ|² p/ħ = |C|² p^{−1} p/ħ = |C|²/ħ`. Hence `j = (ħ/m)Im(ψ*ψ′) = |C|²/m`. With an amplitude `p^{−α}` the current would be `|C|² p^{1−2α}/m`, which varies with `x` unless `α = ½`. In a stationary state `∂|ψ|²/∂t = 0`, so the continuity equation demands `dj/dx = 0`: the order-`ħ` equation for `S₁` is current conservation in disguise.

</details>

**Exercise 7.2.** Evaluate the WKB residual `ε = (3/4)p′²/p⁴ − p″/(2p³)` at the centre of the oscillator well `V = x²/2` for the energy `E = n + ½`. How large is it for `n = 10`?

<details><summary>Answer</summary>

At `x = 0`, `p = √(2E − x²)` has `p′ = 0` and `p″ = −1/√(2E)`. So `ε(0) = −p″/(2p³) = 1/(2(2E)²) = 1/(8E²)`. For `n = 10`, `E = 10.5` and `ε(0) = 0.001134`; a finite-difference evaluation in the program agrees. The residual falls like `E⁻²`, the first hint of the `(n + ½)⁻²` accuracy found in Section 7.3.1.

</details>

**Exercise 7.3.** In Example 7.3 the WKB ratio drifts slowly away from the exact one: 0.990 at `x = 4`, 0.983 at `x = 6`. Expand the WKB tail for large `x` and find the limit of the normalized ratio.

<details><summary>Answer</summary>

For large `x`, `½[x√(x² − 1) − arccosh x] = x²/2 − ¼ − ½ ln(2x) + 1/(16x²) + …` and `κ^{−1/2} = x^{−1/2}(1 + 1/(4x²) + …)`. Multiplying, `κ^{−1/2}e^{−∫κ} = √2 e^{1/4} e^{−x²/2}(1 + 3/(16x²) + …)`. The WKB tail has the exact Gaussian shape times `1 + 3/(16x²)`, so normalized at `x = 3` the ratio tends to about `1/(1 + 3/144) = 0.9796`. The program evaluates the limit exactly as 0.9779; the difference is the next term of the expansion at `x = 3`. The shape error lives near the normalization point, not far out.

</details>

### 7.1.2 When the Approximation Holds

Every approximation has a domain. For WKB the domain is set by one number, and the most instructive thing about that number is where it becomes large.

#### The Local Wavelength Criterion

The expansion in `ħ` is useful when the second term of `S′² − iħS″ = p²` is small compared with the first: `ħ|S₀″| ≪ S₀′²`, that is `ħ|p′| ≪ p²`. Since `p′ = −mV′/p`, this reads

    |dƛ/dx| = ħm|V′|/p³ ≪ 1,    ƛ = ħ/p.

In words: the reduced wavelength must change by a small fraction of itself over one reduced wavelength. Three equivalent readings help. First, the fractional change of the momentum over one wavelength is small, `ƛ|p′|/p ≪ 1`. Second, the change of the potential over one wavelength is small compared with the kinetic energy: `|V′|ƛ ≪ p²/m`. Third, in the waveguide picture, the taper is gentle on the scale of the wave. The criterion fails in two places: where `V′` is large (an abrupt step, as in the rectangular barriers of the quantum mechanics book, §6.3.1) and where `p` is small. The second failure is unavoidable, since every bound state has turning points at which `p = 0` and `|dƛ/dx|` diverges like `|x − a|^{−3/2}`.

**Example 7.4** (Where WKB fails on a ramp). For `V = Fx` with `ħ = m = F = 1`, the momentum at distance `|x|` from the turning point (at `E = 0`) is `√(2|x|)`, so `|dƛ/dx| = 1/(2|x|)^{3/2}`. Compare the distance where this reaches 1 with the natural length of the problem, `ℓ = (ħ²/(2mF))^{1/3}`, the only combination of `ħ`, `m` and `F` with the dimension of length (it reappears as the Airy length in Section 7.2.1):

```text
@@7.4@@
```

WKB fails at `|x| = ½`, which is `2^{−2/3} = 0.63` Airy lengths from the turning point. So the region in which the approximation breaks down is about one Airy length wide. Inside it a different exact solution is needed, and Section 7.2.1 supplies it. Outside it the WKB form becomes accurate rapidly, since `|dƛ/dx|` falls like `|x|^{−3/2}`.

#### The Failure Zone Shrinks

The Airy length depends on the slope of the potential at the turning point, `ℓ = (ħ²/(2m|V′(b)|))^{1/3}`. For a confining potential that steepens outward, higher levels have turning points on steeper walls, so `ℓ` shrinks, while the well widens. The fraction of the well in which WKB fails therefore falls with `n`, and this is the precise sense in which semiclassics is a large-quantum-number approximation.

**Example 7.5** (The failure zone shrinks as n grows). For `V = x⁴` the program finds, for several levels, the distance `d` from the outer turning point `b` at which `|dƛ/dx| = 4x³/(2(E − x⁴))^{3/2}` equals 1, and compares it with the Airy length and the half-width `b`:

```text
@@7.5@@
```

At `n = 0` the failure zone covers a third of the half-well (`d/b = 0.32`), on each side: there is hardly any region where WKB applies. By `n = 10` it is 5% and by `n = 100` about 1%. The ratio `d/ℓ` approaches the ramp value `2^{−2/3} = 0.630` of Example 7.4, because on the scale of `ℓ` a high level sees only a straight wall. A useful mental model is a ruler of length `ℓ` laid at each end of the well: as `n` grows, the well lengthens like `E^{1/4}` and the ruler shortens, until the "bad" ends are a negligible part of the whole.

#### Exercises

**Exercise 7.4.** Show that on a linear ramp `|dƛ/dx| = ½(ℓ/d)^{3/2}`, where `d` is the distance from the turning point. At what distance is `|dƛ/dx| = 0.1`?

<details><summary>Answer</summary>

With `p = √(2mFd)`, `|dƛ/dx| = ħmF/p³ = ħmF/((2mF)^{3/2} d^{3/2}) = ħ/(2√(2mF) d^{3/2})`. On the other side, `ℓ^{3/2} = (ħ²/(2mF))^{1/2} = ħ/√(2mF)`, so `½(ℓ/d)^{3/2} = ħ/(2√(2mF) d^{3/2})`, the same thing. The derivative of the wavelength depends on `ħ`, `m` and `F` only through `ℓ`, as dimensional analysis demands. It equals 0.1 when `(ℓ/d)^{3/2} = 0.2`, i.e. `d = 5^{2/3}ℓ = 2.924ℓ`. WKB is good to about 10% in the derivative of the wavelength three Airy lengths from the turning point.

</details>

**Exercise 7.5.** For the oscillator level `n = 10` (`E = 10.5`, `ħ = m = ω = 1`), find the distance from the turning point at which `|dƛ/dx| = 1`, and compare with the linear-ramp estimate `2^{−2/3}ℓ`.

<details><summary>Answer</summary>

`|dƛ/dx| = x/(21 − x²)^{3/2}` and `b = √21 = 4.58258`. Solving `x = (21 − x²)^{3/2}` numerically gives the failure point at `b − 0.29751`. The slope at `b` is `V′(b) = b`, so `ℓ = (2b)^{−1/3}` and `2^{−2/3}ℓ = 0.30102`, only 1.2% off: at `n = 10` the oscillator's wall is effectively straight over the failure zone.

</details>

**Exercise 7.6.** WKB is called both "the limit `ħ → 0`" and "the limit of large quantum numbers". Why are these the same statement?

<details><summary>Answer</summary>

`ħ` has the dimension of action, so "`ħ` small" means small compared with the classical actions of the problem, the chief one being `∮p dx`. Bohr–Sommerfeld (Section 7.2.2) sets `∮p dx = 2πħ(n + ½)`, so the action in units of `ħ` is essentially the quantum number. Making `ħ` smaller at fixed energy and making `n` larger at fixed `ħ` both increase the number of wavelengths that fit in the well, which is what the criterion `|dƛ/dx| ≪ 1` requires.

</details>

## 7.2 Turning Points and Quantization

At a turning point the WKB wave function blows up, yet the true wave function passes through it smoothly. This sub chapter repairs the gap with an exact local solution, extracts from it the rule for continuing a WKB solution from one side of a turning point to the other, and turns that rule into the quantization condition of Bohr and Sommerfeld, now with the correct half-integer.

### 7.2.1 The Airy Bridge

Near a turning point the potential is, to a good approximation, a straight line, and the Schrödinger equation for a straight line can be solved exactly. The solution is valid only close to the turning point, the WKB solution only away from it, and the two overlap in between. That overlap is the bridge.

#### Airy's Equation at a Turning Point

Let `a` be a turning point, `V(a) = E`, with the allowed region on the left (`x < a`) and the forbidden region on the right. Expand `V ≈ E + F(x − a)` with `F = V′(a) > 0`. The Schrödinger equation becomes `ψ″ = (2mF/ħ²)(x − a)ψ`. The combination `2mF/ħ²` has dimension length⁻³, so define the length

    ℓ = (ħ²/(2mF))^{1/3}

and the dimensionless coordinate `z = (x − a)/ℓ`. Then `d²ψ/dz² = zψ`, Airy's equation, with no parameters left. Its two standard solutions are `Ai(z)`, which decays on the forbidden side, and `Bi(z)`, which grows. A bound state must decay, so near the turning point `ψ ∝ Ai((x − a)/ℓ)`.

The asymptotic forms of `Ai` for large `|z|` are

    Ai(z) ≈ e^{−ζ}/(2√π z^{1/4}),           ζ = (2/3)z^{3/2},   z → +∞,
    Ai(−z) ≈ cos(ζ − π/4)/(√π z^{1/4}),       z → +∞.

These are WKB solutions in disguise. For the linear potential `|p| = √(2mF|x − a|) = ħ|z|^{1/2}/ℓ`, so `|p|^{−1/2} ∝ |z|^{−1/4}`, and `(1/ħ)∫ₐˣ|p|dx′ = (2/3)|z|^{3/2} = ζ`. The Airy function is therefore an exact solution that turns into the WKB decaying exponential on one side and into a WKB cosine on the other. The bridge works if there is a region where both descriptions hold: far enough from `a` in units of `ℓ` that the asymptotic forms apply, yet close enough that the potential is still linear. That requires `ℓ` to be small compared with the length on which `V′` changes, which is again the semiclassical condition.

**Example 7.6** (Ai against its asymptotic forms). The program evaluates `Ai` with SciPy and compares it with the two asymptotic forms:

```text
@@7.6@@
```

At `z = ±1`, one Airy length from the turning point, the asymptotic forms are off by 7% on the forbidden side and by `0.025` (about 5%) on the allowed side. By `|z| = 6` the errors are below 1%, and on the forbidden side the relative error follows the next term of the asymptotic series, `5/(72ζ)`. Combined with Example 7.4, this fixes the scale of the problem: the WKB forms fail within about one Airy length of the turning point and are accurate beyond a few.

#### The Connection Formula and the Maslov Phase

Now match. On the forbidden side, far from `a`, the bound-state solution is `Ai(z) ≈ e^{−ζ}/(2√π z^{1/4})`; on the allowed side it is `Ai(−|z|) ≈ cos(ζ − π/4)/(√π |z|^{1/4})`. Rewriting both in terms of `p` (the common factors cancel) gives the connection formula (Langer 1937; Bender and Orszag 1978):

    (2/√p) cos((1/ħ)∫ₓᵃ p dx′ − π/4)   ↔   (1/√|p|) exp(−(1/ħ)∫ₐˣ |p| dx′).

Two features carry information. The factor 2 says that the standing wave on the allowed side has twice the amplitude of the decaying exponential on the other side; it comes from the ratio `(1/√π)/(1/(2√π))` of the two asymptotic forms. The phase `−π/4` says where the standing wave sits relative to the turning point. A standing wave is a sum of an incoming and a reflected wave, and `cos(θ − π/4) = ½[e^{i(θ−π/4)} + e^{−i(θ−π/4)}]`: the reflected wave returns with a phase lag of `π/2` relative to a wave that would simply reverse at `a`. This phase is the *Maslov phase* of a smooth turning point.

Compare a hard wall, where `ψ` must vanish. There the standing wave is `sin θ = cos(θ − π/2)`, and the reflection costs `π`. A smooth turning point costs only half of that. The physical picture: at a smooth turning point the wave leaks a little into the forbidden region before it turns, as a ball rolling up a gentle slope goes a bit further than one bouncing off a vertical wall would suggest. An apt analogy is a sea wave running up a sloping beach: it does not reflect at the waterline but in a zone around it, and the reflected wave comes back with a definite phase set by the shape of that zone. For a linear slope the zone is the Airy function, and the phase is always `π/4` per pass.

**Example 7.7** (Reading the pi/4 from the Airy function). On the allowed side, `Ai(−z)` and `Bi(−z)` oscillate a quarter period apart, like a sine and a cosine. So the angle `φ(z) = atan2(Ai(−z), Bi(−z))` is the phase of the oscillation, and `φ − ζ` measures the offset from the WKB phase `ζ`. The asymptotic forms give `φ = ζ + π/4`, the `cos(ζ − π/4) = sin(ζ + π/4)` of the connection formula:

```text
@@7.7@@
```

At the turning point itself the offset is `π/6`, since `Ai(0)/Bi(0) = 1/√3`. It rises toward `π/4 = 0.785398` as the wave moves away from the turning point, and at large `z` it follows `π/4 − 5/(48z^{3/2})`, the next term of the Airy phase. By `z = 10` the offset is within 0.004 of `π/4`. The Maslov phase is a property of the far field: it is what a WKB wave "remembers" of the turning point once it has travelled a few Airy lengths away.

#### Exercises

**Exercise 7.7.** Compute the Airy length for an electron in a uniform field of 1 V/nm, and explain why the WKB description of field emission from a metal surface needs it.

<details><summary>Answer</summary>

`F = eE = 1.602×10⁻¹⁹ C × 10⁹ V/m`, so `ℓ = (ħ²/(2m_e eE))^{1/3} = 0.3365 nm`. Near the turning point of an electron in such a field the wave function varies on a scale of a third of a nanometre, comparable with atomic spacings. The tunnelling exponent of a field-emission barrier (Exercise 7.22) is reliable only if the barrier is several `ℓ` wide. Its width `W/(eF)` falls like `1/F`, but `ℓ` only like `F^{−1/3}`: at 5 V/nm, `ℓ = 0.1968 nm` and a 4.5 eV barrier is 0.900 nm, or 4.57 Airy lengths, wide. At tens of V/nm the barrier is no wider than the turning-point region, and the WKB exponent loses its meaning.

</details>

**Exercise 7.8.** Derive the factor 2 of the connection formula from the asymptotic forms of `Ai`, keeping track of the powers of `ℓ`.

<details><summary>Answer</summary>

On both sides `|p| = ħ|z|^{1/2}/ℓ`, so `|z|^{−1/4} = (ħ/ℓ)^{1/2}|p|^{−1/2}`; the same constant multiplies both sides and cancels. Then `Ai` on the forbidden side is `(ħ/ℓ)^{1/2}(1/(2√π)) |p|^{−1/2} e^{−ζ}` and on the allowed side `(ħ/ℓ)^{1/2}(1/√π) p^{−1/2} cos(ζ − π/4)`. Dividing by the common factor `(ħ/ℓ)^{1/2}/(2√π)`, the decaying side becomes `|p|^{−1/2}e^{−ζ}` and the allowed side `2p^{−1/2}cos(ζ − π/4)`. The ratio of the two amplitudes, `(1/√π)/(1/(2√π)) = 2`, is checked in the program.

</details>

**Exercise 7.9.** The connection formula is usually stated with an arrow pointing from the decaying exponential to the cosine. Why is it unsafe to use it in the opposite direction, from a cosine with a slightly different phase to a decaying exponential?

<details><summary>Answer</summary>

A small change of the phase, `cos(θ − π/4 + δ)`, adds `−δ sin(θ − π/4)` to the cosine, and the sine connects to the *growing* solution `|p|^{−1/2}e^{+ζ}`. However small `δ` is, the growing exponential eventually dominates the decaying one deep in the forbidden region. So "this cosine connects to a decaying exponential" is true only if the phase is exactly `−π/4`, a condition that WKB, accurate only to `O(ħ)`, cannot certify. The safe direction is to impose decay on the forbidden side and deduce the cosine, which is how the quantization rule of Section 7.2.2 uses it.

</details>

### 7.2.2 The Quantization Rule

A bound state in a single well has two turning points. Each one, by the connection formula, fixes the phase of the standing wave near it. The two phases must agree in the middle, and that agreement is the quantization rule.

#### Two Cosines Must Agree

Let the turning points be `a < b`, with the allowed region between them, and write `θ(x) = (1/ħ)∫ₐˣ p dx′` and `Θ = θ(b) = (1/ħ)∫ₐᵇ p dx`. Decay to the left of `a` requires, by the connection formula mirrored about `a`,

    ψ ≈ (2C/√p) cos(θ(x) − π/4).

Decay to the right of `b` requires

    ψ ≈ (2C′/√p) cos(Θ − θ(x) − π/4) = (2C′/√p) cos(θ(x) − Θ + π/4).

Both describe the same function throughout the well, so the two cosines must be proportional for every `x`. Two cosines of the same argument `θ` are proportional only if their phases differ by a multiple of `π`: `(−π/4) − (−Θ + π/4) = Θ − π/2 = nπ`. Therefore

    ∮p dx = 2∫ₐᵇ p dx = 2πħ(n + μ),   μ = ½,   n = 0, 1, 2, …,

with `C′ = (−1)ⁿC`. This is the Bohr–Sommerfeld rule of the old quantum theory (1913–1916), with one change: the old theory had `μ = 0`. Each smooth turning point contributes `¼` to `μ`, the Maslov index, and a hard wall contributes `½`. The integer `n` also counts the nodes, since the phase `θ` advances by `π(n + ½)` across the well and the cosine passes through zero `n` times (Exercise 7.19).

**Example 7.8** (The oscillator with and without the Maslov 1/2). For `V = mω²x²/2` the orbit in phase space is an ellipse with semi-axes `√(2E/(mω²))` and `√(2mE)`, so `∮p dx = π√(2E/(mω²))√(2mE) = 2πE/ω`. The rule gives `E = ħω(n + μ)`: exact with `μ = ½`. The course function `bohr_sommerfeld_energies(potential, n_levels, x_min, x_lo, x_hi, maslov=0.5)` solves `∮p dx = 2πħ(n + μ)` numerically by root finding. The program runs it with both indices, and compares with the finite-difference levels of `grid_energies`:

```text
@@7.8@@
```

With `μ = ½` the six levels are `n + ½` to `10⁻¹²`; with `μ = 0` every level is low by exactly `ħω/2`, and the "ground state" sits at the bottom of the well with zero action. The old quantum theory had no way to see the zero-point energy. The grid levels confirm `n + ½` to `2×10⁻⁹`. That WKB, an asymptotic approximation, is exact here is not luck: for the oscillator every higher-order correction to the quantization condition vanishes (Bender and Orszag 1978).

#### Computing the Action

The numerical rule needs the action integral `(1/ħ)∫ₐᵇ p dx` many times, and the integrand has square-root zeros at both ends, `p ∝ √(b − x)`. A quadrature rule designed for smooth integrands converges slowly on such a function. The course function `wkb_action` removes the problem with a substitution:

```python
def wkb_action(potential, energy, a, b, mass=1.0, hbar=1.0, n_nodes=96, forbidden=False):
    phi, w = _gauss_legendre_rule(n_nodes)
    phi = phi * np.pi / 2
    x = 0.5 * (a + b) + 0.5 * (b - a) * np.sin(phi)
    diff = np.asarray(potential(x)) - energy
    p = np.sqrt(2 * mass * np.clip(diff if forbidden else -diff, 0.0, None))
    return float(np.sum(w * p * np.cos(phi)) * (np.pi / 2) * 0.5 * (b - a) / hbar)
```

With `x = c + w sin φ`, `φ ∈ [−π/2, π/2]`, the Jacobian `w cos φ` vanishes at the ends like `√(b − x)`, so the product `p cos φ` is smooth in `φ`: the square root of the integrand and the square root of the Jacobian combine into an analytic function. The same idea works under a barrier (`forbidden=True`). Then `bohr_sommerfeld_energies` finds the turning points with `turning_points` (Brent's method on `V(x) = E` on each side of the minimum) and solves for `E` with a second root finder.

**Example 7.9** (Why the sine substitution). For the oscillator at `E = 5/2` the loop action is `5π`. The program computes it with `wkb_action` and with plain Gauss–Legendre on `[a, b]`:

```text
@@7.9@@
```

With the substitution, 16 nodes give the action to rounding error; for the oscillator `p cos φ ∝ cos²φ`, a trigonometric polynomial. Without it, the error falls only like `n⁻³`, a factor 60 from 16 to 64 nodes, and 64 nodes still leave `3×10⁻⁵`. For the root finder, which evaluates the action dozens of times per level, that difference decides whether the levels are good to `10⁻¹²` or to `10⁻⁵`.

#### One State per Cell of Phase Space

The integral `∮p dx` is the area enclosed by the classical orbit in the phase plane `(x, p)`. The rule says that the `n`th orbit encloses area `2πħ(n + ½) = h(n + ½)`, so consecutive orbits differ by exactly `h`: each quantum state occupies one cell of area `h` in phase space. This is the one-dimensional form of the statement, used throughout statistical mechanics, that the number of states is the phase-space volume divided by `h^d`. It also gives a quick way to count states: the number of levels below `E` is the area `A(E)` divided by `2πħ`, rounded to the nearest integer.

**Example 7.10** (One state per 2 pi hbar of phase space). For `V = x⁴` the area is `A(E) = 4√2 I E^{3/4}` with a constant `I = 0.87402` derived in Section 7.3.1. The program counts the grid levels below three energies and compares with the semiclassical count `⌊A/(2π) + ½⌋`:

```text
@@7.10@@
```

The counts agree exactly, even at `E = 10`, where only four states lie below. Counting is more forgiving than computing a level: an error of 18% in the ground-state energy (Section 7.3.1) shifts the count only if a level lies within that error of the cut.

#### Exercises

**Exercise 7.10.** Show that the Bohr–Sommerfeld rule with the correct Maslov index is exact for the infinite square well of width `L`.

<details><summary>Answer</summary>

Two hard walls give `μ = ½ + ½ = 1`. With constant `p` inside, `∮p dx = 2pL = 2πħ(n + 1)`, `n = 0, 1, …`, so `p = πħ(n + 1)/L` and `E = π²ħ²(n + 1)²/(2mL²)`, the exact levels. Inside a constant potential the WKB solutions are exact plane waves, and at a hard wall the phase `π` is exact, so nothing is approximated.

</details>

**Exercise 7.11.** Differentiate `∮p dx = 2πħ(n + ½)` with respect to `n` and show that the level spacing is `ħω_cl`, where `ω_cl = 2π/T` is the classical angular frequency at that energy. Test it on the quartic level `n = 10`.

<details><summary>Answer</summary>

`d/dE ∮p dx = ∮(∂p/∂E)dx = ∮(m/p)dx = ∮dx/v = T`, the period. So `T dE/dn = 2πħ` and `dE/dn = 2πħ/T = ħω_cl`. Bohr's correspondence principle: the frequency of light emitted between neighbouring levels equals the classical orbital frequency. For `x⁴` at `n = 10` the program finds `(E₁₁ − E₉)/2 = 4.01696` from the grid and `2π/T = 4.01927` from the classical period at `E₁₀`, an agreement of 0.06%.

</details>

**Exercise 7.12.** The old quantum theory used `μ = 0`. Which principle of quantum mechanics does the resulting ground state, at rest at the bottom of the well, violate?

<details><summary>Answer</summary>

The uncertainty principle. A particle at rest at the minimum has `Δx = Δp = 0`. In phase space its "orbit" is a point of zero area, while every quantum state needs at least half a cell, `h/2`: with `μ = ½` the ground-state orbit encloses `πħ`, the minimum consistent with `ΔxΔp ≥ ħ/2`. The zero-point energy of the quantum mechanics book, §5.1.3, is this half-cell.

</details>

### 7.2.3 Hard Walls, Exact Cases and Langer's Correction

The rule has a parameter, the Maslov index, that depends on the kind of turning point. This section applies it to a hard wall, to a potential where the rule is exact, and to the radial problem of hydrogen, where the naive rule fails and a change of variables repairs it.

#### A Hard Wall: the Quantum Bouncer

A particle above a hard floor in a uniform gravitational field, `V = mgx` for `x > 0` and an impenetrable floor at `x = 0`, has one hard wall (`½`) and one smooth turning point (`¼`), so `μ = ¾`. Write the rule as `∮p dx = 2πħ(n − ¼)`, `n = 1, 2, …`. The top turning point is `b = E/(mg)`, and

    ∮p dx = 2∫₀ᵇ √(2m(E − mgx)) dx = (4/3)√(2m) E^{3/2}/(mg),

so

    E_n = (ħ²mg²/2)^{1/3} [3π(n − ¼)/2]^{2/3}.

The exact problem is the Airy equation of Section 7.2.1 with the turning point at `b`, so `ψ ∝ Ai((x − b)/ℓ)` with `ℓ = (ħ²/(2m²g))^{1/3}`, and the floor condition `Ai(−b/ℓ) = 0` places `−b/ℓ` at a zero `a_n` of `Ai`. Since `mgℓ = (ħ²mg²/2)^{1/3}`, the exact levels are `E_n = −a_n (ħ²mg²/2)^{1/3}`.

**Example 7.11** (A hard wall: the quantum bouncer). In units of `(ħ²mg²/2)^{1/3}` the program compares the Airy zeros with WKB for the correct index and for the index `½` of a well with two smooth turning points. A finite-difference solution of the bouncer confirms the Airy zeros independently:

```text
@@7.11@@
```

With `μ = ¾` the error is −0.76% for the ground state and falls to −0.03% by `n = 4`. With the wrong index the ground state is off by 24%. A semiclassical calculation with the wrong Maslov index is not slightly wrong: it misplaces every level by a fixed fraction of the spacing. The bouncer is not only a textbook problem. Ultracold neutrons above a horizontal mirror occupy exactly these states, and their quantized heights were observed by Nesvizhevsky and collaborators (2002); Exercise 7.15 works out the numbers.

#### The Morse Oscillator

The Morse potential `V = D(1 − e^{−x})²` (`ħ = m = 1`, range 1) models a chemical bond: a minimum of depth `D` at `x = 0`, a steep repulsive wall on the left and dissociation on the right. Near the minimum `V ≈ Dx²`, an oscillator with `ω = √(2D)`. With `y = e^{−x}` the action integral is elementary,

    ∮p dx = 2π[√(2D) − √(2(D − E))],

and setting it equal to `2π(n + ½)` gives

    E_n = ω(n + ½) − ω²(n + ½)²/(4D),   ω = √(2D),

which is the exact Morse spectrum. Like the oscillator, the Morse potential belongs to the short list of potentials for which the first-order rule happens to be exact. The levels crowd together toward the dissociation limit because the well widens with energy: a wider orbit needs less energy per added cell of phase space.

**Example 7.12** (Bohr-Sommerfeld is exact for the Morse oscillator). For `D = 10` the program compares `bohr_sommerfeld_energies` (with `e_max = D`, so the root finder stays below dissociation) with the formula and with the grid:

```text
@@7.12@@
```

Bohr–Sommerfeld and the formula agree to `10⁻¹⁰`, the grid to `3×10⁻⁸`. A bound level needs `E < D`, which by the formula means `n + ½ < √(2D) = 4.47`: four states, `n = 0 … 3`. The grid's fifth eigenvalue, 10.002, lies just above `D`. It is a state of the box in which the grid encloses the potential, not a bound state of the molecule.

#### The Radial Problem and Langer's Correction

For a central potential the radial function `u(r) = rR(r)` obeys a one-dimensional equation on the half-line `r > 0` with the effective potential `V(r) + ħ²l(l + 1)/(2mr²)` (the quantum mechanics book, §10.1.2). The endpoint `r = 0` is not an ordinary turning point: the centrifugal term is singular there, and for `l = 0` there is no inner turning point at all. Langer (1937) noticed that the substitution `r = eˢ`, `u = e^{s/2}w(s)` maps the half-line onto the whole line and changes the equation to

    w″ + [2mr²(E − V)/ħ² − (l + ½)²] w = 0,

an ordinary one-dimensional problem with smooth turning points. Its WKB quantization, translated back to `r`, is the radial Bohr–Sommerfeld rule with `l(l + 1)` replaced by `(l + ½)²`. For hydrogen in atomic units the radial action is a standard integral (Exercise 7.13),

    ∫ √(2E + 2/r − (l + ½)²/r²) dr = π[1/√(−2E) − (l + ½)],

and setting it equal to `π(n_r + ½)` gives `1/√(−2E) = n_r + l + 1`, so `E = −1/(2n²)` with `n = n_r + l + 1`: the exact Bohr levels, with the exact degeneracy.

**Example 7.13** (Hydrogen with and without Langer's (l + 1/2)^2). The program solves the radial rule numerically for `l = 0, 1, 2` and two values of `n_r`, with Langer's `(l + ½)²` and, for `l ≥ 1`, with the naive `l(l + 1)`:

```text
@@7.13@@
```

With Langer's replacement every level is exact to `10⁻¹⁰` hartree, including `l = 0`, where `(l + ½)²/(2r²)` creates an inner turning point that the true potential lacks. With `l(l + 1)` the same calculation gives `E = −1/(2(n_r + ½ + √(l(l + 1)))²)`, 9.2% too deep for `2p`, and it breaks the `n`-degeneracy of hydrogen. Langer's correction is a statement about where the semiclassical phase is measured from: in the variable `s = ln r` the singular endpoint disappears, and the extra `¼` in `(l + ½)² = l(l + 1) + ¼` is the price of the change of variables.

#### Exercises

**Exercise 7.13.** Derive the radial action integral `∫_{r₁}^{r₂} √(2E + 2/r − L²/r²) dr = π[1/√(−2E) − L]`, with `E < 0`, `L > 0`, and `r₁, r₂` the turning points.

<details><summary>Answer</summary>

Write the integrand as `√(−2E)√((r₂ − r)(r − r₁))/r`, since `2E r² + 2r − L² = −2|E|(r − r₁)(r₂ − r)` with `r₁ + r₂ = 1/|E|` and `r₁r₂ = L²/(2|E|)`. The standard integral `∫_{r₁}^{r₂} √((r₂ − r)(r − r₁)) dr/r = (π/2)(r₁ + r₂) − π√(r₁r₂)` (substitute `r = (r₁ + r₂)/2 + ((r₂ − r₁)/2) cos t`, or use contour integration around the cut) gives `√(2|E|)[π/(2|E|) − π L/√(2|E|)] = π[1/√(−2E) − L]`. With `L = l + ½` and the rule `= π(n_r + ½)` this gives the exact Bohr levels.

</details>

**Exercise 7.14.** How many bound states does the Morse potential with `D = 50` have (`ħ = m = 1`, range 1)?

<details><summary>Answer</summary>

Bound levels need `n + ½ < √(2D) = 10`, so `n ≤ 9`: ten states. The program confirms that the grid has exactly ten eigenvalues below `D = 50`. In general the number of bound states is the integer part of `√(2mD)a/ħ + ½`, with `a` the range: the area of the phase-space region inside the well at the dissociation energy, counted in cells of `h`.

</details>

**Exercise 7.15.** Ultracold neutrons bounce on a horizontal mirror in Earth's gravity. Find the energy unit `(ħ²mg²/2)^{1/3}`, the ground-state energy, and the classical height `E₁/(mg)` of the ground state.

<details><summary>Answer</summary>

With `m = m_n` and `g = 9.80665 m/s²`, the energy unit is `0.6016 peV` (`1 peV = 10⁻¹² eV`) and the length unit `ℓ = 5.869 µm`. The ground state, `−a₁ = 2.3381` units, has `E₁ = 1.4067 peV` and a classical turning height of `13.72 µm`. The WKB value is 0.76% lower. Heights of this size are what the 2002 experiment resolved: neutrons flew through a narrow gap between the mirror and an absorber above it, and almost none got through when the gap was below about 15 µm, the size of the ground state.

</details>

## 7.3 How Accurate Is Semiclassics?

The oscillator and Morse potentials flatter WKB, because for them the rule is exact. A fair test needs a potential where it is not. The quartic oscillator `H = p²/2 + x⁴` (`ħ = m = 1`) is the standard choice: it has no closed-form spectrum, its exact levels are easy to compute, and its WKB levels have a closed form. This sub chapter measures the error of the levels and then of the wave function itself.

### 7.3.1 The Quartic Oscillator

The quartic well was the referee of the quantum mechanics book, §11.2, where perturbation theory in `λx⁴` diverged. Semiclassics approaches the same problem from the opposite end, the highly excited states, and it turns out to be accurate exactly where perturbation theory is hopeless.

#### A Closed Form by Scaling

At energy `E` the turning points are `±b` with `b = E^{1/4}`. Substitute `x = bu`:

    ∮p dx = 2∫_{−b}^{b} √(2(E − x⁴)) dx = 4√(2E) b ∫₀¹ √(1 − u⁴) du = 4√2 I E^{3/4},

with the pure number `I = ∫₀¹√(1 − u⁴)du`. A Beta-function integral gives `I = Γ(¼)²/(6√(2π)) = 0.87402` (Exercise 7.16). Setting the action to `2π(n + ½)`,

    E_n^{WKB} = [π(n + ½)/(2√2 I)]^{4/3} = c(n + ½)^{4/3},   c = 1.37651.

The power `4/3` follows from scaling alone. For `V = |x|^k` the action at energy `E` scales as `E^{1/2 + 1/k}`, so the levels grow as `(n + ½)^{2k/(k+2)}`: linearly for the oscillator (`k = 2`), as `n^{4/3}` for `x⁴`, and as `n²` for the infinite well (`k → ∞`). A steeper well holds its levels further apart because it widens more slowly with energy, so each new cell of phase space costs more energy.

**Example 7.14** (The quartic well in closed form). The program evaluates `I` from the Gamma functions and by direct quadrature, and compares the numerical Bohr–Sommerfeld levels of `bohr_sommerfeld_energies` with the closed form for `n = 0 … 20`:

```text
@@7.14@@
```

The two routes to `I` agree to ten digits, and the numerical rule reproduces the closed form to `10⁻¹¹` for all 21 levels. The numerical machinery is therefore not a source of error in what follows: every difference from the exact levels below is the error of the semiclassical approximation itself.

#### Against the Exact Levels

The exact levels come from `grid_energies(potential, length, n_points, k)`, which diagonalizes the finite-difference Hamiltonian on two grids, with `n` and `2n + 1` points, and Richardson-extrapolates to remove the `O(h²)` error (the computational-physics book, §11.1, builds the same matrix). For the ground state the result can be checked against a known value: the scaling `x = 2^{−1/6}y` turns `−½d²/dx² + x⁴` into `2^{−2/3}(−d²/dy² + y⁴)`, whose ground state is `2^{−2/3} × 1.0603620905`.

**Example 7.15** (Bohr-Sommerfeld against the exact quartic levels). The program compares the two sets of levels and scales the relative error by `(n + ½)²`:

```text
@@7.15@@
```

The ground state is 18.2% low. The error then collapses: 1.3% at `n = 1`, 0.1% at `n = 5`, `8×10⁻⁵` at `n = 20`. The last column settles at about −0.035, so the relative error falls like `(n + ½)⁻²`, the square of the inverse quantum number. This is the signature of an expansion in `ħ²`: the first correction to the WKB quantization condition is of relative order `ħ²`, and `ħ` enters only through `n + ½`. The last line compares methods for the ground state. A one-parameter Gaussian trial function (the quantum mechanics book, §11.4.1) is within 2.0%, an upper bound as the variational principle guarantees; WKB is nine times worse. The two methods are complementary: the variational method is best for the ground state and gets harder for each excited state, while WKB is worst for the ground state and gets better with every level.

| Method | Ground state of `p²/2 + x⁴` | Error | Improves for |
|---|---|---|---|
| Bohr–Sommerfeld, `μ = ½` | 0.546267 | −18.2% | high `n`, like `(n + ½)⁻²` |
| Gaussian variational | 0.681420 | +2.0% | more trial parameters |
| Perturbation theory in `λx⁴` | diverges | — | never (zero radius of convergence) |
| Finite differences + Richardson | 0.667986 | `<10⁻⁸` | finer grids |

#### Exercises

**Exercise 7.16.** Show that `I = ∫₀¹√(1 − u⁴)du = Γ(¼)²/(6√(2π))`.

<details><summary>Answer</summary>

Substitute `t = u⁴`, `du = ¼t^{−3/4}dt`: `I = ¼∫₀¹ t^{−3/4}(1 − t)^{1/2}dt = ¼B(¼, 3/2) = Γ(¼)Γ(3/2)/(4Γ(7/4))`. Use `Γ(3/2) = √π/2`, `Γ(7/4) = ¾Γ(¾)`, and the reflection formula `Γ(¼)Γ(¾) = π/sin(π/4) = π√2`, so `1/Γ(¾) = Γ(¼)/(π√2)`. Then `I = Γ(¼)(√π/2)Γ(¼)/(3π√2) = Γ(¼)²/(6√(2π)) = 0.8740191848`, which the program checks against quadrature to `10⁻¹²`.

</details>

**Exercise 7.17.** Repeat the analysis for `V = x⁶`. With what power of `n + ½` do the WKB levels grow? Does the relative error still fall like `(n + ½)⁻²`, and how large is it at `n = 0`?

<details><summary>Answer</summary>

With `k = 6`, `2k/(k + 2) = 3/2`; the program's numerical Bohr–Sommerfeld levels follow `(n + ½)^{3/2}` to ten digits. The relative error times `(n + ½)²` is −0.0860 at `n = 10` and −0.0861 at `n = 20`, so the `(n + ½)⁻²` law holds with a coefficient about 2.4 times larger than for `x⁴`. The ground state is 30.0% low. A steeper well has more sharply bending walls, the turning-point regions occupy more of the low states, and the error grows; the hard-wall limit `k → ∞` changes the Maslov index itself from `½` to `1`.

</details>

**Exercise 7.18.** Using Example 7.15, estimate how high in the quartic spectrum one must go for the WKB level to be accurate to `10⁻⁶`.

<details><summary>Answer</summary>

`|rel. error| ≈ 0.0354/(n + ½)² = 10⁻⁶` gives `n + ½ = √(0.0354×10⁶) = 188.0`, so `n ≥ 188`. At that height the semiclassical formula, one line of arithmetic, rivals a careful numerical diagonalization, which would need a grid that resolves 188 nodes.

</details>

### 7.3.2 The Wave Function Against the Exact One

An energy is a single number, and errors in it can hide compensating errors in the wave function. This section compares the WKB wave function itself with the exact one: inside the well, where it should be good, and at the turning points, where it diverges and the Airy function takes over.

#### Nodes Inside the Well

Inside the well the normalized WKB state is

    ψ(x) ≈ √(2/T½) p^{−1/2} cos(θ(x) − π/4),    T½ = ∫ₐᵇ dx/p,

where the normalization uses the average `½` of `cos²` and `T½` is half the classical period (in units `m = 1`). The nodes sit where `θ(x) − π/4 = π/2 + kπ`, that is where the accumulated phase `∫ₐˣp dx/ħ` reaches `3π/4 + kπ`, `k = 0, 1, …, n − 1`. Each node is therefore located by the classical action alone.

**Example 7.16** (The nodes of the n = 10 state). The program finds the ten nodes of the exact `ψ₁₀` of `x⁴` by locating sign changes of the finite-difference eigenvector, and the WKB nodes by solving `wkb_action(V, E, a, x) = 3π/4 + kπ` for `x` at the Bohr–Sommerfeld energy. The positive half is listed:

```text
@@7.16@@
```

Near the centre the WKB nodes are right to `3×10⁻⁵`, a hundredth of a percent of the well width. The error grows steadily toward the wall, to `0.0038` at the last node, which lies only `0.526`, or 2.50 Airy lengths, inside the turning point. The pattern is the one Example 7.5 predicts: WKB is an excellent description of the wave function except within a few Airy lengths of the turning points.

#### The Airy Patch at the Turning Point

At `x = b` the WKB density `2/(T½p)·cos²(…)` is infinite, while the exact density is finite. The Airy function gives the correct value. Near `b` the WKB state must match `ψ = A·Ai((x − b)/ℓ)` with `ℓ = (ħ²/(2m V′(b)))^{1/3}`. Using `p^{−1/2} = (ħ/ℓ)^{−1/2}|z|^{−1/4}` (Exercise 7.8) and the allowed-side asymptotic form `Ai(−|z|) ≈ |z|^{−1/4}cos(ζ − π/4)/√π`, the matching fixes `A² = 2πℓ/T½` (with `ħ = m = 1`), and so

    |ψ(b)|² ≈ 2πℓ Ai(0)²/T½,    Ai(0) = 1/(3^{2/3}Γ(⅔)) = 0.35503.

The density at the turning point is set by two lengths and a time: the Airy length, which measures how sharply the wall turns the particle around, and the half-period, which measures how much time it spends elsewhere.

**Example 7.17** (The density at the turning point). The program evaluates the Airy patch for several levels of `x⁴` and reads the exact density at `b` from the finite-difference eigenvector:

```text
@@7.17@@
```

The Airy patch gives the same value, 0.21357, for every level. That is a property of `x⁴`: the Airy length `ℓ = (8b³)^{−1/3} = 1/(2b)` and the half-period `T½ ∝ b/√E ∝ 1/b` shrink in proportion, so their ratio is constant. The exact density at the turning point converges to it: within 0.15% at `n = 10` and 0.06% at `n = 20`. Even the ground state is only 8.6% off, better than its energy. The Airy function is the right local description at every level; what fails for the ground state is the far side of the bridge, since the two Airy regions of a ground state overlap and there is no room for a WKB region between them.

#### Exercises

**Exercise 7.19.** Show from the quantization rule that the WKB wave function of level `n` has exactly `n` nodes between the turning points.

<details><summary>Answer</summary>

The nodes satisfy `θ = 3π/4 + kπ` with `0 < θ < Θ = π(n + ½)`. The condition `3π/4 + kπ < π(n + ½)` means `k < n − ¼`, so `k = 0, 1, …, n − 1`: exactly `n` nodes. This is the semiclassical form of the oscillation theorem (the `n`th state has `n` nodes). The quarter-phases at the two turning points are what make the count come out exactly: with `μ = 0` the nodes would sit differently and the endpoints would be nodes themselves.

</details>

**Exercise 7.20.** The WKB form fails near `b` and the Airy form fails far from it. Langer's *uniform approximation* covers both:

    ψ(x) ∝ (w(x)/p(x)²)^{1/4} Ai(−w(x)),   w(x) = [(3/2ħ)∫ₓᵇ p dx′]^{2/3}.

Show that it reduces to the WKB cosine far inside the well and to `Ai((x − b)/ℓ)` near `b`.

<details><summary>Answer</summary>

By construction `(2/3)w^{3/2} = ζ ≡ (1/ħ)∫ₓᵇp dx′`. Far from `b`, `w` is large and `Ai(−w) ≈ w^{−1/4}cos(ζ − π/4)/√π`, so `(w/p²)^{1/4}Ai(−w) ≈ p^{−1/2}cos(ζ − π/4)/√π`: the WKB cosine, phase included. Near `b`, `p² ≈ 2mF(b − x)` and `ζ ≈ (2/3)((b − x)/ℓ)^{3/2}`, so `w = (b − x)/ℓ` and `w/p² = 1/(2mFℓ)`, a constant: the function becomes `Ai((x − b)/ℓ)` up to normalization. The uniform approximation is accurate throughout the allowed region and through the turning point, and it is the starting point of modern semiclassical methods.

</details>

## 7.4 Tunnelling

Under a barrier the WKB solutions are real exponentials, and the connection formulas tell how much of the decaying one survives to the far side. The result is the tunnelling exponent. This sub chapter tests it against exact transmissions, applies it to alpha decay, where it explains half-lives spanning 21 orders of magnitude, and to the splitting of levels in a double well, where the prefactor matters and the textbook formula turns out to be wrong by a fixed factor.

### 7.4.1 Transmission Through a Barrier

#### The Exponent and Kemble's Parabola

Let a particle of energy `E` meet a barrier with turning points `a < b`, `V > E` between them. On the far side only a transmitted wave `p^{−1/2}e^{(i/ħ)∫p dx}` exists. Continued backward through `b` it becomes, under the barrier, the exponential that grows toward `a`, so its amplitude at `a` is larger by `e^{G}`, with

    G = (1/ħ)∫ₐᵇ √(2m(V − E)) dx.

Continued through `a` into the incident region, the large amplitude fixes the incident wave. The ratio of transmitted to incident flux is

    T ≈ e^{−2G},   valid for G ≫ 1.

(The quantum mechanics book, §6.4.2, called the whole exponent `G`; here `G` is half of it, the convention of most advanced texts.) The derivation drops the decaying exponential under the barrier, which is why it needs `G ≫ 1`, and it ignores the reflection at the edges, which is why it misses an `O(1)` prefactor. A refinement, Kemble's formula `T = 1/(1 + e^{2G})`, keeps the reflected wave; it tends to `e^{−2G}` for thick barriers and gives `T = ½` at the top of a smooth barrier.

**Example 7.18** (The inverted parabola: WKB against Kemble's exact result). For the parabolic barrier `V = V₀ − x²/2` (`ħ = m = ω = 1`) the Schrödinger equation is solvable in parabolic cylinder functions, and the exact transmission is Kemble's formula with `G = π(V₀ − E)`. The program computes `G` with `wkb_action(…, forbidden=True)` and compares:

```text
@@7.18@@
```

The quadrature reproduces `G = π(V₀ − E)` to `10⁻¹²` (Exercise 7.21). The bare exponent is 21% high at `V₀ − E = ¼` and 0.2% high at `V₀ − E = 1`, where `G = π`; the ratio is `1 + e^{−2G}`, so the error dies exponentially. At the top, where `G = 0`, WKB predicts certain transmission while the exact answer is one half: even a smooth barrier reflects a wave whose energy equals its height. In the waveguide picture, a gentle constriction passes the wave without reflection only if the wave never has to squeeze through a region where its wavelength becomes long.

#### Where the Prefactor Goes

For an abrupt barrier the situation is different. The exponent `G = κa` of a rectangular barrier is exact (the WKB exponentials are exact solutions inside a constant potential), but the edges reflect strongly, and the thick-barrier transmission carries the prefactor `16E(V₀ − E)/V₀²` (the quantum mechanics book, §6.3.1).

**Example 7.19** (The rectangular barrier: where the prefactor goes). For `V₀ = 1` and width `a = 5`:

```text
@@7.19@@
```

The bare exponent is too small by a factor of 3 to 4, while `16E(V₀ − E)/V₀² · e^{−2κa}` agrees with the exact `T` to 0.1%. The comparison with Example 7.18 sums up the rule: WKB gets the exponent right for any barrier, and the prefactor right only for a barrier that is smooth on the scale of the wavelength. For a field-emission barrier or a nuclear Coulomb barrier, where the exponent is 10 to 100, an `O(1)` prefactor is a small correction to `log T`, and the exponent alone is the physics.

#### Exercises

**Exercise 7.21.** Derive `G = π(V₀ − E)/(ħω)` for the parabolic barrier `V = V₀ − mω²x²/2`, and check it for `V₀ = 3`, `E = 2`, `ω = 2` (`ħ = m = 1`).

<details><summary>Answer</summary>

The turning points are `±x₀` with `x₀² = 2(V₀ − E)/(mω²)`. Then `G = (1/ħ)∫√(2m(V₀ − E) − m²ω²x²)dx = (mω/ħ)∫_{−x₀}^{x₀}√(x₀² − x²)dx = (mω/ħ)(πx₀²/2) = π(V₀ − E)/(ħω)`, half the area of a circle. For the numbers given, `G = π/2 = 1.570796`, which `wkb_action` reproduces.

</details>

**Exercise 7.22.** An electron at the Fermi level of a metal with work function `W = 4.5 eV` faces, in an applied field `F = 5 V/nm`, the triangular barrier `V = W − eFx`. Compute the WKB exponent, the barrier width, and the transmission. What does doubling the field do?

<details><summary>Answer</summary>

`G = (1/ħ)∫₀^{W/eF}√(2m(W − eFx))dx = 2√(2m)W^{3/2}/(3ħeF)`. The width is `W/(eF) = 0.900 nm`, `G = 6.5207` (quadrature agrees), and `T ≈ e^{−2G} = 2.169×10⁻⁶`. Since `G ∝ 1/F`, doubling the field halves `G`, and `T` rises to `e^{−G} = 1.473×10⁻³`, nearly a thousandfold. This steep dependence is Fowler and Nordheim's (1928) law of field emission, `ln T ∝ −1/F`, the principle of field-emission electron sources.

</details>

**Exercise 7.23.** Why must every barrier, however smooth, reflect half of the incident flux at `E = V_max`, while WKB predicts full transmission?

<details><summary>Answer</summary>

At `E = V_max` the two turning points merge at the top, where `p = 0`; the whole barrier region is a turning-point region, and the WKB criterion fails there. Near the top any smooth barrier is a parabola, and the exact parabolic transmission `1/(1 + e^{2G})` at `G = 0` is `½`. WKB, which drops all reflection, cannot produce it. The correct crossover from `e^{−2G}` below the top to `1` above is the Kemble form, which treats the top as an inverted-oscillator problem.

</details>

### 7.4.2 Gamow's Theory of Alpha Decay

Gamow (1928), and independently Gurney and Condon, explained alpha decay as tunnelling through the Coulomb barrier. Their explanation was one of the first triumphs of wave mechanics outside atomic physics, and it is the classic application of the WKB exponent.

#### The Coulomb Barrier Integral

An alpha particle (`Z₁ = 2`) with kinetic energy `Q` sits inside a daughter nucleus of charge `Z = Z₂` and radius `R`. Outside `R` it feels the Coulomb potential `V = Z₁Z₂e²/r`, with `e² = αħc = 1.44 MeV fm`. The outer turning point is `b = Z₁Z₂e²/Q`, typically 60 fm, far outside the nucleus. With `V − Q = Q(b/r − 1)` the exponent is

    2G = (2/ħ)∫_R^b √(2μ(V − Q)) dr = (2√(2μQ)/ħ) ∫_R^b √(b/r − 1) dr.

The substitution `r = b cos²θ` makes the integral elementary:

    2G = (2√(2μQ)/ħ) b [arccos√x − √(x(1 − x))],   x = R/b.

For `R ≪ b` the bracket tends to `π/2`, and the leading term is

    2G₀ = πb√(2μQ)/ħ = 2πZ₁Z₂e²/(ħv) = 4πZα c/v,   v = √(2Q/μ),

the ratio of the Coulomb energy scale to the alpha's speed. The course function `gamow_exponent(z1, z2, q_mev, radius_fm, mass_mev)` evaluates the closed form in MeV and fm.

**Example 7.20** (Uranium-238: the Coulomb barrier integral). For U-238 the daughter is thorium-234 (`Z = 90`), `Q = 4.270` MeV, and the radius is that of touching spheres, `R = 1.2(A_d^{1/3} + 4^{1/3})` fm. The program checks the closed form against direct Gauss–Legendre quadrature of the barrier integral with `wkb_action` in nuclear units (`ħ → ħc`, masses in MeV):

```text
@@7.20@@
```

The barrier at the nuclear surface is 27.9 MeV, more than six times the alpha's energy, and the alpha must cross 51 fm of forbidden territory. The exponent `2G = 87.975` gives a tunnelling probability of `6×10⁻³⁹` per attempt. The leading term alone, 171, overestimates the exponent by a factor of two: at `x = 0.15` the nuclear radius removes a large slice of the barrier (Exercise 7.26). The radius matters enormously, which is why the quantum mechanics book, Example 6.23, with the smaller radius `1.2A^{1/3}` fm, found an exponent of 97.4 and lifetimes `10⁴` times too long.

#### Half-Lives Across 21 Decades

Gamow's model adds a classical attempt rate: the alpha bounces inside the nucleus with speed `v` and hits the wall `v/(2R)` times per second, escaping with probability `e^{−2G}` each time. The decay rate is `(v/2R)e^{−2G}` and the half-life

    t½ = ln 2 · (2R/v) e^{2G}.

There is no fitted parameter: `R` comes from the nuclear size, `Q` and `t½` from experiment.

**Example 7.21** (Six alpha emitters and the Geiger-Nuttall law). The program applies the model to six emitters with measured `Q` values and half-lives, and checks each logarithm against the half-life computed directly in seconds:

```text
@@7.21@@
```

The measured half-lives run from 164 µs (Po-214) to `1.4×10¹⁰` years (Th-232), 21.4 decades. Gamow's model follows five of them to within half a decade, and Th-232 and U-238 almost exactly. All of the variation is in the exponent column; the attempt rate is `~10²¹` per second for every nucleus. A change of `Q` by a factor of two, from 4.1 to 7.8 MeV, moves the half-life by 21 decades, which is the exponential sensitivity that puzzled experimenters before 1928. The outlier is Po-210, whose half-life is 1.6 decades longer than the model predicts. It has exactly 126 neutrons, a closed shell. The model assumes that an alpha particle is preformed inside the nucleus with probability one; in a closed-shell nucleus forming one is harder, and the decay is correspondingly slower.

#### The Geiger–Nuttall Slope

Geiger and Nuttall found empirically in 1911 that `log t½` is nearly linear in `Z/√Q`. The leading term `2G₀ = 4πZαc/v` with `v = c√(2Q/(μc²))` explains it:

    log₁₀ t½ ≈ 2G₀/ln 10 + const = [4πα√(μc²/2)/ln 10] · Z/√Q + const.

**Example 7.22** (The Geiger-Nuttall slope). For a daughter with `Z = 84`, `A_d = 218` the program evaluates the slope from the formula, from a finite difference of the exponent with `R → 0`, and from a straight-line fit to the full model over `Q = 4 … 9` MeV:

```text
@@7.22@@
```

The leading term predicts a slope of 1.703 per unit of `Z/√(Q/MeV)`. The full model, with the radius correction, is slightly flatter, 1.629: the `√R` term (Exercise 7.26) grows more slowly with `Z/√Q` than the leading one. The Geiger–Nuttall law is the logarithm of a tunnelling probability, read off a plot.

#### Exercises

**Exercise 7.24.** Po-210 and Po-214 have the same charge. How much of the model's difference in their half-lives comes from the exponent, and how much from the prefactor `2R/v`?

<details><summary>Answer</summary>

The model's half-lives differ by 9.72 decades, of which the exponents `2G/ln 10` (26.58 and 16.94) contribute 9.65 and the prefactor, `log₁₀` of the ratio of `R/v`, only 0.08. The measured difference is larger (10.86 decades), mostly because of the closed-shell hindrance of Po-210 discussed above.

</details>

**Exercise 7.25.** How sensitive is the model to the radius? Recompute the U-238 half-life with `r₀ = 1.3` fm instead of 1.2 fm.

<details><summary>Answer</summary>

The model gives `log₁₀ t½ = 17.16` with `r₀ = 1.2` fm and `15.81` with `r₀ = 1.3` fm: an 8% larger radius shortens the half-life by 1.35 decades. Alpha-decay half-lives are therefore a sensitive measure of nuclear radii, and in Gamow's time they were one of the first.

</details>

**Exercise 7.26.** Expand the Gamow bracket for small `x = R/b` to order `x^{3/2}`, and evaluate the terms for U-238.

<details><summary>Answer</summary>

`arccos√x = π/2 − √x − x^{3/2}/6 − …` and `√(x(1 − x)) = √x − x^{3/2}/2 − …`, so the bracket is `π/2 − 2√x + x^{3/2}/3 + …`. Multiplied by `2√(2μQ)b/ħ`, the second term is `−(4/ħ)√(2μZ₁Z₂e²R)`, independent of `Q`. For U-238: `2G₀ = 170.934`, the `√R` term is `−85.187`, and two terms give 85.747, 2.5% below the closed form 87.975. The third term adds 2.175, giving 87.922, within 0.06%. Because the `√R` term does not depend on `Q`, it shifts the Geiger–Nuttall line without changing its leading slope; its dependence on `Z` is what makes the full model's slope differ.

</details>

### 7.4.3 Tunnelling Splitting in a Double Well

Two identical wells separated by a barrier have two copies of each level. Tunnelling couples them and splits each pair. The splitting is exponentially small in the barrier action, and it sets the time a particle takes to hop between wells, as in the inversion of the ammonia molecule.

#### Two Wells, Two Parities

The model is `V = (x² − a²)²/(8a²)` (`ħ = m = 1`), with minima at `±a`, curvature 1 there (`ω = 1`) and barrier height `a²/8` at `x = 0` (`double_well_potential`). Because `V` is even, the eigenstates have definite parity. The two lowest are an even and an odd combination of the states localized in each well, at energies `E₀ < E₁` split by `ΔE`. A particle started in the left well is the superposition `(ψ₀ + ψ₁)/√2`, and it oscillates to the right well and back with period `2πħ/ΔE`. This is a two-level system with the tunnelling splitting playing the role of the coupling, the Rabi problem of the quantum mechanics book, §7.4.1, without a drive.

**Example 7.23** (Two wells, two parities). For `a = 3` the program takes the two lowest finite-difference eigenstates, builds the left-localized combination, and evolves it for `π/ΔE`:

```text
@@7.23@@
```

The combination starts 99.7% in the left well and after `t = π/ΔE = 232` is 99.7% in the right one. That takes 37 classical oscillation periods: the particle "rattles" in the left well dozens of times before its amplitude has leaked across. Each extra unit of barrier action multiplies the hopping time by `e`.

#### Exact, Instanton and Textbook

Two formulas compete for `ΔE`. The textbook WKB result (Landau and Lifshitz 1977) connects the WKB solutions of the two wells through the barrier at `E = ħω/2`:

    ΔE_WKB = (ħω/π) e^{−θ},   θ = (1/ħ)∫|p| dx   between the inner turning points.

The instanton method treats tunnelling as classical motion in imaginary time, in which the particle rolls from one hilltop of `−V` to the other; Chapter 8 develops it from the path integral. For this potential it gives (Zinn-Justin 2002)

    ΔE_inst = 2ħω √(mωd²/(πħ)) e^{−S₀/ħ} [1 − 71ħ/(72S₀) + …] = (4a/√π) e^{−2a²/3} […],

with `d = 2a` the distance between the minima and `S₀ = ∫√(2mV)dx = 2a²/3` the action of the path across the barrier at zero energy. The course functions are `double_well_splitting_wkb(a)` and `double_well_splitting_instanton(a)` (the latter without the bracket).

**Example 7.24** (Exact, instanton and textbook splittings). The program compares both with the exact splitting `E₁ − E₀` from `grid_energies`:

```text
@@7.24@@
```

The splittings fall by six orders of magnitude from `a = 2` to `a = 5`, roughly as `e^{−S₀}`. At `a = 2`, `ħω/2` equals the barrier top, there is no forbidden region, and `double_well_splitting_wkb` refuses (it raises `ValueError`). The ratio exact/instanton climbs toward 1 as `S₀` grows, and at `a = 5` it is 0.938, against `1 − 71/(72S₀) = 0.941`. The textbook formula looks *better* than the instanton one from `a = 3` on, but that is a coincidence of errors, as the next example shows.

#### The Deep-Barrier Limit

A semiclassical formula should become exact as `ħ → 0`, that is as `S₀ → ∞`. The instanton formula does: its error is the explicit `71/(72S₀)`. The textbook formula does not, because its prefactor `ħω/π` comes from treating the bottom of each well semiclassically, at the level `n = 0`, where Section 7.3.1 showed WKB is least reliable. The error does not shrink with the barrier: it is fixed by the ground state of the harmonic well, which is the same at every depth (Garg 2000).

**Example 7.25** (The deep-barrier limit: sqrt(e/pi)). Both splittings underflow for deep barriers, so the program compares their logarithms:

```text
@@7.25@@
```

The ratio settles at 0.931 for `a = 40`, where `S₀ = 1067`, and tends to `√(e/π) = 0.93019`. The textbook formula is 7% too small no matter how deep the barrier: a semiclassical result that does not become exact in the semiclassical limit. At moderate depths its `√(e/π)` error partly cancels the instanton's `71/(72S₀)` correction, which is why it looked better in Example 7.24.

#### The Instanton Correction

**Example 7.26** (The instanton's first correction at a = 3). At `a = 3`, `S₀ = 6`, and the correction factor is `1 − 71/432`:

```text
@@7.26@@
```

The bare instanton result is 24% high; the first correction brings it to 3.5%, and what remains is of order `S₀⁻² = 0.03`. With its correction the instanton formula is the only one of the three whose error is controlled: it shrinks predictably as the barrier deepens.

The chapter's catalogue of failures fits in one table. Each entry is a turning point, or a low quantum number, or a prefactor where only the exponent is semiclassical:

| Situation | WKB error | Cause |
|---|---|---|
| quartic ground state | −18.2% | no room between the two Airy regions |
| oscillator with `μ = 0` | `−ħω/2` every level | Maslov phase omitted |
| bouncer with `μ = ½` | −24% at `n = 1` | hard wall treated as smooth |
| hydrogen `2p` with `l(l + 1)` | 9.2% too deep | singular endpoint at `r = 0` |
| rectangular barrier | factor 3–4 in `T` | abrupt edges reflect |
| textbook double-well splitting | factor `√(e/π)` for all depths | harmonic bottom treated semiclassically |

#### Exercises

**Exercise 7.27.** Derive `S₀ = ∫_{−a}^{a}√(2V)dx = 2a²/3` for `V = (x² − a²)²/(8a²)`.

<details><summary>Answer</summary>

Between the minima `√(2V) = (a² − x²)/(2a)`, so `S₀ = (1/(2a))∫_{−a}^{a}(a² − x²)dx = (1/(2a))(2a³ − 2a³/3) = 2a²/3`. At `a = 3`, `S₀ = 6`, which the program confirms by quadrature. This is the Euclidean action of the instanton: in imaginary time the particle moves in `−V` at zero energy, so its "momentum" is `√(2mV)` and its action is `∫√(2mV)dx`.

</details>

**Exercise 7.28.** How many classical oscillation periods does a particle take to tunnel from one well to the other for `a = 4`?

<details><summary>Answer</summary>

`ΔE = 1.8955×10⁻⁴`, so the transfer time is `π/ΔE = 1.6574×10⁴` and, with the classical period `2π`, the number of periods is `1/(2ΔE) = 2638`. Raising `a` from 3 to 4 raises `S₀` from 6 to 10.67 and the hopping time by a factor of about 70, close to `e^{4.67} = 107` corrected by the prefactor `a` and the `71/(72S₀)` factor.

</details>

**Exercise 7.29.** Explain in your own words why a formula built entirely from WKB ingredients can fail to become exact as `ħ → 0`.

<details><summary>Answer</summary>

The limit `ħ → 0` at fixed energy makes all actions large, but the textbook formula is evaluated at the fixed level `E = ħω/2`, which moves with `ħ` and stays at the bottom of the well. Near the minimum the turning points are a few oscillator lengths apart, there is no WKB region between them, and the semiclassical normalization of the well state (through the period, `ħω/π`) is wrong by an `ħ`-independent factor. The barrier part of the formula, `e^{−θ}`, is fine. The correct treatment matches the WKB barrier solution to the exact Gaussian ground state of each well, which is what the instanton calculation does implicitly; the difference is the factor `√(e/π)`.

</details>

## Further reading

- G. Wentzel, *Eine Verallgemeinerung der Quantenbedingungen für die Zwecke der Wellenmechanik*, Zeitschrift für Physik, 1926.
- H. A. Kramers, *Wellenmechanik und halbzahlige Quantisierung*, Zeitschrift für Physik, 1926.
- R. E. Langer, *On the connection formulas and the solutions of the wave equation*, Physical Review, 1937.
- G. Gamow, *Zur Quantentheorie des Atomkernes*, Zeitschrift für Physik, 1928.
- R. H. Fowler and L. Nordheim, *Electron emission in intense electric fields*, Proceedings of the Royal Society of London A, 1928.
- V. V. Nesvizhevsky et al., *Quantum states of neutrons in the Earth's gravitational field*, Nature, 2002.
- A. Garg, *Tunnel splittings for one-dimensional potential wells revisited*, American Journal of Physics, 2000.
- C. M. Bender and S. A. Orszag, *Advanced Mathematical Methods for Scientists and Engineers*, McGraw-Hill, 1978.
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic Theory*, 3rd ed., Pergamon Press, 1977.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed., Oxford University Press, 2002.
