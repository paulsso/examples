# Chapter 7 — The WKB Approximation and Semiclassical Physics

Most potentials have no exact solution. The quartic well `x⁴`, the Coulomb barrier that holds an alpha particle inside a nucleus, the double well of the ammonia molecule: none yields to the ladder operators or power series that solved the oscillator and hydrogen. A computer gives their levels to any accuracy, but it gives numbers, not reasons. It cannot say why a half-life depends exponentially on `1/√Q`, or why the levels of `x⁴` grow like `n^{4/3}`. The WKB approximation, after Wentzel, Kramers and Brillouin (1926), answers questions of that kind by building the wave function out of classical mechanics. The local momentum `p(x) = √(2m(E − V(x)))` sets the local wavelength, the time a classical particle spends near `x` sets the amplitude, and quantization becomes a condition on the area of the classical orbit in phase space.

The method is an expansion in `ħ`, or equivalently in the ratio of the wavelength to the length on which the potential changes. Picture a wave travelling down a slowly tapering waveguide. If the guide narrows gently, the wave adjusts its wavelength to the local width and hardly reflects; only where the guide changes abruptly, on the scale of one wavelength, does the simple picture fail. WKB is this picture for matter waves. Its weak spots are the classical turning points, where `p = 0` and the local wavelength is infinite, and most of the chapter is about them. An exact local solution, the Airy function, bridges each turning point and fixes a phase of `π/4` that turns the old quantum condition of Bohr and Sommerfeld into the correct `∮p dx = 2πħ(n + ½)`.

After this chapter you will be able to write down the WKB wave function and judge where it holds; carry it through a turning point; quantize a well with the correct Maslov index for smooth turning points and hard walls; recognize the potentials for which the rule is exact; estimate tunneling rates and apply them to alpha decay; and compute double-well splittings, knowing which formula to trust. Every result is checked against an exact answer, so the chapter measures how good semiclassics is: the 18% error of the quartic ground state, the `(n + ½)⁻²` decay of that error, and the factor `√(e/π)` by which the textbook double-well formula misses even for very deep barriers.

The quantum mechanics book, §6.4.2, met WKB as the tunneling exponent `exp(−2∫κ dx)` and left the amplitude and the connection formulas to "a second course"; this is that course. The double-well splitting at the end returns in [Chapter 8](08-path-integrals.md) as an instanton, a classical path in imaginary time. Units are `ħ = m = 1` in the model problems, atomic units for hydrogen, MeV and fm for nuclei, and SI where a physical constant appears. The module `aqm.py` provides `wkb_action`, `turning_points`, `bohr_sommerfeld_energies`, `grid_energies`, `double_well_splitting_wkb`, `double_well_splitting_instanton` and `gamow_exponent`; the program `book/examples/ch07.py` checks every number below, and the notebook `notebooks/ch07-wkb.ipynb` draws the figures described here in words.

## 7.1 The Semiclassical Wave Function

This sub chapter derives the WKB wave function as the first two terms of an expansion of the phase in powers of `ħ`, interprets each term, and asks where the approximation holds. The answer is a single dimensionless number, the rate of change of the local wavelength.

### 7.1.1 The Phase Expansion

A plane wave `e^{ipx/ħ}` solves the Schrödinger equation exactly in a constant potential. When the potential varies slowly, the natural guess is a wave whose momentum varies with position. This section makes the guess systematic.

#### The Phase Ansatz

Write the stationary equation as `ψ″ + (p(x)²/ħ²)ψ = 0`, with `p² = 2m(E − V)`, real where the particle is classically allowed (`E > V`) and imaginary where it is forbidden. Any solution can be written `ψ = e^{iS(x)/ħ}` with a complex `S`. Then `ψ″ = [(iS′/ħ)² + iS″/ħ]ψ`, and the Schrödinger equation becomes an exact, first-order equation for `S′`:

    S′² − iħ S″ = p(x)².

Nothing has been approximated, but `ħ` now multiplies a single term. With `ħ = 0` the equation is `S′² = p²`, the Hamilton–Jacobi equation of classical mechanics, whose solution `S` is the classical action. Quantum mechanics enters through `−iħS″`, which is small when `S′` changes slowly. WKB expands

    S = S₀ + ħS₁ + ħ²S₂ + …

and keeps two terms. This is the strategy of geometrical optics, where the phase of a light wave obeys a ray equation when the wavelength is short compared with the scale on which the refractive index changes. Here `p(x)` plays the refractive index and the rays are classical trajectories.

To see how good the result is, substitute the approximate solution back and measure what is left. For `ψ = p^{−1/2}e^{(i/ħ)∫p dx}` (derived in the next topic), two differentiations give `ψ″ = [−p²/ħ² + (3/4)(p′/p)² − p″/(2p)]ψ`. The first term is what the equation needs; the rest is the residual, which relative to `p²/ħ²` is

    ε(x) = ½ ƛ ƛ″ − ¼ ƛ′²,    ƛ(x) = ħ/p(x),

with `ƛ` the local reduced wavelength. Only derivatives of `ƛ` appear: a constant wavelength makes the approximation exact, a slowly changing one makes it accurate.

**Example 7.1** (How well the WKB form solves a ramp). Take `V = x`, `E = 0` (`ħ = m = F = 1`), allowed for `x < 0` with `p = √(−2x)`. Then `ƛ = (2|x|)^{−1/2}`, and the formula gives `ε = 5/(32|x|³)`. The program differentiates the complex WKB function `p^{−1/2}exp(−i(−2x)^{3/2}/3)` by finite differences, independently of the formula:

```text
--- Example 7.1: How well the WKB form solves a ramp
  V = x, E = 0 (hbar = m = F = 1): residual eps = (psi'' + p^2 psi)/(p^2 psi)
     x      eps (finite differences)   5/(32|x|^3)    |d lambda-bar/dx|
    -0.5      1.250003               1.250000       1.000000
    -1.0      0.156250               0.156250       0.353553
    -2.0      0.019532               0.019531       0.125000
    -4.0      0.002442               0.002441       0.044194
```

The numerical residual matches `5/(32|x|³)` everywhere. On this ramp `ε = (5/4)(dƛ/dx)²`, so the rate of change of the wavelength (last column) controls the error. Four units from the turning point WKB solves the equation to 0.24%; at `x = −½` the residual exceeds 1 and the approximation is gone. At the turning point `ε` diverges.

#### Order by Order: S₀ and S₁

Collect powers of `ħ`. At order `ħ⁰`, `S₀′² = p²`, so `S₀ = ±∫p dx`. At order `ħ¹`, `2S₀′S₁′ − iS₀″ = 0`, so `S₁′ = (i/2)p′/p` and `S₁ = (i/2) ln p`. Hence `e^{iS/ħ} = p^{−1/2}e^{±(i/ħ)∫p dx}`, and

    ψ(x) ≈ C₊ p^{−1/2} e^{(i/ħ)∫p dx} + C₋ p^{−1/2} e^{−(i/ħ)∫p dx}.

The phase `(1/ħ)∫p dx` advances one radian per reduced wavelength: it counts the wiggles, like an odometer that ticks once per wavelength and so ticks faster where the particle moves faster. The amplitude makes `|ψ|² ∝ 1/p`, and `1/p = 1/(mv)` is proportional to the time `dx/v` a classical particle spends in `dx`. The particle slows as it climbs toward a turning point and lingers there; the WKB density, averaged over the wiggles, reproduces that classical probability. The amplitude is also what conserves probability. The current of one exponential is `j = |C₊|²/m`, independent of `x` (Exercise 7.1): a wave that slows down must grow taller, as traffic thickens where a road narrows, so that the flow stays the same.

The quantum mechanics book, §5.2.1, found that the local average of `|ψ₄₀|²` for the oscillator follows the classical density. WKB says why: at large `n`, `|ψ|²` is the classical density times a fast `cos²` whose average is ½.

**Example 7.2** (The amplitude as time spent). For `V = x⁴` the fraction of time a classical particle spends in the central half `|x| < b/2` of its orbit (`b` the turning point) is the same at every energy: with `x = b sin φ`, `dx/p ∝ dφ/√(1 + sin²φ)`, and the fraction is a ratio of two fixed integrals. The program compares it with the quantum probabilities from finite-difference eigenstates on 4000 points of `[−4, 4]`:

```text
--- Example 7.2: The amplitude as time spent
  V = x^4: probability of |x| < b/2 (b = outer turning point at E_n)
     n     E_n (grid)    b          quantum    classical    P(|x| > b)
     0      0.66799   0.90405    0.58301    0.38383      0.09064
     2      4.69679   1.47214    0.29772    0.38383      0.06978
    10     31.65907   2.37205    0.38183    0.38383      0.04604
    20     77.23381   2.96450    0.37383    0.38383      0.03685
  P(|x| > b): n = 10 over n = 20 = 1.2493; b_20/b_10 = 1.2498
```

The classical fraction, 0.38383, exceeds the oscillator's `1/3` (the quantum mechanics book, Example 5.10): the walls of `x⁴` are steeper, so less time is spent turning around. The ground state (0.583) crowds into the middle, the opposite of classical behaviour. At `n = 10` the quantum fraction is within 0.002 of the classical one and at `n = 20` within 0.01; it oscillates about the classical value as nodes move in and out of the region. The last column, the probability where no classical particle goes, shrinks slowly. The tail reaches about one Airy length `ℓ` beyond `b` ([§7.2.1](07-wkb.md#721-the-airy-bridge)), and for `x⁴` the density at `b` is nearly the same for every level (the Airy-patch value 0.2136 of Example 7.17), so the leakage scales like `ℓ ∝ 1/b`: from `n = 10` to 20 it falls by 1.2493, against `b₂₀/b₁₀ = 1.2498`.

#### Forbidden Regions

Where `E < V`, `p = i|p|` and the exponentials become real:

    ψ(x) ≈ D₊ |p|^{−1/2} e^{(1/ħ)∫|p| dx} + D₋ |p|^{−1/2} e^{−(1/ħ)∫|p| dx}.

Outside the last turning point of a bound state only the decaying branch is allowed. With `κ = |p|/ħ` it is `κ^{−1/2}exp(−∫κ dx)`, the tunneling exponential of the quantum mechanics book, §6.4.2, now with its prefactor.

**Example 7.3** (The oscillator's tail). The oscillator ground state `π^{−1/4}e^{−x²/2}` has `E = ½`, a turning point at `x = 1` and `κ = √(x² − 1)`, with `∫₁ˣκ dt = ½[x√(x² − 1) − arccosh x]`. The program compares `ψ(x)/ψ(3)` exactly, in WKB, and with the bare exponential that omits `κ^{−1/2}`:

```text
--- Example 7.3: The oscillator's tail
  V = x^2/2, E = 1/2: psi(x)/psi(3) in the forbidden region
     x     exact          WKB kappa^(-1/2) e^(-int kappa)   bare e^(-int kappa)
    3    1.000000e+00   1.000000e+00                     1.000000e+00
    4    3.019738e-02   2.989293e-02                     3.497992e-02
    5    3.354626e-04   3.305942e-04                     4.350865e-04
    6    1.370959e-06   1.347844e-06                     1.949324e-06
  at x = 6: WKB/exact = 0.983139, bare/exact = 1.4219
```

While the wave function falls by six orders of magnitude, WKB stays within 2% of it; the bare exponential is 42% off at `x = 6`, missing exactly `(κ(6)/κ(3))^{1/2} = (35/8)^{1/4}`. The ground state is WKB's worst case inside the well, yet its tail is well described, because there `κ` grows steadily and its relative change over one decay length `1/κ` falls like `x⁻²`.

#### Exercises

**Exercise 7.1.** Show that the current of `ψ = C p^{−1/2}e^{(i/ħ)∫p dx}` is `j = |C|²/m`, and explain why any other power of `p` in the amplitude would violate the continuity equation.

<details><summary>Answer</summary>

`ψ′ = [ip/ħ − p′/(2p)]ψ`, so `Im(ψ*ψ′) = |ψ|²p/ħ = |C|²/ħ` and `j = (ħ/m)Im(ψ*ψ′) = |C|²/m`. With amplitude `p^{−α}` the current would be `|C|²p^{1−2α}/m`, which varies with `x` unless `α = ½`. A stationary state needs `dj/dx = 0`, so the order-`ħ` equation for `S₁` is current conservation in disguise.

</details>

**Exercise 7.2.** Evaluate the residual `ε = (3/4)p′²/p⁴ − p″/(2p³)` at the centre of the oscillator `V = x²/2` at energy `E`. How large is it for `n = 10`?

<details><summary>Answer</summary>

At `x = 0`, `p = √(2E − x²)` has `p′ = 0` and `p″ = −1/√(2E)`, so `ε(0) = 1/(2(2E)²) = 1/(8E²)`. For `E = 10.5` this is `0.001134`, which a finite-difference evaluation in the program confirms. The residual falls like `E⁻²`, a first hint of the `(n + ½)⁻²` accuracy of [§7.3.1](07-wkb.md#731-the-quartic-oscillator).

</details>

**Exercise 7.3.** In Example 7.3 the WKB ratio drifts slowly from the exact one (0.990 at `x = 4`, 0.983 at `x = 6`). Expand the WKB tail for large `x` and find the limit of the normalized ratio.

<details><summary>Answer</summary>

For large `x`, `∫₁ˣκ dt = x²/2 − ¼ − ½ln(2x) + 1/(16x²) + …` and `κ^{−1/2} = x^{−1/2}(1 + 1/(4x²) + …)`, so `κ^{−1/2}e^{−∫κ} = √2 e^{1/4}e^{−x²/2}(1 + 3/(16x²) + …)`: the exact Gaussian times `1 + 3/(16x²)`. Normalized at `x = 3`, the ratio therefore tends to about `1/(1 + 3/144) = 0.9796`; the program finds the exact limit 0.9779. The shape error lives near the normalization point, not far out.

</details>

### 7.1.2 When the Approximation Holds

Every approximation has a domain, and the useful question is not whether WKB is right but where. The answer comes from the same residual as Example 7.1, read as a condition on the potential.

#### The Local Wavelength Criterion

The expansion is useful when `ħ|S₀″| ≪ S₀′²`, that is `ħ|p′| ≪ p²`. With `p′ = −mV′/p`,

    |dƛ/dx| = ħm|V′|/p³ ≪ 1:

the reduced wavelength must change by a small fraction of itself over one reduced wavelength. Equivalently, the potential changes over one wavelength by much less than the kinetic energy; in the waveguide picture, the taper is gentle on the scale of the wave. The criterion fails where `V′` is large (an abrupt step, as in the rectangular barriers of the quantum mechanics book, §6.3.1) and where `p` is small. The second failure is unavoidable: at every turning point `p → 0` and `|dƛ/dx|` diverges like `|x − a|^{−3/2}`. The criterion is the spatial twin of the adiabatic condition of [§5.1.2](05-geometric-phases.md#512-the-adiabatic-condition): there the Hamiltonian must change slowly in time, here the potential slowly in space, and the WKB phase `(1/ħ)∫p dx` plays the role of the dynamical phase `−(1/ħ)∫E dt`.

**Example 7.4** (Where WKB fails on a ramp). For `V = Fx` (`ħ = m = F = 1`) the momentum a distance `|x|` from the turning point is `√(2|x|)`, so `|dƛ/dx| = (2|x|)^{−3/2}`. The only length the problem contains is `ℓ = (ħ²/(2mF))^{1/3}`, the Airy length of [§7.2.1](07-wkb.md#721-the-airy-bridge):

```text
--- Example 7.4: Where WKB fails on a ramp
  V = x (hbar = m = F = 1): |d lambda-bar/dx| = 1/(2|x|)^(3/2) = 1 at |x| = 0.5000
  Airy length (hbar^2/2mF)^(1/3) = 0.7937; ratio |x|/l = 0.6300 = 2^(-2/3)
```

WKB fails `2^{−2/3} = 0.63` Airy lengths from the turning point. The bad region is about one Airy length wide; outside it the error falls like `|x|^{−3/2}`.

#### The Failure Zone Shrinks

The Airy length `ℓ = (ħ²/(2m|V′(b)|))^{1/3}` depends on the slope of the wall at the turning point. In a well that steepens outward, higher levels turn around on steeper walls, so `ℓ` shrinks while the well widens. That is the precise sense in which WKB is a large-quantum-number approximation.

**Example 7.5** (The failure zone shrinks as n grows). For `V = x⁴` the program finds the distance `d` from the turning point `b` at which `|dƛ/dx| = 4x³/(2(E − x⁴))^{3/2}` equals 1:

```text
--- Example 7.5: The failure zone shrinks as n grows
  V = x^4: d = distance from the turning point b where |d lambda-bar/dx| = 1
      n     E_n (WKB)     b         l = (2V'(b))^(-1/3)   d         d/l      d/b
      0       0.54627   0.85971   0.58159               0.27560   0.4739   0.3206
      1       2.36356   1.23991   0.40325               0.22429   0.5562   0.1809
     10      31.64931   2.37187   0.21080               0.12889   0.6114   0.0543
    100     643.18114   5.03597   0.09929               0.06215   0.6260   0.0123
```

At `n = 0` the failure zone covers a third of the half-well on each side, leaving almost no room for WKB. By `n = 10` it is 5% and by `n = 100` about 1%. The ratio `d/ℓ` approaches the ramp value 0.630 of Example 7.4, because on the scale of `ℓ` a high level sees only a straight wall. Picture a ruler of length `ℓ` laid at each end of the well: as `n` grows, the well lengthens like `E^{1/4}` and the rulers shorten.

#### Exercises

**Exercise 7.4.** Show that on a linear ramp `|dƛ/dx| = ½(ℓ/d)^{3/2}`, with `d` the distance from the turning point. Where is `|dƛ/dx| = 0.1`?

<details><summary>Answer</summary>

With `p = √(2mFd)`, `|dƛ/dx| = ħmF/(2mFd)^{3/2} = ħ/(2√(2mF)d^{3/2})`. Since `ℓ^{3/2} = ħ/√(2mF)`, this is `½(ℓ/d)^{3/2}`: the error depends on `ħ`, `m` and `F` only through `ℓ`. It equals 0.1 at `d = 5^{2/3}ℓ = 2.924ℓ`. Three Airy lengths out, WKB is already good.

</details>

**Exercise 7.5.** For the oscillator level `n = 10` (`E = 10.5`, `ħ = m = ω = 1`), where is `|dƛ/dx| = 1`? Compare with the ramp estimate `2^{−2/3}ℓ`.

<details><summary>Answer</summary>

`|dƛ/dx| = x/(21 − x²)^{3/2}`, and `b = √21 = 4.58258`. The root lies at `b − 0.29751`. With `V′(b) = b`, `ℓ = (2b)^{−1/3}` and `2^{−2/3}ℓ = 0.30102`, only 1.2% off: at `n = 10` the oscillator's wall is effectively straight over the failure zone.

</details>

## 7.2 Turning Points and Quantization

At a turning point the WKB wave function blows up, yet the true one passes through smoothly. This sub chapter repairs the gap with an exact local solution, extracts the rule for continuing a WKB solution through a turning point, and turns that rule into the Bohr–Sommerfeld condition with the correct half-integer.

### 7.2.1 The Airy Bridge

Near a turning point the potential is nearly a straight line, and for a straight line the Schrödinger equation is solvable. The exact solution holds near the turning point, the WKB solution away from it, and the two overlap in between. That overlap is the bridge.

#### Airy's Equation at a Turning Point

Let `a` be a turning point with the allowed region on the left, and expand `V ≈ E + F(x − a)` with `F = V′(a) > 0`. Then `ψ″ = (2mF/ħ²)(x − a)ψ`. With the Airy length and coordinate

    ℓ = (ħ²/(2mF))^{1/3},    z = (x − a)/ℓ,

this becomes `d²ψ/dz² = zψ`, Airy's equation, with no parameters left. Of its two solutions, `Ai(z)` decays on the forbidden side and `Bi(z)` grows, so a bound state has `ψ ∝ Ai((x − a)/ℓ)` near `a`. For large `|z|`,

    Ai(z) ≈ e^{−ζ}/(2√π z^{1/4}),        Ai(−z) ≈ cos(ζ − π/4)/(√π z^{1/4}),    ζ = (2/3)z^{3/2}.

These are WKB solutions in disguise: for the linear potential `|p| = ħ|z|^{1/2}/ℓ`, so `|p|^{−1/2} ∝ |z|^{−1/4}`, and `(1/ħ)∫ₐˣ|p|dx′ = ζ`. The Airy function is an exact solution that becomes the decaying WKB exponential on one side and a WKB cosine on the other. The bridge needs a region where both descriptions hold, several `ℓ` from `a` but close enough that `V` is still linear, which requires `ℓ` small compared with the scale on which `V′` changes: the semiclassical condition once more.

**Example 7.6** (Ai against its asymptotic forms).

```text
--- Example 7.6: Ai against its asymptotic forms
     z      Ai(z)          asymptotic      difference
    +6.0   +9.947694e-06   +1.001516e-05   +6.75e-08
    +3.0   +6.591139e-03   +6.709259e-03   +1.18e-04
    +1.0   +1.352924e-01   +1.448323e-01   +9.54e-03
    -1.0   +5.355609e-01   +5.602175e-01   +2.47e-02
    -3.0   -3.788143e-01   -3.835785e-01   -4.76e-03
    -6.0   -3.291452e-01   -3.302889e-01   -1.14e-03
  relative error on the forbidden side: z = 1: +0.0705, z = 6: +0.0068
```

One Airy length from the turning point the asymptotic forms are off by 7% on the forbidden side and by about 5% on the allowed side. By `|z| = 6` the errors are below 1%, and on the forbidden side the relative error follows the next term of the series, `5/(72ζ)`. With Example 7.4 this fixes the scale: WKB fails within about one Airy length and is accurate beyond a few.

#### The Connection Formula and the Maslov Phase

Matching the two asymptotic forms of the same `Ai`, and writing them in terms of `p` (the common factors cancel), gives the connection formula (Langer 1937; Bender and Orszag 1978):

    (2/√p) cos((1/ħ)∫ₓᵃ p dx′ − π/4)   ↔   (1/√|p|) exp(−(1/ħ)∫ₐˣ |p| dx′).

The factor 2 is the ratio `(1/√π)/(1/(2√π))` of the two asymptotic amplitudes. The phase `−π/4` says where the standing wave sits relative to the turning point. Since `cos(θ − π/4) = ½[e^{i(θ−π/4)} + e^{−i(θ−π/4)}]`, the reflected wave returns with a lag of `π/2` relative to a wave that simply reverses at `a`: the *Maslov phase* of a smooth turning point. A hard wall, where `ψ = 0`, gives `sin θ = cos(θ − π/2)`, a lag of `π`. The smooth turning point costs half as much because the wave leaks a little into the forbidden region before turning, like a sea wave running up a sloping beach, which reflects not at the waterline but in a zone around it, and comes back with a phase set by the shape of that zone. For a linear slope the zone is the Airy function and the phase is always `π/4` per pass. The path integral of [§8.2.3](08-path-integrals.md#823-caustics-and-the-maslov-phase) finds the same `π/2` per reflection as the phase a family of classical paths acquires at each focal point.

**Example 7.7** (Reading the pi/4 from the Airy function). On the allowed side `Ai(−z)` and `Bi(−z)` oscillate a quarter period apart, like a sine and a cosine, so `φ(z) = atan2(Ai(−z), Bi(−z))` is the phase of the oscillation, and the asymptotic forms give `φ = ζ + π/4`:

```text
--- Example 7.7: Reading the pi/4 from the Airy function
  phase phi(z) = atan2(Ai(-z), Bi(-z)) minus zeta = (2/3) z^(3/2)
      z      phi - zeta     pi/4 - 5/(48 z^(3/2))
      0.0    0.523599          -
      0.5    0.660648          -
      1.0    0.712333          -
      2.0    0.751939       0.748570
      5.0    0.776163       0.776081
     10.0    0.782108       0.782104
```

At the turning point the offset `φ − ζ` is `π/6`, since `Ai(0)/Bi(0) = 1/√3`. It rises toward `π/4 = 0.785398` along `π/4 − 5/(48z^{3/2})` and is within 0.004 of it by `z = 10`. The Maslov phase is a far-field property: what a WKB wave remembers of the turning point once it is a few Airy lengths away.

#### Exercises

**Exercise 7.6.** Compute the Airy length for an electron in a field of 1 V/nm. Why does it limit the WKB description of field emission?

<details><summary>Answer</summary>

`ℓ = (ħ²/(2m_e eF))^{1/3} = 0.3365 nm`, comparable with atomic spacings. The tunneling exponent of a field-emission barrier (Exercise 7.19) is reliable only if the barrier is several `ℓ` wide. Its width `W/(eF)` falls like `1/F` but `ℓ` only like `F^{−1/3}`: at 5 V/nm, `ℓ = 0.1968 nm` and a 4.5 eV barrier is 0.900 nm, or 4.57 Airy lengths, wide. At tens of V/nm the barrier is no wider than a turning-point region, and the WKB exponent loses its meaning.

</details>

**Exercise 7.7.** The connection formula is usually stated with an arrow from the decaying exponential to the cosine. Why is it unsafe to use in the other direction?

<details><summary>Answer</summary>

A small phase error, `cos(θ − π/4 + δ)`, adds `−δ sin(θ − π/4)`, and the sine connects to the *growing* exponential `|p|^{−1/2}e^{+ζ}`. However small `δ`, the growing solution eventually dominates deep in the forbidden region. So "this cosine connects to a decaying exponential" holds only if the phase is exactly `−π/4`, which an `O(ħ)` approximation cannot certify. The safe direction imposes decay and deduces the cosine, which is how the quantization rule uses it.

</details>

### 7.2.2 The Quantization Rule

A bound state in a single well has two turning points, each fixing the phase of the standing wave near it. The two phases must agree in the middle.

#### Two Cosines Must Agree

Let the turning points be `a < b`, with `θ(x) = (1/ħ)∫ₐˣp dx′` and `Θ = θ(b)`. Decay to the left of `a` requires `ψ ≈ (2C/√p)cos(θ − π/4)`; decay to the right of `b` requires `ψ ≈ (2C′/√p)cos(Θ − θ − π/4) = (2C′/√p)cos(θ − Θ + π/4)`. Two cosines of the same `θ` are proportional for all `x` only if their phases differ by a multiple of `π`, so `Θ − π/2 = nπ`:

    ∮p dx = 2∫ₐᵇ p dx = 2πħ(n + μ),   μ = ½,   n = 0, 1, 2, …

This is the Bohr–Sommerfeld rule of the old quantum theory, with one change: the old theory had `μ = 0`. Each smooth turning point contributes `¼` to the Maslov index `μ`, a hard wall `½`. The integer `n` also counts the nodes (Exercise 7.16).

**Example 7.8** (The oscillator with and without the Maslov 1/2). For `V = mω²x²/2` the orbit is an ellipse with semi-axes `√(2E/(mω²))` and `√(2mE)`, so `∮p dx = 2πE/ω` and `E = ħω(n + μ)`. The course function `bohr_sommerfeld_energies(potential, n_levels, x_min, x_lo, x_hi, maslov=0.5)` solves the rule by root finding; the program runs it with both indices and compares with `grid_energies`:

```text
--- Example 7.8: The oscillator with and without the Maslov 1/2
  V = x^2/2 (hbar = m = omega = 1)
  mu = 1/2: 0.5000000000 1.5000000000 2.5000000000 3.5000000000 4.5000000000 5.5000000000
  mu = 0:   0.0000000000 1.0000000000 2.0000000000 3.0000000000 4.0000000000 5.0000000000
  grid:     0.5000000000 1.5000000000 2.5000000002 3.5000000004 4.5000000009 5.5000000017
```

With `μ = ½` the levels are `n + ½` to `10⁻¹²`; with `μ = 0` each is low by `ħω/2`, and the ground state rests at the bottom of the well. That state violates the uncertainty principle: a particle at rest at the minimum has `Δx = Δp = 0`, a point of zero area in phase space, while the half-cell `πħ` of `μ = ½` is the minimum compatible with `ΔxΔp ≥ ħ/2`. The old quantum theory could not see the zero-point energy. That WKB is exact for the oscillator is no accident: every higher-order correction to the quantization condition vanishes (Bender and Orszag 1978).

#### Computing the Action

The rule needs `(1/ħ)∫ₐᵇp dx` many times, and `p ∝ √(b − x)` at the ends defeats quadrature rules designed for smooth integrands. The course function `wkb_action` removes the square roots with a substitution:

```python
def wkb_action(potential, energy, a, b, mass=1.0, hbar=1.0, n_nodes=96, forbidden=False):
    phi, w = _gauss_legendre_rule(n_nodes)
    phi = phi * np.pi / 2
    x = 0.5 * (a + b) + 0.5 * (b - a) * np.sin(phi)
    diff = np.asarray(potential(x)) - energy
    p = np.sqrt(2 * mass * np.clip(diff if forbidden else -diff, 0.0, None))
    return float(np.sum(w * p * np.cos(phi)) * (np.pi / 2) * 0.5 * (b - a) / hbar)
```

With `x = c + w sin φ` the Jacobian `w cos φ` vanishes at the ends like `√(b − x)`, and the product `p cos φ` is smooth in `φ`. `bohr_sommerfeld_energies` finds the turning points with `turning_points` (Brent's method on `V = E` on each side of the minimum) and solves for `E` with a second root finder.

**Example 7.9** (Why the sine substitution). For the oscillator at `E = 5/2` the loop action is `5π`:

```text
--- Example 7.9: Why the sine substitution
  V = x^2/2, E = 5/2: oint p dx = 2 pi E = 5 pi; error of 2 x (half-loop quadrature)
   nodes   with x = c + w sin(phi)   plain Gauss-Legendre
      4      -1.677e-02                +9.481e-02
      8      -1.372e-09                +1.359e-02
     16      -3.375e-14                +1.840e-03
     64      -3.375e-14                +3.070e-05
```

With the substitution, 16 nodes give rounding error; here `p cos φ ∝ cos²φ`. Without it the error falls only like `n⁻³`, a factor 60 from 16 to 64 nodes, leaving `3×10⁻⁵`. For a root finder that evaluates the action dozens of times per level, this decides between levels good to `10⁻¹²` and to `10⁻⁵`.

#### One State per Cell of Phase Space

`∮p dx` is the area of the classical orbit in the phase plane `(x, p)`. The rule says the `n`th orbit encloses `h(n + ½)`, so consecutive orbits differ by exactly `h`: each state occupies one cell of area `h`, the one-dimensional form of the statistical-mechanics rule that counts states as phase-space volume over `h^d`. The number of levels below `E` is `A(E)/(2πħ)`, rounded.

**Example 7.10** (One state per 2 pi hbar of phase space). For `V = x⁴`, `A(E) = 4√2 I E^{3/4}` with `I = 0.87402` ([§7.3.1](07-wkb.md#731-the-quartic-oscillator)). The program counts grid levels below three energies:

```text
--- Example 7.10: One state per 2 pi hbar of phase space
  V = x^4: number of states below E
      E      area/(2 pi)   Bohr-Sommerfeld count   grid count
       10      4.4250          4                     4
       50     14.7960         15                    15
      200     41.8493         42                    42
```

The counts agree exactly, even at `E = 10` with only four states below. Counting is forgiving: an 18% error in the ground-state energy changes the count only if a level lies within that error of the cut.

#### Exercises

**Exercise 7.8.** Show that the rule with the correct Maslov index is exact for the infinite square well of width `L`.

<details><summary>Answer</summary>

Two hard walls give `μ = 1`. With constant `p`, `∮p dx = 2pL = 2πħ(n + 1)`, so `p = πħ(n + 1)/L` and `E = π²ħ²(n + 1)²/(2mL²)`, the exact levels. Plane waves are exact WKB solutions in a constant potential, and the phase `π` at a hard wall is exact.

</details>

**Exercise 7.9.** Differentiate the rule with respect to `n` and show that the level spacing is `ħω_cl = 2πħ/T`, with `T` the classical period. Test it on the quartic level `n = 10`.

<details><summary>Answer</summary>

`(d/dE)∮p dx = ∮(m/p)dx = ∮dx/v = T`, so `T dE/dn = 2πħ` and `dE/dn = ħω_cl`: Bohr's correspondence principle, light emitted between neighbouring levels has the classical orbital frequency. For `x⁴` at `n = 10` the grid gives `(E₁₁ − E₉)/2 = 4.01696` and the classical period gives `2π/T = 4.01927`, 0.06% apart.

</details>

### 7.2.3 Hard Walls, Exact Cases and Langer's Correction

The quantization rule has one parameter that depends on the shape of the potential at its edges, the Maslov index. This section applies the rule to a hard wall, to a potential for which it is exact, and to the radial problem of hydrogen, where a singular endpoint needs a change of variables. The three kinds of edge are summarized here:

| Edge of the allowed region | Phase lost on reflection | Contribution to `μ` | Example |
|---|---|---|---|
| smooth turning point, `V′ ≠ 0` | `π/2` | `¼` | oscillator, Morse, quartic |
| hard wall, `ψ = 0` | `π` | `½` | infinite well, bouncer floor |
| singular endpoint `r = 0` | not a turning point | use Langer's `(l + ½)²` | radial Coulomb problem |

A rope gives the picture. Tied to a post, it returns a pulse inverted, a phase of `π`; with a free end it returns the pulse upright, a phase of 0. A smooth turning point lies halfway between the two, a soft wall that yields before it turns the wave back, and it costs `π/2`.

#### A Hard Wall: the Quantum Bouncer

A particle above a hard floor in gravity, `V = mgx` for `x > 0`, has one hard wall (`½`) and one smooth turning point (`¼`), so `μ = ¾`; write the rule as `∮p dx = 2πħ(n − ¼)`, `n = 1, 2, …`. With `b = E/(mg)`, `∮p dx = (4/3)√(2m)E^{3/2}/(mg)`, so

    E_n = (ħ²mg²/2)^{1/3} [3π(n − ¼)/2]^{2/3}.

Exactly, `ψ ∝ Ai((x − b)/ℓ)` with `ℓ = (ħ²/(2m²g))^{1/3}`, and the floor requires `Ai(−b/ℓ) = 0`. Since `mgℓ = (ħ²mg²/2)^{1/3}`, the exact levels are `E_n = −a_n(ħ²mg²/2)^{1/3}`, with `a_n` the zeros of `Ai`.

**Example 7.11** (A hard wall: the quantum bouncer). In units of `(ħ²mg²/2)^{1/3}` the program compares the Airy zeros with WKB for the correct index and for the index `½` of two smooth turning points; a finite-difference solution confirms the zeros:

```text
--- Example 7.11: A hard wall: the quantum bouncer
  V = mgx, hard floor at x = 0; energies in units (hbar^2 m g^2/2)^(1/3)
    n    exact (-a_n)   WKB mu = 3/4   error      WKB mu = 1/2   error
    1    2.33811       2.32025      -0.764%    1.77068      -24.27%
    2    4.08795       4.08181      -0.150%    3.68317      -9.90%
    3    5.52056       5.51716      -0.062%    5.17751      -6.21%
    4    6.78671       6.78445      -0.033%    6.47947      -4.53%
```

With `μ = ¾` the ground state is 0.76% low and the error falls to 0.03% by `n = 4`. With the wrong index the ground state is 24% off. A wrong Maslov index is not a small error: it misplaces every level by a fixed fraction of the spacing. Ultracold neutrons above a mirror occupy exactly these states, and their quantized heights were observed by Nesvizhevsky and collaborators (2002); Exercise 7.12 works out the numbers.

#### The Morse Oscillator

The Morse potential `V = D(1 − e^{−x})²` (`ħ = m = 1`, range 1) models a chemical bond: depth `D`, a steep wall on the left, dissociation on the right, and `V ≈ Dx²` near the minimum, an oscillator with `ω = √(2D)`. With `y = e^{−x}` the action is elementary, `∮p dx = 2π[√(2D) − √(2(D − E))]`, and the rule gives

    E_n = ω(n + ½) − ω²(n + ½)²/(4D),

the exact Morse spectrum. The levels crowd toward dissociation because the well widens with energy, so each added cell of phase space costs less energy.

**Example 7.12** (Bohr-Sommerfeld is exact for the Morse oscillator). For `D = 10`, with `e_max = D` so the root finder stays below dissociation:

```text
--- Example 7.12: Bohr-Sommerfeld is exact for the Morse oscillator
  V = 10 (1 - e^(-x))^2, omega = sqrt(2D) = 4.472136 (hbar = m = 1)
    n    Bohr-Sommerfeld   formula        grid
    0    2.1110679775     2.1110679775   2.1110679788
    1    5.5832039325     5.5832039325   5.5832039409
    2    8.0553398875     8.0553398875   8.0553399087
    3    9.5274758425     9.5274758425   9.5274758706
  bound states: n + 1/2 < sqrt(2D) = 4.4721, so n <= 3; grid E_4 = 10.0020 > D = 10
```

Bohr–Sommerfeld and the formula agree to `10⁻¹⁰`, the grid to `3×10⁻⁸`. A bound level needs `n + ½ < √(2D) = 4.47`: four states. The grid's fifth eigenvalue, 10.002, lies above `D`; it is a state of the box that encloses the grid, not of the molecule.

#### The Radial Problem and Langer's Correction

The radial function `u = rR` obeys a one-dimensional equation on `r > 0` with the effective potential `V + ħ²l(l + 1)/(2mr²)` (the quantum mechanics book, §10.1.2). The endpoint `r = 0` is singular, not an ordinary turning point, and for `l = 0` there is no inner turning point at all. Langer (1937) substituted `r = eˢ`, `u = e^{s/2}w(s)`, which maps the half-line onto the whole line and gives

    w″ + [2mr²(E − V)/ħ² − (l + ½)²] w = 0,

an ordinary problem with smooth turning points. Translated back, its WKB rule is the radial rule with `l(l + 1)` replaced by `(l + ½)²`. For hydrogen in atomic units the radial action is a standard integral (Exercise 7.10),

    ∫ √(2E + 2/r − (l + ½)²/r²) dr = π[1/√(−2E) − (l + ½)],

and setting it to `π(n_r + ½)` gives `E = −1/(2n²)` with `n = n_r + l + 1`: the Bohr levels with their degeneracy.

**Example 7.13** (Hydrogen with and without Langer's (l + 1/2)^2).

```text
--- Example 7.13: Hydrogen with and without Langer's (l + 1/2)^2
  radial Bohr-Sommerfeld, atomic units; exact E = -1/(2 n^2), n = n_r + l + 1
    l   n_r   Langer (l+1/2)^2     l(l+1)            exact
    0    0    -0.5000000000         (no barrier)    -0.5000000000
    0    1    -0.1250000000         (no barrier)    -0.1250000000
    1    0    -0.1250000000      -0.1364549286    -0.1250000000
    1    1    -0.0555555556      -0.0588745030    -0.0555555556
    2    0    -0.0555555556      -0.0574746353    -0.0555555556
    2    1    -0.0312500000      -0.0320544274    -0.0312500000
  Langer: max |error| below 1e-10 hartree; l(l+1), l = 1, n_r = 0: +9.16%
```

With `(l + ½)²` every level is exact to `10⁻¹⁰` hartree, `l = 0` included. With `l(l + 1)` the result is `E = −1/(2(n_r + ½ + √(l(l + 1)))²)`: 9.2% too deep for `2p`, and the `n`-degeneracy is broken. The extra `¼` in `(l + ½)² = l(l + 1) + ¼` is the price of measuring the semiclassical phase in `s = ln r`, where the singular endpoint is gone.

#### Exercises

**Exercise 7.10.** Derive `∫_{r₁}^{r₂}√(2E + 2/r − L²/r²)dr = π[1/√(−2E) − L]` for `E < 0`, with `r₁, r₂` the turning points.

<details><summary>Answer</summary>

`2Er² + 2r − L² = 2|E|(r − r₁)(r₂ − r)`, with `r₁ + r₂ = 1/|E|` and `r₁r₂ = L²/(2|E|)`, so the integrand is `√(2|E|)√((r − r₁)(r₂ − r))/r`. The standard integral `∫_{r₁}^{r₂}√((r − r₁)(r₂ − r))dr/r = (π/2)(r₁ + r₂) − π√(r₁r₂)` (substitute `r = (r₁ + r₂)/2 + ((r₂ − r₁)/2)cos t`) gives `√(2|E|)[π/(2|E|) − πL/√(2|E|)] = π[1/√(−2E) − L]`.

</details>

**Exercise 7.11.** How many bound states has the Morse potential with `D = 50`?

<details><summary>Answer</summary>

`n + ½ < √(2D) = 10` gives `n ≤ 9`: ten states, and the grid has exactly ten eigenvalues below `D`. In general the count is the phase-space area of the well at the dissociation energy in units of `h`, rounded.

</details>

**Exercise 7.12.** Ultracold neutrons bounce on a horizontal mirror. Find the energy unit `(ħ²mg²/2)^{1/3}`, the ground-state energy and its classical height `E₁/(mg)`.

<details><summary>Answer</summary>

With `m = m_n` and standard `g`, the unit is `0.6016 peV` and `ℓ = 5.869 µm`. The ground state, `2.3381` units, has `E₁ = 1.4067 peV` and a classical height of `13.72 µm`; WKB is 0.76% lower. The 2002 experiment flew neutrons through a gap between the mirror and an absorber and found that almost none got through when the gap was below about 15 µm, the size of the ground state.

</details>

## 7.3 How Accurate Is Semiclassics?

The oscillator and Morse potentials flatter WKB, because for them it is exact. A fair test needs a potential where it is not: the quartic oscillator `H = p²/2 + x⁴` (`ħ = m = 1`), which has no closed-form spectrum, easy exact levels, and closed-form WKB levels. It was the referee of the quantum mechanics book, §11.2, where perturbation theory in `λx⁴` diverged. Semiclassics attacks it from the other end, the excited states.

### 7.3.1 The Quartic Oscillator

#### A Closed Form by Scaling

At energy `E` the turning points are `±b`, `b = E^{1/4}`. Substituting `x = bu`,

    ∮p dx = 2∫_{−b}^{b} √(2(E − x⁴)) dx = 4√(2E) b ∫₀¹ √(1 − u⁴) du = 4√2 I E^{3/4},

with `I = ∫₀¹√(1 − u⁴)du = Γ(¼)²/(6√(2π)) = 0.87402` (Exercise 7.13). Setting the action to `2π(n + ½)`,

    E_n^{WKB} = [π(n + ½)/(2√2 I)]^{4/3} = c(n + ½)^{4/3},   c = 1.37651.

The power follows from scaling alone. For `V = |x|^k` the action scales as `E^{1/2 + 1/k}`, so the levels grow as `(n + ½)^{2k/(k+2)}`: linearly for the oscillator, as `n^{4/3}` for `x⁴`, as `n²` for the infinite well (`k → ∞`). A steeper well widens more slowly with energy, so each new cell of phase space costs more.

**Example 7.14** (The quartic well in closed form).

```text
--- Example 7.14: The quartic well in closed form
  I = int_0^1 sqrt(1 - u^4) du: Gamma(1/4)^2/(6 sqrt(2 pi)) = 0.8740191848, quadrature 0.8740191848
  c = [pi/(2 sqrt2 I)]^(4/3) = 1.376507;  E_n = c (n + 1/2)^(4/3)
  numerical Bohr-Sommerfeld vs closed form, n = 0..20: max difference below 1e-11
```

The Gamma-function value of `I` agrees with quadrature to ten digits, and `bohr_sommerfeld_energies` reproduces the closed form to `10⁻¹¹` for 21 levels. The numerics contribute nothing to what follows: every difference from the exact levels is the error of semiclassics itself.

#### Against the Exact Levels

The exact levels come from `grid_energies(potential, length, n_points, k)`, which diagonalizes the finite-difference Hamiltonian with `n` and `2n + 1` points and Richardson-extrapolates away the `O(h²)` error (the computational-physics book, §11.1, builds the same matrix). The scaling `x = 2^{−1/6}y` turns `−½d²/dx² + x⁴` into `2^{−2/3}(−d²/dy² + y⁴)`, whose ground state is the known `2^{−2/3} × 1.0603620905`, an independent check.

**Example 7.15** (Bohr-Sommerfeld against the exact quartic levels).

```text
--- Example 7.15: Bohr-Sommerfeld against the exact quartic levels
  V = x^4: exact (grid, h = 0.004 and 0.002, Richardson) vs Bohr-Sommerfeld
    n    exact          WKB            rel. error    rel. error x (n + 1/2)^2
    0      0.6679863      0.5462673   -1.822e-01    -0.0456
    1      2.3936440      2.3635614   -1.257e-02    -0.0283
    2      4.6967954      4.6705199   -5.594e-03    -0.0350
    5     13.3793366     13.3637642   -1.164e-03    -0.0352
   10     31.6594565     31.6493127   -3.204e-04    -0.0353
   20     77.2360828     77.2295847   -8.413e-05    -0.0354
  ground state: WKB 0.546267 (-18.2%), Gaussian variational 0.681420 (+2.0%), exact 0.667986
```

The ground state is 18.2% low. The error then collapses: 1.3% at `n = 1`, 0.1% at `n = 5`, `8×10⁻⁵` at `n = 20`. The last column settles near −0.035, so the relative error falls like `(n + ½)⁻²`. That is the signature of an expansion in `ħ²`: the first correction to the quantization condition is of relative order `ħ²`, and `ħ` enters only through `n + ½`. The comparison with the variational method (the quantum mechanics book, §11.4.1) shows how the two complement each other:

| Method | Ground state of `p²/2 + x⁴` | Error | Improves with |
|---|---|---|---|
| Bohr–Sommerfeld, `μ = ½` | 0.546267 | −18.2% | higher `n`, like `(n + ½)⁻²` |
| Gaussian variational | 0.681420 | +2.0% | more trial parameters |
| perturbation theory in `λx⁴` | diverges | — | never |
| finite differences + Richardson | 0.667986 | `< 10⁻⁸` | finer grids |

The variational method is best for the ground state and harder for each excited state; WKB is worst for the ground state and better with every level.

#### Exercises

**Exercise 7.13.** Show that `I = ∫₀¹√(1 − u⁴)du = Γ(¼)²/(6√(2π))`.

<details><summary>Answer</summary>

With `t = u⁴`, `I = ¼∫₀¹t^{−3/4}(1 − t)^{1/2}dt = ¼B(¼, 3/2) = Γ(¼)Γ(3/2)/(4Γ(7/4))`. Use `Γ(3/2) = √π/2`, `Γ(7/4) = ¾Γ(¾)` and `Γ(¼)Γ(¾) = π√2`: `I = Γ(¼)²√π/(6π√2) = Γ(¼)²/(6√(2π)) = 0.8740191848`, which the program checks against quadrature.

</details>

**Exercise 7.14.** Repeat the analysis for `V = x⁶`. How do the WKB levels grow, does the error still fall like `(n + ½)⁻²`, and how large is it at `n = 0`?

<details><summary>Answer</summary>

`2k/(k + 2) = 3/2`, and the numerical levels follow `(n + ½)^{3/2}` to ten digits. The relative error times `(n + ½)²` is −0.0860 at `n = 10` and −0.0861 at `n = 20`: the same law with a coefficient 2.4 times larger. The ground state is 30.0% low. Steeper walls bend more sharply, the turning-point regions take up more of each low state, and in the limit `k → ∞` the Maslov index itself changes from `½` to `1`.

</details>

**Exercise 7.15.** How high in the quartic spectrum must one go for WKB to be accurate to `10⁻⁶`?

<details><summary>Answer</summary>

`0.0354/(n + ½)² = 10⁻⁶` gives `n + ½ = 188.0`, so `n ≥ 188`. There one line of arithmetic rivals a diagonalization that must resolve 188 nodes.

</details>

### 7.3.2 The Wave Function Against the Exact One

An energy is one number and can hide compensating errors. This section compares the wave functions themselves.

#### Nodes Inside the Well

Inside the well the normalized WKB state is

    ψ(x) ≈ √(2/T½) p^{−1/2} cos(θ(x) − π/4),    T½ = ∫ₐᵇ dx/p,

normalized with the average ½ of `cos²`; `T½` is half the classical period (`m = 1`). The nodes sit where the accumulated phase `(1/ħ)∫ₐˣp dx` reaches `3π/4 + kπ`, `k = 0, …, n − 1`: each node is placed by the classical action alone.

**Example 7.16** (The nodes of the n = 10 state). The program locates the sign changes of the exact `ψ₁₀` of `x⁴` and solves `wkb_action(V, E, a, x) = 3π/4 + kπ` for the WKB nodes:

```text
--- Example 7.16: The nodes of the n = 10 state
  V = x^4, n = 10: 10 exact nodes; WKB nodes at int_a^x p dx = 3pi/4 + k pi
    k   exact node   WKB node    difference
    5   0.19740      0.19744     +0.00003
    6   0.59239      0.59253     +0.00015
    7   0.98978      0.99019     +0.00041
    8   1.39820      1.39929     +0.00109
    9   1.84552      1.84931     +0.00379
  turning point b = 2.37187; last exact node at b - 0.52636 = 2.50 Airy lengths (l = 0.21080)
```

Near the centre the WKB nodes are right to `3×10⁻⁵`. The error grows toward the wall, to `0.0038` at the last node, which lies only 2.50 Airy lengths inside the turning point. As Example 7.5 predicts, WKB describes the wave function excellently except within a few Airy lengths of the turning points.

#### The Airy Patch at the Turning Point

At `x = b` the WKB density is infinite and the exact one finite. Near `b` the state must match `ψ = A·Ai((x − b)/ℓ)` with `ℓ = (ħ²/(2mV′(b)))^{1/3}`. On the allowed side `p^{−1/2} ∝ |z|^{−1/4}` with the same constant that relates `Ai(−|z|)` to `|z|^{−1/4}cos(ζ − π/4)/√π`, and matching amplitudes gives `A² = 2πℓ/T½` (`ħ = m = 1`). So

    |ψ(b)|² ≈ 2πℓ Ai(0)²/T½,    Ai(0) = 1/(3^{2/3}Γ(⅔)).

The density at the turning point is set by how sharply the wall turns the particle around (`ℓ`) and how much time it spends elsewhere (`T½`).

**Example 7.17** (The density at the turning point).

```text
--- Example 7.17: The density at the turning point
  V = x^4: |psi(b)|^2 exact vs the Airy patch 2 pi l Ai(0)^2 / T_half, T_half = int_a^b dx/p, Ai(0) = 0.35503
     n    b          l          T_half     Airy patch    exact
     0   0.90405   0.55307   2.05086    0.21357       0.19672
     2   1.47214   0.33964   1.25944    0.21357       0.21513
    10   2.37205   0.21079   0.78163    0.21357       0.21389
    20   2.96450   0.16866   0.62543    0.21357       0.21370
  ratio patch/exact: n = 0: 1.086, n = 10: 0.999
```

The Airy patch gives 0.21357 for every level, a property of `x⁴`: `ℓ = (8b³)^{−1/3} = 1/(2b)` and `T½ ∝ b/√E ∝ 1/b` shrink together. The exact density converges to it, within 0.15% at `n = 10` and 0.06% at `n = 20`, and even the ground state is only 8.6% off, better than its energy. The Airy function is the right local description at every level. What fails for the ground state is the space between the bridges: its two Airy regions overlap and leave no WKB region in between.

#### Exercises

**Exercise 7.16.** Show from the quantization rule that the WKB state of level `n` has exactly `n` nodes.

<details><summary>Answer</summary>

Nodes satisfy `θ = 3π/4 + kπ` with `0 < θ < Θ = π(n + ½)`, i.e. `k < n − ¼`, so `k = 0, …, n − 1`: exactly `n` nodes, the semiclassical form of the oscillation theorem. The quarter-phases at the two ends make the count come out exactly.

</details>

**Exercise 7.17.** Langer's *uniform approximation* `ψ ∝ (w/p²)^{1/4} Ai(−w)`, with `w = [(3/2ħ)∫ₓᵇp dx′]^{2/3}`, covers both sides of a turning point. Show that it reduces to the WKB cosine far inside the well and to `Ai((x − b)/ℓ)` near `b`.

<details><summary>Answer</summary>

By construction `(2/3)w^{3/2} = ζ = (1/ħ)∫ₓᵇp dx′`. Far from `b`, `w` is large and `Ai(−w) ≈ w^{−1/4}cos(ζ − π/4)/√π`, so `(w/p²)^{1/4}Ai(−w) ≈ p^{−1/2}cos(ζ − π/4)/√π`, the WKB cosine with its phase. Near `b`, `p² ≈ 2mF(b − x)` and `ζ ≈ (2/3)((b − x)/ℓ)^{3/2}`, so `w = (b − x)/ℓ` and `w/p² = 1/(2mFℓ)` is constant: the function is `Ai((x − b)/ℓ)`. It is accurate through the turning point, the starting point of modern semiclassical methods.

</details>

## 7.4 Tunnelling

Under a barrier the WKB solutions are real exponentials, and the connection formulas tell how much of the decaying one survives to the far side. This sub chapter tests the tunneling exponent against exact transmissions, applies it to alpha decay across 21 decades of half-life, and to the double-well splitting, where the prefactor matters and the textbook formula misses by a fixed factor.

### 7.4.1 Transmission Through a Barrier

A bound state uses the connection formula twice, once at each wall of a well. A barrier uses it twice as well, once at each wall of the forbidden region, and what crosses is the small amplitude that survives the decaying exponential. Classically nothing crosses at all; quantum mechanically the answer is exponentially small but never zero, and WKB gives the exponent.

#### The Exponent and Kemble's Parabola

Let a particle of energy `E` meet a barrier with turning points `a < b`. On the far side only a transmitted wave `p^{−1/2}e^{(i/ħ)∫p dx}` exists. Continued back through `b` it becomes the exponential that grows toward `a`, larger there by `e^{G}`, with

    G = (1/ħ)∫ₐᵇ √(2m(V − E)) dx,

and the ratio of transmitted to incident flux is

    T ≈ e^{−2G},   valid for G ≫ 1.

(The quantum mechanics book, §6.4.2, called the whole exponent `G`; here `G` is half of it, as in most advanced texts.) The derivation drops the decaying exponential under the barrier, hence `G ≫ 1`, and the reflection at the edges, hence a missing `O(1)` prefactor. Kemble's formula `T = 1/(1 + e^{2G})` keeps the reflection: it tends to `e^{−2G}` for thick barriers and gives `½` at the top of a smooth barrier.

**Example 7.18** (The inverted parabola: WKB against Kemble's exact result). For `V = V₀ − x²/2` (`ħ = m = ω = 1`) the Schrödinger equation is solvable in parabolic cylinder functions, and Kemble's formula with `G = π(V₀ − E)` is exact. The program computes `G` with `wkb_action(…, forbidden=True)`:

```text
--- Example 7.18: The inverted parabola: WKB against Kemble's exact result
  V = V0 - x^2/2 (hbar = m = omega = 1): exact T = 1/(1 + e^(2G)), WKB e^(-2G), G = pi (V0 - E)
   V0 - E    G (quadrature)   exact T        WKB e^(-2G)    WKB/exact
    0.00      0.000000       5.000000e-01   1.000000e+00   2.000000
    0.25      0.785398       1.721029e-01   2.078796e-01   1.207880
    0.50      1.570796       4.142383e-02   4.321392e-02   1.043214
    1.00      3.141593       1.863962e-03   1.867443e-03   1.001867
    2.00      6.283185       3.487330e-06   3.487342e-06   1.000003
```

The quadrature reproduces `G = π(V₀ − E)` (Exercise 7.18). The bare exponent is 21% high at `V₀ − E = ¼` and 0.2% high at `V₀ − E = 1`; the ratio is `1 + e^{−2G}`, so the error dies exponentially. At the top WKB predicts certain transmission, the truth is one half: even a smooth barrier reflects a wave whose energy equals its height, because there the wavelength becomes long and the waveguide is no longer gently tapered.

#### Where the Prefactor Goes

For an abrupt barrier the exponent `κa` of a rectangle is exact (WKB exponentials are exact in a constant potential), but the edges reflect, and the thick-barrier transmission carries the prefactor `16E(V₀ − E)/V₀²` (the quantum mechanics book, §6.3.1).

**Example 7.19** (The rectangular barrier: where the prefactor goes). `V₀ = 1`, width 5:

```text
--- Example 7.19: The rectangular barrier: where the prefactor goes
  V0 = 1, width a = 5 (hbar = m = 1): exact T vs e^(-2 kappa a) and 16 E (V0 - E)/V0^2 e^(-2 kappa a)
     E      exact T        e^(-2G)        with prefactor   exact/e^(-2G)
    0.25   1.439195e-05   4.797341e-06   1.439202e-05     3.0000
    0.50   1.815832e-04   4.539993e-05   1.815997e-04     3.9996
    0.75   2.545813e-03   8.493257e-04   2.547977e-03     2.9975
```

The bare exponent is low by a factor 3 to 4; with the prefactor the agreement is 0.1%. WKB gets the exponent right for any barrier and the prefactor right only for a barrier smooth on the scale of the wavelength. For field emission or a nuclear Coulomb barrier, where `2G` is 10 to 100, an `O(1)` prefactor is a small correction to `ln T`, and the exponent is the physics.

#### Exercises

**Exercise 7.18.** Derive `G = π(V₀ − E)/(ħω)` for `V = V₀ − mω²x²/2`, and check it for `V₀ = 3`, `E = 2`, `ω = 2` (`ħ = m = 1`).

<details><summary>Answer</summary>

With turning points `±x₀`, `x₀² = 2(V₀ − E)/(mω²)`, `G = (mω/ħ)∫_{−x₀}^{x₀}√(x₀² − x²)dx = (mω/ħ)(πx₀²/2) = π(V₀ − E)/(ħω)`, half a circle's area. Here `G = π/2 = 1.570796`, as `wkb_action` confirms.

</details>

**Exercise 7.19.** An electron at the Fermi level of a metal with work function `W = 4.5 eV`, in a field `F = 5 V/nm`, faces `V = W − eFx`. Compute the WKB exponent, the barrier width and `T`. What does doubling the field do?

<details><summary>Answer</summary>

`G = (1/ħ)∫₀^{W/eF}√(2m(W − eFx))dx = 2√(2m)W^{3/2}/(3ħeF)`. The width is 0.900 nm, `G = 6.5207` (quadrature agrees) and `T ≈ e^{−2G} = 2.169×10⁻⁶`. Since `G ∝ 1/F`, doubling the field gives `T ≈ e^{−G} = 1.473×10⁻³`, about 680 times more: Fowler and Nordheim's (1928) law of field emission, `ln T ∝ −1/F`.

</details>

**Exercise 7.20.** Why must a smooth barrier reflect half the flux at `E = V_max`, when WKB predicts none?

<details><summary>Answer</summary>

At the top the two turning points merge and the whole barrier is a turning-point region, where the WKB criterion fails. Near its top any smooth barrier is a parabola, and the exact parabolic result `1/(1 + e^{2G})` at `G = 0` is `½`. WKB, which drops all reflection, cannot produce it.

</details>

### 7.4.2 Gamow's Theory of Alpha Decay

Gamow (1928), and independently Gurney and Condon, explained alpha decay as tunneling through the Coulomb barrier, one of the first successes of wave mechanics outside the atom.

#### The Coulomb Barrier Integral

An alpha particle (`Z₁ = 2`) of kinetic energy `Q` sits in a daughter nucleus of charge `Z` and radius `R`. Outside `R` it feels `V = Z₁Ze²/r`, with `e² = αħc = 1.44 MeV fm`, and the outer turning point `b = Z₁Ze²/Q` lies far outside the nucleus. With `V − Q = Q(b/r − 1)` and the substitution `r = b cos²θ`,

    2G = (2√(2μQ)/ħ) ∫_R^b √(b/r − 1) dr = (2√(2μQ)/ħ) b [arccos√x − √(x(1 − x))],   x = R/b.

For `R ≪ b` the bracket tends to `π/2`:

    2G₀ = πb√(2μQ)/ħ = 2πZ₁Ze²/(ħv) = 4πZα c/v,   v = √(2Q/μ).

The course function `gamow_exponent(z1, z2, q_mev, radius_fm, mass_mev)` evaluates the closed form in MeV and fm.

**Example 7.20** (Uranium-238: the Coulomb barrier integral). The daughter is thorium-234 (`Z = 90`), `Q = 4.270` MeV, and the radius is that of touching spheres, `R = 1.2(A_d^{1/3} + 4^{1/3})` fm. The program checks the closed form against Gauss–Legendre quadrature of the barrier with `wkb_action` in nuclear units (`ħ → ħc`, masses in MeV):

```text
--- Example 7.20: Uranium-238: the Coulomb barrier integral
  e^2 = alpha hbar c = 1.439965 MeV fm, mu c^2 = 3663.35 MeV
  R = 1.2 (234^(1/3) + 4^(1/3)) = 9.2996 fm, b = 2 Z e^2/Q = 60.7011 fm, x = R/b = 0.15320
  V(R) = 27.872 MeV
  2G closed form = 87.975343, Gauss-Legendre = 87.975343
  leading term 2G_0 (R -> 0) = 170.9339; e^(-2G) = 6.2057e-39
```

The barrier at the surface is 27.9 MeV, more than six times the alpha's energy, and the forbidden region is 51 fm wide. The exponent `2G = 87.975` gives a tunneling probability of `6×10⁻³⁹` per attempt. The leading term alone, 171, is twice too large: the nucleus removes a large slice of the barrier (Exercise 7.23). The radius matters enormously; the quantum mechanics book, Example 6.23, with the smaller `1.2A^{1/3}` fm, found an exponent of 97.4 and lifetimes `10⁴` times too long.

#### Half-Lives Across 21 Decades

Gamow added a classical attempt rate: the alpha hits the wall `v/(2R)` times a second and escapes with probability `e^{−2G}` each time, so

    t½ = ln 2 · (2R/v) e^{2G},

with no fitted parameter.

**Example 7.21** (Six alpha emitters and the Geiger-Nuttall law). The program checks each logarithm against the half-life computed directly in seconds:

```text
--- Example 7.21: Six alpha emitters and the Geiger-Nuttall law
  R = 1.2 (A_d^(1/3) + 4^(1/3)) fm, assault rate v/(2R):
  nucleus   Q/MeV   Z_d/sqrt(Q)   2G/ln10   log10 t1/2: model   measured
  Th-232    4.082     43.556      38.70        +17.65         +17.65
  U-238     4.270     43.554      38.21        +17.16         +17.15
  Ra-226    4.871     38.966      31.60        +10.51         +10.70
  Po-210    5.407     35.264      26.58         +5.47          +7.08
  Rn-222    5.590     35.528      26.42         +5.30          +5.52
  Po-214    7.833     29.299      16.94         -4.26          -3.78
  assault rates v/(2R): 7.66e+20 .. 1.09e+21 per second
  measured half-lives span 21.4 decades; model - measured within -1.61 .. +0.01
  without Po-210 (N = 126): |model - measured| <= 0.47
```

The measured half-lives run from 164 µs to `1.4×10¹⁰` years. The model follows five of them to within half a decade, Th-232 and U-238 almost exactly. The attempt rate barely changes, `8×10²⁰` to `1.1×10²¹` per second; all the variation is in the exponent. `Q` rises by less than a factor of two while the half-life falls by 21 decades, the exponential sensitivity that puzzled experimenters before 1928. The outlier is Po-210, which lives 1.6 decades longer than predicted. It has exactly 126 neutrons, a closed shell, and the model's assumption that an alpha particle is preformed with probability one fails: in a closed-shell nucleus forming one is harder.

#### The Geiger–Nuttall Slope

Geiger and Nuttall found in 1911 that `log t½` is nearly linear in `Z/√Q`. The leading term `2G₀ = 4πZαc/v`, with `v = c√(2Q/(μc²))`, explains it:

    log₁₀ t½ ≈ [4πα√(μc²/2)/ln 10] · Z/√Q + const.

**Example 7.22** (The Geiger-Nuttall slope). For `Z = 84`, `A_d = 218`, from the formula, from a finite difference with `R → 0`, and from a straight-line fit to the full model over `Q = 4 … 9` MeV:

```text
--- Example 7.22: The Geiger-Nuttall slope
  daughter Z_d = 84, A_d = 218: mu c^2 = 3658.8 MeV
  leading term: 4 pi alpha sqrt(mu c^2/2)/ln 10 = 1.7034 MeV^(1/2)
  finite difference of 2G/ln10 with R -> 0:      1.7034 MeV^(1/2)
  straight-line fit to the full model, Q = 4..9 MeV: 1.6288 MeV^(1/2)
```

The leading term predicts 1.703 per unit of `Z/√(Q/MeV)`. The full model is flatter, 1.629, because the radius correction (Exercise 7.23) grows more slowly with `Z/√Q`. The Geiger–Nuttall law is the logarithm of a tunneling probability.

#### Exercises

**Exercise 7.21.** Po-210 and Po-214 have the same charge. How much of the model's difference in their half-lives comes from the exponent, and how much from `2R/v`?

<details><summary>Answer</summary>

The model's half-lives differ by 9.72 decades: 9.65 from the exponents (26.58 and 16.94) and 0.08 from the prefactor. The measured difference, 10.86 decades, is larger because of Po-210's closed-shell hindrance.

</details>

**Exercise 7.22.** Recompute the U-238 half-life with `r₀ = 1.3` fm instead of 1.2 fm.

<details><summary>Answer</summary>

`log₁₀ t½` falls from 17.16 to 15.81: an 8% larger radius shortens the half-life by 1.35 decades. Alpha half-lives are a sensitive measure of nuclear radii, and were among the first.

</details>

**Exercise 7.23.** Expand the Gamow bracket for small `x = R/b` to order `x^{3/2}` and evaluate the terms for U-238.

<details><summary>Answer</summary>

`arccos√x = π/2 − √x − x^{3/2}/6 − …` and `√(x(1 − x)) = √x − x^{3/2}/2 − …`, so the bracket is `π/2 − 2√x + x^{3/2}/3 + …`. The second term contributes `−(4/ħ)√(2μZ₁Ze²R)`, independent of `Q`. For U-238: `2G₀ = 170.934`, the `√R` term `−85.187`, two terms 85.747 (2.5% low); the third term adds 2.175, giving 87.922 against the exact 87.975. The `√R` term depends on `Z` but not on `Q`, which is why the full model's slope differs from the leading one.

</details>

### 7.4.3 Tunnelling Splitting in a Double Well

Two identical wells separated by a barrier have two copies of each level, and tunneling splits each pair by an amount exponentially small in the barrier action. The splitting sets the time a particle takes to hop between the wells, as in the inversion of the ammonia molecule.

#### Two Wells, Two Parities

The model is `V = (x² − a²)²/(8a²)` (`ħ = m = 1`, `double_well_potential`), with minima at `±a`, `ω = 1` there, and barrier height `a²/8`. The potential is even, so the two lowest states are the even and odd combinations of the states localized in each well, split by `ΔE`. A particle started in one well, `(ψ₀ + ψ₁)/√2`, oscillates between the wells with period `2πħ/ΔE`: a two-level system with the splitting as coupling, Rabi's problem of the quantum mechanics book, §7.4.1, without a drive.

**Example 7.23** (Two wells, two parities). For `a = 3` the program builds the left-localized combination from the two lowest grid states and evolves it for `π/ΔE`:

```text
--- Example 7.23: Two wells, two parities
  a = 3 (barrier a^2/8 = 1.125, omega = 1): E_0 = 0.460381, E_1 = 0.473927, Delta E = 1.35459e-02
  (psi_0 + psi_1)/sqrt2: P(x < 0) = 0.997259 at t = 0, 0.002741 at t = pi/Delta E = 231.9
  transfer time / classical period 2 pi: 36.91
```

The state moves from 99.7% left to 99.7% right in 232 time units, 37 classical periods: the particle rattles in its well dozens of times before its amplitude has leaked across. Each extra unit of barrier action multiplies the hopping time by about `e`.

#### Exact, Instanton and Textbook

The textbook WKB result (Landau and Lifshitz 1977) connects the WKB solutions of the two wells through the barrier at `E = ħω/2`:

    ΔE_WKB = (ħω/π) e^{−θ},   θ = (1/ħ)∫|p| dx   between the inner turning points.

The instanton method treats tunneling as classical motion in imaginary time, in which the particle rolls between the hilltops of `−V`; [§8.3.3](08-path-integrals.md#833-ground-states-and-tunnelling-from-long-imaginary-times) develops it from the path integral. For this potential (Zinn-Justin 2002)

    ΔE_inst = 2ħω √(mωd²/(πħ)) e^{−S₀/ħ} [1 − 71ħ/(72S₀) + …] = (4a/√π) e^{−2a²/3} […],

with `d = 2a` and `S₀ = ∫√(2mV)dx = 2a²/3` (Exercise 7.24). The course functions are `double_well_splitting_wkb(a)` and `double_well_splitting_instanton(a)`, the latter without the bracket.

**Example 7.24** (Exact, instanton and textbook splittings). Against the exact `E₁ − E₀` from `grid_energies`:

```text
--- Example 7.24: Exact, instanton and textbook splittings
  V = (x^2 - a^2)^2/(8a^2), omega = 1: splitting E_1 - E_0
    a    S_0      exact          instanton      naive WKB      exact/instanton
   2.0   2.667   1.729462e-01   3.136147e-01     (E = top)    0.5515
   3.0   6.000   1.354598e-02   1.678183e-02   1.643263e-02   0.8072
   4.0  10.667   1.895469e-04   2.104120e-04   2.025766e-04   0.9008
   5.0  16.667   6.117438e-07   6.519491e-07   6.217445e-07   0.9383
```

The splitting falls by more than five orders of magnitude from `a = 2` to `a = 5`. At `a = 2`, `ħω/2` equals the barrier top, there is no forbidden region, and `double_well_splitting_wkb` raises `ValueError`. The ratio exact/instanton climbs toward 1; at `a = 5` it is 0.938, against `1 − 71/(72S₀) = 0.941`. The textbook formula looks *better* than the instanton for `a = 3` to 5, but by a coincidence of errors that does not last (Example 7.25).

#### The Deep-Barrier Limit

A semiclassical formula should become exact as `S₀ → ∞`. The instanton does: its error is the explicit `71/(72S₀)`. The textbook formula does not. Its prefactor `ħω/π` comes from treating the bottom of each well semiclassically at `n = 0`, where WKB is least reliable ([§7.3.1](07-wkb.md#731-the-quartic-oscillator)), and that error is the same at every depth (Garg 2000).

**Example 7.25** (The deep-barrier limit: sqrt(e/pi)). Both splittings underflow, so the program compares logarithms:

```text
--- Example 7.25: The deep-barrier limit: sqrt(e/pi)
  ratio naive WKB / instanton as the barrier deepens (logs: both underflow at a = 40)
     a      S_0       ratio
       5      16.67   0.95367
      10      66.67   0.93826
      20     266.67   0.93279
      40    1066.67   0.93099
  sqrt(e/pi) = 0.93019
```

The ratio tends to `√(e/π) = 0.93019`: the textbook formula is 7% low however deep the barrier, a semiclassical result that is not exact in the semiclassical limit. At moderate depths this error partly cancels the instanton's `71/(72S₀)`, which is why it looked better in Example 7.24.

#### The Instanton Correction

**Example 7.26** (The instanton's first correction at a = 3). With `S₀ = 6` the correction factor is `1 − 71/432`:

```text
--- Example 7.26: The instanton's first correction at a = 3
  S_0 = 6: exact 0.01355, instanton (12/sqrt pi) e^(-6) = 0.016782 (+23.9%),
  with (1 - 71/432): 0.01402 (+3.5%)
```

The bare instanton is 24% high; the correction brings it to 3.5%, an error of order `S₀⁻² = 0.03`. Of the three formulas, only the corrected instanton has an error that shrinks predictably as the barrier deepens.

The chapter's failures share three causes: a turning point, a low quantum number, or a prefactor where only the exponent is semiclassical.

| Situation | WKB error | Cause |
|---|---|---|
| quartic ground state | −18.2% | no room between the two Airy regions |
| oscillator with `μ = 0` | `−ħω/2` every level | Maslov phase omitted |
| bouncer with `μ = ½` | −24% at `n = 1` | hard wall treated as smooth |
| hydrogen `2p` with `l(l + 1)` | 9.2% too deep | singular endpoint at `r = 0` |
| rectangular barrier | factor 3–4 in `T` | abrupt edges reflect |
| textbook double-well splitting | factor `√(e/π)` at all depths | harmonic bottom treated semiclassically |

#### Exercises

**Exercise 7.24.** Derive `S₀ = ∫_{−a}^{a}√(2V)dx = 2a²/3` for `V = (x² − a²)²/(8a²)`.

<details><summary>Answer</summary>

Between the minima `√(2V) = (a² − x²)/(2a)`, so `S₀ = (1/(2a))(2a³ − 2a³/3) = 2a²/3`; at `a = 3`, `S₀ = 6`, as quadrature confirms. It is the action of the instanton: in imaginary time the particle moves in `−V` at zero energy with "momentum" `√(2mV)`.

</details>

**Exercise 7.25.** Explain why a formula built entirely from WKB ingredients can fail to become exact as `ħ → 0`.

<details><summary>Answer</summary>

The textbook formula is evaluated at `E = ħω/2`, which moves with `ħ` and stays at the bottom of the well. There the turning points are a few oscillator lengths apart, there is no WKB region between them, and the semiclassical normalization of the well state, through `ħω/π`, is wrong by an `ħ`-independent factor. The barrier factor `e^{−θ}` is fine. Matching the barrier solution to the exact Gaussian ground state of each well, as the instanton calculation does implicitly, removes the factor `√(e/π)`.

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
