
## 8.2 Quadratic Lagrangians: the Oscillator Exactly

For a Lagrangian at most quadratic in `x` and `ẋ`, the path integral is exact, and its structure survives approximately for every Lagrangian: a classical phase `e^{iS_cl/ħ}` times a prefactor set by the fluctuations. The oscillator is worked out in the continuum (Section 8.2.1), sliced (Section 8.2.2), and past its focal points (Section 8.2.3). Units are `ħ = m = ω = 1`.

### 8.2.1 The Classical Path and the Fluctuation Factor

The key step is a change of variables: measure every path from the classical one.

#### Expanding About the Classical Path

Let `x_cl(s)` be the classical path from `x_a` at `s = 0` to `x_b` at `s = t`, the solution of the equation of motion with those end points. Write any other path with the same end points as `x = x_cl + η`, where the fluctuation `η` vanishes at both ends. For `L = ½mẋ² − ½mω²x²` the action is

    S[x_cl + η] = S[x_cl] + ∫(mẋ_cl η̇ − mω² x_cl η) ds + ∫(½mη̇² − ½mω²η²) ds.

Integrate the middle term by parts. The boundary term `mẋ_cl η` vanishes because `η(0) = η(t) = 0`, and what remains is `−∫m(ẍ_cl + ω²x_cl)η ds`, which is zero because `x_cl` obeys the equation of motion. There is no linear term, and the last term does not know about `x_a` or `x_b`. Therefore

    K(x_b, t; x_a, 0) = A(t) e^{iS_cl(x_b, x_a; t)/ħ},     A(t) = ∫_{η(0)=η(t)=0} Dη e^{iS[η]/ħ}.

All the dependence on the end points sits in the classical action; the *fluctuation factor* `A(t)` depends on `t` only. A surveyor who measures heights from a reference road uses the same trick: the height of a point is the road's height plus the offset.

For the oscillator, `x_cl(s) = [x_a sin ω(t − s) + x_b sin ωs]/sin ωt`, and the action evaluates to

    S_cl = (mω/(2 sin ωt)) [(x_a² + x_b²) cos ωt − 2x_a x_b],

which `oscillator_classical_action` returns.

**Example 8.7** (The classical action and its stationarity). Take `x_a = 0`, `x_b = 1`, `t = 1`. The classical path is `x_cl(s) = sin s/sin 1`. Since `ẍ_cl = −x_cl`, integration by parts gives `S = ∫(ẋ²/2 − x²/2)ds = [xẋ/2]₀¹ = cos 1/(2 sin 1) = cot(1)/2`. The program checks this against the trapezoid rule along the path, and then adds the fluctuation `η = a sin(πs)`, for which the quadratic term is `a²∫(π² cos²πs − sin²πs)/2 ds = a²(π² − 1)/4`:

```text
--- Example 8.7: The classical action and its stationarity
oscillator (omega = 1), x_a = 0 at t = 0 to x_b = 1 at t = 1: x_cl(s) = sin s/sin 1
S_cl: closed form cot(1)/2 = 0.32104631   trapezoid along x_cl: 0.32104631
   a      S[x_cl + a sin(pi s)]    S_cl + a^2 (pi^2 - 1)/4
  -0.2   0.40974235               0.40974235
  -0.1   0.34322032               0.34322032
  +0.1   0.34322032               0.34322032
  +0.2   0.40974235               0.40974235
```

`S_cl = 0.32105`. The action is the same for `a` and `−a` and agrees with `S_cl + a²(π² − 1)/4` to eight digits: there is no term linear in `a`. For `t = 1` the kinetic part `π²` beats the potential part `1`, so the classical path is a minimum along this direction; after half a period it no longer is (Exercise 8.11).

#### Mehler's Kernel

The fluctuation factor can be found without doing the fluctuation integral, by requiring the kernel to satisfy the Schrödinger equation, or the composition law, or the limit `K → K₀` as `t → 0`. The result is **Mehler's kernel**,

    K(x_b, t; x_a, 0) = √(mω/(2πiħ sin ωt)) exp{(imω/(2ħ sin ωt))[(x_a² + x_b²) cos ωt − 2x_a x_b]}.

Mehler found it in 1866 as a generating function of Hermite polynomials. As `ω → 0`, `sin ωt → ωt` and `cos ωt → 1`, and the kernel becomes `K₀`. For `0 < ωt < π` the square root is unambiguous. Section 8.2.3 deals with larger times.

The prefactor has a classical meaning. The mixed second derivative of the classical action is

    ∂²S_cl/∂x_a∂x_b = −mω/sin ωt,

and `|K|² = mω/(2πħ|sin ωt|) = |∂²S_cl/∂x_a∂x_b|/(2πħ)`, the **Van Vleck determinant** (Van Vleck 1928). Section 8.4.1 explains why it appears.

**Example 8.8** (Mehler's kernel solves the Schrödinger equation). At `x_a = 0.3`, `x_b = −0.5`, `t = 1`, the program evaluates `mehler_kernel`, checks by centred finite differences that it satisfies `i∂K/∂t = −½∂²K/∂x_b² + ½x_b²K`, and watches `K/K₀ → 1` as `t → 0`:

```text
--- Example 8.8: Mehler's kernel solves the Schrodinger equation
K(x_b = -0.5, 1; x_a = 0.3, 0) = +0.38208135 -0.20773251i,  |K|^2 = 0.18913896
|i dK/dt - (-K''/2 + x_b^2 K/2)| = 3.6e-08  (finite differences, steps 1e-4 and 1e-3)
   t       |K_Mehler/K_0 - 1|
  0.100   3.2767e-03
  0.050   1.5973e-03
  0.025   7.9341e-04
|K|^2 = 1/(2 pi sin 1) = 0.18913896
```

The residual `3.6 × 10⁻⁸` is the size of the finite-difference errors: Mehler's kernel solves the equation. It approaches the free kernel, hence a delta function, as `t → 0`, with a deviation of order `t` (mostly the phase `−t(x_a² + x_a x_b + x_b²)/6` of the potential along the short path). `|K|² = 1/(2π sin 1) = 0.18914`.

Both kernels are Gaussians in `x_b` of constant modulus that start as delta functions. The free modulus `1/√(2πt)` only decreases, since free paths fan out forever; the oscillator's `1/√(2π|sin t|)` falls and rises again, as the restoring force bends the fan of paths back together.

#### Exercises

**Exercise 8.10.** Derive `S_cl` for the oscillator from `x_cl(s) = [x_a sin ω(t − s) + x_b sin ωs]/sin ωt`, and check that it tends to the free action `m(x_b − x_a)²/(2t)` as `ω → 0`.

<details><summary>Answer</summary>

Integrate by parts: `S = ∫(½mẋ² − ½mω²x²)ds = [½mxẋ]₀ᵗ − ½m∫x(ẍ + ω²x)ds = ½m[x_bẋ(t) − x_aẋ(0)]`. From the path, `ẋ(0) = ω(x_b − x_a cos ωt)/sin ωt` and `ẋ(t) = ω(x_b cos ωt − x_a)/sin ωt`. Then `S = (mω/(2 sin ωt))[(x_a² + x_b²) cos ωt − 2x_a x_b]`. As `ω → 0`, `sin ωt ≈ ωt` and `cos ωt ≈ 1 − ω²t²/2`, so `S → m(x_a − x_b)²/(2t)`.

</details>

**Exercise 8.11.** For `t = 4 > π`, evaluate the quadratic part of the action for the fluctuation `η = a sin(πs/t)`. What does its sign say about the classical path?

<details><summary>Answer</summary>

`S[η] = (a²/2)∫₀ᵗ[(π/t)² cos²(πs/t) − sin²(πs/t)]ds = (a²t/4)[(π/t)² − 1]`. At `t = 4` this is `(π²/16 − 1)a² = −0.3831a²`. It is negative: along this direction the classical path is a *maximum* of the action, not a minimum. Past `t = π` one direction turns negative, past `2π` a second (Exercise 8.16).

</details>

**Exercise 8.12.** Explain why the fluctuation factor `A(t)` is independent of `x_a` and `x_b` for a quadratic Lagrangian but not for `V = x⁴`.

<details><summary>Answer</summary>

For a quadratic Lagrangian `S[x_cl + η]` stops at second order, with constant coefficients of `η̇²` and `η²`. For `V = x⁴` the expansion has the terms `6x_cl²η²`, `4x_clη³` and `η⁴`. The quadratic term then depends on the end points, and the higher terms make the integral non-Gaussian. The semiclassical approximation of Section 8.4.1 keeps only the quadratic term.

</details>

### 8.2.2 Slicing the Oscillator

What does the sliced path integral give for finite `N`?

#### An O(ε²) Error

For `V = ½mω²x²` the slice exponent is quadratic, so `time_sliced_kernel` composes the slices exactly, now with `a_s = c_s = m/(2ε) − εmω²/4` and `b_s = m/(2ε)`. The only error left is the one made by the symmetric split itself.

**Example 8.9** (Slicing the oscillator: an O(eps^2) error). At `x_a = 0.3`, `x_b = −0.5`, `t = 1`, the program compares the sliced kernel with Mehler's, and with the Mehler kernel of a "lattice oscillator" explained in the next topic:

```text
--- Example 8.9: Slicing the oscillator: an O(eps^2) error
oscillator, omega = 1, t = 1: Mehler K = +0.38208135 -0.20773251i
     N    |K_N - K_Mehler|    ratio    |K_N - K_lattice|
    10    3.9708e-04                 below 1e-12
    20    9.9232e-05        4.0015   below 1e-12
    40    2.4806e-05        4.0004   below 1e-12
    80    6.2012e-06        4.0001   below 1e-12
   160    1.5503e-06        4.0000   below 1e-12
Richardson (4 K_160 - K_80)/3 = +0.38208135 -0.20773251i,  |error| 2.0e-11
```

Each doubling of `N` divides the error by 4.000: the global `O(ε²)` of Example 8.3, now as the convergence law of a path integral. Richardson extrapolation (the computational-physics book, §1.3.2) removes it: `(4K₁₆₀ − K₈₀)/3` matches Mehler to `2 × 10⁻¹¹`.

#### The Lattice Oscillator Behind the Slices

The last column of Example 8.9 says something stronger than convergence: at every `N`, the sliced kernel is *exactly* a Mehler kernel, with a slightly different frequency `ω̃` and mass `M`. The reason is that one slice already has the Mehler form. Its exponent is

    (i/ħ)[(m/(2ε) − εmω²/4)(x² + y²) − (m/ε)xy],

and Mehler's kernel for time `ε`, frequency `ω̃` and mass `M` has the exponent `(iMω̃/(2ħ sin ω̃ε))[(x² + y²) cos ω̃ε − 2xy]`. Matching the `xy` terms gives `Mω̃/sin ω̃ε = m/ε`, and matching the `x² + y²` terms then gives

    cos ω̃ε = 1 − ω²ε²/2,     M = m sin(ω̃ε)/(ω̃ε).

The prefactors agree as well: `Mω̃/sin ω̃ε = m/ε`. So one slice is the exact propagator of a slightly different oscillator for time `ε`. Mehler kernels compose exactly, so `N` slices give the exact propagator of that oscillator for time `Nε = t`:

    K_N = K_Mehler(ω̃, M; t).

The sliced path integral is the exact answer for a neighbouring oscillator. Expanding `arccos(1 − u²/2) = u + u³/24 + …` gives `ω̃ = ω(1 + ω²ε²/24 + …)`, and `M = m(1 − ω²ε²/6 + …)`. The error of the path integral is the difference between two Mehler kernels whose parameters differ by `O(ε²)`.

This is the shadow Hamiltonian of a symplectic integrator again: the method solves a nearby problem exactly, as a flat map is an exact picture of a slightly distorted Earth.

**Example 8.10** (The lattice oscillator behind the slices). The program prints `ω̃ − 1` and `M − 1` against their leading terms, and then predicts the error constant of Example 8.9 from them: `K_N − K ≈ ε²(∂K/∂ω/24 − ∂K/∂m/6)`, with the derivatives of `mehler_kernel` by finite differences:

```text
--- Example 8.10: The lattice oscillator behind the slices
   N    omega~ - 1     eps^2/24       M - 1          -eps^2/6
   10   4.171361e-04   4.166667e-04   -1.667223e-03   -1.666667e-03
   20   1.041960e-04   1.041667e-04   -4.167014e-04   -4.166667e-04
   40   2.604350e-05   2.604167e-05   -1.041688e-04   -1.041667e-04
predicted K_N - K = eps^2 (dK/domega/24 - dK/dm/6) = eps^2 (-0.039523 -0.003609i)
measured (K_160 - K) N^2                           =       (-0.039523 -0.003609i)
|coefficient| = 0.039688  -> |K_N - K| ~ 0.0397/N^2
```

The two shifts predict the complex error constant to all six printed digits: `|K_N − K| ≈ 0.0397/N²`, which explains Example 8.9.

#### Exercises

**Exercise 8.13.** Derive `ω̃ = ω(1 + ω²ε²/24 + …)` and `M = m(1 − ω²ε²/6 + …)` from `cos ω̃ε = 1 − ω²ε²/2`.

<details><summary>Answer</summary>

Write `u = ωε` and `θ = ω̃ε`, so `cos θ = 1 − u²/2`. Then `2 sin²(θ/2) = u²/2`, so `θ = 2 arcsin(u/2) = u + u³/24 + …`, and `ω̃ = ω(1 + u²/24 + …)`. Next `sin θ = √(1 − cos²θ) = u√(1 − u²/4)`, so `M = m sin θ/θ = m√(1 − u²/4)/(1 + u²/24 + …) = m(1 − u²/8 − u²/24 + …) = m(1 − u²/6 + …)`. Example 8.10 shows both.

</details>

**Exercise 8.14.** Predict `|K_N − K|` at `N = 320` from Example 8.9, then check with `time_sliced_kernel`.

<details><summary>Answer</summary>

The error is `0.0397/N²`, or one quarter of the `N = 160` value: `1.5503 × 10⁻⁶/4 = 3.8758 × 10⁻⁷`. The program finds `3.8757 × 10⁻⁷`.

</details>

### 8.2.3 Caustics and the Maslov Phase

Mehler's prefactor `1/√(sin ωt)` diverges at `ωt = π` and needs a branch beyond it.

#### Half a Period Is a Parity Flip

Every classical oscillator returns to the mirror image of its starting point after half a period, whatever its initial velocity: `x(π/ω) = −x(0)`. All the classical paths that leave `x_a` meet again at `−x_a`. A point where a family of trajectories from one source refocuses is a **focal point**, and the envelope of such a family is a **caustic**, the bright curve inside a coffee cup where reflected light rays crowd together.

Quantum mechanics shows the same focusing exactly. In the energy basis `e^{−iHt/ħ}` multiplies `|n⟩` by `e^{−iω t(n+½)}`. At `ωt = π` this is `e^{−iπ(n+½)} = −i(−1)ⁿ`, and `(−1)ⁿ` is the parity of `|n⟩`. Therefore

    e^{−iHπ/ω} = −iP,     ψ(x, π/ω) = −iψ(−x),

for *every* initial state, with the parity `P` of [§2.2.2](02-time-reversal.md#222-parity). The kernel at that instant is `−iδ(x_b + x_a)`: the oscillator acts as a lens, forming a perfect inverted image.

**Example 8.11** (Half a period is a parity flip). The program evolves an arbitrary lopsided packet `e^{−(x−2)²}(1 + 0.3x)` on an 800-point grid of `[−10, 10]` with the core's `evolve`, for `t = π`, and compares with `−iψ(−x)`:

```text
--- Example 8.11: Half a period is a parity flip
grid: 800 points on [-10, 10], h = 0.02497; packet exp(-(x - 2)^2)(1 + 0.3 x)
|<-i psi(-x)|psi(pi)>| = 1.00000   phase of <psi(-x)|psi(pi)> = -0.4996 pi
grid levels E_0..E_3: 0.499981, 1.499903, 2.499747, 3.499513
exp(-i pi (n + 1/2)), n = 0..5: -i, +i, -i, +i, -i, +i
```

The overlap is 1 to five digits and the phase is `−0.4996π`. The residue is the grid: its levels lie slightly below `n + ½` (the quantum mechanics book, §5.4.1).

#### The Phase Past Each Focal Point

For `π < ωt < 2π`, `sin ωt < 0`, and the prefactor needs a branch of the square root. The answer, which the time-sliced integral supplies, is

    K = √(mω/(2πħ|sin ωt|)) e^{−iπ/4 − iπν/2} e^{iS_cl/ħ},     ν = ⌊ωt/π⌋,

where `ν` is the number of focal points the classical paths have passed, the **Maslov index**. Each focal point costs a phase of `−π/2`. This is what `mehler_kernel` implements. In the WKB analysis of Chapter 7 each smooth turning point contributes the same `−π/2`, and the two of a period give the `½` in the Bohr–Sommerfeld rule `(n + ½)h`.

In `time_sliced_kernel` each Fresnel integral contributes `√(iπħ/A)` with the principal root. As `t` grows past `π/ω`, one coefficient `A` in the chain changes sign, and the root switches from `e^{+iπ/4}√(π/|A|)` to `e^{−iπ/4}√(π/|A|)`, a jump of exactly `−π/2`, precisely as in Example 8.2. Exercise 8.16 counts these sign changes.

**Example 8.12** (The Maslov phase past each focal point). The program computes the phase of `K_N e^{−iS_cl}` for `N = 400` slices at six times and compares with `−¼ − ν/2` (in units of `π`):

```text
--- Example 8.12: The Maslov phase past each focal point
   t     nu   arg(K_N e^{-iS_cl})/pi (N = 400)   Mehler -1/4 - nu/2   |K_N - K|
  1.0    0    -0.25000                         -0.25              2.5e-07
  3.0    0    -0.25000                         -0.25              2.4e-05
  3.3    1    -0.75000                         -0.75              3.5e-05
  4.0    1    -0.75000                         -0.75              6.2e-06
  5.0    1    -0.75000                         -0.75              2.5e-06
  7.0    2    -1.25002                         -1.25              5.1e-05
```

The sliced product steps from `−π/4` to `−3π/4` between `t = 3` and `t = 3.3`, across `π`, and to `−5π/4` across `2π`, by itself. At `t = 4` it agrees with the `ν = 1` Mehler kernel to `6.2 × 10⁻⁶`. The errors are larger next to the caustics, where `|K|` is large.

#### Exercises

**Exercise 8.15.** Show that the oscillator kernel at `ωt = 2π` is `−δ(x_b − x_a)`. Why is the overall sign physical?

<details><summary>Answer</summary>

`e^{−iH·2π/ω}|n⟩ = e^{−2πi(n+½)}|n⟩ = −|n⟩` for every `n`, so `U = −1` and `K = −δ(x_b − x_a)`. As a global phase the sign is unobservable, but in an interferometer whose other arm does not oscillate the `−1` (two Maslov phases of `−π/2`) shifts the fringes by half a spacing. A spin-½ particle shows the same sign after a rotation by `2π` (Example 2.5 in [§2.1.2](02-time-reversal.md#212-generators-translations-and-rotations)).

</details>

**Exercise 8.16.** The sliced action of the oscillator with fixed ends is a quadratic form in `x₁, …, x_{N−1}`. Show that its Hessian is `(1/ε)tridiag(−1, 2, −1) − ε·1`, and count its negative eigenvalues at `t = 1, 4, 7` with `N = 400`.

<details><summary>Answer</summary>

Each interior point appears in two kinetic terms, giving `2/ε` on the diagonal and `−1/ε` beside it, and in two potential terms of weight `ε/2`, giving `−ε` on the diagonal. The eigenvalues are `(2/ε)(1 − cos(kπ/N)) − ε`, negative when `kπ/N < ω̃ε`, that is, for `k < ω̃t/π`. The program counts 0, 1 and 2 at `t = 1, 4, 7`, equal to `ν`. Each negative direction gives its Fresnel integral `e^{−iπ/4}` instead of `e^{+iπ/4}`: the Maslov index is the Morse index, the number of ways in which the classical path fails to be a minimum.

</details>
