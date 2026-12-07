## 2.2 Klein–Gordon from Masses and Springs

The mattress of §2.1 was a picture. This sub chapter makes it a model the
computer can solve exactly: a one-dimensional chain of masses and springs
whose continuum limit is the Klein–Gordon field. The chain is the course's
central device. Its normal modes are the field's plane waves, its lattice
spacing is an ultraviolet cutoff, and Chapter 3 quantizes it oscillator by
oscillator.

### 2.2.1 The Chain as a Discretized Field

We discretize space and keep time continuous. The result is an ordinary
mechanical system with `N` coordinates, whose equations of motion are a
matrix equation.

#### Masses, Springs and the Lattice Lagrangian

Place sites at `x_j = ja`, `j = 0, 1, …, N − 1`, on a ring of length
`L = Na` (site `N` is site `0` again). At each site sits a mass equal to
`a`, the mass of a length `a` of a field with unit mass per length, and its
displacement is `φ_j(t)`. Each mass is joined to its two neighbours by
springs of stiffness `1/a`, and tied to its rest position by a spring of
stiffness `am²`. The Lagrangian is kinetic minus potential energy,

    L = a Σ_j [ ½φ̇_j² − (φ_{j+1} − φ_j)²/(2a²) − ½m²φ_j² ].

The middle term is `½(1/a)(φ_{j+1} − φ_j)²`, the energy of a stretched
neighbour spring, written with the overall factor `a` pulled out. Why
stiffness `1/a`? Halving the spacing puts two springs in series where one
was, and two springs in series are half as stiff, so a fixed physical
length of chain keeps the same stiffness only if each spring is twice as
stiff: stiffness `∝ 1/a`. This is what a string under unit tension does.

Now let `a → 0` at fixed `L`. Three replacements turn the chain into the
field:

    a Σ_j  →  ∫ dx,     (φ_{j+1} − φ_j)/a  →  ∂_xφ,     φ_j(t)  →  φ(t, x_j),

and `L` becomes `∫dx [½φ̇² − ½(∂_xφ)² − ½m²φ²]`, the Klein–Gordon Lagrangian
in one space dimension. Lagrange's equation for site `j`, with
`∂L/∂φ̇_j = aφ̇_j`, gives

    φ̈_j = (φ_{j+1} − 2φ_j + φ_{j−1})/a² − m²φ_j.

The second difference on the right is the lattice version of `∂_x²φ`, and
the equation is the Klein–Gordon equation with the derivative replaced by a
difference. Writing all `N` equations at once, `φ̈ = −Kφ`, defines the
stiffness matrix `K`, with `2/a² + m²` on the diagonal and `−1/a²` for each
neighbour. The module builds it:

```python
def lattice_kg_stiffness(n, a, m, periodic=True):
    eye = np.eye(n)
    if periodic:
        hops = np.roll(eye, 1, axis=0) + np.roll(eye, -1, axis=0)
    else:
        hops = np.eye(n, k=1) + np.eye(n, k=-1)
    return (2.0 / a**2 + m**2) * eye - hops / a**2
```

The two `np.roll` terms put the `−1/a²` entries next to the diagonal and in
the two corners, which join site `N − 1` to site `0`. Building `K` from
rolled identity matrices, rather than writing the corners by hand, makes
it correct even for rings of one or two sites, as the next example shows.

**Example 2.5** (The stiffness matrix of a small ring). For `N = 4`,
`a = 0.5`, `m = 1` the diagonal is `2/a² + m² = 9` and the neighbour entries
are `−1/a² = −4`. The program prints `K`, its eigenvalues, and those of the
rings with `N = 2` and `N = 1`:

```text
--- Example 2.5: The stiffness matrix of a small ring
K for N = 4, a = 0.5, m = 1 (phi'' = -K phi):
    +9.0   -4.0   +0.0   -4.0
    -4.0   +9.0   -4.0   +0.0
    +0.0   -4.0   +9.0   -4.0
    -4.0   +0.0   -4.0   +9.0
eigenvalues omega^2: 1.000000  9.000000  9.000000  17.000000  ; 1 + 16 sin^2(ka/2): 1.000000  9.000000  9.000000  17.000000
N = 2: eigenvalues 1.000000, 17.000000  (m^2 and m^2 + 4/a^2);  N = 1: 1.000000  (m^2)
```

The eigenvalues are `ω²`. The lowest, `1 = m²`, belongs to the uniform
motion, in which all masses move together and only the mass springs act.
The highest, `17 = m² + 4/a²`, belongs to the alternating motion `+, −, +, −`,
in which every neighbour spring is stretched as far as it can be. The
middle pair is degenerate, two waves of the same `|k|` running in opposite
directions. On a ring of two sites, each site has the *same* neighbour on
both sides, so the bond counts twice (`−8` off the diagonal), and the
alternating mode still has `ω² = 1 + 16 = 17`. On a ring of one site there
are no springs between sites at all, and `K = m²`.

#### The Lattice Laplacian

The second difference `(φ_{j+1} − 2φ_j + φ_{j−1})/a²` is the lattice
Laplacian, `qft.lattice_laplacian(phi, a)`, again built with `np.roll`.
Its key property is that lattice plane waves are its exact eigenvectors.
Insert `φ_j = e^{ikx_j}`:

    (e^{ika} − 2 + e^{−ika})/a² · e^{ikx_j} = −(2/a)² sin²(ka/2) · e^{ikx_j},

using `e^{ika} + e^{−ika} − 2 = 2cos(ka) − 2 = −4 sin²(ka/2)`. In the
continuum, `∂_x² e^{ikx} = −k² e^{ikx}`. The lattice replaces `k²` by

    (2/a)² sin²(ka/2) = k² (sin(ka/2)/(ka/2))² = k² [1 − (ka)²/12 + (ka)⁴/360 − …].

For `ka ≪ 1` the two agree, and the relative discrepancy starts at
`−(ka)²/12`. The computational-physics book calls `(2/a) sin(ka/2)` the *modified
wavenumber* of the second difference (its §1.3.2); the field theory
inherits it unchanged.

**Example 2.6** (The lattice Laplacian of a plane wave). The program applies
`qft.lattice_laplacian` to `e^{ikx_j}` on a ring of 20 sites with
`a = 0.5` and `k = 6π/L`, and divides by the wave:

```text
--- Example 2.6: The lattice Laplacian of a plane wave
N = 20, a = 0.5, k = 6 pi/L = 1.884956
  (lattice Laplacian of e^(ikx))/e^(ikx) = -3.29771798  at every site (spread < 1e-12)
  -(2/a)^2 sin^2(ka/2)                  = -3.29771798
  continuum -k^2                        = -3.55305758
  relative difference -0.071865;  -(ka)^2/12 = -0.074022,  -(ka)^2/12 + (ka)^4/360 = -0.071830
```

The ratio is the same at every site, to rounding: the plane wave is an
eigenvector. Its eigenvalue is `7.2%` smaller in magnitude than `−k²`,
because `ka = 0.94` is not small. The first term of the series accounts for
almost all of it, and the second brings it within `3.5 × 10⁻⁵`, the size of
the next term, `(ka)⁶/20160`. The lattice systematically underestimates the
curvature of short waves: a difference across a distance `a` cannot see
wiggles finer than `a`.

#### Exercises

**Exercise 2.7.** Derive the lattice equation of motion from `L` by
computing `∂L/∂φ_j`. Which two terms of the sum over neighbours contain
`φ_j`?

<details><summary>Answer</summary>

`φ_j` appears in `(φ_{j+1} − φ_j)²` and `(φ_j − φ_{j−1})²`. So
`∂L/∂φ_j = a[(φ_{j+1} − φ_j)/a² − (φ_j − φ_{j−1})/a² − m²φ_j]`, and with
`d/dt(∂L/∂φ̇_j) = aφ̈_j` the factor `a` cancels:
`φ̈_j = (φ_{j+1} − 2φ_j + φ_{j−1})/a² − m²φ_j`.

</details>

**Exercise 2.8.** With fixed (Dirichlet) ends, `φ_0 = φ_{N+1} = 0`, the
`N` interior sites have modes `sin(jπn/(N + 1))`. Show that
`ω_n² = m² + (2/a)² sin²(nπ/(2(N + 1)))`, `n = 1, …, N`, and check it with
`qft.lattice_kg_stiffness(9, 1.0, 1.0, periodic=False)`.

<details><summary>Answer</summary>

The sine is a superposition of `e^{±ikx_j}` with `k = nπ/((N + 1)a)`, and
both are eigenvectors of the second difference with the same eigenvalue
`−(2/a)² sin²(ka/2)`; the sine vanishes at both ends. For `N = 9`, `a = 1`
the frequencies run from `1.047801` (`n = 1`) to `2.214072` (`n = 9`), and
the program confirms all nine against the formula. The comparison of fixed
and periodic chains is the computational-physics book's §4.2.1.

</details>

### 2.2.2 Normal Modes and the Lattice Dispersion Relation

`K` is a real symmetric matrix, so it has `N` real eigenvalues `ω²` and
orthogonal eigenvectors, the normal modes. Each mode oscillates on its own
at its own frequency, and every motion of the chain is a superposition of
them. That is the sentence that makes field theory possible: a field is a
collection of independent oscillators.

#### Plane Waves on a Ring

On a ring every site looks the same; the system is invariant under the
shift `j → j + 1`. `K` commutes with the shift, and the eigenvectors of the
shift are the lattice plane waves `e^{ikx_j}`, with `e^{ikL} = 1` so that
going around the ring returns the same value. The allowed wavenumbers are

    k = 2πn/L,     n = −N/2 + 1, …, N/2   (N even),

`N` of them, one per degree of freedom. By the previous topic each is an
eigenvector of `K`, and inserting `φ_j ∝ e^{i(kx_j − ωt)}` into
`φ̈ = −Kφ` gives the lattice dispersion relation

    ω² = m² + (2/a)² sin²(ka/2).

`qft.lattice_kg_dispersion(k, a, m)` evaluates it. The waves `+k` and `−k`
have the same frequency, so the modes come in degenerate pairs, except
`k = 0` and the zone-edge mode `k = π/a`, which are their own partners.
Matrices that commute with a cyclic shift are *circulant*, and the discrete
Fourier transform diagonalizes all of them at once (the
computational-physics book, §4.3.1). Diagonalizing `K` numerically is
therefore a check, not a necessity, but it is a good one: it does not know
about Fourier.

**Example 2.7** (All the modes of a ring). The program diagonalizes `K` for
`N = 20`, `a = 0.5`, `L = 10`, `m = 1` with `np.linalg.eigvalsh`, sorts the
frequencies, and compares them with the formula. A few modes (the column
`j` is the mode number `n`):

```text
--- Example 2.7: All the modes of a ring
N = 20, a = 0.5, m = 1: sqrt(eigenvalues of K) against the dispersion formula
   j   k = 2 pi j/L   omega (eigen)   omega (formula)   sqrt(k^2 + m^2)
   0     0.000000     1.00000000       1.00000000       1.00000000
   2     1.256637     1.58992580       1.58992580       1.60596909
   4     2.513274     2.55496850       2.55496850       2.70491161
   6     3.769911     3.38705417       3.38705417       3.90028593
   8     5.026548     3.93346361       3.93346361       5.12505486
  10     6.283185     4.12310563       4.12310563       6.36226513
max |eigen - formula| over all 20 modes < 1e-13
```

The eigenvalues and the formula agree for all 20 modes to rounding error. The
last column shows how the lattice and the continuum part company. For the
longest waves they agree to 1%; at the zone edge, `n = 10`, the lattice
frequency is `√17 = 4.12`, while a continuum wave of the same `k` would have
`6.36`. Plotted against `k` (the notebook's first figure), the lattice
curve starts on top of the continuum hyperbola `√(k² + m²)` and bends below
it, flattening to zero slope at `k = π/a`.

#### The Continuum Limit and Its a² Error

Fix a physical wavenumber `k` and shrink `a`. Expanding the sine,

    ω² = m² + k² − k⁴a²/12 + O(a⁴),

so with `ω_c = √(k² + m²)` the continuum frequency,

    ω/ω_c − 1 ≈ −k⁴a²/(24ω_c²).

The error is second order in `a`, falls by 4 each time `a` is halved, and is
always negative: the lattice is "soft" for short waves. The mode must be
followed at fixed `k`, not fixed index. On a ring of fixed length `L`, the
mode `k = 6π/L` is always the third pair, `n = ±3`, however many sites the
ring has.

**Example 2.8** (The a² convergence of one mode). The program follows the
mode `k = 6π/L` on rings of `N = 20, 40, 80` sites, `L = 10`, taking the
sixth-lowest eigenvalue (after `n = 0` and the pairs `±1`, `±2`):

```text
--- Example 2.8: The a^2 convergence of one mode
mode k = 6 pi/L = 1.884956; continuum omega = sqrt(k^2 + m^2) = 2.133789
    N      a     omega_3 (eigen)   omega_3/omega - 1   -k^4 a^2/(24 omega^2)
    20  0.500     2.07309382       -2.84450e-02          -2.88822e-02
    40  0.250     2.11844075       -7.19318e-03          -7.22055e-03
    80  0.125     2.12994136       -1.80343e-03          -1.80514e-03
error ratios N = 20/40: 3.9544,  N = 40/80: 3.9886
N = 80: error / leading term = 0.9991
```

The ratio of successive errors approaches 4, the signature of an `a²`
error, and at `N = 80` the leading term accounts for the error to 0.1%. The
ratio at the coarser pair, 3.954, is further from 4 because the
`O(a⁴)` term still matters when `ka = 0.94`. This is the same halving test
that the computational-physics book uses to measure the order of a
difference formula, now applied to a frequency.

#### The Brillouin Zone and the Ultraviolet Cutoff

A lattice cannot carry arbitrarily short waves. The wavenumbers `k` and
`k + 2π/a` give the same values at every site, `e^{i(k + 2π/a)ja} = e^{ikja}`,
so only the band `−π/a < k ≤ π/a` is distinct. This band is the *Brillouin
zone*, and `π/a` is the largest wavenumber the lattice can represent, the
same idea as the Nyquist frequency of a sampled signal. At the zone edge
the frequency reaches its maximum,

    ω_max = √(m² + 4/a²),

and the group velocity `dω/dk = sin(ka)/(aω)` vanishes: the alternating
pattern `+, −, +, −` is a standing wave that carries no energy anywhere.

In field-theory language the lattice is an *ultraviolet cutoff*, or
*regulator*. A continuum field has modes of every `k`, up to infinity, and
sums over all of them can diverge. Chapter 3 meets the first such sum, the
zero-point energy `Σ ½ω_k`. On the lattice the sum is finite because there
are only `N` modes, and the question becomes how the answer behaves as
`a → 0`. Physics at wavelengths much longer than `a` should not care about
the cutoff; physics near the cutoff is an artefact of the lattice. A
second course in quantum field theory makes this division the basis of
renormalization.

**Example 2.9** (The Brillouin zone is an ultraviolet cutoff). The program
compares the largest eigenvalue of `K` with `√(m² + 4/a²)` and with the
continuum frequency at the same `k = π/a`, and differentiates the
dispersion relation at the zone edge:

```text
--- Example 2.9: The Brillouin zone is an ultraviolet cutoff
    N      a     k_max = pi/a   omega_max (eigen)   sqrt(m^2 + 4/a^2)   sqrt(k_max^2 + m^2)
    20  0.500      6.28319        4.123106           4.123106            6.362265
    40  0.250     12.56637        8.062258           8.062258           12.606097
    80  0.125     25.13274       16.031220          16.031220           25.152628
group velocity |d omega/dk| at the zone edge (a = 0.125) < 1e-6
pion with a = 0.1/m: a = 0.14138 fm, cutoff pi/a = 4384.7 MeV
```

The maximum frequency grows like `2/a`, the continuum value at the same `k`
like `π/a`. Their ratio, `2/π = 0.64` for `ma ≪ 1`, says that near the
cutoff the lattice is badly wrong, however fine it is. What improves as
`a → 0` is that the wrong region moves to ever shorter wavelengths. For a
pion field on a lattice with `a = 0.1/m = 0.14 fm`, the cutoff `π/a` is
`4.4 GeV`, far above the pion mass; lattice QCD computations use spacings
of this order.

#### Exercises

**Exercise 2.9.** Predict `ω_3/ω − 1` for `N = 160` from Example 2.8,
then check it.

<details><summary>Answer</summary>

The error is `∝ a²`, so a quarter of the `N = 80` value:
`−1.80343 × 10⁻³/4 = −4.5086 × 10⁻⁴`. The eigenvalue gives `−4.5118 × 10⁻⁴`;
the small difference is the `O(a⁴)` term, which falls by 16, not 4.

</details>

**Exercise 2.10.** Show that the lattice group velocity is
`dω/dk = sin(ka)/(aω)`, and evaluate it for `k = 6π/L` at `a = 0.5`.
Compare with the continuum `k/ω`.

<details><summary>Answer</summary>

Differentiate `ω² = m² + (4/a²) sin²(ka/2)`:
`2ω dω/dk = (4/a²) · 2 sin(ka/2) cos(ka/2) · (a/2) = (2/a) sin(ka)`. At
`a = 0.5` this gives `0.780492`, against the continuum `0.883384`: lattice
waves travel too slowly, and the error grows towards the zone edge, where
the velocity is zero.

</details>

**Exercise 2.11.** A ring of `N` sites has `N` modes. Explain, without
computing, why `ω_max` depends on `a` but not on `N` or `L`, while the
spacing between neighbouring `k` values depends on `L` but not on `a`.

<details><summary>Answer</summary>

The zone edge `π/a` is set by the shortest distance the lattice can
resolve, so `ω_max = √(m² + 4/a²)` knows only `a`. The allowed `k = 2πn/L`
are set by fitting whole waves around the ring, so their spacing `2π/L`
knows only `L`. The continuum limit sends `a → 0` (no cutoff); the infinite
volume limit sends `L → ∞` (a continuous `k`). They are separate limits,
and a field theory needs both.

</details>

