# Chapter 9 — Angular Momentum in Three Dimensions

The world has three dimensions, and almost everything in it turns: electrons around nuclei, molecules about their centres of mass, nuclei about their own axes. The quantity that rotations conserve, angular momentum, labels nearly every state an experiment meets. The letters s, p, d, f of chemistry are angular-momentum quantum numbers, and so are the shells of the periodic table, the rotational lines of molecules and the magic numbers of nuclei.

This chapter builds angular momentum in an unusual order. It starts from three commutation relations, the only input, and derives from them the full spectrum and the matrices of every component for every allowed size. Only then does it turn to orbital angular momentum `L = r × p`, whose eigenfunctions are the spherical harmonics `Y_l^m(θ, φ)`, and to central potentials `V(r)`, where the three-dimensional Schrödinger equation collapses to the one-dimensional problem of [Chapter 4](04-square-wells.md#441-the-grid-hamiltonian-in-a-box) on a half-line with one new term. It ends by correcting a picture every student draws: angular momentum as an arrow precessing on a cone.

You will be able to derive the angular-momentum spectrum from the commutators, build the matrices for any `j` with `angular_momentum_matrices`, evaluate and check spherical harmonics with `spherical_harmonic` and `spherical_harmonic_gram`, solve a radial equation with `radial_levels_uniform`, and say exactly what the vector model gets right. Spin one-half ([Chapter 8](08-spin.md)) turns out to be the smallest case of the algebra, and the radial equation built here is the one [Chapter 10](10-hydrogen.md#1012-the-radial-equation-for-the-coulomb-potential) solves for hydrogen.

Units: angular momenta are in units of `ħ`, so a matrix eigenvalue `1` means `ħ`. [Sub chapter 9.3](#93-central-potentials-and-the-radial-equation) uses `ħ = m = 1`, and the oscillator also `ω = 1`. The program `book/examples/ch09.py` produces and checks every number quoted below; the notebook `notebooks/ch09-angular-momentum.ipynb` draws the plots described here in words.

## 9.1 The Angular-Momentum Algebra

The quantum versions of the three components of angular momentum refuse to commute. This sub chapter derives their commutators from `[x, p] = iħ`, shows that the ladder they generate must stop at both ends, and turns the result into matrices for any allowed size.

### 9.1.1 Orbital Angular Momentum and Its Commutators

Quantum mechanics keeps the classical `L = r × p` and replaces `r` and `p` by operators. Everything else follows from what that does to the commutators.

#### Angular Momentum as an Operator

In components,

    L_x = y p_z − z p_y,      L_y = z p_x − x p_z,      L_z = x p_y − y p_x.

Each term pairs a coordinate with the momentum along a *different* axis, and `[y, p_z] = 0`, so the order of the factors does not matter and each component is Hermitian. With `p = −iħ∇` from [Chapter 3](03-uncertainty.md#321-the-momentum-operator),

    L_z = −iħ (x ∂/∂y − y ∂/∂x),

and the others follow by cycling `x → y → z → x`. The bracket `x ∂_y − y ∂_x` is the derivative along the circle `x² + y² = const`: `L_z` measures how a function changes when it is turned about the `z` axis.

To watch an operator act, choose a space it maps into itself. Each `L_i` is a coordinate times a derivative, so it maps polynomials of degree `d` in `x, y, z` to polynomials of degree `d`. On such a space `L_i` is a small matrix with no discretization error at all: differentiating a monomial is integer arithmetic.

**Example 9.1** (L_z on the first-degree polynomials). With `ħ = 1`, `L_z x = −i(−y)·1 = iy`, `L_z y = −ix` and `L_z z = 0`. So `L_z(x + iy) = iy + x = x + iy`, an eigenvalue `+1`, and `L_z(x − iy) = −(x − iy)`:

```text
--- Example 9.1: L_z on the first-degree polynomials
basis x, y, z; L_z = -i(x d/dy - y d/dx), hbar = 1
L_z matrix in this basis:
  +0+0i  +0-1i  +0+0i
  +0+1i  +0+0i  +0+0i
  +0+0i  +0+0i  +0+0i
  L_z (x + iy) = +1 x (x + iy)
  L_z (z) = +0 x (z)
  L_z (x - iy) = -1 x (x - iy)
```

Since `x ± iy = ρ e^{±iφ}`, the eigenfunctions are the functions that wind once around the axis, forwards or backwards; `z` does not wind. The eigenvalues `+ħ, 0, −ħ` are the three `m` values of `l = 1`, met again in Example 9.6 and in the harmonics `Y_1^m`.

#### The Commutation Relations

Expand `[L_x, L_y] = [y p_z − z p_y, z p_x − x p_z]`. Two of the four terms commute; the other two give

    [y p_z, z p_x] = y [p_z, z] p_x = −iħ y p_x,      [z p_y, x p_z] = x p_y [z, p_z] = iħ x p_y,

whose sum is `iħ L_z`. Cycling the indices,

    [L_i, L_j] = iħ ε_ijk L_k,

where `ε_ijk` is `+1` for a cyclic order of `x, y, z`, `−1` for an anticyclic one and 0 if an index repeats. The `iħ` of `[x, p]` has propagated into the rotations.

There is a classical shadow. Turn a book 90° about `x` and then 90° about `y`, and it ends up differently than with the opposite order. Rotations about different axes do not commute, and the commutator of two small rotations is a small rotation about the third axis. The quantum relations say the same of the generators of rotations.

**Example 9.2** (The commutators, exactly, on polynomials). The program builds `L_x, L_y, L_z` on the `(d + 1)(d + 2)/2` monomials of degree `d ≤ 4`:

```text
--- Example 9.2: The commutators, exactly, on polynomials
 degree  dimension  max|[L_i, L_j] - i eps_ijk L_k|
   1         3        0.0
   2         6        0.0
   3        10        0.0
   4        15        0.0
```

The error is zero, not merely small, because every entry is a small integer times `i`. The algebra holds on finite polynomial spaces. Unlike `[x, p] = iħ`, which no finite matrices satisfy, angular momentum fits into finite matrices perfectly well.

#### Compatible Observables

No two components commute, so no state (other than `L = 0`) has sharp values of two of them. But the squared length `L² = L_x² + L_y² + L_z²` commutes with all three. Using `[AB, C] = A[B, C] + [A, C]B`, the `L_x²` term of `[L², L_z]` gives `−iħ(L_xL_y + L_yL_x)` and the `L_y²` term gives `+iħ(L_yL_x + L_xL_y)`; they cancel. So the largest compatible set is `L²` and one component, by convention `L_z`, and their common eigenstates carry two labels, as the compatible observables of [Chapter 3](03-uncertainty.md#331-commutators) share a basis.

**Example 9.3** (L² and L_z on second-degree polynomials). On `x², y², z², xy, yz, zx`:

```text
--- Example 9.3: L^2 and L_z on second-degree polynomials
L^2 eigenvalues on the 6 monomials of degree 2: 0 6 6 6 6 6
L^2 (x^2 + y^2 + z^2) = 0   max|[L^2, L_z]| = 0
```

Six functions split into one with `L² = 0` and five with `L² = 6ħ²`. The single one is `r²`, unchanged by every rotation. The five, such as `xy` and `3z² − r²`, are the `d` orbitals of chemistry, with `6 = l(l + 1)` for `l = 2` and `5 = 2l + 1`. In general degree `d` contains `l = d, d − 2, …`, because each factor `r²` uses up two degrees without adding angular structure.

#### Exercises

**Exercise 9.1.** Show from `[L_i, L_j] = iħ ε_ijk L_k` alone that `[L², L_x] = 0`.

<details><summary>Answer</summary>

`[L_y², L_x] = −iħ(L_yL_z + L_zL_y)` and `[L_z², L_x] = iħ(L_zL_y + L_yL_z)` cancel, and `[L_x², L_x] = 0`. Only the commutators were used, so the result holds for spin and any other angular momentum.

</details>

**Exercise 9.2.** Show that `[L_z, x] = iħy`, `[L_z, y] = −iħx` and `[L_z, z] = 0`. What do they say about how `r` behaves under rotations about `z`?

<details><summary>Answer</summary>

`[x p_y − y p_x, x] = −y[p_x, x] = iħy`, and similarly for `y`; `z` commutes with everything in `L_z`. Acting on the function 1 these are Example 9.1's matrix. They say that `(x, y, z)` rotate into each other like the components of a vector: `L_z` generates `x → x − εy`, `y → y + εx`. A triple with `[L_i, V_j] = iħ ε_ijk V_k` is called a *vector operator*.

</details>

**Exercise 9.3.** Predict the eigenvalues of `L²` on the ten polynomials of degree 3 and name the functions with the smaller eigenvalue.

<details><summary>Answer</summary>

`l = 3` and `l = 1`: `12ħ²` seven times and `2ħ²` three times. The `l = 1` functions are `r²x, r²y, r²z`, which rotate like `x, y, z`. The program confirms the spectrum.

</details>

### 9.1.2 Ladder Operators and the Spectrum

From here on only the commutators are used, so the results hold for any three Hermitian operators with `[J_i, J_j] = iħ ε_ijk J_k`, called an *angular momentum* `J`: orbital `L`, the spin `S` of [Chapter 8](08-spin.md#821-products-commutators-and-anticommutators), or a sum of the two. The common eigenstates of `J²` and `J_z` are written `|j, m⟩`.

#### Raising and Lowering

Define the *ladder operators* `J± = J_x ± iJ_y`, with `J₋ = (J₊)†`. Then

    [J_z, J±] = iħJ_y ± ħJ_x = ±ħ J±,

so `J_z J±|j, m⟩ = (m ± 1)ħ J±|j, m⟩`: `J₊` raises the `J_z` eigenvalue by `ħ`, `J₋` lowers it, and `J²` is unchanged. This is how `a†` and `a` moved the oscillator along its ladder in [Chapter 5](05-harmonic-oscillator.md#512-ladder-operators), with `J_z` in the role of the number operator. The two ladders are worth setting side by side:

| | oscillator ([Chapter 5](05-harmonic-oscillator.md#512-ladder-operators)) | angular momentum |
|---|---|---|
| ladder operators | `a`, `a†` | `J₋`, `J₊` |
| key commutator | `[N, a†] = a†` | `[J_z, J₊] = ħJ₊` |
| what is counted | quanta `n` | projection `m` |
| step | `ħω` in energy | `ħ` in `J_z` |
| ends of the ladder | `n = 0` only | `m = −j` and `m = j` |
| size of a multiplet | infinite | `2j + 1` |
| finite matrices exact? | no (truncation) | yes |

The row on the ends of the ladder decides everything. The oscillator ladder runs up forever, while this one is bounded at both ends, because a component of a vector cannot exceed its length. A ladder leaning against a wall of fixed height has a top rung; climbing past it is not an option.

**Example 9.4** (Climbing the ladder on x + iy, z, x − iy). On the first-degree polynomials, `L_x z = −iy` and `L_y z = ix`, so `L₊z = −iy + i(ix) = −(x + iy)`. The program applies both ladders to the three eigenfunctions of Example 9.1:

```text
--- Example 9.4: Climbing the ladder on x + iy, z, x - iy
  L+ (x + iy)  = 0
  L+ z         = (-1+0i)x (+0-1i)y
  L- (x + iy)  = (-2+0i)z
  L- z         = (+1+0i)x (+0-1i)y
  L- (x - iy)  = 0
with Y_1^1 ~ -(x + iy)/sqrt2 and Y_1^0 ~ z: L- Y_1^1 = 1.414214 Y_1^0 (sqrt 2 = 1.414214)
```

The chain `x + iy → z → x − iy` under `L₋` stops at both ends: `L₊` annihilates the top and `L₋` the bottom. If the top is normalized with a minus sign, `−(x + iy)/√2`, lowering gives `+√2` times `z`. That sign choice is the Condon–Shortley phase used by the course's matrices and harmonics.

#### Why the Ladder Must Stop

Name the eigenvalue of `J²` as `j(j + 1)ħ²`. Since

    J∓ J± = J_x² + J_y² ± i[J_x, J_y] = J² − J_z² ∓ ħJ_z,

the squared length of a raised or lowered state is

    ‖J±|j, m⟩‖² = ħ² [j(j + 1) − m(m ± 1)].

A squared length cannot be negative. Raising repeatedly makes `m(m + 1)` exceed `j(j + 1)` unless the raising produces the zero vector *exactly* at some `m_max`, which requires `j(j + 1) = m_max(m_max + 1)`. This quadratic has the roots `m_max = j` and `m_max = −j − 1`; the second violates `m² ≤ j(j + 1)` (Exercise 9.4), so `m_max = j`. Lowering likewise stops at `m_min = −j`, from `j(j + 1) = m_min(m_min − 1)`. This is why naming the eigenvalue `j(j + 1)` was convenient: it makes the end points come out as `±j`. The two ends are an integer number of steps apart, so `2j` is an integer:

    j = 0, ½, 1, 3/2, 2, …,      m = −j, −j + 1, …, j,

and

    J²|j, m⟩ = j(j + 1)ħ² |j, m⟩,      J_z|j, m⟩ = mħ |j, m⟩,
    J±|j, m⟩ = ħ √(j(j + 1) − m(m ± 1)) |j, m ± 1⟩,

with the coefficient chosen real and positive (Condon and Shortley 1935). Think of a row of coins sliding on a shelf of fixed length: if the coin width does not divide the shelf into whole steps, the row falls off the end, and the algebra registers the fall as a negative length.

**Example 9.5** (The ladder must stop: j = 3/2 against j = 5/4). The program starts at `m = j` and lowers, printing the squared norm at each rung:

```text
--- Example 9.5: The ladder must stop: j = 3/2 against j = 5/4
j = 3/2: j(j+1) = 15/4; ||J-|j, m>||^2 = j(j+1) - m(m-1) for m = j, j-1, ...
   m = 3/2: 3,  m = 1/2: 4,  m = -1/2: 3,  m = -3/2: 0
j = 5/4: j(j+1) = 45/16; ||J-|j, m>||^2 = j(j+1) - m(m-1) for m = j, j-1, ...
   m = 5/4: 5/2,  m = 1/4: 3,  m = -3/4: 3/2,  m = -7/4: -2
qm.angular_momentum_matrices(1.25) raises ValueError: j must be a non-negative integer or half-integer
```

For `j = 3/2` the norms are 3, 4, 3 and then exactly 0: the ladder lands on `m = −3/2` and stops after four states. For `j = 5/4` it steps over the end: lowering `m = −3/4` gives `m = −7/4 < −j`, whose next squared norm would be `−2`. So `j = 5/4` is impossible, and `angular_momentum_ladders` refuses it rather than build a matrix that cannot exist.

#### Exercises

**Exercise 9.4.** Prove `J₊J₋ = J² − J_z² + ħJ_z` and use it to show `j(j + 1) ≥ m²`.

<details><summary>Answer</summary>

`J₊J₋ = J_x² + J_y² − i[J_x, J_y] = J² − J_z² + ħJ_z`. Adding the two products, `J_x² + J_y² = (J₊J₋ + J₋J₊)/2`, whose expectation value is a sum of squared norms, so `(j(j + 1) − m²)ħ² ≥ 0`.

</details>

**Exercise 9.5.** Compute `‖J₊|2, 0⟩‖²` and `‖J₋|2, −1⟩‖²` and check them against `angular_momentum_ladders(2)`.

<details><summary>Answer</summary>

`6 − 0 = 6` and `6 − (−1)(−2) = 4`, so `6ħ²` and `4ħ²`. The element `⟨2, 1|J₊|2, 0⟩ = √6` returns in Example 9.11 as a derivative of a spherical harmonic.

</details>

### 9.1.3 Matrices for Any j

In the basis `|j, j⟩, …, |j, −j⟩`, `J_z` is diagonal and `J₊` has entries just above the diagonal. This section follows the recipe in code and checks it.

#### The Recipe in Code

Inverting the definitions, `J_x = (J₊ + J₋)/2` and `J_y = (J₊ − J₋)/(2i)`. The course's `angular_momentum_ladders(j)` fills the superdiagonal of `J₊`, in units of `ħ`:

```python
m = j - np.arange(two_j + 1)                     # j, j-1, ..., -j
jp = np.zeros((two_j + 1, two_j + 1), dtype=complex)
for k in range(1, two_j + 1):                    # |m_k> -> |m_k + 1> = |m_{k-1}>
    jp[k - 1, k] = np.sqrt(j * (j + 1) - m[k] * (m[k] + 1))
return jp, dagger(jp)
```

and `angular_momentum_matrices(j)` returns `J_x`, `J_y` and `J_z = diag(j, …, −j)`. Because the basis runs from `m = j` down, raising moves a state one row *up*. Getting this backwards swaps `J₊` and `J₋` and flips the sign of `J_y`, which the commutator check below catches at once.

**Example 9.6** (The j = 1 matrices). Here `j(j + 1) = 2`, and both superdiagonal entries are `√2` (`2 − 0·1` and `2 − (−1)·0`):

```text
--- Example 9.6: The j = 1 matrices
basis m = 1, 0, -1 (units of hbar)
  J+                        J_x                       J_y / i                   J_z
  +0.0000 +1.4142 +0.0000   +0.0000 +0.7071 +0.0000   +0.0000 -0.7071 +0.0000   +1.0000 +0.0000 +0.0000
  +0.0000 +0.0000 +1.4142   +0.7071 +0.0000 +0.7071   +0.7071 +0.0000 -0.7071   +0.0000 +0.0000 +0.0000
  +0.0000 +0.0000 +0.0000   +0.0000 +0.7071 +0.0000   +0.0000 +0.7071 +0.0000   +0.0000 +0.0000 -1.0000
```

These are the matrices of a spin-1 particle such as the deuteron, and of an orbital `p` state. They describe the same operators as the polynomial matrices of Example 9.1, in the eigenbasis of `L_z`, whose members are proportional to `−(x + iy)/√2`, `z` and `(x − iy)/√2`.

#### Checking the Algebra

The matrices must pass three tests: the commutators, `J² = j(j + 1)` times the identity, and the fact that `J_x`, being `J_z` seen from another direction, has the eigenvalues `j, …, −j`. For `j = ½` the recipe gives `J = σ/2`, the Pauli matrices of [Chapter 8](08-spin.md#812-spinors-and-the-pauli-matrices).

**Example 9.7** (The algebra for j = 1/2 to 2). The program runs the tests, adds `Tr J_z`, and prints the commutator of the truncated oscillator ladder of [Chapter 5](05-harmonic-oscillator.md#523-truncation-and-the-commutator) for comparison:

```text
--- Example 9.7: The algebra for j = 1/2 to 2
  j     dim  max|[J_i,J_j] - i eps J_k|  J^2 eigenvalues       J_x spectrum            Tr J_z
  1/2   2    below 1e-13               0.750000..0.750000   +0.5 -0.5   0
    1   3    below 1e-13               2.000000..2.000000   +1.0 +0.0 -1.0   0
  3/2   4    below 1e-13               3.750000..3.750000   +1.5 +0.5 -0.5 -1.5   0
    2   5    below 1e-13               6.000000..6.000000   +2.0 +1.0 +0.0 -1.0 -2.0   0
  j = 1/2: (J_x, J_y, J_z) = sigma/2: True
  oscillator, 5 levels: diag [a, a+] = +1 +1 +1 +1 -4, trace 0
```

Every test passes to round-off. The last two lines deserve a pause. The trace of any commutator of finite matrices vanishes, since `Tr AB = Tr BA`. [Chapter 5](05-harmonic-oscillator.md#523-truncation-and-the-commutator) found that this makes `[a, a†] = 1` impossible in a finite basis: truncation dumps a compensating `−4` into the last entry. Angular momentum escapes, because its right-hand side `iħJ_z` has trace `Σm = 0`. The algebra of rotations closes on finite matrices; that of translations does not. That is why spin can live in `ℂ²` while position needs an infinite-dimensional space.

#### Rotations Relate the Components

The operator `U = e^{−iϑ n̂·J/ħ}` rotates states by `ϑ` about `n̂`; [Chapter 8](08-spin.md#842-rotations-of-spinors) used it for spin as `e^{−iϑ n̂·σ/2}`. A rotation by `+90°` about `y` takes the `z` axis to the `x` axis, and correspondingly `U J_z U† = J_x` with `U = e^{−i(π/2)J_y/ħ}`. Similar matrices have equal eigenvalues, so `J_x` has the spectrum of `J_z`: space has no preferred direction. Think of a globe. Which point we call the north pole is a convention; turning the globe changes the labels of the meridians but not the set of latitudes on it. The labels `m` are the latitudes, and every axis has the same set. A full turn about `z` multiplies `|j, m⟩` by `e^{−2πim}`, which is the same `(−1)^{2j}` for the whole multiplet.

**Example 9.8** (Rotating J_z into J_x). With `scipy.linalg.expm`:

```text
--- Example 9.8: Rotating J_z into J_x
  j     max|U J_z U+ - J_x|   exp(-2 pi i J_z)
  1/2   below 1e-13          -1 x identity
    1   below 1e-13          +1 x identity
  3/2   below 1e-13          -1 x identity
    2   below 1e-13          +1 x identity
```

The first column is the symmetry behind the `J_x` spectrum. The second generalizes the sign change of a spinor after one turn ([Chapter 8](08-spin.md#843-the-4π-story-and-laboratory-frequencies)): every half-integer `j` changes sign, every integer `j` returns to itself. A wave function of position must return to itself after one turn, the first hint that orbital angular momentum is an integer.

#### Exercises

**Exercise 9.6.** For `j = 1`, find the eigenvector of `J_x` with eigenvalue `+ħ` in the `J_z` basis, and the probabilities of `m = 1, 0, −1` when `J_z` is then measured.

<details><summary>Answer</summary>

From Example 9.6, `(b, a + c, b)/√2 = (a, b, c)` gives `a = c = b/√2`, so `(1/2, 1/√2, 1/2)` and probabilities `1/4, 1/2, 1/4`. This is the spin-1 analogue of the `cos²(θ/2)` of [Chapter 8](08-spin.md#832-measuring-along-an-arbitrary-axis): at `θ = 90°` a spin one-half gives `½, ½`, and spin 1 gives the binomial distribution of two such halves.

</details>

**Exercise 9.7.** Show that `Tr J_x² = Tr J_y² = Tr J_z² = j(j + 1)(2j + 1)/3`, and check it for `j = 2`.

<details><summary>Answer</summary>

`J_x = UJ_zU†` gives `Tr J_x² = Tr J_z²`, and likewise for `J_y`, so `3 Tr J_z² = Tr J² = j(j + 1)(2j + 1)`. For `j = 2`: `4 + 1 + 0 + 1 + 4 = 10 = 2 · 3 · 5/3`.

</details>

**Exercise 9.8.** A rotation by `2π` multiplies a `j = 3/2` state by `−1`. Can a measurement on a single isolated system detect this sign? How did the neutron experiments of [Chapter 8](08-spin.md#843-the-4π-story-and-laboratory-frequencies) see it?

<details><summary>Answer</summary>

No: an overall factor `−1` cancels in every probability and every expectation value. It is visible only relative to a reference that was not rotated, by interfering a rotated beam with an unrotated one, which is what the neutron interferometers of [Chapter 8](08-spin.md#843-the-4π-story-and-laboratory-frequencies) did when they found the `4π` periodicity.

</details>

## 9.2 Orbital Angular Momentum and the Spherical Harmonics

The algebra allows half-integer `j`, but does not say which values a given system uses. For orbital angular momentum, geometry decides: `L` acts on wave functions on a sphere, and they must be single-valued. This sub chapter writes `L` as a differential operator, finds its eigenfunctions, and checks their orthonormality with an exact quadrature.

### 9.2.1 Angular Momentum as a Differential Operator

A rotation about `z` changes only `φ`, and no rotation changes `r`, so spherical coordinates are the natural language. In them the algebra becomes partial differential equations on the sphere.

#### Spherical Coordinates

With `x = r sin θ cos φ`, `y = r sin θ sin φ`, `z = r cos θ`, the chain rule gives `∂_φ = −y ∂_x + x ∂_y`, exactly the bracket in `L_z`. So

    L_z = −iħ ∂/∂φ,

the generator of slides along `φ`, as `p = −iħ ∂_x` generates translations along `x`. The other operators are

    L² = −ħ² [ (1/sin θ) ∂_θ(sin θ ∂_θ) + (1/sin²θ) ∂_φ² ],
    L± = ħ e^{±iφ} (±∂_θ + i cot θ ∂_φ).

Neither contains `r`, so a function of `r` alone has `L = 0`. And `−L²/ħ²` is the Laplacian on the unit sphere: its eigenfunctions are the standing waves on a sphere, as `sin(nπx/L)` are the standing waves on a guitar string. A drumhead has its modes; a soap bubble has these.

**Example 9.9** (The differential L² on three harmonics). The program applies `L²` by central differences (step `10⁻⁴`) to the course's `spherical_harmonic(l, m, θ, φ)` and divides by the function:

```text
--- Example 9.9: The differential L^2 on three harmonics
  (L^2 Y_2^+1) / Y_2^+1 at theta = 0.4, 1.1, 2.3: 6.00000  6.00000  6.00000   l(l+1) = 6
  (L^2 Y_3^-2) / Y_3^-2 at theta = 0.4, 1.1, 2.3: 12.00000  12.00000  12.00000   l(l+1) = 12
  (L^2 Y_4^+3) / Y_4^+3 at theta = 0.4, 1.1, 2.3: 20.00000  20.00000  20.00000   l(l+1) = 20
```

The ratio is the same constant `l(l + 1)` at every angle; the program also checks that `−i∂_φ` returns `m`. The matrices of [Sub chapter 9.1](#91-the-angular-momentum-algebra) and this differential operator are the same object.

#### Single-Valuedness and Integer m

The eigenfunctions of `L_z = −iħ∂_φ` are `e^{imφ}`. The angles `φ` and `φ + 2π` are the same point, so `e^{2πim} = 1` and `m` is an integer; since `m` runs from `−l` to `l` in unit steps, so is `l`. Half-integer values occur only for spin, which is not a function of position, so it is free to change sign after a turn, like the spinor of [Chapter 8](08-spin.md#843-the-4π-story-and-laboratory-frequencies). It is the de Broglie condition of [Chapter 1](01-planck-and-photons.md#131-the-de-broglie-hypothesis) again: a wave going around a ring must join up with itself.

**Example 9.10** (A would-be m = 1/2 harmonic). Try anyway. The candidate top state `f = √(sin θ) e^{iφ/2}` has `L₊f = 0` and `L_z f = (ħ/2)f`, so `L² = L₋L₊ + L_z² + ħL_z` gives `(3/4)ħ²`. The program checks this and lowers twice:

```text
--- Example 9.10: A would-be m = 1/2 harmonic
  f = sqrt(sin theta) e^(i phi/2) at theta = 0.5, 1.2, 2.0
  f(phi = 2 pi) / f(phi = 0)      = -1.000000  -1.000000  -1.000000
  (L_z f) / f                     = +0.500000  +0.500000  +0.500000
  |L+ f|                          = below 1e-9
  (L- f) / (-e^(-i phi/2) cos/sqrt(sin)) = +1.000000  +1.000000  +1.000000
  (L- L- f) sin^(3/2) theta e^(3i phi/2) = -1.000000  -1.000000  -1.000000
```

The first line is the fatal flaw: `f` changes sign after one turn. The algebra fails too. One lowering gives the `m = −½` partner, as it should, but a second lowering gives `−e^{−3iφ/2}/sin^{3/2}θ ≠ 0`, a state with `m = −3/2 < −j`. The norm formula of [Section 9.1.2](#912-ladder-operators-and-the-spectrum) says this vector has squared length `ħ²[3/4 − (−½)(−3/2)] = 0`, so it should vanish. The escape is that this function is not normalizable (`∫ sin^{−3}θ sin θ dθ` diverges at the poles): the ladder has climbed out of the space of acceptable wave functions.

#### The Ladder on Functions

The differential `L±` must reproduce the matrix elements, phase included. Since `⟨2, 1|J₊|2, 0⟩ = √6`, applying `L₊` to `Y_2^0` must give `+√6 Y_2^1`. A minus sign would mean that the module's harmonics and matrices use different phase conventions, a mismatch that silently corrupts any calculation mixing the two.

**Example 9.11** (The differential L+ on Y_2^0). By central differences (step `10⁻⁵`):

```text
--- Example 9.11: The differential L+ on Y_2^0
  (L+ Y_2^0) / Y_2^1 at 6 angles from 0.3 to 2.8: mean 2.44948974, spread below 1e-8
  matrix element <2, 1|J+|2, 0> = 2.44948974   sqrt(6) = 2.44948974
```

The ratio is real, positive and `√6` to eight digits at every angle. The SciPy harmonics behind `spherical_harmonic` carry the Condon–Shortley phase, and so do the matrices of `angular_momentum_ladders`: calculus and algebra agree on a sign neither could fix alone.

#### Exercises

**Exercise 9.9.** Derive `L_z = −iħ ∂/∂φ` by the chain rule and show that `L_z` commutes with any function of `r` and `θ`.

<details><summary>Answer</summary>

`∂_φ = (∂x/∂φ)∂_x + (∂y/∂φ)∂_y = −y∂_x + x∂_y`. A function of `r` and `θ` does not depend on `φ`, so `∂_φ(gψ) = g∂_φψ`: rotations about `z` change neither `r` nor `θ`.

</details>

**Exercise 9.10.** Solve `L₊Y = 0` for `Y = Θ(θ)e^{ilφ}` and normalize the result for `l = 1`.

<details><summary>Answer</summary>

`Θ′ − l cot θ Θ = 0` gives `Θ = sin^l θ`. For `l = 1`, `∫ sin²θ dΩ = 8π/3`, so the factor is `√(3/(8π)) = 0.345494`; the Condon–Shortley convention adds `(−1)^l`, giving `Y_1^1 = −√(3/8π) sin θ e^{iφ}`.

</details>

**Exercise 9.11.** Show that `L₋Y_1^0 = √2 ħ Y_1^{−1}`, with `Y_1^0 = √(3/4π) cos θ` and `Y_1^{−1} = √(3/8π) sin θ e^{−iφ}`.

<details><summary>Answer</summary>

`ħe^{−iφ}(−∂_θ + i cot θ ∂_φ) cos θ = ħe^{−iφ} sin θ`, so `L₋Y_1^0 = ħ√(3/4π) sin θ e^{−iφ} = √2 ħ Y_1^{−1}`, matching `√(2 − 0·(−1))`. The program confirms it by finite differences.

</details>

### 9.2.2 The Spherical Harmonics

The common eigenfunctions of `L²` and `L_z` are the spherical harmonics `Y_l^m(θ, φ)`, `l = 0, 1, 2, …`, `m = −l, …, l`. This section writes them down, describes their shapes, and flags the one practical trap in computing them.

#### Legendre Functions and the First Harmonics

Every harmonic is `Θ_l^m(θ) e^{imφ}`. Starting from `sin^l θ` (Exercise 9.10) and lowering `l − m` times gives an *associated Legendre function* `P_l^m(cos θ)`: for `m ≥ 0`, `(1 − u²)^{m/2}` times the `m`-th derivative of the Legendre polynomial `P_l(u)`, `u = cos θ`. Normalized, with the Condon–Shortley phase,

    Y_l^m = (−1)^m √( (2l + 1)/(4π) · (l − m)!/(l + m)! ) P_l^m(cos θ) e^{imφ},     m ≥ 0,

and `Y_l^{−m} = (−1)^m (Y_l^m)*`. The first few are

    Y_0^0 = 1/√(4π),
    Y_1^0 = √(3/4π) cos θ,                  Y_1^{±1} = ∓√(3/8π) sin θ e^{±iφ},
    Y_2^0 = √(5/16π) (3cos²θ − 1),         Y_2^{±1} = ∓√(15/8π) sin θ cos θ e^{±iφ},
    Y_2^{±2} = √(15/32π) sin²θ e^{±2iφ}.

Times `r^l`, each is a polynomial in `x, y, z`: `rY_1^0 ∝ z`, `rY_1^{±1} ∝ ∓(x ± iy)`. The harmonics are the polynomials of [Sub chapter 9.1](#91-the-angular-momentum-algebra) with every factor `r²` removed.

**Example 9.12** (The first harmonics against their formulas). At `θ = 0.7`, `φ = 1.9`:

```text
--- Example 9.12: The first harmonics against their formulas
  theta = 0.7, phi = 1.9
  Y_0^0  = +0.2820947918 +0.0000000000i
  Y_1^0  = +0.3737038139 +0.0000000000i
  Y_1^+1 = +0.0719556716 -0.2106212676i
  Y_1^-1 = -0.0719556716 -0.2106212676i
  Y_2^0  = +0.2381050875 +0.0000000000i
  Y_2^+1 = +0.1230614047 -0.3602127320i
  Y_2^+2 = -0.1268001444 -0.0980870240i
  max |module - formula| below 1e-14
```

`Y_1^0(0.7, 1.9) = 0.3737038139 = √(3/4π) cos 0.7` is the value DOCUMENTATION.md quotes. The `m = 0` harmonics are real, and the pair `Y_1^{±1}` shows `Y_l^{−m} = (−1)^m (Y_l^m)*`.

#### Nodes and Parity

`|Y_l^m|²` does not depend on `φ`, so every probability pattern is a surface of revolution about `z`; the notebook draws them as polar plots. `|Y_0^0|²` is a sphere, `|Y_1^0|² ∝ cos²θ` a dumbbell along `z`, `|Y_1^{±1}|² ∝ sin²θ` a doughnut around `z`, and `|Y_2^0|²` has two lobes along `z` and an equatorial ring. As `|m|` grows at fixed `l`, the weight moves toward the equator: most of the angular momentum lies along `z`, so the classical orbit lies near the equatorial plane.

The *nodes* organize the shapes. `P_l^m` is `(1 − u²)^{m/2}` times a polynomial of degree `l − m` whose zeros all lie in `(−1, 1)`, so `Y_l^m` vanishes on `l − |m|` cones of constant `θ`. The real combinations `cos mφ`, `sin mφ` used for chemists' orbitals add `|m|` planes through the axis: `l` nodal surfaces in all, as the `n`-th mode of a string has `n − 1` nodes. Under *parity*, `r → −r`, the angles go to `(π − θ, φ + π)`, and

    Y_l^m(π − θ, φ + π) = (−1)^l Y_l^m(θ, φ).

**Example 9.13** (Nodes and parity). The program counts sign changes of `Y_l^m(θ, 0)` on a fine grid and evaluates the parity ratio:

```text
--- Example 9.13: Nodes and parity
  l  m   zeros of P_l^m(cos theta) in (0, pi)   l - |m|   parity Y(pi - th, phi + pi)/Y
  0  0                      0                    0         +1
  1  0                      1                    1         -1
  1  1                      0                    0         -1
  2  0                      2                    2         +1
  2  1                      1                    1         +1
  2  2                      0                    0         +1
  3  0                      3                    3         -1
  3  1                      2                    2         -1
  3  2                      1                    1         -1
  3  3                      0                    0         -1
```

Both rules hold up to `l = 3`. Parity becomes a selection rule in [Chapter 11](11-approximation-methods.md#1132-the-linear-stark-effect-in-hydrogen): the dipole operator `z` is odd, so it connects only states of opposite parity.

#### The Argument-Order Trap

`spherical_harmonic(l, m, θ, φ)` wraps `scipy.special.sph_harm_y(l, m, θ, φ)`: degree, order, polar angle, azimuth. The older `sph_harm(m, l, φ, θ)` had both pairs swapped. It is gone from SciPy 1.17, but code ported by changing only the name still runs and returns the value of a different function. That physicists and mathematicians disagree on which letter is the polar angle makes the mistake easy and hard to see.

**Example 9.14** (The argument-order trap). Two harmonics, correctly and as a naive port would compute them:

```text
--- Example 9.14: The argument-order trap
  Y_1^1(theta = 0.7, phi = 1.9)  = +0.07195567 -0.21062127i
  sph_harm_y(1, 1, 1.9, 0.7)     = -0.25005838 -0.21062127i
  Y_3^1(theta = 0.7, phi = 1.9)  = +0.12956308 -0.37924377i
  sph_harm_y(1, 3, 1.9, 0.7)     = +0.00000000 +0.00000000i
```

With the angles swapped, `Y_1^1` is a different number, though its imaginary part agrees by accident (both are `−√(3/8π) sin 0.7 sin 1.9`), which makes a one-component spot check dangerous. With `m` and `l` swapped, the request for `Y_3^1` becomes `l = 1, m = 3`, which does not exist, and SciPy returns zero without an error. The defence is to check computed functions against closed forms, as in Example 9.12, and against exact properties, as in the next section.

#### Exercises

**Exercise 9.12.** Show for `l = 1`, and check numerically for `l ≤ 4`, that `Σ_m |Y_l^m|² = (2l + 1)/(4π)` (Unsöld's theorem). What does it imply for a filled `p` subshell?

<details><summary>Answer</summary>

`(3/4π)cos²θ + 2(3/8π)sin²θ = 3/(4π)`. The sum is independent of direction, so a filled subshell is spherically symmetric, which is why neon is round. For `l = 3` the value is `7/(4π) = 0.557042`.

</details>

**Exercise 9.13.** Express `x/r` and `y/r` through `Y_1^{±1}`.

<details><summary>Answer</summary>

`Y_1^{−1} − Y_1^1 = 2√(3/8π) sin θ cos φ`, so `x/r = √(2π/3)(Y_1^{−1} − Y_1^1)`, and `y/r = i√(2π/3)(Y_1^{−1} + Y_1^1)`. With `z/r = √(4π/3)Y_1^0`, the components of a unit vector form an `l = 1` multiplet.

</details>

**Exercise 9.14.** Why does parity depend on `l` but not on `m`? Answer with the ladder operators.

<details><summary>Answer</summary>

`L = r × p` is a product of two vectors that are both odd under `r → −r`, so `L` is even and commutes with parity. The ladders `L±` therefore cannot change parity, and all `2l + 1` members of a multiplet share the parity of the top state `sin^l θ e^{ilφ} ∝ (x + iy)^l/r^l`, which is `(−1)^l`.

</details>

### 9.2.3 Orthonormality by Exact Quadrature

The harmonics are orthonormal, `∫ Y_l^m* Y_l′^m′ dΩ = δ_ll′ δ_mm′` with `dΩ = sin θ dθ dφ`. `spherical_harmonic_gram(lmax)` computes all these overlaps as a matrix `G`, with a quadrature that is exact, so any departure from the identity is a bug rather than a discretization error.

#### Gauss–Legendre Quadrature in the Polar Angle

With `u = cos θ` the polar integral becomes `∫₋₁¹ du`. For equal `m`, the product of two harmonics is `(1 − u²)^{|m|}` times polynomials of degree `l − |m|` and `l′ − |m|`: a polynomial of degree `l + l′`. *Gauss–Legendre quadrature* with `n` points, placed at the zeros of `P_n(u)`, integrates every polynomial of degree up to `2n − 1` exactly; [Chapter 5](05-harmonic-oscillator.md#523-truncation-and-the-commutator) met its cousin, the Gauss–Hermite nodes, as eigenvalues of the oscillator's `x` matrix. For `l, l′ ≤ 4` the degree is at most 8, so 5 points suffice; the default `lmax + 2 = 6` has one to spare. For unequal `m`, the `φ` integral does the work. The core of the module is

```python
u, w_u = np.polynomial.legendre.leggauss(n_theta)          # u = cos θ
phi = 2 * np.pi * np.arange(n_phi) / n_phi
theta_g, phi_g = np.meshgrid(np.arccos(u), phi, indexing="ij")
weights = np.outer(w_u, np.full(n_phi, 2 * np.pi / n_phi))
```

followed by one weighted matrix product of the sampled harmonics with themselves.

**Example 9.15** (Gauss–Legendre points in cos θ). The 25 harmonics with `l ≤ 4`, 10 points in `φ`, 3 to 6 in `cos θ`:

```text
--- Example 9.15: Gauss-Legendre points in cos theta
  harmonics l <= 4, 10 points in phi
  n_theta   max|G - I|    <Y_3^0|Y_3^0>   <Y_4^0|Y_4^0>
     3      1.006231       0.000000        1.012500
     4      1.000000       1.000000        0.000000
     5      below 1e-13     1.000000        1.000000
     6      below 1e-13     1.000000        1.000000
```

The jump at `n = 5` is the threshold `2n − 1 ≥ 8`. The failures are instructive. With 3 points the nodes are the zeros of `P_3`, and `Y_3^0 ∝ P_3(cos θ)` vanishes at all of them, so its norm comes out zero; with 4 points the same happens to `Y_4^0`. The largest error at 3 points, 1.006, is a spurious overlap `⟨Y_2^0|Y_4^0⟩`. An under-resolved quadrature does not just lose accuracy; it can make a function disappear.

#### Equally Spaced Points in the Azimuth

The `φ` integrand is `e^{i(m′ − m)φ}`. The *trapezoid rule* with `N` equally spaced points, for a periodic function just `2π` times the average of the samples, is exact for `e^{ikφ}` whenever `|k| < N`: the samples are `N`-th roots of unity, which sum to zero unless `k` is a multiple of `N`. Here `|m′ − m| ≤ 8`, so 9 points suffice; the default `2 lmax + 2 = 10` again has one to spare. When `k` is a multiple of `N`, every sample is 1 and the rule returns `2π` instead of 0. This is *aliasing*, the effect that makes a filmed wagon wheel turn backwards.

**Example 9.16** (Equally spaced points in phi).

```text
--- Example 9.16: Equally spaced points in phi
  harmonics l <= 4: 25 functions; default 6 x 10 points: max|G - I| below 1e-13
  n_phi   max|G - I|    worst entry
    8     1.000000      <Y_4^-4|Y_4^+4> = 1.000000
    9     below 1e-13
   10     below 1e-13
```

With 8 points the only pair whose `m` values differ by 8, `(−4, 4)`, has overlap 1 instead of 0: since `Y_4^{−4} = (Y_4^4)*`, the integrand is `(Y_4^4)²`, which the aliased rule cannot tell from `|Y_4^4|²`. With 9 points the matrix is the identity. Together with Example 9.15 this confirms THEORY.md: 6 × 10 points give the identity to round-off for all `(lmax + 1)² = 25` harmonics. Sixty evaluations replace the integrals exactly, because the integrand was analysed first.

#### Exercises

**Exercise 9.15.** What is the smallest exact grid for `spherical_harmonic_gram(10)`, and how many harmonics does it contain? Check that removing one point in either direction breaks it.

<details><summary>Answer</summary>

Degree `l + l′ ≤ 20` needs `n = 11` points in `cos θ`; `|m′ − m| ≤ 20` needs `N = 21` in `φ`. There are `11² = 121` harmonics. The program confirms that `11 × 21` is exact while `10 × 21` and `11 × 20` leave errors of order 1.

</details>

**Exercise 9.16.** Monte Carlo integration with `N` random points has an error of order `1/√N`. How many points would match the `10⁻¹³` of Example 9.16?

<details><summary>Answer</summary>

`N ≈ 10²⁶`, against 60. Monte Carlo assumes nothing about the integrand; Gauss–Legendre and the periodic trapezoid rule are exact for low-degree polynomials in `cos θ` and short Fourier series in `φ`. Knowing the structure of a function is worth an astronomical number of samples.

</details>

## 9.3 Central Potentials and the Radial Equation

A *central potential* `V(r)`, such as the Coulomb attraction of a nucleus or a harmonic trap, is unchanged by every rotation, so `L` commutes with the Hamiltonian and the spherical harmonics solve the angular problem once and for all. What remains is an ordinary differential equation in `r`, solved on the finite-difference grid of [Chapter 4](04-square-wells.md#441-the-grid-hamiltonian-in-a-box).

### 9.3.1 Separating the Schrödinger Equation

This section splits the kinetic energy into radial and angular parts and reduces the problem to the radial equation.

#### The Laplacian Splits

In spherical coordinates `∇² = (1/r²)∂_r(r²∂_r) + (angular part)`, and the angular part is `−L²/(ħ²r²)`. Since `(1/r)∂_r²(rf) = f″ + 2f′/r = (1/r²)(r²f′)′`,

    ∇² = (1/r) ∂_r² (r ·) − L²/(ħ² r²),
    H = −(ħ²/2m) (1/r) ∂_r² (r ·) + L²/(2m r²) + V(r).

The kinetic energy splits as it does for a planet, `E = ½mṙ² + L²/(2mr²) + V(r)`, where the middle term is the energy of the sideways motion written with the conserved `L`.

**Example 9.17** (One state, two Laplacians). `ψ = z e^{−r²/2} = r cos θ e^{−r²/2}` is an eigenfunction of the isotropic oscillator `H = −½∇² + ½r²` (`ħ = m = ω = 1`) with `l = 1`. The program computes `Hψ/ψ` with a Cartesian finite-difference Laplacian at `(0.3, −0.4, 0.5)`, and from the radial form with `u = r² e^{−r²/2}` and `l(l + 1) = 2`:

```text
--- Example 9.17: One state, two Laplacians
  psi = z exp(-r^2/2) at (0.3, -0.4, 0.5), r = 0.707107
  Cartesian:  (H psi)/psi = 2.50000
  radial, l = 1, u = r^2 exp(-r^2/2):  (H u)/u = 2.50000   2 n_r + l + 3/2 = 2.5
```

Both give `E = 5/2`. By hand, `u″ = (2 − 5r² + r⁴)e^{−r²/2}` and `−u″/2 + (r²/2 + 1/r²)u = (5/2)u`. Without the `1/r²` term the radial result would be a function of `r`, not a constant.

#### The Radial Equation

Put `ψ = R(r)Y_l^m(θ, φ)`. Then `L²` becomes `l(l + 1)ħ²`, the harmonic cancels, and with `u = rR`,

    −(ħ²/2m) u″ + [ V(r) + l(l + 1)ħ²/(2m r²) ] u = E u,      u(0) = 0.

This is the one-dimensional Schrödinger equation on the half-line `r > 0`, with a wall at `r = 0` and the *centrifugal barrier* `l(l + 1)ħ²/(2mr²)`. Since `d³r = r² dr dΩ`, `∫|ψ|² d³r = ∫₀^∞ |u|² dr`: `u` is normalized like a one-dimensional wave function, and `|u|²` is the probability per unit radius. `radial_levels_uniform(potential, l, r_max, n, k)` solves it:

```python
r, h = grid(n, r_max, centered=False)
v = potential(r) + centrifugal_potential(l, r, mass, hbar)
w, vec = _fd_lowest_levels(v, h, k, mass, hbar, vectors=True)
return w, vec / np.sqrt(h), r, h
```

The grid has `n` interior points with Dirichlet walls at `r = 0` (physical) and `r = r_max` (the box of [Chapter 4](04-square-wells.md#443-the-box-around-the-well), harmless once the state has decayed). The matrix is the tridiagonal Hamiltonian of [Chapter 4](04-square-wells.md#441-the-grid-hamiltonian-in-a-box) with the barrier added to the diagonal, and `_fd_lowest_levels` hands its two diagonals to SciPy's `eigh_tridiagonal`. No three-dimensional grid is ever built: a 1500-point radial grid does the work that a cube of `1500³` points could not. The dictionary between the two problems is short:

| one-dimensional well ([Chapter 4](04-square-wells.md#441-the-grid-hamiltonian-in-a-box)) | radial equation |
|---|---|
| `x` on the whole line or a box | `r` on the half-line `r > 0` |
| `ψ(x)` | `u(r) = rR(r)` |
| `∫ ψ*ψ dx = 1` | `∫ u*u dr = 1` |
| `V(x)` | `V(r) + l(l + 1)ħ²/(2mr²)` |
| walls only where the potential has them | always a wall at `r = 0` |
| one state per level (no degeneracy) | `2l + 1` states per level |

**Example 9.18** (A particle in a spherical box). `V = 0` inside a sphere of radius 1 with an infinite wall (`ħ = m = 1`). The regular solutions are `u = r j_l(kr)`, with the *spherical Bessel functions* `j_0(x) = sin x/x`, `j_1(x) = sin x/x² − cos x/x`, …; the wall requires `j_l(k) = 0`, so `E = x²/2` at the zeros `x`. The program compares with zeros found by `scipy.special.spherical_jn` and `brentq`:

```text
--- Example 9.18: A particle in a spherical box
  V = 0 for r < 1, hbar = m = 1; radial FD with n = 2000 against x^2/2, j_l(x) = 0
  l = 0: FD 4.9348 19.7392   Bessel 4.9348 19.7392   (zeros 3.1416 6.2832)
  l = 1: FD 10.0954 29.8397   Bessel 10.0954 29.8398   (zeros 4.4934 7.7253)
  l = 2: FD 16.6087 41.3596   Bessel 16.6087 41.3596   (zeros 5.7635 9.0950)
```

For `l = 0`, `u = sin(kr)` and the levels `n²π²/2` are those of the infinite well of width 1 in [Chapter 4](04-square-wells.md#411-standing-waves-between-hard-walls), the 4.9348 of the computational-physics book, §11.1: an s state in a sphere is a particle in a one-dimensional box. For `l = 1`, `j_1(x) = 0` is `tan x = x`, and the barrier pushes the level from 4.93 to 10.10. The last-digit difference at 29.8397 is the `O(h²)` error, below the exact value as in [Chapter 4](04-square-wells.md#442-convergence-and-the-edge-of-a-step).

#### Degeneracy and Shells

`m` does not appear in the radial equation, so each radial level with a given `l` holds `2l + 1` states. This *rotational degeneracy* is pure symmetry: `[H, L±] = 0`, so the ladder carries an eigenstate into others of the same energy. A magnetic field supplies a direction and splits them (the Zeeman effect). Levels are labelled by a number and a letter, s, p, d, f, g, h for `l = 0, …, 5`, and with two spin states each holds `2(2l + 1)` particles of spin one-half. Filling them in order gives a *shell structure*, the Pauli principle's seats in a theatre of [Chapter 12](12-entanglement-and-bell.md#1212-slater-determinants-and-pauli-exclusion). In hydrogen ([Chapter 10](10-hydrogen.md#1023-accidental-degeneracy)) the levels with the same principal number but different `l`, such as 2s and 2p, coincide; in a generic central potential they do not, and the order of the shells depends on the shape of `V(r)`.

**Example 9.19** (Shells of the spherical box). The lowest Bessel zeros for `l ≤ 6`, sorted:

```text
--- Example 9.19: Shells of the spherical box
  level  x = ka     E = x^2/2   2l+1   states (x2 for spin)  running total
   1s     3.1416     4.9348     1          2              2
   1p     4.4934    10.0954     3          6              8
   1d     5.7635    16.6087     5         10              18
   2s     6.2832    19.7392     1          2              20
   1f     6.9879    24.4156     7         14              34
   2p     7.7253    29.8398     3          6              40
   1g     8.1826    33.4772     9         18              58
   2d     9.0950    41.3596     5         10              68
   1h     9.3558    43.7656    11         22              90
   3s     9.4248    44.4132     1          2              92
```

The order 1s, 1p, 1d, 2s, 1f, … differs from hydrogen's, because a flat-bottomed well favours high `l` more than the Coulomb potential does. Sodium clusters, whose valence electrons move nearly freely in a sphere, show their strongest abundance peaks at 8, 20, 40, 58 and 92, all of them among these running totals. Nuclei have the magic numbers 2, 8, 20, 28, 50, 82, 126; a spherical well gives the first three, and the rest need the spin–orbit coupling of a second course.

#### Exercises

**Exercise 9.17.** Why is `|u(r)|²`, not `|R(r)|²`, the probability density in `r`? Illustrate with the hydrogen ground state.

<details><summary>Answer</summary>

The shell between `r` and `r + dr` has volume `4πr² dr`, and `|ψ|² = |u|²|Y|²/r²`, so the shell holds probability `|u|² dr`. For hydrogen's ground state ([Chapter 10](10-hydrogen.md#1022-the-radial-functions)), `|R|²` is largest at the nucleus while `|u|²` peaks at the Bohr radius.

</details>

**Exercise 9.18.** Explain why the `l = 0` levels of a sphere of radius `a` are the odd-parity levels of a one-dimensional well of width `2a`.

<details><summary>Answer</summary>

For `l = 0` the radial equation is `−(ħ²/2m)u″ = Eu` with `u(0) = u(a) = 0`. Continuing `u` oddly to `r < 0` gives a solution on `[−a, a]` vanishing at the centre. The condition `u(0) = 0` throws away the even states, which is why a three-dimensional well needs a minimum depth to bind (Exercise 9.21).

</details>

**Exercise 9.19.** Using Example 9.19, how many spin-½ particles fit into the spherical box below `E = 30` (in units `ħ²/(ma²)`)? Which level fills next?

<details><summary>Answer</summary>

Everything up to 2p at 29.8398: `2 + 6 + 10 + 2 + 14 + 6 = 40`. The next level is 1g at 33.4772, with 18 places.

</details>

### 9.3.2 The Centrifugal Barrier

The new term `l(l + 1)ħ²/(2mr²)` decides how close to the centre a particle with angular momentum can come.

#### The Effective Potential

`V_eff = V(r) + l(l + 1)ħ²/(2mr²)` is the potential of the radial motion; `centrifugal_potential(l, r)` returns the second term. Classically a skater pulling in her arms spins faster, because `L` is conserved: the sideways energy `L²/(2mr²)` grows without bound as `r → 0`, so a particle with `L ≠ 0` cannot reach the centre. For the oscillator, `V_eff = r²/2 + l(l + 1)/(2r²)` has its minimum at `r_min = (l(l + 1))^{1/4}`, where `V_eff = √(l(l + 1))`, and its curvature there is `1 + 3l(l + 1)/r_min⁴ = 4` for every `l`. Small radial oscillations thus have frequency `ω_r = 2ω`, just as a centred elliptical orbit in a harmonic trap has its radius oscillate twice per revolution.

**Example 9.20** (The effective potential of the 3D oscillator). Numerical minimum against closed forms, and the lowest level `E = l + 3/2` above the minimum:

```text
--- Example 9.20: The effective potential of the 3D oscillator
  l   r_min (numeric)  (l(l+1))^(1/4)   V_eff,min   sqrt(l(l+1))   lowest E   E - V_eff,min
   1     1.189207        1.189207        1.414214     1.414214    2.5000     1.0858
   2     1.565085        1.565085        2.449490     2.449490    3.5000     1.0505
   3     1.861210        1.861210        3.464102     3.464102    4.5000     1.0359
  10     3.238532        3.238532        10.488088     10.488088    11.5000     1.0119
```

The lowest level sits above the bottom of the effective well by an amount tending to 1: the zero-point energy `ħω_r/2 = ħω` of the radial oscillation, the uncertainty-principle energy of [Chapter 5](05-harmonic-oscillator.md#512-ladder-operators) for a parabola of frequency `2ω`. Each further radial node costs `ħω_r = 2ħω`, the `2n_r` of the level formula.

#### Behaviour Near the Origin

Near the origin the barrier dominates any potential less singular than `1/r²`, and `u″ ≈ l(l + 1)u/r²`. Trying `u = r^s` gives `s(s − 1) = l(l + 1)`, so `s = l + 1` or `s = −l`. The second is not normalizable for `l ≥ 1`, and for `l = 0` it is `R ∝ 1/r`, excluded because `∇²(1/r) = −4πδ³(r)` (Exercise 9.20). So

    u ∝ r^{l+1},      R ∝ r^l      as r → 0.

The probability within a radius `ρ` grows like `ρ^{2l+3}`: the barrier pushes the wave function out of the centre, harder for larger `l`. Only s states have `|ψ(0)|² ≠ 0`, which is why only s electrons feel the nucleus at contact, in hydrogen's 21 cm hyperfine line and in the capture of an inner electron by a nucleus.

**Example 9.21** (u grows like r^(l+1)). The slope of `ln u` against `ln r` between 0.1 and 0.2 for each oscillator ground state, against the exact secant slope of `u = r^{l+1}e^{−r²/2}`:

```text
--- Example 9.21: u grows like r^(l+1)
  ground state of each l, V = r^2/2, r_max = 10, n = 1500; slope of ln u between r = 0.1 and 0.2
  l   measured slope   exact for r^(l+1) e^(-r^2/2)   l + 1
  0      0.9784             0.9784                1
  1      1.9784             1.9784                2
  2      2.9784             2.9784                3
  3      3.9775             3.9784                4
```

The grid reproduces the power law to three or four digits; the small miss at `l = 3` is the finite-difference error where `u` rises steeply from tiny values. Because high-`l` states vanish so strongly at the origin, the awkward region near `r = 0` hardly affects them.

#### Exercises

**Exercise 9.20.** Why must `u = rR` vanish at the origin for `l = 0`? What is wrong with `R ∝ 1/r`, which solves the free radial equation for `r > 0`?

<details><summary>Answer</summary>

`R` must be finite, so `u → 0`. `R = 1/r` solves `∇²R = 0` only away from the origin: the flux of `∇(1/r)` through any surface around it is `−4π` (Gauss), so `∇²(1/r) = −4πδ³(r)`. Then `Hψ = Eψ` holds only with an extra point interaction at the centre: a different problem.

</details>

**Exercise 9.21.** A spherical well has `V = −V₀` for `r < a`. Using `u(0) = 0` and the odd-state condition of [Chapter 4](04-square-wells.md#422-the-dimensionless-problem-and-its-graphical-solution), show that it binds an s state only if `z₀ = a√(2mV₀)/ħ > π/2`. For `a = ħ = m = 1`, check with `radial_levels_uniform` at `V₀ = 1.1` and `1.4`.

<details><summary>Answer</summary>

`u(0) = 0` keeps only odd states, and the first appears at `z₀ = π/2`, i.e. `V₀ = π²/8 = 1.2337`. With `r_max = 40` and `n = 8000`, the lowest `l = 0` level is `+0.0023` at `V₀ = 1.1` (a box state of the continuum) and `−0.0135` at `1.4` (bound). In three dimensions a weak attraction need not bind; the deuteron barely binds and has no excited states.

</details>

**Exercise 9.22.** For the Coulomb potential, does the barrier still dominate near the origin? What is `u` for `l = 0` there?

<details><summary>Answer</summary>

Yes: `1/r²` beats `1/r`, so `u ∝ r^{l+1}` for every `l`; for `l = 0`, `R → const`. The Coulomb term enters at the next order, `R ≈ R(0)(1 − r/a₀)`, a cusp at the nucleus that limits the uniform grid in [Chapter 10](10-hydrogen.md#1043-where-intuition-fails-the-cusp-on-a-uniform-grid).

</details>

### 9.3.3 The Isotropic Oscillator

The 3D oscillator `V = mω²r²/2` can be solved as three Cartesian oscillators or as a central-potential problem. Comparing the two reveals more degeneracy than rotations explain.

#### Levels on the Radial Grid

In oscillator units the exact levels are `E = 2n_r + l + 3/2`, with `n_r` the number of nodes of `u` in `r > 0`.

**Example 9.22** (The 3D oscillator on the radial grid). The course's own test, `r_max = 10`, `n = 1500`:

```text
--- Example 9.22: The 3D oscillator on the radial grid
  V = r^2/2 (hbar = m = omega = 1), r_max = 10, n = 1500
  l = 0: 1.499993  3.499965  5.499915   exact 1.5  3.5  5.5
  l = 1: 2.499991  4.499964  6.499915   exact 2.5  4.5  6.5
  l = 2: 3.499993  5.499968  7.499922   exact 3.5  5.5  7.5
  h = 0.006662
  l = 0 against the odd 1D levels n + 1/2 - h^2 (2n^2 + 2n + 1)/32, n = 1, 3, 5: 1.499993  3.499965  5.499915
```

Every level agrees to better than `10⁻⁴`, and lies slightly below. The last line explains the `l = 0` errors digit for digit: the `l = 0` problem with `u(0) = 0` is the one-dimensional oscillator restricted to its odd states `n = 1, 3, 5`, and [Chapter 5](05-harmonic-oscillator.md#541-the-finite-difference-levels) derived their finite-difference error `−h²(2n² + 2n + 1)/32`. The three-dimensional calculation inherits the one-dimensional error formula.

#### Counting States Two Ways

In Cartesian coordinates, `E = ħω(N + 3/2)` with `N = n_x + n_y + n_z`, and there are `(N + 1)(N + 2)/2` ways to write `N` as such a sum (place two dividers among `N + 2` slots). In spherical coordinates, level `N = 2n_r + l` contains `l = N, N − 2, …`, each with `2l + 1` states. The two counts must agree.

**Example 9.23** (Counting the states of level N two ways).

```text
--- Example 9.23: Counting the states of level N two ways
  N   E      Cartesian (n_x, n_y, n_z)   (n_r, l) pairs        states   (N+1)(N+2)/2
  0   1.5            1                 (0,0)                    1         1
  1   2.5            3                 (0,1)                    3         3
  2   3.5            6                 (0,2) (1,0)              6         6
  3   4.5           10                 (0,3) (1,1)             10        10
  4   5.5           15                 (0,4) (1,2) (2,0)       15        15
  5   6.5           21                 (0,5) (1,3) (2,1)       21        21
```

They agree for every `N`. Level 2 holds a d multiplet and an s state: the six quadratics of Example 9.3, split into `l = 2` and `r²`. No coincidence: the Cartesian states of level `N` are degree-`N` polynomials times `e^{−r²/2}`, and [Sub chapter 9.1](#91-the-angular-momentum-algebra) already sorted those by `l`.

#### Accidental Degeneracy

Rotational symmetry requires the `2l + 1` states of one `l` to share an energy, not different `l`. In the spherical box, 2s and 1d differ by 3.13 units. In the oscillator, `(n_r, l) = (1, 0)` and `(0, 2)` both have `E = 7/2`. Such a degeneracy is called *accidental*, but it never is: the isotropic oscillator has a larger hidden symmetry, SU(3), which mixes the three Cartesian oscillators and contains the rotations; its multiplets are the whole levels `N`. Hydrogen ([Chapter 10](10-hydrogen.md#1023-accidental-degeneracy)) has its own hidden symmetry, which makes its levels independent of `l`. On the grid the degeneracy is broken slightly; if that is discretization error, it must shrink like `h²`.

**Example 9.24** (Accidental degeneracy is exact; its grid splitting is O(h^2)).

```text
--- Example 9.24: Accidental degeneracy is exact; its grid splitting is O(h^2)
  E(n_r = 1, l = 0) - E(n_r = 0, l = 2), both exactly 7/2
  n =  750, h = 0.01332: gap -1.11e-04
  n = 1500, h = 0.00666: gap -2.77e-05
  n = 3000, h = 0.00333: gap -6.94e-06
  ratios 3.99  4.00  (h^2 scaling: 4)
  spherical box for comparison: E(2s) - E(1d) = 3.1305 (no degeneracy)
```

The gap falls fourfold each time `h` halves: pure `O(h²)` error, `2.8 × 10⁻⁵` at the course's `n = 1500`. The spherical box, with the same rotational symmetry and no hidden one, splits 2s from 1d by 3.1305, which no refinement removes. Comparing the two potentials separates what symmetry requires from what the grid produces.

#### Exercises

**Exercise 9.23.** Count the states at `E = (9/2)ħω` (`N = 3`) from the `(n_r, l)` pairs.

<details><summary>Answer</summary>

`(1, 1)` and `(0, 3)`: `3 + 7 = 10 = 4 · 5/2`.

</details>

**Exercise 9.24.** Which `l` occur at `N = 4`, and which polynomials of [Sub chapter 9.1](#91-the-angular-momentum-algebra) do they correspond to?

<details><summary>Answer</summary>

`l = 4, 2, 0`: `9 + 5 + 1 = 15` states, the quartics, which contain `l = 4`, `r²` times the `l = 2` quadratics, and `r⁴`. The program's `L²` spectrum on degree 4 is 0 once, 6 five times and 20 nine times.

</details>

**Exercise 9.25.** Apply Richardson extrapolation, `(4E(h/2) − E(h))/3`, to the `l = 0` ground level with `n = 749` and `1499` (`h = 1/75` and `1/150`).

<details><summary>Answer</summary>

`E(1/75) = 1.49997222` and `E(1/150) = 1.49999306` give `1.50000000`, within `10⁻⁸`: the leading error `−5h²/32` cancels, as in [Chapter 4](04-square-wells.md#442-convergence-and-the-edge-of-a-step).

</details>

**Exercise 9.26.** The two-dimensional isotropic oscillator has `E = ħω(n_x + n_y + 1)`. Show that level `N` has degeneracy `N + 1` and find the allowed `L_z`. Is the degeneracy accidental?

<details><summary>Answer</summary>

`n_x = 0, …, N` gives `N + 1` states. In polar coordinates they have `L_z = mħ` with `m = N, N − 2, …, −N`. Rotations in the plane only require `±m` to be degenerate, so the full `(N + 1)`-fold degeneracy comes from a hidden symmetry again, SU(2) here.

</details>

## 9.4 The Vector Model and Its Limits

Atomic physics draws angular momentum as an arrow of length `√(l(l + 1)) ħ` with projection `mħ`, precessing on a cone about `z`. This *vector model* is useful bookkeeping, and part of it is exactly right. This sub chapter separates that part, one inequality, from the part that fails, the arrow itself.

### 9.4.1 The Cone That Never Closes

A classical top can spin with `L` exactly along `z`. A quantum state with `l > 0` never can.

#### The Cone Angle

In `|l, m⟩`, `L_x² + L_y² = L² − L_z²` gives

    ⟨L_x²⟩ + ⟨L_y²⟩ = (l(l + 1) − m²) ħ²,

which is `lħ² > 0` even for `m = l`. The perpendicular components cannot both vanish: a state with sharp `L_x = L_y = 0` would be annihilated by `[L_x, L_y] = iħL_z`, and so have `L_z = 0` too. The arrow's angle to `z`, `cos α = m/√(l(l + 1))`, is the module's `vector_model_angle(l, m)`. For `m = l`, `tan α = 1/√l`, never zero.

**Example 9.25** (The cone angle).

```text
--- Example 9.25: The cone angle
  l    m   sqrt(l(l+1))   cone angle (deg)   <L_x^2> + <L_y^2>
   1   1     1.4142          45.00             1.0000
   2   2     2.4495          35.26             2.0000
   2   1     2.4495          65.91             5.0000
   2   0     2.4495          90.00             6.0000
  10  10     10.4881          17.55             10.0000
```

At `l = 1` the best alignment is 45°: a p electron with maximal `L_z` has as much `L²` in the perpendicular plane as along the axis. At `l = 10` the cone has closed only to 17.55°. In `|2, 0⟩` all of `L²` lies in the perpendicular plane.

Compare spin one-half. The same formula with `j = ½`, `m = ½` gives a cone angle of `arccos(1/√3) = 54.74°`. Yet [Chapter 8](08-spin.md#831-every-spinor-points-somewhere) drew the state `|↑⟩` as a Bloch vector pointing exactly along `z`. There is no contradiction: the Bloch vector is `⟨σ⟩`, an *expectation value*, whose length is 1 for every pure state, while the vector-model arrow pretends to be the operator `S` itself, whose squared length is `(3/4)ħ²`. The last topic of this section, [The Precessing Top](#the-precessing-top), shows that the expectation-value vector is the part of the picture that survives.

#### Measuring a Perpendicular Component

The arrow suggests that `L_x` has some value at each instant, just unknown. Quantum mechanics says otherwise. `L_x` has the spectrum `−lħ … lħ` (Example 9.7), and a measurement in `|l, m⟩` returns one of these with probability `|⟨l, k_x|l, m⟩|²`. Since `L_x = (L₊ + L₋)/2` changes `m`, `⟨L_x⟩ = 0`. A rotation by 90° about `z` turns `L_x` into `L_y` and multiplies `|l, m⟩` only by the phase `e^{−iπm/2}`, so `⟨L_x²⟩ = ⟨L_y²⟩`, and each is half of the sum above:

    ΔL_x = ħ √((l(l + 1) − m²)/2).

**Example 9.26** (Measuring L_x in the states |2, m⟩). The program diagonalizes `J_x` for `l = 2` and projects:

```text
--- Example 9.26: Measuring L_x in the states |2, m>
  state     P(L_x = +2, +1, 0, -1, -2)            <L_x>   Delta L_x   sqrt((6 - m^2)/2)
  |2,+2>   0.0625 0.2500 0.3750 0.2500 0.0625   +0.000    1.0000      1.0000
  |2,+1>   0.2500 0.2500 0.0000 0.2500 0.2500   +0.000    1.5811      1.5811
  |2,0>    0.3750 0.0000 0.2500 0.0000 0.3750   +0.000    1.7321      1.7321
  |2,-1>   0.2500 0.2500 0.0000 0.2500 0.2500   +0.000    1.5811      1.5811
  |2,-2>   0.0625 0.2500 0.3750 0.2500 0.0625   +0.000    1.0000      1.0000
```

Every distribution is symmetric, and the spreads match. The top state gives `1/16, 4/16, 6/16, 4/16, 1/16`, the binomial distribution of four coin tosses: `|l, l⟩` behaves like `2l` spins one-half all pointing up, each giving `±½` along `x` with the `cos²(90°/2) = ½` of [Chapter 8](08-spin.md#832-measuring-along-an-arbitrary-axis). How angular momenta add in this way is a subject for a second course. The zeros in the `|2, ±1⟩` and `|2, 0⟩` rows are reflection selection rules (Exercise 9.28). No row has a sharp value set by an arrow's orientation.

#### The Precessing Top

The precession of the vector model comes from dynamics. A top in gravity, or a magnetic moment in `B ẑ`, feels a torque that swings its axis around a cone at fixed tilt; [Chapter 8](08-spin.md#841-larmor-precession) found the Bloch vector of a spin doing the same at the Larmor frequency. For any `l`, `H = ωL_z` and `d⟨A⟩/dt = (i/ħ)⟨[H, A]⟩` give

    d⟨L_x⟩/dt = −ω⟨L_y⟩,      d⟨L_y⟩/dt = ω⟨L_x⟩,      d⟨L_z⟩/dt = 0,

a rotation of the expectation vector `⟨L⟩` about `z`.

**Example 9.27** (A precessing top: ⟨L⟩ in a field). `|2, 2⟩` tilted by `β = 60°` about `y` with `exp(−iβJ_y)`, then evolved with `unitary_propagator`:

```text
--- Example 9.27: A precessing top: <L> in a field
  |2, 2> tilted by 60 deg about y, H = omega L_z (omega = 1)
  t        <L_x>     <L_y>     <L_z>    |<L>|    Delta L_z
  0.000   +1.7321   +0.0000   +1.0000   2.0000   0.8660
  1.571   +0.0000   +1.7321   +1.0000   2.0000   0.8660
  3.142   -1.7321   +0.0000   +1.0000   2.0000   0.8660
  4.712   +0.0000   -1.7321   +1.0000   2.0000   0.8660
  |<L>| = l = 2, against sqrt(l(l+1)) = 2.4495
```

`⟨L⟩ = 2(sin 60° cos ωt, sin 60° sin ωt, cos 60°)` turns counterclockwise at fixed tilt, exactly like a top's axis. This is the honest vector model: it describes expectation values, whose motion is classical, as Ehrenfest's theorem ([Chapter 5](05-harmonic-oscillator.md#532-motion-without-spreading)) promises for a Hamiltonian linear in the generators. Two details betray the quantum state. `|⟨L⟩|` is `lħ = 2ħ`, not `√6 ħ`: the missing `lħ²` of `⟨L²⟩` is in the fluctuations. And `ΔL_z = √(l/2) sin β = 0.8660` is constant, because `L_z` commutes with `H`.

#### Exercises

**Exercise 9.27.** Compute `⟨L_x²⟩` in `|2, 1⟩` from the formula and from Example 9.26's probabilities.

<details><summary>Answer</summary>

`(6 − 1)ħ²/2 = 5ħ²/2`; and `(4 + 1 + 1 + 4)/4 = 5/2`.

</details>

**Exercise 9.28.** Why does `L_x` never give 0 in `|2, ±1⟩`? Hint: the `L_x = 0` eigenfunction for `l = 2` is `Y_2^0` with the `x` axis as polar axis.

<details><summary>Answer</summary>

It is proportional to `(3x² − r²)/r²`, even under `z → −z`, while `|2, ±1⟩ ∝ z(x ± iy)/r²` is odd. Their overlap is odd in `z` and vanishes. The reflection `x → −x` explains the zeros at `L_x = ±ħ` in `|2, 0⟩` the same way: those eigenfunctions are proportional to `x(y ± iz)/r²`, odd in `x`, while `|2, 0⟩ ∝ (3z² − r²)/r²` is even.

</details>

**Exercise 9.29.** Derive and solve the precession equations of Example 9.27.

<details><summary>Answer</summary>

`(i/ħ)ω[L_z, L_x] = −ωL_y` and `(i/ħ)ω[L_z, L_y] = ωL_x`. With `⟨L_x⟩(0) = l sin β`, `⟨L_y⟩(0) = 0`: `⟨L_x⟩ = l sin β cos ωt`, `⟨L_y⟩ = l sin β sin ωt`.

</details>

### 9.4.2 Uncertainty for Rotations

The perpendicular components obey their own uncertainty relation, which picks out the states closest to a classical arrow.

#### Robertson's Bound for Two Components

Robertson's inequality from [Chapter 3](03-uncertainty.md#332-robertsons-inequality), `ΔA ΔB ≥ ½|⟨[A, B]⟩|`, with `[L_x, L_y] = iħL_z` gives

    ΔL_x ΔL_y ≥ (ħ/2) |⟨L_z⟩|,

with a state-dependent right-hand side, unlike `Δx Δp ≥ ħ/2`. In `|l, m⟩` the left side is `(l(l + 1) − m²)ħ²/2` and the right side `|m|ħ²/2`; equality requires `|m| = l`. So `|l, ±l⟩` are the *minimum-uncertainty states* of rotations, as the Gaussian is for `x` and `p` and the coherent state for the oscillator of [Chapter 5](05-harmonic-oscillator.md#531-eigenstates-of-the-lowering-operator). Rotated copies of `|l, l⟩`, as in Example 9.27, are called spin coherent states.

**Example 9.28** (Robertson's bound for L_x and L_y). With the module's `operator_spread` and `robertson_bound`:

```text
--- Example 9.28: Robertson's bound for L_x and L_y
  state     Delta L_x   Delta L_y   product   bound |<L_z>|/2
  |1,1>     0.7071      0.7071      0.5000    0.5000
  |2,2>     1.0000      1.0000      1.0000    1.0000
  |10,10>   2.2361      2.2361      5.0000    5.0000
  |2,1>     1.5811      1.5811      2.5000    0.5000
  |2,0>     1.7321      1.7321      3.0000    0.0000
```

The states `|l, l⟩` sit exactly on the bound, with `ΔL_x = √(l/2) ħ`; `|2, 1⟩` lies a factor 5 above, and `|2, 0⟩` infinitely. Note that `ΔL_x` *grows* with `l`; only the relative spread `ΔL_x/(lħ) = 1/√(2l)` shrinks.

#### The Slow Classical Limit

The relative fuzziness of the arrow is the cone angle `arctan(1/√l) ≈ 1/√l`. It shrinks only as an inverse square root: halving it takes four times the `l`. But a macroscopic body has an enormous `l`.

**Example 9.29** (How slowly the cone closes). The angle for growing `l`, then a toy top, a solid disc of 50 g and radius 2 cm at 20 revolutions per second (`I = ½MR²`):

```text
--- Example 9.29: How slowly the cone closes
  l          cone angle (rad)   1/sqrt(l)       ratio
  1          7.853982e-01       1.000000e+00    0.785398
  10         3.062774e-01       3.162278e-01    0.968534
  100        9.966865e-02       1.000000e-01    0.996687
  10000      9.999667e-03       1.000000e-02    0.999967
  100000000  1.000000e-04       1.000000e-04    1.000000
  toy top: I = 1.0e-05 kg m^2, omega = 125.66 rad/s, L = 1.2566e-03 J s
  l = L/hbar = 1.192e+31, cone angle = 2.9e-16 rad
```

The ratio column confirms the `1/√l` law; at `l = 1` the exact `π/4` lies 21% below it. The toy top has `l ≈ 10³¹` and a cone of `3 × 10⁻¹⁶` rad, far below any measurement: its angular momentum points along its axis for every practical purpose. For an electron with `l = 1` or 2, the cone's half-angle is 45° or 35°, and the arrow is a cartoon.

| | classical top | vector model | eigenstate of `L²` and `L_z` |
|---|---|---|---|
| length of `L` | any | `√(l(l + 1)) ħ` | `L²` sharp, `l(l + 1)ħ²` |
| `L_z` | any | `mħ` | sharp, `mħ` |
| `L_x`, `L_y` | definite values | rotating, unknown | no values; spread `√((l(l + 1) − m²)/2) ħ` |
| along `z`? | possible | never: angle `≥ arctan(1/√l)` | never: `⟨L_x²⟩ + ⟨L_y²⟩ = lħ²` at `m = l` |
| precession | under a torque | always, by picture | of `⟨L⟩` in a field (Ehrenfest) |

#### Exercises

**Exercise 9.30.** Compute `ΔL_x ΔL_y` and the bound in `|l, l − 1⟩`. What is their ratio for large `l`?

<details><summary>Answer</summary>

`(l(l + 1) − (l − 1)²)ħ²/2 = (3l − 1)ħ²/2` against `(l − 1)ħ²/2`. The ratio tends to 3; for `l = 2` it is the factor 5 of Example 9.28.

</details>

**Exercise 9.31.** In `|l, 0⟩` the bound is zero. Could `L_x` and `L_y` then both be sharp? Which state has all three components sharp?

<details><summary>Answer</summary>

No: the bound is only a lower limit, and the product is `l(l + 1)ħ²/2`. Sharp `L_x` and `L_y` would force `L_z|ψ⟩ = 0` through `[L_x, L_y] = iħL_z`; then the other two commutators force `L_x|ψ⟩ = L_y|ψ⟩ = 0`, so `L²|ψ⟩ = 0`: only `l = 0`.

</details>

**Exercise 9.32.** At what `l` does the minimum cone angle first fall below 1°? Below `10⁻³` rad?

<details><summary>Answer</summary>

`l > 1/tan²(1°) = 3282.1`, so `l = 3283`. For `10⁻³` rad, `l > 1/tan²(10⁻³) = 999,999.33`, so `l = 10⁶`. Rotating molecules have `l` from 0 to about 100, so their quantization is plainly visible in their spectra.

</details>

## Further reading

- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press, 2018.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- R. Shankar, *Principles of Quantum Mechanics*, 2nd ed., Springer, 1994.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Wiley, 1977.
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic Theory*, 3rd ed., Pergamon Press, 1977.
- E. U. Condon and G. H. Shortley, *The Theory of Atomic Spectra*, Cambridge University Press, 1935.
- A. R. Edmonds, *Angular Momentum in Quantum Mechanics*, Princeton University Press, 1957.
- M. E. Rose, *Elementary Theory of Angular Momentum*, Wiley, 1957.
- H. P. Robertson, *The uncertainty principle*, Physical Review, 1929.
- G. H. Golub and J. H. Welsch, *Calculation of Gauss quadrature rules*, Mathematics of Computation, 1969.
