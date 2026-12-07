# Chapter 9 — Angular Momentum in Three Dimensions

The world has three dimensions, and almost everything in it turns: electrons around nuclei, molecules about their centres of mass, nuclei about their own axes, and the electron about nothing at all. Rotations are therefore everywhere in quantum mechanics, and the quantity that rotations conserve, angular momentum, labels nearly every state an experiment meets. The spectroscopic letters s, p, d, f of chemistry are angular-momentum quantum numbers. So are the shells of the periodic table, the rotational lines of molecules in a microwave oven and the magic numbers of nuclei.

This chapter builds angular momentum from the ground up and in an unusual order. It starts with three commutation relations, the only input, and derives from them alone the full spectrum: which values the total angular momentum can take, which values a component can take, and the matrices of every component for every allowed value. Only then does it turn to the familiar orbital angular momentum `L = r × p`, whose eigenfunctions are the spherical harmonics `Y_l^m(θ, φ)`, and to the central potentials `V(r)` of atoms and nuclei, where the three-dimensional Schrödinger equation collapses to the one-dimensional problem of Chapter 4 on a half-line, with one new term. The chapter ends by correcting a picture that every student draws and few question: angular momentum as an arrow precessing on a cone.

After this chapter you will be able to derive the angular-momentum spectrum from the commutators, build the matrices for any `j` with `angular_momentum_matrices`, evaluate and check spherical harmonics with `spherical_harmonic` and `spherical_harmonic_gram`, separate a central-potential problem and solve its radial equation with `radial_levels_uniform`, and say exactly what the vector model gets right and wrong. Spin one-half from Chapter 8 turns out to be the smallest case of the algebra, and the radial equation built here is the one that Chapter 10 solves for the hydrogen atom.

Units: every angular momentum is measured in units of `ħ`, so the course's functions return matrices with eigenvalues such as `1, 0, −1` that mean `ħ, 0, −ħ`. The grid calculations of Sub chapter 9.3 use `ħ = m = 1`, and the oscillator also sets `ω = 1`. The program `book/examples/ch09.py` produces and checks every number quoted below, and the notebook `notebooks/ch09-angular-momentum.ipynb` draws the plots that this text describes in words.

## 9.1 The Angular-Momentum Algebra

A rotation in three dimensions is described by three numbers, and so is angular momentum, but the quantum versions of its three components refuse to commute. This sub chapter derives the commutation relations from `[x, p] = iħ`, shows that the ladder they generate must stop at both ends, and turns the result into matrices that the course module builds for any allowed size.

### 9.1.1 Orbital Angular Momentum and Its Commutators

Classically the angular momentum of a particle about the origin is `L = r × p`. Quantum mechanics keeps the formula and replaces `r` and `p` by operators. Everything else in the sub chapter follows from what that replacement does to the commutators.

#### Angular Momentum as an Operator

Written out in components, `L = r × p` reads

    L_x = y p_z − z p_y,      L_y = z p_x − x p_z,      L_z = x p_y − y p_x.

Each term pairs a coordinate with the momentum along a *different* axis, and `[y, p_z] = 0`, so the order of the factors does not matter and each component is Hermitian. In the position representation `p = −iħ∇`, as in Chapter 3, so

    L_z = −iħ (x ∂/∂y − y ∂/∂x),

and the other two follow by cycling `x → y → z → x`. The operator `L_z` measures how a function changes when it is turned about the `z` axis: `x ∂_y − y ∂_x` is the derivative along the circle `x² + y² = const`, the direction in which a point moves when the plane spins.

A good way to see an operator act is to choose a space of functions it maps into itself. Every `L_i` contains one coordinate times one derivative, so it maps a polynomial of degree `d` in `x, y, z` to another polynomial of degree `d`. For `d = 1` the space is spanned by `x, y, z` and each `L_i` is a 3 × 3 matrix. Unlike a grid, this representation has no discretization error: the derivative of a monomial is exact integer arithmetic.

**Example 9.1** (L_z on the first-degree polynomials). Apply `L_z = −i(x ∂_y − y ∂_x)` (with `ħ = 1`) to `x`: only `−i(−y ∂_x)x = iy` survives. Applied to `y` it gives `−ix`, and applied to `z` it gives 0. So `L_z(x + iy) = iy + x = x + iy`, an eigenvalue `+1`, and likewise `L_z(x − iy) = −(x − iy)`. The program builds the matrices from the monomials and confirms it:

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

In polar coordinates `x ± iy = ρ e^{±iφ}`, so the eigenfunctions of `L_z` are the functions that wind once around the axis, forwards or backwards, and `z` does not wind at all. The three eigenvalues `+ħ, 0, −ħ` are the three `m` values of `l = 1`, which this chapter will meet again as the matrices of Example 9.6 and the harmonics `Y_1^m`.

#### The Commutation Relations

Take two components and expand. Of the four products in `[L_x, L_y] = [y p_z − z p_y, z p_x − x p_z]`, two commute because they share no coordinate–momentum pair along the same axis. The other two give

    [y p_z, z p_x] = y [p_z, z] p_x = −iħ y p_x,      [z p_y, x p_z] = x p_y [z, p_z] = iħ x p_y,

and their sum is `iħ(x p_y − y p_x) = iħ L_z`. Cycling the indices gives the full set,

    [L_x, L_y] = iħ L_z,      [L_y, L_z] = iħ L_x,      [L_z, L_x] = iħ L_y,

or compactly `[L_i, L_j] = iħ ε_ijk L_k`, where the Levi-Civita symbol `ε_ijk` is `+1` for a cyclic order of `x, y, z`, `−1` for an anticyclic order and 0 if an index repeats. The `iħ` of `[x, p]` from Chapter 3 has propagated into the rotations.

There is a classical shadow of this result. Two rotations of a book, first 90° about `x` and then 90° about `y`, leave it in a different orientation from the same rotations in the opposite order. Rotations about different axes do not commute, and the commutator of two small rotations is a small rotation about the third axis. The quantum commutators are the same fact written for the generators of rotations, with `iħ` as the exchange rate between operators and angles.

**Example 9.2** (The commutators, exactly, on polynomials). On the homogeneous polynomials of degree `d` there are `(d + 1)(d + 2)/2` monomials. The program builds `L_x, L_y, L_z` on each space up to `d = 4` and measures the largest entry of `[L_i, L_j] − iε_ijk L_k`:

```text
--- Example 9.2: The commutators, exactly, on polynomials
 degree  dimension  max|[L_i, L_j] - i eps_ijk L_k|
   1         3        0.0
   2         6        0.0
   3        10        0.0
   4        15        0.0
```

The error is zero, not merely small, because every matrix entry is a small integer times `i`. The relations hold on every finite polynomial space, and this observation matters later: unlike `[x, p] = iħ`, which no finite matrices can satisfy, the angular-momentum algebra fits into finite matrices perfectly well.

#### Compatible Observables

Since no two components commute, no state has sharp values of two of them, except the state with `L = 0`. One more operator does commute with all three: the squared length

    L² = L_x² + L_y² + L_z².

To show `[L², L_z] = 0`, use `[AB, C] = A[B, C] + [A, C]B`. The `L_z²` term commutes trivially. The other two give `L_x(−iħL_y) + (−iħL_y)L_x` and `L_y(iħL_x) + (iħL_x)L_y`, which cancel. The same argument works for `L_x` and `L_y`. So the largest set of compatible observables is `L²` together with one component, by convention `L_z`, and their common eigenstates carry two labels. This is the same idea as Chapter 3's compatible observables: commuting Hermitian operators share a basis of eigenvectors, and non-commuting ones in general do not.

**Example 9.3** (L² and L_z on second-degree polynomials). On the six monomials `x², y², z², xy, yz, zx`, the program forms `L²` and diagonalizes it:

```text
--- Example 9.3: L^2 and L_z on second-degree polynomials
L^2 eigenvalues on the 6 monomials of degree 2: 0 6 6 6 6 6
L^2 (x^2 + y^2 + z^2) = 0   max|[L^2, L_z]| = 0
```

Six functions split into a single function with `L² = 0` and five with `L² = 6ħ²`. The single one is `r² = x² + y² + z²`, which is unchanged by every rotation, so it has no angular momentum. The other five, such as `xy` and `3z² − r²`, are the `d` orbitals of chemistry. In the notation of the next section `6 = l(l + 1)` with `l = 2`, and five is `2l + 1`. Degree 2 contains `l = 2` and `l = 0`. In general the polynomials of degree `d` contain `l = d, d − 2, …`, because multiplying by `r²` lowers the degree available for angular structure by two.

#### Exercises

**Exercise 9.1.** Show from `[L_i, L_j] = iħ ε_ijk L_k` alone, without using `L = r × p`, that `[L², L_x] = 0`.

<details><summary>Answer</summary>

`[L_y², L_x] = L_y[L_y, L_x] + [L_y, L_x]L_y = −iħ(L_yL_z + L_zL_y)` and `[L_z², L_x] = L_z[L_z, L_x] + [L_z, L_x]L_z = iħ(L_zL_y + L_yL_z)`. They cancel, and `[L_x², L_x] = 0`. Only the commutators were used, so the result holds for spin and for any other angular momentum.

</details>

**Exercise 9.2.** Show that `[L_z, x] = iħy`, `[L_z, y] = −iħx` and `[L_z, z] = 0`. What do these relations say about how `r` behaves under rotations about `z`?

<details><summary>Answer</summary>

`[x p_y − y p_x, x] = −y[p_x, x] = iħy`, and similarly for `y`; `z` commutes with `x, y, p_x, p_y`. Acting on the constant function 1, `L_z x = iy` and `L_z y = −ix`, which is Example 9.1's matrix. The relations say that `(x, y, z)` transform among themselves like the components of a vector, with `L_z` generating the infinitesimal rotation `x → x − εy`, `y → y + εx`. An operator triple with `[L_i, V_j] = iħ ε_ijk V_k` is called a *vector operator*; `r`, `p` and `L` itself are examples.

</details>

**Exercise 9.3.** Predict the eigenvalues of `L²` on the ten polynomials of degree 3, with multiplicities, and name the three functions with the smaller eigenvalue.

<details><summary>Answer</summary>

Degree 3 contains `l = 3` and `l = 1`: `12ħ²` seven times and `2ħ²` three times, `7 + 3 = 10`. The `l = 1` functions are `r²x`, `r²y`, `r²z`: the factor `r²` is rotation invariant, so they rotate exactly like `x, y, z`. The program confirms the spectrum (`2 2 2 12 12 12 12 12 12 12`).

</details>

### 9.1.2 Ladder Operators and the Spectrum

From here on the argument uses only the commutators, so it applies to any three Hermitian operators `J_x, J_y, J_z` with `[J_i, J_j] = iħ ε_ijk J_k`. Such a triple is called an *angular momentum* `J`. Orbital `L` is one; the spin `S` of Chapter 8 is another, and so is any sum of the two. The common eigenstates of `J²` and `J_z` are written `|j, m⟩`, and the task is to find which labels are allowed.

#### Raising and Lowering

Define the *ladder operators*

    J₊ = J_x + iJ_y,      J₋ = J_x − iJ_y = (J₊)†.

Their commutator with `J_z` is

    [J_z, J±] = [J_z, J_x] ± i[J_z, J_y] = iħJ_y ± ħJ_x = ±ħ J±.

Apply `J_z` to `J±|j, m⟩` and use the commutator: `J_z J±|j, m⟩ = J±J_z|j, m⟩ ± ħJ±|j, m⟩ = (m ± 1)ħ J±|j, m⟩`. So `J₊` raises the `J_z` eigenvalue by one unit of `ħ` and `J₋` lowers it, while `J²` is unchanged because it commutes with both. This is exactly how `a†` and `a` moved the oscillator up and down its ladder of energies in Chapter 5, with `J_z` playing the role of the number operator.

There is one difference, and it decides everything. The oscillator ladder is bounded below but runs up forever. The angular-momentum ladder is bounded at *both* ends, because a component of a vector can never exceed its length. The ladder is a set of rungs on a ladder of fixed height: you can climb up and down, but you cannot leave the ladder.

**Example 9.4** (Climbing the ladder on x + iy, z, x − iy). On the first-degree polynomials, `L₊ = L_x + iL_y` and `L₋ = L_x − iL_y`. By hand, `L_x z = −iy` and `L_y z = ix`, so `L₊ z = −iy + i(ix) = −(x + iy)`. The program applies both ladders to the three `L_z` eigenfunctions of Example 9.1:

```text
--- Example 9.4: Climbing the ladder on x + iy, z, x - iy
  L+ (x + iy)  = 0
  L+ z         = (-1+0i)x (+0-1i)y
  L- (x + iy)  = (-2+0i)z
  L- z         = (+1+0i)x (+0-1i)y
  L- (x - iy)  = 0
with Y_1^1 ~ -(x + iy)/sqrt2 and Y_1^0 ~ z: L- Y_1^1 = 1.414214 Y_1^0 (sqrt 2 = 1.414214)
```

The chain is `x − iy ← z ← x + iy` under `L₋`, and it stops at both ends: `L₊` annihilates the top `x + iy` and `L₋` annihilates the bottom `x − iy`. The last line shows something subtler. If the top state is normalized with a minus sign, `−(x + iy)/√2`, then lowering it gives `+√2` times `z`, a real positive coefficient. That sign convention is the Condon–Shortley phase that the matrices and the spherical harmonics of this chapter follow.

#### Why the Ladder Must Stop

Write the eigenvalue of `J²` as `j(j + 1)ħ²`; this is only a way of naming a non-negative number, and its usefulness will appear in a moment. The products of ladder operators are

    J∓ J± = J_x² + J_y² ± i[J_x, J_y] = J² − J_z² ∓ ħJ_z.

The squared length of the raised or lowered state is therefore

    ‖J±|j, m⟩‖² = ⟨j, m|J∓J±|j, m⟩ = ħ² [j(j + 1) − m(m ± 1)].

A squared length cannot be negative. Suppose we keep raising. Each step adds 1 to `m`, and `m(m + 1)` eventually exceeds `j(j + 1)`, which would make a length imaginary. The only escape is that the raising produces the zero vector *exactly* at some top value `m_max`, so that `J₊|j, m_max⟩ = 0`. That requires `j(j + 1) = m_max(m_max + 1)`, whose admissible root is `m_max = j`. Lowering in the same way stops at `m_min = −j`, from `j(j + 1) = m_min(m_min − 1)`. Starting from the top and lowering, we reach the bottom in an integer number of steps, so `j − (−j) = 2j` is a non-negative integer. Hence

    j = 0, ½, 1, 3/2, 2, …,      m = −j, −j + 1, …, j − 1, j,

with `2j + 1` states for each `j`, and

    J²|j, m⟩ = j(j + 1)ħ² |j, m⟩,      J_z|j, m⟩ = mħ |j, m⟩,
    J±|j, m⟩ = ħ √(j(j + 1) − m(m ± 1)) |j, m ± 1⟩.

The phase of the last line is a choice: we take the coefficient real and positive, which is the Condon–Shortley convention (Condon and Shortley 1935). Half-integers are allowed by the algebra; whether a given physical angular momentum uses them is a separate question, which Section 9.2.1 answers for `L`.

A useful picture is a stack of coins sliding on a shelf of fixed length. The value `j` fixes the shelf, and the ladder moves the stack one coin-width at a time. If the coin width does not divide the shelf length into a whole number of steps, the stack eventually falls off the end, and the algebra registers that fall as a state of negative length.

**Example 9.5** (The ladder must stop: j = 3/2 against j = 5/4). The program starts at `m = j` and lowers, printing `‖J₋|j, m⟩‖²/ħ² = j(j + 1) − m(m − 1)` at each rung:

```text
--- Example 9.5: The ladder must stop: j = 3/2 against j = 5/4
j = 3/2: j(j+1) = 15/4; ||J-|j, m>||^2 = j(j+1) - m(m-1) for m = j, j-1, ...
   m = 3/2: 3,  m = 1/2: 4,  m = -1/2: 3,  m = -3/2: 0
j = 5/4: j(j+1) = 45/16; ||J-|j, m>||^2 = j(j+1) - m(m-1) for m = j, j-1, ...
   m = 5/4: 5/2,  m = 1/4: 3,  m = -3/4: 3/2,  m = -7/4: -2
qm.angular_momentum_matrices(1.25) raises ValueError: j must be a non-negative integer or half-integer
```

For `j = 3/2` the squared norms are 3, 4, 3 and then exactly 0: the ladder lands on `m = −3/2` and stops, after four states. For `j = 5/4` it steps over the end. The states `m = 1/4` and `m = −3/4` are fine, but lowering once more produces `m = −7/4`, below `−j`, and the next squared norm is `−2`. No vector has a negative squared length, so `j = 5/4` is impossible, and the course's `angular_momentum_ladders` refuses it with a `ValueError` rather than build a matrix that cannot exist.

#### Exercises

**Exercise 9.4.** Prove `J₊J₋ = J² − J_z² + ħJ_z` and use it to show that `j(j + 1) ≥ m²`, so that `|m| ≤ √(j(j + 1))` for every state.

<details><summary>Answer</summary>

`J₊J₋ = (J_x + iJ_y)(J_x − iJ_y) = J_x² + J_y² − i[J_x, J_y] = J_x² + J_y² + ħJ_z = J² − J_z² + ħJ_z`. Adding the two products gives `J_x² + J_y² = (J₊J₋ + J₋J₊)/2`, whose expectation value is a sum of squared norms and so non-negative. In `|j, m⟩` it equals `(j(j + 1) − m²)ħ²`, so `j(j + 1) ≥ m²`. This bounds `m` before the ladder argument decides the exact end points.

</details>

**Exercise 9.5.** Why can `j` not be `1/3`? Answer in one sentence using the ladder, then check what the module does with `angular_momentum_matrices(1/3)`.

<details><summary>Answer</summary>

The top `m = 1/3` and the bottom `m = −1/3` would have to be an integer number of unit steps apart, but they are `2/3` apart. The module computes `2j = 2/3`, finds that it is not an integer and raises `ValueError`, as it did for `5/4` in Example 9.5.

</details>

**Exercise 9.6.** Compute `‖J₊|2, 0⟩‖²` and `‖J₋|2, −1⟩‖²` from the formula, and check them against the matrices of `angular_momentum_ladders(2)`.

<details><summary>Answer</summary>

`j(j + 1) − m(m + 1) = 6 − 0 = 6` for the first, and `j(j + 1) − m(m − 1) = 6 − 2 = 4` for the second, so `6ħ²` and `4ħ²`. The matrix element `⟨2, 1|J₊|2, 0⟩ = √6` appears again in Example 9.11, there from a derivative of a spherical harmonic.

</details>

### 9.1.3 Matrices for Any j

The three lines of results above are a recipe: in the basis `|j, j⟩, |j, j − 1⟩, …, |j, −j⟩`, `J_z` is diagonal, `J₊` has entries only just above the diagonal, and `J_x` and `J_y` are built from the two ladders. This section follows the recipe in code and checks the result.

#### The Recipe in Code

Inverting the definitions gives `J_x = (J₊ + J₋)/2` and `J_y = (J₊ − J₋)/(2i)`. The course's `angular_momentum_ladders(j)` fills the superdiagonal of `J₊` with the square roots, in units of `ħ`:

```python
two_j = int(round(2 * j))
if abs(two_j - 2 * j) > 1e-12 or two_j < 0:
    raise ValueError("j must be a non-negative integer or half-integer")
m = j - np.arange(two_j + 1)                     # j, j-1, ..., -j
jp = np.zeros((two_j + 1, two_j + 1), dtype=complex)
for k in range(1, two_j + 1):                    # |m_k> -> |m_k + 1> = |m_{k-1}>
    jp[k - 1, k] = np.sqrt(j * (j + 1) - m[k] * (m[k] + 1))
return jp, dagger(jp)
```

and `angular_momentum_matrices(j)` returns `((J₊ + J₋)/2, (J₊ − J₋)/2i, diag(j, …, −j))`. Because the basis runs from `m = j` down, raising moves a state one row *up*: column `k` of `J₊` has its only entry in row `k − 1`. Getting this direction wrong transposes `J₊` and `J₋`, and flips the sign of `J_y`, an error that the commutator check below catches at once.

**Example 9.6** (The j = 1 matrices). For `j = 1`, `j(j + 1) = 2`, and the two superdiagonal entries are `√(2 − 0·1) = √2` (from `m = 0` to 1) and `√(2 − (−1)·0) = √2` (from `m = −1` to 0). Then `J_x = (1/√2)` times the matrix with ones beside the diagonal, and `J_y` the same with `∓i`:

```text
--- Example 9.6: The j = 1 matrices
basis m = 1, 0, -1 (units of hbar)
  J+                        J_x                       J_y / i                   J_z
  +0.0000 +1.4142 +0.0000   +0.0000 +0.7071 +0.0000   +0.0000 -0.7071 +0.0000   +1.0000 +0.0000 +0.0000
  +0.0000 +0.0000 +1.4142   +0.7071 +0.0000 +0.7071   +0.7071 +0.0000 -0.7071   +0.0000 +0.0000 +0.0000
  +0.0000 +0.0000 +0.0000   +0.0000 +0.7071 +0.0000   +0.0000 +0.7071 +0.0000   +0.0000 +0.0000 -1.0000
```

These are the matrices of a spin-1 particle, such as the deuteron or a massive vector boson in its rest frame, and of an orbital `p` state. They are a different basis for the same three operators as the 3 × 3 polynomial matrices of Example 9.1: there the basis was `x, y, z`, here it is the eigenbasis of `L_z`, whose members are proportional to `−(x + iy)/√2`, `z` and `(x − iy)/√2`.

#### Checking the Algebra

The module's matrices must satisfy three tests: the commutators, `J² = j(j + 1)` times the identity, and the fact that `J_x`, being just `J_z` seen from another direction, has the same eigenvalues `j, …, −j`. For `j = ½` the recipe gives entries `√(3/4 − (−½)(½)) = 1` and so `J = σ/2`, the Pauli matrices of Chapter 8.

**Example 9.7** (The algebra for j = 1/2 to 2). The program runs the three tests for four values of `j`, adds the trace of `J_z`, and for comparison prints the commutator of the oscillator's truncated ladder operators from Chapter 5:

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

All tests pass to round-off: `J²` is `0.75 = ½ · 3/2`, `2`, `3.75` and `6` times the identity, and `J_x` has exactly the spectrum of `J_z`. The last two lines make a comparison worth pausing on. The trace of any commutator of finite matrices is zero, since `Tr AB = Tr BA`. Chapter 5 found that this makes `[a, a†] = 1` impossible in a finite basis: truncation dumps a compensating `−4` into the last diagonal entry. Angular momentum has no such problem, because the right-hand side `iħJ_z` of its commutator has trace `Σ m = 0` by the symmetry of `m = −j … j`. The algebra of rotations closes on finite matrices; the algebra of translations, `[x, p] = iħ`, does not. That is why spin can live in `ℂ²` while position needs an infinite-dimensional space.

#### Rotations Relate the Components

Why must `J_x` have the same spectrum as `J_z`? Because space has no preferred direction. The operator `U = e^{−iϑ n̂·J/ħ}` rotates states by the angle `ϑ` about the unit vector `n̂`. Chapter 8 met it for spin one-half as `R(ϑ, n̂) = e^{−iϑ n̂·σ/2}`. A rotation by `+90°` about `y` turns the `z` axis into the `x` axis, and correspondingly `U J_z U† = J_x` with `U = e^{−i(π/2)J_y/ħ}`. Similar matrices have the same eigenvalues, so the spectrum of `J_x` is that of `J_z`.

A full turn, `ϑ = 2π` about `z`, multiplies `|j, m⟩` by `e^{−2πim}`. For integer `m` this is 1; for half-integer `m` it is `−1`. All `m` of one multiplet differ by integers, so the sign is the same for the whole multiplet: `(−1)^{2j}`.

**Example 9.8** (Rotating J_z into J_x). The program forms `U = exp(−i(π/2)J_y)` with `scipy.linalg.expm`, checks `UJ_zU† = J_x`, and evaluates the full-turn operator `exp(−2πiJ_z)`:

```text
--- Example 9.8: Rotating J_z into J_x
  j     max|U J_z U+ - J_x|   exp(-2 pi i J_z)
  1/2   below 1e-13          -1 x identity
    1   below 1e-13          +1 x identity
  3/2   below 1e-13          -1 x identity
    2   below 1e-13          +1 x identity
```

The first column is the rotational symmetry behind the `J_x` spectrum of Example 9.7. The second generalizes Chapter 8's result that a spinor changes sign after one turn: every half-integer `j` does, every integer `j` does not. Orbital wave functions, which are ordinary functions of position, must come back to themselves after one turn, which is the first hint of why orbital angular momentum has integer `l`.

#### Exercises

**Exercise 9.7.** For `j = 1`, find the eigenvector of `J_x` with eigenvalue `+ħ` in the `J_z` basis. If `J_z` is then measured, what are the probabilities of `m = 1, 0, −1`?

<details><summary>Answer</summary>

From the matrix of Example 9.6, `(1/√2)(b, a + c, b) = (a, b, c)` gives `a = c` and `b = √2 a`, so the normalized vector is `(1/2, 1/√2, 1/2)`. The probabilities are `1/4, 1/2, 1/4`. This is the spin-1 analogue of Chapter 8's `cos²(θ/2)`: at `θ = 90°` a spin one-half gives `½, ½`, and the spin-1 result is the binomial distribution of two such halves, `(½ + ½)²`.

</details>

**Exercise 9.8.** Show that `Tr J_x² = Tr J_y² = Tr J_z²` and hence that `Tr J_z² = j(j + 1)(2j + 1)/3`. Check it for `j = 2`.

<details><summary>Answer</summary>

The rotation of Example 9.8 gives `J_x = UJ_zU†`, so `Tr J_x² = Tr UJ_z²U† = Tr J_z²`, and similarly for `J_y`. Then `3 Tr J_z² = Tr J² = j(j + 1)(2j + 1)`. For `j = 2`: `4 + 1 + 0 + 1 + 4 = 10 = 2 · 3 · 5/3`.

</details>

**Exercise 9.9.** A rotation by `2π` multiplies a `j = 3/2` state by `−1`. Can any measurement on a single isolated `j = 3/2` system detect this sign? How did Chapter 8's neutron experiments see it?

<details><summary>Answer</summary>

No: an overall factor `−1` cancels in every probability `|⟨a|ψ⟩|²` and every expectation value. The sign is observable only relative to a reference that was not rotated, by interfering the rotated beam with an unrotated one. The neutron interferometers of Chapter 8 did exactly that and found the `4π` periodicity.

</details>

## 9.2 Orbital Angular Momentum and the Spherical Harmonics

The algebra allows `j = 0, ½, 1, 3/2, …`, but it does not say which of these values a given physical system uses. For orbital angular momentum the answer comes from geometry: `L` acts on wave functions defined on a sphere, and a wave function must be single-valued. This sub chapter writes `L` as a differential operator, finds its eigenfunctions, the spherical harmonics, and checks their orthonormality with a quadrature that is exact rather than approximate.

### 9.2.1 Angular Momentum as a Differential Operator

Spherical coordinates are the natural language for rotations: a rotation about `z` changes only `φ`, and no rotation changes `r`. Rewriting `L` in these coordinates turns the algebra into partial differential equations on the sphere.

#### Spherical Coordinates

With `x = r sin θ cos φ`, `y = r sin θ sin φ` and `z = r cos θ`, the polar angle `θ` runs from 0 at the north pole to `π` at the south pole, and the azimuth `φ` runs once around the `z` axis. The chain rule gives `∂/∂φ = (∂x/∂φ)∂_x + (∂y/∂φ)∂_y = −y ∂_x + x ∂_y`, which is exactly the bracket in `L_z`. So

    L_z = −iħ ∂/∂φ.

A rotation about `z` slides a function along `φ`, and `L_z` is the generator of that slide, just as `p = −iħ ∂/∂x` generates translations along `x`. The other components are messier but follow the same way:

    L² = −ħ² [ (1/sin θ) ∂_θ(sin θ ∂_θ) + (1/sin²θ) ∂_φ² ],
    L± = ħ e^{±iφ} (±∂_θ + i cot θ ∂_φ).

Two features stand out. Neither operator contains `r` or `∂_r`, so angular momentum acts only on the angles: a function of `r` alone, such as `r²` in Example 9.3, has `L = 0`. And `L²` is, apart from the factor `−ħ²`, the Laplacian on the surface of the unit sphere. Its eigenfunctions are the standing waves on a sphere, just as `sin(nπx/L)` are the standing waves on a string. A drumhead has its modes; a soap bubble, or the Earth's surface, has its own, and those are the spherical harmonics.

**Example 9.9** (The differential L² on three harmonics). The program applies the formula for `L²` by central differences, with step `10⁻⁴`, to the course's `spherical_harmonic(l, m, θ, φ)` at three polar angles, and divides by the function itself:

```text
--- Example 9.9: The differential L^2 on three harmonics
  (L^2 Y_2^+1) / Y_2^+1 at theta = 0.4, 1.1, 2.3: 6.00000  6.00000  6.00000   l(l+1) = 6
  (L^2 Y_3^-2) / Y_3^-2 at theta = 0.4, 1.1, 2.3: 12.00000  12.00000  12.00000   l(l+1) = 12
  (L^2 Y_4^+3) / Y_4^+3 at theta = 0.4, 1.1, 2.3: 20.00000  20.00000  20.00000   l(l+1) = 20
```

The ratio is the same constant at every angle, so each function is an eigenfunction of the differential operator, and the constant is `l(l + 1)`, the `j(j + 1)` of the algebra with `j = l`. The program also checks that `−i ∂_φ` returns `m` for each. The matrices of Sub chapter 9.1 and the partial differential equation of this one describe the same operator.

#### Single-Valuedness and Integer m

The eigenfunctions of `L_z = −iħ∂_φ` with eigenvalue `mħ` are `e^{imφ}`. Going once around the axis, `φ → φ + 2π`, returns to the same point in space, and a wave function must take one value at each point. So `e^{2πim} = 1`, and `m` must be an integer. Since `m` runs from `−l` to `l` in integer steps, `l` is an integer too. Half-integer values, which the algebra allows, occur only for spin, an internal degree of freedom that is not a function of position, and for combinations of spin with orbital motion.

A useful comparison is a closed ring of wire carrying a wave. The wave must join up with itself after one circuit, so only whole numbers of wavelengths fit, exactly as in de Broglie's picture of the Bohr orbit from Chapter 1. A spinor carries no such wave around any ring in space, and is free to change sign.

**Example 9.10** (A would-be m = 1/2 harmonic). Try to build an `l = ½` multiplet out of functions anyway. The candidate top state `f = √(sin θ) e^{iφ/2}` satisfies `L₊f = 0` and `L_z f = (ħ/2) f`, so by the formula `J² = J₋J₊ + J_z² + ħJ_z` it has `L² = (3/4)ħ²`. The program checks these properties, and then lowers twice:

```text
--- Example 9.10: A would-be m = 1/2 harmonic
  f = sqrt(sin theta) e^(i phi/2) at theta = 0.5, 1.2, 2.0
  f(phi = 2 pi) / f(phi = 0)      = -1.000000  -1.000000  -1.000000
  (L_z f) / f                     = +0.500000  +0.500000  +0.500000
  |L+ f|                          = below 1e-9
  (L- f) / (-e^(-i phi/2) cos/sqrt(sin)) = +1.000000  +1.000000  +1.000000
  (L- L- f) sin^(3/2) theta e^(3i phi/2) = -1.000000  -1.000000  -1.000000
```

The first line is the fatal flaw: `f` changes sign after one turn, so it is not a function on the sphere. The algebra fails too. One lowering gives the `m = −½` partner `−e^{−iφ/2} cos θ/√(sin θ)`, as it should. For a true `j = ½` multiplet a second lowering would give zero, but here it gives `−e^{−3iφ/2}/sin^{3/2}θ`, a state with `m = −3/2 < −j`. Example 9.5 showed that such a state would have negative squared length. The way out is that this function is not normalizable, since `∫ sin^{−3}θ sin θ dθ` diverges at the poles. The ladder has climbed out of the space of acceptable wave functions, and the norm argument, which assumed it could not, no longer applies.

#### The Ladder on Functions

The differential `L±` should reproduce the matrix elements of Section 9.1.2, phase included. In particular, `⟨2, 1|J₊|2, 0⟩ = √(6 − 0) = √6`, so applying `L₊ = e^{iφ}(∂_θ + i cot θ ∂_φ)` to `Y_2^0` must give exactly `√6 Y_2^1`, with a plus sign. A minus sign would mean that the module's harmonics and its matrices use different phase conventions, a mismatch that would silently corrupt any calculation mixing the two.

**Example 9.11** (The differential L+ on Y_2^0). The program applies `L₊` by central differences (step `10⁻⁵`) at six polar angles and divides by `Y_2^1`:

```text
--- Example 9.11: The differential L+ on Y_2^0
  (L+ Y_2^0) / Y_2^1 at 6 angles from 0.3 to 2.8: mean 2.44948974, spread below 1e-8
  matrix element <2, 1|J+|2, 0> = 2.44948974   sqrt(6) = 2.44948974
```

The ratio is real, positive and equal to `√6` to eight digits at every angle. The SciPy harmonics wrapped by `spherical_harmonic` carry the Condon–Shortley phase, and so do the matrices of `angular_momentum_ladders`. Here the differential calculus and the algebra agree on a sign that neither could fix alone.

#### Exercises

**Exercise 9.10.** Derive `L_z = −iħ ∂/∂φ` from `L_z = −iħ(x∂_y − y∂_x)` by the chain rule, and show that `L_z` commutes with any function of `r` and `θ`.

<details><summary>Answer</summary>

`∂_φ = (∂x/∂φ)∂_x + (∂y/∂φ)∂_y + (∂z/∂φ)∂_z = −r sin θ sin φ ∂_x + r sin θ cos φ ∂_y = −y∂_x + x∂_y`. A function of `r` and `θ` does not depend on `φ`, so `∂_φ(gψ) = g ∂_φψ`. Physically, `r` and `θ` do not change under rotations about `z`.

</details>

**Exercise 9.11.** Solve `L₊Y = 0` for `Y = Θ(θ)e^{ilφ}` and show that `Y_l^l ∝ sin^l θ e^{ilφ}`. Normalize it for `l = 1` and compare with `−√(3/8π) sin θ e^{iφ}`.

<details><summary>Answer</summary>

`(∂_θ + i cot θ ∂_φ)Θe^{ilφ} = (Θ′ − l cot θ Θ)e^{ilφ} = 0`, so `Θ′/Θ = l cot θ` and `Θ = sin^l θ`. For `l = 1`, `∫ sin²θ dΩ = 2π · 4/3 = 8π/3`, so the normalization is `√(3/(8π)) = 0.345494`. The Condon–Shortley convention adds the factor `(−1)^l = −1`.

</details>

**Exercise 9.12.** Show with the differential `L₋` that `L₋Y_1^0 = √2 ħ Y_1^{−1}`, using `Y_1^0 = √(3/4π) cos θ` and `Y_1^{−1} = √(3/8π) sin θ e^{−iφ}`.

<details><summary>Answer</summary>

`L₋ = ħe^{−iφ}(−∂_θ + i cot θ ∂_φ)` acting on `cos θ` gives `ħe^{−iφ} sin θ`. So `L₋Y_1^0 = ħ√(3/4π) sin θ e^{−iφ} = ħ√2 · √(3/8π) sin θ e^{−iφ} = √2 ħ Y_1^{−1}`, matching `√(2 − 0·(−1)) = √2`. The program confirms it by finite differences.

</details>

### 9.2.2 The Spherical Harmonics

The common eigenfunctions of `L²` and `L_z` are the spherical harmonics `Y_l^m(θ, φ)`, with `l = 0, 1, 2, …` and `m = −l, …, l`. This section writes them down, describes their shapes and symmetry, and warns about the one practical trap in computing them.

#### Legendre Functions and the First Harmonics

Since `L_z` fixes the `φ` dependence as `e^{imφ}`, every harmonic has the form `Y_l^m = Θ_l^m(θ) e^{imφ}`. The `θ` part follows from Exercise 9.11 and the lowering operator: start with `sin^l θ` and lower `l − m` times. The result is an *associated Legendre function* `P_l^m(cos θ)`, which for `m ≥ 0` is `(1 − u²)^{m/2}` times the `m`-th derivative of the Legendre polynomial `P_l(u)`, with `u = cos θ`. With the normalization and the Condon–Shortley phase,

    Y_l^m(θ, φ) = (−1)^m √( (2l + 1)/(4π) · (l − m)!/(l + m)! ) P_l^m(cos θ) e^{imφ},     m ≥ 0,

and `Y_l^{−m} = (−1)^m (Y_l^m)*`. The first few are

    Y_0^0 = 1/√(4π),
    Y_1^0 = √(3/4π) cos θ,                  Y_1^{±1} = ∓√(3/8π) sin θ e^{±iφ},
    Y_2^0 = √(5/16π) (3cos²θ − 1),         Y_2^{±1} = ∓√(15/8π) sin θ cos θ e^{±iφ},
    Y_2^{±2} = √(15/32π) sin²θ e^{±2iφ}.

Multiplied by `r^l`, each is a polynomial in `x, y, z`. For instance `r Y_1^0 ∝ z` and `r Y_1^{±1} ∝ ∓(x ± iy)`, the functions of Examples 9.1 and 9.4. The spherical harmonics are the angular parts of the homogeneous polynomials of Sub chapter 9.1 with every factor `r²` removed.

**Example 9.12** (The first harmonics against their formulas). The program evaluates all seven harmonics with `l ≤ 2` and `m ≥ −1` at `θ = 0.7`, `φ = 1.9`, both through `spherical_harmonic` and from the closed forms above:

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

The value `Y_1^0(0.7, 1.9) = 0.3737038139 = √(3/4π) cos 0.7` is the one DOCUMENTATION.md quotes. The `m = 0` harmonics are real, because they do not depend on `φ`. The pair `Y_1^{±1}` illustrates the relation `Y_l^{−m} = (−1)^m (Y_l^m)*`: conjugating `Y_1^{+1}` gives `0.0720 + 0.2106i`, and the factor `−1` turns it into `Y_1^{−1}`.

#### Nodes and Parity

The shape of a harmonic is easiest to read from `|Y_l^m|²`, which does not depend on `φ` at all, since `|e^{imφ}| = 1`. So each probability pattern is symmetric about the `z` axis, a surface of revolution. The notebook draws them as polar plots in the `x–z` plane. `|Y_0^0|²` is a sphere. `|Y_1^0|² ∝ cos²θ` is a dumbbell of two lobes along `z`, and `|Y_1^{±1}|² ∝ sin²θ` is a doughnut around the `z` axis, empty along it. `|Y_2^0|²` has two lobes along `z` and a ring in the equatorial plane. As `|m|` grows at fixed `l`, the weight moves away from the poles toward the equator, because a large `|m|` means most of the angular momentum lies along `z`, and the classical orbit lies near the equatorial plane.

The *nodes*, the places where the function vanishes, organize these shapes. `P_l^m(u)` is `(1 − u²)^{m/2}` times a polynomial of degree `l − m`, and the zeros of that polynomial all lie in `(−1, 1)`. So `Y_l^m` vanishes on `l − |m|` cones of constant `θ`. The real combinations `cos mφ` and `sin mφ`, used by chemists for orbitals such as `d_xy`, add `|m|` planes through the `z` axis, for `l` nodal surfaces in all: one per unit of angular momentum, just as the `n`-th standing wave on a string has `n − 1` nodes.

Under the *parity* operation `r → −r`, the point `(θ, φ)` goes to `(π − θ, φ + π)`. Then `cos θ → −cos θ` and `e^{imφ} → (−1)^m e^{imφ}`, and the net result is

    Y_l^m(π − θ, φ + π) = (−1)^l Y_l^m(θ, φ).

Even `l` gives even functions, odd `l` odd ones, as for the polynomials `x, y, z` (odd) and `xy, z²` (even).

**Example 9.13** (Nodes and parity). The program counts the sign changes of `Y_l^m(θ, 0)` on a fine grid in `θ` and evaluates the parity ratio at one point:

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

Both rules hold for every harmonic up to `l = 3`. Parity becomes a selection rule in Chapter 11: the dipole operator `z` is odd, so it connects only states of opposite parity, and an atom in an electric field has no first-order energy shift unless degenerate states of opposite parity are available, as they are in hydrogen.

#### The Argument-Order Trap

The course's `spherical_harmonic(l, m, θ, φ)` is a one-line wrapper around `scipy.special.sph_harm_y(l, m, θ, φ)`: degree first, then order, then the polar angle, then the azimuth. Older SciPy versions offered `sph_harm(m, l, φ, θ)`, with both pairs swapped. That function was removed in SciPy 1.17, but code ported from it by changing only the name still runs. Python accepts four numbers in any order, and it returns the value of a different function without complaint. Physicists and mathematicians also disagree on which letter denotes the polar angle, which makes the mistake easy to commit and hard to see.

**Example 9.14** (The argument-order trap). The program evaluates two harmonics correctly and then as a naive port of the old call would:

```text
--- Example 9.14: The argument-order trap
  Y_1^1(theta = 0.7, phi = 1.9)  = +0.07195567 -0.21062127i
  sph_harm_y(1, 1, 1.9, 0.7)     = -0.25005838 -0.21062127i
  Y_3^1(theta = 0.7, phi = 1.9)  = +0.12956308 -0.37924377i
  sph_harm_y(1, 3, 1.9, 0.7)     = +0.00000000 +0.00000000i
```

With the angles swapped, `Y_1^1` comes out as a different number. Its imaginary part agrees by accident, since both are `−√(3/8π) sin 0.7 sin 1.9`, which makes a spot check of one component dangerous. With the old order of `m` and `l` kept, the request for `Y_3^1` becomes a request for `l = 1`, `m = 3`, which does not exist, and SciPy returns zero without an error. Both mistakes pass a quick glance. The defence is the one this book uses throughout: check a computed function against a closed form, as Example 9.12 does, and against an exact property, as the next section does.

#### Exercises

**Exercise 9.13.** Show for `l = 1`, and check numerically for `l ≤ 4`, that `Σ_m |Y_l^m(θ, φ)|² = (2l + 1)/(4π)` at every point (Unsöld's theorem). What does it imply for the charge distribution of a completely filled `p` subshell?

<details><summary>Answer</summary>

For `l = 1`: `(3/4π)cos²θ + 2 · (3/8π) sin²θ = 3/(4π)`. The sum is independent of direction, so a filled subshell is spherically symmetric, which is why closed-shell atoms such as neon are round. For `l = 3` the value is `7/(4π) = 0.557042`. The program checks `l ≤ 4` at three angles.

</details>

**Exercise 9.14.** Express `x/r` and `y/r` as combinations of `Y_1^{±1}`.

<details><summary>Answer</summary>

`Y_1^{−1} − Y_1^1 = √(3/8π) sin θ (e^{−iφ} + e^{iφ}) = 2√(3/8π) sin θ cos φ`, so `x/r = √(2π/3)(Y_1^{−1} − Y_1^1)`. Similarly `y/r = i√(2π/3)(Y_1^{−1} + Y_1^1)`. With `z/r = √(4π/3) Y_1^0`, the components of a unit vector are an `l = 1` multiplet.

</details>

**Exercise 9.15.** Why does parity depend on `l` but not on `m`? Answer using the ladder operators.

<details><summary>Answer</summary>

`L = r × p` contains one factor of `r` and one of `p`, both odd under `r → −r`, so `L` is even and commutes with parity. Therefore `L±` cannot change the parity of a state, and all `2l + 1` members of a multiplet, which are connected by `L±`, share the parity of the top state `sin^l θ e^{ilφ} ∝ (x + iy)^l/r^l`, which is `(−1)^l`.

</details>

### 9.2.3 Orthonormality by Exact Quadrature

Spherical harmonics with different `(l, m)` are orthogonal, because they are eigenfunctions of Hermitian operators with different eigenvalues, and with the factors above they are normalized:

    ∫ Y_l^m(θ, φ)* Y_l′^m′(θ, φ) dΩ = δ_ll′ δ_mm′,      dΩ = sin θ dθ dφ.

The function `spherical_harmonic_gram(lmax)` computes all these overlaps at once, as a matrix `G`, which should be the identity. It does so with a quadrature that is exact, so any departure from the identity is a bug, not a discretization error.

#### Gauss–Legendre Quadrature in the Polar Angle

Substitute `u = cos θ`, so that `sin θ dθ = −du` and the polar integral becomes `∫₋₁¹ … du`. For equal `m`, the product of two harmonics is `(1 − u²)^{|m|}` times two polynomials of degree `l − |m|` and `l′ − |m|`: a polynomial in `u` of degree `l + l′`. *Gauss–Legendre quadrature* with `n` points places the nodes at the zeros of the Legendre polynomial `P_n(u)` and integrates every polynomial of degree up to `2n − 1` exactly. It is the best possible use of `n` points, the same idea as the oscillator matrices of Chapter 5, whose eigenvalues were the Gauss–Hermite nodes. For `l, l′ ≤ 4` the degree is at most 8, so `n = 5` points suffice. The module's default, `lmax + 2 = 6`, has one point to spare. For unequal `m` the `φ` integral, treated next, does the work.

The heart of the module is short:

```python
u, w_u = np.polynomial.legendre.leggauss(n_theta)          # u = cos θ
phi = 2 * np.pi * np.arange(n_phi) / n_phi
theta_g, phi_g = np.meshgrid(np.arccos(u), phi, indexing="ij")
weights = np.outer(w_u, np.full(n_phi, 2 * np.pi / n_phi))
```

followed by one matrix product of the sampled harmonics, conjugated and weighted, with themselves.

**Example 9.15** (Gauss–Legendre points in cos θ). The program computes the Gram matrix of the 25 harmonics with `l ≤ 4`, with 10 points in `φ` and 3 to 6 points in `cos θ`, and prints two diagonal entries:

```text
--- Example 9.15: Gauss-Legendre points in cos theta
  harmonics l <= 4, 10 points in phi
  n_theta   max|G - I|    <Y_3^0|Y_3^0>   <Y_4^0|Y_4^0>
     3      1.006231       0.000000        1.012500
     4      1.000000       1.000000        0.000000
     5      below 1e-13     1.000000        1.000000
     6      below 1e-13     1.000000        1.000000
```

The jump from failure to round-off at `n = 5` is the exactness threshold `2n − 1 ≥ 8`. The failures are instructive. With 3 points, the nodes are the zeros of `P_3`, and `Y_3^0 ∝ P_3(cos θ)` vanishes at every one of them, so the quadrature reports that `Y_3^0` has norm zero. With 4 points the same happens to `Y_4^0`. The largest error with 3 points, 1.006, is a spurious overlap `⟨Y_2^0|Y_4^0⟩`. An under-resolved quadrature does not merely lose accuracy; it can make a function disappear.

#### Equally Spaced Points in the Azimuth

For the `φ` integral the integrand is `e^{i(m′ − m)φ}`, a periodic function. The *trapezoid rule* with `N` equally spaced points, which for a periodic function is simply the average of the samples times `2π`, integrates `e^{ikφ}` exactly whenever `|k| < N`: the samples `e^{2πikn/N}` are the `N`-th roots of unity raised to the power `k`, and they sum to zero unless `k` is a multiple of `N`. Here `|m′ − m| ≤ 2 lmax = 8`, so `N = 9` points suffice. The module's default, `2 lmax + 2 = 10`, again has one to spare.

When `k` is a multiple of `N`, every sample is 1 and the rule returns `2π` instead of 0. This is *aliasing*, the same effect that makes a wagon wheel in a film seem to turn backwards: a pattern that repeats `k` times around the circle, sampled `N = k` times, looks constant.

**Example 9.16** (Equally spaced points in phi). The program checks the default `6 × 10` grid and then varies the number of `φ` points:

```text
--- Example 9.16: Equally spaced points in phi
  harmonics l <= 4: 25 functions; default 6 x 10 points: max|G - I| below 1e-13
  n_phi   max|G - I|    worst entry
    8     1.000000      <Y_4^-4|Y_4^+4> = 1.000000
    9     below 1e-13
   10     below 1e-13
```

With 8 points the only pair whose `m` values differ by 8 is `(m, m′) = (−4, 4)`, and their overlap comes out as exactly 1 instead of 0. Since `Y_4^{−4} = (Y_4^4)*`, the integrand is `(Y_4^4)²`, which the aliased rule cannot tell from `|Y_4^4|²`. With 9 points the matrix is the identity to round-off. Together with Example 9.15, the result is the one THEORY.md states: 6 × 10 points give the identity to round-off for all `(lmax + 1)² = 25` harmonics. Sixty function evaluations per harmonic replace an integral exactly, because the integrand was analysed first.

#### Exercises

**Exercise 9.16.** What is the smallest grid that makes `spherical_harmonic_gram(10)` exact? How many harmonics does it contain? Predict, then check with the module that removing one point in either direction breaks it.

<details><summary>Answer</summary>

Degree `l + l′ ≤ 20` needs `2n − 1 ≥ 20`, so `n = 11` points in `cos θ`; `|m′ − m| ≤ 20` needs `N ≥ 21` points in `φ`. There are `11² = 121` harmonics. The program confirms that `11 × 21` is exact, while `10 × 21` and `11 × 20` both leave an error of order 1 (the module's defaults are `12 × 22`).

</details>

**Exercise 9.17.** A Monte Carlo estimate of the overlaps, with `N` random points on the sphere, has an error of order `1/√N`. How many points would it need to match the `10⁻¹³` of Example 9.16, and why is the comparison so lopsided?

<details><summary>Answer</summary>

`1/√N = 10⁻¹³` gives `N ≈ 10²⁶`, against 60 points. Monte Carlo assumes nothing about the integrand. Gauss–Legendre and the periodic trapezoid rule exploit that the integrand is a low-degree polynomial in `cos θ` and a short Fourier series in `φ`, and are exact for that class. Knowing the structure of a function is worth an astronomical number of samples.

</details>

## 9.3 Central Potentials and the Radial Equation

A *central potential* `V(r)` depends only on the distance from a centre: the Coulomb attraction of a nucleus, the mean field inside a nucleus, the harmonic trap of a cold atom. Such a potential is unchanged by every rotation, so `L` commutes with the Hamiltonian, and the angular part of the problem is solved once and for all by the spherical harmonics. What remains is an ordinary differential equation in `r`, and the course solves it on the same finite-difference grid that Chapter 4 used for wells.

### 9.3.1 Separating the Schrödinger Equation

This section splits the three-dimensional kinetic energy into a radial part and an angular part, separates the wave function into `R(r) Y_l^m(θ, φ)`, and reduces the problem to the radial equation.

#### The Laplacian Splits

In spherical coordinates the Laplacian is

    ∇² = (1/r²) ∂_r(r² ∂_r) + (1/r²) [ (1/sin θ) ∂_θ(sin θ ∂_θ) + (1/sin²θ) ∂_φ² ].

The bracket is `−L²/ħ²` from Section 9.2.1. The radial part can be written more compactly: `(1/r)∂_r²(r f) = (1/r)(2f′ + r f″) = f″ + 2f′/r`, which equals `(1/r²)(r² f′)′`. Hence

    ∇² = (1/r) ∂_r² (r ·) − L²/(ħ² r²),

and the Hamiltonian of a particle of mass `m` in `V(r)` is

    H = −(ħ²/2m) (1/r) ∂_r² (r ·) + L²/(2m r²) + V(r).

The kinetic energy has separated into a radial part and an angular part, `L²/(2mr²)`. Classical mechanics has the same split: for a planet, `E = ½mṙ² + L²/(2mr²) + V(r)`, where the middle term is the kinetic energy of the sideways motion, written with the conserved `L` instead of the angular velocity. Since `L²` commutes with `H`, `L_z` and `L²` can be diagonalized together with `H`.

**Example 9.17** (One state, two Laplacians). The function `ψ = z e^{−r²/2} = r cos θ e^{−r²/2}` is an eigenfunction of the isotropic oscillator `H = −½∇² + ½r²` (in units `ħ = m = ω = 1`). Its angular part is `cos θ ∝ Y_1^0`, so `l = 1`. The program computes `Hψ/ψ` twice: once in Cartesian coordinates, with a finite-difference Laplacian along `x`, `y` and `z` at the point `(0.3, −0.4, 0.5)`, and once from the radial form with `u = rR = r² e^{−r²/2}` and `L² = l(l + 1) = 2`:

```text
--- Example 9.17: One state, two Laplacians
  psi = z exp(-r^2/2) at (0.3, -0.4, 0.5), r = 0.707107
  Cartesian:  (H psi)/psi = 2.50000
  radial, l = 1, u = r^2 exp(-r^2/2):  (H u)/u = 2.50000   2 n_r + l + 3/2 = 2.5
```

Both give `E = 5/2`. By hand, `u″ = (2 − 5r² + r⁴)e^{−r²/2}`, and `−u″/2 + (r²/2 + 1/r²)u = (5r²/2)e^{−r²/2} = (5/2)u`. The term `1/r² = l(l + 1)/(2r²)` is essential: without it the radial calculation would give a function of `r`, not a constant.

#### The Radial Equation

Substitute `ψ = R(r) Y_l^m(θ, φ)`. The operator `L²` acting on `Y_l^m` becomes the number `l(l + 1)ħ²`, the harmonic cancels from both sides, and with the substitution `u(r) = r R(r)` the factor `(1/r)∂_r²(r ·)` becomes a plain second derivative:

    −(ħ²/2m) u″ + [ V(r) + l(l + 1)ħ²/(2m r²) ] u = E u,      u(0) = 0.

This is the one-dimensional Schrödinger equation of Chapters 2 and 4 on the half-line `r > 0`, with a hard wall at `r = 0` and an extra potential, the *centrifugal barrier* `l(l + 1)ħ²/(2mr²)`. The normalization carries over too: `∫|ψ|² d³r = ∫₀^∞ |R|² r² dr ∫ |Y|² dΩ = ∫₀^∞ |u|² dr`, so `u` is normalized like a one-dimensional wave function. The reason for using `u` rather than `R` is exactly this: the factor `r²` of the volume element is absorbed, and `|u|²` is the probability per unit radius.

The course solves the radial equation with `radial_levels_uniform(potential, l, r_max, n, k)`:

```python
r, h = grid(n, r_max, centered=False)
v = potential(r) + centrifugal_potential(l, r, mass, hbar)
w, vec = _fd_lowest_levels(v, h, k, mass, hbar, vectors=True)
return w, vec / np.sqrt(h), r, h
```

The grid has `n` interior points on `(0, r_max)`, with Dirichlet walls at both ends: `u(0) = 0` is the physical condition at the origin, and `u(r_max) = 0` is the box wall of Chapter 4, harmless if the state has decayed well before it. The matrix is the tridiagonal finite-difference Hamiltonian of Chapter 4, with the centrifugal term added to the diagonal, and `_fd_lowest_levels` passes its two diagonals to SciPy's `eigh_tridiagonal`. No three-dimensional grid is ever built: the angles were solved analytically.

**Example 9.18** (A particle in a spherical box). Take `V = 0` inside a sphere of radius `a = 1` and an infinite wall at `r = 1`, in units `ħ = m = 1`. Inside, the radial solutions regular at the origin are `u = r j_l(kr)`, where `j_l` is the *spherical Bessel function* (`j_0(x) = sin x/x`, `j_1(x) = sin x/x² − cos x/x`). The wall requires `j_l(k) = 0`, so `k` is a zero `x` of `j_l` and `E = x²/2`. The program compares the finite-difference levels with zeros found independently by `scipy.special.spherical_jn` and `brentq`:

```text
--- Example 9.18: A particle in a spherical box
  V = 0 for r < 1, hbar = m = 1; radial FD with n = 2000 against x^2/2, j_l(x) = 0
  l = 0: FD 4.9348 19.7392   Bessel 4.9348 19.7392   (zeros 3.1416 6.2832)
  l = 1: FD 10.0954 29.8397   Bessel 10.0954 29.8398   (zeros 4.4934 7.7253)
  l = 2: FD 16.6087 41.3596   Bessel 16.6087 41.3596   (zeros 5.7635 9.0950)
```

For `l = 0`, `u = sin(kr)` and the zeros are `π, 2π, …`: the levels `n²π²/2` are exactly those of Chapter 4's infinite well of width 1, the 4.9348 of the computational-physics book, §11.1. An s state in a sphere is a particle in a one-dimensional box. For `l = 1` the condition `j_1(x) = 0` is `tan x = x`, with first root 4.4934, and the centrifugal barrier has pushed the level from 4.93 to 10.10. The finite-difference values agree to four decimals; the last-digit difference at 29.8397 is the `O(h²)` error, which for this scheme lies below the exact value, as in Chapter 4.

#### Degeneracy and Shells

The magnetic quantum number `m` does not appear in the radial equation. Every level with a given `l` therefore belongs to `2l + 1` states, `Y_l^{−l}` to `Y_l^l`, with the same `u(r)`. This *rotational degeneracy* is a direct consequence of symmetry: since `[H, L±] = 0`, the ladder carries an eigenstate of `H` into another eigenstate with the same energy, and it reaches all `2l + 1` values of `m`. Without a preferred direction in space, the energy cannot depend on the orientation of the angular momentum. A magnetic field supplies a direction and splits the levels, which is the Zeeman effect.

Physicists label the radial levels by `n_r + 1` (or a principal number) and a letter for `l`: s, p, d, f, g, h for `l = 0, …, 5`. With two spin states per orbital, each level holds `2(2l + 1)` particles of spin one-half: 2 for s, 6 for p, 10 for d. Filling them in order of energy gives a *shell structure*, the same Pauli-principle bookkeeping that Chapter 12 explains as seats in a theatre, each seat taking one person.

**Example 9.19** (Shells of the spherical box). The program sorts the lowest Bessel zeros for `l ≤ 6` and counts the states, two per orbital:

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

The order 1s, 1p, 1d, 2s, 1f, 2p, … differs from hydrogen's, because a flat-bottomed well favours high `l` more than the Coulomb potential does. The running totals 2, 8, 18, 20, 34, 40, 58, … are the numbers of particles that complete a level. Sodium clusters, in which the valence electrons move nearly freely in a sphere of positive charge, show their strongest abundance peaks at 8, 20, 40, 58 and 92, close to this list. Nuclei show the magic numbers 2, 8, 20, 28, 50, 82 and 126. A spherical well reproduces the first three; the others require the coupling of spin to orbital motion, a subject for a second course.

#### Exercises

**Exercise 9.18.** Show that `∫|ψ|² d³r = ∫₀^∞ |u|² dr` for `ψ = (u/r)Y_l^m`, and explain why `|u(r)|²`, not `|R(r)|²`, is the probability density in `r`.

<details><summary>Answer</summary>

`d³r = r² dr dΩ`, and `|ψ|² = |u|²|Y|²/r²`, so the `r²` cancels and the angular integral is 1. The probability of finding the particle between `r` and `r + dr`, in any direction, is `|u|² dr`. `|R|²` is a density per unit *volume*; the shell at radius `r` has volume `4πr² dr`, which grows with `r`. For the hydrogen ground state of Chapter 10, `|R|²` is largest at the nucleus, while `|u|²` peaks at the Bohr radius.

</details>

**Exercise 9.19.** Explain without calculation why the `l = 0` levels of a sphere of radius `a` coincide with those of a one-dimensional infinite well of width `a`, and why the `l = 0` levels are also the odd-parity levels of a well of width `2a` centred at the origin.

<details><summary>Answer</summary>

For `l = 0` the radial equation is `−(ħ²/2m)u″ = Eu` with `u(0) = u(a) = 0`, the infinite well on `[0, a]`. Continuing `u` to negative `r` as an odd function gives a solution on `[−a, a]` that vanishes at the centre, an odd state of the wider well. The condition `u(0) = 0` throws away all even states, which is why the three-dimensional well needs a minimum depth to bind (Exercise 9.22).

</details>

**Exercise 9.20.** Using Example 9.19, how many spin-½ particles fit into the spherical box with energy below `E = 30` (in units `ħ²/(ma²)`)? Which level would be filled next?

<details><summary>Answer</summary>

All levels up to 2p at 29.8398 lie below 30: `2 + 6 + 10 + 2 + 14 + 6 = 40`. The next is 1g at 33.4772, with 18 places.

</details>

### 9.3.2 The Centrifugal Barrier

The new term in the radial equation, `l(l + 1)ħ²/(2mr²)`, decides how close to the centre a particle with angular momentum can come. It has a classical meaning, a precise effect on the wave function near `r = 0`, and a subtle role in the boundary condition `u(0) = 0`.

#### The Effective Potential

The sum `V_eff(r) = V(r) + l(l + 1)ħ²/(2mr²)` is the *effective potential* of the radial motion; the course's `centrifugal_potential(l, r)` returns the second term. Classically, a planet or a skater whose angular momentum is conserved cannot reach the centre: as `r` shrinks, the sideways speed `L/(mr)` grows, and the kinetic energy of that sideways motion, `L²/(2mr²)`, would exceed any available energy. Pull the arms in and the spin speeds up; pull them all the way in and the spin would be infinite. In the radial equation this appears as a repulsive wall that rises like `1/r²`.

For the 3D oscillator, `V_eff = r²/2 + l(l + 1)/(2r²)` in oscillator units. Setting the derivative `r − l(l + 1)/r³` to zero gives the minimum at `r_min = (l(l + 1))^{1/4}`, where `V_eff = √(l(l + 1))`. The curvature there is `V_eff″ = 1 + 3l(l + 1)/r_min⁴ = 4` for every `l`, so small radial oscillations about a circular orbit have frequency `ω_r = 2ω`. Classically too, the radius of an elliptical orbit in a harmonic trap oscillates twice per revolution, because the ellipse is centred on the origin.

**Example 9.20** (The effective potential of the 3D oscillator). The program minimizes `V_eff` numerically, compares the result with the closed forms, and subtracts the minimum from the lowest radial level `E = l + 3/2`:

```text
--- Example 9.20: The effective potential of the 3D oscillator
  l   r_min (numeric)  (l(l+1))^(1/4)   V_eff,min   sqrt(l(l+1))   lowest E   E - V_eff,min
   1     1.189207        1.189207        1.414214     1.414214    2.5000     1.0858
   2     1.565085        1.565085        2.449490     2.449490    3.5000     1.0505
   3     1.861210        1.861210        3.464102     3.464102    4.5000     1.0359
  10     3.238532        3.238532        10.488088     10.488088    11.5000     1.0119
```

The lowest level sits above the bottom of the effective well by an amount that tends to 1 as `l` grows. That is the zero-point energy `ħω_r/2 = ħω` of the radial oscillation, the uncertainty-principle energy of Chapter 5 for a particle in a parabola of frequency `2ω`. It also explains the spacing of the radial ladder: each additional radial node costs `ħω_r = 2ħω`, the `2n_r` in `E = ħω(2n_r + l + 3/2)`.

#### Behaviour Near the Origin

Close to the origin the centrifugal term dominates any potential less singular than `1/r²`, and the radial equation reduces to `u″ ≈ l(l + 1)u/r²`. Try `u = r^s`: then `s(s − 1) = l(l + 1)`, with roots `s = l + 1` and `s = −l`. The second gives `u ∝ r^{−l}`, which is not normalizable near the origin for `l ≥ 1` and violates `u(0) = 0` for `l = 0`. So

    u(r) ∝ r^{l+1},      R(r) ∝ r^l      as r → 0.

The probability of finding the particle within a small radius `ρ` grows like `ρ^{2l+3}`: the barrier pushes the wave function out of the centre, harder for larger `l`. Only s states have a non-zero density `|ψ(0)|²` at the origin. That is why only s electrons feel the nucleus at contact, as in the contact hyperfine interaction of hydrogen's 21 cm line and in the capture of an inner electron by a proton-rich nucleus.

**Example 9.21** (u grows like r^(l+1)). The program takes the ground state of each `l` for the oscillator from `radial_levels_uniform` and measures the slope of `ln u` against `ln r` between `r = 0.1` and `r = 0.2`. The exact ground state is `u = r^{l+1} e^{−r²/2}`, whose secant slope over that interval is `l + 1` minus a small correction from the Gaussian:

```text
--- Example 9.21: u grows like r^(l+1)
  ground state of each l, V = r^2/2, r_max = 10, n = 1500; slope of ln u between r = 0.1 and 0.2
  l   measured slope   exact for r^(l+1) e^(-r^2/2)   l + 1
  0      0.9784             0.9784                1
  1      1.9784             1.9784                2
  2      2.9784             2.9784                3
  3      3.9775             3.9784                4
```

The grid reproduces the power law to three or four digits. The small discrepancy at `l = 3` is the finite-difference error near the origin, where `u` rises steeply from very small values and the three-point stencil sees a strongly curved function. The power `r^{l+1}` also explains why high-`l` states converge well on a uniform grid: they vanish so strongly at the origin that the awkward region near `r = 0` hardly matters.

#### Why u Must Vanish at the Origin

For `l ≥ 1` normalizability alone forces `u(0) = 0`. For `l = 0` it does not: the solution `s = 0`, that is `u → const` and `R ∝ 1/r`, is square-integrable, since `|R|² r² dr` stays finite. So why is it excluded? Because `R = 1/r` does not satisfy the Schrödinger equation *at* the origin. Away from it, `∇²(1/r) = 0`; but by Gauss's theorem the flux of `∇(1/r) = −r̂/r²` through any closed surface around the origin is `−4π`, so

    ∇²(1/r) = −4π δ³(r).

A wave function behaving like `1/r` therefore satisfies `Hψ = Eψ` plus a delta function at the origin, which is the equation for a different problem, one with a point source or a point interaction added. In an electrostatic analogy, `1/r` is the potential of a point charge: harmless everywhere except at the charge, which is exactly what the Laplacian detects.

**Example 9.22** (The flux of grad(1/r) through a cube). Gauss's theorem does not care about the shape of the surface. The program integrates `∇(1/r) · n̂` over the faces of the cube `[−1, 1]³`, each face by a 60 × 60 Gauss–Legendre rule (on the face `x = 1` the integrand is `−1/(1 + y² + z²)^{3/2}`):

```text
--- Example 9.22: The flux of grad(1/r) through a cube
  one face: -2.0943951024   -2 pi/3 = -2.0943951024
  all six faces: -12.5663706144   -4 pi = -12.5663706144
```

Each face subtends one sixth of the full solid angle, so its flux is `−4π/6 = −2π/3`, and the total is `−4π` to ten digits. The "source" sits at the origin, hidden from any calculation that stays away from it, and it is the reason the boundary condition `u(0) = 0` is not optional.

#### Exercises

**Exercise 9.21.** Why must `u = rR` vanish at the origin for `l = 0`? What is wrong with the solution `R ∝ 1/r` of the free radial equation?

<details><summary>Answer</summary>

`R` must be finite at the origin, so `u = rR → 0`. `R = 1/r` solves `∇²R = 0` only away from the origin: `∇²(1/r) = −4πδ³(r)`, so it is not an eigenfunction of `H` at `r = 0`. It describes a particle with an extra point interaction at the centre, not the free particle.

</details>

**Exercise 9.22.** A spherical well has `V = −V₀` for `r < a` and 0 outside. Using `u(0) = 0` and Chapter 4's odd-state condition, show that it binds an s state only if `z₀ = a√(2mV₀)/ħ > π/2`. For `a = 1` and `ħ = m = 1`, find the threshold depth, and check it with `radial_levels_uniform` at `V₀ = 1.1` and `1.4`.

<details><summary>Answer</summary>

`u(0) = 0` keeps only the odd states of the one-dimensional well of width `2a`, and the first odd state appears when `z₀ = π/2`. With `a = 1`: `V₀ = π²/8 = 1.2337`. In a box of radius 40 with `n = 8000`, the lowest `l = 0` level is `+0.0023` at `V₀ = 1.1`, a box state of the continuum, and `−0.0135` at `V₀ = 1.4`, a bound state. In three dimensions a weak attraction need not bind, which is why the deuteron, which barely binds, has no excited states.

</details>

**Exercise 9.23.** For the Coulomb potential `V = −e²/(4πε₀r)`, does the centrifugal term still dominate near the origin for `l ≥ 1`? What is the small-`r` behaviour of `u` for `l = 0`?

<details><summary>Answer</summary>

Yes: `1/r²` beats `1/r` as `r → 0`, so `u ∝ r^{l+1}` for every `l`, including `l = 0`, where `u ∝ r` and `R → const`. The Coulomb term does change the next order: for `l = 0`, `R = R(0)(1 − r/a₀ + …)`, a kink (cusp) in `ψ` at the nucleus, which Chapter 10 shows is what limits the accuracy of the uniform grid there.

</details>

### 9.3.3 The Isotropic Oscillator

The three-dimensional harmonic oscillator `V = mω²r²/2` can be solved two ways: as three independent one-dimensional oscillators in Cartesian coordinates, or as a central-potential problem in spherical ones. Comparing the two answers reveals more degeneracy than rotations explain.

#### Levels on the Radial Grid

In oscillator units (`ħ = m = ω = 1`) the radial equation for `V = r²/2` has the exact levels

    E = 2n_r + l + 3/2,      n_r = 0, 1, 2, …,

where `n_r` counts the nodes of `u` in `r > 0`. The spacing is 2 in `n_r` (each radial node costs `2ħω`, as Example 9.20 explained) and 1 in `l`.

**Example 9.23** (The 3D oscillator on the radial grid). The course's own test runs `radial_levels_uniform` with `r_max = 10` and `n = 1500` for `l = 0, 1, 2`:

```text
--- Example 9.23: The 3D oscillator on the radial grid
  V = r^2/2 (hbar = m = omega = 1), r_max = 10, n = 1500
  l = 0: 1.499993  3.499965  5.499915   exact 1.5  3.5  5.5
  l = 1: 2.499991  4.499964  6.499915   exact 2.5  4.5  6.5
  l = 2: 3.499993  5.499968  7.499922   exact 3.5  5.5  7.5
  h = 0.006662
  l = 0 against the odd 1D levels n + 1/2 - h^2 (2n^2 + 2n + 1)/32, n = 1, 3, 5: 1.499993  3.499965  5.499915
```

Every level agrees with `2n_r + l + 3/2` to better than `10⁻⁴`, and every one lies slightly below it. The last line explains the `l = 0` errors digit for digit. The `l = 0` radial problem with `u(0) = 0` is the one-dimensional oscillator restricted to its odd states `n = 1, 3, 5`, and Chapter 5 derived the finite-difference error of those levels, `−h²(2n² + 2n + 1)/32`. The three-dimensional calculation inherits the one-dimensional error formula unchanged.

#### Counting States Two Ways

In Cartesian coordinates the oscillator separates into three independent one-dimensional oscillators, with

    E = ħω(n_x + n_y + n_z + 3/2) = ħω(N + 3/2),      N = n_x + n_y + n_z.

The number of ways to write `N` as a sum of three non-negative integers is `(N + 1)(N + 2)/2`: choose two dividers among `N + 2` positions. In spherical coordinates the same level `N = 2n_r + l` contains `l = N, N − 2, …, 1 or 0`, each with `2l + 1` states. Both descriptions must count the same states.

**Example 9.24** (Counting the states of level N two ways). The program counts Cartesian triples by brute force, lists the `(n_r, l)` pairs and sums `2l + 1`:

```text
--- Example 9.24: Counting the states of level N two ways
  N   E      Cartesian (n_x, n_y, n_z)   (n_r, l) pairs        states   (N+1)(N+2)/2
  0   1.5            1                 (0,0)                    1         1
  1   2.5            3                 (0,1)                    3         3
  2   3.5            6                 (0,2) (1,0)              6         6
  3   4.5           10                 (0,3) (1,1)             10        10
  4   5.5           15                 (0,4) (1,2) (2,0)       15        15
  5   6.5           21                 (0,5) (1,3) (2,1)       21        21
```

The counts agree for every `N`. Level `N = 2` contains a d multiplet (`l = 2`, five states) and an s state (`l = 0`), exactly the six second-degree polynomials of Example 9.3, split into `l = 2` and `r²`. This is no coincidence: the Cartesian states of level `N` are polynomials of degree `N` times the Gaussian `e^{−r²/2}`, and Sub chapter 9.1 already sorted those polynomials by `l`.

#### Accidental Degeneracy

Rotational symmetry demands that the `2l + 1` states of one `l` share an energy. It does not demand that different `l` values share one, and in a generic central potential they do not: in the spherical box, the 2s and 1d levels differ by 3.13 units. In the oscillator, `(n_r, l) = (1, 0)` and `(0, 2)` both have `E = 7/2` exactly. Such a degeneracy, not required by the obvious symmetry, is called *accidental*, but it is never really an accident. The isotropic oscillator has a larger hidden symmetry, the group SU(3), which mixes the three Cartesian oscillators among themselves and contains the rotations as a subgroup. Its multiplets are the whole levels `N`, of size `(N + 1)(N + 2)/2`. The hydrogen atom of Chapter 10 has its own hidden symmetry, which makes its levels independent of `l` as well.

On the computer, the degeneracy is broken slightly, because the grid treats different `l` differently near the origin. If the splitting is a discretization error, it must shrink like `h²`.

**Example 9.25** (Accidental degeneracy is exact; its grid splitting is O(h^2)). The program computes the difference between the second `l = 0` level and the first `l = 2` level on three grids:

```text
--- Example 9.25: Accidental degeneracy is exact; its grid splitting is O(h^2)
  E(n_r = 1, l = 0) - E(n_r = 0, l = 2), both exactly 7/2
  n =  750, h = 0.01332: gap -1.11e-04
  n = 1500, h = 0.00666: gap -2.77e-05
  n = 3000, h = 0.00333: gap -6.94e-06
  ratios 3.99  4.00  (h^2 scaling: 4)
  spherical box for comparison: E(2s) - E(1d) = 3.1305 (no degeneracy)
```

The gap falls by a factor of 4 each time `h` halves, so it is pure `O(h²)` error and vanishes in the continuum limit; at the course's grid, `n = 1500`, it is `2.8 × 10⁻⁵`. The spherical box, with the same rotational symmetry and no hidden one, splits 2s from 1d by 3.1305, a gap of order one that no refinement removes. Comparing the two potentials separates what symmetry requires from what the grid produces.

#### Exercises

**Exercise 9.24.** Count the states of the 3D isotropic oscillator at `E = (9/2)ħω` (`N = 3`) from the `(n_r, l)` pairs, and compare with `(N + 1)(N + 2)/2`.

<details><summary>Answer</summary>

`N = 3` allows `(n_r, l) = (1, 1)` and `(0, 3)`: `3 + 7 = 10 = 4 · 5/2`.

</details>

**Exercise 9.25.** Which `l` values occur at `N = 4`, and how many states does each contribute? Which polynomials of Sub chapter 9.1 do they correspond to?

<details><summary>Answer</summary>

`l = 4, 2, 0`, with `9 + 5 + 1 = 15` states. They are the fourth-degree polynomials, which contain `l = 4`, `r²` times the `l = 2` quadratics, and `r⁴`. The program's `L²` spectrum on degree 4 is `0` once, `6` five times and `20` nine times.

</details>

**Exercise 9.26.** Use Richardson extrapolation, `(4E(h/2) − E(h))/3`, on the `l = 0` ground level with `n = 749` and `n = 1499` interior points (`h = 1/75` and `1/150`). How close to 1.5 is the result?

<details><summary>Answer</summary>

`E(1/75) = 1.49997222` and `E(1/150) = 1.49999306`, so the extrapolation gives `1.50000000`, within `10⁻⁸`. The leading error `−5h²/32` cancels, as in Chapter 4.

</details>

**Exercise 9.27.** The two-dimensional isotropic oscillator has `E = ħω(n_x + n_y + 1)`. Show that level `N` has degeneracy `N + 1`, and find the allowed values of `L_z`. Is this degeneracy accidental?

<details><summary>Answer</summary>

`n_x = 0, …, N` with `n_y = N − n_x`: `N + 1` states. In polar coordinates they have `L_z = mħ` with `m = N, N − 2, …, −N`, also `N + 1` values. Rotations in the plane only require `±m` to be degenerate, so the full `N + 1`-fold degeneracy is again due to a hidden symmetry, SU(2) in this case.

</details>

## 9.4 The Vector Model and Its Limits

Textbooks of atomic physics draw angular momentum as an arrow of length `√(l(l + 1)) ħ` whose projection on `z` is `mħ`, tilted at a fixed angle and precessing on a cone about the `z` axis. This *vector model* is useful for bookkeeping, and part of it is exactly right. This sub chapter separates the part that holds, a single inequality, from the part that does not, the arrow itself.

### 9.4.1 The Cone That Never Closes

The first question is whether angular momentum can ever point exactly along an axis. Classically, of course it can: a top spinning about a vertical axis has `L` along `z`. Quantum mechanically the answer is never, for any state with `l > 0`.

#### The Cone Angle

In the state `|l, m⟩`, the identity `L_x² + L_y² = L² − L_z²` gives

    ⟨L_x²⟩ + ⟨L_y²⟩ = (l(l + 1) − m²) ħ².

Even for the largest `m = l` this is `lħ² > 0`. The perpendicular components cannot both be zero, because they do not commute with each other: a state with sharp `L_x = L_y = 0` would be annihilated by `[L_x, L_y] = iħL_z` and so have `L_z = 0` too. If we nevertheless draw an arrow of length `√(l(l + 1))` with projection `m`, its angle to the `z` axis is

    cos α = m/√(l(l + 1)),

which the course computes as `vector_model_angle(l, m)`. For `m = l`, `tan α = √(l(l + 1) − l²)/l = 1/√l`, so the smallest possible angle is `α = arctan(1/√l)`, never zero for `l > 0`.

**Example 9.26** (The cone angle). The program evaluates the angle and the perpendicular sum from the matrices for a few states:

```text
--- Example 9.26: The cone angle
  l    m   sqrt(l(l+1))   cone angle (deg)   <L_x^2> + <L_y^2>
   1   1     1.4142          45.00             1.0000
   2   2     2.4495          35.26             2.0000
   2   1     2.4495          65.91             5.0000
   2   0     2.4495          90.00             6.0000
  10  10     10.4881          17.55             10.0000
```

For `l = 1` the best alignment is 45°: an electron in a p orbital with the largest possible `L_z` still has as much angular momentum squared in the perpendicular plane, `1ħ²`, as along the axis. At `l = 10` the cone has closed to 17.55°, slowly. The state `|2, 0⟩` has its whole `L²` in the perpendicular plane, the vector-model picture of an arrow lying flat, spinning in the plane that contains the `z` axis.

#### Measuring a Perpendicular Component

The arrow picture suggests that in `|l, m⟩` the arrow has *some* `x` component at each instant, just not a known one. Quantum mechanics says something different. `L_x` is an observable with the same spectrum as `L_z`, `−lħ … lħ` (Example 9.7). Measuring it in `|l, m⟩` gives one of these `2l + 1` values with probabilities `|⟨l, k_x|l, m⟩|²`, where `|l, k_x⟩` are the eigenvectors of `L_x`. Since `L_x = (L₊ + L₋)/2` changes `m` by one unit, `⟨L_x⟩ = 0`. By rotational symmetry about `z`, `⟨L_x²⟩ = ⟨L_y²⟩`, so each is half the sum above, and

    ΔL_x = ħ √((l(l + 1) − m²)/2).

**Example 9.27** (Measuring L_x in the states |2, m⟩). The program diagonalizes `J_x` for `l = 2` and projects each `|2, m⟩` onto its eigenvectors:

```text
--- Example 9.27: Measuring L_x in the states |2, m>
  state     P(L_x = +2, +1, 0, -1, -2)            <L_x>   Delta L_x   sqrt((6 - m^2)/2)
  |2,+2>   0.0625 0.2500 0.3750 0.2500 0.0625   +0.000    1.0000      1.0000
  |2,+1>   0.2500 0.2500 0.0000 0.2500 0.2500   +0.000    1.5811      1.5811
  |2,0>    0.3750 0.0000 0.2500 0.0000 0.3750   +0.000    1.7321      1.7321
  |2,-1>   0.2500 0.2500 0.0000 0.2500 0.2500   +0.000    1.5811      1.5811
  |2,-2>   0.0625 0.2500 0.3750 0.2500 0.0625   +0.000    1.0000      1.0000
```

Every distribution is symmetric, so the mean is zero, and the spreads match the formula. The top state `|2, 2⟩` gives `1/16, 4/16, 6/16, 4/16, 1/16`, the binomial distribution of four coin tosses. That is a glimpse of how angular momenta add, a subject for a second course: `|l, l⟩` behaves like `2l` spins one-half all pointing up, and each of them, measured along `x`, gives `±½` with probability `½`, the `cos²(90°/2)` of Chapter 8. The zeros in the `|2, ±1⟩` and `|2, 0⟩` rows are selection rules from symmetry (Exercise 9.29). No row contains the "classical" answer, a sharp value set by the orientation of an arrow: the outcome is genuinely undetermined until it is measured.

#### The Precessing Top

Where does the precession of the vector model come from? From dynamics, not from the stationary state. A spinning top in a gravitational field, or a magnetic moment in a field `B ẑ`, feels a torque that turns its angular momentum about the vertical: the axis sweeps a cone while the tilt stays fixed. Chapter 8 found the quantum version for spin one-half: with `H = ω₀S_z` the Bloch vector precesses at the Larmor frequency. The same holds for any `l`. With `H = ωL_z`, the Heisenberg equation `d⟨A⟩/dt = (i/ħ)⟨[H, A]⟩` and the commutators give

    d⟨L_x⟩/dt = −ω⟨L_y⟩,      d⟨L_y⟩/dt = ω⟨L_x⟩,      d⟨L_z⟩/dt = 0,

a rotation of the *expectation-value vector* `⟨L⟩` about `z` at the angular frequency `ω`.

**Example 9.28** (A precessing top: ⟨L⟩ in a field). The program prepares `|2, 2⟩`, tilts it by `β = 60°` about `y` with `exp(−iβJ_y)`, and evolves it with `unitary_propagator(H, t)` for `H = ωL_z`, `ω = 1`:

```text
--- Example 9.28: A precessing top: <L> in a field
  |2, 2> tilted by 60 deg about y, H = omega L_z (omega = 1)
  t        <L_x>     <L_y>     <L_z>    |<L>|    Delta L_z
  0.000   +1.7321   +0.0000   +1.0000   2.0000   0.8660
  1.571   +0.0000   +1.7321   +1.0000   2.0000   0.8660
  3.142   -1.7321   +0.0000   +1.0000   2.0000   0.8660
  4.712   +0.0000   -1.7321   +1.0000   2.0000   0.8660
  |<L>| = l = 2, against sqrt(l(l+1)) = 2.4495
```

The vector `⟨L⟩ = 2(sin 60° cos ωt, sin 60° sin ωt, cos 60°)` turns counterclockwise about `z` at a fixed tilt of 60°, exactly like the axis of a top. This is the honest version of the vector model: it describes expectation values, and their motion is classical, as Ehrenfest's theorem promises for any Hamiltonian linear in the generators. Two details betray the quantum state underneath. The length of `⟨L⟩` is `lħ = 2ħ`, not `√6 ħ = 2.4495ħ`: the missing `l ħ²` of `⟨L²⟩` sits in the fluctuations. And `L_z` is not sharp, `ΔL_z = √(l/2) sin β = 0.8660`, constant in time because `L_z` commutes with `H`.

#### Exercises

**Exercise 9.28.** Compute `⟨L_x²⟩` in the state `|l = 2, m = 1⟩`, first from the formula and then from the matrices.

<details><summary>Answer</summary>

`(l(l + 1) − m²)ħ²/2 = (6 − 1)ħ²/2 = 5ħ²/2`. From the probabilities of Example 9.27: `(4 + 1 + 1 + 4)/4 = 10/4 = 5/2`.

</details>

**Exercise 9.29.** Explain why a measurement of `L_x` in `|2, ±1⟩` never gives 0. Hint: the eigenfunction of `L_x` with eigenvalue 0 for `l = 2` is `Y_2^0` with the `x` axis as its polar axis.

<details><summary>Answer</summary>

That eigenfunction is proportional to `(3x² − r²)/r²`, which is even under `z → −z`. The state `|2, ±1⟩` is proportional to `z(x ± iy)/r²`, which is odd under `z → −z`. Their overlap integral over the sphere is odd in `z` and vanishes, so `P(L_x = 0) = 0`. The same reflection explains the zeros at `L_x = ±ħ` in the `|2, 0⟩` row.

</details>

**Exercise 9.30.** Derive the precession equations of Example 9.28 from `d⟨A⟩/dt = (i/ħ)⟨[H, A]⟩` with `H = ωL_z`, and solve them.

<details><summary>Answer</summary>

`(i/ħ)ω[L_z, L_x] = (i/ħ)ω(iħL_y) = −ωL_y` and `(i/ħ)ω[L_z, L_y] = (i/ħ)ω(−iħL_x) = ωL_x`. With `⟨L_x⟩(0) = l sin β` and `⟨L_y⟩(0) = 0`: `⟨L_x⟩ = l sin β cos ωt`, `⟨L_y⟩ = l sin β sin ωt`. The program checks both at four times.

</details>

### 9.4.2 Uncertainty for Rotations

The perpendicular components of angular momentum obey an uncertainty relation of their own. It follows from Robertson's inequality of Chapter 3, and it identifies the states that come closest to a classical arrow.

#### Robertson's Bound for Two Components

Chapter 3 proved `ΔA ΔB ≥ ½|⟨[A, B]⟩|` for any two observables. With `[L_x, L_y] = iħL_z` it gives

    ΔL_x ΔL_y ≥ (ħ/2) |⟨L_z⟩|.

Unlike `Δx Δp ≥ ħ/2`, the right-hand side depends on the state. In `|l, m⟩` the left side is `(l(l + 1) − m²)ħ²/2`, from the symmetric split of Section 9.4.1, and the right side is `|m|ħ²/2`. Equality requires `l(l + 1) − m² = |m|`, that is `|m| = l`. So the states `|l, ±l⟩` saturate the bound: they are the *minimum-uncertainty states* of rotations, as the Gaussian is for position and momentum and the coherent state is for the oscillator in Chapter 5. A rotated `|l, l⟩`, as in Example 9.28, is just as good along its own axis, and such states are called spin coherent states.

**Example 9.29** (Robertson's bound for L_x and L_y). The program evaluates both sides with the module's `operator_spread` and `robertson_bound`:

```text
--- Example 9.29: Robertson's bound for L_x and L_y
  state     Delta L_x   Delta L_y   product   bound |<L_z>|/2
  |1,1>     0.7071      0.7071      0.5000    0.5000
  |2,2>     1.0000      1.0000      1.0000    1.0000
  |10,10>   2.2361      2.2361      5.0000    5.0000
  |2,1>     1.5811      1.5811      2.5000    0.5000
  |2,0>     1.7321      1.7321      3.0000    0.0000
```

The three states `|l, l⟩` sit exactly on the bound, with `ΔL_x = ΔL_y = √(l/2) ħ`. The other two lie far above it: `|2, 1⟩` by a factor 5, and `|2, 0⟩` infinitely, since its bound is zero. Notice that `ΔL_x` *grows* with `l`, like `√(l/2)`. The absolute uncertainty of the perpendicular components increases; only the relative uncertainty `ΔL_x/(lħ) = 1/√(2l)` decreases.

#### The Slow Classical Limit

The relative fuzziness of the arrow is measured by the cone angle `arctan(1/√l) ≈ 1/√l`. It shrinks, but only as the inverse square root of the quantum number, so the classical limit is approached slowly. To halve the angle, `l` must grow fourfold. A macroscopic body, however, has an enormous `l`.

**Example 9.30** (How slowly the cone closes). The program tabulates the minimum cone angle for growing `l` and then estimates `l` for a toy top, a solid disc of 50 g and radius 2 cm spinning at 20 revolutions per second, with `I = ½MR²`:

```text
--- Example 9.30: How slowly the cone closes
  l          cone angle (rad)   1/sqrt(l)       ratio
  1          7.853982e-01       1.000000e+00    0.785398
  10         3.062774e-01       3.162278e-01    0.968534
  100        9.966865e-02       1.000000e-01    0.996687
  10000      9.999667e-03       1.000000e-02    0.999967
  100000000  1.000000e-04       1.000000e-04    1.000000
  toy top: I = 1.0e-05 kg m^2, omega = 125.66 rad/s, L = 1.2566e-03 J s
  l = L/hbar = 1.192e+31, cone angle = 2.9e-16 rad
```

The ratio column confirms the `1/√l` law for large `l`; at `l = 1` the exact angle, `π/4`, is 21% below it. The toy top has `l ≈ 10³¹`, and its cone half-angle is `3 × 10⁻¹⁶` rad, far below anything a measurement could resolve. Its angular momentum points along its axis for every practical purpose, and the vector-model arrow is a perfectly good description. For an electron in an atom, with `l` of 1 or 2, the arrow is a cartoon: the "cone" is 45° or 35° wide, and a perpendicular component has no value at all until it is measured.

The comparison of the three pictures is worth keeping:

| | classical top | vector model | quantum state `|l, m⟩` |
|---|---|---|---|
| length of `L` | any | `√(l(l + 1)) ħ` | `L²` sharp, `l(l + 1)ħ²` |
| `L_z` | any | `mħ` | sharp, `mħ` |
| `L_x`, `L_y` | definite values | rotating, unknown | no values; spread `√((l(l + 1) − m²)/2) ħ` |
| can `L` point along `z`? | yes | no, smallest angle `arctan(1/√l)` | no: `⟨L_x²⟩ + ⟨L_y²⟩ = lħ² > 0` at `m = l` |
| precession | in a torque | always, by picture | of `⟨L⟩` in a field, by Ehrenfest |

#### Exercises

**Exercise 9.31.** Compute `ΔL_x ΔL_y` and the Robertson bound in `|l, l − 1⟩`. What is their ratio for large `l`?

<details><summary>Answer</summary>

The product is `(l(l + 1) − (l − 1)²)ħ²/2 = (3l − 1)ħ²/2`, and the bound is `(l − 1)ħ²/2`. The ratio `(3l − 1)/(l − 1)` tends to 3: one step down from the top, the state is already far from minimum uncertainty. For `l = 2` it is the factor 5 of Example 9.29.

</details>

**Exercise 9.32.** In `|l, 0⟩` the bound is zero. Does that mean `L_x` and `L_y` could both be sharp? Which state has all three components sharp?

<details><summary>Answer</summary>

No. Robertson's inequality is a lower bound, and here it is trivially satisfied; the actual product is `l(l + 1)ħ²/2`. A state with sharp `L_x` and `L_y` would be annihilated by `[L_x, L_y] = iħL_z`, hence have `L_z|ψ⟩ = 0` as well, and the same argument for each pair gives `L²|ψ⟩ = 0`: only `l = 0` has all three components sharp (all zero).

</details>

**Exercise 9.33.** At what `l` does the minimum cone angle first fall below 1°? Below `10⁻³` rad?

<details><summary>Answer</summary>

`arctan(1/√l) < 1°` needs `l > 1/tan²(1°) = 3282.1`, so `l = 3283`. For `10⁻³` rad, `l > 1/tan²(10⁻³) ≈ 10⁶`, so `l = 1,000,000` (the bound itself is `999,999.67`). Rotational states of molecules have `l` of order 10 to 100, so their quantization is plainly visible; only macroscopic rotors are effectively classical.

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
