# Chapter 2 — Linear Algebra: Ax = b and Eigenvalues

Almost every computation in this book ends in linear algebra: implicit time steps are linear solves; normal modes, quantum levels and the stability of fixed points are eigenvalue problems. The course program `main.c` makes the point bluntly: its routines `gauss_solve` and `jacobi_eigenvalues` are written once, here, and reused for the normal modes of [Chapter 4](04-normal-modes.md) and the stationary states of [Chapter 11](11-quantum-stationary.md). *Linear physics is eigenvalue analysis.*

This chapter asks two questions about such routines. **How accurate is the answer?** [Chapter 1](01-floating-point.md) showed that each floating-point operation commits a relative error of at most `u = 2⁻⁵³`; this chapter quotes errors in units of machine epsilon `ε = 2u = 2⁻⁵² ≈ 2.2×10⁻¹⁶`. A linear solve performs about `(2/3)n³` operations, yet for most matrices the answer is good to nearly full precision, while for some it is wrong in every digit. Two ideas explain the difference: the *backward stability* of an algorithm and the *conditioning* of a problem. **How fast does an eigenvalue method converge?** Each rate, from linear to cubic, can be predicted from the spectrum.

The first question is the matrix version of a distinction drawn in [§1.2.2](01-floating-point.md#122-condition-numbers-and-stable-rewriting). There, `1 − cos x` was a well-conditioned problem ruined by a bad formula, while `(1 + 10⁻¹⁵) − 1` was an ill-conditioned problem that no formula could rescue. A linear solve can fail in either way, and the two failures need opposite cures. A useful picture is a lever. The algorithm decides how hard the rounding errors push on the data; the problem decides how long the lever arm is between the data and the answer. A backward-stable algorithm pushes with a force of about `ε`, and the condition number `κ` is the length of the arm. The answer moves by about `κε`, and no amount of care in the pushing can shorten the arm. Sub chapters 2.1 and 2.2 measure the push and the arm separately.

After this chapter you can solve `Ax = b` with partial pivoting and say why it works, bound the error of the result by the condition number, predict and measure the convergence rate of the standard eigenvalue iterations, and find any eigenvalue of a symmetric tridiagonal matrix by counting signs. The model problem throughout is tridiag(−1, 2, −1), the discrete second derivative, whose eigenvalues are known exactly. It is the stiffness matrix of [Chapter 4](04-normal-modes.md)'s chain and the kinetic energy of [Chapter 11](11-quantum-stationary.md)'s particle in a box.

## 2.1 Solving Ax = b: Gaussian Elimination and Its Stability

Gaussian elimination is still the right algorithm for a dense linear system. We write it as a factorization, add pivoting, count the cost, and state the theorem that makes it trustworthy. The method is the one taught in school for two or three unknowns; what changes for a large matrix is that every one of its roughly `(2/3)n³` operations rounds, and we need a reason to believe the errors do not pile up.

### 2.1.1 Elimination as a Factorization

Elimination reduces `A` to upper-triangular form and then solves from the bottom up. Its bookkeeping is itself a matrix.

#### From Elimination to A = LU

In step `k`, for each row `i > k` we subtract `l_ik = a_ik/a_kk` times row `k` from row `i`, zeroing the entry below the pivot `a_kk`. That is multiplication on the left by a unit lower-triangular matrix `L_k`: the identity with `−l_ik` in column `k` below the diagonal. After `n − 1` steps `L_{n−1}⋯L_1 A = U` is upper triangular. Each `L_k` is inverted by flipping the signs of its multipliers, and the product of the inverses collects the multipliers in place:

    A = LU,   L = unit lower triangular with entries l_ik below the diagonal.

Why do the multipliers land in `L` unchanged, when a product of matrices usually mixes its factors' entries? Write `L_k⁻¹ = I + l_k e_kᵀ`, with `l_k` the column vector holding `l_{k+1,k}, …, l_{nk}` and zeros above. Then `L = L_1⁻¹L_2⁻¹⋯L_{n−1}⁻¹`, and every cross term contains `e_jᵀ l_k` with `j < k`, which is zero because `l_k` has nothing in rows `1, …, k`. The product is therefore `I + Σ_k l_k e_kᵀ`: the columns of multipliers simply sit side by side. (In the other order, `L_{n−1}⋯L_1`, the cross terms do not vanish, which is why we collect the *inverses*.)

Read `A = LU` as a recipe card: `L` records *which* row operations turn `A` into `U`, the expensive part, which depends only on `A`. Any new right-hand side is processed by replaying the recorded operations on it, which is exactly forward substitution.

Then `Ax = b` takes two triangular solves: forward substitution `Ly = b` (`y_i = b_i − Σ_{j<i} l_ij y_j`) and back substitution `Ux = y` (`x_i = (y_i − Σ_{j>i} u_ij x_j)/u_ii`). The factorization does not depend on `b`, so inverse iteration below factors once and solves many times, and so could the Crank–Nicolson propagator of [Chapter 12](12-quantum-dynamics.md), whose matrix never changes (Exercise 12.10). The course's `gauss_solve` applies the row operations to `b` as it goes (forward substitution on the fly) and then back-substitutes.

**Example 2.1** (gauss_solve on a 4x4 system). The standard test of a solver is a known answer: choose `x_true`, form `b = A x_true`, ask for `x_true` back. `main.c` uses

    A = [  4 −1  0  1 ]        x_true = (1, −2, 0.5, 3).
        [ −1  5  2  0 ]
        [  0  2  6 −1 ]
        [  1  0 −1  3 ]

By hand `b = (4+2+0+3, −1−10+1+0, 0−4+3−3, 1+0−0.5+9) = (9, −10, −4, 9.5)`. The program prints the solution to 17 digits:

```text
--- Example 2.1: gauss_solve on a 4x4 system
b = A x_true = (9, -10, -4, 9.5)
x = (1, -2, 0.49999999999999989, 3)
max |x - x_true| = 1.11e-16   max |b - A x| = 8.88e-16
```

Three components are exact. The third is `0.5 − 2⁻⁵³`, an error of `ε/2 = 1.11×10⁻¹⁶`, the "1.1×10⁻¹⁶" quoted in the course text. Doubles between ½ and 1 are spaced `2⁻⁵³` apart, and those just below ½ half as far ([§1.1.1](01-floating-point.md#111-representing-real-numbers)), so the solver missed by one tick of the ruler at the scale of 0.5 (two of the finer ticks below it). That is close to the best one can hope for, and a useful benchmark for what "accurate" will mean below. The residual `b − Ax̂` is of the order of one ulp of the entries of `b`, for the same reason.

#### Partial Pivoting

Elimination divides by the pivot. A small pivot is worse than a zero one, because the method continues: it makes a large multiplier, the update `a_ij − l_ik a_kj` adds a huge number to an ordinary one, and the ordinary one is absorbed in rounding, as in [Chapter 1](01-floating-point.md). **Partial pivoting** cures this: before step `k`, swap row `k` with the row below whose entry in column `k` is largest in magnitude. Then every `|l_ik| ≤ 1`. The swaps form a permutation `P`, and the factorization is `PA = LU`. In `gauss_solve`:

```c
for (int col = 0; col < n; col++) {
    int piv = col;
    for (int r = col + 1; r < n; r++) {
        if (fabs(A[r * n + col]) > fabs(A[piv * n + col])) piv = r;
    }
```

**Example 2.2** (a tiny pivot with and without pivoting). Take the system with rows `(10⁻²⁰, 1 | 1)` and `(1, 1 | 2)`. Its solution is 1 to twenty digits in both components. Without pivoting, `l = 10²⁰`, `u₂₂ = 1 − 10²⁰` rounds to `−10²⁰`, and `y₂ = 2 − 10²⁰` rounds to `−10²⁰`. Back substitution gives `x₂ = 1`, then `x₁ = (1 − x₂)/10⁻²⁰ = 0`. With pivoting the rows swap, the multiplier is `10⁻²⁰`, and nothing is lost:

```text
--- Example 2.2: a tiny pivot with and without pivoting
exact (to 20 digits):  x = (1.000000000000000, 1.000000000000000)
no pivoting:           x = (0.000000000000000, 1.000000000000000)
partial pivoting:      x = (1.000000000000000, 1.000000000000000)
```

The matrix is harmless (inverse entries of order 1); the failure belongs to the algorithm. Section 2.2 meets the opposite case.

Follow the lost information step by step. The entry `a₂₂ = 1` is the only place the matrix records that the second row differs from a multiple of the first. Subtracting `10²⁰` times the first row adds `−10²⁰` to it, and at that magnitude the doubles are spaced far more than 1 apart, so the 1 is absorbed, exactly as `10¹⁶ + 1` rounded back to `10¹⁶` in Example 1.2. The same happens to `b₂ = 2`. The system the computer now holds has forgotten the second equation's own coefficients. Back substitution then computes `1 − x₂` with `x₂ = 1`, a subtraction of equal numbers, and divides the resulting zero by `10⁻²⁰`: the catastrophic cancellation of [§1.2.1](01-floating-point.md#121-catastrophic-cancellation), with the damage done one step earlier, at the rounding. The picture is a truck scale used to weigh a letter: the scale is accurate to its own resolution, but the letter is below it. Pivoting chooses the order of operations so that a large quantity is never added to a small one that still matters.

#### The Cost of LU

Count floating-point operations ("flops"). At step `k` there are `m = n − k` rows below the pivot; each needs one division and `m` multiply–subtract pairs, so the step costs `m + 2m²`. Summing over `m = 1, …, n − 1`,

    flops(LU) = n(n−1)/2 + (n−1)n(2n−1)/3 = (2/3)n³ − n²/2 − n/6.

Forward substitution with unit `L` costs `n(n−1)` flops and back substitution `n²`. So factoring is `O(n³)` and each further solve `O(n²)`.

The sum is easy to see geometrically. Step `k` updates an `m × m` block, and as `k` advances the blocks shrink like the layers of a stepped pyramid with square cross-sections. The volume of a pyramid of height `n` on an `n × n` base is `n³/3`, and each updated entry costs two flops, which gives the leading `(2/3)n³`. The scalings are what matter in practice:

| task | flops (leading term) | doubling `n` multiplies the cost by |
|---|---|---|
| factor `A = LU` | `(2/3)n³` | 8 |
| one solve with a stored `LU` | `2n²` | 4 |
| form `A⁻¹` explicitly | `2n³` | 8 |
| tridiagonal elimination | `O(n)` | 2 |

The last row anticipates the Thomas algorithm of [§12.2.2](12-quantum-dynamics.md#1222-solving-the-implicit-step-the-thomas-algorithm): when the matrix has only three nonzero diagonals, each step touches a constant number of entries, and the pyramid collapses to a line. Exploiting the zeros of a matrix changes the cost far more than any tuning of the dense loop.

**Example 2.3** (counting the flops of LU). The program's `lu_factor` counts every division and multiply–subtract on random matrices:

```text
--- Example 2.3: counting the flops of LU
    n     flops counted   2n^3/3 - n^2/2 - n/6   ratio to 2n^3/3
    10            615            615            0.9225
   100         661650         661650            0.9925
   400       42586600       42586600            0.9981
```

The count equals the closed form exactly, and the ratio `1 − 3/(4n) − 1/(4n²)` approaches 1. Pivoting adds only `O(n²)` comparisons. Never form `A⁻¹` to solve a system: it costs about `2n³` flops and is less accurate.

#### Exercises

**Exercise 2.1.** Show that with partial pivoting `|l_ik| ≤ 1`, and that `PA = LU` exists for every nonsingular `A`.

<details><summary>Answer</summary>

After the swap `|a_kk| = max_{i≥k}|a_ik|`, so `|l_ik| ≤ 1`. The trailing submatrix at step `k` has determinant `±det A` divided by the earlier pivots, so it is nonsingular, its first column is not all zero, and a nonzero pivot exists.

</details>

**Exercise 2.2.** Show that `det A = (−1)^s Π u_ii`, with `s` the number of row swaps. Compute `det A` for the matrix of Example 2.1 this way and compare with the product of its eigenvalues from Example 2.6.

<details><summary>Answer</summary>

`det P · det A = det L · det U = Π u_ii`, and `det P = (−1)^s`. For the 4×4 matrix `det A = 245`, equal to 1.812163 × 3.783823 × 4.548378 × 7.855635. For large `n` accumulate `log|u_ii|`, since the product overflows or underflows.

</details>

### 2.1.2 Growth Factor and Backward Stability

Pivoting bounds the multipliers but not the entries of `U`, which carry the rounding errors.

#### The Growth Factor

Rounding errors are proportional to the intermediate entries `a_ij^{(k)}`, so what matters is the **growth factor**

    ρ = max_{i,j,k} |a_ij^{(k)}| / max_{i,j} |a_ij|.

The reason is the standard model of [§1.1.2](01-floating-point.md#112-the-rounding-model): every operation commits a relative error of at most `u`, so the *absolute* error committed when an entry is updated is about `u` times the size of that entry. If the intermediate entries stay comparable to those of `A`, the errors are comparable to rounding the data once. If they grow far beyond the data, so does the absolute error, while the answer is still made from numbers of the original size. `ρ` is the gain of an amplifier placed between the rounding noise and the result.

With `|l_ik| ≤ 1`, one step gives `|a_ij − l_ik a_kj| ≤ |a_ij| + |a_kj|`, at most doubling the largest entry, so `ρ ≤ 2ⁿ⁻¹`. Wilkinson (1961) showed the bound is attained by the matrix with ones on the diagonal, −1 below it, and ones in the last column.

**Example 2.4** (Wilkinson's matrix: growth factor 2^(n-1)). For `n = 4`,

    W = [  1  0  0  1 ]
        [ −1  1  0  1 ]
        [ −1 −1  1  1 ]
        [ −1 −1 −1  1 ].

All candidates in the pivot column have magnitude 1, so the strict `>` comparison never swaps. Each step adds row `k` to the rows below, doubling the last column: (1, 1, 1, 1) → (1, 2, 2, 2) → (1, 2, 4, 4) → (1, 2, 4, 8). Measured:

```text
--- Example 2.4: Wilkinson's matrix: growth factor 2^(n-1)
    n   growth factor   2^(n-1)
    5   1.600000e+01   1.600000e+01
   10   5.120000e+02   5.120000e+02
   20   5.242880e+05   5.242880e+05
   40   5.497558e+11   5.497558e+11
```

At `n = 40` the last pivot is `5.5×10¹¹` times larger than any entry of `W`, and relative rounding of such entries gives absolute errors near `10⁻⁴`. Exercise 2.5 shows the consequence.

#### Backward Error and the Residual

Wilkinson's (1961) central theorem says what elimination with partial pivoting computes: the computed `x̂` is the *exact* solution of a perturbed system

    (A + δA) x̂ = b,   ‖δA‖ ≤ c · n · ε · ρ · ‖A‖,

with `c` a modest constant. Such an algorithm is **backward stable**: its answer is exactly right for data that differ from the given data by about the rounding error. Data are rarely known better than that.

The idea is not new to the reader. A single correctly rounded operation is backward stable in the strongest sense: `fl(a + b) = (a + b)(1 + δ)` is the *exact* sum of `a(1 + δ)` and `b(1 + δ)`. The recursive-summation bound of [§1.5.1](01-floating-point.md#151-adding-many-numbers) says the same about a long sum: the computed `ŝₙ` is the exact sum of terms each perturbed by a relative amount of at most `(n − 1)u`. Wilkinson's theorem extends this way of thinking from a sum to the whole of elimination. Instead of chasing each rounding error forward to the answer, which quickly becomes hopeless, it pushes all of them *back* onto the data, where they can be compared with the uncertainty that the data have anyway.

An everyday picture: a driver who delivers exactly to the house one number away from the written address. On most streets that house is next door; on an ill-conditioned street it is across town. Backward stability is a statement about the driver, conditioning about the street.

The **backward error** of any approximate solution can be measured afterwards. Rigal and Gaches (1967) showed that the smallest relative perturbation of `A` for which `x̂` is exact is

    η(x̂) = ‖r‖ / (‖A‖ ‖x̂‖),   r = b − A x̂.

For instance `δA = r x̂ᵀ/(x̂ᵀx̂)` gives `(A + δA)x̂ = b` with `‖δA‖₂ = ‖r‖₂/‖x̂‖₂` (Exercise 2.4). A small scaled residual *is* a small backward error. It is not a small forward error; that is Section 2.2.

In practice growth factors are of order 1 to `√n` (for random matrices `n^{1/2}` to `n^{2/3}`), for reasons still not fully understood.

**Example 2.5** (backward error of a random 200x200 solve). A seeded 200 × 200 matrix with entries uniform in [−1, 1], a random `x_true`, and the ∞-norm:

```text
--- Example 2.5: backward error of a random 200x200 solve
growth factor rho = 20.20   (bound 2^199 = 8.0e+59)
backward error eta = |r|/(|A| |x|) = 5.41e-16 = 2.44 eps
kappa_1(A) = 9.47e+04   forward error = 6.60e-13   (kappa*eps = 2.10e-11)
```

The growth factor 20 is below `n^{2/3} ≈ 34` and fifty-eight orders below the bound. The backward error is `2.4ε`: `x̂` solves a system whose matrix differs from `A` in the sixteenth digit. The forward error is a thousand times larger, but below `κε`, with `κ` the condition number of the next section.

The three printed quantities answer three different questions, and it helps to keep them apart:

| quantity | question it answers | who controls it | Example 2.5 |
|---|---|---|---|
| growth factor `ρ` | how much did intermediate entries grow? | the algorithm (pivoting) | 20.20 |
| backward error `η` | for how nearby a matrix is `x̂` exact? | the algorithm, through `ρ` | `2.44ε` |
| forward error | how far is `x̂` from `x_true`? | the algorithm *and* the problem | `6.60×10⁻¹³` |

Only the first two can be computed without knowing the answer, which is why they are what a production solver reports. The forward error can be estimated from them once the condition number is known, and that is the bridge to Section 2.2.

#### Exercises

**Exercise 2.3.** Prove that elimination with partial pivoting on Wilkinson's `n × n` matrix gives growth factor exactly `2ⁿ⁻¹`.

<details><summary>Answer</summary>

By induction: before step `k`, rows `k, …, n` have a 1 on the diagonal, −1 below it in column `k`, and `2^{k−1}` in the last column. All pivot-column entries have magnitude 1, so no swap occurs and the multipliers are −1. Adding row `k` (zeros in columns `k+1, …, n−1`) to later rows leaves their −1 entries alone and doubles the last column. Finally `u_nn = 2ⁿ⁻¹` while `max|w_ij| = 1`.

</details>

**Exercise 2.4.** Show that `δA = r x̂ᵀ/(x̂ᵀx̂)` satisfies `(A + δA)x̂ = b` and `‖δA‖₂ = ‖r‖₂/‖x̂‖₂`, and that no smaller 2-norm perturbation works.

<details><summary>Answer</summary>

`δA x̂ = r`, so `(A + δA)x̂ = Ax̂ + r = b`, and `‖u vᵀ‖₂ = ‖u‖₂‖v‖₂` gives the norm. Conversely any admissible `δA` has `δA x̂ = r`, so `‖r‖₂ ≤ ‖δA‖₂‖x̂‖₂`.

</details>

**Exercise 2.5.** Solve `Wx = b` for Wilkinson's matrix with `n = 60` and a random `x_true` in [−1, 1]. Compute `κ₁(W)` and the forward error, and explain the result.

<details><summary>Answer</summary>

`κ₁(W) = 60.0`, a well-conditioned matrix, yet the forward error is 0.32. The growth factor `2⁵⁹ ≈ 5.8×10¹⁷` makes the backward error of order `ρε ≈ 100`: here partial pivoting is not backward stable, and the blame lies with the algorithm. Complete pivoting or QR solves the system accurately; such matrices are vanishingly rare in practice.

</details>

**Exercise 2.6.** At `n = 6` in Example 2.9 below, the backward error is reported as exactly zero. Is `x̂` then exact?

<details><summary>Answer</summary>

No; its forward error is `5.3×10⁻¹⁰`. The residual is itself computed in floating point, and a zero only means that `Hx̂`, rounded, reproduced `b` to the last bit. The true residual is of order `ε‖H‖‖x̂‖`, below the rounding of its own evaluation.

</details>

## 2.2 Conditioning: When the Problem Is the Problem

Backward stability says the algorithm answered a nearby question exactly. Whether that answer is close to the true one depends on the problem alone.

[§1.2.2](01-floating-point.md#122-condition-numbers-and-stable-rewriting) defined the condition number of a scalar function, `κ_f = |x f′(x)/f(x)|`, as relative output change per relative input change. Solving `Ax = b` is a function too, from `(A, b)` to `x`. Two things change: sizes of vectors need a norm, and since a vector can be perturbed in many directions, the condition number is the *worst* amplification over all of them. The rule of thumb of Example 1.8 survives unchanged: relative error ≈ condition number × relative input error.

### 2.2.1 Norms and the Condition Number

To call a perturbation "small" we need sizes for vectors and matrices.

#### Vector and Matrix Norms

A **vector norm** is a length: positive for `x ≠ 0`, `‖αx‖ = |α|‖x‖`, and the triangle inequality. Common ones are `‖x‖₁ = Σ|x_i|`, `‖x‖₂ = (Σx_i²)^{1/2}` and `‖x‖_∞ = max|x_i|`. Each induces a **matrix norm**, the largest stretching factor `‖A‖ = max_{x≠0} ‖Ax‖/‖x‖`, so that `‖Ax‖ ≤ ‖A‖‖x‖` and `‖AB‖ ≤ ‖A‖‖B‖`. In practice `‖A‖₁` is the largest absolute column sum, `‖A‖_∞` the largest row sum, and `‖A‖₂` the largest singular value, which for symmetric `A` is `max|λ|`. The **Frobenius norm** `‖A‖_F = (Σa_ij²)^{1/2}` is not induced, but is cheap and invariant under orthogonal transformations, which the Jacobi method of Section 2.4.1 relies on. Also `‖A‖₂ ≤ ‖A‖_F` and `‖A‖₂ ≤ (‖A‖₁‖A‖_∞)^{1/2}`.

The vector norms measure distance in a city three ways: as the crow flies (`‖x‖₂`), by taxicab, block by block (`‖x‖₁`), and by the longest single leg (`‖x‖_∞`). They never disagree wildly, `‖x‖_∞ ≤ ‖x‖₂ ≤ ‖x‖₁ ≤ n‖x‖_∞`, a factor that hardly matters next to "16 digits minus `log₁₀ κ`", so we use whichever is cheapest: `‖·‖₁` and `‖·‖_∞` for computing, `‖·‖₂` for theory.

Picture an induced norm by what `A` does to the unit ball. In the 2-norm the unit circle becomes an ellipse, and `‖A‖₂` is its longest semi-axis. Submultiplicativity then needs no algebra: `B` stretches by at most `‖B‖`, then `A` by at most `‖A‖`. And `‖A⁻¹‖₂` is one over the *shortest* semi-axis, so `κ₂` below is the ratio of the two axes.

**Example 2.6** (four norms of the 4x4 matrix). For Example 2.1's matrix the column sums are 6, 8, 9, 5, so `‖A‖₁ = 9`, and by symmetry `‖A‖_∞ = 9`. The squared entries sum to exactly 100, so `‖A‖_F = 10`. The matrix is symmetric and strictly diagonally dominant with positive diagonal, hence positive definite, and `‖A‖₂` is its largest eigenvalue, from `jacobi_eigenvalues`:

```text
--- Example 2.6: four norms of the 4x4 matrix
|A|_1 = 9   |A|_inf = 9   |A|_F = 10   |A|_2 = lambda_max = 7.855635
eigenvalues: 1.812163 3.783823 4.548378 7.855635
kappa_2 = lambda_max/lambda_min = 4.3349   kappa_1 = 5.9143
```

The eigenvalues sum to the trace 18 and their squares to `‖A‖_F² = 100`; both are checked. `‖A‖₂ ≤ 9` holds with room to spare.

#### The Condition Number and the Perturbation Bound

If `Ax = b` and `A(x + δx) = b + δb`, then `δx = A⁻¹δb`, so `‖δx‖ ≤ ‖A⁻¹‖‖δb‖`. For a *relative* error we divide by `‖x‖`, and need a lower bound on it: from `b = Ax`, `‖b‖ ≤ ‖A‖‖x‖`, that is `‖x‖ ≥ ‖b‖/‖A‖`. Dividing,

    ‖δx‖/‖x‖ ≤ ‖A‖‖A⁻¹‖ · ‖δb‖/‖b‖ = κ(A) · ‖δb‖/‖b‖.

The **condition number** `κ(A) = ‖A‖‖A⁻¹‖ ≥ 1` is the worst-case amplification of relative error. Perturbing the matrix gives the same factor: `(A + δA)(x + δx) = b` implies `δx = −A⁻¹δA(x + δx)`, so `‖δx‖/‖x + δx‖ ≤ κ ‖δA‖/‖A‖`. With the backward-error theorem this yields the rule for every linear solve:

    ‖x̂ − x‖/‖x‖ ≲ κ(A) · ‖δA‖/‖A‖ ~ κ(A) · n · ε.

The algorithm controls the backward error; the problem, through `κ`, decides how much reaches the answer. **Expect to lose about log₁₀ κ of a double's 16 digits.** The bound is attained when `δb` lies along the direction `A⁻¹` stretches most.

In words, `κ` combines two worst cases, one per inequality: `x` along the direction `A` stretches most (a large `b` from a modest `x`), and `δb` along the direction it stretches *least* (a large `δx` from a small `δb`). In the ellipse picture, `b` sits at the end of the long axis and its error points along the short one. For a symmetric matrix these directions are eigenvectors and `κ₂ = |λ|_max/|λ|_min`. Compare the condition number of subtraction in [§1.2.2](01-floating-point.md#122-condition-numbers-and-stable-rewriting), `κ = (|a| + |b|)/|a − b|`, large when the answer is a small difference of large data. Example 2.7 is that subtraction in disguise.

**Example 2.7** (a nearly singular 2x2 system amplifies kappa). Let `A` have rows `(1, 1)` and `(1, 1 + δ)` with `δ = 10⁻⁴`. Then `A⁻¹` is `1/δ` times the matrix with rows `(1 + δ, −1)` and `(−1, 1)`, so `κ_∞ = (2 + δ)²/δ = 40004`. With `b = (2, 2 + δ)` the solution is `(1, 1)`. Perturb `b` by `10⁻⁸·(1, −1)`, the worst direction:

```text
--- Example 2.7: a nearly singular 2x2 system amplifies kappa
x = (0.999999999998, 1.000000000002)   perturbed x = (1.00020001, 0.99980000)
relative change in b 5.000e-09, in x 2.000e-04, amplification 40004.0
kappa_inf = (2 + delta)^2/delta = 40004.0
```

A change in the ninth digit of `b` moves the fourth digit of `x`, amplified by exactly `κ_∞`. Even the unperturbed solve is off by `2×10⁻¹²`, within a small factor of `κε ≈ 9×10⁻¹²`.

Two pictures explain the amplification. Geometrically, each equation is a line in the `(x₁, x₂)` plane, and here the two lines are nearly parallel, meeting at an angle of order `δ`; shifting one sideways by a hair slides the crossing point far along both, like the junction of two nearly parallel roads. Algebraically, subtracting the first equation from the second gives `δ·x₂ = b₂ − b₁`: the unknown comes from a difference of nearly equal data, divided by a small number. The perturbation changed `b₂ − b₁ = 10⁻⁴` by `2×10⁻⁸`, a relative change of `2×10⁻⁴`, exactly the change seen in `x`. This is the cancellation of [§1.2.1](01-floating-point.md#121-catastrophic-cancellation) inside the matrix, and no algorithm can avoid it: the information is not in the data.

#### The Condition Number of the Model Problem

For a symmetric positive-definite matrix `κ₂ = λ_max/λ_min`. With the eigenvalues `λ_k = 4 sin²(kπ/(2(n+1)))` of tridiag(−1, 2, −1), derived in Section 2.3.1, and `λ_n = 4 cos²(π/(2(n+1)))`,

    κ₂ = cot²(π/(2(n+1))) ≈ 4(n+1)²/π².

The condition number grows like the square of the number of grid points, as for any discretized `−d²/dx²`, whose eigenvalues run from about `π²/L²` to `4/h²`.

Both ends of that range have a physical reading. The smallest eigenvalue belongs to the smoothest mode, half a sine wave across the whole interval, whose curvature is gentle and independent of the grid. The largest belongs to a mode close to the sawtooth `(−1)ʲ`, on which the second difference takes its extreme value `−4/h²`, as Example 1.15 measured in [§1.3.2](01-floating-point.md#132-richardson-extrapolation-and-the-spectral-view). Refining the grid leaves the smooth end alone and pushes the rough end up like `1/h²`, and their ratio is `κ`. The same ratio is the **stiffness ratio** limiting explicit time steps in [Chapter 3](03-ode-integrators.md), and the squared ratio of highest to lowest frequency in [Chapter 4](04-normal-modes.md). In the 1-norm there is also a closed form: `(A⁻¹)_ij = i(n+1−j)/(n+1)` for `i ≤ j`, its column sums are `j(n+1−j)/2`, and with `‖A‖₁ = 4` this gives `κ₁ = n(n+2)/2` for even `n`.

**Example 2.8** (condition number of tridiag(-1, 2, -1)). `κ₂` from Jacobi's eigenvalues and `κ₁` from an LU-computed inverse, against the formulas:

```text
--- Example 2.8: condition number of tridiag(-1, 2, -1)
    n   kappa_2 (Jacobi)   cot^2(pi/2(n+1))   4(n+1)^2/pi^2   kappa_1   n(n+2)/2
   10          48.3742          48.3742         49.0395      60.0         60
  100        4133.6429        4133.6429       4134.3096    5100.0       5100
```

All computed values match. The asymptotic form is high by a relative `(2/3)x²`, `x = π/(2(n+1))`, from `cot²x = 1/x² − 2/3 + O(x²)`: 1.4 % at `n = 10`, 0.02 % at `n = 100`. A `κ` of 4000 costs under four digits, so discrete Laplacians of practical size solve accurately.

#### Exercises

**Exercise 2.7.** Prove that the matrix norm induced by `‖x‖₁` is the largest absolute column sum.

<details><summary>Answer</summary>

`‖Ax‖₁ = Σ_i|Σ_j a_ij x_j| ≤ Σ_j|x_j| Σ_i|a_ij| ≤ (max_j Σ_i|a_ij|)‖x‖₁`, with equality for `x = e_J`, `J` the column with the largest sum.

</details>

**Exercise 2.8.** Compute `κ₂` of tridiag(−1, 2, −1) for `n = 100` and estimate the correct digits of a solve.

<details><summary>Answer</summary>

`κ₂ = cot²(π/202) = 4133.6`, so about `16 − log₁₀ 4134 ≈ 12.4` digits, usually a little more, since `κε` is an upper bound.

</details>

**Exercise 2.9.** Show that `κ₂(Q) = 1` for orthogonal `Q`. Why does this make orthogonal transformations (Householder reflections, Jacobi rotations) the safe building blocks of eigenvalue algorithms?

<details><summary>Answer</summary>

`Q` preserves 2-norms, so `‖Q‖₂ = ‖Q⁻¹‖₂ = 1`. Multiplying by `Q` never amplifies errors already present, so long products of orthogonal transformations remain backward stable; similarity transformations by ill-conditioned matrices would not.

</details>

### 2.2.2 The Hilbert Matrix

The Hilbert matrix `H_ij = 1/(i + j + 1)` (indices from 0) is the Gram matrix `∫₀¹ xⁱxʲ dx` of the monomials, so it appears whenever a polynomial is fitted by least squares in the basis 1, x, x², …. Its columns become nearly parallel, and its condition number grows like `(1 + √2)^{4n} ≈ e^{3.53n}` up to an algebraic factor. It is the standard demonstration that a stable algorithm can return a useless answer.

Why do the columns become parallel? Plotted on [0, 1], `x⁸` and `x⁹` both hug zero and rise steeply near `x = 1`: to the eye they are the same curve. Fitting coefficients in this basis is like fixing a ship's position from two bearings taken from almost the same spot; a small error in either bearing moves the fix a long way. It is Example 2.7's nearly parallel lines again, in `n` dimensions.

Set this beside Wilkinson's matrix of Section 2.1.2. Each fails, but for opposite reasons:

| | Wilkinson's `W`, `n = 60` | Hilbert `H`, `n = 12` |
|---|---|---|
| condition number | `κ₁ = 60`, harmless | `κ₁ ≈ 4×10¹⁶`, hopeless |
| growth factor | `2⁵⁹`, enormous | of order 1 |
| backward error | large: the algorithm failed | at roundoff: the algorithm succeeded |
| cure | a better algorithm (complete pivoting, QR) | a better formulation of the problem |

This is [§1.2.2](01-floating-point.md#122-condition-numbers-and-stable-rewriting)'s distinction between an unstable algorithm (`1 − cos x`) and an ill-conditioned problem (the subtraction `(1 + 10⁻¹⁵) − 1`), now for matrices.

#### Forward Error Tracks κ·ε

**Example 2.9** (Hilbert systems: forward and backward error). Solve `Hx = H·1`, whose solution is all ones, by LU with partial pivoting. The table gives `κ₁(H)` from the LU-computed inverse, the forward error `max|x̂_i − 1|`, its ratio to `κε`, and the backward error `‖b − Hx̂‖_∞/(‖H‖_∞‖x̂‖_∞)`:

```text
--- Example 2.9: Hilbert systems: forward and backward error
   n    kappa_1(H)   forward err   err/(kappa*eps)   backward err
   4   2.837e+04    6.114e-13      9.704e-02         5.33e-17
   6   2.907e+07    5.260e-10      8.149e-02         0.00e+00
   8   3.387e+10    4.188e-07      5.569e-02         1.63e-16
  10   3.535e+13    3.184e-04      4.056e-02         7.58e-17
  12   3.832e+16    3.561e-01      4.186e-02         2.19e-16
```

`κ` rises by three orders of magnitude per step of 2 in `n`; the forward error rises with it, and `err/(κε)` stays between 0.04 and 0.1 over twelve orders of magnitude. The backward error stays at roundoff throughout. The `n = 12` "solution" is 36 % wrong, yet it is the exact solution for a matrix within `2×10⁻¹⁶` (relatively) of `H`.

Checked against the exact integer inverse (Exercise 2.10), the LU estimate of `κ₁` is good to three digits for `n ≤ 10`, but at `n = 12` the true value is `4.12×10¹⁶`: when `κε > 1` the computed inverse is itself inaccurate.

#### Losing log₁₀ κ Digits

**Example 2.10** (digits lost and the growth rate of kappa). The correct digits, `−log₁₀(forward error)`, against the rule `16 − log₁₀ κ`, with the exact `κ₁`; and the growth rate of `ln κ` from `n = 4` to 12:

```text
--- Example 2.10: digits lost and the growth rate of kappa
   n   log10(kappa)   correct digits   16 - log10(kappa)
   4       4.45          12.21            11.55
   6       7.46           9.28             8.54
   8      10.53           6.38             5.47
  10      13.55           3.50             2.45
  12      16.61           0.45            -0.61
d ln(kappa)/dn from n = 4 to 12: 3.500   asymptotic 4 ln(1 + sqrt 2) = 3.5255
```

The rule is pessimistic by about one digit (the factor 0.05 above) and gets the trend exactly. Each extra row costs `3.5/ln 10 ≈ 1.5` digits; by `n = 12` none is left. The cure is a better formulation, such as an orthogonal polynomial basis, not a better solver.

The rule is Example 1.8's: a double carries about 16 digits ([§1.1.1](01-floating-point.md#111-representing-real-numbers)), the problem's conditioning spends `log₁₀ κ` of them before the solver runs, and the rest reach the answer. In an orthogonal basis such as the Legendre polynomials shifted to [0, 1], the Gram matrix is diagonal and `κ` modest: the same polynomial, asked for in better coordinates. The modal coordinates of [Chapter 4](04-normal-modes.md#412-decoupling-modal-coordinates-and-energy) make the same move.

#### Exercises

**Exercise 2.10.** The inverse of the 4 × 4 Hilbert matrix is

    H₄⁻¹ = [   16   −120    240   −140 ]
           [ −120   1200  −2700   1680 ]
           [  240  −2700   6480  −4200 ]
           [ −140   1680  −4200   2800 ].

Compute `κ₁(H₄)` exactly and compare with Example 2.9.

<details><summary>Answer</summary>

`‖H₄‖₁ = 1 + 1/2 + 1/3 + 1/4 = 25/12`; the largest column sum of `|H₄⁻¹|` is `240 + 2700 + 6480 + 4200 = 13620`. So `κ₁ = (25/12)·13620 = 28375`, the table's `2.837e+04`. The program uses the general formula `(H⁻¹)_ij = (−1)^{i+j}(i+j−1)C(n+i−1, n−j)C(n+j−1, n−i)C(i+j−2, i−1)²` (1-based).

</details>

**Exercise 2.11.** Find the smallest `n` for which a double-precision Hilbert solve has no correct digits.

<details><summary>Answer</summary>

When `κ ≈ 1/ε = 4.50×10¹⁵`. Exactly, `κ₁(H₁₁) = 1.23×10¹⁵` and `κ₁(H₁₂) = 4.12×10¹⁶`, so between 11 and 12; at `n = 12` the error is 36 %.

</details>

## 2.3 Eigenvalues by Iteration

Eigenvalues are roots of a degree-`n` polynomial, with no formula for `n ≥ 5`, so every eigenvalue algorithm is iterative. The simplest multiply a vector by `A` or `(A − σI)⁻¹` again and again, at rates fixed by ratios of eigenvalues, so we first need a matrix whose eigenvalues we know.

Elimination finishes in a fixed number of operations; an eigenvalue iteration produces a sequence, and the questions become how fast it converges and to what. An eigenvector is a direction that `A` does not turn, only stretches by `λ`. Any vector is a mixture of such directions, and each application of `A` multiplies each component by its own `λ`. The methods below differ only in the matrix they apply, and hence in which component wins and how quickly.

### 2.3.1 The Model Problem: tridiag(−1, 2, −1)

The matrix with 2 on the diagonal and −1 beside it is `h²` times the discrete `−d²/dx²` with zero boundary values. It is symmetric positive definite, with closed-form eigenpairs.

#### Exact Eigenpairs

Try `v_j = sin(jθ)`. Row `j` of `Av` is

    −sin((j−1)θ) + 2 sin(jθ) − sin((j+1)θ) = 2 sin(jθ)(1 − cos θ) = 4 sin²(θ/2) sin(jθ),

using `sin(a−b) + sin(a+b) = 2 sin a cos b`. The first and last rows lack a neighbour, which amounts to `v₀ = 0` (automatic) and `v_{n+1} = 0`, i.e. `θ = kπ/(n+1)`:

    λ_k = 4 sin²(kπ/(2(n+1))),   (v_k)_j = sin(jkπ/(n+1)),   k = 1, …, n.

The eigenvectors are standing waves with `k − 1` sign changes, the modes of a string fixed at both ends, mutually orthogonal, with `|v_k|² = (n+1)/2`.

This calculation has been done once already, in another guise. [§1.3.2](01-floating-point.md#132-richardson-extrapolation-and-the-spectral-view) applied the second difference `D₂` to a Fourier mode and found the symbol `−(4/h²) sin²(kh/2)`. Our matrix is `−h²D₂`, so on a sine wave its symbol is `4 sin²(θ/2)`, with `θ` the phase advance per grid point (`θ = kh` in Chapter 1, where `k` is a wavenumber, not an index): the eigenvalue formula is the modified wavenumber of Chapter 1, multiplied by `h²`. What the matrix adds are the walls. On an infinite lattice every `θ` is allowed; with `v₀ = v_{n+1} = 0`, only waves that fit a whole number of half-wavelengths between the walls survive, exactly as a guitar string fixed at both ends only sounds its harmonics. The boundary conditions *quantize* `θ`, and the continuous symbol becomes a discrete spectrum. The same algebra with periodic boundaries gives Exercise 2.12.

**Example 2.11** (exact eigenpairs of tridiag(-1, 2, -1)). For `n = 3`, `θ = π/4, π/2, 3π/4` give `2 − √2, 2, 2 + √2`, the values `main.c` checks `jacobi_eigenvalues` against. For `n = 10` the program checks the formula directly:

```text
--- Example 2.11: exact eigenpairs of tridiag(-1, 2, -1)
n = 3, jacobi_eigenvalues: 0.585786 2.000000 3.414214
        2 - sqrt 2, 2, 2 + sqrt 2: 0.585786 2.000000 3.414214
n = 10, max |A v_k - lambda_k v_k| over all k: 3.1e-15
        max |v_k . v_l|, k != l:              2.7e-15
```

Both are at roundoff: every rate below can be compared with exact eigenvalues. The model problem is a calibrated test bench, like the reference source on which a voltmeter is checked: any disagreement with a formula points at the method, not the matrix.

#### The Shape of the Spectrum

For small `k`, `λ_k ≈ (kπ/(n+1))²`; with `h = 1/(n+1)`, `λ_k/h² ≈ (kπ)²`, the continuum eigenvalues that give the box energies `E_k = k²π²/2` of [Chapter 11](11-quantum-stationary.md). For large `k` the sine saturates: the spectrum is crowded at both ends, spread in the middle, and symmetric, `λ_k + λ_{n+1−k} = 4`.

**Example 2.12** (the shape of the spectrum, n = 10).

```text
--- Example 2.12: the shape of the spectrum, n = 10
   k   lambda_k    (k pi/11)^2   gap to next
   1   0.081014    0.081567     0.236479
   2   0.317493    0.326268     0.372786
   3   0.690279    0.734103     0.478891
   4   1.169170    1.305072     0.546200
   5   1.715370    2.039174     0.569259
   6   2.284630    2.936411     0.546200
   7   2.830830    3.996782     0.478891
   8   3.309721    5.220287     0.372786
   9   3.682507    6.606925     0.236479
  10   3.918986    8.156698
lambda_1/lambda_2 = 0.255168   lambda_9/lambda_10 = 0.939658
```

The continuum form is good to 0.7 % at `k = 1` and off by 19 % at `k = 5`. The two ratios are the convergence factors of the next section. At the bottom the eigenvalues are well separated in ratio (0.255); at the top they are close (0.940), because `4 sin²(kπ/22)` is flat near `k = n`. That flatness is the zero group velocity at the Brillouin-zone edge in [Chapter 4](04-normal-modes.md), whose chain frequencies are `ω_k = √λ_k`.

Every iteration in Section 2.3.2 feels this asymmetry. Near the bottom `λ_k` grows like `k²`, so neighbours differ by a large *factor* (the second is roughly four times the first); near the top they pile up below 4 and differ by a small fraction. Methods that compare eigenvalues by ratio separate the bottom easily and the top only with difficulty. On the guitar string, the low harmonics are well apart in pitch, while the highest lattice modes, neighbouring masses nearly in antiphase, all sound almost the same note.

#### Exercises

**Exercise 2.12.** A *periodic* chain adds −1 in the two corners (a circulant matrix). Show that its eigenvalues are `4 sin²(πk/n)`, `k = 0, …, n−1`, list them for `n = 6`, and interpret the zero and the double eigenvalues.

<details><summary>Answer</summary>

The eigenvectors are plane waves `e^{2πijk/n}`, and the same algebra gives `2 − 2cos(2πk/n)`. For `n = 6`: 0, 1, 1, 3, 3, 4. The zero mode is a rigid translation of the ring; the pairs are left- and right-moving waves, degenerate by translation symmetry.

</details>

**Exercise 2.13.** Show that `v_k · v_l = 0` for `k ≠ l` and `|v_k|² = (n+1)/2`.

<details><summary>Answer</summary>

`sin a sin b = ½[cos(a−b) − cos(a+b)]`. With `θ₁ = π/(n+1)` and integer `m` not a multiple of `2(n+1)`, pairing terms `j` and `2(n+1) − j` in `Σ_{j=0}^{2n+1} e^{ijmθ₁} = 0` gives `Σ_{j=1}^{n} cos(jmθ₁) = −½(1 + (−1)^m)`. Since `k − l` and `k + l` have equal parity, the two sums cancel. For `k = l` they are `n` and −1, giving `(n+1)/2`.

</details>

### 2.3.2 Power and Inverse Iteration

Repeated multiplication by `A` amplifies the dominant eigenvector, at a rate set by the spectrum.

#### Power Iteration

Let `A` be symmetric with orthonormal eigenvectors `v_j`, labelled so that `|λ_n| > |λ_{n−1}| ≥ … ≥ |λ_1|` (ascending order for a positive-definite matrix). If `v = Σc_j v_j` with `c_n ≠ 0`,

    A^k v = c_n λ_n^k [ v_n + Σ_{j<n} (c_j/c_n)(λ_j/λ_n)^k v_j ].

All but the first term decay, the slowest like `|λ_{n−1}/λ_n|^k`. **Power iteration** normalizes after each product and estimates the eigenvalue with the **Rayleigh quotient** `R(v) = vᵀAv/vᵀv`. The vector converges linearly with factor `|λ_{n−1}/λ_n|`; the eigenvalue, as shown next, with its square.

Think of the components `c_j` as savings accounts, each multiplied by its own growth factor `λ_j` once per step. Whatever the starting balances, the account with the largest factor eventually holds almost all the money. How soon depends not on the factors themselves but on their *ratio*: two accounts with nearly equal factors stay comparable for a long time, while a factor twice as large as the next halves the rival's relative share at every step. Power iteration is this experiment, and `|λ_{n−1}/λ_n|` is the ratio of the two best factors. Normalizing changes nothing in the direction; it only keeps `λ_n^k` inside the exponent range of a double ([§1.1.1](01-floating-point.md#111-representing-real-numbers)). The assumption `c_n ≠ 0` (an empty account never grows) is harmless in floating point, where rounding seeds a tiny component along `v_n`. The same mechanism returns in [§8.2.2](08-lorenz.md#822-benettins-renormalization): Benettin's rescaled separation vector is power iteration on the linearized Lorenz flow, and the Gram–Schmidt step of [§8.3.2](08-lorenz.md#832-gramschmidt-and-the-qr-method) extracts more than one direction.

**Example 2.13** (power iteration on tridiag(-1, 2, -1), n = 10). From a seeded random start, the error `|R(v) − λ₁₀|` and its ratio at step 60:

```text
--- Example 2.13: power iteration on tridiag(-1, 2, -1), n = 10
eigenvalue error at steps 0, 20, 40, 60: 2.00e+00 8.07e-02 9.26e-03 7.96e-04
power iteration: error ratio per step 0.883304, theory (lam9/lam10)^2 = 0.882957
```

The rate matches `(λ₉/λ₁₀)²` to three digits. It is poor: `0.054` digits per step, about 300 steps for full precision, because the flat top of the spectrum makes `λ₁₀` badly separated in ratio.

#### The Rayleigh Quotient Is Stationary

Write `v = v_n + e` with `e ⊥ v_n`. Since `v_nᵀAe = λ_n v_nᵀe = 0`, we have `vᵀAv = λ_n + eᵀAe` and `vᵀv = 1 + eᵀe`, so

    R(v) − λ_n = eᵀ(A − λ_n I)e / ‖v‖².

The eigenvalue error is **quadratic** in the vector error. Equivalently, `∇R = 2(Av − R(v)v)/vᵀv` vanishes at eigenvectors: `R` is stationary there. For `v = cos φ v_n + sin φ v_{n−1}`, exactly `R = λ_n − (λ_n − λ_{n−1}) sin²φ`.

The picture is a hilltop: near the summit of a rounded hill, a sideways step of length `d` lowers one's height by an amount proportional to `d²`, because the ground is level at the top. `R` is a landscape over directions, the eigenvectors are its summits, valleys and saddles, and an angle error `φ` costs about `φ²` times the gap. Symmetry enters through the cross term: `v_nᵀAe` vanished because `v_n` is also a *left* eigenvector. For nonsymmetric `A` the error is linear in `e`, as Section 2.3.3 will use.

**Example 2.14** (the eigenvalue error is the square of the vector error). From the same run, the angle `φ` to the exact `v₁₀`:

```text
--- Example 2.14: the eigenvalue error is the square of the vector error
step 60: sin(angle to v_10) = 5.802e-02   eigenvalue error = 7.960e-04
vector error ratio per step 0.939843, theory lam9/lam10 = 0.939658
eigenvalue error / sin^2(angle) = 0.23648, theory lam10 - lam9 = 0.23648
```

The vector converges with factor 0.9397, the eigenvalue with its square, and the error equals `(λ₁₀ − λ₉)sin²φ`. With the vector still 6 % off in angle, the eigenvalue already has three digits. The same stationarity makes variational energies accurate from mediocre wavefunctions in [Chapter 11](11-quantum-stationary.md).

#### Inverse Iteration and Shifts

Power iteration can only find the eigenvalue of largest magnitude, and Example 2.13 showed that even that may take hundreds of steps. Both limitations are removed by applying power iteration to a different matrix with the same eigenvectors.

`(A − σI)⁻¹` has the same eigenvectors and eigenvalues `1/(λ_j − σ)`, dominated by the `λ_J` **closest to the shift** `σ`. Power iteration on it, **inverse iteration**, converges to `v_J` with vector factor `|λ_J − σ|/|λ_K − σ|` (`λ_K` the second closest) and eigenvalue factor its square; a good shift makes it as small as we like. We never form the inverse: factor `A − σI = LU` once and do two `O(n²)` triangular solves per step.

The shift is the dial of a radio: the station nearest the dial comes through loudest, the more so the closer the dial. Inversion turns "nearest to `σ`" into "largest", the only thing power iteration can find, and factoring once to solve many times is the use of `A = LU` promised in Section 2.1.1. The three iterations of this sub chapter compare as follows (`λ_J` the target, `λ_K` the next closest to the shift):

| | power | inverse, fixed `σ` | Rayleigh quotient (2.3.3) |
|---|---|---|---|
| matrix applied | `A` | `(A − σI)⁻¹` | `(A − σ_k I)⁻¹`, new `σ_k` each step |
| finds | `λ` largest in magnitude | `λ` nearest `σ` | some nearby `λ` |
| cost per step | one product, `O(n²)` | two triangular solves, `O(n²)` | a new LU, `O(n³)` |
| eigenvalue error factor | `(λ_{n−1}/λ_n)²` | `((λ_J − σ)/(λ_K − σ))²` | shrinks every step (cubic) |

**Example 2.15** (inverse iteration for the smallest eigenvalue). With `σ = 0`, the predicted eigenvalue factor is `(λ₁/λ₂)² = 0.0651`:

```text
--- Example 2.15: inverse iteration for the smallest eigenvalue
eigenvalue error at steps 0..4: 1.6e+00 2.1e-02 1.9e-04 3.4e-06 1.1e-07
inverse iteration: error ratio per step 0.06506, theory (lam1/lam2)^2 = 0.06511
```

Each step gains more than a digit. Early ratios beat 0.065 because the faster-decaying components (`v₃`, `v₄`, …) dominate the early error; by step 9 only `v₂` remains and the rate matches theory.

#### Exercises

**Exercise 2.14.** For tridiag(−1, 2, −1) with `n = 100`, compute the power-iteration eigenvalue rate and the steps needed to reduce the error by `10⁻¹⁰`. How does the count scale with `n`?

<details><summary>Answer</summary>

`(λ₉₉/λ₁₀₀)² = 0.998549`, so `ln(10⁻¹⁰)/ln 0.998549 ≈ 15863` steps. With `x = π/(2(n+1))`, `λ_n − λ_{n−1} = 4(cos²x − cos²2x) ≈ 3π²/(n+1)²`, so the rate is `1 − 3π²/(2(n+1)²)` and the count grows like `n²`. Power iteration is hopeless for discretized differential operators.

</details>

**Exercise 2.15.** Run inverse iteration on the `n = 10` model problem with `σ = 1.8`. Which eigenvalue does it find, and at what asymptotic rate?

<details><summary>Answer</summary>

`λ₅ = 1.7154` (distance 0.0846); next is `λ₆ = 2.2846` (0.4846). Vector factor 0.1746, eigenvalue factor `0.1746² = 0.0305`. Experimentally the apparent rate wanders for a while: `λ₄ = 1.1692` gives a factor 0.134, and the `v₄` and `v₆` contributions to `R(v) − λ₅` have opposite signs and partly cancel.

</details>

**Exercise 2.16.** Show that for any symmetric `A` the Rayleigh quotient lies in `[λ_min, λ_max]`, so power iteration on a positive-definite matrix always *underestimates* `λ_max`.

<details><summary>Answer</summary>

`R(v) = Σc_j²λ_j/Σc_j²` is a weighted average of the eigenvalues with nonnegative weights. Equivalently, `eᵀ(A − λ_n I)e ≤ 0` in the formula above.

</details>

### 2.3.3 Rayleigh-Quotient Iteration

Using the current Rayleigh quotient as the shift gives a method that accelerates as it converges.

#### Updating the Shift

**Rayleigh-quotient iteration** (RQI) repeats: `σ_k = R(v_k)`; solve `(A − σ_k I)w = v_k`; `v_{k+1} = w/‖w‖`. As `σ_k` approaches an eigenvalue, `A − σ_k I` becomes nearly singular, which is the point: `w` is then huge and almost exactly along the eigenvector (Exercise 2.17). Each step needs a new factorization. Convergence is measured by the residual `‖Av − σv‖`, zero exactly at an eigenpair.

At first sight RQI does what Section 2.2 warned against: it solves systems whose condition number grows without bound. But the error of an ill-conditioned solve is amplified along the direction `A − σ_k I` stretches least, which is the eigenvector we want. The solve gets the *size* of `w` wrong and its *direction* right, and normalization discards the size. Compared with inverse iteration, RQI pays a new factorization per step for a rate that improves every step; for a tridiagonal matrix that factorization costs only `O(n)`.

**Example 2.16** (Rayleigh-quotient iteration). From `v_j = 1 + 0.3 sin(3j)`, normalized:

```text
--- Example 2.16: Rayleigh-quotient iteration
Rayleigh-quotient iteration residuals |Av - sigma v|: 8.2e-01 1.9e-01 1.6e-02 1.2e-05 6.2e-15
shifts sigma_k: 0.3666902905 0.1314838581 0.0814426307 0.0810140530 0.0810140528
converged to lambda_1 = 4 sin^2(1 pi/22) = 0.0810140528
start vector: overlap with v_1 = 0.9110
```

Four solves take the residual from 0.8 to roundoff. Note where RQI went: the first shift 0.37 is closer to `λ₂ = 0.317` than to `λ₁`, yet the smooth start vector is dominated by `v₁` (overlap 0.91), and by the second step the shift sits next to `λ₁`. RQI converges to *some* eigenpair, and which one is hard to predict; to target an eigenvalue, do a few fixed-shift inverse steps first.

#### Why the Convergence Is Cubic

Let `v_k = v_J + e_k`, `e_k ⊥ v_J`, `δ = ‖e_k‖`. By stationarity `|σ_k − λ_J| = O(δ²)`. One inverse step multiplies the component along each other `v_j` by `|λ_J − σ_k|/|λ_j − σ_k| = O(δ²)/gap`, so

    ‖e_{k+1}‖ ≤ C ‖e_k‖³.

Correct digits roughly **triple** per step. For nonsymmetric `A`, `R` is not stationary, the shift error is `O(δ)`, and convergence is only quadratic: symmetry buys an order.

In words: one power of `δ` comes from the vector itself and two from the shift, which stationarity makes accurate to twice the vector's digits. Newton's method for a scalar equation, by comparison, squares its error and doubles its digits per step.

**Example 2.17** (measuring the order of convergence). If `r_{k+1} ≈ C r_k^p`, then `r_{k+1}/r_k³` tends to a constant for `p = 3`, and `log r_{k+1}/log r_k → p`:

```text
--- Example 2.17: measuring the order of convergence
  k   r_k        r_{k+1}/r_k^3   log r_{k+1} / log r_k
  0   8.24e-01      0.335         8.663
  1   1.88e-01      2.427         2.470
  2   1.61e-02      2.816         2.749
  3   1.17e-05      3.847         2.881
```

After the first step `r_{k+1}/r_k³` stays between 2.4 and 3.8, and the exponent ratio climbs towards 3. The residual exponents go −2, −5, −15. The last value, `6.2×10⁻¹⁵`, is the roundoff floor `≈ ε‖A‖`; another step would not give `10⁻⁴⁵`.

#### Exercises

**Exercise 2.17.** In RQI `A − σ_k I` is nearly singular. Show that the error of a backward-stable solve does not spoil the direction of `w`.

<details><summary>Answer</summary>

The computed `ŵ` solves `(A − σ_k I + E)ŵ = v_k` with `‖E‖ = O(ε‖A‖)`: exact inverse iteration on `A + E`. By the perturbation theory of symmetric matrices, its eigenvectors differ from those of `A` by `O(‖E‖/gap)`, so `ŵ` points along `v_J` to that accuracy. Normalization removes the large norm; only the direction matters.

</details>

**Exercise 2.18.** If `e_{k+1} = e_k³` and `e_0 = 0.1`, how many steps reach `10⁻¹⁵`? And for `e_{k+1} = e_k²`?

<details><summary>Answer</summary>

Cubic: `10⁻¹ → 10⁻³ → 10⁻⁹ → 10⁻²⁷`, three steps. Quadratic: `10⁻¹ → 10⁻² → 10⁻⁴ → 10⁻⁸ → 10⁻¹⁶`, four. Once in the asymptotic regime the orders differ by one step; most of the work is getting there.

</details>

## 2.4 Jacobi Rotations and Sturm Sequences

Two methods that find all eigenvalues: the cyclic Jacobi method, the course's `jacobi_eigenvalues`, which diagonalizes a dense symmetric matrix by plane rotations; and Sturm-sequence bisection, which finds any eigenvalue of a symmetric tridiagonal matrix by counting, a count that [Chapter 11](11-quantum-stationary.md) knows as the node theorem.

### 2.4.1 The Jacobi Method

Jacobi (1846) devised the method for the secular equations of celestial mechanics. The idea is direct: apply orthogonal similarity transformations that each kill one off-diagonal pair, and repeat.

Compare it with elimination. Both zero out entries one at a time, but elimination uses row operations with arbitrary multipliers, which change the eigenvalues and can amplify errors through the growth factor. Jacobi uses rotations, which preserve the eigenvalues (they are similarity transformations, `A → JᵀAJ` with `Jᵀ = J⁻¹`) and lengths (`κ₂(J) = 1`, Exercise 2.9), so no growth factor can arise. The price is that a rotation, unlike an elimination step, cannot make a zero stay zero: the iteration never finishes, it only converges.

#### One Plane Rotation

A **plane rotation** `J(p, q, φ)` is the identity except for the block `[c s; −s c]` in rows and columns `p, q`, with `c = cos φ`, `s = sin φ`. It is orthogonal, so `A' = JᵀAJ` has the same eigenvalues and the same Frobenius norm. Only rows and columns `p, q` change, and

    a'_pq = (c² − s²) a_pq + cs (a_pp − a_qq).

Setting this to zero and dividing by `c²a_pq` gives `t² + 2θt − 1 = 0` for `t = tan φ`, with `θ = (a_qq − a_pp)/(2a_pq)`. The roots have product −1. The course takes the smaller, written without cancellation, `t = sgn(θ)/(|θ| + √(θ² + 1))`, so `|φ| ≤ π/4`, the gentlest rotation that does the job:

```c
double theta = (A[q * n + q] - A[p * n + p]) / (2 * apq);
double t = (theta >= 0 ? 1.0 : -1.0) /
           (fabs(theta) + sqrt(theta * theta + 1.0));
double c = 1.0 / sqrt(t * t + 1.0);
double s = t * c;
```

(The naive `−θ + √(θ² + 1)` cancels catastrophically for large `θ`.) This is the quadratic-formula trap of Exercise 1.7 in [§1.2.2](01-floating-point.md#122-condition-numbers-and-stable-rewriting), and the cure is the same: compute the root without subtraction, here by multiplying numerator and denominator by `θ + √(θ² + 1)`, the step that Vieta's product rule performed there.

For a 2 × 2 positive-definite `[a b; b d]`, the level curves of `a x² + 2b xy + d y²` are ellipses with axes along the eigenvectors, and `b` measures their tilt. The rotation turns the coordinate axes onto the ellipse's axes. In `n` dimensions it does so in one plane only, and the next rotation, in another plane, tilts the first slightly again. Now follow the Frobenius norm. Let `off(A)² = Σ_{i≠j} a_ij²`. The `p, q` block is transformed orthogonally, so `a'_pp² + a'_qq² = a_pp² + a_qq² + 2a_pq²`, and the other diagonal entries are untouched. Hence

    off(A')² = off(A)² − 2a_pq².

Each rotation moves exactly `2a_pq²` onto the diagonal.

The Frobenius norm is a conserved quantity that rotations only redistribute. Picture `a_ij²` grains of sand on each entry. A rotation sweeps the grains of the pair `(p, q)` onto the diagonal and shuffles, without changing their total, those of the other entries in rows and columns `p`, `q`. The diagonal's share only grows, so `off(A)` decreases at every rotation.

**Example 2.18** (one Jacobi rotation). A seeded random symmetric 8 × 8 matrix (entries uniform in [−1, 1]); one rotation on its largest off-diagonal entry:

```text
--- Example 2.18: one Jacobi rotation
largest off-diagonal entry a_25 = -0.967216
off(A)^2 before 22.321919, after 20.450907, drop 1.871012 = 2 a_pq^2 = 1.871012
Frobenius norm before 4.912039821782023, after 4.912039821782023
new a_pq = 1.1e-16
```

The drop is `2a_pq²` and the Frobenius norm is unchanged to sixteen digits. Other entries of rows 2 and 5 have changed, though, and some zeros may have filled in, so later rotations undo part of this one's work. Hence sweeps.

#### Cyclic Sweeps and Quadratic Convergence

**Cyclic Jacobi** rotates every pair `p < q` in row order, a **sweep** of `n(n−1)/2` rotations, until `off(A)` is negligible; the diagonal then holds the eigenvalues. Convergence is guaranteed, and once the off-diagonal entries are small compared with the eigenvalue gaps it is **quadratic** (Henrici 1958; Schönhage 1964): `off_{k+1} ≤ C·off_k²/δ`, with `δ` the minimum gap. (Off-diagonal entries `O(η)` give rotation angles `O(η/δ)` and fill-in `O(η²/δ)`.) The program's `jacobi_eig` is `main.c`'s routine with a history of `off(A)` and optional eigenvectors; it stops when `off(A) ≤ 10⁻¹⁵ max|a_ij|`, a relative test, while `main.c` uses an absolute `10⁻²²` on the off-diagonal sum of squares, adequate for its matrices.

**Example 2.19** (cyclic Jacobi converges quadratically). The same matrix:

```text
--- Example 2.19: cyclic Jacobi converges quadratically
Jacobi on a random 8x8 symmetric matrix, off(A) per sweep:
  4.7e+00 1.8e+00 5.2e-01 3.0e-02 2.6e-05 2.8e-11 4.5e-16
sweeps 6, rotations 168 (= sweeps x n(n-1)/2 = 168)
ratios off_{k+1}/off_k^2: 0.11 0.03 0.04
```

The first sweeps make modest progress; then the exponents go −2 → −5 → −11 → −16, roughly doubling, until roundoff stops it. The ratios `off_{k+1}/off_k²` stay bounded.

Early on, the off-diagonal entries are as large as the gaps, the angles are large, and each rotation spoils much of its predecessors' work, like the first passes at tidying a very untidy room. Once they are small compared with the gaps, the fill-in is of second order and each sweep squares the remaining disorder. RQI showed the same pattern in Example 2.17; Jacobi converges on all eigenvalues at once, quadratically, RQI on one, cubically.

#### Eigenvectors, Invariants and Cost

Accumulating `V = J₁J₂⋯` gives the eigenvectors as columns, since `VᵀAV = Λ` means `AV = VΛ`. The trace and the Frobenius norm are invariant, so `Σλ_i = Σa_ii` and `Σλ_i² = ‖A‖_F²` are free checks.

**Example 2.20** (eigenvectors and invariants).

```text
--- Example 2.20: eigenvectors and invariants
eigenvalues: -2.5254 -1.8349 -1.0230 -0.1624 0.0591 0.8718 1.9499 2.9573
max |V^T V - I| = 1.6e-15   max |A V - V Lambda| = 2.7e-15
trace 0.292296273284   sum of eigenvalues 0.292296273284
|A|_F^2 24.128135210772   sum of squares 24.128135210772
```

Orthogonality, residual and both invariants hold to roundoff.

Jacobi is not fast: a rotation costs `O(n)`, a sweep `O(n³)` (about `3n³` flops exploiting symmetry, double with eigenvectors), and 5–10 sweeps are needed, an order of magnitude more than the production route: Householder reduction to tridiagonal form (`(4/3)n³` flops), then QR, divide-and-conquer or MRRR on the tridiagonal matrix (LAPACK's `dsyev`, `dsyevd`, `dsyevr`). Jacobi survives because its rotations on disjoint pairs parallelize trivially and because, as Demmel and Veselić (1992) showed, it computes even tiny eigenvalues of *graded* matrices to high relative accuracy, where tridiagonalization does not.

For this course's matrices, from the five-mass chain to the hundred-point particle in a box, the cost is irrelevant and Jacobi's simplicity wins: a few dozen lines, no special cases, two free invariant checks. [§4.4.3](04-normal-modes.md#443-what-it-costs-jacobi-versus-fourier) counts its work and shows how symmetry replaces it when the eigenvectors are known in advance, as the sines of Section 2.3.1 are.

#### Exercises

**Exercise 2.19.** *Classical* Jacobi always rotates the largest `|a_pq|`. Prove `off(A') ≤ (1 − 2/(n(n−1)))^{1/2} off(A)` per rotation and evaluate the bound for `n = 8`.

<details><summary>Answer</summary>

With `N = n(n−1)/2` pairs, `off(A)² = 2Σ_{p<q}a_pq² ≤ 2N max a_pq²`, so `2a_pq² ≥ off(A)²·2/(n(n−1))` and `off(A')² ≤ (1 − 2/(n(n−1)))off(A)²`. For `n = 8`: `√(27/28) = 0.98198` per rotation, `(27/28)^{14} = 0.6010` per 28 rotations, far slower than observed, because the bound ignores the asymptotic quadratic convergence.

</details>

**Exercise 2.20.** (Numerical experiment.) Add eigenvectors to `jacobi_eigenvalues` in `main.c`, apply it to [Chapter 4](04-normal-modes.md)'s chain of `N = 5` masses, and check that mode `k` is proportional to `sin(jkπ/6)`.

<details><summary>Answer</summary>

Start from `V = I`; after each rotation update columns `p, q` of `V` as the code updates those of `A`, then permute columns while sorting. Normalize the sines by `√3` and fix signs; agreement is near `10⁻¹⁵`. Mode `k` has `k − 1` nodes: the lowest moves all masses together, the highest alternates.

</details>

### 2.4.2 Sturm Sequences and Bisection

For a symmetric tridiagonal `T` (diagonal `d_i`, off-diagonal `e_i`) the number of eigenvalues below any `x` can be counted exactly in `O(n)` operations. Counting plus bisection finds any eigenvalue we like.

Counting is easier than locating. A census can say how many people are shorter than a mark on a doorframe without measuring anyone: ask "taller or shorter?" and tally. One pass of elimination is that census for eigenvalues, and unlike the iterations above it depends on nothing but signs.

#### Sylvester's Law of Inertia and the LDLᵀ Pivots

Factor `T − xI = LDLᵀ`, `L` unit lower bidiagonal. This is elimination without pivoting, and the pivots `D = diag(q_i)` obey

    q_1 = d_1 − x,   q_i = d_i − x − e_{i−1}²/q_{i−1}.

**Sylvester's law of inertia**: congruent matrices `M` and `SMSᵀ` (`S` nonsingular) have the same numbers of positive, negative and zero eigenvalues. `T − xI` is congruent to `D`, whose eigenvalues are the pivots, and its own eigenvalues are `λ_i − x`. So the number of negative `q_i` is the number of eigenvalues below `x`.

Why does congruence preserve signs? The number of negative eigenvalues of `M` is the dimension of the largest subspace on which `Q(y) = yᵀMy` is negative, and `y = Sᵀz` turns `Q` into `zᵀ(SMSᵀ)z`, the same form in new coordinates. A nonsingular change of coordinates can shear those subspaces but not change their dimension. Similarity preserves eigenvalues; congruence only their signs, which is all we need. Here `S = L⁻¹`, so `D = L⁻¹(T − xI)L⁻ᵀ`, and elimination is the change of coordinates. Since `q_i = p_i/p_{i−1}`, with `p_i` the leading principal minors of `T − xI`, it is also the number of sign changes in `1, p_1(x), …, p_n(x)`, the classical **Sturm sequence**.

```c
static int sturm_count(const double *d, const double *e, int n, double x)
{
    int cnt = 0;
    double q = d[0] - x;
    if (q < 0) cnt++;
    for (int i = 1; i < n; i++) {
        if (q == 0) q = 1e-300;
        q = d[i] - x - e[i - 1] * e[i - 1] / q;
        if (q < 0) cnt++;
    }
    return cnt;
}
```

The guard against an exact zero pivot amounts to a negligible shift of `x` (Exercise 2.21). Elimination without pivoting is safe here: only the pivots' *signs* are used, and by Kahan's analysis the computed count is exact for a matrix within a few roundoffs of `T` (see Demmel (1997)).

**Example 2.21** (a Sturm count by hand, n = 3). For tridiag(−1, 2, −1), `n = 3` (eigenvalues 0.586, 2, 3.414): at `x = 1.5`, `q = 0.5`, `0.5 − 1/0.5 = −1.5`, `0.5 − 1/(−1.5) = 1.1667`; at `x = 2.5`, `q = −0.5`, `−0.5 − 1/(−0.5) = 1.5`, `−0.5 − 1/1.5 = −1.1667`.

```text
--- Example 2.21: a Sturm count by hand, n = 3
x = 1.5: pivots 0.5000 -1.5000 1.1667  -> 1 negative
x = 2.5: pivots -0.5000 1.5000 -1.1667  -> 2 negative
```

One eigenvalue below 1.5, two below 2.5. (At `x = 1` or 3, eigenvalues of the leading 2 × 2 block, an exact zero pivot would appear.)

#### Bisection

If `count(a) ≤ k < count(b)`, the `(k+1)`-th eigenvalue is in `[a, b)`. Count at the midpoint, keep the bracketing half, repeat: `⌈log₂(W/w)⌉` steps of `O(n)` each reduce width `W` to `w`. A starting interval comes from **Gershgorin's theorem**: each eigenvalue lies within `Σ_{j≠i}|a_ij|` of some `a_ii`, which for the model problem gives [0, 4]. Bisection is slow but cannot fail, and finds each eigenvalue independently.

Bisection is the game of "higher or lower": each count is one yes-or-no question, and each answer halves the interval, adding one correct binary digit to the eigenvalue. A double has a 53-bit significand ([§1.1.1](01-floating-point.md#111-representing-real-numbers)), so for eigenvalues of order 1 about fifty questions exhaust the precision the format can hold, whatever the matrix. Compare power iteration, whose step count depended on an eigenvalue ratio and was hopeless for the top of the model spectrum (Exercise 2.14): bisection's linear rate of one bit per step is fixed and modest, but it is the same for every eigenvalue, close neighbours included.

**Example 2.22** (bisection for all ten eigenvalues). The model problem with `n = 10`, from [0, 4] to width `10⁻¹⁵·max(1, |hi|)`:

```text
--- Example 2.22: bisection for all ten eigenvalues
Sturm bisection, all 10 eigenvalues: max error 8.9e-16
bisection steps per eigenvalue: 52   log2(4/1e-15) = 51.8
```

All ten agree with `4 sin²(kπ/22)` to `8.9×10⁻¹⁶`, in 52 halvings each, as `log₂(4/10⁻¹⁵) = 51.8` predicts. Production codes bracket by counting, then switch to a faster iteration. The two families complement each other: counting is safe and slow, RQI fast but unpredictable in its target (Example 2.16). A few bisection steps isolate one eigenvalue in an interval that contains no other, and a fast iteration started inside it can no longer wander off.

#### The Count Is the Node Theorem

The discretized `H = −(1/2)d²/dx² + V(x)` is tridiagonal with `d_i = 1/h² + V(x_i)` and `e_i = −1/(2h²)`. Instead of eliminating, solve `(H − E)ψ = 0` as an initial-value problem from the left wall, `ψ_0 = 0`, `ψ_1 = 1`:

    e_i ψ_{i+1} = −(d_i − E)ψ_i − e_{i−1}ψ_{i−1}.

This is the shooting method of [Chapter 11](11-quantum-stationary.md). With `e_i = −c < 0`, induction gives `ψ_{i+1} = p_i(E)/c^i`: the shooting solution *is* the Sturm sequence, up to positive factors. So the number of nodes of `ψ_E` equals the number of eigenvalues below `E`. This is the Sturm–Liouville oscillation theorem, exact on the lattice: the `k`-th eigenfunction has `k − 1` nodes, and `ψ_E` at the right wall, `p_n(E)/c^n`, vanishes exactly at the eigenvalues.

**Example 2.23** (Sturm count = number of nodes). The particle in a box of [Chapter 11](11-quantum-stationary.md), `n = 100` points on [0, 1], `V = 0`. Negative pivots, nodes of the shooting solution, and continuum levels below `E` (in the header `n` is the quantum number):

```text
--- Example 2.23: Sturm count = number of nodes
particle in a box, n = 100 grid points:
     E    negative pivots   nodes of psi_E   levels n^2 pi^2/2 below E
      3         0                 0                 0
     30         2                 2                 2
     60         3                 3                 3
    150         5                 5                 5
```

The three counts agree; the energies fall between the levels 4.93, 19.7, 44.4, 78.9 and 123.4. Quantization, in this view, is the node count jumping by one each time `E` crosses a level, exactly when the solution at the right wall changes sign.

Elimination records pivots row by row; shooting records the solution point by point; both march from the left wall to the right. Each pivot is, up to a positive factor, the ratio of two successive shooting values, so a negative pivot is a sign change, a node: the algebraist's inertia and the physicist's node count are one fact. [§11.4.2](11-quantum-stationary.md#1142-the-node-theorem-and-sturm-counting) uses it to find quantum levels by bisection on the node count, without ever forming a matrix.

Looking back, one question organizes the chapter: what happens to each eigen-direction? The condition number is a ratio of stretchings, the iterations converge at ratios of eigenvalues, Jacobi rotates towards the eigenbasis, and the Sturm count tallies eigenvalues below a line. [§3.2.1](03-ode-integrators.md#321-the-amplification-factor) asks the same question of one integrator step, and the answer decides stability.

#### Exercises

**Exercise 2.21.** Show that replacing an exact zero pivot `q_{i−1}` by `10⁻³⁰⁰` gives the count at a negligibly shifted `x`.

<details><summary>Answer</summary>

Each `q_i` is a decreasing function of `x` between its poles (by induction, `dq_i/dx = −1 + (e_{i−1}²/q_{i−1}²)dq_{i−1}/dx < 0`). A tiny positive `q_{i−1}` is therefore its value at `x − η` for a tiny `η`. The count is piecewise constant and changes only at eigenvalues, so unless `x` is itself an eigenvalue it is unchanged.

</details>

**Exercise 2.22.** Use the Sturm count to find how many levels of [Chapter 11](11-quantum-stationary.md)'s box Hamiltonian (`n = 100`, `h = 1/101`) lie below `E = 100`, without computing any. Confirm with `E_k = (2/h²) sin²(kπh/2)`.

<details><summary>Answer</summary>

Four negative pivots. The lattice levels are `E_4 = 78.855` and `E_5 = 123.122` (continuum `8π² = 78.96` and `12.5π² = 123.37`), so `k = 1, …, 4` lie below 100.

</details>

**Exercise 2.23.** How many halvings reduce [0, 4] to width `10⁻¹⁵`? Why is asking for `10⁻²⁰` pointless?

<details><summary>Answer</summary>

`⌈log₂(4/10⁻¹⁵)⌉ = 52`. Doubles near 2 are `4.4×10⁻¹⁶` apart, so once the bracket is a few ulps wide the midpoint equals an endpoint and bisection stalls; the attainable accuracy is about `ε·max|λ|`. A `10⁻²⁰` tolerance would never be met, and only the iteration cap would stop the loop.

</details>

## Further reading

- J. H. Wilkinson, *Error analysis of direct methods of matrix inversion*, Journal of the ACM, 1961.
- J. H. Wilkinson, *The Algebraic Eigenvalue Problem*, Clarendon Press, 1965.
- J. L. Rigal and J. Gaches, *On the compatibility of a given solution with the data of a linear system*, Journal of the ACM, 1967.
- N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM, 2002.
- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press, 2013.
- L. N. Trefethen and D. Bau, *Numerical Linear Algebra*, SIAM, 1997.
- J. W. Demmel, *Applied Numerical Linear Algebra*, SIAM, 1997.
- B. N. Parlett, *The Symmetric Eigenvalue Problem*, Prentice-Hall, 1980 (SIAM reprint 1998).
- C. G. J. Jacobi, *Über ein leichtes Verfahren, die in der Theorie der Säcularstörungen vorkommenden Gleichungen numerisch aufzulösen*, Journal für die reine und angewandte Mathematik, 1846.
- P. Henrici, *On the speed of convergence of cyclic and quasicyclic Jacobi methods for computing eigenvalues of Hermitian matrices*, Journal of the Society for Industrial and Applied Mathematics, 1958.
- A. Schönhage, *Zur quadratischen Konvergenz des Jacobi-Verfahrens*, Numerische Mathematik, 1964.
- J. Demmel and K. Veselić, *Jacobi's method is more accurate than QR*, SIAM Journal on Matrix Analysis and Applications, 1992.
