## 3.2 Computing the Coefficients

Building tables by hand is instructive for `1 ⊗ ½` and tedious for `3/2 ⊗ 2`, whose table has 400 entries. This sub chapter gives two independent ways to compute any coefficient: a numerical construction that mirrors the hand method, and Racah's closed formula. Agreement between the two, over thousands of coefficients, is the strongest check that both the convention and the code are right. The sub chapter ends with the 3j symbol, a repackaging of the coefficients that makes their symmetries visible.

### 3.2.1 The Algorithm in `coupled_basis`

The hand method had two steps: find the top state of each multiplet, then lower. The module automates both, replacing "orthogonal to everything found so far" by a small eigenvalue problem.

#### Diagonalize J² Where Each J Appears Once

The top state of the multiplet `J` has `M = J`. In the subspace of product states with `M = J`, every multiplet with `J′ ≥ J` has exactly one member, so `J²` restricted to that subspace has the eigenvalues `J′(J′ + 1)` for `J′ = J, J + 1, …, j₁ + j₂`, each **once**. The smallest of them, `J(J + 1)`, is non-degenerate, so its eigenvector is unique up to sign, and it is the top state we want. No explicit orthogonalization is needed; the eigensolver does it. The heart of `_coupled_basis_cached` in `aqm.py` reads:

```python
while big_j >= abs(j1 - j2) - 1e-9:
    idx = np.flatnonzero(np.abs(mtot - big_j) < 1e-9)        # product states with M = J
    w, v = linalg.eigh(j2op[np.ix_(idx, idx)])                # J^2 in that subspace
    k = np.argmin(np.abs(w - big_j * (big_j + 1)))            # the eigenvalue J(J+1)
    top = np.zeros(d1 * d2, dtype=complex)
    top[idx] = v[:, k]
    lead = idx[np.argmax(m1[idx])]                            # the component with the largest m1
    top *= np.conj(top[lead]) / abs(top[lead])                # Condon-Shortley sign
    state, m = top, big_j
    while m >= -big_j - 1e-9:                                 # lower through the multiplet
        cols.append(state); labels.append((big_j, m))
        if m - 1 >= -big_j - 1e-9:
            state = jminus @ state / np.sqrt(big_j * (big_j + 1) - m * (m - 1))
        m -= 1
    big_j -= 1
```

The result is cached by `lru_cache`, so `clebsch_gordan` can look up single entries cheaply after the first call for a given `(j₁, j₂)`.

**Example 3.9** (The top-M subspaces of 3/2 ⊗ 2). For each `J`, the program forms the `M = J` subspace and lists the eigenvalues of `J²` there:

```text
--- Example 3.9: The top-M subspaces of 3/2 x 2
M = 7/2: subspace dimension 1, J^2 eigenvalues 15.7500; picked J(J+1) = 15.7500
M = 5/2: subspace dimension 2, J^2 eigenvalues 8.7500, 15.7500; picked J(J+1) = 8.7500
M = 3/2: subspace dimension 3, J^2 eigenvalues 3.7500, 8.7500, 15.7500; picked J(J+1) = 3.7500
M = 1/2: subspace dimension 4, J^2 eigenvalues 0.7500, 3.7500, 8.7500, 15.7500; picked J(J+1) = 0.7500
```

The subspace dimension grows by one at each step, the staircase of Example 3.3, and each new eigenvalue is the new multiplet. Neighbouring eigenvalues differ by `(J + 1)(J + 2) − J(J + 1) = 2(J + 1) ≥ 2`, so the selection by `argmin` can never confuse two of them. The largest problem solved is `4 × 4`, rather than the full `20 × 20` space, where every eigenvalue would be degenerate.

#### Lowering, Normalizing and Fixing the Sign

After the top state, each column comes from the previous one by `J₋|J M⟩/√(J(J + 1) − M(M − 1))`. Two properties are worth checking for every table: the columns are eigenvectors of `J²` and `J_z` with the labelled eigenvalues, and `J₋` connects consecutive columns with exactly the Condon–Shortley coefficient. The sign convention says that the top state's component along the largest `m₁` is positive. It has a striking consequence for the whole top state. Applying `J₊ = J₁₊ + J₂₊` to `|J J⟩ = Σ c_{m₁}|m₁⟩|J − m₁⟩` must give zero; collecting the coefficient of `|μ⟩|J + 1 − μ⟩` gives the two-term recursion

    c_{μ−1} a(j₁, μ − 1) + c_μ a(j₂, J − μ) = 0,      a(j, m) = √(j(j + 1) − m(m + 1)),

so consecutive coefficients have opposite signs, and none can vanish within the allowed range. With the first one positive, the sign of `⟨j₁ m₁; j₂ J−m₁|J J⟩` is `(−1)^{j₁−m₁}`.

**Example 3.10** (Residuals of all sixteen tables). For every pair `j₁, j₂ ∈ {½, 1, 3/2, 2}` the program applies `J²`, `J_z` and `J₋` to the columns of `coupled_basis`:

```text
--- Example 3.10: Residuals of all sixteen tables
j1, j2 in {1/2, 1, 3/2, 2}: max |J^2 C - C J(J+1)| < 1e-12, max |J_z C - C M| < 1e-12
  max |J- |J M> - sqrt(J(J+1) - M(M-1)) |J M-1>| < 1e-12, max |C^T C - I| < 1e-13
```

**Example 3.11** (The sign pattern of the top states). It then tests the alternating-sign prediction on every top state of the sixteen tables, and prints one:

```text
--- Example 3.11: The sign pattern of the top states
<j1 m1; j2 J-m1|J J> over all sixteen tables: 96 coefficients, all nonzero with sign (-1)^(j1-m1): yes
  3/2 x 2, |3/2, 3/2>: m1 = +3/2: +0.447214, m1 = +1/2: -0.632456, m1 = -1/2: +0.632456
```

The residuals are at the level of rounding, so each column is an exact coupled state. The 96 top-state coefficients all alternate as the recursion predicts; in the printed state, `+1/√5, −√(2/5), +√(2/5)`. The alternation is also a picture: the top state of a lower multiplet is the vector most "anti-aligned" with the multiplets above it, and anti-alignment shows up as alternating signs, just as the singlet `(|↑↓⟩ − |↓↑⟩)/√2` is the anti-aligned partner of the triplet.

#### Exercises

**Exercise 3.10.** Why does `coupled_basis` not simply diagonalize `J²` on the whole product space and read off its eigenvectors as the columns?

<details><summary>Answer</summary>

On the whole space each eigenvalue `J(J + 1)` is `(2J + 1)`-fold degenerate. An eigensolver may return any orthonormal basis of a degenerate eigenspace, and in general its vectors are mixtures of different `M`, not eigenvectors of `J_z`. Even if one diagonalized `J² + εJ_z` to break the degeneracy, each column would carry an arbitrary sign, and the relative signs within a multiplet, which the convention fixes through `J₋`, would be lost. Working in the `M = J` subspace, where `J(J + 1)` is non-degenerate, and generating the rest with `J₋` fixes everything except one sign per multiplet, which the Condon–Shortley rule then fixes.

</details>

**Exercise 3.11.** Use the recursion above to construct `|½, ½⟩` of `1 ⊗ ½` without lowering anything, and compare with Example 3.5.

<details><summary>Answer</summary>

Here `J = ½`, and `m₁ = 1, 0` (with `m₂ = −½, +½`). Take `μ = 1`: `c₀ a(1, 0) + c₁ a(½, −½) = 0`, with `a(1, 0) = √2` and `a(½, −½) = 1`. So `c₀/c₁ = −1/√2`. Normalizing with `c₁ > 0`: `c₁ = √(2/3)`, `c₀ = −√(1/3)`, which is Example 3.5's `|½, ½⟩ = √(2/3)|1,↓⟩ − √(1/3)|0,↑⟩`. The program finds the ratio `−0.707107`.

</details>

### 3.2.2 Racah's Closed Form

Closed formulas for every coefficient were found by Wigner and by van der Waerden in the early 1930s; Racah (1942) gave the symmetric form used here. It is the independent check the program uses against the diagonalization.

#### The Formula and How to Read It

For `m₁ + m₂ = M` and `(j₁, j₂, J)` obeying the triangle rule,

    ⟨j₁ m₁; j₂ m₂|J M⟩ = √[ (2J+1) (J+j₁−j₂)! (J−j₁+j₂)! (j₁+j₂−J)! / (j₁+j₂+J+1)! ]
                          × √[ (J+M)! (J−M)! (j₁−m₁)! (j₁+m₁)! (j₂−m₂)! (j₂+m₂)! ]
                          × Σ_k (−1)^k / [ k! (j₁+j₂−J−k)! (j₁−m₁−k)! (j₂+m₂−k)! (J−j₂+m₁+k)! (J−j₁−m₂+k)! ].

The sum runs over all integers `k` for which every factorial argument is non-negative. Three features are worth noticing. Every factorial argument is an integer, even when the `j` and `m` are half-integers, because the triangle rule and `m ≡ j (mod 1)` make each combination whole. The square of the prefactor is a rational number and the sum is rational, so every coefficient is the square root of a rational number with a sign; this is why tables can be printed exactly as `√(2/3)`, `−√(1/6)` and so on. And the alternating sign `(−1)^k` makes the formula numerically delicate for large `j`: terms of size `10²⁰` can cancel to a result of order one, losing all digits in floating point. The diagonalization has no such cancellation, which is one reason the module uses it. For small `j`, with exact factorials, Racah's formula is ideal as an independent check.

**Example 3.12** (Racah's formula by hand). For `⟨1 0; ½ ½|3/2 ½⟩`, `j₁ + j₂ − J = 0`, so only `k = 0` contributes. The first prefactor is `4 · 2! 1! 0!/4! = 1/3`, the second `2! 1! 1! 1! 0! 1! = 2`, so the prefactor squared is `2/3`; the `k = 0` term is `1/(0! 1! 1! 1! 0!) = 1`. For `⟨1 0; 1 0|0 0⟩`, `j₁ + j₂ − J = 2`, but `k = 0` and `k = 2` give negative arguments, leaving `k = 1` with the term `−1/(1! 1! 0! 0! 0! 0!) = −1`. The program does the same with exact fractions:

```text
--- Example 3.12: Racah's formula by hand
<1 0; 1/2 +1/2|3/2 +1/2>: prefactor^2 = 2/3, terms k=0: 1  ->  +0.816497  (module +0.816497)
<1 0; 1 0|0 0>: prefactor^2 = 1/3, terms k=1: -1  ->  -0.577350  (module -0.577350)
```

The minus sign of `⟨1 0; 1 0|0 0⟩` appears here as the `(−1)^k` of the one surviving term. In the hand construction of Exercise 3.4 it appeared as the alternation forced by `J₊|0 0⟩ = 0`. Two very different routes give the same sign, because Racah built the Condon–Shortley convention into his formula.

#### Two Methods, 2916 Coefficients

**Example 3.13** (Two methods, 2916 coefficients). The program builds all sixteen tables with `j₁, j₂ ∈ {½, 1, 3/2, 2}` by diagonalization and compares every entry, zero or not, with Racah's formula:

```text
--- Example 3.13: Two methods, 2916 coefficients
CG matrices for j1, j2 in {1/2, 1, 3/2, 2}: max |C^T C - I| < 1e-13, max deviation from Racah's formula < 1e-13 over 2916 coefficients
  2916 = (2^2 + 3^2 + 4^2 + 5^2)^2 = 2916
```

A table for `j₁ ⊗ j₂` has `[(2j₁ + 1)(2j₂ + 1)]²` entries; summing over the sixteen pairs gives `(4 + 9 + 16 + 25)² = 54² = 2916`. Agreement to `10⁻¹³` everywhere tests three things at once: that the eigenvectors are right, that the normalizations of the lowering steps are right, and that the module's sign rule is the same convention as Racah's. A single wrong sign in any multiplet would show up as a deviation of order one.

#### Closed Forms for j₂ = ½ and for J = 0

Two families of coefficients are needed so often that their closed forms are worth memorizing. Adding a spin one-half to any `j₁` gives `J = j₁ ± ½`, and

    ⟨j₁ M−½; ½ ½|j₁+½ M⟩ = √[(j₁ + M + ½)/(2j₁ + 1)],     ⟨j₁ M+½; ½ −½|j₁+½ M⟩ = √[(j₁ − M + ½)/(2j₁ + 1)],
    ⟨j₁ M−½; ½ ½|j₁−½ M⟩ = −√[(j₁ − M + ½)/(2j₁ + 1)],    ⟨j₁ M+½; ½ −½|j₁−½ M⟩ = √[(j₁ + M + ½)/(2j₁ + 1)].

These are the spin–orbit states `|l ½; j m_j⟩` of every one-electron atom, with `j₁ = l`. Coupling two equal angular momenta to zero gives

    ⟨j m; j −m|0 0⟩ = (−1)^{j−m}/√(2j + 1),

an equal-weight superposition with alternating signs, of which the singlet and Exercise 3.4's state are the cases `j = ½` and `j = 1`.

**Example 3.14** (Closed forms for j₂ = ½ and for J = 0). The program checks the first family for `j₁ = ½, 1, …, 4` and the second for `j = 0, ½, …, 4`, and prints two coefficients of a `d` electron:

```text
--- Example 3.14: Closed forms for j2 = 1/2 and for J = 0
j2 = 1/2, j1 = 1/2 ... 4: 160 coefficients, max deviation from sqrt((j1 +- M + 1/2)/(2j1 + 1)) < 1e-13
J = 0, j = 0 ... 4: 45 coefficients, max deviation from (-1)^(j-m)/sqrt(2j + 1) < 1e-13
  d electron: <2 0; 1/2 1/2|5/2 1/2> = 0.774597 = sqrt(3/5), <2 1; 1/2 -1/2|5/2 1/2> = 0.632456 = sqrt(2/5)
```

The `j₂ = ½` formulas have a simple reading. In `|j₁ + ½, M⟩` the weight of spin up is `(j₁ + M + ½)/(2j₁ + 1)`, which grows linearly with `M` from `0` at the bottom, `M = −(j₁ + ½)`, to `1` at the top: the more the total points up, the more the spin does. In the `J = 0` state each `m` has the same weight `1/(2j + 1)`. A state of zero total angular momentum has no preferred direction, so it cannot favour any `m` of its parts.

#### Exercises

**Exercise 3.12.** Evaluate `⟨½ ½; ½ −½|1 0⟩` from Racah's formula by hand.

<details><summary>Answer</summary>

`J = 1`, so `j₁ + j₂ − J = 0` and only `k = 0` survives. The first prefactor is `3 · 1! 1! 0!/3! = ½`, the second `1! 1! 0! 1! 1! 0! = 1`, so the prefactor is `1/√2`. The `k = 0` term has arguments `0, 0, 0, 1, 1` and equals `1`. Result: `1/√2`, the triplet coefficient of Example 3.4. The program finds prefactor squared `1/2` and the single term `1`.

</details>

**Exercise 3.13.** List the distinct values of the squared coefficients in the `1 ⊗ 1` table. Why must they be rational?

<details><summary>Answer</summary>

From Exercises 3.4 and 3.5 and the top states: `1, 1/2, 1/3, 1/6, 2/3`. Racah's formula gives each coefficient as the square root of a rational prefactor times a rational sum, so its square is rational. The algebraic reason is the same: the matrix elements of `J±` are square roots of integers, and the coefficients come from repeated lowering and normalization, which keep squares rational.

</details>

**Exercise 3.14.** Write `|3/2, ½⟩` of `2 ⊗ ½` (a `d` electron with `j = 3/2`) in the product basis.

<details><summary>Answer</summary>

With `j₁ = 2`, `M = ½`, `J = j₁ − ½`: `⟨2 0; ½ ½|3/2 ½⟩ = −√((2 − ½ + ½)/5) = −√(2/5)` and `⟨2 1; ½ −½|3/2 ½⟩ = √((2 + ½ + ½)/5) = √(3/5)`. So `|3/2, ½⟩ = √(3/5)|1,↓⟩ − √(2/5)|0,↑⟩`, orthogonal to Example 3.14's `|5/2, ½⟩ = √(2/5)|1,↓⟩ + √(3/5)|0,↑⟩`. The program prints `−0.632456` and `+0.774597`.

</details>

### 3.2.3 Wigner 3j Symbols

The Clebsch–Gordan coefficient treats its three angular momenta unequally: two are coupled, one is the result. Wigner's 3j symbol treats them alike.

#### A Symmetric Repackaging

Coupling `j₁` and `j₂` to `j₃` is the same as coupling `j₁`, `j₂` and `j₃` to a total of zero, after reversing the direction of `j₃`. That suggests putting all three on an equal footing. The **3j symbol** is defined by

    ( j₁ j₂ j₃ ; m₁ m₂ m₃ ) = (−1)^{j₁−j₂−m₃} ⟨j₁ m₁; j₂ m₂|j₃ −m₃⟩ / √(2j₃ + 1),

and `wigner_3j` implements exactly this line. Its selection rules are now symmetric: `m₁ + m₂ + m₃ = 0`, and each `j` lies between the difference and the sum of the other two. Its symmetries are:

- an **even** (cyclic) permutation of the columns leaves it unchanged;
- an **odd** permutation (swapping two columns) multiplies it by `(−1)^{j₁+j₂+j₃}`;
- reversing all `m`, `m_i → −m_i`, also multiplies it by `(−1)^{j₁+j₂+j₃}`.

The phase and the `1/√(2j₃ + 1)` are exactly what is needed to make these rules hold. A useful corollary: if `j₁ + j₂ + j₃` is odd, a symbol with all `m = 0` equals minus itself under the `m` flip, so it vanishes. That explains the accidental zero `⟨1 0; 1 0|1 0⟩ = 0` of Exercise 3.5 (Exercise 3.16).

**Example 3.15** (Symmetries of the 3j symbol). The program evaluates every allowed symbol with all `j ≤ 2` and applies the three rules:

```text
--- Example 3.15: Symmetries of the 3j symbol
all 3j symbols with j1, j2, j3 <= 2: 303 symbols
  max change under cyclic permutations < 1e-13; odd permutations and m -> -m give (-1)^(j1+j2+j3) times the symbol: deviation < 1e-13
```

Each test calls `wigner_3j` with the columns in a different order, so it reaches into a different Clebsch–Gordan table (`j₂ ⊗ j₃` instead of `j₁ ⊗ j₂`, for example). The symmetries therefore check relations *between* tables, which the orthogonality of a single table cannot test. In particular, the odd-permutation rule contains the swap rule `⟨j₂ m₂; j₁ m₁|J M⟩ = (−1)^{j₁+j₂−J}⟨j₁ m₁; j₂ m₂|J M⟩` of Sub chapter 3.4.

#### Orthogonality of the 3j Symbols

The orthogonality of the Clebsch–Gordan matrix becomes, in 3j language,

    Σ_{m₁ m₂} ( j₁ j₂ j₃ ; m₁ m₂ m₃ )( j₁ j₂ j₃′ ; m₁ m₂ m₃′ ) = δ_{j₃j₃′} δ_{m₃m₃′} / (2j₃ + 1),
    Σ_{j₃ m₃} (2j₃ + 1) ( j₁ j₂ j₃ ; m₁ m₂ m₃ )( j₁ j₂ j₃ ; m₁′ m₂′ m₃ ) = δ_{m₁m₁′} δ_{m₂m₂′}.

The factor `1/(2j₃ + 1)` is the price of the symmetric normalization: the 3j symbols are the Clebsch–Gordan coefficients divided by `√(2j₃ + 1)`, so their squares sum to `1/(2j₃ + 1)` instead of 1.

**Example 3.16** (Orthogonality of the 3j symbols for 3/2 ⊗ 2). The program checks both relations for `j₁ = 3/2`, `j₂ = 2`, over all `j₃`, `j₃′` and all `m`:

```text
--- Example 3.16: Orthogonality of the 3j symbols for 3/2 x 2
sum over m1, m2 of (j1 j2 j3; m1 m2 m3)(j1 j2 j3'; m1 m2 m3') = delta delta/(2j3 + 1): 400 cases, max deviation < 1e-13
sum over j3, m3 of (2j3 + 1)(j1 j2 j3; m1 m2 m3)(j1 j2 j3; m1' m2' m3) = delta delta: 400 cases, max deviation < 1e-13
```

Each relation has 400 cases, because there are 20 values of `(j₃, m₃)` and 20 of `(m₁, m₂)`. They are `Cᵀ C = I` and `C Cᵀ = I` for the `20 × 20` table of `3/2 ⊗ 2`, in disguise.

#### Exercises

**Exercise 3.15.** Evaluate the 3j symbol `(1 1 1; 1 −1 0)` and check the orthogonality sum `Σ_{m₁} (1 1 1; m₁ −m₁ 0)² = 1/3`.

<details><summary>Answer</summary>

By definition `(1 1 1; 1 −1 0) = (−1)^{1−1−0} ⟨1 1; 1 −1|1 0⟩/√3`. Exercise 3.5 gave `|1 0⟩ = (|1,−1⟩ − |−1,1⟩)/√2`, so `⟨1 1; 1 −1|1 0⟩ = 1/√2`, and the symbol is `1/√6 = 0.408248`. The three terms of the sum are `(1/√6)² = 1/6`, `(1 1 1; 0 0 0)² = 0` and `(1 1 1; −1 1 0)² = 1/6`, so the sum is `1/3 = 1/(2j₃ + 1)`, the first orthogonality relation with `j₃ = j₃′ = 1`, `m₃ = m₃′ = 0`. The program finds `0.408248` from `wigner_3j` and from Racah's formula, and the sum `0.333333`.

</details>

**Exercise 3.16.** Show that `(1 1 1; 0 0 0) = 0` and compute `(1 1 2; 0 0 0)`. Why does a symbol `(l l′ L; 0 0 0)` vanish whenever `l + l′ + L` is odd, and where does that matter?

<details><summary>Answer</summary>

Reversing all `m` leaves `(l l′ L; 0 0 0)` unchanged but multiplies it by `(−1)^{l+l′+L}`; if that is `−1`, the symbol equals its own negative and vanishes. So `(1 1 1; 0 0 0) = 0`, which is `⟨1 0; 1 0|1 0⟩ = 0`. For `(1 1 2; 0 0 0)`: `⟨1 0; 1 0|2 0⟩ = 2/√6 = √(2/3)` from Exercise 3.5, and the symbol is `(−1)^0 √(2/3)/√5 = √(2/15) = 0.365148`. These symbols appear in the integral of three spherical harmonics, `∫Y_{l′m′}* Y_{1q} Y_{lm} dΩ ∝ (l′ 1 l; 0 0 0)`, so they carry the parity selection rule of Chapter 2: a dipole transition needs `l + 1 + l′` even, that is `Δl` odd. Combined with the triangle rule, `Δl = ±1`.

</details>

