## 3.3 Tensor Operators and the Wigner–Eckart Theorem

So far the coefficients have described states. Their deeper use is for operators. A dipole moment, a position, a quadrupole tensor: each has components that rotate into one another in a definite way, and that fact alone fixes how their matrix elements depend on the magnetic quantum numbers. This sub chapter defines such operators, proves that their matrix elements factor into geometry times physics, and applies the result to the Landé factor.

### 3.3.1 Spherical Tensor Operators

A vector operator is three operators that rotate like the components of a vector. The useful generalization classifies operators by how they rotate, just as states are classified by `j`.

#### From Rotating States to Rotating Operators

A state of angular momentum `k` has `2k + 1` components `|k q⟩`, which a rotation mixes among themselves with the matrix `D^{(k)}` (Chapter 2). A **spherical tensor operator of rank `k`** is a set of `2k + 1` operators `T_q`, `q = k, …, −k`, that rotations mix in the same way: `U(R) T_q U(R)† = Σ_{q′} T_{q′} D^{(k)}_{q′q}(R)`. For an infinitesimal rotation this is equivalent to commutation relations with the generators, which are the ones to remember:

    [J_z, T_q] = q T_q,      [J_±, T_q] = √(k(k + 1) − q(q ± 1)) T_{q±1}.

Compare `J_z|k q⟩ = q|k q⟩` and `J_±|k q⟩ = √(k(k + 1) − q(q ± 1))|k, q ± 1⟩`: the commutator with `J` acts on a tensor operator exactly as `J` acts on a state. A **scalar** (rank 0) commutes with `J`; the Hamiltonian of an isolated system is one. A **vector** operator has rank 1.

Which `J` is meant matters. An operator can be a tensor with respect to one angular momentum and not another, and the theorem below uses the `J` that labels the states.

**Example 3.17** (J and L are vector operators; L is not one with respect to S). The program forms the spherical components (defined in the next topic) with `spherical_components` and measures the largest violation of the commutation rules:

```text
--- Example 3.17: J and L are vector operators; L is not one with respect to S
J_q of j = 3/2 with respect to J:              max residual < 1e-13
L_q on 1 x 1/2 with respect to J = L + S:      max residual < 1e-13
S_q on 1 x 1/2 with respect to J = L + S:      max residual < 1e-13
L_q on 1 x 1/2 with respect to S alone:        max residual 1.414214
```

`L` is a vector with respect to `J = L + S` because `S` commutes with `L` and adds nothing to the commutators. With respect to `S` alone, `L` is a set of three scalars: `[S_±, L_0] = 0`, where the rule demands `√2 L_{±1}`, whose largest element is `1`. That is the residual `√2`.

#### Spherical Components of a Vector

The Cartesian components `V_x, V_y, V_z` do not satisfy `[J_z, T_q] = qT_q`; the combinations that do are

    V_{+1} = −(V_x + iV_y)/√2,      V₀ = V_z,      V_{−1} = (V_x − iV_y)/√2.

This is what `spherical_components(vx, vy, vz)` returns, as a dictionary keyed by `q`. The minus sign on `V_{+1}` is the Condon–Shortley phase again: it makes `V_{±1}`, `V₀` match `Y_{1,±1}`, `Y_{10}` with their standard signs, so that the position vector is `r_q = r √(4π/3) Y_{1q}(θ, φ)`. The quantum mechanics book, §9.1.2, met the same minus sign in `Y_1^1 ∝ −(x + iy)/√2`.

**Example 3.18** (Position as a rank-1 tensor). For a unit vector at `θ = 0.7`, `φ = 1.3`, the program passes `x, y, z` as `1 × 1` matrices to `spherical_components` and compares with the explicit `Y_{1q}`:

```text
--- Example 3.18: Position as a rank-1 tensor
unit vector at theta = 0.7, phi = 1.3:
  r_+1 = -0.121854 -0.438930i   sqrt(4 pi/3) Y_1^+1 = -0.121854 -0.438930i
  r_0  = +0.764842 +0.000000i   sqrt(4 pi/3) Y_1^0  = +0.764842 +0.000000i
  r_-1 = +0.121854 -0.438930i   sqrt(4 pi/3) Y_1^-1 = +0.121854 -0.438930i
```

This identity is why the electric-dipole operator `−e r` is a rank-1 tensor, and why its matrix elements between atomic states contain the integral of three spherical harmonics of Exercise 3.16.

#### Tensors of Higher Rank

Higher ranks are built from lower ones by coupling, exactly as states are: two vectors `U` and `V` combine into `T^{(k)}_q = Σ ⟨1 q₁; 1 q₂|k q⟩ U_{q₁} V_{q₂}` with `k = 0, 1, 2`. The `k = 0` part is the scalar product, `U·V = Σ_q (−1)^q U_q V_{−q}` (Exercise 3.18); the `k = 1` part is the cross product; the `k = 2` part is a symmetric traceless tensor such as the electric quadrupole moment. A quick construction starts from the top component and lowers with the commutator rule: `T_{q−1} = [J₋, T_q]/√(k(k + 1) − q(q − 1))`.

**Example 3.19** (A rank-2 tensor built from J). Start from `T₂ = J₊²`, which satisfies `[J_z, T₂] = 2T₂` and `[J₊, T₂] = 0`, and lower four times on `j = 3/2`. Working the commutators by hand gives `T₁ = −(J_z J₊ + J₊ J_z)` and `T₀ = √(2/3)(3J_z² − J²)`:

```text
--- Example 3.19: A rank-2 tensor built from J
j = 3/2: T_2 = J+^2, T_(q-1) = [J-, T_q]/sqrt(6 - q(q-1))
  max |T_0 - sqrt(2/3)(3 J_z^2 - J^2)| < 1e-13;  max |T_-2 - J-^2| < 1e-13
  rank-2 commutation rules: max residual < 1e-12
  diagonal of T_0 (m = 3/2 ... -3/2): +2.449490, -2.449490, -2.449490, +2.449490
```

`T₀ ∝ 3J_z² − J²` is the operator of a nuclear quadrupole moment, and its diagonal `√(2/3)(3m² − 15/4) = ±√6` distinguishes `|m| = 3/2` from `|m| = ½`: a quadrupole sees the shape of the state's distribution, prolate or oblate, not which way it points.

#### Exercises

**Exercise 3.17.** Given `[J_i, V_j] = i ε_ijk V_k` (the Cartesian definition of a vector operator), show that `[J_z, V_{±1}] = ±V_{±1}` and `[J₊, V₀] = √2 V_{+1}`.

<details><summary>Answer</summary>

`[J_z, V_x ± iV_y] = iV_y ± i(−iV_x) = ±(V_x ± iV_y)`, and the factor `∓1/√2` passes through. For the second, `[J₊, V_z] = [J_x, V_z] + i[J_y, V_z] = −iV_y + i(iV_x) = −(V_x + iV_y) = √2 V_{+1}`, and `√(1·2 − 0·1) = √2` is the rule's coefficient. Without the minus sign in `V_{+1}` the last relation would come out with the wrong sign: that is why the sign is there.

</details>

**Exercise 3.18.** Show that `Σ_q (−1)^q L_q S_{−q} = L·S`, and find the eigenvalues of `L·S` on `1 ⊗ ½` from `J² = L² + S² + 2L·S`.

<details><summary>Answer</summary>

`L₀S₀ = L_z S_z` and `−L_{+1}S_{−1} − L_{−1}S_{+1} = [(L_x + iL_y)(S_x − iS_y) + (L_x − iL_y)(S_x + iS_y)]/2 = L_xS_x + L_yS_y`. The sum is `L·S`. From `L·S = [J(J + 1) − 2 − 3/4]/2` it is `½` for `J = 3/2` (four states) and `−1` for `J = ½` (two states), so the spin–orbit coupling `ζ L·S` splits a `p` level by `3ζ/2`, the `²P₃/₂` above `²P₁/₂` for `ζ > 0`. The program finds `−1` twice and `+½` four times.

</details>

### 3.3.2 The Wigner–Eckart Theorem

Here is the payoff of the machinery. For a rank-`k` tensor `T` and two multiplets `J` and `J′`, there are `(2J + 1)(2k + 1)(2J′ + 1)` matrix elements `⟨α′J′M′|T_q|αJM⟩`. The theorem says that one number determines them all.

#### Geometry Times Physics

The **Wigner–Eckart theorem** (Eckart 1930; Wigner 1959) states

    ⟨α′J′M′|T_q|αJM⟩ = ⟨J M; k q|J′ M′⟩ ⟨α′J′‖T‖αJ⟩ / √(2J′ + 1).

Here `α` and `α′` stand for all the other quantum numbers (radial, orbital, spin) that the states carry. The Clebsch–Gordan coefficient carries the whole dependence on `M`, `q` and `M′`: the *geometry*, the same for every tensor of rank `k`. The **reduced matrix element** `⟨α′J′‖T‖αJ⟩` carries the *physics*: the radial integrals, the strength of the interaction, everything that distinguishes a dipole moment from a magnetic moment. It is independent of `M`, `q` and `M′`.

An analogy: a lamp in a room casts shadows whose shapes depend only on where the lamp is relative to each object, while how bright everything looks depends only on the bulb. Changing the bulb (the operator) scales all brightnesses by one factor; moving around the room (changing `M`, `q`, `M′`) changes only the geometry, the same for every bulb.

The reason is that `T_q|αJM⟩` transforms under rotations exactly like the product state `|k q⟩|J M⟩` (the commutation relations say so). Combining these with Clebsch–Gordan coefficients produces vectors that transform like `|J′ M′⟩`. Their overlap with a genuine `|α′J′M′⟩` cannot depend on `M′`, because rotations connect all `M′` of a multiplet with the same matrices for both, so the overlap is a single number times `δ` functions. Undoing the coupling with the orthogonality of the coefficients gives the theorem.

**Example 3.20** (L on (l = 1) ⊗ (s = ½) reduces to four numbers). `L` acts on the first factor of `1 ⊗ ½`, so it is a vector with respect to `J` (Example 3.17). The program writes its spherical components in the coupled basis, `Cᵀ L_q C`, divides every non-zero element by `⟨J M; 1 q|J′ M′⟩/√(2J′ + 1)`, and collects the ratios by block:

```text
--- Example 3.20: L on (l = 1) x (s = 1/2) reduces to four numbers
Wigner-Eckart for L on (l=1) x (s=1/2): <J'||L||J> = (1.5,1.5) +2.581989, (1.5,0.5) +1.154701, (0.5,1.5) -1.154701, (0.5,0.5) +1.632993; spread of the ratios < 1e-13
  elements per block (all M, M', q): (1.5,1.5) 48, (1.5,0.5) 24, (0.5,1.5) 24, (0.5,0.5) 12; allowed by the CG coefficient: 10, 6, 6, 4
  projection theorem <3/2||L||3/2> = (2/3) sqrt(J(J+1)(2J+1)) = 2.581989
  projection theorem <1/2||L||1/2> = (4/3) sqrt(J(J+1)(2J+1)) = 1.632993
```

The 108 matrix elements of the three components of `L` collapse to four numbers, one per `(J′, J)` block, and the ratios in each block agree to rounding. In the `J = 3/2` block only 10 of the 48 elements are allowed by `M′ = M + q`; the theorem predicts all 10 from one number. The diagonal values match the projection theorem of Section 3.3.3, `(2/3)√15` and `(4/3)√(3/2)`. The two off-diagonal blocks differ only in sign, as the hermiticity of `L` requires in this normalization (Exercise 3.28).

#### Selection Rules for Free

The Clebsch–Gordan coefficient vanishes unless `M′ = M + q` and `|J − k| ≤ J′ ≤ J + k`. So does the matrix element, whatever the physics:

- a rank-`k` tensor changes `M` by `q` and `J` by at most `k`;
- a vector (`k = 1`) cannot connect `J = 0` to `J′ = 0`, since the triangle `(0, 1, 0)` fails;
- a scalar (`k = 0`) cannot change `J` or `M` at all.

For the electric-dipole operator this gives `ΔJ = 0, ±1` with `0 ↛ 0` and `ΔM = 0, ±1`, the rules of every spectroscopy laboratory. Parity, an independent symmetry, adds that the dipole must connect states of opposite parity (Chapter 2).

**Example 3.21** (Selection rules for free). The program counts the elements of `L` on `1 ⊗ ½` that the coefficients forbid, and builds two `p` electrons (`1 ⊗ 1`) with `L₁` acting on the first:

```text
--- Example 3.21: Selection rules for free
L on 1 x 1/2: 82 of 108 elements forbidden by the CG coefficient; largest of them < 1e-15
two p electrons (1 x 1), L1 acting on the first: max |<0 0|L1_q|0 0>| < 1e-14 (J = 0 -> J' = 0 forbidden)
  but <1 0|L1_0|0 0> = 0.816497 = sqrt(2/3), so <1||L1||0> = sqrt 3 x 0.816497 = 1.414214
```

All 82 forbidden elements vanish. The `J = 0` state of two `p` electrons has no matrix element of `L₁` to itself, although `L₁` acting on that state is far from zero: it leads out of the multiplet, to `J = 1`. By hand, `L₁z` applied to Exercise 3.4's `|0 0⟩` gives `(|1,−1⟩ − |−1,1⟩)/√3`, whose overlap with `|1 0⟩ = (|1,−1⟩ − |−1,1⟩)/√2` is `2/√6 = √(2/3)`. With `⟨0 0; 1 0|1 0⟩ = 1` the theorem gives `⟨1‖L₁‖0⟩ = √3 · √(2/3) = √2`.

#### Two Vectors, One Geometry

The theorem's strongest statement is that two different operators of the same rank have proportional matrices within any `(J′, J)` block. Their ratio is the ratio of reduced matrix elements, one number.

**Example 3.22** (Two vectors, one geometry). In the `J = 3/2` block of `1 ⊗ ½` the program compares `L`, `S` and `J = L + S`:

```text
--- Example 3.22: Two vectors, one geometry
J = 3/2 block of 1 x 1/2: <3/2||L||3/2> = 2.581989, <3/2||S||3/2> = 1.290994, sum 3.872983
  <3/2||J||3/2> = 3.872983 = sqrt(J(J+1)(2J+1)) = sqrt 15 = 3.872983
  max |L_q/<||L||> - S_q/<||S||>| over the block: < 1e-13
```

Divided by their reduced elements, the `J = 3/2` blocks of `L_q` and `S_q` are identical for every `q`. Reduced elements add, since the theorem is linear in the operator: `(2/3)√15 + (1/3)√15 = √15`, the value for `J` itself. In this normalization `⟨J‖J‖J⟩ = √(J(J + 1)(2J + 1))`, which follows from the theorem with `⟨J M; 1 0|J M⟩ = M/√(J(J + 1))` and `⟨J M|J_z|J M⟩ = M`.

#### Exercises

**Exercise 3.19.** Use the Wigner–Eckart theorem to predict the ratio `⟨3/2, −½|L₋₁|3/2, ½⟩ / ⟨3/2, 3/2|L₊₁|3/2, ½⟩` without computing any `L` matrix element.

<details><summary>Answer</summary>

Both elements lie in the `(3/2, 3/2)` block, so the reduced element cancels and the ratio is `⟨3/2 ½; 1 −1|3/2 −½⟩ / ⟨3/2 ½; 1 1|3/2 3/2⟩`. The same ratio holds for any vector operator in that block, in particular for `J` itself, whose elements are known: `J₋₁ = J₋/√2` and `J₊₁ = −J₊/√2` give `⟨j m−1|J₋₁|j m⟩ = √(j(j + 1) − m(m − 1))/√2` and `⟨j m+1|J₊₁|j m⟩ = −√(j(j + 1) − m(m + 1))/√2`. At `j = 3/2`, `m = ½` these are `2/√2` and `−√3/√2`, so the ratio is `−2/√3 = −1.154701`. The program gets the same number from the `L` matrices, from the coefficients and from `J`.

</details>

**Exercise 3.20.** From Example 3.20's `⟨½‖L‖3/2⟩ = −2/√3`, predict `⟨½ ½|L₀|3/2 ½⟩`, and check it directly with the states of Example 3.5.

<details><summary>Answer</summary>

The theorem gives `⟨3/2 ½; 1 0|½ ½⟩ (−2/√3)/√2`. The coefficient is `−1/√3` (from the table of `3/2 ⊗ 1`, or `clebsch_gordan(1.5, 0.5, 1, 0, 0.5, 0.5)`), so the prediction is `(−1/√3)(−2/√3)/√2 = √2/3 = 0.471405`. Directly: `L_z` is `1` on `|1,↓⟩` and `0` on `|0,↑⟩`, so `⟨½ ½|L_z|3/2 ½⟩ = √(2/3) · √(1/3) · 1 = √2/3`. The program confirms both.

</details>

**Exercise 3.21.** (a) Which `J′` can an electric-dipole transition reach from `J = 2`? (b) Show that a state with `J = ½` has no quadrupole moment, and check it with the rank-2 tensor built from `L` on `1 ⊗ ½`.

<details><summary>Answer</summary>

(a) The triangle `(2, 1, J′)` allows `J′ = 1, 2, 3`. (b) The diagonal block needs `⟨½ M; 2 q|½ M′⟩`, and `(½, 2, ½)` violates the triangle rule (`2 > ½ + ½`), so every element of a rank-2 tensor within a `J = ½` multiplet vanishes. This is why spin-½ nuclei such as the proton have no electric quadrupole moment, and why their NMR lines are not broadened by electric field gradients. The program builds `T₂ = L₊²`, lowers it as in Example 3.19, and finds the `J = ½` block zero to below `10⁻¹⁴`, while the `J = 3/2` block has elements as large as `1.154701`.

</details>

### 3.3.3 The Projection Theorem and the Landé Factor

The case `k = 1`, `J′ = J` deserves its own name, because it turns a vector operator inside one multiplet into a multiple of `J`.

#### Inside a Multiplet Every Vector Is Parallel to J

By the theorem, any two vector operators have proportional matrices within one multiplet. Take one of them to be `J`. Then `⟨J M|V|J M′⟩ = c ⟨J M|J|J M′⟩` for a constant `c`. To find `c`, use the scalar `V·J`, which, being a scalar, is constant on the multiplet: `⟨V·J⟩ = c⟨J·J⟩ = c J(J + 1)`. Hence the **projection theorem**

    ⟨J M|V|J M′⟩ = ⟨V·J⟩ / [J(J + 1)] · ⟨J M|J|J M′⟩.

The vector model of the first course (the quantum mechanics book, §9.4.1) gives the picture. `L` and `S` precess rapidly around their resultant `J`, which is fixed. Averaged over a precession period, only the component of `L` along `J` survives, and that component is `(L·J/J²) J`. The projection theorem is the exact quantum statement of this averaging. It holds for matrix elements within the multiplet; between multiplets, the perpendicular parts survive (Example 3.24 shows them).

**Example 3.23** (Inside a multiplet every vector is parallel to J). On `1 ⊗ ½`, with `L·J = (J² + L² − S²)/2` and `S·J = (J² + S² − L²)/2`, the predicted factors are `2/3` and `1/3` for `J = 3/2` and `4/3` and `−1/3` for `J = ½`. The program fits each block of `L_q` and `S_q` to `c J_q`:

```text
--- Example 3.23: Inside a multiplet every vector is parallel to J
  L in J = 3/2: L_q = (2/3) J_q, factor +0.666667, max deviation over all q < 1e-13
  L in J = 1/2: L_q = (4/3) J_q, factor +1.333333, max deviation over all q < 1e-13
  S in J = 3/2: S_q = (1/3) J_q, factor +0.333333, max deviation over all q < 1e-13
  S in J = 1/2: S_q = (-1/3) J_q, factor -0.333333, max deviation over all q < 1e-13
```

The factors add to one in each multiplet, since `L + S = J`. In `J = ½`, `S` is *antiparallel* to `J` with factor `−1/3`, and `L` overshoots with `4/3`: the orbital momentum of length `√2` points along `J` and the spin points back, so the resultant `√(3/4)` is shorter than `L`. A vector model that drew `S` along `J` would get the `²P₁/₂` magnetic moment wrong.

#### The Landé g-Factor

An electron's magnetic moment is `μ = −μ_B(L + g_s S)` (in units of `ħ`), with `μ_B = eħ/2m_e` the Bohr magneton and `g_s ≈ 2` the spin `g`-factor; the quantum mechanics book, §8.4.1, introduced it for spin alone, and Chapter 12 derives `g_s = 2` from the Dirac equation. Because `g_s ≠ 1`, `μ` is not parallel to `J`. Inside one LS-coupled level, however, the projection theorem makes `L + 2S` act as `g_J J`, with

    g_J = [⟨L·J⟩ + 2⟨S·J⟩] / [J(J + 1)] = 1 + [J(J + 1) + S(S + 1) − L(L + 1)] / [2J(J + 1)].

`lande_g_factor(J, l, s, g_s=2.0)` evaluates the general form `[J(J+1) + L(L+1) − S(S+1)]/[2J(J+1)] + g_s[J(J+1) − L(L+1) + S(S+1)]/[2J(J+1)]`, which reduces to this for `g_s = 2`. For `²P₃/₂`, `g_J = 4/3`; for `²P₁/₂`, `g_J = 2/3`; for `²S₁/₂`, `g_J = 2`.

**Example 3.24** (Landé factors by projection). The program projects `L_z + 2S_z` onto each multiplet of `1 ⊗ ½` and compares with `J_z`:

```text
--- Example 3.24: Lande factors by projection
2P_3/2: projected (L_z + 2 S_z) = g J_z with g = 1.333333; Lande formula 1.333333
2P_1/2: projected (L_z + 2 S_z) = g J_z with g = 0.666667; Lande formula 0.666667
  the block of L_z + 2 S_z between J = 3/2 and J = 1/2 is not zero: largest element 0.471405
```

The whole `4 × 4` block, not just its diagonal, is `(4/3)J_z`. The block between the two multiplets is not zero: `L_z + 2S_z = J_z + S_z` does not commute with `J²`, and `⟨½ ½|S_z|3/2 ½⟩ = −√2/3` (the `L_z` element of Exercise 3.20 with a minus sign, since `J_z` itself has no such element). That block mixes the levels only at second order, `(μ_B B)²/ΔE_fs`, and is negligible while the Zeeman energy is small against the fine-structure splitting.

#### The Weak-Field Zeeman Pattern

In a field `B ẑ` the energy `−μ·B = μ_B B(L_z + 2S_z)` shifts each state of a level by `ΔE = g_J m_J μ_B B`. With `g_J ≠ 1` the levels split into unequal patterns, historically the **anomalous Zeeman effect**, which resisted explanation until spin was discovered.

**Example 3.25** (Weak-field Zeeman slopes from exact diagonalization). As an independent check of the projection, the program diagonalizes `ζ L·S + b(L_z + 2S_z)` on `1 ⊗ ½` with `ζ = 1` and `b = 10⁻⁶` (model units), takes the slopes `(E(b) − E(0))/b`, and converts the Landé factors to shifts at `B = 1 T` with `bohr_magneton_frequency()`:

```text
--- Example 3.25: Weak-field Zeeman slopes from exact diagonalization
H = zeta L.S + b (L_z + 2 S_z) on 1 x 1/2, zeta = 1, b = 1e-6 (model units):
  level  zero-field E   slope dE/db   g_J m_J
  J = 1/2   -1.000000     -0.333333     -0.333333   (m_J = -1/2)
  J = 1/2   -1.000000     +0.333333     +0.333333   (m_J = +1/2)
  J = 3/2   +0.500000     -2.000000     -2.000000   (m_J = -3/2)
  J = 3/2   +0.500000     -0.666667     -0.666667   (m_J = -1/2)
  J = 3/2   +0.500000     +0.666667     +0.666667   (m_J = +1/2)
  J = 3/2   +0.500000     +2.000000     +2.000000   (m_J = +3/2)
weak-field shifts g_J m_J (mu_B/h) B at B = 1 T (mu_B/h = 13.996245 GHz/T):
  2S_1/2: g_J = 2.000000; shifts +13.9962, -13.9962 GHz
  2P_1/2: g_J = 0.666667; shifts +4.6654, -4.6654 GHz
  2P_3/2: g_J = 1.333333; shifts +27.9925, +9.3308, -9.3308, -27.9925 GHz
```

The zero-field levels are the `L·S` eigenvalues `−1` and `+½` of Exercise 3.18, and the slopes are `g_J m_J` to all six printed digits. The exact diagonalization knows nothing about Wigner–Eckart; it agrees because `b ≪ ζ`. When `μ_B B` grows to the size of the fine-structure splitting, the slopes bend, and in strong fields the pattern becomes `m_l + 2m_s` (the Paschen–Back regime of Chapter 9). Since `²S₁/₂` and `²P₁/₂` split by different amounts, the yellow `D₁` line of sodium (`3²P₁/₂ → 3²S₁/₂`) splits into four components and `D₂` (`3²P₃/₂ → 3²S₁/₂`) into six, the classic anomalous pattern.

#### Exercises

**Exercise 3.22.** Compute `⟨L_z⟩` and `⟨S_z⟩` in `|3/2, ½⟩` of `1 ⊗ ½` from Example 3.5, and recover `g_J`. Give `g_J` for `²P₁/₂` and `²S₁/₂`.

<details><summary>Answer</summary>

`|3/2, ½⟩ = √(1/3)|1,↓⟩ + √(2/3)|0,↑⟩`, so `⟨L_z⟩ = (1/3)(1) + (2/3)(0) = 1/3` and `⟨S_z⟩ = (1/3)(−½) + (2/3)(½) = 1/6`. Then `⟨L_z + 2S_z⟩ = 2/3 = g_J M` with `M = ½`, so `g_J = 4/3`. The formula gives `g(²P₁/₂) = 1 + (3/4 + 3/4 − 2)/(3/2) = 2/3` and `g(²S₁/₂) = 1 + (3/4 + 3/4)/(3/2) = 2`, pure spin. Note `⟨L_z⟩ = (2/3)M` and `⟨S_z⟩ = (1/3)M`, the factors of Example 3.23.

</details>

**Exercise 3.23.** Find the Zeeman shift of the `²P₃/₂`, `m_J = 3/2` level at `B = 1 T`, in GHz. How much does the true `g_s = 2.0023193` change it?

<details><summary>Answer</summary>

`ΔE/h = g_J m_J (μ_B/h) B` with `μ_B/h = 13.996245 GHz/T` (CODATA 2022, as `bohr_magneton_frequency()` returns). For `g_J m_J = (4/3)(3/2) = 2` this is `27.9925 GHz`. For general `g_s`, the `L` and `S` projections `2/3` and `1/3` give `g_J = 2/3 + g_s/3 = 1 + (g_s − 1)/3 = 1.3341064`, and the shift becomes `28.0087 GHz`, larger by `16.2 MHz`. That is `(g_s − 2)/2 · μ_B/h`, since the `m_J = 3/2` state is the pure product `|1,↑⟩` whose spin contributes `g_s · ½`. The difference is easily resolved by radio-frequency spectroscopy; comparisons of atomic `g_J` values of this kind revealed, in 1947–48, that `g_s` is not exactly 2.

</details>

**Exercise 3.24.** Compute `g_J` for `²D₅/₂`, `²D₃/₂`, `³P₁` and `³P₂`.

<details><summary>Answer</summary>

`²D₅/₂` (`L = 2`, `S = ½`, `J = 5/2`): `1 + (35/4 + 3/4 − 6)/(35/2) = 1 + 3.5/17.5 = 6/5`. `²D₃/₂`: `1 + (15/4 + 3/4 − 6)/(15/2) = 1 − 0.2 = 4/5`. `³P₁` (`L = S = J = 1`): `1 + (2 + 2 − 2)/4 = 3/2`. `³P₂`: `1 + (6 + 2 − 2)/12 = 3/2`. The program finds `1.2, 0.8, 1.5, 1.5`. For one electron, `g_J = 1 ± 1/(2l + 1)` for `j = l ± ½`.

</details>

