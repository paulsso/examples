# Chapter 9 — Gauge Theories, Ghosts and BRST

Every force of the Standard Model is carried by a gauge field. Electromagnetism is the simplest case, because its group U(1) is Abelian: two phase rotations commute. The strong and weak forces are built on SU(3) and SU(2), whose transformations do not commute, and that one difference changes nearly everything. Gluons carry colour and interact with each other. The field strength is no longer gauge invariant. And the trick that quantized the photon, a gauge-fixing term with the unphysical polarizations quietly decoupling, is no longer enough: inside loops the unphysical gluons must be cancelled by anticommuting scalar fields, the Faddeev–Popov ghosts, which no detector will ever see.

[Sub chapter 9.1](#91-non-abelian-gauge-invariance) builds the covariant derivative, the field strength and the Yang–Mills Lagrangian from local invariance, and computes the colour factors `C_F = 4/3`, `C_A = 3`, `T_F = ½` that every QCD diagram carries. [Sub chapter 9.2](#92-quantizing-gauge-fields-faddeevpopov) shows why the path integral over gauge fields is ill-defined as it stands and how Faddeev and Popov (1967) repaired it, at the price of a determinant that becomes a ghost field. [Sub chapter 9.3](#93-brst-symmetry) finds the symmetry that survives gauge fixing, BRST symmetry, and uses it to show that physical answers do not depend on the gauge and that the negative-norm states never reach a probability. [Sub chapter 9.4](#94-where-it-fails-gribov-copies) shows where the construction breaks: for large fields a gauge condition picks several representatives of one orbit (Gribov copies), and the signed determinant that ghosts compute makes them cancel to zero. Throughout, two-variable models play the role that the zero-dimensional integrals played in [Chapter 3](03-generating-functional.md): every step of the argument can be done there by hand and checked by quadrature.

The chapter returns to Minkowski conventions, as in the quantum field theory book: amplitudes carry `e^{iS}` and the metric is `(+, −, −, −)`. Euclidean formulas and computations (`e^{−S}`) are marked. Lie-algebra quantities are dimensionless and the toy models are ordinary integrals. The module functions are `gell_mann_matrices`, `sun_generators`, `structure_constants`, `jacobi_violation`, `adjoint_generators`, `quadratic_casimir`, `dynkin_index`, `gauge_orbit_partition_function` and `gauge_fixed_partition_function`, with `Grassmann`, `grassmann_gaussian` and `free_field_kernel` from [Chapter 1](01-path-integrals.md). The program `book/examples/ch09.py` prints and checks every number below, and the notebook `notebooks/ch09-gauge-theories.ipynb` draws the figures. [Chapter 10](10-asymptotic-freedom.md) builds the QCD β function from the Casimirs computed here, [Chapter 11](11-anomalies-instantons.md) meets the topology of gauge fields, and [Chapter 12](12-lattice-field-theory.md) puts them on a lattice, where no gauge fixing is needed.

## 9.1 Non-Abelian Gauge Invariance

A gauge theory starts from a group and its algebra. This sub chapter collects the facts about SU(N) that the book uses, builds the covariant derivative and the field strength, and computes the colour factors.

### 9.1.1 Lie Algebras and Structure Constants

SU(N) is the group of unitary `N × N` matrices of determinant 1. Near the identity it is fixed by a few matrices, the generators, and their commutators by a few numbers, the structure constants.

#### Generators and the Commutator

Every element of SU(N) can be written `U = exp(iαᵃTᵃ)` (sum over `a`) with real parameters `αᵃ` and *generators* `Tᵃ`. Unitarity requires Hermitian `Tᵃ`, and `det U = exp(iαᵃ Tr Tᵃ) = 1` requires them traceless. Hermitian traceless `N × N` matrices form a real space of dimension `N² − 1`, so SU(2) has three generators and SU(3) eight. They are normalized by

    Tr(TᵃTᵇ) = ½δᵃᵇ.

The commutator of two such matrices is `i` times another one, so it can be expanded in the generators:

    [Tᵃ, Tᵇ] = i f^{abc} Tᶜ,        f^{abc} = −2i Tr([Tᵃ, Tᵇ]Tᶜ).

The real *structure constants* `f^{abc}` are all one needs to multiply group elements near the identity: `e^{iαT}e^{iβT}` differs from `e^{i(α+β)T}` at second order by `−½αᵃβᵇ[Tᵃ, Tᵇ]`. The trace formula is what `qfd.structure_constants` evaluates:

```python
comm = np.einsum("aij,bjk->abik", t, t) - np.einsum("bij,ajk->abik", t, t)
f = -2j * np.einsum("abij,cji->abc", comm, t)
```

For U(1), with one generator, `f = 0`. That is the algebraic statement of everything that makes QED easier.

**Example 9.1** (SU(2) from σ/2: f = ε). For SU(2), `Tᵃ = σᵃ/2` and `[σᵃ/2, σᵇ/2] = iε^{abc}σᶜ/2`, the angular-momentum algebra. `qfd.sun_generators(2)` returns these matrices, and `structure_constants` must return the Levi-Civita symbol:

```text
--- Example 9.1: SU(2) from sigma/2: f = epsilon
sun_generators(2) = sigma/2: < 1e-15
[T^1, T^2] = i T^3: < 1e-15
f123 = +1.000000, f231 = +1.000000, f312 = +1.000000, f213 = -1.000000, f113 = +0.000000
max |f^abc - eps^abc| = < 1e-15
```

Cyclic orders give `+1`, anticyclic ones `−1`, repeated indices 0. Isospin, the weak interaction and rotations share one algebra.

#### The Gell-Mann Matrices

For SU(3), `Tᵃ = λᵃ/2` with the eight Gell-Mann matrices. `λ¹, λ², λ³` are the Pauli matrices in the upper-left 2 × 2 block, `λ⁴, λ⁵` act in the (1, 3) block and `λ⁶, λ⁷` in the (2, 3) block, each as a symmetric and an antisymmetric matrix, and `λ⁸ = diag(1, 1, −2)/√3`. `qfd.gell_mann_matrices` builds them in this order with `Tr(λᵃλᵇ) = 2δᵃᵇ`. Only `λ³` and `λ⁸` are diagonal, and they commute: SU(3) has *rank* 2, so a colour state carries two quantum numbers where a spin state carries one. `qfd.sun_generators(n)` builds the analogous basis for any `N` (symmetric and antisymmetric off-diagonal pairs, then `N − 1` diagonal matrices); for `N = 3` it is `λ/2` in another order, which changes individual `f^{abc}` labels but no trace or Casimir.

**Example 9.2** (The structure constants of SU(3)). The program feeds `gell_mann_matrices()/2` to `structure_constants` and lists the nonzero `f^{abc}` with `a < b < c`:

```text
--- Example 9.2: The structure constants of SU(3)
nonzero f^abc with a < b < c, from -2i Tr([T^a, T^b] T^c), T = lambda/2:
  f123 = +1.000000, f147 = +0.500000, f156 = -0.500000, f246 = +0.500000, f257 = +0.500000
  f345 = +0.500000, f367 = -0.500000, f458 = +0.866025, f678 = +0.866025
independent nonzero values: 9; total antisymmetry violation < 1e-14
sum over all a, b, c of (f^abc)^2 = 24.000000
```

Nine independent values, `1`, `±½` and `√3/2`, sit at the textbook triples; antisymmetry gives the rest. Each appears in `3! = 6` orderings, so `Σ(f^{abc})² = 6(1 + 6·¼ + 2·¾) = 24 = N(N² − 1)`. The value `f^{123} = 1` is the SU(2) subgroup of the first three generators.

#### Antisymmetry and the Jacobi Identity

Two properties of `f` carry the theory. *Total antisymmetry*: `f` is antisymmetric in `a, b` like the commutator, and the trace formula is invariant under cyclic permutations of `(a, b, c)`, so it is antisymmetric in every pair. The *Jacobi identity*: for any three matrices,

    [Tᵃ, [Tᵇ, Tᶜ]] + [Tᵇ, [Tᶜ, Tᵃ]] + [Tᶜ, [Tᵃ, Tᵇ]] = 0,

since the twelve products cancel in pairs. Inserting the commutator twice turns it into

    f^{abe}f^{ecd} + f^{bce}f^{ead} + f^{cae}f^{ebd} = 0,

the form `qfd.jacobi_violation` measures. Any antisymmetric array is antisymmetric; only the structure constants of a genuine Lie algebra satisfy Jacobi. It is the consistency condition of the multiplication table, the way associativity makes a table of products consistent, and it returns three times in this chapter: it makes the adjoint matrices a representation ([§9.1.3](#913-casimirs-and-colour-factors)), the field strength covariant ([§9.1.2](#912-the-covariant-derivative-and-the-field-strength)), and the BRST transformation nilpotent ([§9.3.1](#931-the-brst-transformation)).

**Example 9.3** (The Jacobi identity: genuine and counterfeit f). The program checks SU(2) to SU(6). It then multiplies `f^{458}` and its permutations by 1.1, which keeps the array antisymmetric, and measures the damage with `jacobi_violation` and with the commutators of the "adjoint matrices" `−if^{abc}` of [§9.1.3](#913-casimirs-and-colour-factors):

```text
--- Example 9.3: The Jacobi identity: genuine and counterfeit f
SU(2):  3 generators, max Jacobi violation < 1e-14
SU(3):  8 generators, max Jacobi violation < 1e-14
SU(4): 15 generators, max Jacobi violation < 1e-14
SU(5): 24 generators, max Jacobi violation < 1e-14
SU(6): 35 generators, max Jacobi violation < 1e-14
counterfeit SU(3) with f458 = f678 x 1.1: still antisymmetric, Jacobi violation 0.0750
  its 'adjoint matrices' miss [T_A^a, T_A^b] = i f^abc T_A^c by 0.0750
```

Genuine structure constants pass to rounding. The counterfeit fails by 0.075 in both tests, which are the same equation in two notations.

#### Exercises

**Exercise 9.1.** Compute `[T⁴, T⁵]` for `T = λ/2` and read off `f^{453}` and `f^{458}`.

<details><summary>Answer</summary>

`λ⁴λ⁵ − λ⁵λ⁴ = 2i·diag(1, 0, −1)`, so `[T⁴, T⁵] = (i/2)diag(1, 0, −1)`. Since `T³ = diag(½, −½, 0)` and `√3 T⁸ = diag(½, ½, −1)`, `diag(1, 0, −1) = T³ + √3 T⁸` and `[T⁴, T⁵] = i(½T³ + (√3/2)T⁸)`: `f^{453} = ½`, `f^{458} = √3/2`.

</details>

**Exercise 9.2.** Using `Σ_{cd} f^{acd}f^{bcd} = Nδ^{ab}` ([§9.1.3](#913-casimirs-and-colour-factors)), show `Σ_{abc}(f^{abc})² = N(N² − 1)` and evaluate it for SU(2) and SU(4).

<details><summary>Answer</summary>

Set `a = b` and sum: `N(N² − 1)`. SU(2): 6, the six nonzero `ε^{abc}` squared. SU(4): 60. The program confirms both.

</details>

**Exercise 9.3.** Why can no third generator of SU(3) commute with both `λ³` and `λ⁸`? What is the rank of SU(N)?

<details><summary>Answer</summary>

The pairs of diagonal entries of `(λ³, √3λ⁸)`, namely `(1, 1)`, `(−1, 1)`, `(0, −2)`, separate the three basis states, so a matrix commuting with both is diagonal, and a traceless diagonal 3 × 3 matrix is a combination of `λ³` and `λ⁸`. The traceless diagonal matrices of SU(N) form an `(N − 1)`-dimensional space: the rank is `N − 1`.

</details>

### 9.1.2 The Covariant Derivative and the Field Strength

A global symmetry rotates every point by the same group element; a local one allows a different rotation at every point. The price is a field that tells neighbouring points how their colour frames are aligned.

#### Local Invariance Forces a Gauge Field

Let `ψ → Uψ` be a quark field in the *fundamental* representation. With `U(x) = exp(iαᵃ(x)Tᵃ)`, the derivative picks up `∂_μ(Uψ) = U∂_μψ + (∂_μU)ψ`: it compares `ψ(x + dx)` with `ψ(x)` in independently rotated colour frames, like comparing the headings of two ships whose compasses were turned by different amounts. As for QED in §8.1.3 of the quantum field theory book, replace `∂_μ` by the *covariant derivative*

    D_μ = ∂_μ − igAᵃ_μTᵃ,

with one real *gauge field* per generator, and demand `(D_μψ)′ = U D_μψ`. Since `(∂_μ − igA′_μ)(Uψ) = U∂_μψ + (∂_μU)ψ − igA′_μUψ` must equal `U∂_μψ − igUA_μψ` for every `ψ`,

    A′_μ = U A_μ U⁻¹ − (i/g)(∂_μU)U⁻¹.

The first term rotates `A`; the second is the compass correction that cancels `∂U`. For U(1) it reduces to `A′_μ = A_μ + (1/g)∂_μα`. For `U = 1 + iαᵃTᵃ`, the commutator `i[αᵇTᵇ, A_μ] = f^{abc}Aᵇ_μαᶜTᵃ` gives

    δAᵃ_μ = (1/g)∂_μαᵃ + f^{abc}Aᵇ_μαᶜ = (1/g)(D_μα)ᵃ,

with the adjoint covariant derivative `(D_μα)ᵃ = ∂_μαᵃ + gf^{abc}Aᵇ_μαᶜ`. The second term rotates `A` among its colour components: the field that carries the force is charged under it. Photons are neutral and pass through one another; gluons are not.

**Example 9.4** (The covariant derivative transforms like ψ). The program draws a random SU(3) field `A(x)` linear in one coordinate, a gauge function `α(x)` quadratic in it and a three-colour `ψ(x)`, computes `∂U` exactly with SciPy's `expm_frechet`, and compares both sides at `x = 0.3`:

```text
--- Example 9.4: The covariant derivative transforms like psi
SU(3), g = 0.9, random A(x), alpha(x), psi(x), at x = 0.3:
  |D'(U psi) - U (D psi)| = < 1e-13
  |d(U psi) - U (d psi)|  = 6.375081   (the ordinary derivative is not covariant)
  A' Hermitian: < 1e-14;  Tr A' = < 1e-14
```

The covariant derivative transforms exactly; the ordinary one misses by a number of order one, checked against a finite-difference `|(∂U)ψ|`. The transformed field is still Hermitian and traceless: a gauge transformation never leaves the Lie algebra.

#### The Field Strength

Define the field strength by the commutator of covariant derivatives. The terms with derivatives of `ψ` cancel, leaving

    [D_μ, D_ν] = −igFᵃ_μνTᵃ,    Fᵃ_μν = ∂_μAᵃ_ν − ∂_νAᵃ_μ + gf^{abc}Aᵇ_μAᶜ_ν.

The commutator measures how far parallel transport around a small loop fails to return the colour frame to itself, as the curvature of a sphere is measured by carrying a vector around a triangle. Because `D_μψ → UD_μψ`, `F_μν → UF_μνU⁻¹`: the field strength is *covariant*, not invariant. In QED `U` commutes with `F` and `F` is invariant; a gluon's colour-electric field is not observable by itself. The quadratic term means a non-Abelian field strength can be nonzero for potentials constant in space and time: the frame turns along `x¹` and along `x²`, and if the two turns do not commute, the loop does not close.

**Example 9.5** (Constant potentials with a field strength). Take constant `A₁ = 0.5 T¹`, `A₂ = 0.7 T²` and `g = 1.2`. Only the commutator term contributes:

```text
--- Example 9.5: Constant potentials with a field strength
g = 1.2, A_1 = 0.5 T^1, A_2 = 0.7 T^2 (constant):  F_12^a = 2 Tr(F_12 T^a):
  +0.0000 +0.0000 +0.4200 +0.0000 +0.0000 +0.0000 +0.0000 +0.0000
  g f^123 A^1_1 A^2_2 = 0.4200
same potentials along one generator (Abelian case): max |F| = 0.0000
```

Only `F³₁₂ = gf^{123}A¹₁A²₂ = 1.2 × 0.5 × 0.7 = 0.42` survives; both potentials along one generator give zero, as in QED, where a constant potential is pure gauge.

#### The Yang–Mills Lagrangian

The Lagrangian of Yang and Mills (1954),

    ℒ_YM = −½ Tr(F_μνF^μν) = −¼ Fᵃ_μν F^{aμν},

is invariant because the trace is cyclic. In components, `Fᵃ → R^{ab}Fᵇ` with a real orthogonal `R`, and `Σ_a(Fᵃ)²` is the length of a vector under rotation. Expanding in `g`,

    ℒ_YM = −¼(∂_μAᵃ_ν − ∂_νAᵃ_μ)² − gf^{abc}(∂_μAᵃ_ν)A^{bμ}A^{cν} − ¼g²f^{abe}f^{cde}Aᵃ_μAᵇ_νA^{cμ}A^{dν}:

`N² − 1` copies of the Maxwell Lagrangian, a cubic vertex `∝ gf^{abc}` times a momentum, and a quartic vertex `∝ g²ff` without derivatives. One coupling fixes the quark–gluon, three-gluon and four-gluon interactions together; gauge invariance allows no other choice.

**Example 9.6** (F rotates in the adjoint, Tr F² does not change). For random components `Fᵃ` and a random `U = exp(iβᵃTᵃ)`, the program transforms `F → UFU⁻¹`:

```text
--- Example 9.6: F rotates in the adjoint, Tr F^2 does not change
random F^a and U = exp(i beta^a T^a): components move by up to 1.6563
  sum_a (F^a)^2 before 3.75883507, after 3.75883507
  F'^a = R^ab F^b with R = exp(i beta^c T_A^c): < 1e-13
  R real orthogonal: < 1e-13
```

Components move by more than 1.6, yet the sum of squares agrees to every digit. The rotation matrix computed from traces, `R^{ab} = 2Tr(TᵃUTᵇU⁻¹)`, equals `exp(iβᶜT_Aᶜ)` with the adjoint generators of [§9.1.3](#913-casimirs-and-colour-factors). A colour-electric field is like a vector whose direction depends on the observer's axes; only its length is shared.

#### Exercises

**Exercise 9.4.** Derive `[D_μ, D_ν] = −igFᵃ_μνTᵃ`, showing that the terms with `∂ψ` cancel.

<details><summary>Answer</summary>

`D_μD_νψ = ∂_μ∂_νψ − ig(∂_μA_ν)ψ − igA_ν∂_μψ − igA_μ∂_νψ − g²A_μA_νψ`. Antisymmetrizing removes `∂_μ∂_νψ` and the symmetric pair `A_ν∂_μψ + A_μ∂_νψ`, leaving `−ig(∂_μA_ν − ∂_νA_μ)ψ − g²[A_μ, A_ν]ψ`, and `[A_μ, A_ν] = if^{abc}Aᵃ_μAᵇ_νTᶜ` gives the quadratic term of `F`. For U(1), `[D_μ, D_ν] = −ieF_μν`.

</details>

**Exercise 9.5.** Show that `δFᵃ_μν = f^{abc}Fᵇ_μναᶜ` under `δA = (1/g)Dα`. Where is the Jacobi identity used?

<details><summary>Answer</summary>

The `∂_μ∂_να` terms cancel by antisymmetry. Varying `∂_μAᵃ_ν − ∂_νAᵃ_μ` gives `f^{abc}(∂_μAᵇ_ν − ∂_νAᵇ_μ)αᶜ` plus `f^{abc}(Aᵇ_ν∂_μαᶜ − Aᵇ_μ∂_ναᶜ)`; the latter cancels against the variation of `gfAA` with `δA = ∂α/g` after relabelling `b ↔ c`. The remaining terms, `g·ff·AAα`, assemble into `gf^{abc}f^{bde}Aᵈ_μAᵉ_ναᶜ` only after the Jacobi identity rearranges the product of two `f`s.

</details>

**Exercise 9.6.** How many gauge fields do SU(2) × U(1) and SU(3) have, and which self-interact?

<details><summary>Answer</summary>

`3 + 1 = 4` (the `W¹, W², W³` and `B` of the electroweak theory) and 8. The SU(2) fields and the gluons self-interact; the U(1) field does not, since its `f` vanishes.

</details>

### 9.1.3 Casimirs and Colour Factors

The colour part of every diagram in this book reduces to three numbers.

#### The Adjoint Representation

The gauge field has one component per generator, and the matrices that rotate those components form the *adjoint representation*:

    (T_Aᵃ)_{bc} = −if^{abc}.

They are `(N² − 1) × (N² − 1)` and Hermitian. The `(d, e)` element of `[T_Aᵃ, T_Aᵇ] = if^{abc}T_Aᶜ` reads `−f^{adg}f^{bge} + f^{bdg}f^{age} = f^{abc}f^{cde}`, the Jacobi identity rearranged, so they are a representation. A group always acts on its own algebra (an angular velocity is itself a vector that rotations turn), and gluons, the generators of colour rotations made into particles, live in that action.

**Example 9.7** (The adjoint matrices form a representation). `qfd.adjoint_generators` builds `T_A` from the `f` of Example 9.2:

```text
--- Example 9.7: The adjoint matrices form a representation
SU(3): (T_A^a)_bc = -i f^abc are 8x8, Hermitian: < 1e-15
  [T_A^a, T_A^b] = i f^abc T_A^c: < 1e-14
SU(2): eigenvalues of T_A^3 = -1.000000 +0.000000 +1.000000 (spin 1)
```

For SU(2), `(T_Aᵃ)_{bc} = −iε^{abc}` are the spin-1 matrices with eigenvalues `−1, 0, 1`: the weak-isospin triplet `W¹, W², W³`.

#### Quadratic Casimirs and the Dynkin Index

In an irreducible representation `R`, `Σ_a T_RᵃT_Rᵃ` commutes with every generator, so by Schur's lemma it is `C_R·1`, the *quadratic Casimir*, the analogue of `J² = j(j + 1)`. The *Dynkin index* fixes the trace, `Tr(T_RᵃT_Rᵇ) = T_Rδᵃᵇ`. Taking the trace of the first gives `C_R d_R = T_R d_G`, with `d_R` the dimension and `d_G = N² − 1`. In the adjoint, `(T_AᵃT_Aᵃ)_{bc} = Σ f^{bad}f^{cad}`, so

    Σ_{c,d} f^{acd}f^{bcd} = C_A δ^{ab} = T_A δ^{ab},

and for SU(N) in our normalization

    C_F = (N² − 1)/(2N),    C_A = N,    T_F = ½,    T_A = N.

`qfd.quadratic_casimir` reads `C_R` from the diagonal of `Σ TᵃTᵃ`, and `qfd.dynkin_index` reads `T_R` from `Tr(T¹T¹)`.

**Example 9.8** (Casimirs and indices of SU(N)). From the matrices, for `N = 2` to 5:

```text
--- Example 9.8: Casimirs and indices of SU(N)
  N  dim F  dim A   C_F       C_A       T_F       T_A
  2     2     3    0.750000  2.000000  0.500000  2.000000
  3     3     8    1.333333  3.000000  0.500000  3.000000
  4     4    15    1.875000  4.000000  0.500000  4.000000
  5     5    24    2.400000  5.000000  0.500000  5.000000
```

For SU(2), `C_F = ¾ = ½(½ + 1)` and `C_A = 2 = 1(1 + 1)`, the spin-½ and spin-1 values. For SU(3), `C_F = 4/3` and `C_A = 3`. As `N` grows, `C_A/C_F → 2`: a gluon carries about twice the colour charge of a quark.

#### The Completeness Relation and Colour Factors

The generators and the identity span all `N × N` matrices, and in components this reads

    Σ_a Tᵃ_ij Tᵃ_kl = ½(δ_il δ_kj − δ_ij δ_kl/N),

proved in Exercise 9.7. Setting `j = k` and summing gives `C_F = ½(N − 1/N)`. Diagrammatically, a gluon exchanged between quark lines equals the two quark lines swapped, minus a `1/N` term removing the colour singlet, since SU(3) has no ninth, colourless, gluon.

The colour factors of [§10.1.1](10-asymptotic-freedom.md#1011-qcd-and-its-running-coupling) come from these numbers: a quark loop in a gluon line gives `T_F`, a gluon loop `C_A`, a gluon emitted and reabsorbed by a quark `C_F`. The one-loop coefficient `β₀ = (11C_A − 4n_fT_F)/3` is a contest between gluon and quark loops weighted by exactly these factors.

**Example 9.9** (Completeness and the colour factors of SU(3)). The program checks the relation as a four-index array:

```text
--- Example 9.9: Completeness and the colour factors of SU(3)
SU(2): max |sum_a T^a_ij T^a_kl - (d_il d_kj - d_ij d_kl / N)/2| = < 1e-14
SU(3): max |sum_a T^a_ij T^a_kl - (d_il d_kj - d_ij d_kl / N)/2| = < 1e-14
SU(4): max |sum_a T^a_ij T^a_kl - (d_il d_kj - d_ij d_kl / N)/2| = < 1e-14
SU(3): quark loop T_F = 0.500000, gluon loop C_A = 3.000000, quark self-energy C_F = 1.333333
  C_F dim F = 4.000000 = T_F dim A = 4.000000;  C_A / C_F = 2.250000
```

`C_F d_F = T_F d_A` reads `(4/3)·3 = ½·8 = 4`, and `C_A/C_F = 9/4` is the relative strength with which gluons and quarks radiate soft gluons, which is why gluon jets carry more particles than quark jets.

#### Exercises

**Exercise 9.7.** Prove the completeness relation, using that the `Tᵃ` and `1/√(2N)` are orthonormal under `⟨A, B⟩ = 2Tr(A†B)`, and contract it to get `C_F`.

<details><summary>Answer</summary>

The `N²` orthonormal matrices form a basis. Expanding the matrix unit `E_{il}`: `E_{il} = 2Σ_a Tᵃ_{li}Tᵃ + (δ_{il}/N)·1`. Its `(j, k)` element gives `δ_{ij}δ_{lk} = 2Σ_a Tᵃ_{li}Tᵃ_{jk} + δ_{il}δ_{jk}/N`, the relation after renaming indices. Contracting `j = k`: `C_F δ_il = ½(N − 1/N)δ_il`, which is `4/3` for `N = 3`.

</details>

**Exercise 9.8.** One-gluon exchange between a quark and an antiquark has colour factor `Σ_a Tᵃ ⊗ (−Tᵃ*)`. Find its eigenvalues on the singlet and the octet, and say which channel attracts.

<details><summary>Answer</summary>

`T_q·T_q̄ = ½[(T_q + T_q̄)² − T_q² − T_q̄²] = ½(C_R − 2C_F)`, with `C_R = 0` (singlet) or `N` (octet): `−C_F = −4/3` once and `+1/6` eight times. The potential is `(colour factor)·g²/(4πr)`, so the singlet attracts: the meson channel. The program diagonalizes the 9 × 9 matrix and finds `−1.333333` and `+0.166667`.

</details>

**Exercise 9.9.** Repeat for two quarks, `Σ_a Tᵃ ⊗ Tᵃ`, which splits into the antitriplet (`C = 4/3`) and the sextet (`C = 10/3`). Which binds a diquark? What are the singlet and triplet values for SU(2)?

<details><summary>Answer</summary>

`½(4/3 − 8/3) = −2/3` (antitriplet, three states, attractive) and `½(10/3 − 8/3) = +1/3` (sextet). For SU(2), `−¾` (singlet) and `½(2 − 3/2) = +¼` (triplet). The program confirms all four.

</details>

## 9.2 Quantizing Gauge Fields: Faddeev–Popov

The path integral of [Chapter 1](01-path-integrals.md) sums over every configuration, and for a gauge field that counts each physical configuration once for every gauge transformation of it. This sub chapter shows why that is fatal for perturbation theory, how Faddeev and Popov removed the overcounting, and why the price is a field with the wrong statistics. Every step is first done in two variables.

### 9.2.1 The Problem of Gauge Orbits

A *gauge orbit* is the set `{A^α}` of all configurations reachable from `A` by gauge transformations. All its points describe the same physics, and the action is constant along it.

#### Zero Modes and the Missing Propagator

A propagator is the inverse of the operator in the quadratic part of the action. For Yang–Mills theory that part is `N² − 1` copies of Maxwell's, and §8.3.3 of the quantum field theory book showed that `−k²g^{μν} + k^μk^ν` annihilates `k_ν` and has no inverse. The null direction `A_ν ∝ k_ν` is a pure gauge `∂_να`, the orbit through `A = 0`. With no restoring force along it, the Gaussian integral diverges.

Two variables show the same. The Euclidean action `S = (a/2)(x₁ − x₂)²` is invariant under `x → x + α(1, 1)`; the orbits are the lines `x₁ − x₂ = const`, and `∫d²x e^{−S}` integrates the constant `e^{−S}` along each infinite line. Cut to a box of side `L`, the integral grows like `L√(2π/a)`: the orbit length times the finite integral *across* the orbits, `√(2π/a)`, which is what a physicist wants. Counting people in a hall of mirrors, one must divide out the reflections. In field theory the "length" is `∫Dα = Π_x ∫dα(x)`, one infinite factor per spacetime point. The QED cure, a gauge-fixing term, has an analogue here: add `x₂²/(2ξ)`, which penalizes motion along the orbit.

**Example 9.10** (A zero mode in a gauge-invariant Gaussian). With `a = 2` the program diagonalizes the Hessian with and without the extra term:

```text
--- Example 9.10: A zero mode in a gauge-invariant Gaussian
S = (a/2)(x1 - x2)^2, a = 2.0: Hessian eigenvalues +0.000000, +4.000000
  zero mode (0.707107, 0.707107): the gauge direction x -> x + alpha(1, 1)
  with x2^2/(2 xi), xi = 1.0: eigenvalues 0.438447, 4.561553; det = 2.000000 = a/xi
  with x2^2/(2 xi), xi = 0.25: eigenvalues 1.171573, 6.828427; det = 8.000000 = a/xi
```

The zero mode is the gauge direction. With gauge fixing both eigenvalues are positive and the determinant is `a/ξ`, so the "propagator", the inverse Hessian, exists. This is the whole problem of quantizing a gauge field in a 2 × 2 matrix.

#### A Compact Gauge Orbit

When the gauge group is compact its orbits have finite volume. The model of `gauge_orbit_model_action` takes `x ∈ ℝ²` and

    S = (|x|² − 1)²,

invariant under the rotations SO(2). The orbits are circles; in polar coordinates the angle gives the group volume `2π`, and with `u = r²`

    Z = 2π∫₀^∞ r e^{−(r²−1)²} dr = π∫_{−1}^∞ e^{−v²} dv = (π^{3/2}/2)(1 + erf 1).

`Z` is the group volume times an integral over the space of orbits, the half-line `r ≥ 0`. A straight gauge-fixing line crosses each circle twice, which makes this model the laboratory for [Sub chapter 9.4](#94-where-it-fails-gribov-copies).

**Example 9.11** (A compact gauge orbit: the SO(2) model). Three ways: the module's 2D quadrature `gauge_orbit_partition_function`, the radial integral, and the closed form:

```text
--- Example 9.11: A compact gauge orbit: the SO(2) model
S = (|x|^2 - 1)^2 on R^2:
  Z by 2D quadrature                 = 5.13038121
  Z = 2 pi int r e^-S dr (orbits)    = 5.13038121
  (pi^(3/2)/2)(1 + erf 1)            = 5.13038121
  orbit volume 2 pi = 6.28318531;  Z / (2 pi) = 0.81652553
```

All agree to eight digits. A gauge-fixed calculation must reproduce `Z`, or `Z/2π = 0.81652553` if the group volume is dropped.

#### Exercises

**Exercise 9.10.** For `S = (a/2)(x₁ − x₂)² + x₂²/(2ξ)`, find the Hessian's eigenvalues and show that the lower one tends to 0 as `ξ → ∞`.

<details><summary>Answer</summary>

The Hessian `[[a, −a], [−a, a + 1/ξ]]` has determinant `a/ξ` and trace `2a + 1/ξ`, so `λ± = ½(2a + 1/ξ) ± ½√(4a² + 1/ξ²)`. For `ξ → ∞`, `λ₋ ≈ 1/(2ξ) → 0`, the zero mode. For `a = 2`, `ξ = 1`: `0.438447` and `4.561553`, as in Example 9.10.

</details>

**Exercise 9.11.** In the SO(2) model the orbit through `x = 0` is a single point. Why does it not affect `Z`? Is there an analogue for gauge fields?

<details><summary>Answer</summary>

The origin has measure zero. Configurations fixed by some gauge transformations are called *reducible*; for gauge fields `A = 0` is one, left unchanged by constant transformations. They have measure zero in the functional integral too, but the space of orbits is singular there, which matters for the global gauge-fixing problem.

</details>

### 9.2.2 The Faddeev–Popov Trick

The idea is to write 1 as an integral over the gauge group, factor that integral out, and keep one point per orbit.

#### Inserting One

If `G(θ)` has a single simple zero at `θ₀`, then `∫dθ δ(G(θ)) = 1/|G′(θ₀)|`, so `1 = |G′(θ₀)|∫dθ δ(G(θ))`. For a gauge field, with a condition `G^a(A)` per generator and point (say `∂^μAᵃ_μ`),

    1 = Δ_FP[A] ∫Dα δ(G(A^α)),    Δ_FP[A] = det(δG(A^α)/δα)|_{G(A^α) = 0},

which defines the *Faddeev–Popov determinant*. The formula assumes one solution per orbit. With several, the δ integral gives `Σ_i 1/|G′(θ_i)|` and the "1" is not 1: the Gribov problem of [Sub chapter 9.4](#94-where-it-fails-gribov-copies).

**Example 9.12** (Counting where an orbit crosses the slice). In the SO(2) model, rotating a point of radius `r` by `θ` gives `G = x₂ = r sin θ`, with zeros at `0` and `π` and `|G′| = r` at both. With a narrow Gaussian for δ:

```text
--- Example 9.12: Counting where an orbit crosses the slice
int dtheta delta(r sin theta), delta a Gaussian of width 0.001:
  r = 0.5: integral = 4.000008 (2/r = 4.000000);  with |dG/dtheta| inserted: 2.000000
  r = 1.0: integral = 2.000001 (2/r = 2.000000);  with |dG/dtheta| inserted: 2.000000
  r = 2.0: integral = 1.000000 (2/r = 1.000000);  with |dG/dtheta| inserted: 2.000000
```

The integral is `2/r`, not `1/r`; with the Jacobian inserted it counts the crossings, two per orbit. The recipe assumes one bridge per river, and a line through the origin builds two over every circle.

#### Factoring Out the Orbit Volume

Insert the 1 into the path integral:

    Z = ∫DA e^{iS[A]} = ∫Dα ∫DA Δ_FP[A] δ(G(A^α)) e^{iS[A]}.

The action, the measure `DA` and `Δ_FP` (Exercise 9.13) are gauge invariant, so after the change of variables `A → A^α` the inner integral no longer depends on `α`:

    Z = (∫Dα) · ∫DA Δ_FP[A] δ(G(A)) e^{iS[A]}.

The infinite group volume cancels in every expectation value. What is left integrates over one representative per orbit, with `Δ_FP` correcting for how obliquely the slice cuts the orbits, as a map projection needs a Jacobian to get areas right. Different `G` are different ways of writing 1, so the result cannot depend on `G` as long as it crosses each orbit once.

**Example 9.13** (The answer does not depend on the slice). In the Gaussian of [§9.2.1](#921-the-problem-of-gauge-orbits) take `G = x₁ cos β + x₂ sin β`. A shift by `α(1, 1)` changes `G` by `α(cos β + sin β)`, so `Δ = |cos β + sin β|`. On the slice `x = s(−sin β, cos β)`, `x₁ − x₂ = −s(cos β + sin β)`, and since `G` is a unit-normal coordinate,

    Z_FP(β) = |cos β + sin β| ∫ds e^{−a s²(cos β + sin β)²/2} = √(2π/a).

```text
--- Example 9.13: The answer does not depend on the slice
G = x1 cos(beta) + x2 sin(beta), gauge x -> x + alpha(1, 1), a = 2:
  beta/pi   Delta = cos + sin   Z_FP = Delta int ds e^-S on the slice
  0.0000    +1.000000           1.77245385
  0.1667    +1.366025           1.77245385
  0.3333    +1.366025           1.77245385
  0.5000    +1.000000           1.77245385
  0.6667    +0.366025           1.77245385
  0.7500    +0.000000           slice along the orbits: no gauge fixing
sqrt(2 pi / a) = 1.77245385
```

Every slice gives `√(2π/a) = 1.77245385`, the integral across the orbits. A steep slice samples the orbits densely and gets a small weight, a shallow one the reverse. At `β = 3π/4` the slice runs along the orbits, `Δ = 0`, and the recipe fails: a gauge condition must be transverse to the orbits.

#### Averaging over Gauges: the ξ Term

A δ function is awkward in a path integral. Faddeev and Popov used `G^a = ∂^μAᵃ_μ − ωᵃ(x)` with an arbitrary `ω`. `Δ_FP` does not depend on `ω`, so neither does `Z`, and it may be averaged over `ω` with the normalized weight `exp(−i∫ω²/(2ξ))`. The δ function sets `ω = ∂·A`:

    Z = ∫DA Δ_FP[A] exp(i∫d⁴x [ℒ_YM − (1/2ξ)(∂^μAᵃ_μ)²]).

The QED gauge-fixing term appears, derived rather than postulated, and its inverse is the gluon propagator `−iδ^{ab}(g_{μν} − (1 − ξ)k_μk_ν/k²)/(k² + iε)`, the photon's times `δ^{ab}`. Feynman gauge is `ξ = 1`; Landau gauge, `ξ → 0`, enforces `∂·A = 0` sharply. In the toy, `G = x₂ − ω` averaged with `e^{−ω²/(2ξ)}` adds `x₂²/(2ξ)`, the term of Example 9.10, and the toy's propagator is the inverse Hessian `(ξ/a)[[a + 1/ξ, a], [a, a]]`.

**Example 9.14** (Averaging over gauges: what depends on ξ). The program inverts the gauge-fixed Hessian for three `ξ` and samples one case:

```text
--- Example 9.14: Averaging over gauges: what depends on xi
   xi    <(x1-x2)^2>   <x2^2>     <x1^2>      (from the inverse of the gauge-fixed Hessian)
   0.5   0.500000      0.500000   1.000000
   1.0   0.500000      1.000000   1.500000
   3.0   0.500000      3.000000   3.500000
  sampling xi = 1 (400000 seeded draws): <(x1-x2)^2> = 0.499, <x2^2> = 0.999
```

The gauge-invariant `⟨(x₁ − x₂)²⟩ = 1/a` is the same in every gauge; `⟨x₂²⟩ = ξ` and `⟨x₁²⟩ = ξ + 1/a` are not. In QCD the gluon propagator and individual diagrams depend on `ξ`, cross sections do not. Seeded sampling reproduces both numbers to three digits.

#### Exercises

**Exercise 9.12.** For the Gaussian toy with `G = x₁`, compute `Δ` and `Z_FP`.

<details><summary>Answer</summary>

`G(x + α(1, 1)) = x₁ + α`, so `Δ = 1`; on `x₁ = 0`, `S = ax₂²/2` and `Z_FP = √(2π/a) = 1.772454` for `a = 2`, the `β = 0` row of Example 9.13.

</details>

**Exercise 9.13.** Show that `Δ_FP[A^β] = Δ_FP[A]`, starting from `Δ_FP[A]⁻¹ = ∫Dα δ(G(A^α))`.

<details><summary>Answer</summary>

`Δ_FP[A^β]⁻¹ = ∫Dα δ(G(A^{βα}))`. With `α′ = βα` and the invariance of the group (Haar) measure, `Dα′ = Dα`, this is `Δ_FP[A]⁻¹`. The determinant belongs to the orbit, not to the point on it.

</details>

**Exercise 9.14.** Invert `O^{μν} = −k²g^{μν} + (1 − 1/ξ)k^μk^ν` and check the propagator above (without `i`). Which `ξ` makes it transverse?

<details><summary>Answer</summary>

With `D_{νρ} = −(g_{νρ} − (1 − ξ)k_νk_ρ/k²)/k²`, the `k^μk_ρ` terms of `O·D` carry `−(1 − ξ) − (1 − 1/ξ) + (1 − 1/ξ)(1 − ξ) = 0`, leaving `δ^μ_ρ`. For `ξ = 0`, `k^νD_{νρ} = 0`: Landau gauge is transverse.

</details>

### 9.2.3 Ghosts

For a non-Abelian group `Δ_FP` depends on `A` and cannot be pulled out of the integral. It is kept by writing it as an integral over new fields.

#### Determinants as Grassmann Integrals

[§1.4.2](01-path-integrals.md#142-determinants-propagators-and-pfaffians) showed that a Gaussian integral over Grassmann variables, with `θ_iθ_j = −θ_jθ_i`, `∫dθ 1 = 0` and `∫dθ θ = 1`, puts the determinant in the numerator:

    ∫Π_i dθ̄_i dθ_i exp(−θ̄ᵀMθ) = det M,

while a real bosonic Gaussian gives `(2π)^{N/2}(det M)^{−1/2}` and a complex one `π^N(det M)^{−1}`. One mode shows why: `∫dx e^{−λx²/2} ∝ λ^{−1/2}`, but `∫dθ̄dθ (1 − λθ̄θ) = λ`. So, up to constants,

    Δ_FP[A] ∝ ∫Dc̄Dc exp(i∫d⁴x c̄ᵃ(−δGᵃ/δαᵇ)cᵇ),

with Grassmann fields `cᵃ(x)`, `c̄ᵃ(x)`, one per generator.

**Example 9.15** (A determinant from Grassmann variables). `qfd.grassmann_gaussian` does the Berezin integral in the module's `Grassmann` algebra for a non-symmetric 3 × 3 matrix; the program compares with a bosonic Gaussian of its symmetric part:

```text
--- Example 9.15: A determinant from Grassmann variables
M = [[2, 0.5, -0.3], [0.1, 1.5, 0.4], [-0.2, 0.3, 1]]:
  ghost pair  int dcbar dc e^(-cbar M c) = 2.57100000;  det M = 2.57100000
  real boson  int d^3x e^(-x.Ms.x/2)     = 9.92378327;  (2 pi)^(3/2) det(Ms)^(-1/2) = 9.92378327
```

The Grassmann integral is `det M = 2.571`, which the program also gets by cofactors, `2(1.5 − 0.12) − 0.5(0.1 + 0.08) − 0.3(0.03 + 0.3)`. One determinant up, one down: a ghost pair cancels a complex boson with the same operator, which is how ghosts will cancel unphysical gluons.

#### The Ghost Lagrangian

For `G^a = ∂^μAᵃ_μ − ωᵃ`, `δG^a = (1/g)∂^μ(D_μα)ᵃ`, so the Faddeev–Popov operator is `(1/g)∂^μD_μ^{ab}` with `D_μ^{ab} = ∂_μδ^{ab} + gf^{acb}Aᶜ_μ`. Dropping `1/g`,

    ℒ = −¼Fᵃ_μνF^{aμν} − (1/2ξ)(∂^μAᵃ_μ)² + c̄ᵃ(−∂^μD_μ^{ab})cᵇ.

The *Faddeev–Popov ghosts* `c`, `c̄` are scalars with a Klein–Gordon kinetic term but Fermi statistics, a violation of spin and statistics that is harmless because they never appear as external particles. Expanding `D` gives a ghost–ghost–gluon vertex; in the conventions of Peskin and Schroeder the ghost propagator is `iδ^{ab}/(p² + iε)` and the vertex `−gf^{abc}p^μ`, with `p` the outgoing ghost momentum. In QED the operator is `∂²`, field independent, and the ghosts decouple, which is why the quantum field theory book never met them.

**Example 9.16** (The Faddeev–Popov matrix in a constant SU(2) background). A constant `A` satisfies `∂·A = 0`. On a ghost plane wave `cᵃ ∝ εᵃe^{ik·x}` the Euclidean operator `−∂_μD_μ` becomes

    M = k²·1 − g nᵇT_Aᵇ,    nᵇ = k·Aᵇ,

and for SU(2) the eigenvalues of `n·T_A` are `−|n|, 0, |n|`, so `det M = k²(k⁴ − g²n²)`. At `k² = 1`, `g = 1`, with `n = A n̂`:

```text
--- Example 9.16: The Faddeev-Popov matrix in a constant SU(2) background
Euclidean, k^2 = 1, n^b = k.A^b = A nhat, nhat = (0.6, 0, 0.8), g = 1:
    A     eigenvalues of M = k^2 - g n.T_A        det M      k^2 (k^4 - g^2 n^2)
   0.0   +1.000000 +1.000000 +1.000000       +1.000000   +1.000000
   0.5   +0.500000 +1.000000 +1.500000       +0.750000   +0.750000
   1.0   +0.000000 +1.000000 +2.000000       +0.000000   +0.000000
   1.5   -0.500000 +1.000000 +2.500000       -1.250000   -1.250000
QED (f = 0): M = k^2 for every A
```

At `A = 0` the matrix is `k²·1`, as in QED. As the field grows one eigenvalue falls, vanishes at `g|n| = k²` and turns negative: the operator acquires a zero mode and its determinant changes sign. Perturbation theory, an expansion about `A = 0`, never gets there; [§9.4.2](#942-gribov-copies-in-gauge-theories) shows what happens when one does.

#### Ghost Loops and the Minus Sign

Each closed ghost loop carries `−1`, like a fermion loop, and that is their purpose. In Feynman gauge the four components of `Aᵃ_μ` propagate like four scalars, two of them, timelike and longitudinal, unphysical. In QED they decouple from conserved currents (§8.3.2 of the quantum field theory book); in Yang–Mills theory the self-couplings feed them inside gluon loops, and ghost loops subtract them. In the free theory the bookkeeping is a count of determinants: four components give `det(−∂²)^{−4/2}`, the ghost pair `det(−∂²)^{+1}`, net `det^{−1}`, the determinant of two real scalars. In `d` dimensions, `d − 2` polarizations. Ghosts are like the entries of a double-entry ledger that record a debit for every phantom credit.

**Example 9.17** (Two polarizations from four components and two ghosts). On a periodic 4⁴ lattice (Euclidean) the program builds `K = −Δ_lat + m²` with `qfd.free_field_kernel`, a small mass `m = 0.5` removing the constant zero mode, and checks `ln det K` against the Fourier sum `Σ_p ln(m² + Σ_μ 4 sin²(p_μ/2))`:

```text
--- Example 9.17: Two polarizations from four components and two ghosts
periodic 4^4 lattice, IR mass 0.5: ln det K = 520.478791 (matrix), 520.478791 (Fourier sum)
  4 components, Feynman gauge: -(4/2) ln det K = -1040.957582
  ghost pair c, cbar:          +ln det K       = +520.478791
  total ln Z = -520.478791 = 2 x (one real scalar, -260.239395)
```

The total is exactly two real scalars. With interactions both determinants become field dependent, and the cancellation must be proved diagram by diagram; [Sub chapter 9.3](#93-brst-symmetry) does it with a symmetry.

#### Exercises

**Exercise 9.15.** Do `∫dθ̄₁dθ₁dθ̄₂dθ₂ exp(−Σ_{ij} θ̄_iM_{ij}θ_j)` by hand.

<details><summary>Answer</summary>

Only `½(θ̄ᵀMθ)²` contains all four generators: `M₁₁M₂₂` multiplies `2θ̄₁θ₁θ̄₂θ₂`, since even pairs commute, and `M₁₂M₂₁` multiplies `θ̄₁θ₂θ̄₂θ₁ + θ̄₂θ₁θ̄₁θ₂ = −2θ̄₁θ₁θ̄₂θ₂` (moving `θ₁` left past two odd generators, then `θ₂θ̄₂ = −θ̄₂θ₂`). Since `∫dθ̄dθ θ̄θ = −1` for each pair, the measure gives `(−1)² = 1`, and the result is `M₁₁M₂₂ − M₁₂M₂₁`.

</details>

**Exercise 9.16.** Expand `c̄ᵃ(−∂^μD_μ^{ab})cᵇ`. Why do ghosts couple to gluons but not to quarks?

<details><summary>Answer</summary>

`−c̄ᵃ∂²cᵃ − gf^{acb}c̄ᵃ∂^μ(Aᶜ_μcᵇ)`, or after integrating by parts `∂^μc̄ᵃ∂_μcᵃ + gf^{acb}(∂^μc̄ᵃ)Aᶜ_μcᵇ`. The gauge condition involves only `A`, so its variation does too.

</details>

**Exercise 9.17.** How many physical polarizations does a gauge field have in `d = 3, 4, 10`?

<details><summary>Answer</summary>

`d − 2`: 1, 2 and 8, the directions transverse to a light-like momentum.

</details>

**Exercise 9.18.** Replace SU(2) in Example 9.16 by SU(3) with `n` along `T³`, where `T_A³` has eigenvalues `±1`, `±½` (twice each) and `0` (twice). Where is the first zero mode?

<details><summary>Answer</summary>

`k² − gnλ` first vanishes at `g|n| = k²` (from `λ = ±1`); the `λ = ±½` modes follow at `2k²`. The program confirms the spectrum of `T_A³`.

</details>

## 9.3 BRST Symmetry

Gauge fixing destroys gauge invariance on purpose. What replaces it is a global symmetry with an anticommuting parameter, found by Becchi, Rouet and Stora (1976) and independently by Tyutin, which mixes the gauge field with the ghosts. It proves what the Faddeev–Popov recipe promises but does not guarantee: physical results do not depend on the gauge, and negative-norm states never appear in a probability.

### 9.3.1 The BRST Transformation

The transformation is a gauge transformation whose parameter is the ghost. To make it square to zero without the equations of motion, one more field is needed.

#### The Auxiliary Field

Write the gauge-fixing term with the *Nakanishi–Lautrup field* `Bᵃ(x)`:

    ℒ = −¼Fᵃ_μνF^{aμν} + Bᵃ∂^μAᵃ_μ + (ξ/2)BᵃBᵃ + c̄ᵃ(−∂^μD_μ^{ab})cᵇ.

`B` has no kinetic term; its equation `∂·Aᵃ + ξBᵃ = 0` gives `Bᵃ = −∂·Aᵃ/ξ`, and substituting back gives `−(∂·A)²/ξ + (∂·A)²/(2ξ) = −(∂·A)²/(2ξ)`. In the path integral the Gaussian `B` integral reproduces this exactly. At `ξ = 0`, `B` is a Lagrange multiplier imposing `∂·A = 0`. As in mechanics, a constraint can be solved or kept with a multiplier, and the multiplier form keeps the symmetry visible.

**Example 9.18** (Integrating out the auxiliary field B). In Euclidean form, `∫dB exp(−ξB²/2 + iBG)` with `G` standing for `∂·A`; completing the square gives `√(2π/ξ)e^{−G²/(2ξ)}`:

```text
--- Example 9.18: Integrating out the auxiliary field B
Euclidean: int dB exp(-xi B^2/2 + i B G) against sqrt(2 pi/xi) exp(-G^2/(2 xi)):
  xi = 2.0, G = 0.8: quadrature 1.51038554 (imaginary part < 1e-12), closed form 1.51038554
  xi = 0.5, G = 1.5: quadrature 0.37363052 (imaginary part < 1e-12), closed form 0.37363052
```

The odd part integrates to zero and the even part is a Gaussian of width `√ξ` in `G`: the averaging over gauges of [§9.2.2](#922-the-faddeevpopov-trick) run backwards.

#### Nilpotency and the Jacobi Identity

With a constant Grassmann `ε`, the BRST transformation is `δX = εsX`:

    sAᵃ_μ = (D_μc)ᵃ,   sψ = igcᵃTᵃψ,   scᵃ = −(g/2)f^{abc}cᵇcᶜ,   sc̄ᵃ = Bᵃ,   sBᵃ = 0.

On `A` and `ψ` it is a gauge transformation with `αᵃ = gεcᵃ`, so `ℒ_YM` and the matter Lagrangian are invariant. `s` is an odd derivation, `s(XY) = (sX)Y ± X(sY)` with `−` for odd `X`, and the rule for `c` makes it *nilpotent*, `s² = 0` on every field. On `c`, `s²cᵃ ∝ f^{abe}f^{ecd}cᵇcᶜcᵈ`, and since the ghosts anticommute only the antisymmetrized coefficient survives, which is the Jacobi sum. On `A`, the one-`f` terms cancel and the two-`f` terms form a Jacobi sum (Exercise 9.19). On `c̄` and `B`, trivially.

Any `s(X)` is then BRST invariant, and the gauge-fixing and ghost terms are of this form:

    s[c̄ᵃ(∂^μAᵃ_μ + ξBᵃ/2)] = Bᵃ(∂^μAᵃ_μ + ξBᵃ/2) − c̄ᵃ∂^μ(D_μc)ᵃ,

the minus sign from moving `s` past `c̄`. So `ℒ = ℒ_YM + s(Ψ)` with the *gauge-fixing fermion* `Ψ = c̄ᵃ(∂·Aᵃ + ξBᵃ/2)`. Geometrically, `c` is a differential `dα` on the gauge group, `sc = −(g/2)fcc` is the group's Maurer–Cartan equation, and `s` acts like the exterior derivative, whose square vanishes as mixed partial derivatives commute.

**Example 9.19** (s² = 0 on the ghosts needs the Jacobi identity). The program represents the `cᵃ` as generators of the module's `Grassmann` algebra, builds `scᵃ`, and applies `s` again term by term, `s(c^{i₁}c^{i₂}) = (sc^{i₁})c^{i₂} − c^{i₁}(sc^{i₂})`; it does the same for a constant field, `sAᵃ = gf^{abc}Aᵇcᶜ`, and for the counterfeit `f` of Example 9.3:

```text
--- Example 9.19: s^2 = 0 on the ghosts needs the Jacobi identity
SU(2), g = 1.0: max coefficient of s^2 c^a < 1e-15; of s^2 A^a (constant A) < 1e-15
SU(3), g = 0.7: max coefficient of s^2 c^a < 1e-15; of s^2 A^a (constant A) < 1e-15
counterfeit f of Example 9.3: max coefficient of s^2 c^a = 0.0750
```

For SU(2) and SU(3) every coefficient of `s²c` and `s²A` vanishes. For the counterfeit, `s²c` has a coefficient 0.075, which the program reproduces independently as `g²/2` times the antisymmetrized `f^{abr}f^{bpq}`. BRST symmetry exists only for genuine Lie algebras.

#### Exercises

**Exercise 9.19.** Show that `s²Aᵃ_μ = 0` follows from the Jacobi identity, and that `s²cᵃ = 0` *is* it.

<details><summary>Answer</summary>

`s²Aᵃ_μ = ∂_μ(scᵃ) + gf^{abc}(D_μc)ᵇcᶜ + gf^{abc}Aᵇ_μ(scᶜ)`. The terms without `A`: `−(g/2)f^{abc}∂_μ(cᵇcᶜ) + gf^{abc}(∂_μcᵇ)cᶜ`, and since `f^{abc}cᵇ∂_μcᶜ = f^{abc}(∂_μcᵇ)cᶜ` (swap the odd factors and relabel `b ↔ c`), they cancel. The terms `g²f^{abc}f^{bde}Aᵈcᵉcᶜ − (g²/2)f^{abc}f^{cde}Aᵇcᵈcᵉ` are antisymmetric in the ghosts and combine into a Jacobi sum. For the ghost, `s²cᵃ = (g²/2)f^{abc}f^{bde}cᵈcᵉcᶜ`, whose coefficient antisymmetrized over `(d, e, c)` is the Jacobi combination.

</details>

**Exercise 9.20.** Check `s²ψ = 0`.

<details><summary>Answer</summary>

`s(igcᵃTᵃψ) = ig(scᵃ)Tᵃψ − igcᵃTᵃ(sψ) = −(ig²/2)f^{abc}cᵇcᶜTᵃψ + g²cᵃcᵇTᵃTᵇψ`. Antisymmetry of `cᵃcᵇ` gives `cᵃcᵇTᵃTᵇ = ½cᵃcᵇ[Tᵃ, Tᵇ] = (i/2)f^{abc}cᵃcᵇTᶜ`, and after relabelling the two terms cancel.

</details>

**Exercise 9.21.** Give `c` ghost number +1, `c̄` −1, and `A`, `ψ`, `B` 0. Show that `s` raises it by 1, and explain why `Ψ` must have ghost number −1.

<details><summary>Answer</summary>

`sA = Dc` (0 → 1), `sc ∝ cc` (1 → 2), `sc̄ = B` (−1 → 0), `sψ ∝ cψ` (0 → 1). A Lagrangian term must have ghost number 0, so `s(Ψ)` requires `Ψ` at −1: one antighost, as in `c̄(∂·A + ξB/2)`.

</details>

### 9.3.2 Gauge Independence and Unitarity

Two consequences make the gauge-fixed theory trustworthy: exact terms cannot change physical answers, and exact states cannot be observed.

#### Exact Terms Do Not Matter

A quantity `sX` is *BRST-exact*; one with `sO = 0` is *BRST-closed*. The change of variables `φ → φ + εsφ` leaves action and measure invariant (the Jacobian is 1 because `f^{aab} = 0`), so `⟨X⟩ = ⟨X + εsX⟩` and

    ⟨sX⟩ = 0,    ⟨O sX⟩ = ±⟨s(OX)⟩ = 0  for closed O.

The `ξ`-dependence of the action is `∂ℒ/∂ξ = B²/2 = s(c̄B/2)`, so `∂⟨O⟩/∂ξ = i⟨O∫s(c̄B/2)⟩ = 0` for every closed `O`. Any change `δΨ` of the gauge-fixing fermion likewise adds `s(δΨ)`. Gauge-invariant operators such as `Tr F²` or a Wilson loop are closed, so their expectation values and the S-matrix between physical states are the same in every gauge. An exact term is like a total derivative: it changes the integrand everywhere and the integral nowhere.

**Example 9.20** (Z does not depend on ξ or on the gauge condition). In the Gaussian toy take `G = x₂ + γx₁`, so `Δ = 1 + γ`, and the auxiliary `B` with weight `ξ`. After the `B` integral,

    Z(ξ, γ) = (1 + γ)√(2π/ξ) ∫d²x exp(−(a/2)(x₁ − x₂)² − (x₂ + γx₁)²/(2ξ)).

The quadratic form has determinant `a(1 + γ)²/ξ`, so every `ξ` and `γ` cancels and `Z = (2π)^{3/2}/√a`. By quadrature:

```text
--- Example 9.20: Z does not depend on xi or on the gauge condition
G = x2 + gamma x1, Delta = 1 + gamma, B integrated, a = 2:
   xi    gamma   Z(xi, gamma) by 2D quadrature
   0.5     0.0    11.13665599
   1.0     0.0    11.13665599
   3.0     0.0    11.13665599
   1.0     0.5    11.13665599
   1.0     2.0    11.13665599
(2 pi)^(3/2)/sqrt(a) = 11.13665599
```

Five gauges, one answer. Both the ghost factor `1 + γ` and the `B` normalization are needed. At `γ = −1` the condition `x₂ = x₁` is an orbit, `Δ = 0`, and gauge fixing fails, as at `β = 3π/4` in Example 9.13.

#### Physical States as Cohomology

The BRST charge `Q_B` generates `s`, `[Q_B, X} = sX` (commutator or anticommutator by statistics), and `Q_B² = 0`. The covariant state space contains timelike and longitudinal gluons and ghosts, with an indefinite inner product, as §8.3.1 of the quantum field theory book found for the photon. Physical states satisfy

    Q_B|phys⟩ = 0,    with |phys⟩ ~ |phys⟩ + Q_B|χ⟩.

Exact states `Q_B|χ⟩` are closed, and since `Q_B` is self-adjoint in the indefinite metric they are orthogonal to every closed state, themselves included: `⟨phys|Q_Bχ⟩ = ⟨Q_B phys|χ⟩ = 0`. Adding one changes no probability, and the physical space is *closed modulo exact*, the *cohomology* of `Q_B`. For the photon this is Gupta–Bleuler, where `|ψ⟩` and `|ψ⟩ + |k⟩` are the same state. It is the pattern of de Rham cohomology, closed forms modulo exact ones, with `Q_B² = 0` for `d² = 0`.

**Example 9.21** (Physical states as the cohomology of Q). Six states model one gluon momentum: transverse gluons `T1, T2`, unphysical gluons `a, b`, a ghost `c` and an antighost `c̄`, with `Q: a → c, c̄ → b`. The metric pairs `a` with `b` and `c` with `c̄`, like the light-like `n̄` and `k` of Example 9.22:

```text
--- Example 9.21: Physical states as the cohomology of Q
states T1, T2, a, b, c, cbar; Q a = c, Q cbar = b; metric: <Ti|Ti> = 1, <a|b> = 1, <c|cbar> = 1
  Q^2 = 0: < 1e-15;  Q self-adjoint in the metric: < 1e-15
  metric eigenvalues: -1 -1 +1 +1 +1 +1  (two negative norms)
  dim ker Q = 4, dim im Q = 2, cohomology dimension = 2
  metric on ker Q: eigenvalues +0.000000 +0.000000 +1.000000 +1.000000
  im Q is null and orthogonal to ker Q: < 1e-15
```

The full space has two negative-norm directions. Closed states: `T1, T2, b, c`; exact: `b, c`; the cohomology is two-dimensional. On the closed subspace the metric is `1, 1, 0, 0`, positive on the transverse states and zero on the exact ones, which can be dropped.

#### The Kugo–Ojima Quartet

Kugo and Ojima (1979) showed how this works in the full theory. For free fields `sA_μ = ∂_μc`, so `Q_B` maps a gluon of polarization `ε` to a ghost with amplitude `∝ k·ε`: the gluon polarized along the light-like `n̄` (with `k·n̄ ≠ 0`) goes to `c`, the state `a` above. And `sc̄ = B ∝ ∂·A` maps the antighost to the gluon polarized along `k`, the state `b`. These four states form a *quartet* that contributes zero to every unitarity sum: whatever a timelike or longitudinal gluon puts into an intermediate state, a ghost pair takes out. The S-matrix is unitary on the two transverse polarizations although the state space has negative norms.

The polarization sum shows what must cancel. For light-like `k`, with light-like `n̄`, `k·n̄ = 1`, and transverse `ε₁, ε₂`,

    −g^{μν} = ε₁^με₁^ν + ε₂^με₂^ν − (k^μn̄^ν + n̄^μk^ν)/(k·n̄).

A cut gluon line in Feynman gauge carries `−g^{μν}`, so contracted with an amplitude `J^μ` it adds `−2Re[(k·J)(n̄·J*)]/(k·n̄)` to the transverse sum. In QED `k·J = 0`. For a non-Abelian amplitude with another gluon unphysical, `k·J ≠ 0`, and this term is what the ghosts cancel.

**Example 9.22** (The polarization sum and what the ghosts must cancel). With `k = 1.3(1, 0.36, 0.48, 0.8)`:

```text
--- Example 9.22: The polarization sum and what the ghosts must cancel
k = 1.3 (1, 0.36, 0.48, 0.8): k.k = < 1e-14, nbar.nbar = < 1e-14, k.nbar = 1.000000
  -g^mu nu = sum over 2 transverse eps eps - (k nbar + nbar k)/(k.nbar): < 1e-14
  conserved     J: -J.J* = +4.467233, transverse sum = +4.467233, difference +0.000000
  not conserved J: -J.J* = +2.148768, transverse sum = +4.467233, difference -2.318465
```

`k` and `n̄` have zero norm and mutual product 1, the pairing of `a` and `b` in Example 9.21. For a conserved current the sums agree; for a non-conserved one they differ by `−2.318465`, matching `−2Re[(k·J)(n̄·J*)]/(k·n̄)`.

#### Exercises

**Exercise 9.22.** Show that `Q_B|χ⟩` has zero norm and is orthogonal to every closed state. Which property of `Q_B` is used?

<details><summary>Answer</summary>

`⟨ψ|Q_Bχ⟩ = ⟨Q_Bψ|χ⟩ = 0` for closed `ψ`, and `Q_B|χ⟩` is itself closed, so its norm vanishes. The property is self-adjointness in the indefinite metric. Example 9.21 checks both.

</details>

**Exercise 9.23.** In Example 9.20, what goes wrong without the factor `1 + γ`, or without `√(2π/ξ)`?

<details><summary>Answer</summary>

Without `1 + γ`, `Z = (2π)^{3/2}/(√a|1 + γ|)` depends on the slice; without `√(2π/ξ)`, `Z ∝ √ξ`. They are the toy's ghost determinant and `B` integral.

</details>

**Exercise 9.24.** Write the QED BRST transformations and show that `Q_B|phys⟩ = 0` on one-photon states is the Gupta–Bleuler condition `k·ε = 0`.

<details><summary>Answer</summary>

`sA_μ = ∂_μc`, `sc = 0`, `sc̄ = B`, `sψ = iecψ`. `Q_B` maps a photon of polarization `ε` to a ghost with amplitude `∝ k·ε`, so the closed one-photon states have `k·ε = 0`: the transverse photons and the zero-norm photon along `k`, which is exact.

</details>

## 9.4 Where It Fails: Gribov Copies

Everything so far assumed that `G(A^α) = 0` has one solution per orbit. Gribov (1978) showed that for the Coulomb and Landau gauges of a non-Abelian theory it does not: large fields have several gauge-equivalent *copies* satisfying the same condition. Perturbation theory, near `A = 0`, never notices; a non-perturbative definition does. This sub chapter sees the problem in the SO(2) model, then on a lattice ring, and ends with the theorem that no continuous gauge condition escapes it.

### 9.4.1 Gribov Copies in Two Variables

A straight gauge-fixing line through the origin crosses every circle of the SO(2) model twice: the simplest Gribov problem.

#### Two Crossings per Orbit

Fix `S = (|x|² − 1)²` with `G = x₂ = 0`. Rotating `(x₁, 0)` by `θ` gives `x₂ = x₁ sin θ`, so `∂G/∂θ = x₁` and the naive determinant is `Δ = |x₁|`. With the group volume restored,

    Z_naive = 2π ∫_{−∞}^{∞} dx₁ |x₁| e^{−S(|x₁|)} = 2 · 2π∫₀^∞ r e^{−S(r)} dr = 2Z.

The line meets the orbit of radius `r` at `x₁ = +r` and `x₁ = −r`, two *Gribov copies*, the factor 2 of Example 9.12.

**Example 9.23** (Two Gribov copies per orbit). `qfd.gauge_fixed_partition_function("naive")`:

```text
--- Example 9.23: Two Gribov copies per orbit
gauge condition G = x2 = 0; each circle crosses it at x1 = +r and x1 = -r, |dG/dtheta| = r:
  Z without gauge fixing        = 5.13038121
  2 pi int dx1 |x1| e^-S        = 10.26076242   ratio 2.000000
```

Exactly twice the `Z` of Example 9.11: each orbit is counted from both sides of the origin.

#### Counting the Copies

The insertion of 1 must count every solution:

    ∫dθ δ(G(x^θ)) = Σ_i 1/|∂G/∂θ(θ_i)|,    so    1/Δ = Σ_copies 1/|∂G/∂θ|.

Both copies have `|∂G/∂θ| = r`, so `Δ = r/2 = |x₁|/2`, the module's `"copies"` mode. Alternatively keep only `x₁ > 0`, which contains one copy per orbit, a *fundamental modular region* (Exercise 9.25).

**Example 9.24** (Counting the copies restores Z). With `Δ = |x₁|/2`:

```text
--- Example 9.24: Counting the copies restores Z
  1/Delta = 1/r + 1/r, Delta = |x1|/2:  2 pi int dx1 (|x1|/2) e^-S = 5.13038121
  closed form (pi^(3/2)/2)(1 + erf 1)                   = 5.13038121
```

Here every orbit has exactly two copies, so the naive error is a constant factor that cancels in every normalized `⟨O⟩ = Z_O/Z`. The real problem is worse: the number of copies depends on the field, and the copies do not share the sign of the determinant. [§9.4.2](#942-gribov-copies-in-gauge-theories) shows both; the sign comes first.

#### The Signed Determinant

A Grassmann integral returns `det(δG/δα)` with its sign; it cannot take an absolute value. In perturbation theory the sign is fixed (the operator is near `−∂²`, positive in Euclidean signature). Over a whole orbit it is not: the module's `"signed"` mode uses `Δ = x₁`, what ghosts compute, and the copies `±r` cancel. This is not special to straight lines. On a closed orbit any smooth gauge function `G(θ)` is periodic, so its slope at successive simple zeros alternates in sign, and the signed count `Σ_i sign G′(θ_i) = ∫dθ G′δ(G)` vanishes however many copies there are. A road around a lake crosses the shore as often going in as coming out.

**Example 9.25** (The signed determinant cancels the copies). The signed integral, then four gauge functions on the unit circle, with the copies and signed count computed from the slopes at the zeros and by integrating `|G′|δ(G)` and `G′δ(G)` with a smeared δ:

```text
--- Example 9.25: The signed determinant cancels the copies
  Delta = x1 (signed): 2 pi int dx1 x1 e^-S = 0.0
gauge conditions on one orbit theta in [0, 2 pi), r = 1: copies and the signed count
  G = sin t               : 2 copies; sum of signs +0;  int |G'| delta(G) = 2.0000, int G' delta(G) = +0.0000
  G = sin t - 0.3         : 2 copies; sum of signs +0;  int |G'| delta(G) = 2.0000, int G' delta(G) = +0.0000
  G = sin t + 1.5 sin 3t  : 6 copies; sum of signs +0;  int |G'| delta(G) = 6.0000, int G' delta(G) = +0.0000
  G = cos 2t + 0.5 sin t  : 4 copies; sum of signs +0;  int |G'| delta(G) = 4.0000, int G' delta(G) = +0.0000
```

With 2, 2, 6 and 4 copies, the signed count is always zero. This is Neuberger's theorem in miniature: a ghost integral over a compact orbit sums the copies with alternating signs, and on the lattice, where the gauge group is compact at every site, the BRST-gauge-fixed partition function and every expectation value become `0/0` (Neuberger 1987).

#### Exercises

**Exercise 9.25.** Restrict the slice to `x₁ > 0` and show that `Δ = |x₁|` gives `Z`.

<details><summary>Answer</summary>

`2π∫₀^∞ x₁ e^{−S(x₁)} dx₁` is the polar form of `Z` with `r = x₁`, `(π^{3/2}/2)(1 + erf 1) = 5.13038121`, as the program finds.

</details>

**Exercise 9.26.** For the slice `G = x₂ − c`, show that a circle has two copies with `|∂G/∂θ| = √(r² − c²)` if `r > |c|` and none if `r < |c|`, and compute `Z_slice` with `Δ = |x₁|/2` for `c = 0.5`.

<details><summary>Answer</summary>

`r sin θ = c` has two solutions for `r > |c|`, at `x₁ = ±√(r² − c²)`, and none otherwise; `∂x₂/∂θ = x₁`. With `x₁dx₁ = r dr` and `u = r²`, `Z_slice = π∫_{c²}^∞ e^{−(u−1)²}du = (π^{3/2}/2)(1 + erf(1 − c²)) = 4.76413791`, short of `Z` by `2π∫₀^{0.5} r e^{−S}dr = 0.36624330`, the weight of the orbits the slice misses.

</details>

**Exercise 9.27.** Show that `∫₀^{2π} G′(θ)δ(G(θ))dθ = 0` for smooth periodic `G` with simple zeros. What does `∫|G′|δ(G)dθ` count?

<details><summary>Answer</summary>

On each monotonic piece substitute `u = G(θ)`: each crossing of `u = 0` gives `+1` going up and `−1` going down, and a periodic function crosses equally often each way. With `|G′|` every crossing gives `+1`: it counts the copies.

</details>

### 9.4.2 Gribov Copies in Gauge Theories

In a field theory the copies are many, their number depends on the field, and their determinants have both signs. A ring of compact U(1) links shows all three.

#### Copies on a Lattice Ring

Each link `x → x + 1` of an `N`-site ring carries an angle `θ_x`, the lattice `aA(x)`, as in [§12.1.2](12-lattice-field-theory.md#1212-gauge-fields-on-links). A gauge transformation acts as `θ_x → θ_x + α_{x+1} − α_x`, and the only invariant is the *holonomy* `Φ = Σθ_x mod 2π`, the lattice `∮A dx`. *Lattice Landau gauge* maximizes

    F(α) = Σ_x cos θ_x^α.

Its stationary points satisfy `sin θ_y^α = sin θ_{y−1}^α`, the lattice `∂·A = 0`, so every angle is `β` or `π − β`, with `β` fixed by the holonomy. The Faddeev–Popov operator is minus the Hessian,

    M = Σ_x cos θ_x (e_{x+1} − e_x)(e_{x+1} − e_x)ᵀ,

a Laplacian with link weights `cos θ_x`. It depends on the field, like `∂·D`, because the links are compact. The equal-angle copies, `Nβ = Φ + 2πk` with `|β| < π/2`, are local maxima, the configurations a gauge-fixing algorithm finds; there is one for each `k` with `|Φ + 2πk| < Nπ/2`, about `N/2`. Copies with angles at `π − β` are saddles or minima. The chapter's program enumerates all of them with a helper, `ring_copies`, and cross-checks small rings by Newton's method from random gauges.

**Example 9.26** (Gribov copies of lattice Landau gauge on a ring). For `Φ = 0.5`:

```text
--- Example 9.26: Gribov copies of lattice Landau gauge on a ring
U(1) ring, N links, holonomy Phi = 0.5; copies = stationary points of sum_x cos theta_x
    N   copies   local maxima   (closed form: #k with |Phi + 2 pi k| < N pi/2)
    3        6     1            1
    4       12     2            2
    8      280     4            4
   16   102960     8            8
brute-force root finding from 3000 random gauges: N = 3 finds 6, N = 4 finds 12
N = 3 with Phi = 3.0: 2 local maxima (Phi = 0.5: 1)
```

The solutions of the gauge condition grow combinatorially, to 102 960 for 16 links, and the maxima linearly with the volume. Root finding confirms the 6 and 12 solutions for `N = 3, 4`. And the count depends on the field: `N = 3` has one maximum at `Φ = 0.5` and two at `Φ = 3.0`. No constant factor can divide that out.

#### Neuberger's Zero

`F` is a smooth function on the gauge transformations, a torus `T^{N−1}` once the global rotation is fixed by `α₀ = 0`. By Morse theory (the Poincaré–Hopf theorem), its stationary points counted with the sign of the Hessian determinant add up to the *Euler characteristic*, which is 0 for a torus: every peak on a doughnut is balanced by passes. Up to a fixed overall sign, that is the sign of the Faddeev–Popov determinant, so

    Σ_copies sign det′M = χ(T^{N−1}) = 0,

which is what the ghost integral computes. Neuberger (1987) made the argument for lattice gauge theory with any compact group: numerator and denominator of every expectation value vanish.

**Example 9.27** (Neuberger's zero: the signed sum over copies). `det′M`, the product of the nonzero eigenvalues, at every copy, checked with the matrix-tree theorem `det′M = N Σ_x Π_{y≠x} w_y`:

```text
--- Example 9.27: Neuberger's zero: the signed sum over copies
    N   copies   sum of |det' M|        sum of sign(det' M)
    3        6   2.043136e+01           +0
    4       12   3.228799e+01           +0
    8      280   2.421465e+03           +0
   16   102960   1.839506e+06           +0
```

The absolute determinants are large, the signed sum is zero. For `N = 3`: one maximum (`+`), three saddles (`−`), two minima (`+`), `1 − 3 + 2 = 0`, the Euler characteristic of the two-torus. A ghost integral cannot tell a peak from a pass.

#### Horizons and Singer's Theorem

Gribov proposed restricting the integral to the *first Gribov region* `Ω`, the Landau-gauge configurations where `−∂·D` is positive; its boundary, where the lowest eigenvalue reaches zero, is the *Gribov horizon* of Example 9.16. Inside `Ω` the ghosts compute `|det|`, but `Ω` still contains copies, and the fundamental modular region inside it is not known explicitly. A cleverer gauge condition does not help: Singer (1978) proved that for a non-Abelian theory on the four-sphere `S⁴` (compactified spacetime) no continuous gauge condition selects exactly one representative per orbit. The space of orbits is twisted, as a Möbius strip cannot be combed into a cylinder, so a continuous slice crosses some orbits several times or misses some (Exercise 9.26 shows a slice missing orbits).

Where are the copies? Roughly where `g|A|` competes with the smallest momentum of the box, `k_min = 2π/L`. For a constant SU(2) field along one direction, Example 9.16's lowest eigenvalue `k_min² − gk_minA` vanishes at `gA = k_min`.

**Example 9.28** (The Gribov horizon comes closer in a larger box). Root finding for four box sizes, and the holonomy at the horizon:

```text
--- Example 9.28: The Gribov horizon comes closer in a larger box
constant SU(2) background A^b_mu = A nhat^b delta_mu1, g = 1, periodic box of side L, Euclidean:
     L    k_min = 2 pi/L   A at which the lowest FP eigenvalue crosses zero
      4   1.570796         1.570796
      8   0.785398         0.785398
     16   0.392699         0.392699
     32   0.196350         0.196350
at the horizon g A L = 2 pi: adjoint holonomy exp(i g A L nhat.T_A) = 1: < 1e-14; fundamental holonomy = -1.000000 x 1
```

The horizon distance falls like `1/L`: in infinite volume, fields arbitrarily close to `A = 0` reach it through the infrared modes. This field has zero field strength, and at the horizon its adjoint holonomy is the identity, so it is the gauge transform of `A = 0` by `U = exp(i(2πx/L)n̂·T)`, periodic on the adjoint fields of pure Yang–Mills theory though `−1` in the fundamental. The vacuum has a copy on the horizon. Large volumes and the infrared, where the recipe fails, are where QCD confines.

What survives? Perturbation theory near `A = 0` is unaffected: the Feynman rules of this chapter, the β function of [Chapter 10](10-asymptotic-freedom.md) and the precision tests of QCD stand. Non-perturbatively, one route restricts the integral to the Gribov region, the program of Gribov and Zwanziger, which changes the infrared gluon and ghost propagators. The other avoids gauge fixing: on a lattice the gauge group at each site is compact, its volume finite, and gauge-invariant quantities are computed with no gauge fixing at all, the subject of [Chapter 12](12-lattice-field-theory.md).

#### Exercises

**Exercise 9.28.** For `N = 32`, `Φ = 0.5`, how many local maxima are there? Compare `det′M` of the two with the smallest `|β|`.

<details><summary>Answer</summary>

`|0.5 + 2πk| < 16π` gives `k = −8, …, 7`: 16. With equal weights the matrix-tree theorem gives `det′M = N² cos^{N−1}β`: for `k = 0`, `β = 0.0156` and `cos^{31}β = 0.996`; for `k = −1`, `β = −0.181` and `cos^{31}β = 0.601`. The copies carry different weights, so even the maxima do not reduce to a constant factor.

</details>

**Exercise 9.29.** Where is the horizon of Example 9.28 for `L = 100`, and why is infinite volume the dangerous limit?

<details><summary>Answer</summary>

`gA = 2π/100 = 0.062832`. The smallest momentum `2π/L` goes to zero, so ever weaker fields bring the lowest eigenvalue to zero.

</details>

**Exercise 9.30.** Explain `1 − 3 + 2 = 0` for the `N = 3` ring with a function on a doughnut, and say why "take the global maximum" is not a BRST gauge fixing.

<details><summary>Answer</summary>

The height of a doughnut standing on its edge has a top, a bottom and two passes; deformations add maxima, minima and saddles in pairs that keep `max − saddles + min = 0`. Picking the global maximum is a non-local rule, not a condition `G = 0` with a local Faddeev–Popov operator; it cannot be written as `s(Ψ)`, though it is perfectly usable for gauge-fixed lattice measurements.

</details>

## Further reading

- C. N. Yang and R. L. Mills, *Conservation of isotopic spin and isotopic gauge invariance*, Physical Review, 1954.
- L. D. Faddeev and V. N. Popov, *Feynman diagrams for the Yang–Mills field*, Physics Letters B, 1967.
- C. Becchi, A. Rouet and R. Stora, *Renormalization of gauge theories*, Annals of Physics, 1976.
- T. Kugo and I. Ojima, *Local covariant operator formalism of non-Abelian gauge theories and quark confinement problem*, Progress of Theoretical Physics Supplement, 1979.
- V. N. Gribov, *Quantization of non-Abelian gauge theories*, Nuclear Physics B, 1978.
- I. M. Singer, *Some remarks on the Gribov ambiguity*, Communications in Mathematical Physics, 1978.
- H. Neuberger, *Nonperturbative BRS invariance and the Gribov problem*, Physics Letters B, 1987.
- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed., Oxford University Press, 2002.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
