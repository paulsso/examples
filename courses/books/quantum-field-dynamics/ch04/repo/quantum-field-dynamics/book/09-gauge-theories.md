# Chapter 9 — Gauge Theories, Ghosts and BRST

Every force of the Standard Model is carried by a gauge field. Electromagnetism, the one gauge theory a first course quantizes, is the simplest of them, because its symmetry group U(1) is Abelian: two phase rotations give the same result in either order. The strong and weak forces are built on SU(3) and SU(2), whose transformations do not commute, and that one difference changes nearly everything. The gauge field becomes charged under its own symmetry, so gluons interact with gluons. The field strength stops being gauge invariant. And the trick that quantized the photon, adding a gauge-fixing term and letting the unphysical polarizations quietly decouple, is no longer enough. Something has to cancel the unphysical gluons inside loops, and that something is a set of anticommuting scalar fields, the Faddeev–Popov ghosts, which no detector will ever see.

This chapter builds non-Abelian gauge theory from its Lie algebra and then quantizes it with the path integral. [Sub chapter 9.1](#91-non-abelian-gauge-invariance) derives the covariant derivative, the field strength and the Yang–Mills Lagrangian from the demand of local invariance, and computes the group-theory numbers that every QCD diagram carries: the structure constants and the Casimirs `C_F = 4/3`, `C_A = 3`, `T_F = ½`. [Sub chapter 9.2](#92-quantizing-gauge-fields-faddeevpopov) explains why the path integral over gauge fields is ill-defined as it stands, and how Faddeev and Popov (1967) repaired it by keeping one field configuration per gauge orbit, at the price of a determinant that becomes a ghost field. [Sub chapter 9.3](#93-brst-symmetry) finds the symmetry that survives gauge fixing, BRST symmetry, and uses it to prove that physical answers do not depend on the gauge and that the theory is unitary despite its negative-norm states. [Sub chapter 9.4](#94-where-it-fails-gribov-copies) shows where the whole construction breaks: for large fields a gauge condition picks several representatives of one orbit (Gribov copies), and the signed determinant that ghosts compute makes them cancel to zero.

After the chapter you will be able to compute structure constants, adjoint generators and Casimirs from the matrices alone, derive the ghost Lagrangian for any linear gauge condition, check BRST nilpotency, explain why `ξ` drops out of physical quantities, and diagnose Gribov copies in models where everything can be integrated exactly. The two-variable models of Sub chapters 9.2 and 9.4 play the role that the zero-dimensional integrals played in Chapter 3: every step of the Faddeev–Popov argument can be carried out there by hand and checked by quadrature.

The chapter returns to Minkowski conventions, as in the quantum field theory book: amplitudes carry `e^{iS}` and the metric is `(+, −, −, −)`. Where a formula or a computation is Euclidean (`e^{−S}`, positive-definite metric), it is marked. The Lie-algebra quantities are dimensionless, and the toy models are ordinary integrals. The module functions used are `gell_mann_matrices`, `sun_generators`, `structure_constants`, `jacobi_violation`, `adjoint_generators`, `quadratic_casimir`, `dynkin_index`, `gauge_orbit_partition_function` and `gauge_fixed_partition_function` from `qfd.py`, together with `Grassmann`, `grassmann_gaussian` and `free_field_kernel` from [Chapter 1](01-path-integrals.md). The program `book/examples/ch09.py` prints and checks every number below, and the notebook `notebooks/ch09-gauge-theories.ipynb` draws the figures described in words. [Chapter 10](10-asymptotic-freedom.md) builds the QCD β function from the Casimirs computed here, Chapter 11 meets the gauge field's topology, and Chapter 12 puts gauge fields on a lattice, where no gauge fixing is needed at all.

## 9.1 Non-Abelian Gauge Invariance

A gauge theory starts from a group and its algebra. This sub chapter collects the facts about SU(N) that the rest of the book uses, builds the covariant derivative and the field strength, and computes the colour factors that appear in every QCD diagram.

### 9.1.1 Lie Algebras and Structure Constants

A *Lie group* is a group whose elements depend smoothly on continuous parameters; SU(N), the group of unitary `N × N` matrices of determinant 1, is the one we need. Its elements near the identity are fixed by a few matrices, the generators, and their commutators are fixed by a few numbers, the structure constants.

#### Generators and the Commutator

Every element of SU(N) can be written as `U = exp(iαᵃTᵃ)`, a sum over `a` understood, with real parameters `αᵃ` and *generators* `Tᵃ`. Unitarity, `U†U = 1`, requires the `Tᵃ` to be Hermitian; `det U = exp(i αᵃ Tr Tᵃ) = 1` requires them to be traceless. Hermitian traceless `N × N` matrices form a real vector space of dimension `N² − 1`: `N²` real numbers for a Hermitian matrix, minus one for the trace. So SU(2) has three generators, SU(3) eight, SU(N) `N² − 1`. The convention of this book, as of most of the literature, normalizes them by

    Tr(TᵃTᵇ) = ½δᵃᵇ.

The commutator of two Hermitian traceless matrices is anti-Hermitian and traceless, so `−i[Tᵃ, Tᵇ]` is again in the space and can be expanded in the generators:

    [Tᵃ, Tᵇ] = i f^{abc} Tᶜ.

The real numbers `f^{abc}` are the *structure constants*. They are all one needs to multiply group elements near the identity, since the product `e^{iαT}e^{iβT}` differs from `e^{i(α+β)T}` at second order by `−½αᵃβᵇ[Tᵃ, Tᵇ]`. Multiplying the commutator by `Tᶜ`, taking the trace and using the normalization isolates one constant:

    f^{abc} = −2i Tr([Tᵃ, Tᵇ]Tᶜ).

This is exactly what `qfd.structure_constants` computes, with two `einsum` calls:

```python
comm = np.einsum("aij,bjk->abik", t, t) - np.einsum("bij,ajk->abik", t, t)
f = -2j * np.einsum("abij,cji->abc", comm, t)
```

The structure constants of an Abelian group vanish: U(1) has a single generator, which commutes with itself. That is the algebraic statement of everything that makes QED easier.

**Example 9.1** (SU(2) from σ/2: f = ε). For SU(2) the generators are half the Pauli matrices, `Tᵃ = σᵃ/2`, and `[σᵃ/2, σᵇ/2] = iε^{abc}σᶜ/2` is the angular-momentum algebra of the quantum mechanics book. `qfd.sun_generators(2)` returns exactly these matrices, and `structure_constants` must return the Levi-Civita symbol:

```text
--- Example 9.1: SU(2) from sigma/2: f = epsilon
sun_generators(2) = sigma/2: < 1e-15
[T^1, T^2] = i T^3: < 1e-15
f123 = +1.000000, f231 = +1.000000, f312 = +1.000000, f213 = -1.000000, f113 = +0.000000
max |f^abc - eps^abc| = < 1e-15
```

The cyclic orders give `+1`, the anticyclic ones `−1`, and any repeated index gives 0. SU(2) is the group of spin: the algebra of isospin, of the weak interaction and of rotations is one and the same.

#### The Gell-Mann Matrices

For SU(3) the standard generators are `Tᵃ = λᵃ/2`, with the eight Gell-Mann matrices `λᵃ`. The first three, `λ¹, λ², λ³`, are the Pauli matrices placed in the upper-left 2 × 2 block, so they form an SU(2) subgroup. `λ⁴, λ⁵` do the same for the (1, 3) block and `λ⁶, λ⁷` for the (2, 3) block, each as a symmetric (σ_x-like) and an antisymmetric (σ_y-like) matrix. The eighth is diagonal, `λ⁸ = diag(1, 1, −2)/√3`, chosen traceless and orthogonal to `λ³`. `qfd.gell_mann_matrices` builds them in this order with `Tr(λᵃλᵇ) = 2δᵃᵇ`. Only `λ³` and `λ⁸` are diagonal, and they commute: SU(3) has *rank* 2, the number of generators that can be diagonalized at once, just as SU(2) has rank 1 (only `σ³` is diagonal). The two diagonal generators give each colour state two quantum numbers, the way `J_z` labels a spin state, except that SU(3) needs two labels.

`qfd.sun_generators(n)` extends the construction to any `N`: for each pair `j < k` a symmetric and an antisymmetric off-diagonal matrix, then `N − 1` diagonal ones, `diag(1, …, 1, −l, 0, …)/√(2l(l+1))`. For `N = 3` these are the Gell-Mann matrices divided by 2 in a different order. The order matters for reading off individual `f^{abc}`; it does not change any trace, Casimir or sum.

**Example 9.2** (The structure constants of SU(3)). The program feeds `gell_mann_matrices()/2` to `structure_constants` and lists every nonzero `f^{abc}` with `a < b < c`:

```text
--- Example 9.2: The structure constants of SU(3)
nonzero f^abc with a < b < c, from -2i Tr([T^a, T^b] T^c), T = lambda/2:
  f123 = +1.000000, f147 = +0.500000, f156 = -0.500000, f246 = +0.500000, f257 = +0.500000
  f345 = +0.500000, f367 = -0.500000, f458 = +0.866025, f678 = +0.866025
independent nonzero values: 9; total antisymmetry violation < 1e-14
sum over all a, b, c of (f^abc)^2 = 24.000000
```

Nine independent values appear, `1`, `±½` and `√3/2`, at the triples every textbook tabulates. All others follow by antisymmetry. Since each of the nine appears in `3! = 6` orderings, `Σ(f^{abc})² = 6(1 + 6·¼ + 2·¾) = 24`, which is `N(N² − 1)` for `N = 3`. The large value `f^{123} = 1` is the SU(2) subgroup of the first three generators; the `√3/2` couples the off-diagonal pairs to the diagonal `T⁸`.

#### Antisymmetry and the Jacobi Identity

Two properties of `f^{abc}` carry the whole theory. The first is *total antisymmetry*. Antisymmetry in `a, b` is that of the commutator. For the others, use the cyclic property of the trace: `Tr([Tᵃ, Tᵇ]Tᶜ) = Tr(TᵃTᵇTᶜ) − Tr(TᵇTᵃTᶜ)` is invariant under cyclic permutations of `(a, b, c)`, so `f` is cyclic as well as antisymmetric in the first pair, and therefore antisymmetric in every pair.

The second is the *Jacobi identity*. For any three matrices, expanding the brackets shows

    [Tᵃ, [Tᵇ, Tᶜ]] + [Tᵇ, [Tᶜ, Tᵃ]] + [Tᶜ, [Tᵃ, Tᵇ]] = 0,

since all twelve products cancel in pairs. Inserting the commutator twice, `[Tᵇ, Tᶜ] = if^{bce}Tᵉ` and `[Tᵃ, Tᵉ] = if^{aed}Tᵈ`, turns this into a quadratic identity for the structure constants,

    f^{abe}f^{ecd} + f^{bce}f^{ead} + f^{cae}f^{ebd} = 0,

the form `qfd.jacobi_violation` checks. Antisymmetry is cheap: any antisymmetric array has it. The Jacobi identity is what distinguishes the structure constants of a real Lie algebra from an arbitrary antisymmetric array, and it will reappear three times in this chapter: it makes the adjoint matrices a representation ([§9.1.3](#913-casimirs-and-colour-factors)), it makes the field strength transform covariantly ([§9.1.2](#912-the-covariant-derivative-and-the-field-strength)), and it makes the BRST transformation square to zero ([§9.3.1](#931-the-brst-transformation)). A useful picture is a consistency condition on a multiplication table. The `f^{abc}` say how to multiply two generators; the Jacobi identity says that the three ways of bracketing a triple product agree, the way associativity makes a table of products of numbers consistent.

**Example 9.3** (The Jacobi identity: genuine and counterfeit f). The program checks the identity for SU(2) through SU(6). It then builds a counterfeit SU(3) by multiplying `f^{458}` and its permutations by 1.1, which keeps the array totally antisymmetric, and measures the damage in two ways: with `jacobi_violation`, and by testing whether the "adjoint matrices" `−if^{abc}` built from the counterfeit obey the commutation relations, which is the subject of [§9.1.3](#913-casimirs-and-colour-factors):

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

Genuine structure constants pass to rounding for every N. The counterfeit fails by 0.075, the same number by both tests, because the Jacobi identity and the commutation relations of the adjoint matrices are the same equation written in two notations. A ten-per-cent change in one constant destroys the algebra.

#### Exercises

**Exercise 9.1.** Compute `[T⁴, T⁵]` for `T = λ/2` by multiplying the matrices, and read off `f^{453}` and `f^{458}`.

<details><summary>Answer</summary>

`λ⁴λ⁵ − λ⁵λ⁴ = 2i·diag(1, 0, −1)`, so `[T⁴, T⁵] = (i/2)diag(1, 0, −1)`. Expand `diag(1, 0, −1) = T³ + √3 T⁸` (check: `T³ = diag(½, −½, 0)` and `√3 T⁸ = diag(½, ½, −1)`). Hence `[T⁴, T⁵] = i(½T³ + (√3/2)T⁸)`: `f^{453} = f^{345} = ½` and `f^{458} = √3/2`, as in Example 9.2.

</details>

**Exercise 9.2.** Show that `Σ_{abc}(f^{abc})² = N(N² − 1)` using `Σ_{cd} f^{acd}f^{bcd} = Nδ^{ab}` (which [§9.1.3](#913-casimirs-and-colour-factors) derives), and evaluate it for SU(2) and SU(4).

<details><summary>Answer</summary>

Set `a = b` and sum: `Σ_a Nδ^{aa} = N(N² − 1)`. SU(2): `2·3 = 6`, the six nonzero `ε^{abc}`, each squared to 1. SU(4): `4·15 = 60`. The program confirms both from the matrices.

</details>

**Exercise 9.3.** Which Gell-Mann matrices are diagonal, and why can no third generator commute with both? What is the rank of SU(N)?

<details><summary>Answer</summary>

`λ³` and `λ⁸`. A matrix commuting with both diagonal matrices, whose diagonal entries `(1, −1, 0)` and `(1, 1, −2)` separate all three basis states, must itself be diagonal; a traceless diagonal 3 × 3 matrix is a combination of `λ³` and `λ⁸`. In general the traceless diagonal matrices form an `(N − 1)`-dimensional space: the rank of SU(N) is `N − 1`.

</details>

### 9.1.2 The Covariant Derivative and the Field Strength

Global symmetry rotates every point of spacetime by the same group element. Local symmetry allows a different rotation at every point, and the price is a new field that tells neighbouring points how their colour frames are aligned.

#### Local Invariance Forces a Gauge Field

Let `ψ` be a multiplet of `N` fields transforming in the *fundamental* representation, `ψ → Uψ`, a quark field of three colours for SU(3). A free Lagrangian such as `ψ̄(iγ^μ∂_μ − m)ψ` is invariant when `U` is constant. If `U = U(x) = exp(iαᵃ(x)Tᵃ)` varies, the derivative picks up an extra term, `∂_μ(Uψ) = U∂_μψ + (∂_μU)ψ`, and the invariance is lost. The derivative compares `ψ(x + dx)` with `ψ(x)`, two vectors expressed in colour frames that have been rotated independently: like comparing the headings of two ships whose compasses were turned by different amounts, the difference measures the compasses as much as the ships.

The cure is the one the quantum field theory book used for QED in its §8.1.3: replace `∂_μ` by a *covariant derivative*

    D_μ = ∂_μ − igAᵃ_μTᵃ,

with a matrix-valued *gauge field* `A_μ = Aᵃ_μTᵃ`, one real field per generator, and demand that `D_μψ` transforms like `ψ` itself: `(D_μψ)′ = U D_μψ`. Write the transformed field as `A′_μ` and expand:

    (∂_μ − igA′_μ)(Uψ) = U∂_μψ + (∂_μU)ψ − igA′_μUψ.

This equals `U∂_μψ − igUA_μψ` for every `ψ` if and only if `−igA′_μU = −igUA_μ − ∂_μU`, that is,

    A′_μ = U A_μ U⁻¹ − (i/g)(∂_μU)U⁻¹.

The first term rotates the gauge field like any adjoint quantity; the second is the "compass correction" that cancels the derivative of `U`. The gauge field is a *connection*: it is what makes parallel transport of colour from point to point well defined. For U(1), `U = e^{iα}` and the rule reduces to `A′_μ = A_μ + (1/g)∂_μα`, the familiar gauge transformation of the photon with `g = e`.

**Example 9.4** (The covariant derivative transforms like ψ). The program draws a random SU(3) gauge field `A(x)` linear in one coordinate, a random gauge function `α(x)` quadratic in it, and a random three-colour `ψ(x)`. It computes `∂U` exactly with SciPy's `expm_frechet` (the derivative of the matrix exponential) and compares the two sides at `x = 0.3`:

```text
--- Example 9.4: The covariant derivative transforms like psi
SU(3), g = 0.9, random A(x), alpha(x), psi(x), at x = 0.3:
  |D'(U psi) - U (D psi)| = < 1e-13
  |d(U psi) - U (d psi)|  = 6.375081   (the ordinary derivative is not covariant)
  A' Hermitian: < 1e-14;  Tr A' = < 1e-14
```

The covariant derivative transforms exactly, to rounding; the ordinary derivative misses by a number of order one, which the program checks against a finite-difference value of `|(∂U)ψ|`. The transformed field is still Hermitian and traceless, a combination of the eight generators: the gauge transformation never leaves the Lie algebra.

#### Infinitesimal Gauge Transformations

Most of the chapter needs only the infinitesimal form. With `U = 1 + iαᵃTᵃ + O(α²)`, the transformation law gives

    A′_μ = A_μ + i[αᵇTᵇ, A_μ] + (1/g)∂_μαᵃTᵃ + O(α²).

The commutator is `iαᵇAᶜ_μ·if^{bca}Tᵃ = −f^{abc}αᵇAᶜ_μTᵃ = f^{abc}Aᵇ_μαᶜTᵃ`, using the antisymmetry of `f`. In components,

    δAᵃ_μ = (1/g)∂_μαᵃ + f^{abc}Aᵇ_μαᶜ = (1/g)(D_μα)ᵃ,

where `(D_μα)ᵃ = ∂_μαᵃ + gf^{abc}Aᵇ_μαᶜ` is the covariant derivative of the adjoint quantity `α`. The first term is the Abelian shift; the second is a rotation of `A` among its colour components. The field that carries the force is itself charged under the force. A photon is neutral, so photons pass through one another; a gluon carries colour, so gluons scatter off gluons.

**Example 9.5** (A finite gauge transformation and its infinitesimal form). The program applies the exact transformation with parameter `εα(x)` for `ε = 10⁻², 10⁻³, 10⁻⁴`, divides the change of the components `Aᵃ = 2Tr(A Tᵃ)` by `ε` and compares with `(1/g)∂α + fAα`:

```text
--- Example 9.5: A finite gauge transformation and its infinitesimal form
 epsilon    |dA/eps - [(1/g) d alpha + f A alpha]|   ratio to epsilon
  1e-02   1.589e-02                                  1.5888
  1e-03   1.594e-03                                  1.5938
  1e-04   1.594e-04                                  1.5942
```

The difference falls in proportion to `ε`, with a fixed ratio of about 1.59: the formula is exact at first order, and what remains is the `O(ε²)` term of the expansion. This is how a derivation is tested numerically. If the infinitesimal formula had a wrong sign or a missing factor, the error would stay of order one as `ε → 0`.

#### The Field Strength

In electrodynamics the field strength `F_μν = ∂_μA_ν − ∂_νA_μ` can be written as a commutator of covariant derivatives. The same definition works for any group. Acting on `ψ`,

    [D_μ, D_ν]ψ = −ig(∂_μA_ν − ∂_νA_μ)ψ + (−ig)²[A_μ, A_ν]ψ,

because the terms with derivatives of `ψ` cancel. With `[A_μ, A_ν] = Aᵇ_μAᶜ_ν if^{bca}Tᵃ`, define `[D_μ, D_ν] = −igFᵃ_μνTᵃ`; then

    Fᵃ_μν = ∂_μAᵃ_ν − ∂_νAᵃ_μ + gf^{abc}Aᵇ_μAᶜ_ν.

The commutator of covariant derivatives measures how much parallel transport around a small loop fails to return the colour frame to itself, the way the curvature of a sphere is measured by carrying a vector around a triangle. Because `D_μψ → UD_μψ`, the commutator obeys `[D_μ, D_ν] → U[D_μ, D_ν]U⁻¹`: the field strength transforms *covariantly*, `F_μν → UF_μνU⁻¹`, and is not invariant. In QED `U` commutes with everything and `F` is invariant; that is why the electric and magnetic fields are observable while a gluon's colour-electric field is not, by itself, gauge invariant.

The last term in `F` is quadratic in the potential and has no Abelian analogue. It means that a non-Abelian field strength can be nonzero even when the potentials are constant in space and time: the colour frame turns when carried along `x¹` and along `x²`, and if those two turns do not commute, the loop does not close.

**Example 9.6** (Constant potentials with a field strength). Take constant `A₁ = 0.5 T¹` and `A₂ = 0.7 T²` with `g = 1.2`. Every derivative vanishes, so only the commutator term contributes. The program computes `F₁₂` from the matrix commutator and expands it in the generators:

```text
--- Example 9.6: Constant potentials with a field strength
g = 1.2, A_1 = 0.5 T^1, A_2 = 0.7 T^2 (constant):  F_12^a = 2 Tr(F_12 T^a):
  +0.0000 +0.0000 +0.4200 +0.0000 +0.0000 +0.0000 +0.0000 +0.0000
  g f^123 A^1_1 A^2_2 = 0.4200
same potentials along one generator (Abelian case): max |F| = 0.0000
```

Only the third component survives, `F³₁₂ = gf^{123}A¹₁A²₂ = 1.2 × 1 × 0.5 × 0.7 = 0.42`. Pointing both potentials along the same generator gives zero, as in QED. A constant gauge potential is pure gauge in electrodynamics; in Yang–Mills theory it can carry a field.

#### The Yang–Mills Lagrangian

The simplest Lorentz-invariant and gauge-invariant Lagrangian built from `F` is that of Yang and Mills (1954),

    ℒ_YM = −½ Tr(F_μνF^μν) = −¼ Fᵃ_μν F^{aμν}.

It is invariant because the trace is cyclic: `Tr(UFU⁻¹UFU⁻¹) = Tr(FF)`. In components, `F → UFU⁻¹` means `Fᵃ → R^{ab}Fᵇ` with a real orthogonal matrix `R` ([§9.1.3](#913-casimirs-and-colour-factors) shows that `R = exp(iαᶜT_Aᶜ)`), and `Σ_a(Fᵃ)²` is the length of a vector under rotation. Expanding `ℒ_YM` in powers of `g`:

    ℒ_YM = −¼(∂_μAᵃ_ν − ∂_νAᵃ_μ)² − gf^{abc}(∂_μAᵃ_ν)A^{bμ}A^{cν} − ¼g²f^{abe}f^{cde}Aᵃ_μAᵇ_νA^{cμ}A^{dν}.

The first term is `N² − 1` copies of the Maxwell Lagrangian, eight free "photons" for SU(3). The second is a cubic self-coupling with one derivative, the three-gluon vertex, proportional to `gf^{abc}` times a momentum. The third is a quartic coupling of order `g²` with no derivative, the four-gluon vertex. A single coupling `g` fixes the quark–gluon, three-gluon and four-gluon interactions together; gauge invariance allows no independent choice. Compare QED, where the Lagrangian is quadratic in `A` and the photon interacts only through the electron current.

**Example 9.7** (F rotates in the adjoint, Tr F² does not change). The program takes a random set of components `Fᵃ` and a random `U = exp(iβᵃTᵃ)`, transforms `F → UFU⁻¹`, and compares the components before and after:

```text
--- Example 9.7: F rotates in the adjoint, Tr F^2 does not change
random F^a and U = exp(i beta^a T^a): components move by up to 1.6563
  sum_a (F^a)^2 before 3.75883507, after 3.75883507
  F'^a = R^ab F^b with R = exp(i beta^c T_A^c): < 1e-13
  R real orthogonal: < 1e-13
```

Individual components move by more than 1.6, yet the sum of squares agrees to every printed digit. The new components are an orthogonal rotation of the old ones, with the rotation matrix computed both from traces, `R^{ab} = 2Tr(TᵃUTᵇU⁻¹)`, and as an exponential of the adjoint generators. A colour-electric field is like a vector whose direction depends on the observer's axes; its length is what every observer agrees on.

#### Exercises

**Exercise 9.4.** Derive `[D_μ, D_ν] = −igFᵃ_μνTᵃ` in full, showing that all terms containing `∂ψ` cancel, and check that the result reduces to `−ieF_μν` for U(1).

<details><summary>Answer</summary>

`D_μD_νψ = ∂_μ∂_νψ − ig(∂_μA_ν)ψ − igA_ν∂_μψ − igA_μ∂_νψ − g²A_μA_νψ`. Antisymmetrizing in `μν` removes `∂_μ∂_νψ` and the pair `A_ν∂_μψ + A_μ∂_νψ`, leaving `−ig(∂_μA_ν − ∂_νA_μ)ψ − g²[A_μ, A_ν]ψ`. With `[A_μ, A_ν] = if^{abc}Aᵃ_μAᵇ_νTᶜ` the second term is `−ig·gf^{abc}Aᵃ_μAᵇ_νTᶜ`; relabelling gives the stated `Fᵃ`. For U(1) the commutator vanishes and `[D_μ, D_ν] = −ieF_μν`.

</details>

**Exercise 9.5.** Show that under an infinitesimal gauge transformation `δFᵃ_μν = f^{abc}Fᵇ_μναᶜ`, and that the derivative terms of `δA` drop out. Where is the Jacobi identity used?

<details><summary>Answer</summary>

Insert `δA = (1/g)Dα`, that is `δAᵃ_ν = (1/g)∂_ναᵃ + f^{abc}Aᵇ_ναᶜ`, into `F`. The terms `∂_μ∂_να/g` cancel by antisymmetry in `μν`. Varying `∂_μAᵃ_ν − ∂_νAᵃ_μ` also gives `f^{abc}(∂_μAᵇ_ν − ∂_νAᵇ_μ)αᶜ`, the first part of the answer, plus `f^{abc}(Aᵇ_ν∂_μαᶜ − Aᵇ_μ∂_ναᶜ)`. Varying `gf^{abc}Aᵇ_μAᶜ_ν` with the derivative part of `δA` gives `f^{abc}(∂_μαᵇAᶜ_ν + Aᵇ_μ∂_ναᶜ)`, which cancels the previous pair after relabelling `b ↔ c`. The remaining terms are of the form `g·f·f·AAα`, from varying `gfAA` with the rotation part of `δA`. Equating them to the needed `gf^{abc}f^{bde}Aᵈ_μAᵉ_ναᶜ` requires rearranging a sum of products of two structure constants, and that rearrangement is the Jacobi identity.

</details>

**Exercise 9.6.** How many independent gauge fields does SU(2) × U(1) have, and how many does SU(3)? Which of them self-interact?

<details><summary>Answer</summary>

`3 + 1 = 4` for SU(2) × U(1) (the `W¹, W², W³` and `B` of the electroweak theory), `8` for SU(3). The three SU(2) fields and the eight gluons self-interact; the U(1) field does not, since its structure constants vanish.

</details>

### 9.1.3 Casimirs and Colour Factors

Every Feynman diagram of a non-Abelian theory is a product of a Lorentz part and a colour part. The colour part reduces, in all the diagrams of this book, to three numbers.

#### The Adjoint Representation

The gauge field `Aᵃ_μ` has one component per generator, and [§9.1.2](#912-the-covariant-derivative-and-the-field-strength) showed that under a global transformation it rotates among those components. The matrices that do the rotating form the *adjoint representation*:

    (T_Aᵃ)_{bc} = −if^{abc}.

They are `(N² − 1) × (N² − 1)`, Hermitian because `f` is real and antisymmetric. For them to be a representation they must obey the same commutation relations as the `Tᵃ`, `[T_Aᵃ, T_Aᵇ] = if^{abc}T_Aᶜ`. Writing out the `(d, e)` element of both sides gives `−f^{adg}f^{bge} + f^{bdg}f^{age} = f^{abc}f^{cde}`, which is the Jacobi identity in another arrangement of indices. Example 9.3 already used this equivalence to measure the counterfeit.

There is an everyday version of the adjoint. Rotations in three dimensions act on vectors; they also act on the rotation generators themselves, since an angular velocity is a vector. A group always acts on its own algebra, and that action is the adjoint representation. Gluons are the generators of colour rotations turned into particles, so they transform in the adjoint, eight of them for SU(3).

**Example 9.8** (The adjoint matrices form a representation). `qfd.adjoint_generators` builds `T_A` from the structure constants of Example 9.2. The program checks Hermiticity and the commutation relations, and diagonalizes `T_A³` for SU(2):

```text
--- Example 9.8: The adjoint matrices form a representation
SU(3): (T_A^a)_bc = -i f^abc are 8x8, Hermitian: < 1e-15
  [T_A^a, T_A^b] = i f^abc T_A^c: < 1e-14
SU(2): eigenvalues of T_A^3 = -1.000000 +0.000000 +1.000000 (spin 1)
```

For SU(2), `(T_Aᵃ)_{bc} = −iε^{abc}`, which are the spin-1 matrices in a Cartesian basis: their eigenvalues are `−1, 0, +1`. The adjoint of SU(2) is the vector representation of rotations, three gauge bosons in a triplet, exactly as the weak isospin triplet `W¹, W², W³`.

#### Quadratic Casimirs and the Dynkin Index

In any irreducible representation `R` the sum `Σ_a T_RᵃT_Rᵃ` commutes with every generator. Schur's lemma then says that it is a multiple of the identity, `Σ_a T_RᵃT_Rᵃ = C_R·1`, and the number `C_R` is the *quadratic Casimir* of the representation, the analogue of `J² = j(j + 1)` for angular momentum. The second invariant is the normalization of the trace, `Tr(T_RᵃT_Rᵇ) = T_Rδᵃᵇ`, the *Dynkin index*. Two relations connect them. Taking the trace of `Σ TᵃTᵃ = C_R·1` gives `C_R d_R = T_R d_G`, with `d_R` the dimension of the representation and `d_G = N² − 1` the number of generators. And in the adjoint, `(T_Aᵃ T_Aᵃ)_{bc} = Σ_{a,d} f^{bad}f^{cad}`, so `C_A` and `T_A` both measure the sum of products of two `f`s:

    Σ_{c,d} f^{acd}f^{bcd} = C_A δ^{ab} = T_A δ^{ab}.

For SU(N), with our normalization,

    C_F = (N² − 1)/(2N),    C_A = N,    T_F = ½,    T_A = N.

`qfd.quadratic_casimir` reads `C_R` from the diagonal of `Σ TᵃTᵃ`, and `qfd.dynkin_index` reads `T_R` from `Tr(T¹T¹)`.

**Example 9.9** (Casimirs and indices of SU(N)). The program computes all four numbers from the matrices for `N = 2` to 5, using the adjoint generators built from the structure constants, and checks them against the closed forms; it also checks that `Σ TᵃTᵃ` is indeed a multiple of the identity:

```text
--- Example 9.9: Casimirs and indices of SU(N)
  N  dim F  dim A   C_F       C_A       T_F       T_A
  2     2     3    0.750000  2.000000  0.500000  2.000000
  3     3     8    1.333333  3.000000  0.500000  3.000000
  4     4    15    1.875000  4.000000  0.500000  4.000000
  5     5    24    2.400000  5.000000  0.500000  5.000000
```

For SU(2), `C_F = ¾ = ½(½ + 1)`, the `j(j + 1)` of spin ½, and `C_A = 2 = 1(1 + 1)`, that of spin 1. For SU(3), `C_F = 4/3` and `C_A = 3`. Note how `C_F` grows like `N/2` while `C_A = N`: for large `N` a gluon carries about twice the colour charge of a quark, a fact behind the large-`N` limit of QCD and behind the observation that gluon jets are broader than quark jets.

#### The Completeness Relation and Colour Factors

The generators together with the identity span all `N × N` matrices. Writing out this completeness in components gives the most useful identity of colour algebra:

    Σ_a Tᵃ_ij Tᵃ_kl = ½(δ_il δ_kj − δ_ij δ_kl/N).

It is proved in Exercise 9.7. Setting `j = k` and summing contracts the left side to `(Σ_a TᵃTᵃ)_il = C_F δ_il`, and the right side to `½(Nδ_il − δ_il/N)`, so `C_F = (N² − 1)/(2N)`. In a diagram the identity has a picture: a gluon line connecting two quark lines can be replaced by two quark lines exchanged, minus a `1/N` correction that removes the colour-singlet combination, since there is no ninth, colourless, gluon in SU(3).

The colour factors of [§10.1.1](10-asymptotic-freedom.md#1011-qcd-and-its-running-coupling) come directly from these numbers. A quark loop inserted in a gluon propagator gives `Tr(TᵃTᵇ) = T_Fδᵃᵇ`. A gluon loop in a gluon propagator gives `f^{acd}f^{bcd} = C_Aδ^{ab}`. A gluon emitted and reabsorbed by a quark gives `Σ_a TᵃTᵃ = C_F`. The β function of QCD, `β₀ = (11C_A − 4n_fT_F)/3`, is a competition between the gluon loops and the quark loops, weighted by exactly these factors.

**Example 9.10** (Completeness and the colour factors of SU(3)). The program checks the completeness relation as a four-index array for `N = 2, 3, 4`, and prints the three colour factors of SU(3):

```text
--- Example 9.10: Completeness and the colour factors of SU(3)
SU(2): max |sum_a T^a_ij T^a_kl - (d_il d_kj - d_ij d_kl / N)/2| = < 1e-14
SU(3): max |sum_a T^a_ij T^a_kl - (d_il d_kj - d_ij d_kl / N)/2| = < 1e-14
SU(4): max |sum_a T^a_ij T^a_kl - (d_il d_kj - d_ij d_kl / N)/2| = < 1e-14
SU(3): quark loop T_F = 0.500000, gluon loop C_A = 3.000000, quark self-energy C_F = 1.333333
  C_F dim F = 4.000000 = T_F dim A = 4.000000;  C_A / C_F = 2.250000
```

The identity holds to rounding. The relation `C_F d_F = T_F d_A` reads `(4/3)·3 = ½·8 = 4`. The ratio `C_A/C_F = 9/4` is the relative strength with which a gluon and a quark radiate soft gluons, which is why the multiplicity in a gluon jet exceeds that of a quark jet.

#### Exercises

**Exercise 9.7.** Prove the completeness relation. (Hint: the `Tᵃ` and `1/√(2N)` are orthonormal under `⟨A, B⟩ = 2Tr(A†B)`.) Confirm `C_F = (N² − 1)/(2N)` by contracting it.

<details><summary>Answer</summary>

`N² − 1` orthonormal traceless generators and the normalized identity `1/√(2N)` give `N²` orthonormal matrices: a basis. Expand the matrix unit `E_{il}` (a 1 at position `(i, l)`): `E_{il} = Σ_a 2Tr(TᵃE_{il})Tᵃ + 2Tr(E_{il})/(2N)·1 = 2Σ_a Tᵃ_{li}Tᵃ + δ_{il}/N·1`. Taking the `(j, k)` element: `δ_{ij}δ_{lk} = 2Σ_a Tᵃ_{li}Tᵃ_{jk} + δ_{il}δ_{jk}/N`, which after renaming indices is the relation. Contracting `j = k`: `C_F δ_il = ½(N − 1/N)δ_il`, so `C_F = 4/3` for `N = 3`.

</details>

**Exercise 9.8.** One-gluon exchange between a quark and an antiquark has colour factor `Σ_a Tᵃ ⊗ (−Tᵃ*)`, since the antiquark transforms with `−Tᵃ*`. Find its eigenvalues on the colour singlet and the octet, and say which channel attracts.

<details><summary>Answer</summary>

Write `T_q·T_q̄ = ½[(T_q + T_q̄)² − T_q² − T_q̄²] = ½(C_R − 2C_F)`, where `C_R` is the Casimir of the combined state: 0 for the singlet, `N` for the octet. The eigenvalues are `−C_F = −4/3` (once) and `½(3 − 8/3) = +1/6` (eight times). With the Coulomb-like potential `+g²(colour factor)/(4πr)`, the negative singlet factor attracts: the colour-singlet meson channel. The program diagonalizes the 9 × 9 matrix and finds `−1.333333` and `+0.166667`.

</details>

**Exercise 9.9.** Repeat Exercise 9.8 for two quarks, colour factor `Σ_a Tᵃ ⊗ Tᵃ`, which decomposes into the antisymmetric antitriplet and the symmetric sextet (`C = 4/3` and `10/3`). Which channel binds a diquark? And what are the singlet and triplet values for SU(2)?

<details><summary>Answer</summary>

`½(C_R − 2C_F)` gives `½(4/3 − 8/3) = −2/3` for the antitriplet (three states) and `½(10/3 − 8/3) = +1/3` for the sextet (six states). The antitriplet attracts, half as strongly as the singlet of a meson; three quarks in an antisymmetric colour state form the colour-singlet baryon. For SU(2), `C_F = ¾` gives `−¾` for the quark–antiquark singlet and `½(2 − 3/2) = +¼` for the triplet. The program confirms all four.

</details>

## 9.2 Quantizing Gauge Fields: Faddeev–Popov

The path integral of [Chapter 1](01-path-integrals.md) sums over every field configuration. For a gauge field that sum counts each physical configuration infinitely often, once for every gauge transformation of it. This sub chapter shows why that is fatal for perturbation theory, how Faddeev and Popov (1967) removed the overcounting, and why the price is a new field with the wrong statistics. Every step is first carried out in two variables, where the integrals can be done exactly.

### 9.2.1 The Problem of Gauge Orbits

A *gauge orbit* is the set of all configurations reachable from one configuration `A` by gauge transformations, `{A^α}` for all `α`. All points of an orbit describe the same physics. The action is constant along each orbit, and the path integral integrates along it anyway.

#### Zero Modes and the Missing Propagator

Perturbation theory needs a propagator, and the propagator is the inverse of the operator in the quadratic part of the action. For Yang–Mills theory the quadratic part is `N² − 1` copies of the Maxwell Lagrangian, and §8.3.3 of the quantum field theory book showed that its momentum-space operator, `−k²g^{μν} + k^μk^ν`, annihilates `k_ν` and has no inverse. The null vector `A_ν ∝ k_ν` is a pure gauge, `A_ν = ∂_να`, the direction in field space along the gauge orbit through `A = 0`. The action does not change in that direction, so there is no restoring force, and a Gaussian integral along a flat direction diverges.

The same thing happens in two variables. Take the Euclidean "action" `S = (a/2)(x₁ − x₂)²`. It is invariant under the "gauge transformation" `x → x + α(1, 1)`, which shifts both coordinates together, so the orbits are the lines `x₁ − x₂ = const`. The Hessian `a[[1, −1], [−1, 1]]` has a zero eigenvalue along `(1, 1)`, and `∫d²x e^{−S}` diverges, because it integrates `e^{−S}` along each infinite line on which `S` is constant. The cure in QED, adding a gauge-fixing term `−(1/2ξ)(∂·A)²`, has an analogue here: add `x₂²/(2ξ)`, which penalizes motion along the orbit.

**Example 9.11** (A zero mode in a gauge-invariant Gaussian). With `a = 2` the program diagonalizes the Hessian with and without the gauge-fixing term:

```text
--- Example 9.11: A zero mode in a gauge-invariant Gaussian
S = (a/2)(x1 - x2)^2, a = 2.0: Hessian eigenvalues +0.000000, +4.000000
  zero mode (0.707107, 0.707107): the gauge direction x -> x + alpha(1, 1)
  with x2^2/(2 xi), xi = 1.0: eigenvalues 0.438447, 4.561553; det = 2.000000 = a/xi
  with x2^2/(2 xi), xi = 0.25: eigenvalues 1.171573, 6.828427; det = 8.000000 = a/xi
```

Without gauge fixing the eigenvalues are 0 and `2a = 4`, and the zero mode is the gauge direction. With the extra term both eigenvalues are positive and the determinant is `a/ξ`, so the "propagator", the inverse Hessian, exists. A smaller `ξ` pins `x₂` more tightly. This is the whole problem of quantizing a gauge field, in a 2 × 2 matrix.

#### The Volume of a Gauge Orbit

Adding a term by hand works, but it hides the logic. A cleaner view: the divergence is a harmless overall factor, the length of the orbit, and the job is to divide it out. In the toy model, cut the plane down to a box `|x₁|, |x₂| ≤ L/2`. With `y = x₁ − x₂`, the line of fixed `y` has length `L − |y|` inside the box, so

    Z_box(L) = ∫_{−L}^{L} (L − |y|) e^{−ay²/2} dy = L√(2π/a) erf(L√(a/2)) − (2/a)(1 − e^{−aL²/2}).

For large `L` the integral grows like `L√(2π/a) − 2/a`: proportional to the length of the orbits, with an edge correction from the corners of the box. Divided by `L`, it tends to `√(2π/a)`, the integral over the single direction *across* the orbits. That finite number is what a physicist wants. An analogy: to count the people in a hall of mirrors, one must not count every reflection, and the number of reflections, like the orbit length, depends only on the mirrors, not on the people.

**Example 9.12** (The integral grows like the orbit length). The program integrates over the box by two-dimensional quadrature and compares with the closed form:

```text
--- Example 9.12: The integral grows like the orbit length
   L     Z_box(L) (2D quadrature)   closed form       Z_box/L    sqrt(2pi/a) - 2/(aL)
     5   7.86226925               7.86226925     1.572454   1.572454
    10   16.72453851               16.72453851     1.672454   1.672454
    20   34.44907702               34.44907702     1.722454   1.722454
    40   69.89815404               69.89815404     1.747454   1.747454
sqrt(2 pi / a) = 1.77245385
```

Doubling `L` doubles `Z_box`, up to the constant edge term, and `Z_box/L` follows `√(2π/a) − 2/(aL)` to every printed digit, approaching `√π = 1.77245385` for `a = 2`. In field theory the orbit is the set of all gauge functions `α(x)`, the "length" is `∫Dα = Π_x ∫dα(x)`, one infinite factor for each point of spacetime, and the same division is needed.

#### A Compact Gauge Orbit

When the gauge group is compact, its orbits have finite volume and the integral converges. The model of THEORY.md, the module's `gauge_orbit_model_action`, takes `x ∈ ℝ²` and

    S = (|x|² − 1)²,

which is invariant under rotations, the "gauge group" SO(2). The orbits are circles of radius `r`, each with length `2πr`. In polar coordinates the angular integral is the orbit volume `2π`, and the radial integral, with `u = r²`,

    Z = 2π∫₀^∞ r e^{−(r²−1)²} dr = π∫₀^∞ e^{−(u−1)²} du = π∫_{−1}^∞ e^{−v²} dv = (π^{3/2}/2)(1 + erf 1).

The structure is `Z = (volume of the group) × (integral over the space of orbits)`, the space of orbits being the half-line `r ≥ 0`. This model serves [Sub chapter 9.4](#94-where-it-fails-gribov-copies) too, because its orbits are closed: a straight gauge-fixing line crosses each circle twice, and so the Gribov problem is built in.

**Example 9.13** (A compact gauge orbit: the SO(2) model). The program evaluates `Z` three ways: by the module's two-dimensional quadrature `gauge_orbit_partition_function`, by the one-dimensional radial integral, and from the closed form:

```text
--- Example 9.13: A compact gauge orbit: the SO(2) model
S = (|x|^2 - 1)^2 on R^2:
  Z by 2D quadrature                 = 5.13038121
  Z = 2 pi int r e^-S dr (orbits)    = 5.13038121
  (pi^(3/2)/2)(1 + erf 1)            = 5.13038121
  orbit volume 2 pi = 6.28318531;  Z / (2 pi) = 0.81652553
```

All three agree to eight digits. Dividing by the group volume `2π` leaves `0.81652553`, the integral over the orbit space with measure `r dr`. A gauge-fixed calculation must reproduce this number, or `Z` itself if the group volume is kept.

#### Exercises

**Exercise 9.10.** For `S = (a/2)(x₁ − x₂)² + x₂²/(2ξ)`, find the Hessian's determinant and its eigenvalues, and show that the lower eigenvalue tends to 0 as `ξ → ∞`.

<details><summary>Answer</summary>

The Hessian is `[[a, −a], [−a, a + 1/ξ]]`, with determinant `a(a + 1/ξ) − a² = a/ξ` and trace `2a + 1/ξ`. The eigenvalues are `λ± = ½(2a + 1/ξ) ± ½√(4a² + 1/ξ²)`. For `ξ → ∞`, `λ₋ ≈ 1/(2ξ) → 0`, the zero mode of the ungauged theory; `λ₊ → 2a`. For `a = 2`, `ξ = 1`: `λ = 0.438447` and `4.561553`, as in Example 9.11.

</details>

**Exercise 9.11.** Predict `Z_box/L` for `L = 100` and `a = 2`, and explain the sign of the correction.

<details><summary>Answer</summary>

`√π − 2/(2·100) = 1.772454 − 0.01 = 1.762454`. The correction is negative because orbits near the corners of the box are cut short: an orbit at distance `y` across has only length `L − |y|` inside.

</details>

**Exercise 9.12.** In the SO(2) model, the orbit through `x = 0` is a single point rather than a circle. Why does this not affect `Z`? Does an analogous degenerate orbit exist for gauge fields?

<details><summary>Answer</summary>

The origin has measure zero in `ℝ²`, so it contributes nothing to `Z`. Configurations left unchanged by some gauge transformations (here the origin, which every rotation fixes) are called *reducible*. For gauge fields `A = 0` is one: constant gauge transformations leave it unchanged. Such configurations are also of measure zero in the functional integral, but they are where the space of orbits is singular, and they matter in the global analysis of the gauge-fixing problem.

</details>

### 9.2.2 The Faddeev–Popov Trick

The idea is to write 1 in a way that contains an integral over the gauge group, factor that integral out, and keep exactly one point on each orbit. Faddeev and Popov did this with a δ function and a Jacobian.

#### Inserting One

Start in one dimension. If a function `G(θ)` has a single simple zero at `θ₀`, then `∫dθ δ(G(θ)) = 1/|G′(θ₀)|`, because near the zero `G ≈ G′(θ₀)(θ − θ₀)` and a δ function of `cu` is `δ(u)/|c|`. So

    1 = |G′(θ₀)| ∫dθ δ(G(θ)).

With many variables the derivative becomes a Jacobian matrix and its determinant. For a gauge field, `G(A)` is a gauge condition, for example `G^a = ∂^μAᵃ_μ`, one condition per generator and spacetime point, and `A^α` is the field gauge-transformed with parameter `α`:

    1 = Δ_FP[A] ∫Dα δ(G(A^α)),    Δ_FP[A] = det(δG(A^α)/δα)|_{G(A^α) = 0}.

`Δ_FP` is the *Faddeev–Popov determinant*. The formula assumes that `G(A^α) = 0` has exactly one solution `α` on each orbit. If it has several, the integral of the δ function adds one term per solution, `Σ_i 1/|G′(θ_i)|`, and the "1" is not 1. That case is the Gribov problem of [Sub chapter 9.4](#94-where-it-fails-gribov-copies), and the next example shows it in miniature.

**Example 9.14** (Counting where an orbit crosses the slice). In the SO(2) model, rotate a point of radius `r` by `θ` and impose `G = x₂ = 0`: `G(θ) = r sin θ`, which vanishes at `θ = 0` and `θ = π`, each with `|G′| = r`. The program replaces δ by a narrow Gaussian and integrates over one turn:

```text
--- Example 9.14: Counting where an orbit crosses the slice
int dtheta delta(r sin theta), delta a Gaussian of width 0.001:
  r = 0.5: integral = 4.000008 (2/r = 4.000000);  with |dG/dtheta| inserted: 2.000000
  r = 1.0: integral = 2.000001 (2/r = 2.000000);  with |dG/dtheta| inserted: 2.000000
  r = 2.0: integral = 1.000000 (2/r = 1.000000);  with |dG/dtheta| inserted: 2.000000
```

The integral is `2/r`, not `1/r`: the circle crosses the line twice. Inserting the Jacobian `|∂G/∂θ|` turns the integral into a count of crossings, 2 for every orbit. A gauge condition is like a road crossing a river: the Faddeev–Popov recipe assumes one bridge per river, and a line through the origin builds two over every circle.

#### Factoring Out the Orbit Volume

Insert the 1 into the path integral:

    Z = ∫DA e^{iS[A]} = ∫Dα ∫DA Δ_FP[A] δ(G(A^α)) e^{iS[A]}.

Three things are gauge invariant: the action, `S[A^α] = S[A]`; the measure, `DA^α = DA`, since a gauge transformation is a rotation plus a shift of `A`; and `Δ_FP` itself, because the integral `∫Dα δ(G(A^{αβ}))` over the whole group does not care where on the orbit it starts. Change variables from `A` to `A^α` in the inner integral; the integrand then no longer depends on `α`, and

    Z = (∫Dα) · ∫DA Δ_FP[A] δ(G(A)) e^{iS[A]}.

The first factor is the infinite group volume, an overall constant that cancels between numerator and denominator of every expectation value. The second is a well-defined integral over one representative per orbit, weighted by the Jacobian. The δ function is the photograph that freezes each orbit at one point; `Δ_FP` corrects for how obliquely the slice cuts the orbit, the way a map projection needs a Jacobian to get areas right.

The derivation also shows that the result cannot depend on the choice of `G`, as long as `G` crosses every orbit once: different `G` are different ways of writing the same 1.

**Example 9.15** (The answer does not depend on the slice). In the two-variable Gaussian of [§9.2.1](#921-the-problem-of-gauge-orbits), take the family of gauge conditions `G = x₁ cos β + x₂ sin β`. Under `x → x + α(1, 1)` it changes by `α(cos β + sin β)`, so `Δ = |cos β + sin β|`, a constant. Parametrize the slice `G = 0` as `x = s(−sin β, cos β)`, on which `x₁ − x₂ = −s(cos β + sin β)`. Because `G` is a unit-normal coordinate, `∫d²x δ(G)f = ∫ds f`, and

    Z_FP(β) = |cos β + sin β| ∫ds e^{−a s²(cos β + sin β)²/2} = √(2π/a).

```text
--- Example 9.15: The answer does not depend on the slice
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

Every slice gives `√(2π/a) = 1.77245385`, which is `lim Z_box/L` of Example 9.12. The Jacobian exactly compensates the angle at which the slice crosses the orbits: a steep slice (large `Δ`) samples the orbits densely and gets a small weight, a shallow one the reverse. At `β = 3π/4` the slice runs parallel to the orbits; it either misses an orbit entirely or contains all of it, `Δ = 0`, and the recipe breaks down. A gauge condition must be *transverse* to the orbits.

#### Averaging over Gauges: the ξ Term

The Lorenz condition `∂·A = 0` is awkward inside a path integral, because a δ function is not a Gaussian. Faddeev and Popov's way out is to use the condition `G^a = ∂^μAᵃ_μ − ωᵃ(x)` for an arbitrary function `ω`. `Δ_FP` does not depend on `ω` (a shift by `ω` does not change `δG/δα`), so `Z` does not depend on `ω` either, and it may be averaged over `ω` with any normalized weight. With the Gaussian weight `exp(−i∫d⁴x ω²/(2ξ))`, the δ function sets `ω = ∂·A`, and

    Z = ∫DA Δ_FP[A] exp(i∫d⁴x [ℒ_YM − (1/2ξ)(∂^μAᵃ_μ)²]).

The gauge-fixing term of QED appears, now derived rather than postulated, and its inverse gives the gluon propagator

    −iδ^{ab}(g_{μν} − (1 − ξ)k_μk_ν/k²)/(k² + iε),

the photon propagator of the quantum field theory book's §8.3.3 times `δ^{ab}`. The parameter `ξ` labels a family of equally valid gauges: Feynman gauge `ξ = 1`, Landau gauge `ξ → 0`, which enforces `∂·A = 0` sharply.

In the toy model, `G = x₂ − ω` averaged with the Euclidean weight `e^{−ω²/(2ξ)}` adds `x₂²/(2ξ)` to the action, the term of Example 9.11. The covariance matrix, the toy's propagator, is the inverse Hessian, `(ξ/a)[[a + 1/ξ, a], [a, a]]`.

**Example 9.16** (Averaging over gauges: what depends on ξ). The program inverts the gauge-fixed Hessian for three values of `ξ`, and samples one case:

```text
--- Example 9.16: Averaging over gauges: what depends on xi
   xi    <(x1-x2)^2>   <x2^2>     <x1^2>      (from the inverse of the gauge-fixed Hessian)
   0.5   0.500000      0.500000   1.000000
   1.0   0.500000      1.000000   1.500000
   3.0   0.500000      3.000000   3.500000
  sampling xi = 1 (400000 seeded draws): <(x1-x2)^2> = 0.499, <x2^2> = 0.999
```

The gauge-invariant quantity `⟨(x₁ − x₂)²⟩ = 1/a = 0.5` is the same in every gauge. The gauge-dependent ones, `⟨x₂²⟩ = ξ` and `⟨x₁²⟩ = ξ + 1/a`, move with `ξ`. The same split holds in QCD: the gluon propagator depends on `ξ`, and so do individual diagrams, but cross sections and other gauge-invariant quantities do not. Sampling 400 000 seeded points from the Gaussian reproduces both numbers to three digits, a reminder that a Monte Carlo average is only as good as its statistics.

#### Exercises

**Exercise 9.13.** For the two-variable Gaussian with the gauge condition `G = x₁`, compute `Δ` and `Z_FP`.

<details><summary>Answer</summary>

`G(x + α(1, 1)) = x₁ + α`, so `Δ = 1`. On the slice `x₁ = 0`, `S = ax₂²/2`, and `Z_FP = ∫dx₂ e^{−ax₂²/2} = √(2π/a) = 1.772454` for `a = 2`, the `β = 0` row of Example 9.15.

</details>

**Exercise 9.14.** Show that `Δ_FP[A^β] = Δ_FP[A]`. (Hint: write `Δ_FP[A]⁻¹ = ∫Dα δ(G(A^α))` and use the invariance of the group measure, `D(αβ) = Dα`.)

<details><summary>Answer</summary>

`Δ_FP[A^β]⁻¹ = ∫Dα δ(G(A^{βα}))`. With `α′ = βα` (group composition) and `Dα′ = Dα` (the Haar measure is invariant under left translation), this is `∫Dα′ δ(G(A^{α′})) = Δ_FP[A]⁻¹`. The determinant is a property of the orbit, not of the point on it.

</details>

**Exercise 9.15.** Invert `O^{μν} = −k²g^{μν} + (1 − 1/ξ)k^μk^ν` and check that the result is the propagator quoted above (without the factor `i`). Which value of `ξ` makes it transverse?

<details><summary>Answer</summary>

Try `D_{νρ} = −(g_{νρ} − (1 − ξ)k_νk_ρ/k²)/k²`. In the product `O^{μν}D_{νρ}`, the `δ^μ_ρ` term is 1 and the `k^μk_ρ` terms carry `−(1 − ξ) − (1 − 1/ξ) + (1 − 1/ξ)(1 − ξ) = 0`. With `ξ = 0`, `k^νD_{νρ} = −(k_ρ − k_ρ)/k² = 0`: Landau gauge is transverse.

</details>

### 9.2.3 Ghosts

The Faddeev–Popov determinant is a functional of `A`. For a non-Abelian group it cannot be pulled out of the integral, and the way to keep it in the Lagrangian is to write it as an integral over new fields.

#### Determinants as Grassmann Integrals

[§1.4.2](01-path-integrals.md#142-determinants-propagators-and-pfaffians) showed that a Gaussian integral over anticommuting variables produces a determinant in the numerator. With *Grassmann* variables `θ_i`, `θ̄_i` obeying `θ_iθ_j = −θ_jθ_i` and the Berezin rules `∫dθ 1 = 0`, `∫dθ θ = 1`,

    ∫Π_i dθ̄_i dθ_i exp(−θ̄ᵀMθ) = det M,

whereas a real bosonic Gaussian gives `(2π)^{N/2}(det M)^{−1/2}`, and a complex one `π^N(det M)^{−1}`. The reason is that a Grassmann exponential stops after `N` terms: only the term with every `θ` and `θ̄` exactly once survives the integration, and the signs from reordering them build the determinant's alternating sum over permutations. A bosonic integral divides by `√det` because each mode contributes `∫e^{−λx²/2}dx ∝ λ^{−1/2}`; a fermionic one multiplies by `λ` because `∫dθ̄dθ e^{−λθ̄θ} = ∫dθ̄dθ (1 − λθ̄θ) = λ`.

So the Faddeev–Popov determinant can be exponentiated with a pair of Grassmann-valued fields `c^a(x)` and `c̄^a(x)`, one per generator:

    Δ_FP[A] = det(δG/δα) ∝ ∫Dc̄Dc exp(i∫d⁴x c̄ᵃ(−δGᵃ/δαᵇ)cᵇ).

Constant factors such as `1/g` and `i` are absorbed in the normalization of `Z`.

**Example 9.17** (A determinant from Grassmann variables). `qfd.grassmann_gaussian` does the Berezin integral of Chapter 1 symbolically in the module's `Grassmann` algebra. The program applies it to a non-symmetric 3 × 3 matrix and compares with a bosonic Gaussian of the symmetric part:

```text
--- Example 9.17: A determinant from Grassmann variables
M = [[2, 0.5, -0.3], [0.1, 1.5, 0.4], [-0.2, 0.3, 1]]:
  ghost pair  int dcbar dc e^(-cbar M c) = 2.57100000;  det M = 2.57100000
  real boson  int d^3x e^(-x.Ms.x/2)     = 9.92378327;  (2 pi)^(3/2) det(Ms)^(-1/2) = 9.92378327
```

The Grassmann integral is `det M = 2.571`, which the program also computes by cofactor expansion, `2(1.5 − 0.12) − 0.5(0.1 + 0.08) − 0.3(0.03 + 0.3)`. The bosonic integral is `(2π)^{3/2}` divided by a square root of a determinant. One determinant up, one down: a pair of complex ghost fields cancels a complex boson with the same operator, which is exactly how ghosts will cancel unphysical gluons.

#### The Ghost Lagrangian

For the Lorenz-type condition `G^a = ∂^μAᵃ_μ − ωᵃ`, an infinitesimal gauge transformation gives `δG^a = ∂^μδAᵃ_μ = (1/g)∂^μ(D_μα)ᵃ`, so the Faddeev–Popov operator is `(1/g)∂^μD_μ^{ab}`, with the adjoint covariant derivative `D_μ^{ab} = ∂_μδ^{ab} + gf^{acb}Aᶜ_μ`. Dropping the constant `1/g`, the complete gauge-fixed Lagrangian is

    ℒ = −¼Fᵃ_μνF^{aμν} − (1/2ξ)(∂^μAᵃ_μ)² + c̄ᵃ(−∂^μD_μ^{ab})cᵇ.

The fields `c` and `c̄` are the *Faddeev–Popov ghosts*: scalar fields, with a Klein–Gordon kinetic term `c̄ᵃ(−∂²)cᵃ`, but anticommuting. That combination violates the spin–statistics theorem, which is acceptable because they never appear as external particles; they are a device for writing a determinant as a local Lagrangian. Expanding the covariant derivative gives one interaction, `−gc̄ᵃ∂^μ(f^{abc}Aᵇ_μcᶜ)`, a ghost–ghost–gluon vertex. In the conventions of Peskin and Schroeder the ghost propagator is `iδ^{ab}/(p² + iε)` and the vertex is `−gf^{abc}p^μ`, with `p` the momentum of the outgoing ghost line.

The key point is that `∂^μD_μ` depends on `A` when `f ≠ 0`. In QED, `D_μ = ∂_μ` on the gauge parameter, the operator is `∂²`, its determinant is a constant, and the ghosts decouple: they are free fields that cancel against nothing and can be dropped. That is why the quantum field theory book never met them.

**Example 9.18** (The Faddeev–Popov matrix in a constant SU(2) background). Take a constant field `A`, which satisfies `∂·A = 0`, and act with the Euclidean operator `−∂_μD_μ` on a ghost plane wave `cᵃ ∝ εᵃe^{ik·x}`. Then `∂_μ → ik_μ` and

    (−∂_μD_μc)ᵃ = k²cᵃ − igf^{abc}(k·Aᵇ)cᶜ,    so    M = k²·1 − g nᵇT_Aᵇ,  nᵇ = k·Aᵇ,

an `(N² − 1) × (N² − 1)` matrix for each `k`. For SU(2) the eigenvalues of `n·T_A` are `−|n|, 0, |n|` (spin 1 along `n`), so the eigenvalues of `M` are `k² ± g|n|` and `k²`, and `det M = k²(k⁴ − g²n²)`. The program varies the strength `A` of `n = A·n̂` at `k² = 1`, `g = 1`:

```text
--- Example 9.18: The Faddeev-Popov matrix in a constant SU(2) background
Euclidean, k^2 = 1, n^b = k.A^b = A nhat, nhat = (0.6, 0, 0.8), g = 1:
    A     eigenvalues of M = k^2 - g n.T_A        det M      k^2 (k^4 - g^2 n^2)
   0.0   +1.000000 +1.000000 +1.000000       +1.000000   +1.000000
   0.5   +0.500000 +1.000000 +1.500000       +0.750000   +0.750000
   1.0   +0.000000 +1.000000 +2.000000       +0.000000   +0.000000
   1.5   -0.500000 +1.000000 +2.500000       -1.250000   -1.250000
QED (f = 0): M = k^2 for every A
```

At `A = 0` the matrix is `k²·1`, as in QED. As the field grows one eigenvalue falls, reaches zero at `g|n| = k²`, and turns negative: the Faddeev–Popov operator acquires a zero mode, and its determinant changes sign. Perturbation theory, an expansion about `A = 0`, never gets there. [Sub chapter 9.4](#94-where-it-fails-gribov-copies) shows what happens when it does: the boundary where the lowest eigenvalue first vanishes is the Gribov horizon.

#### Ghost Loops and the Minus Sign

Because the ghosts are Grassmann fields, every closed ghost loop in a Feynman diagram carries a factor `−1`, like a fermion loop. That sign is their purpose. In Feynman gauge the four components of `Aᵃ_μ` propagate like four scalar fields, two of which, the timelike and the longitudinal, are unphysical. In QED they decouple from conserved currents (the Ward identity of the quantum field theory book's §8.3.2). In Yang–Mills theory they do not decouple from the gluons themselves: a gluon loop in Feynman gauge circulates all four polarizations, and the self-couplings feed the unphysical ones. The ghost loop, with its minus sign and its two (complex) degrees of freedom, subtracts them.

The bookkeeping is easiest in the free theory. The Gaussian integral over the four components of `A` in Feynman gauge gives `det(−∂²)^{−4/2}`, and the ghost pair gives `det(−∂²)^{+1}`. The net power is `−1 = 2 × (−½)`, the determinant of two real scalar fields: two physical polarizations. In `d` dimensions the count is `d − 2`. Ghosts are bookkeeping, like the entries in a double-entry ledger that record a debit for every phantom credit so the books balance.

**Example 9.19** (Two polarizations from four components and two ghosts). On a periodic 4⁴ lattice the program builds the scalar operator `K = −Δ_lat + m²` with `qfd.free_field_kernel` (Euclidean, with a small mass `m = 0.5` to remove the constant zero mode, the same for every component), computes `ln det K` both from the matrix and from the Fourier sum `Σ_p ln(m² + Σ_μ 4 sin²(p_μ/2))`, and adds up the contributions:

```text
--- Example 9.19: Two polarizations from four components and two ghosts
periodic 4^4 lattice, IR mass 0.5: ln det K = 520.478791 (matrix), 520.478791 (Fourier sum)
  4 components, Feynman gauge: -(4/2) ln det K = -1040.957582
  ghost pair c, cbar:          +ln det K       = +520.478791
  total ln Z = -520.478791 = 2 x (one real scalar, -260.239395)
```

Four gauge components contribute `−2 ln det K`, the ghosts `+ln det K`, and the total is exactly that of two real scalars. The ghost determinant is the same operator as the gauge field's only in the free theory; with interactions both become field-dependent, and the cancellation of the unphysical modes then has to be proved for every diagram. [Sub chapter 9.3](#93-brst-symmetry) does that with a symmetry.

#### Exercises

**Exercise 9.16.** Do the Berezin integral `∫dθ̄₁dθ₁dθ̄₂dθ₂ exp(−Σ_{ij} θ̄_iM_{ij}θ_j)` for a 2 × 2 matrix by hand and show that it is `M₁₁M₂₂ − M₁₂M₂₁`.

<details><summary>Answer</summary>

Only the second-order term `½(θ̄ᵀMθ)²` has all four generators. It contains `M₁₁M₂₂(θ̄₁θ₁θ̄₂θ₂ + θ̄₂θ₂θ̄₁θ₁)` and `M₁₂M₂₁(θ̄₁θ₂θ̄₂θ₁ + θ̄₂θ₁θ̄₁θ₂)`, times ½. The pairs `θ̄θ` are even and commute, so the first bracket is `2θ̄₁θ₁θ̄₂θ₂`. In the second, `θ̄₁θ₂θ̄₂θ₁ = −θ̄₁θ₁θ̄₂θ₂`: moving `θ₁` left past `θ̄₂` and `θ₂` gives two signs, and reordering `θ₂θ̄₂ = −θ̄₂θ₂` a third. The same holds for `θ̄₂θ₁θ̄₁θ₂`, so the bracket is `−2θ̄₁θ₁θ̄₂θ₂`. With `∫dθ̄₁dθ₁dθ̄₂dθ₂ θ̄₁θ₁θ̄₂θ₂ = ∫dθ̄₁dθ₁θ̄₁θ₁ · ∫dθ̄₂dθ₂θ̄₂θ₂ = (−1)(−1) = 1`, the result is `M₁₁M₂₂ − M₁₂M₂₁`.

</details>

**Exercise 9.17.** Expand `c̄ᵃ(−∂^μD_μ^{ab})cᵇ` and identify the free ghost Lagrangian and the interaction. Why do the ghosts couple to the gluon but not to the quarks?

<details><summary>Answer</summary>

`−c̄ᵃ∂²cᵃ − gf^{acb}c̄ᵃ∂^μ(Aᶜ_μcᵇ)`; integrating by parts, `∂^μc̄ᵃ∂_μcᵃ + gf^{acb}(∂^μc̄ᵃ)Aᶜ_μcᵇ`. The ghosts come from the gauge condition, which involves only `A`, so the Faddeev–Popov operator `δG/δα` contains only `A`. Quarks enter neither `G` nor its variation.

</details>

**Exercise 9.18.** How many physical polarizations does a gauge field have in `d` spacetime dimensions? Evaluate for `d = 3, 4, 10`.

<details><summary>Answer</summary>

`d` components in Feynman gauge minus 2 from the ghost pair: `d − 2`. That is 1 in three dimensions, 2 in four, 8 in ten (the transverse directions of a light-like momentum).

</details>

**Exercise 9.19.** In Example 9.18 replace SU(2) by SU(3) with `n` along `T³`. The eigenvalues of `T_A³` are `±1`, `±½` (each twice) and `0` (twice). At which field strength does the Faddeev–Popov matrix first acquire a zero mode?

<details><summary>Answer</summary>

`M = k² − gn T_A³` has eigenvalues `k² − gnλ` with `λ ∈ {−1, −½, −½, 0, 0, ½, ½, 1}`. The first zero is at `g|n| = k²`, from `λ = 1` (or `−1` for `n < 0`); the doubly degenerate `λ = ½` modes follow at `g|n| = 2k²`. The program confirms the spectrum of `T_A³`.

</details>

## 9.3 BRST Symmetry

Gauge fixing destroys gauge invariance on purpose. What replaces it is a stranger symmetry, discovered by Becchi, Rouet and Stora (1976) and independently by Tyutin: a global transformation with an anticommuting parameter that mixes the gauge field with the ghosts. It is the tool that proves the two things the Faddeev–Popov recipe promises but does not by itself guarantee: that physical results do not depend on the gauge, and that the negative-norm states never show up in a probability.

### 9.3.1 The BRST Transformation

The transformation is a gauge transformation whose parameter is the ghost field. To make it square to zero without using equations of motion, one more field is needed.

#### The Auxiliary Field

Replace the gauge-fixing term by a Gaussian in an auxiliary field `Bᵃ(x)`, the *Nakanishi–Lautrup field*:

    ℒ = −¼Fᵃ_μνF^{aμν} + Bᵃ∂^μAᵃ_μ + (ξ/2)BᵃBᵃ + c̄ᵃ(−∂^μD_μ^{ab})cᵇ.

`B` has no kinetic term; its equation of motion is algebraic, `∂·Aᵃ + ξBᵃ = 0`, so `Bᵃ = −∂·Aᵃ/ξ`. Substituting back gives `−(∂·A)²/ξ + (∂·A)²/(2ξ) = −(∂·A)²/(2ξ)`, the term of [§9.2.2](#922-the-faddeevpopov-trick). In the path integral the same happens by completing the square: `B` enters quadratically, and its Gaussian integral reproduces the gauge-fixing term exactly, not only classically. The auxiliary field also makes the limit `ξ → 0` smooth: at `ξ = 0`, `B` is a Lagrange multiplier that imposes `∂·A = 0` as a δ function.

Why bother? `B` is the gauge-fixing function written as an independent field, and with it the BRST transformation below closes without using the equations of motion. An analogy from mechanics: a constrained system can be written with the constraint solved, or with a Lagrange multiplier left in; the multiplier form keeps the symmetry structure visible.

**Example 9.20** (Integrating out the auxiliary field B). In Euclidean form the `B` integral is `∫dB exp(−ξB²/2 + iBG)` with `G` standing for `∂·A`. Completing the square, `−(ξ/2)(B − iG/ξ)² − G²/(2ξ)`, gives `√(2π/ξ) e^{−G²/(2ξ)}`. The program does the integral by quadrature:

```text
--- Example 9.20: Integrating out the auxiliary field B
Euclidean: int dB exp(-xi B^2/2 + i B G) against sqrt(2 pi/xi) exp(-G^2/(2 xi)):
  xi = 2.0, G = 0.8: quadrature 1.51038554 (imaginary part < 1e-12), closed form 1.51038554
  xi = 0.5, G = 1.5: quadrature 0.37363052 (imaginary part < 1e-12), closed form 0.37363052
```

The odd part `sin(BG)` integrates to zero, and the even part gives the Gaussian in `G` with width `√ξ`, which is the averaging over gauges of [§9.2.2](#922-the-faddeevpopov-trick) run backwards. The Minkowski version, with `e^{iS}`, is a Fresnel integral and gives the same exponent with `e^{−iG²/(2ξ)}`.

#### Nilpotency and the Jacobi Identity

Let `ε` be a constant Grassmann number. The BRST transformation is `δX = εsX`, with

    sAᵃ_μ = (D_μc)ᵃ,   sψ = igcᵃTᵃψ,   scᵃ = −(g/2)f^{abc}cᵇcᶜ,   sc̄ᵃ = Bᵃ,   sBᵃ = 0.

The first two lines are a gauge transformation with parameter `αᵃ = gεcᵃ`; compare `δA = (1/g)Dα` and `δψ = iαᵃTᵃψ`. So the Yang–Mills Lagrangian and the matter Lagrangian are invariant. The rule for `c` is chosen so that `s` squares to zero. `s` acts as an odd derivation: on a product it obeys `s(XY) = (sX)Y ± X(sY)`, with the minus sign when `X` is Grassmann-odd. *Nilpotency*, `s² = 0` on every field, then follows:

- on `c`: `s²cᵃ` is a sum `f^{abe}f^{ecd}cᵇcᶜcᵈ`; the three ghosts anticommute, so only the totally antisymmetric part of the coefficient survives, and that part is the Jacobi combination, which vanishes;
- on `A`: `s(D_μc)ᵃ = ∂_μ(scᵃ) + gf^{abc}(sAᵇ_μ)cᶜ + gf^{abc}Aᵇ_μ(scᶜ)`. The terms with one `f` cancel in pairs, and those with two `f` form a Jacobi sum (Exercise 9.20);
- on `c̄` and `B`: `s²c̄ = sB = 0`, trivially.

With `s² = 0`, any term of the form `s(X)` is automatically BRST invariant. The gauge-fixing and ghost terms are of that form:

    s[c̄ᵃ(∂^μAᵃ_μ + ξBᵃ/2)] = Bᵃ(∂^μAᵃ_μ + ξBᵃ/2) − c̄ᵃ∂^μ(D_μc)ᵃ,

where the minus sign comes from moving `s` past the odd `c̄`. This is exactly `B∂·A + (ξ/2)B² + c̄(−∂·D)c`. The whole gauge-fixed Lagrangian is `ℒ_YM + s(Ψ)` with the *gauge-fixing fermion* `Ψ = c̄ᵃ(∂·Aᵃ + ξBᵃ/2)`.

The structure has a geometric meaning worth knowing. The ghost `c` behaves like a differential `dα` on the gauge group, the rule `sc = −(g/2)f cc` is the Maurer–Cartan equation of the group, and `s` acts like the exterior derivative `d`, whose square vanishes for the same reason that mixed partial derivatives commute. BRST symmetry is gauge invariance with the gauge parameter promoted to a form.

**Example 9.21** (s² = 0 on the ghosts needs the Jacobi identity). The program represents `c¹ … c^{N²−1}` as generators of the module's `Grassmann` algebra, builds `scᵃ` as quadratic elements, and applies `s` again as an odd derivation, term by term, `s(c^{i₁}c^{i₂}) = (sc^{i₁})c^{i₂} − c^{i₁}(sc^{i₂})`. It also applies `s²` to a constant gauge field, for which `sAᵃ = gf^{abc}Aᵇcᶜ`. Then it repeats the ghost test with the counterfeit structure constants of Example 9.3:

```text
--- Example 9.21: s^2 = 0 on the ghosts needs the Jacobi identity
SU(2), g = 1.0: max coefficient of s^2 c^a < 1e-15; of s^2 A^a (constant A) < 1e-15
SU(3), g = 0.7: max coefficient of s^2 c^a < 1e-15; of s^2 A^a (constant A) < 1e-15
counterfeit f of Example 9.3: max coefficient of s^2 c^a = 0.0750
```

For SU(2) and SU(3), every coefficient of `s²cᵃ` and `s²Aᵃ` vanishes to rounding. For the counterfeit, `s²c` has a coefficient of 0.075, which the program reproduces independently as `(g²/2)` times the totally antisymmetrized product `f^{abr}f^{bpq}` computed with `einsum`. BRST symmetry exists only for genuine Lie algebras, and its nilpotency is the Jacobi identity in another guise.

#### Exercises

**Exercise 9.20.** Show that `s²Aᵃ_μ = 0` follows from `scᵃ = −(g/2)f^{abc}cᵇcᶜ` and the Jacobi identity, and that `s²cᵃ = 0` *is* the Jacobi identity.

<details><summary>Answer</summary>

`s²Aᵃ_μ = ∂_μ(scᵃ) + gf^{abc}(D_μc)ᵇcᶜ + gf^{abc}Aᵇ_μ(scᶜ)`. The terms with one `f` and no `A`: `−(g/2)f^{abc}∂_μ(cᵇcᶜ) + gf^{abc}(∂_μcᵇ)cᶜ`; since `∂_μ(cᵇcᶜ) = (∂_μcᵇ)cᶜ + cᵇ∂_μcᶜ` and `f^{abc}cᵇ∂_μcᶜ = f^{abc}(∂_μcᵇ)cᶜ` (swap the anticommuting factors and relabel `b ↔ c`, two signs), they cancel. The terms with two `f` and one `A`, `g²f^{abc}f^{bde}Aᵈcᵉcᶜ − (g²/2)f^{abc}f^{cde}Aᵇcᵈcᵉ`, are antisymmetric in the two ghosts and combine into `g²A·(Jacobi sum)·cc = 0`. For the ghost, `s²cᵃ = (g²/2)f^{abc}f^{bde}cᵈcᵉcᶜ`; antisymmetrizing the coefficient over `(d, e, c)` gives the three cyclic terms of the Jacobi identity.

</details>

**Exercise 9.21.** Check `s²ψ = 0`.

<details><summary>Answer</summary>

`s(igcᵃTᵃψ) = ig(scᵃ)Tᵃψ − igcᵃTᵃ(sψ)`, the minus sign from moving `s` past `cᵃ`. That is `−(ig²/2)f^{abc}cᵇcᶜTᵃψ − ig·ig cᵃcᵇTᵃTᵇψ`. Since `cᵃcᵇ` is antisymmetric, `cᵃcᵇTᵃTᵇ = ½cᵃcᵇ[Tᵃ, Tᵇ] = (i/2)f^{abc}cᵃcᵇTᶜ`. The second term is therefore `+(g²/2)·i f^{abc}cᵃcᵇTᶜψ`, which after relabelling cancels the first.

</details>

**Exercise 9.22.** Assign *ghost number* +1 to `c`, −1 to `c̄`, and 0 to `A`, `ψ`, `B`. Show that `s` raises the ghost number by 1 and that the Lagrangian has ghost number 0. Why must the gauge-fixing fermion `Ψ` have ghost number −1?

<details><summary>Answer</summary>

`sA = Dc` (0 → 1), `sc ∝ cc` (1 → 2), `sc̄ = B` (−1 → 0), `sψ ∝ cψ` (0 → 1). Every term of `ℒ` pairs a `c` with a `c̄` or has neither. Since `s` adds 1, `s(Ψ)` has ghost number 0, as a term in the Lagrangian must, only if `Ψ` has −1: it must contain one antighost, as `c̄(∂·A + ξB/2)` does.

</details>

### 9.3.2 Gauge Independence and Unitarity

Two consequences of BRST symmetry make the gauge-fixed theory trustworthy. Terms of the form `s(X)` cannot change physical answers, and states of the form `Q_B|χ⟩` cannot be observed.

#### Exact Terms Do Not Matter

A quantity of the form `sX` is called *BRST-exact*; a quantity with `sO = 0` is *BRST-closed*. The BRST transformation is a change of variables in the path integral that leaves the action and the measure invariant (the Jacobian is 1, essentially because `f^{aab} = 0`). Then, for any `X`,

    ⟨sX⟩ = 0.

Proof: since the integral does not change under the change of variables `φ → φ + εsφ`, `⟨X⟩ = ⟨X + εsX⟩`, so `ε⟨sX⟩ = 0`. For a BRST-closed operator `O`, `O·sX = ±s(OX)`, and so `⟨O sX⟩ = 0` as well.

Now differentiate with respect to `ξ`. The `ξ`-dependence of the action is `∫(ξ/2)B²`, which is the `ξ`-dependent part of `s(Ψ)`: `∂ℒ/∂ξ = s(c̄B/2)`. Therefore

    ∂⟨O⟩/∂ξ = i⟨O ∫d⁴x s(c̄B/2)⟩ = 0

for every BRST-closed `O`. The same argument works for any change of the gauge-fixing fermion, `Ψ → Ψ + δΨ`: the action changes by `s(δΨ)` and closed expectation values do not. Gauge-invariant operators such as `Tr F²` or a Wilson loop are BRST-closed, and so their expectation values, and the S-matrix between physical states, are the same in every gauge. An analogy: an exact term is like a total derivative in an ordinary integral, a quantity whose integral is fixed by its boundary values; adding it changes the integrand everywhere and the integral nowhere.

**Example 9.22** (Z does not depend on ξ or on the gauge condition). In the two-variable Gaussian, use the gauge condition `G = x₂ + γx₁`, so `Δ = 1 + γ` (a constant, Abelian ghost determinant), and the auxiliary `B` with weight `ξ`. After the `B` integral of Example 9.20,

    Z(ξ, γ) = (1 + γ)√(2π/ξ) ∫d²x exp(−(a/2)(x₁ − x₂)² − (x₂ + γx₁)²/(2ξ)).

The quadratic form has determinant `a(1 + γ)²/ξ`, so the Gaussian gives `2π√ξ/(√a|1 + γ|)`, and every `ξ` and `γ` cancels: `Z = (2π)^{3/2}/√a`. The program does the two-dimensional integral by quadrature:

```text
--- Example 9.22: Z does not depend on xi or on the gauge condition
G = x2 + gamma x1, Delta = 1 + gamma, B integrated, a = 2:
   xi    gamma   Z(xi, gamma) by 2D quadrature
   0.5     0.0    11.13665599
   1.0     0.0    11.13665599
   3.0     0.0    11.13665599
   1.0     0.5    11.13665599
   1.0     2.0    11.13665599
(2 pi)^(3/2)/sqrt(a) = 11.13665599
```

Five gauges, one answer, `(2π)^{3/2}/√2 = 11.13665599`. The ghost factor `1 + γ` and the `B` normalization `√(2π/ξ)` are both needed: drop either and `Z` depends on the gauge. In the BRST language, changing `ξ` or `γ` adds an exact term to the action. At `γ = −1` the condition `x₂ − x₁ = 0` is an orbit rather than a slice, `Δ = 0`, and gauge fixing fails, as at `β = 3π/4` in Example 9.15.

#### Physical States as Cohomology

The Noether charge of BRST symmetry, `Q_B`, generates `s` on fields, `[Q_B, X}= sX` (a commutator or an anticommutator according to the statistics of `X`), and inherits `Q_B² = 0`. The state space of the covariantly quantized theory is large: it contains timelike and longitudinal gluons and ghosts, and its inner product is indefinite, as the quantum field theory book found for the photon in §8.3.1. The physical states are selected by

    Q_B|phys⟩ = 0,    with |phys⟩ ~ |phys⟩ + Q_B|χ⟩.

States annihilated by `Q_B` are *closed*; states of the form `Q_B|χ⟩` are *exact*. Every exact state is closed, since `Q_B²|χ⟩ = 0`. Because `Q_B` is self-adjoint in the indefinite metric, an exact state is orthogonal to every closed state, itself included: `⟨phys|Q_Bχ⟩ = ⟨Q_B phys|χ⟩ = 0`. So adding it changes no inner product and no probability, and the physical Hilbert space is the quotient *closed modulo exact*, the *cohomology* of `Q_B`. For the photon this is the Gupta–Bleuler construction, in which `|ψ⟩` and `|ψ⟩ + |k⟩` are the same state; BRST cohomology is its generalization to interacting non-Abelian theories. Readers who have met differential forms will recognize the pattern of de Rham cohomology: closed forms modulo exact ones, with `d² = 0` playing the role of `Q_B² = 0`.

**Example 9.23** (Physical states as the cohomology of Q). A six-state model captures one gluon momentum. The states are two transverse gluons `T1, T2`, two unphysical gluon states `a, b`, a ghost `c` and an antighost `c̄`. `Q` maps `a → c` and `c̄ → b`. The metric is positive on `T1, T2` and pairs `a` with `b` and `c` with `c̄` off the diagonal, like the light-like pair `n̄, k` of Example 9.24:

```text
--- Example 9.23: Physical states as the cohomology of Q
states T1, T2, a, b, c, cbar; Q a = c, Q cbar = b; metric: <Ti|Ti> = 1, <a|b> = 1, <c|cbar> = 1
  Q^2 = 0: < 1e-15;  Q self-adjoint in the metric: < 1e-15
  metric eigenvalues: -1 -1 +1 +1 +1 +1  (two negative norms)
  dim ker Q = 4, dim im Q = 2, cohomology dimension = 2
  metric on ker Q: eigenvalues +0.000000 +0.000000 +1.000000 +1.000000
  im Q is null and orthogonal to ker Q: < 1e-15
```

`Q² = 0`, and `Q` is self-adjoint in the metric. The full space has two negative-norm directions. The closed states are `T1, T2, b, c` (dimension 4); the exact ones are `b, c` (dimension 2); the cohomology has dimension 2, the two transverse gluons. On the closed subspace the metric has eigenvalues `1, 1, 0, 0`: positive on the transverse states and zero on the exact ones. No negative norm survives, and the null states, being orthogonal to everything closed, can be dropped.

#### The Kugo–Ojima Quartet

Kugo and Ojima (1979) showed how this works in the full theory. At the level of free fields, `sA_μ = ∂_μc` means that `Q_B` maps a gluon state of polarization `ε` to a ghost state with amplitude proportional to `k·ε`. So the gluon whose polarization has `k·ε ≠ 0`, along the light-like vector `n̄` with `k·n̄ ≠ 0`, is mapped to the ghost `c`: this is the state `a` of Example 9.23. And `sc̄ = B ∝ ∂·A` means that the antighost is mapped to the gluon polarized along `k` itself: the state `b`. The four states (`n̄`-gluon, `k`-gluon, `c`, `c̄`) form a *quartet*, in which two are exact and two are not closed. Quartets contribute zero to every unitarity sum: whatever a timelike or longitudinal gluon puts into an intermediate state, a ghost–antighost pair takes out. The S-matrix restricted to the BRST cohomology is unitary on the two transverse polarizations, although the full state space contains negative norms.

The cancellation can be seen in the polarization sum. For a light-like `k`, choose the light-like `n̄` with `k·n̄ = 1` and two transverse polarizations `ε₁, ε₂`. Then

    −g^{μν} = ε₁^με₁^ν + ε₂^με₂^ν − (k^μn̄^ν + n̄^μk^ν)/(k·n̄).

In Feynman gauge a cut gluon line carries `−g^{μν}`, so the unitarity sum contains, besides the physical transverse sum, the `k n̄` term. Contracted with an amplitude `J^μ` it gives `−2Re[(k·J)(n̄·J*)]/(k·n̄)`. In QED `k·J = 0` (the Ward identity) and the term vanishes. For a gluon emitted from a non-Abelian process with another gluon unphysical, `k·J ≠ 0`, and this term is exactly what the ghost contributions cancel.

**Example 9.24** (The polarization sum and what the ghosts must cancel). The program takes `k = 1.3(1, 0.36, 0.48, 0.8)`, builds `n̄` and the transverse pair, verifies the identity, and evaluates both sides for a conserved and a non-conserved random current:

```text
--- Example 9.24: The polarization sum and what the ghosts must cancel
k = 1.3 (1, 0.36, 0.48, 0.8): k.k = < 1e-14, nbar.nbar = < 1e-14, k.nbar = 1.000000
  -g^mu nu = sum over 2 transverse eps eps - (k nbar + nbar k)/(k.nbar): < 1e-14
  conserved     J: -J.J* = +4.467233, transverse sum = +4.467233, difference +0.000000
  not conserved J: -J.J* = +2.148768, transverse sum = +4.467233, difference -2.318465
```

`k` and `n̄` both have zero norm, and their mutual product is 1, the off-diagonal pairing of `a` and `b` in Example 9.23. For a conserved current the covariant sum equals the transverse sum. For a non-conserved one, the difference is `−2.318465`, which matches `−2Re[(k·J)(n̄·J*)]/(k·n̄)` to rounding. Of the unphysical parts of a current (`k·J` and the component along `k`) only the combination `(k·J)(n̄·J*)` survives in the covariant sum, and in Yang–Mills theory that is the piece a ghost loop or a ghost pair in the cut subtracts.

#### Exercises

**Exercise 9.23.** Show that an exact state `Q_B|χ⟩` has zero norm and is orthogonal to every closed state. Which assumption about `Q_B` is used?

<details><summary>Answer</summary>

`⟨ψ|Q_Bχ⟩ = ⟨Q_Bψ|χ⟩ = 0` for closed `|ψ⟩`. Since `Q_B|χ⟩` is itself closed (`Q_B² = 0`), its norm vanishes too. The assumption is that `Q_B` is self-adjoint in the indefinite inner product, which holds because the BRST current is Hermitian with the standard ghost conjugation conventions. Example 9.23 checks both properties in the six-state model.

</details>

**Exercise 9.24.** In Example 9.22, what goes wrong if the ghost factor `1 + γ` is omitted? And if the `B` normalization `√(2π/ξ)` is omitted?

<details><summary>Answer</summary>

Without `1 + γ`, `Z = (2π)^{3/2}/(√a|1 + γ|)` depends on `γ`: the Jacobian of the gauge condition is what makes different slices agree. Without `√(2π/ξ)`, `Z ∝ √ξ` depends on `ξ`: the normalized average over `ω` requires it. Each is the toy model's version of a ghost or of the `B` integral.

</details>

**Exercise 9.25.** For QED, write the BRST transformations and show that `Q_B|phys⟩ = 0` on one-photon states reproduces the Gupta–Bleuler condition `k·ε = 0`.

<details><summary>Answer</summary>

`sA_μ = ∂_μc`, `sc = 0`, `sc̄ = B`, `sψ = iecψ`. Acting on a one-photon state with polarization `ε`, `Q_B` produces a ghost state with amplitude `∝ k·ε`. So `Q_B|ε⟩ = 0` exactly when `k·ε = 0`: the transverse photons and the photon polarized along `k`, the latter exact (`= Q_B|c̄⟩`) and of zero norm.

</details>

## 9.4 Where It Fails: Gribov Copies

Every argument so far assumed that the gauge condition `G(A^α) = 0` has exactly one solution on each orbit. Gribov (1978) showed that for the Coulomb and Landau gauges of a non-Abelian theory it does not: large fields have several gauge-equivalent copies satisfying the same condition. Perturbation theory, which expands about `A = 0`, never notices. A non-perturbative definition of the gauge-fixed theory does. This sub chapter sees the problem first in the SO(2) model of [§9.2.1](#921-the-problem-of-gauge-orbits), where it can be integrated exactly, then on a lattice of compact links, and ends with the topological theorem that says no continuous gauge condition escapes it.

### 9.4.1 Gribov Copies in Two Variables

The SO(2) model has closed orbits, circles, and a straight gauge-fixing line through the origin crosses every circle twice. That is the simplest possible Gribov problem.

#### Two Crossings per Orbit

Apply the Faddeev–Popov recipe to `S = (|x|² − 1)²` with the gauge condition `G(x) = x₂ = 0`. Rotating a point of the slice `(x₁, 0)` by `θ` gives `x₂ = x₁ sin θ`, so `∂G/∂θ = x₁` at `θ = 0` and the naive Faddeev–Popov determinant is `Δ = |x₁|`. With the group volume `2π` restored, the gauge-fixed integral is

    Z_naive = 2π ∫_{−∞}^{∞} dx₁ |x₁| e^{−S(|x₁|)} = 2 · 2π∫₀^∞ r e^{−S(r)} dr = 2Z.

The line meets the orbit of radius `r` at `x₁ = +r` and at `x₁ = −r`, and the recipe counts both. These two points are *Gribov copies*: distinct, gauge-equivalent configurations that satisfy the same gauge condition. In Example 9.14 they appeared as the factor 2 in `∫dθ δ(r sin θ) = 2/r`.

**Example 9.25** (Two Gribov copies per orbit). `qfd.gauge_fixed_partition_function("naive")` does the one-dimensional integral with `Δ = |x₁|`:

```text
--- Example 9.25: Two Gribov copies per orbit
gauge condition G = x2 = 0; each circle crosses it at x1 = +r and x1 = -r, |dG/dtheta| = r:
  Z without gauge fixing        = 5.13038121
  2 pi int dx1 |x1| e^-S        = 10.26076242   ratio 2.000000
```

The naive result is exactly twice the true `Z` of Example 9.13. Every orbit is counted once from each side of the origin.

#### Counting the Copies

The insertion of 1 has to count all solutions. For an orbit with copies at `θ_i`,

    ∫dθ δ(G(x^θ)) = Σ_i 1/|∂G/∂θ(θ_i)|,    so    1/Δ = Σ_copies 1/|∂G/∂θ|.

In the model both copies have `|∂G/∂θ| = r`, so `1/Δ = 2/r` and the true determinant is `Δ = r/2 = |x₁|/2` on the slice. This is the module's `"copies"` mode. An alternative is to shrink the slice: keep only `x₁ > 0`, a region that contains exactly one copy of each orbit, called a *fundamental modular region*. Exercise 9.26 shows that it also gives `Z`.

**Example 9.26** (Counting the copies restores Z). With `Δ = |x₁|/2` the program recovers the closed form:

```text
--- Example 9.26: Counting the copies restores Z
  1/Delta = 1/r + 1/r, Delta = |x1|/2:  2 pi int dx1 (|x1|/2) e^-S = 5.13038121
  closed form (pi^(3/2)/2)(1 + erf 1)                   = 5.13038121
```

In this model every orbit has exactly two copies, so the naive answer is off by a constant factor, which cancels in every normalized expectation value `⟨O⟩ = Z_O/Z`. That is why the model is benign in this respect. The real Gribov problem is worse in two ways: the number of copies depends on the field, so no constant factor can fix it, and the copies do not all have the same sign of the determinant. [§9.4.2](#942-gribov-copies-in-gauge-theories) shows both, and the next topic shows why the sign matters.

#### The Signed Determinant

The ghost integral of [§9.2.3](#923-ghosts) computes `det(δG/δα)`, not its absolute value. A Grassmann Gaussian has no way to take an absolute value: it returns the determinant with its sign. In perturbation theory the sign is fixed (the operator is close to `−∂²`, which is positive in Euclidean signature), so nothing is lost. Over a whole orbit it is lost: the module's `"signed"` mode uses `Δ = x₁`, what a ghost integral would give, and the two copies `x₁ = ±r` contribute with opposite signs.

The cancellation is not an accident of the straight line. On a closed orbit, any smooth gauge function `G(θ)` is periodic. Between two consecutive simple zeros it keeps one sign, so at successive zeros its slope alternates between up and down, and the number of up-crossings equals the number of down-crossings. The signed count `Σ_i sign G′(θ_i) = ∫dθ G′δ(G)` is therefore zero for every gauge condition, however many copies it has. A road around a lake crosses the shoreline as often going in as coming out.

**Example 9.27** (The signed determinant cancels the copies). The program evaluates the signed integral, then takes four gauge functions on the unit circle, finds their zeros, and computes the number of copies and the signed count in two ways: from the slopes at the zeros, and by integrating `|G′|δ(G)` and `G′δ(G)` with a smeared δ around each zero:

```text
--- Example 9.27: The signed determinant cancels the copies
  Delta = x1 (signed): 2 pi int dx1 x1 e^-S = 0.0
gauge conditions on one orbit theta in [0, 2 pi), r = 1: copies and the signed count
  G = sin t               : 2 copies; sum of signs +0;  int |G'| delta(G) = 2.0000, int G' delta(G) = +0.0000
  G = sin t - 0.3         : 2 copies; sum of signs +0;  int |G'| delta(G) = 2.0000, int G' delta(G) = +0.0000
  G = sin t + 1.5 sin 3t  : 6 copies; sum of signs +0;  int |G'| delta(G) = 6.0000, int G' delta(G) = +0.0000
  G = cos 2t + 0.5 sin t  : 4 copies; sum of signs +0;  int |G'| delta(G) = 4.0000, int G' delta(G) = +0.0000
```

`Z` with the signed determinant is zero. The four gauge functions have 2, 2, 6 and 4 copies, and the signed count is zero for each. This is the finite-dimensional version of Neuberger's theorem: whatever gauge condition is used, a ghost integral over a compact orbit sums the copies with alternating signs and gets zero. On the lattice, where the gauge group is compact at every site, the BRST-gauge-fixed partition function, and with it every expectation value, becomes `0/0` (Neuberger 1987).

#### Exercises

**Exercise 9.26.** Restrict the gauge slice to `x₁ > 0` (one copy per orbit, a fundamental modular region) and show that `Δ = |x₁|` then gives `Z`.

<details><summary>Answer</summary>

`2π∫₀^∞ x₁ e^{−S(x₁)} dx₁` is the polar-coordinate form of `Z` with `r = x₁`: `2π∫₀^∞ r e^{−(r²−1)²} dr = (π^{3/2}/2)(1 + erf 1) = 5.13038121`. The program evaluates the integral and finds `5.13038121`.

</details>

**Exercise 9.27.** For the slice `G = x₂ − c`, show that a circle of radius `r` has two copies if `r > |c|` and none if `r < |c|`, with `|∂G/∂θ| = √(r² − c²)` at both copies.

<details><summary>Answer</summary>

On the circle `x₂ = r sin θ`, so `x₂ = c` has two solutions for `r > |c|` (at `x₁ = ±√(r² − c²)`) and none for `r < |c|`. Rotating changes `x₂` at the rate `∂x₂/∂θ = x₁`, so `|∂G/∂θ| = |x₁| = √(r² − c²)`. Example 9.30 integrates this slice.

</details>

**Exercise 9.28.** Show that `∫₀^{2π} G′(θ)δ(G(θ)) dθ = 0` for any smooth periodic `G` with simple zeros, by a substitution. What does the integral `∫|G′|δ(G)dθ` count?

<details><summary>Answer</summary>

Split the circle into intervals on which `G` is monotonic and substitute `u = G(θ)` on each: `∫G′δ(G)dθ = ∫δ(u)du` over the image of each interval, with the sign of the direction. Each crossing of `u = 0` contributes `+1` going up and `−1` going down, and a periodic function returns to its starting value, so the crossings cancel. With `|G′|` every crossing contributes `+1`: the integral counts the copies.

</details>

### 9.4.2 Gribov Copies in Gauge Theories

In a field theory the copies are not two per orbit but many, their number depends on the field, and their determinants have both signs. A one-dimensional lattice of compact U(1) links already shows all three features.

#### Copies on a Lattice Ring

Put a U(1) gauge field on a ring of `N` sites, as Chapter 12 does in four dimensions: each link `x → x + 1` carries an angle `θ_x`, the lattice version of `aA(x)`. A gauge transformation with angles `α_x` acts as `θ_x → θ_x + α_{x+1} − α_x`, and the only invariant is the *holonomy* `Φ = Σ_x θ_x mod 2π`, the lattice version of `∮A dx`. Two configurations with the same `Φ` lie on the same orbit. *Lattice Landau gauge* picks configurations that maximize

    F(α) = Σ_x cos θ_x^α

over the gauge transformations. Its stationary points satisfy `∂F/∂α_y = sin θ_y^α − sin θ_{y−1}^α = 0`, the lattice form of `∂·A = 0` with `sin θ` playing the role of `aA`. So all links have the same `sin θ_x`: each angle is either `β` or `π − β`, and the holonomy constraint fixes `β`. The Faddeev–Popov operator is minus the Hessian of `F`,

    M = Σ_x cos θ_x (e_{x+1} − e_x)(e_{x+1} − e_x)ᵀ,

a lattice Laplacian with link weights `cos θ_x`. It depends on the field, as `∂·D` does in Yang–Mills theory, because the lattice links are compact: the compact lattice U(1) behaves in this respect like a non-Abelian theory.

The copies with all angles equal have `Nβ = Φ + 2πk`, one for each integer `k` with `|β| < π/2`, and they are local maxima of `F`, the configurations a lattice gauge-fixing algorithm finds, with all weights `cos β > 0`. Their number is the number of `k` with `|Φ + 2πk| < Nπ/2`, about `N/2`. The copies with some angles at `π − β` have negative weights; they are saddles or minima. The chapter's program enumerates all of them with its own helper, `ring_copies`, and the program cross-checks the count by Newton's method from random gauges.

**Example 9.28** (Gribov copies of lattice Landau gauge on a ring). For `Φ = 0.5` and four ring sizes:

```text
--- Example 9.28: Gribov copies of lattice Landau gauge on a ring
U(1) ring, N links, holonomy Phi = 0.5; copies = stationary points of sum_x cos theta_x
    N   copies   local maxima   (closed form: #k with |Phi + 2 pi k| < N pi/2)
    3        6     1            1
    4       12     2            2
    8      280     4            4
   16   102960     8            8
brute-force root finding from 3000 random gauges: N = 3 finds 6, N = 4 finds 12
N = 3 with Phi = 3.0: 2 local maxima (Phi = 0.5: 1)
```

The number of solutions of the gauge condition grows combinatorially, 102 960 for 16 links, and the number of local maxima grows linearly with the volume. Brute-force root finding from 3000 random starts finds exactly the 6 and 12 enumerated solutions for `N = 3` and 4. And the number of maxima depends on the field: for `N = 3`, `Φ = 0.5` has one and `Φ = 3.0` has two. A field-dependent number of copies cannot be divided out by a constant, which is what makes the Gribov problem real.

#### Neuberger's Zero

Now sum the signs. `F` is a smooth function on the space of gauge transformations, which for the ring is a torus `T^{N−1}` (the angles `α_1 … α_{N−1}`, with `α_0 = 0` fixing the global rotation). A classical theorem of topology, Morse theory or the Poincaré–Hopf theorem, says that the stationary points of such a function, each counted with the sign of the determinant of its Hessian, add up to the *Euler characteristic* of the space. For a torus that is 0: every peak on a doughnut is balanced by passes. The sign of the Hessian is the sign of the Faddeev–Popov determinant (up to a fixed overall factor), and so

    Σ_copies sign det′M = χ(T^{N−1}) = 0.

That is exactly what the ghost integral computes. Neuberger (1987) gave the argument for lattice gauge theories with any compact group: the gauge group at each site is a compact manifold of Euler characteristic zero, and the BRST-gauge-fixed lattice partition function is a sum over copies weighted with signs that add to zero. Both the numerator and the denominator of every expectation value vanish: `0/0`.

**Example 9.29** (Neuberger's zero: the signed sum over copies). The program evaluates `det′M`, the product of the nonzero eigenvalues (the global zero mode removed), at every copy, checks it with the matrix-tree theorem `det′M = N Σ_x Π_{y≠x} w_y`, and adds the signs:

```text
--- Example 9.29: Neuberger's zero: the signed sum over copies
    N   copies   sum of |det' M|        sum of sign(det' M)
    3        6   2.043136e+01           +0
    4       12   3.228799e+01           +0
    8      280   2.421465e+03           +0
   16   102960   1.839506e+06           +0
```

The absolute determinants add up to large positive numbers, but the signed sum is zero for every `N`. For `N = 3` the six copies are one maximum (`+`), three saddles (`−`) and two minima (`+`): `1 − 3 + 2 = 0`, the Euler characteristic of the two-torus. A ghost integral over the whole orbit cannot tell a peak from a pass, and the passes cancel the peaks.

#### Horizons, Missed Orbits and Singer's Theorem

Gribov proposed to restrict the integral to the *first Gribov region* `Ω`, the configurations in Landau gauge at which the Faddeev–Popov operator `−∂·D` is positive. Its boundary, where the lowest eigenvalue first reaches zero, is the *Gribov horizon*, seen in Example 9.18. Inside `Ω` the determinant is positive and the ghosts compute `|det|`. But `Ω` still contains copies; the region with exactly one copy per orbit, the fundamental modular region, is smaller and is not known explicitly. The obvious alternative, a cleverer gauge condition, runs into a theorem of Singer (1978): for a non-Abelian gauge theory on the four-sphere `S⁴` (compactified spacetime), no continuous gauge condition selects exactly one representative on every orbit. The space of orbits is topologically twisted, the way a Möbius strip cannot be combed into a cylinder, so any continuous slice either crosses some orbits several times or misses some altogether.

The SO(2) model cannot exhibit Singer's obstruction (its orbit space is a half-line, which has no twist), but it shows the second failure mode: a slice that misses orbits. With `G = x₂ − c` (Exercise 9.27) the circles with `r < |c|` never meet the slice, and the Faddeev–Popov integral loses them. Integrating over the slice with `Δ = |x₁|/2` gives, with `u = r²`, `π∫_{c²}^∞ e^{−(u−1)²}du = (π^{3/2}/2)(1 + erf(1 − c²))`.

**Example 9.30** (A slice that misses orbits). For `c = 0.5`:

```text
--- Example 9.30: A slice that misses orbits
G = x2 - 0.5: circles with r < 0.5 never cross it; Delta = |x1|/2 on the rest
  Z_slice = 4.76413791;  (pi^(3/2)/2)(1 + erf(1 - c^2)) = 4.76413791;  Z = 5.13038121
  missing weight 2 pi int_0^c r e^-S dr = 0.36624330
```

The slice result is smaller than `Z` by exactly the weight of the missed orbits, `2π∫₀^{0.5} r e^{−S} dr = 0.36624330`. Copies overcount; missed orbits undercount; Singer's theorem says that a non-Abelian gauge condition on `S⁴` that is continuous must do one or the other somewhere.

Where are the copies? A rough estimate is that they appear when the field is large enough for `g|A|` to compete with the smallest momenta in the box, which is Example 9.18 with the lowest nonzero momentum `k_min = 2π/L` of a periodic box of side `L`. For a constant SU(2) field `A` along one direction, the lowest eigenvalue `k_min² − gk_min A` crosses zero at `gA = k_min`.

**Example 9.31** (The Gribov horizon comes closer in a larger box). The program finds the crossing by root finding for four box sizes, and evaluates the holonomy of the field at the horizon:

```text
--- Example 9.31: The Gribov horizon comes closer in a larger box
constant SU(2) background A^b_mu = A nhat^b delta_mu1, g = 1, periodic box of side L, Euclidean:
     L    k_min = 2 pi/L   A at which the lowest FP eigenvalue crosses zero
      4   1.570796         1.570796
      8   0.785398         0.785398
     16   0.392699         0.392699
     32   0.196350         0.196350
at the horizon g A L = 2 pi: adjoint holonomy exp(i g A L nhat.T_A) = 1: < 1e-14; fundamental holonomy = -1.000000 x 1
```

The horizon distance falls like `1/L`: in infinite volume, configurations arbitrarily close to `A = 0` in this direction reach the horizon, because the infrared modes have arbitrarily small `k²`. This particular field has zero field strength (only one component), and at the horizon its adjoint holonomy is the identity. It is therefore a gauge transformation of `A = 0` by `U = exp(i(2πx/L)n̂·T)`, which is periodic on the adjoint fields of pure Yang–Mills theory although it is `−1` in the fundamental. The vacuum has a Gribov copy at the horizon. Strong coupling, large volumes and the infrared are where the Faddeev–Popov recipe becomes ill-defined, and they are exactly where QCD confines.

What survives? Perturbation theory, which lives near `A = 0` and in which every copy is far away, is unaffected: the Feynman rules of this chapter, the β function of [Chapter 10](10-asymptotic-freedom.md) and the precision tests of QCD stand. Non-perturbatively there are two routes. One is to restrict the integral to the Gribov region, the program begun by Gribov and continued by Zwanziger, which modifies the infrared behaviour of the gluon and ghost propagators. The other is to avoid gauge fixing altogether. On a lattice the gauge group at each site is compact, its volume is finite, and the integral over gauge orbits is harmless: gauge-invariant quantities are computed with no gauge fixing at all, which is the lattice gauge theory of Chapter 12.

#### Exercises

**Exercise 9.29.** For `N = 32` links and `Φ = 0.5`, how many local maxima does lattice Landau gauge have? Compare the Faddeev–Popov determinants of the two maxima with the smallest `|β|`.

<details><summary>Answer</summary>

The `k` with `|0.5 + 2πk| < 16π` are `k = −8, …, 7`: 16 maxima, as the program confirms. With equal weights `w = cos β` the matrix-tree theorem gives `det′M = N² cos^{N−1}β`. For `k = 0`, `β = 0.5/32 = 0.0156`, and `cos^{31}β ≈ 0.996`; for `k = −1`, `β = (0.5 − 2π)/32 = −0.181`, and `cos^{31}β ≈ 0.601`. The copies carry different weights, so even restricting to maxima does not reduce to a constant factor.

</details>

**Exercise 9.30.** At which `A` does the horizon of Example 9.31 lie for `L = 100`? Explain in one sentence why the infinite-volume limit is the dangerous one.

<details><summary>Answer</summary>

`gA = 2π/100 = 0.062832`. The smallest nonzero momentum `2π/L` goes to zero with growing `L`, so ever weaker fields bring the lowest Faddeev–Popov eigenvalue to zero.

</details>

**Exercise 9.31.** The six copies of the `N = 3` ring are one maximum, three saddles and two minima. Explain the count `1 − 3 + 2 = 0` with a picture of a function on a doughnut, and say why the global maximum alone would not be a valid gauge fixing for a ghost-based (BRST) formulation.

<details><summary>Answer</summary>

A smooth function on a torus, such as the height of a doughnut standing on its edge, has a top, a bottom and two passes (one around each hole); a generic deformation adds maxima, minima and saddles in pairs that keep `max − saddles + min = 0`. Here `1 − 3 + 2 = 0`. Selecting only the global maximum is a non-local rule, not a condition `G = 0` with a local Faddeev–Popov operator. It cannot be written as `s(Ψ)`, so the BRST machinery of [Sub chapter 9.3](#93-brst-symmetry) does not apply to it, although it is perfectly usable for gauge-fixed lattice measurements.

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
