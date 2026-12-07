# Chapter 9 — Gauge Theories, Ghosts and BRST

Every force of the Standard Model is carried by a gauge field. Electromagnetism, the one gauge theory a first course quantizes, is the simplest of them, because its symmetry group U(1) is Abelian: two phase rotations give the same result in either order. The strong and weak forces are built on SU(3) and SU(2), whose transformations do not commute, and that one difference changes nearly everything. The gauge field becomes charged under its own symmetry, so gluons interact with gluons. The field strength stops being gauge invariant. And the trick that quantized the photon, adding a gauge-fixing term and letting the unphysical polarizations quietly decouple, is no longer enough. Something has to cancel the unphysical gluons inside loops, and that something is a set of anticommuting scalar fields, the Faddeev–Popov ghosts, which no detector will ever see.

This chapter builds non-Abelian gauge theory from its Lie algebra and then quantizes it with the path integral. Sub chapter 9.1 derives the covariant derivative, the field strength and the Yang–Mills Lagrangian from the demand of local invariance, and computes the group-theory numbers that every QCD diagram carries: the structure constants and the Casimirs `C_F = 4/3`, `C_A = 3`, `T_F = ½`. Sub chapter 9.2 explains why the path integral over gauge fields is ill-defined as it stands, and how Faddeev and Popov (1967) repaired it by keeping one field configuration per gauge orbit, at the price of a determinant that becomes a ghost field. Sub chapter 9.3 finds the symmetry that survives gauge fixing, BRST symmetry, and uses it to prove that physical answers do not depend on the gauge and that the theory is unitary despite its negative-norm states. Sub chapter 9.4 shows where the whole construction breaks: for large fields a gauge condition picks several representatives of one orbit (Gribov copies), and the signed determinant that ghosts compute makes them cancel to zero.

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

<<OUT 9.1>>

The cyclic orders give `+1`, the anticyclic ones `−1`, and any repeated index gives 0. SU(2) is the group of spin: the algebra of isospin, of the weak interaction and of rotations is one and the same.

#### The Gell-Mann Matrices

For SU(3) the standard generators are `Tᵃ = λᵃ/2`, with the eight Gell-Mann matrices `λᵃ`. The first three, `λ¹, λ², λ³`, are the Pauli matrices placed in the upper-left 2 × 2 block, so they form an SU(2) subgroup. `λ⁴, λ⁵` do the same for the (1, 3) block and `λ⁶, λ⁷` for the (2, 3) block, each as a symmetric (σ_x-like) and an antisymmetric (σ_y-like) matrix. The eighth is diagonal, `λ⁸ = diag(1, 1, −2)/√3`, chosen traceless and orthogonal to `λ³`. `qfd.gell_mann_matrices` builds them in this order with `Tr(λᵃλᵇ) = 2δᵃᵇ`. Only `λ³` and `λ⁸` are diagonal, and they commute: SU(3) has *rank* 2, the number of generators that can be diagonalized at once, just as SU(2) has rank 1 (only `σ³` is diagonal). The two diagonal generators give each colour state two quantum numbers, the way `J_z` labels a spin state, except that SU(3) needs two labels.

`qfd.sun_generators(n)` extends the construction to any `N`: for each pair `j < k` a symmetric and an antisymmetric off-diagonal matrix, then `N − 1` diagonal ones, `diag(1, …, 1, −l, 0, …)/√(2l(l+1))`. For `N = 3` these are the Gell-Mann matrices divided by 2 in a different order. The order matters for reading off individual `f^{abc}`; it does not change any trace, Casimir or sum.

**Example 9.2** (The structure constants of SU(3)). The program feeds `gell_mann_matrices()/2` to `structure_constants` and lists every nonzero `f^{abc}` with `a < b < c`:

<<OUT 9.2>>

Nine independent values appear, `1`, `±½` and `√3/2`, at the triples every textbook tabulates. All others follow by antisymmetry. Since each of the nine appears in `3! = 6` orderings, `Σ(f^{abc})² = 6(1 + 6·¼ + 2·¾) = 24`, which is `N(N² − 1)` for `N = 3`. The large value `f^{123} = 1` is the SU(2) subgroup of the first three generators; the `√3/2` couples the off-diagonal pairs to the diagonal `T⁸`.

#### Antisymmetry and the Jacobi Identity

Two properties of `f^{abc}` carry the whole theory. The first is *total antisymmetry*. Antisymmetry in `a, b` is that of the commutator. For the others, use the cyclic property of the trace: `Tr([Tᵃ, Tᵇ]Tᶜ) = Tr(TᵃTᵇTᶜ) − Tr(TᵇTᵃTᶜ)` is invariant under cyclic permutations of `(a, b, c)`, so `f` is cyclic as well as antisymmetric in the first pair, and therefore antisymmetric in every pair.

The second is the *Jacobi identity*. For any three matrices, expanding the brackets shows

    [Tᵃ, [Tᵇ, Tᶜ]] + [Tᵇ, [Tᶜ, Tᵃ]] + [Tᶜ, [Tᵃ, Tᵇ]] = 0,

since all twelve products cancel in pairs. Inserting the commutator twice, `[Tᵇ, Tᶜ] = if^{bce}Tᵉ` and `[Tᵃ, Tᵉ] = if^{aed}Tᵈ`, turns this into a quadratic identity for the structure constants,

    f^{abe}f^{ecd} + f^{bce}f^{ead} + f^{cae}f^{ebd} = 0,

the form `qfd.jacobi_violation` checks. Antisymmetry is cheap: any antisymmetric array has it. The Jacobi identity is what distinguishes the structure constants of a real Lie algebra from an arbitrary antisymmetric array, and it will reappear three times in this chapter: it makes the adjoint matrices a representation (§9.1.3), it makes the field strength transform covariantly (§9.1.2), and it makes the BRST transformation square to zero (§9.3.1). A useful picture is a consistency condition on a multiplication table. The `f^{abc}` say how to multiply two generators; the Jacobi identity says that the three ways of bracketing a triple product agree, the way associativity makes a table of products of numbers consistent.

**Example 9.3** (The Jacobi identity: genuine and counterfeit f). The program checks the identity for SU(2) through SU(6). It then builds a counterfeit SU(3) by multiplying `f^{458}` and its permutations by 1.1, which keeps the array totally antisymmetric, and measures the damage in two ways: with `jacobi_violation`, and by testing whether the "adjoint matrices" `−if^{abc}` built from the counterfeit obey the commutation relations, which is the subject of §9.1.3:

<<OUT 9.3>>

Genuine structure constants pass to rounding for every N. The counterfeit fails by 0.075, the same number by both tests, because the Jacobi identity and the commutation relations of the adjoint matrices are the same equation written in two notations. A ten-per-cent change in one constant destroys the algebra.

#### Exercises

**Exercise 9.1.** Compute `[T⁴, T⁵]` for `T = λ/2` by multiplying the matrices, and read off `f^{453}` and `f^{458}`.

<details><summary>Answer</summary>

`λ⁴λ⁵ − λ⁵λ⁴ = 2i·diag(1, 0, −1)`, so `[T⁴, T⁵] = (i/2)diag(1, 0, −1)`. Expand `diag(1, 0, −1) = T³ + √3 T⁸` (check: `T³ = diag(½, −½, 0)` and `√3 T⁸ = diag(½, ½, −1)`). Hence `[T⁴, T⁵] = i(½T³ + (√3/2)T⁸)`: `f^{453} = f^{345} = ½` and `f^{458} = √3/2`, as in Example 9.2.

</details>

**Exercise 9.2.** Show that `Σ_{abc}(f^{abc})² = N(N² − 1)` using `Σ_{cd} f^{acd}f^{bcd} = Nδ^{ab}` (which §9.1.3 derives), and evaluate it for SU(2) and SU(4).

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

<<OUT 9.4>>

The covariant derivative transforms exactly, to rounding; the ordinary derivative misses by a number of order one, which the program checks against a finite-difference value of `|(∂U)ψ|`. The transformed field is still Hermitian and traceless, a combination of the eight generators: the gauge transformation never leaves the Lie algebra.

#### Infinitesimal Gauge Transformations

Most of the chapter needs only the infinitesimal form. With `U = 1 + iαᵃTᵃ + O(α²)`, the transformation law gives

    A′_μ = A_μ + i[αᵇTᵇ, A_μ] + (1/g)∂_μαᵃTᵃ + O(α²).

The commutator is `iαᵇAᶜ_μ·if^{bca}Tᵃ = −f^{abc}αᵇAᶜ_μTᵃ = f^{abc}Aᵇ_μαᶜTᵃ`, using the antisymmetry of `f`. In components,

    δAᵃ_μ = (1/g)∂_μαᵃ + f^{abc}Aᵇ_μαᶜ = (1/g)(D_μα)ᵃ,

where `(D_μα)ᵃ = ∂_μαᵃ + gf^{abc}Aᵇ_μαᶜ` is the covariant derivative of the adjoint quantity `α`. The first term is the Abelian shift; the second is a rotation of `A` among its colour components. The field that carries the force is itself charged under the force. A photon is neutral, so photons pass through one another; a gluon carries colour, so gluons scatter off gluons.

**Example 9.5** (A finite gauge transformation and its infinitesimal form). The program applies the exact transformation with parameter `εα(x)` for `ε = 10⁻², 10⁻³, 10⁻⁴`, divides the change of the components `Aᵃ = 2Tr(A Tᵃ)` by `ε` and compares with `(1/g)∂α + fAα`:

<<OUT 9.5>>

The difference falls in proportion to `ε`, with a fixed ratio of about 1.59: the formula is exact at first order, and what remains is the `O(ε²)` term of the expansion. This is how a derivation is tested numerically. If the infinitesimal formula had a wrong sign or a missing factor, the error would stay of order one as `ε → 0`.

#### The Field Strength

In electrodynamics the field strength `F_μν = ∂_μA_ν − ∂_νA_μ` can be written as a commutator of covariant derivatives. The same definition works for any group. Acting on `ψ`,

    [D_μ, D_ν]ψ = −ig(∂_μA_ν − ∂_νA_μ)ψ + (−ig)²[A_μ, A_ν]ψ,

because the terms with derivatives of `ψ` cancel. With `[A_μ, A_ν] = Aᵇ_μAᶜ_ν if^{bca}Tᵃ`, define `[D_μ, D_ν] = −igFᵃ_μνTᵃ`; then

    Fᵃ_μν = ∂_μAᵃ_ν − ∂_νAᵃ_μ + gf^{abc}Aᵇ_μAᶜ_ν.

The commutator of covariant derivatives measures how much parallel transport around a small loop fails to return the colour frame to itself, the way the curvature of a sphere is measured by carrying a vector around a triangle. Because `D_μψ → UD_μψ`, the commutator obeys `[D_μ, D_ν] → U[D_μ, D_ν]U⁻¹`: the field strength transforms *covariantly*, `F_μν → UF_μνU⁻¹`, and is not invariant. In QED `U` commutes with everything and `F` is invariant; that is why the electric and magnetic fields are observable while a gluon's colour-electric field is not, by itself, gauge invariant.

The last term in `F` is quadratic in the potential and has no Abelian analogue. It means that a non-Abelian field strength can be nonzero even when the potentials are constant in space and time: the colour frame turns when carried along `x¹` and along `x²`, and if those two turns do not commute, the loop does not close.

**Example 9.6** (Constant potentials with a field strength). Take constant `A₁ = 0.5 T¹` and `A₂ = 0.7 T²` with `g = 1.2`. Every derivative vanishes, so only the commutator term contributes. The program computes `F₁₂` from the matrix commutator and expands it in the generators:

<<OUT 9.6>>

Only the third component survives, `F³₁₂ = gf^{123}A¹₁A²₂ = 1.2 × 1 × 0.5 × 0.7 = 0.42`. Pointing both potentials along the same generator gives zero, as in QED. A constant gauge potential is pure gauge in electrodynamics; in Yang–Mills theory it can carry a field.

#### The Yang–Mills Lagrangian

The simplest Lorentz-invariant and gauge-invariant Lagrangian built from `F` is that of Yang and Mills (1954),

    ℒ_YM = −½ Tr(F_μνF^μν) = −¼ Fᵃ_μν F^{aμν}.

It is invariant because the trace is cyclic: `Tr(UFU⁻¹UFU⁻¹) = Tr(FF)`. In components, `F → UFU⁻¹` means `Fᵃ → R^{ab}Fᵇ` with a real orthogonal matrix `R` (§9.1.3 shows that `R = exp(iαᶜT_Aᶜ)`), and `Σ_a(Fᵃ)²` is the length of a vector under rotation. Expanding `ℒ_YM` in powers of `g`:

    ℒ_YM = −¼(∂_μAᵃ_ν − ∂_νAᵃ_μ)² − gf^{abc}(∂_μAᵃ_ν)A^{bμ}A^{cν} − ¼g²f^{abe}f^{cde}Aᵃ_μAᵇ_νA^{cμ}A^{dν}.

The first term is `N² − 1` copies of the Maxwell Lagrangian, eight free "photons" for SU(3). The second is a cubic self-coupling with one derivative, the three-gluon vertex, proportional to `gf^{abc}` times a momentum. The third is a quartic coupling of order `g²` with no derivative, the four-gluon vertex. A single coupling `g` fixes the quark–gluon, three-gluon and four-gluon interactions together; gauge invariance allows no independent choice. Compare QED, where the Lagrangian is quadratic in `A` and the photon interacts only through the electron current.

**Example 9.7** (F rotates in the adjoint, Tr F² does not change). The program takes a random set of components `Fᵃ` and a random `U = exp(iβᵃTᵃ)`, transforms `F → UFU⁻¹`, and compares the components before and after:

<<OUT 9.7>>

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

The gauge field `Aᵃ_μ` has one component per generator, and §9.1.2 showed that under a global transformation it rotates among those components. The matrices that do the rotating form the *adjoint representation*:

    (T_Aᵃ)_{bc} = −if^{abc}.

They are `(N² − 1) × (N² − 1)`, Hermitian because `f` is real and antisymmetric. For them to be a representation they must obey the same commutation relations as the `Tᵃ`, `[T_Aᵃ, T_Aᵇ] = if^{abc}T_Aᶜ`. Writing out the `(d, e)` element of both sides gives `−f^{adg}f^{bge} + f^{bdg}f^{age} = f^{abc}f^{cde}`, which is the Jacobi identity in another arrangement of indices. Example 9.3 already used this equivalence to measure the counterfeit.

There is an everyday version of the adjoint. Rotations in three dimensions act on vectors; they also act on the rotation generators themselves, since an angular velocity is a vector. A group always acts on its own algebra, and that action is the adjoint representation. Gluons are the generators of colour rotations turned into particles, so they transform in the adjoint, eight of them for SU(3).

**Example 9.8** (The adjoint matrices form a representation). `qfd.adjoint_generators` builds `T_A` from the structure constants of Example 9.2. The program checks Hermiticity and the commutation relations, and diagonalizes `T_A³` for SU(2):

<<OUT 9.8>>

For SU(2), `(T_Aᵃ)_{bc} = −iε^{abc}`, which are the spin-1 matrices in a Cartesian basis: their eigenvalues are `−1, 0, +1`. The adjoint of SU(2) is the vector representation of rotations, three gauge bosons in a triplet, exactly as the weak isospin triplet `W¹, W², W³`.

#### Quadratic Casimirs and the Dynkin Index

In any irreducible representation `R` the sum `Σ_a T_RᵃT_Rᵃ` commutes with every generator. Schur's lemma then says that it is a multiple of the identity, `Σ_a T_RᵃT_Rᵃ = C_R·1`, and the number `C_R` is the *quadratic Casimir* of the representation, the analogue of `J² = j(j + 1)` for angular momentum. The second invariant is the normalization of the trace, `Tr(T_RᵃT_Rᵇ) = T_Rδᵃᵇ`, the *Dynkin index*. Two relations connect them. Taking the trace of `Σ TᵃTᵃ = C_R·1` gives `C_R d_R = T_R d_G`, with `d_R` the dimension of the representation and `d_G = N² − 1` the number of generators. And in the adjoint, `(T_Aᵃ T_Aᵃ)_{bc} = Σ_{a,d} f^{bad}f^{cad}`, so `C_A` and `T_A` both measure the sum of products of two `f`s:

    Σ_{c,d} f^{acd}f^{bcd} = C_A δ^{ab} = T_A δ^{ab}.

For SU(N), with our normalization,

    C_F = (N² − 1)/(2N),    C_A = N,    T_F = ½,    T_A = N.

`qfd.quadratic_casimir` reads `C_R` from the diagonal of `Σ TᵃTᵃ`, and `qfd.dynkin_index` reads `T_R` from `Tr(T¹T¹)`.

**Example 9.9** (Casimirs and indices of SU(N)). The program computes all four numbers from the matrices for `N = 2` to 5, using the adjoint generators built from the structure constants, and checks them against the closed forms; it also checks that `Σ TᵃTᵃ` is indeed a multiple of the identity:

<<OUT 9.9>>

For SU(2), `C_F = ¾ = ½(½ + 1)`, the `j(j + 1)` of spin ½, and `C_A = 2 = 1(1 + 1)`, that of spin 1. For SU(3), `C_F = 4/3` and `C_A = 3`. Note how `C_F` grows like `N/2` while `C_A = N`: for large `N` a gluon carries about twice the colour charge of a quark, a fact behind the large-`N` limit of QCD and behind the observation that gluon jets are broader than quark jets.

#### The Completeness Relation and Colour Factors

The generators together with the identity span all `N × N` matrices. Writing out this completeness in components gives the most useful identity of colour algebra:

    Σ_a Tᵃ_ij Tᵃ_kl = ½(δ_il δ_kj − δ_ij δ_kl/N).

It is proved in Exercise 9.7. Setting `j = k` and summing contracts the left side to `(Σ_a TᵃTᵃ)_il = C_F δ_il`, and the right side to `½(Nδ_il − δ_il/N)`, so `C_F = (N² − 1)/(2N)`. In a diagram the identity has a picture: a gluon line connecting two quark lines can be replaced by two quark lines exchanged, minus a `1/N` correction that removes the colour-singlet combination, since there is no ninth, colourless, gluon in SU(3).

The colour factors of [§10.1.1](10-asymptotic-freedom.md#1011-qcd-and-its-running-coupling) come directly from these numbers. A quark loop inserted in a gluon propagator gives `Tr(TᵃTᵇ) = T_Fδᵃᵇ`. A gluon loop in a gluon propagator gives `f^{acd}f^{bcd} = C_Aδ^{ab}`. A gluon emitted and reabsorbed by a quark gives `Σ_a TᵃTᵃ = C_F`. The β function of QCD, `β₀ = (11C_A − 4n_fT_F)/3`, is a competition between the gluon loops and the quark loops, weighted by exactly these factors.

**Example 9.10** (Completeness and the colour factors of SU(3)). The program checks the completeness relation as a four-index array for `N = 2, 3, 4`, and prints the three colour factors of SU(3):

<<OUT 9.10>>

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
