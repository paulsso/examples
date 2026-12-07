# Chapter 9 — Gauge Theories, Ghosts and BRST

Every force of the Standard Model is carried by a gauge field. Electromagnetism is the simplest case, because its group U(1) is Abelian: two phase rotations commute. The strong and weak forces are built on SU(3) and SU(2), whose transformations do not commute, and that one difference changes nearly everything. Gluons carry colour and interact with each other. The field strength is no longer gauge invariant. And the trick that quantized the photon, a gauge-fixing term with the unphysical polarizations quietly decoupling, is no longer enough: inside loops the unphysical gluons must be cancelled by anticommuting scalar fields, the Faddeev–Popov ghosts, which no detector will ever see.

Sub chapter 9.1 builds the covariant derivative, the field strength and the Yang–Mills Lagrangian from local invariance, and computes the colour factors `C_F = 4/3`, `C_A = 3`, `T_F = ½` that every QCD diagram carries. Sub chapter 9.2 shows why the path integral over gauge fields is ill-defined as it stands and how Faddeev and Popov (1967) repaired it, at the price of a determinant that becomes a ghost field. Sub chapter 9.3 finds the symmetry that survives gauge fixing, BRST symmetry, and uses it to show that physical answers do not depend on the gauge and that the negative-norm states never reach a probability. Sub chapter 9.4 shows where the construction breaks: for large fields a gauge condition picks several representatives of one orbit (Gribov copies), and the signed determinant that ghosts compute makes them cancel to zero. Throughout, two-variable models play the role that the zero-dimensional integrals played in [Chapter 3](03-generating-functional.md): every step of the argument can be done there by hand and checked by quadrature.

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

<<OUT 9.1>>

Cyclic orders give `+1`, anticyclic ones `−1`, repeated indices 0. Isospin, the weak interaction and rotations share one algebra.

#### The Gell-Mann Matrices

For SU(3), `Tᵃ = λᵃ/2` with the eight Gell-Mann matrices. `λ¹, λ², λ³` are the Pauli matrices in the upper-left 2 × 2 block, `λ⁴, λ⁵` act in the (1, 3) block and `λ⁶, λ⁷` in the (2, 3) block, each as a symmetric and an antisymmetric matrix, and `λ⁸ = diag(1, 1, −2)/√3`. `qfd.gell_mann_matrices` builds them in this order with `Tr(λᵃλᵇ) = 2δᵃᵇ`. Only `λ³` and `λ⁸` are diagonal, and they commute: SU(3) has *rank* 2, so a colour state carries two quantum numbers where a spin state carries one. `qfd.sun_generators(n)` builds the analogous basis for any `N` (symmetric and antisymmetric off-diagonal pairs, then `N − 1` diagonal matrices); for `N = 3` it is `λ/2` in another order, which changes individual `f^{abc}` labels but no trace or Casimir.

**Example 9.2** (The structure constants of SU(3)). The program feeds `gell_mann_matrices()/2` to `structure_constants` and lists the nonzero `f^{abc}` with `a < b < c`:

<<OUT 9.2>>

Nine independent values, `1`, `±½` and `√3/2`, sit at the textbook triples; antisymmetry gives the rest. Each appears in `3! = 6` orderings, so `Σ(f^{abc})² = 6(1 + 6·¼ + 2·¾) = 24 = N(N² − 1)`. The value `f^{123} = 1` is the SU(2) subgroup of the first three generators.

#### Antisymmetry and the Jacobi Identity

Two properties of `f` carry the theory. *Total antisymmetry*: `f` is antisymmetric in `a, b` like the commutator, and the trace formula is invariant under cyclic permutations of `(a, b, c)`, so it is antisymmetric in every pair. The *Jacobi identity*: for any three matrices,

    [Tᵃ, [Tᵇ, Tᶜ]] + [Tᵇ, [Tᶜ, Tᵃ]] + [Tᶜ, [Tᵃ, Tᵇ]] = 0,

since the twelve products cancel in pairs. Inserting the commutator twice turns it into

    f^{abe}f^{ecd} + f^{bce}f^{ead} + f^{cae}f^{ebd} = 0,

the form `qfd.jacobi_violation` measures. Any antisymmetric array is antisymmetric; only the structure constants of a genuine Lie algebra satisfy Jacobi. It is the consistency condition of the multiplication table, the way associativity makes a table of products consistent, and it returns three times in this chapter: it makes the adjoint matrices a representation ([§9.1.3](#913-casimirs-and-colour-factors)), the field strength covariant ([§9.1.2](#912-the-covariant-derivative-and-the-field-strength)), and the BRST transformation nilpotent ([§9.3.1](#931-the-brst-transformation)).

**Example 9.3** (The Jacobi identity: genuine and counterfeit f). The program checks SU(2) to SU(6). It then multiplies `f^{458}` and its permutations by 1.1, which keeps the array antisymmetric, and measures the damage with `jacobi_violation` and with the commutators of the "adjoint matrices" `−if^{abc}` of [§9.1.3](#913-casimirs-and-colour-factors):

<<OUT 9.3>>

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

<<OUT 9.4>>

The covariant derivative transforms exactly; the ordinary one misses by a number of order one, checked against a finite-difference `|(∂U)ψ|`. The transformed field is still Hermitian and traceless: a gauge transformation never leaves the Lie algebra.

#### The Field Strength

Define the field strength by the commutator of covariant derivatives. The terms with derivatives of `ψ` cancel, leaving

    [D_μ, D_ν] = −igFᵃ_μνTᵃ,    Fᵃ_μν = ∂_μAᵃ_ν − ∂_νAᵃ_μ + gf^{abc}Aᵇ_μAᶜ_ν.

The commutator measures how far parallel transport around a small loop fails to return the colour frame to itself, as the curvature of a sphere is measured by carrying a vector around a triangle. Because `D_μψ → UD_μψ`, `F_μν → UF_μνU⁻¹`: the field strength is *covariant*, not invariant. In QED `U` commutes with `F` and `F` is invariant; a gluon's colour-electric field is not observable by itself. The quadratic term means a non-Abelian field strength can be nonzero for potentials constant in space and time: the frame turns along `x¹` and along `x²`, and if the two turns do not commute, the loop does not close.

**Example 9.5** (Constant potentials with a field strength). Take constant `A₁ = 0.5 T¹`, `A₂ = 0.7 T²` and `g = 1.2`. Only the commutator term contributes:

<<OUT 9.5>>

Only `F³₁₂ = gf^{123}A¹₁A²₂ = 1.2 × 0.5 × 0.7 = 0.42` survives; both potentials along one generator give zero, as in QED, where a constant potential is pure gauge.

#### The Yang–Mills Lagrangian

The Lagrangian of Yang and Mills (1954),

    ℒ_YM = −½ Tr(F_μνF^μν) = −¼ Fᵃ_μν F^{aμν},

is invariant because the trace is cyclic. In components, `Fᵃ → R^{ab}Fᵇ` with a real orthogonal `R`, and `Σ_a(Fᵃ)²` is the length of a vector under rotation. Expanding in `g`,

    ℒ_YM = −¼(∂_μAᵃ_ν − ∂_νAᵃ_μ)² − gf^{abc}(∂_μAᵃ_ν)A^{bμ}A^{cν} − ¼g²f^{abe}f^{cde}Aᵃ_μAᵇ_νA^{cμ}A^{dν}:

`N² − 1` copies of the Maxwell Lagrangian, a cubic vertex `∝ gf^{abc}` times a momentum, and a quartic vertex `∝ g²ff` without derivatives. One coupling fixes the quark–gluon, three-gluon and four-gluon interactions together; gauge invariance allows no other choice.

**Example 9.6** (F rotates in the adjoint, Tr F² does not change). For random components `Fᵃ` and a random `U = exp(iβᵃTᵃ)`, the program transforms `F → UFU⁻¹`:

<<OUT 9.6>>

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

<<OUT 9.7>>

For SU(2), `(T_Aᵃ)_{bc} = −iε^{abc}` are the spin-1 matrices with eigenvalues `−1, 0, 1`: the weak-isospin triplet `W¹, W², W³`.

#### Quadratic Casimirs and the Dynkin Index

In an irreducible representation `R`, `Σ_a T_RᵃT_Rᵃ` commutes with every generator, so by Schur's lemma it is `C_R·1`, the *quadratic Casimir*, the analogue of `J² = j(j + 1)`. The *Dynkin index* fixes the trace, `Tr(T_RᵃT_Rᵇ) = T_Rδᵃᵇ`. Taking the trace of the first gives `C_R d_R = T_R d_G`, with `d_R` the dimension and `d_G = N² − 1`. In the adjoint, `(T_AᵃT_Aᵃ)_{bc} = Σ f^{bad}f^{cad}`, so

    Σ_{c,d} f^{acd}f^{bcd} = C_A δ^{ab} = T_A δ^{ab},

and for SU(N) in our normalization

    C_F = (N² − 1)/(2N),    C_A = N,    T_F = ½,    T_A = N.

`qfd.quadratic_casimir` reads `C_R` from the diagonal of `Σ TᵃTᵃ`, and `qfd.dynkin_index` reads `T_R` from `Tr(T¹T¹)`.

**Example 9.8** (Casimirs and indices of SU(N)). From the matrices, for `N = 2` to 5:

<<OUT 9.8>>

For SU(2), `C_F = ¾ = ½(½ + 1)` and `C_A = 2 = 1(1 + 1)`, the spin-½ and spin-1 values. For SU(3), `C_F = 4/3` and `C_A = 3`. As `N` grows, `C_A/C_F → 2`: a gluon carries about twice the colour charge of a quark.

#### The Completeness Relation and Colour Factors

The generators and the identity span all `N × N` matrices, and in components this reads

    Σ_a Tᵃ_ij Tᵃ_kl = ½(δ_il δ_kj − δ_ij δ_kl/N),

proved in Exercise 9.7. Setting `j = k` and summing gives `C_F = ½(N − 1/N)`. Diagrammatically, a gluon exchanged between quark lines equals the two quark lines swapped, minus a `1/N` term removing the colour singlet, since SU(3) has no ninth, colourless, gluon.

The colour factors of [§10.1.1](10-asymptotic-freedom.md#1011-qcd-and-its-running-coupling) come from these numbers: a quark loop in a gluon line gives `T_F`, a gluon loop `C_A`, a gluon emitted and reabsorbed by a quark `C_F`. The one-loop coefficient `β₀ = (11C_A − 4n_fT_F)/3` is a contest between gluon and quark loops weighted by exactly these factors.

**Example 9.9** (Completeness and the colour factors of SU(3)). The program checks the relation as a four-index array:

<<OUT 9.9>>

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
