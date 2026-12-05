# Chapter 12 — Identical Particles, Entanglement and Bell's Theorem

Every chapter so far has followed one particle at a time. With two particles, two features appear that a single particle cannot show. The first is **identity**. Two electrons are not merely similar, like two coins from one mint. They are interchangeable, and the wave function of a pair must be symmetric or antisymmetric when the two are swapped. That rule gives the Pauli exclusion principle, the shell structure of atoms, and an apparent "exchange force" that pushes electrons apart and aligns their spins in a magnet, although no such force appears in the Hamiltonian. The second feature is **entanglement**. A pair can be in a definite state while neither member is. Its correlations are stronger than any mechanism with local instructions can produce, as Bell's theorem proves, and yet they cannot carry a message.

Both features come from one piece of mathematics: the state of two particles is a function of *both* coordinates, `ψ(x₁, x₂)`, a vector in the tensor product of the one-particle spaces, not a pair of one-particle states. [§12.1](#121-identical-particles) and [§12.2](#122-the-exchange-force) ask what follows when the particles are identical and the function must respect the exchange of its arguments. [§12.3](#123-entanglement) and [§12.4](#124-epr-bell-and-no-signaling) ask what follows when the subsystems are distinguishable but the function does not factorize.

After this chapter you will be able to build symmetrized states and Slater determinants; compute the exchange shift of two particles in a box and the singlet–triplet splitting behind Hund's rule; test a state for entanglement with a singular value decomposition and compute its entropy and reduced density matrix; derive the CHSH bound `|S| ≤ 2` and its quantum violation `2√2`; and show that Alice's measurement cannot change anything Bob can measure.

The chapter draws on the box of [Chapter 4](04-square-wells.md), the Dirac notation of [Chapter 7](07-two-level-systems.md), the spin of [Chapter 8](08-spin.md), `s(s + 1)` from [Chapter 9](09-angular-momentum.md) and perturbation theory from [Chapter 11](11-approximation-methods.md). Lengths are in units of the box width `L` (`L = 1` in the computations), and spin operators in units of `ħ`, so `S = σ/2`. The program `book/examples/ch12.py` calls the functions of `qm.py`, prints every number quoted below and checks each against an independent value. The notebook `notebooks/ch12-entanglement-and-bell.ipynb` draws the densities and curves that this chapter describes in words.

## 12.1 Identical Particles

Two classical billiard balls can always be told apart: follow each along its trajectory, or paint a dot on one. Quantum particles have no trajectories, since position and momentum are never both sharp ([§3.3.2](03-uncertainty.md#332-robertsons-inequality)), and when two electrons' wave packets overlap there is no fact about which is which. This sub chapter turns that observation into a rule for the wave function and draws its first consequences.

### 12.1.1 The Exchange Operator

The rule is stated with one operator, which swaps the labels of the two particles. Its eigenvalues are `±1`, and nature uses both.

#### Two Particles, One Wave Function

For two particles on a line, `|ψ(x₁, x₂)|² dx₁ dx₂` is the probability of finding particle 1 in `[x₁, x₁ + dx₁]` *and* particle 2 in `[x₂, x₂ + dx₂]`, and `∫∫|ψ|² dx₁dx₂ = 1`. The Hamiltonian is

    H = −(ħ²/2m) ∂²/∂x₁² − (ħ²/2m) ∂²/∂x₂² + V(x₁) + V(x₂) + W(x₁ − x₂).

Without interaction (`W = 0`) the product `ψ_a(x₁) ψ_b(x₂)` of two one-particle eigenfunctions is an eigenfunction with energy `E_a + E_b`: particle 1 in **orbital** `a` (the chemists' word for a one-particle state), particle 2 in orbital `b`.

That is right for distinguishable particles, an electron and a proton, say. For two electrons it is wrong. Think of a bank account. Deposit a dollar on Monday and another on Tuesday, and the question "which dollar is Monday's?" has no answer: coins in a jar can be marked, money in an account cannot. Identical quantum particles are like the money. No measurement may depend on which is which, so every density must be unchanged when the labels are swapped:

    |ψ(x₁, x₂)|² = |ψ(x₂, x₁)|².

A product with `a ≠ b` violates this: it ties the label "particle 1" to orbital `a`.

**Example 12.1** (Labels that leave a mark). Put one particle in each of the box orbitals `ψ_n(x) = √2 sin(nπx)`, `n = 1, 2`. Since `ψ₁(1/4) = 1`, `ψ₂(1/2) = 0`, `ψ₁(1/2) = √2` and `ψ₂(1/4) = √2`, the product `ψ₁(x₁)ψ₂(x₂)` has density 0 at `(1/4, 1/2)` and `(√2·√2)² = 4` at `(1/2, 1/4)`. The symmetric and antisymmetric combinations defined below give `(0 ± 2)²/2 = 2` at both points:

```text
--- Example 12.1: Labels that leave a mark
joint density |psi(x1, x2)|^2 for orbitals n = 1, 2 in the unit box
  distinguishable: (0.25, 0.50) -> 0.000000   (0.50, 0.25) -> 4.000000
  boson          : (0.25, 0.50) -> 2.000000   (0.50, 0.25) -> 2.000000
  fermion        : (0.25, 0.50) -> 2.000000   (0.50, 0.25) -> 2.000000
  on the 1200 x 1200 grid: max | |psi(x1,x2)|^2 - |psi(x2,x1)|^2 | = 4.0000 (distinguishable), < 1e-12 (boson and fermion)
```

"Particle 1 at `1/4`, particle 2 at `1/2`" is impossible while the reverse is likely, a distinction that means nothing for identical particles.

#### Bosons and Fermions

The **exchange operator** swaps the arguments, `P₁₂ ψ(x₁, x₂) = ψ(x₂, x₁)`. Swapping twice changes nothing, `P₁₂² = 1`, so if `P₁₂ψ = λψ` then `λ² = 1`: the only eigenvalues are `+1` (symmetric functions) and `−1` (antisymmetric ones). `P₁₂` is Hermitian ([§7.2.1](07-two-level-systems.md#721-hermitian-operators)) and unitary ([§7.3.1](07-two-level-systems.md#731-unitary-operators-and-the-propagator)): both an observable and a symmetry operation.

For identical particles `H` is unchanged by the swap, so `[H, P₁₂] = 0`, and the exchange symmetry of a state is conserved. Which symmetry a pair has is settled by the **symmetrization postulate**: states of identical particles are eigenstates of every exchange operator. Nature uses both eigenvalues:

| | bosons | fermions |
|---|---|---|
| exchange eigenvalue | `+1` (symmetric) | `−1` (antisymmetric) |
| spin | integer: 0, 1, 2, … | half-integer: ½, 3/2, … |
| examples | photons, ⁴He atoms, pions | electrons, protons, neutrons, ³He atoms |
| two in one orbital | allowed | forbidden |

The link between symmetry and spin is the **spin–statistics theorem** of relativistic quantum field theory (Pauli 1940); this book takes it as given and leaves its proof to a second course. A composite particle counts its fermions: ⁴He, with six, is a boson; ³He, one neutron short, is a fermion.

For orthonormal orbitals `a ≠ b` the normalized combinations are

    ψ_±(x₁, x₂) = [ψ_a(x₁) ψ_b(x₂) ± ψ_b(x₁) ψ_a(x₂)] / √2,

`+` for bosons and `−` for fermions. Each says only "one particle is in `a` and one in `b`". The module builds all three on a grid, rows labelled by `x₁` and columns by `x₂`, so that `P₁₂` is the matrix transpose:

```python
def two_particle_box_state(n1, n2, x, kind, length=1.0):
    a = box_orbital(n1, x, length)
    b = box_orbital(n2, x, length)
    direct, exchange = np.outer(a, b), np.outer(b, a)
    if kind == "distinguishable":
        return direct
    sign = {"boson": 1.0, "fermion": -1.0}[kind]
    return (direct + sign * exchange) / np.sqrt(2)
```

**Example 12.2** (Exchange eigenvalues and the 50/50 split of a product). On the 1200 × 1200 grid of the unit box the program computes the norms, `⟨P₁₂⟩ = ∫∫ψ(x₁, x₂) ψ(x₂, x₁)`, and the overlaps of the product with `ψ_±`:

```text
--- Example 12.2: Exchange eigenvalues and the 50/50 split of a product
  norms: distinguishable 1.000000, boson 1.000000, fermion 1.000000
  <P12>: boson +1.000000, fermion -1.000000, distinguishable +0.000000
  product = (psi_+ + psi_-)/sqrt2: weights |<psi_+|prod>|^2 = 0.500000, |<psi_-|prod>|^2 = 0.500000
```

`ψ_±` are eigenfunctions with eigenvalues `±1`. The product is not: its `⟨P₁₂⟩ = |⟨1|2⟩|² = 0` is the equal-weight average of `+1` and `−1`. Indeed `ψ₁(x₁)ψ₂(x₂) = (ψ_+ + ψ_−)/√2`, so a "distinguishable" pair in orthogonal orbitals is half boson pair and half fermion pair. That is why, in [§12.2](#122-the-exchange-force), the distinguishable result is always the average of the other two.

#### Exercises

**Exercise 12.1.** Show that `P₁₂` is Hermitian and that it commutes with `H = p₁²/2m + p₂²/2m + V(x₁) + V(x₂) + W(|x₁ − x₂|)`. Would it commute if the masses differed?

<details><summary>Answer</summary>

Renaming `x₁ ↔ x₂` in `∫∫ φ*(x₁, x₂) ψ(x₂, x₁)` gives `∫∫ φ*(x₂, x₁) ψ(x₁, x₂)`, so `⟨φ|P₁₂ψ⟩ = ⟨P₁₂φ|ψ⟩`. Under the swap each term of `H` turns into its partner and `W(|x₁ − x₂|)` is unchanged, so `P₁₂H = HP₁₂`. With masses `m₁ ≠ m₂` the kinetic terms would trade places with the wrong masses, and `[H, P₁₂] ≠ 0`: particles of different mass are distinguishable.

</details>

**Exercise 12.2.** (a) If `⟨a|b⟩ = s ≠ 0`, normalize `ψ_a(x₁)ψ_b(x₂) ± ψ_b(x₁)ψ_a(x₂)`. (b) What goes wrong with `ψ_±` when `a = b`?

<details><summary>Answer</summary>

(a) The squared norm is `2 ± 2|s|²`, so the constant is `1/√(2(1 ± |s|²))`. (b) The fermion combination vanishes identically, so no such state exists. The boson combination is `√2 ψ_a(x₁)ψ_a(x₂)`, with norm 2; the normalized state of two bosons in one orbital is the plain product `ψ_a(x₁)ψ_a(x₂)`, already symmetric.

</details>

**Exercise 12.3.** Two identical particles can each occupy one of `d` orbitals. How many independent states are there for distinguishable particles, bosons and fermions? Compute the dimensions as the traces of the projectors `(1 ± SWAP)/2`.

<details><summary>Answer</summary>

`d²` products; `d(d + 1)/2` symmetric states (`d` with both in one orbital, `d(d − 1)/2` symmetrized pairs); `d(d − 1)/2` antisymmetric pairs. The last two add to `d²`. The program finds 3 and 1 for `d = 2`, 6 and 3 for `d = 3`, 10 and 6 for `d = 4`. For two spins (`d = 2`) they are the triplet and the singlet of [§12.2.2](#1222-overlap-spin-and-hunds-rule).

</details>

### 12.1.2 Slater Determinants and Pauli Exclusion

For `N` fermions the antisymmetric state is a determinant, and its vanishing with equal rows or equal columns is the exclusion principle in two forms.

#### The Slater Determinant

The state of `N` fermions must change sign under the exchange of *any* two labels. Take the product `φ₁(x₁)⋯φ_N(x_N)` of orthonormal orbitals, apply every permutation `P` of the positions, and add the results with the sign `sgn P` (`+1` for an even number of swaps, `−1` for odd). That is the Leibniz expansion of a determinant:

    Ψ(x₁, …, x_N) = (1/√N!) Σ_P sgn P · φ₁(x_{P1}) ⋯ φ_N(x_{PN}) = det[φ_i(x_j)] / √N!.

This **Slater determinant** has a row per orbital and a column per particle. Swapping two particles swaps two columns and flips the sign. The `N!` terms are orthonormal, hence the `1/√N!`. For `N = 2` it is `ψ_−`. (For bosons the same sum without signs is a *permanent*.)

```python
def slater_determinant(orbitals, positions):
    from math import factorial
    mat = np.array([[phi(xj) for xj in positions] for phi in orbitals])
    return float(np.linalg.det(mat)) / np.sqrt(factorial(len(orbitals)))
```

**Example 12.3** (A three-fermion Slater determinant). Three fermions occupy the box orbitals `n = 1, 2, 3`. The program evaluates `Ψ` at `(0.21, 0.47, 0.83)`, compares with the explicit six-term sum, and permutes the positions:

```text
--- Example 12.3: A three-fermion Slater determinant
  Psi(0.21, 0.47, 0.83) = -3.148249   (sum over the 6 permutations: -3.148249)
  Psi(0.47, 0.21, 0.83) = +3.148249   (one swap: sign flips)
  Psi(0.47, 0.83, 0.21) = -3.148249   (cyclic shift = two swaps: unchanged)
```

The LU-based `np.linalg.det` agrees with the Leibniz sum. One swap flips the sign; the cyclic shift, two swaps, does not. `|Ψ|²` depends only on *which* positions are occupied.

#### Pauli Exclusion

A determinant with two equal rows vanishes, so **no two identical fermions can occupy the same orbital**: the **Pauli exclusion principle**. Picture a theatre. Fermions hold numbered tickets, one patron per seat, so a crowd fills the hall from the front row back. Bosons may share seats, and a cold crowd of them piles into the best one: a Bose–Einstein condensate.

A determinant with two equal columns vanishes too, so two identical fermions are never found at the same point. "Point" must include every label of the orbital: for electrons, the statement is that two electrons *of the same spin* never coincide. Two electrons of opposite spin may share a spatial orbital and a point, as the two 1s electrons of helium do. Neither zero comes from a force. The Hamiltonian has no term that keeps fermions apart; the symmetry of the state alone does it.

**Example 12.4** (Pauli exclusion, two ways). The program builds a determinant with a repeated orbital, one with two particles at one point, and checks the diagonal of the two-fermion grid state:

```text
--- Example 12.4: Pauli exclusion, two ways
  repeated orbital (1, 1, 3), positions (0.21, 0.47, 0.83): |Psi| < 1e-14
  orbitals (1, 2, 3), two particles at one point (0.3, 0.3, 0.8): |Psi| < 1e-14
  two-fermion grid state (n = 1, 2): max |psi(x, x)| on the diagonal < 1e-12
```

In the notebook's density plot the fermion zero is a dark valley along `x₁ = x₂`, where the boson density is enhanced.

#### Filling the Levels

For `N` non-interacting particles, `H = h(x₁) + ⋯ + h(x_N)`, and a product or Slater determinant of eigenorbitals has the sum of their energies. The ground state is the lowest sum the symmetry allows: bosons all take the lowest orbital (`E = N E₁`); spinless fermions take one orbital each from the bottom up; spin-½ fermions take two per spatial orbital, one of each spin. In the box `E_n = n²E₁`, `E₁ = π²ħ²/(2mL²)` ([§4.1.1](04-square-wells.md#411-standing-waves-between-hard-walls)), so `N` spinless fermions have `Σn² = N(N + 1)(2N + 1)/6` units. The energy grows like `N³`, and that growth is a pressure: squeezing the gas raises every filled level. This *degeneracy pressure* holds up the electron gas of a metal and a white dwarf star, even at zero temperature.

**Example 12.5** (Filling the box: fermions, bosons, electrons). For `N = 1, …, 5` the program adds up the levels for each kind and, as an independent check on the spinless fermions, sums the lowest `N` levels of the 400-point finite-difference Hamiltonian of [§4.4.1](04-square-wells.md#441-the-grid-hamiltonian-in-a-box):

```text
--- Example 12.5: Filling the box: fermions, bosons, electrons
  N   spinless fermions   bosons   spin-1/2 fermions   (units of E_1; FD check for spinless fermions)
  1     1 (FD   1.000)       1        1
  2     5 (FD   5.000)       2        2
  3    14 (FD  14.000)       3        6
  4    30 (FD  29.998)       4       10
  5    55 (FD  54.995)       5       19
```

The finite-difference sums agree to a few parts in `10⁴`, the `h²` error of the three-point Laplacian. Five bosons cost 5 units, five electrons 19, five spinless fermions 55. Exclusion is why the periodic table has rows.

#### Exercises

**Exercise 12.4.** Write the three-fermion Slater determinant as six products and show that `1/√3!` normalizes it.

<details><summary>Answer</summary>

`√6 Ψ = φ₁(x₁)φ₂(x₂)φ₃(x₃) − φ₁(x₁)φ₂(x₃)φ₃(x₂) − φ₁(x₂)φ₂(x₁)φ₃(x₃) + φ₁(x₂)φ₂(x₃)φ₃(x₁) + φ₁(x₃)φ₂(x₁)φ₃(x₂) − φ₁(x₃)φ₂(x₂)φ₃(x₁)`. Each product has norm 1. Two different permutations put some particle in two different orthogonal orbitals, so the cross terms vanish, and `∫|Ψ|² = 6/6 = 1`.

</details>

**Exercise 12.5.** What is the ground energy of three spinless fermions in a box, in units of `E₁ = π²ħ²/(2mL²)`? And of three bosons?

<details><summary>Answer</summary>

The fermions fill `n = 1, 2, 3`: `(1 + 4 + 9)E₁ = 14E₁`. The bosons all occupy `n = 1`: `3E₁`. The finite-difference sum gives `14.000 E₁`.

</details>

**Exercise 12.6.** Five non-interacting electrons are confined to a box of width `L = 1 nm`. With `E₁ = h²/(8m_eL²)`, find their ground energy in eV and compare with five spinless fermions.

<details><summary>Answer</summary>

`E₁ = 0.3760 eV`. The electrons fill `n = 1, 1, 2, 2, 3`: `19E₁ = 7.145 eV`. Spinless fermions need `n = 1, …, 5`: `55E₁ = 20.682 eV`. Spin halves the number of levels to fill and cuts the energy almost threefold.

</details>

## 12.2 The Exchange "Force"

Exchange symmetry changes where particles are found relative to each other, even when nothing acts between them: bosons crowd together and fermions keep apart. With spin included, it makes the energy of two electrons depend on their spin alignment, although the Hamiltonian contains no spin. That is Hund's rule, and on a larger scale ferromagnetism.

### 12.2.1 Two Particles in a Box

The measure of closeness is the mean square separation `⟨(x₁ − x₂)²⟩`. It expands into one-particle matrix elements, all of which have closed forms in the box.

#### Expanding the Symmetrized Density

Take real orthonormal orbitals `a`, `b` and write `a₁` for `ψ_a(x₁)`. The densities are

    distinguishable:  |ψ|² = a₁² b₂²,
    bosons/fermions:  |ψ_±|² = ½ [a₁² b₂² + b₁² a₂² ± 2 a₁ b₁ a₂ b₂].

The last term, which mixes the orbitals at each position, is the **exchange density**. Expand `(x₁ − x₂)² = x₁² + x₂² − 2x₁x₂` term by term. For distinguishable particles, `⟨x₁²⟩ = ⟨x²⟩_a`, `⟨x₂²⟩ = ⟨x²⟩_b` and `⟨x₁x₂⟩ = ⟨x⟩_a⟨x⟩_b`. For the symmetrized pairs, `⟨x₁²⟩ + ⟨x₂²⟩` is the same sum, because the exchange term contributes `±⟨a|x²|b⟩⟨b|a⟩ = 0`. The cross term carries the difference:

    ⟨x₁x₂⟩_± = ⟨x⟩_a⟨x⟩_b ± ⟨a|x|b⟩⟨b|x|a⟩ = ⟨x⟩_a⟨x⟩_b ± |⟨a|x|b⟩|².

Hence

    ⟨(x₁ − x₂)²⟩_± = ⟨x²⟩_a + ⟨x²⟩_b − 2⟨x⟩_a⟨x⟩_b ∓ 2|⟨a|x|b⟩|²,

upper sign for bosons. The first three terms are the distinguishable result. The **exchange term** `2|⟨a|x|b⟩|²` is subtracted for bosons and added for fermions.

For the box with `n = 1, 2` the ingredients are elementary. By symmetry about the centre, `⟨x⟩_n = L/2`. Integrating by parts twice gives `⟨x²⟩_n = L²(1/3 − 1/(2n²π²))`. With `2 sin(πx) sin(2πx) = cos(πx) − cos(3πx)` and `∫₀¹ x cos(kπx) dx = −2/(kπ)²` for odd `k`,

    ⟨1|x|2⟩ = L[−2/π² + 2/(9π²)] = −16L/(9π²),

and the distinguishable result is `⟨x²⟩₁ + ⟨x²⟩₂ − L²/2 = L²(1/6 − 5/(8π²))`.

**Example 12.6** (The matrix elements of the exchange term). The program computes each matrix element by adaptive quadrature (`scipy.integrate.quad`) against its closed form:

```text
--- Example 12.6: The matrix elements of the exchange term
  <x>_1 = 0.500000   <x>_2 = 0.500000                  (closed form 1/2)
  <x^2>_1 = 0.282673   <x^2>_2 = 0.320668          (1/3 - 1/(2 n^2 pi^2))
  <1|x|2> = -0.180127   -16/(9 pi^2) = -0.180127
  distinguishable <(x1-x2)^2> = <x^2>_1 + <x^2>_2 - 2<x>_1<x>_2 = 0.103341   1/6 - 5/(8 pi^2) = 0.103341
  exchange term 2|<1|x|2>|^2 = 0.064891
```

Both orbitals have their mean at the centre, so the distinguishable separation, `0.103341 L²`, comes from the spreads alone. The exchange term 0.064891 is more than half of it: no small correction.

#### Three Kinds of Pair

The grid version of the double integral is `mean_square_separation`, where `sep2` holds `(x₁ − x₂)²` at every point of the plane:

```python
def mean_square_separation(psi2, x, h):
    sep2 = (x[:, None] - x[None, :]) ** 2
    return float(np.sum(np.abs(psi2) ** 2 * sep2) * h * h)
```

**Example 12.7** (Three kinds of pair in one box). For the three states of Example 12.2 the program compares the grid with the closed forms `L²(1/6 − 5/(8π²)) ∓ 2(16/(9π²))²L²`:

```text
--- Example 12.7: Three kinds of pair in one box
two particles in a box of width L = 1, states n = 1 and n = 2: <(x1 - x2)^2> / L^2
  distinguishable: grid 0.103341   closed form 0.103341   rms separation 0.3215 L
  boson          : grid 0.038450   closed form 0.038450   rms separation 0.1961 L
  fermion        : grid 0.168232   closed form 0.168232   rms separation 0.4102 L
  boson - distinguishable = -0.064891, fermion - distinguishable = +0.064891
```

The grid agrees to all six digits. The rms separations are 0.20 L for bosons, 0.41 L for fermions and 0.32 L for distinguishable particles, with the same orbitals, the same energy and no interaction. The shifts are equal and opposite, as the 50/50 split of Example 12.2 requires.

The phrase "exchange force" is common, but nothing in the Hamiltonian distinguishes the three cases, and their energies are identical. Think of a dance floor with a house rule about how partners mirror each other's steps: nobody pushes or pulls, yet the rule alone changes how close the partners end up.

#### Bunching and Antibunching

On the diagonal `x₁ = x₂ = x` the densities are `a²b²` (distinguishable), `½(2ab)² = 2a²b²` (bosons) and 0 (fermions). Bosons are found at the same point twice as often as distinguishable particles, fermions never. In the unit box `∫ψ₁²ψ₂² dx = 4∫₀¹ sin²(πx) sin²(2πx) dx = 1`, so the diagonal integrals are exactly 1, 2 and 0. The doubling is **bunching**, the zero **antibunching**, and the depleted region around the diagonal is the *exchange hole*.

**Example 12.8** (Bunching and antibunching). The program computes the diagonal integrals on the grid, and the probability of finding the pair within `0.1 L` both by summing the grid and by two-dimensional quadrature (`scipy.integrate.dblquad`):

```text
--- Example 12.8: Bunching and antibunching
  kind              int |psi(x, x)|^2 dx   P(|x1 - x2| < 0.1): grid   quadrature
  distinguishable   1.000000               0.2006         0.2000
  boson             2.000000               0.3853         0.3842
  fermion           0.000000               0.0160         0.0158
```

Within `0.1 L` the bosons are found 38% of the time, nearly twice the distinguishable 20%, the fermions under 2%. The grid column is slightly off in the third digit because it cuts the strip `|x₁ − x₂| < 0.1` with jagged edges. Bunching is measurable: photons from a thermal source arrive at two detectors in coincidence more often than chance (the Hanbury Brown–Twiss effect, used to measure the sizes of stars), while electrons show antibunching.

#### Exercises

**Exercise 12.7.** Repeat the box calculation for the orbitals `n = 1` and `n = 3`. Do the three kinds of pair now have the same distribution of separations?

<details><summary>Answer</summary>

`⟨x²⟩₁ + ⟨x²⟩₃ − L²/2 = L²(1/6 − 5/(9π²)) = 0.110377 L²`, and `⟨1|x|3⟩ = 0` because both orbitals are even about the centre while `x − L/2` is odd. All three kinds give 0.110377, as the grid confirms. The distributions still differ, since the fermion density still vanishes on the diagonal: `P(|x₁ − x₂| < 0.1)` is 0.2000, 0.3692 and 0.0308. Only the second moment coincides.

</details>

**Exercise 12.8.** Derive `⟨x²⟩_n = L²(1/3 − 1/(2n²π²))` and `⟨1|x|2⟩ = −16L/(9π²)`.

<details><summary>Answer</summary>

With `L = 1`, `⟨x²⟩_n = ∫₀¹ x²(1 − cos 2nπx) dx = 1/3 − ∫₀¹ x² cos(kx) dx` with `k = 2nπ`. Two integrations by parts give `2 cos k/k² = 2/k²`, the sine terms vanishing at both ends, so `⟨x²⟩_n = 1/3 − 1/(2n²π²)`. For the off-diagonal element, one integration by parts gives `∫₀¹ x cos(kπx) dx = (cos kπ − 1)/(kπ)² = −2/(kπ)²` for odd `k`, so `⟨1|x|2⟩ = −2/π² + 2/(9π²) = −16/(9π²)`.

</details>

**Exercise 12.9.** Predict, then compute, the probability that both particles of the `n = 1, 2` pair are in the same half of the box. (Hint: you need `∫₀^{1/2} ψ₁ψ₂ dx`.)

<details><summary>Answer</summary>

Each `|ψ_n|²` puts ½ in each half, so the product gives `¼ + ¼ = ½`. For `ψ_±` the exchange density adds `±(∫₀^{1/2} ψ₁ψ₂ dx)²` to each half (the integral over the right half is minus that over the left). The integral is `∫₀^{1/2} [cos(πx) − cos(3πx)] dx = 4/(3π)`, whose square is 0.180127. So `P = ½ ± 0.360253`: 0.860253 for bosons, 0.139747 for fermions. The grid gives 0.860254 and 0.139746.

</details>

### 12.2.2 Overlap, Spin and Hund's Rule

The exchange term needs overlapping orbitals. For electrons the antisymmetry is shared between space and spin, which turns it into a spin-dependent energy.

#### Exchange Needs Overlap

The integrand of `⟨a|x|b⟩ = ∫ψ_a x ψ_b dx` vanishes wherever either orbital does. For an electron here and one on the Moon, `ψ_aψ_b = 0` everywhere and symmetrization changes no prediction. That is why we may describe an electron in an experiment without antisymmetrizing it against every other electron in the universe.

Overlap is necessary but not sufficient. Box orbitals with odd `n` are even about the centre, those with even `n` odd, and `x − L/2` is odd, so `⟨n|x|m⟩` vanishes unless `n + m` is odd. Then the product-to-sum calculation gives

    ⟨n|x|m⟩ = −8nmL / (π²(n² − m²)²).

**Example 12.9** (Exchange needs overlap: which pairs feel it). Quadrature against the closed form, with the exchange term:

```text
--- Example 12.9: Exchange needs overlap: which pairs feel it
  n  m   <n|x|m> quadrature   closed form   2|<n|x|m>|^2
  1  2   -0.180127            -0.180127     0.064891
  1  3   +0.000000            +0.000000     0.000000
  1  4   -0.014410            -0.014410     0.000415
  2  3   -0.194537            -0.194537     0.075689
  2  4   +0.000000            +0.000000     0.000000
  3  4   -0.198507            -0.198507     0.078810
```

`(1, 3)` and `(2, 4)` overlap everywhere yet have no exchange term, and `(1, 4)` has one about 150 times smaller than `(1, 2)`: the rapidly oscillating `ψ₄` nearly averages out against `xψ₁`.

#### Spin and Space Share the Antisymmetry

An electron's state has a spatial part and a spin part. When `H` does not involve spin, the two-electron state can be written `Ψ = ψ(x₁, x₂) χ(spin₁, spin₂)`, and the Pauli principle requires `Ψ` to be antisymmetric under the exchange of *everything*. So either the space part is symmetric and the spin part antisymmetric, or the reverse.

Two spins have the basis `|↑↑⟩, |↑↓⟩, |↓↑⟩, |↓↓⟩` (formalized in [§12.3](#123-entanglement)). By Exercise 12.3, three combinations are symmetric and one antisymmetric:

    triplet (symmetric):      |↑↑⟩,   (|↑↓⟩ + |↓↑⟩)/√2,   |↓↓⟩;
    singlet (antisymmetric):  (|↑↓⟩ − |↓↑⟩)/√2.

The names refer to the total spin `S = S₁ + S₂`. Adding angular momenta in general belongs to a second course, but two spins need one identity. Multiplying out the Pauli matrices of [§8.2.1](08-spin.md#821-products-commutators-and-anticommutators) shows that the exchange operator on the spins is

    SWAP = (1 + σ₁·σ₂)/2,      σ₁·σ₂ = σ_x ⊗ σ_x + σ_y ⊗ σ_y + σ_z ⊗ σ_z

(the Dirac identity). So `S₁·S₂ = σ₁·σ₂/4 = (2 SWAP − 1)/4`, which is `+¼` on symmetric and `−¾` on antisymmetric states, and

    S² = S₁² + S₂² + 2S₁·S₂ = 3/2 + 2S₁·S₂

is 2 on the triplet and 0 on the singlet. With `S² = s(s + 1)` ([§9.1.2](09-angular-momentum.md#912-ladder-operators-and-the-spectrum)), the triplet has `s = 1` and three values of `S_z`, and the singlet has `s = 0`, no net spin at all.

**Example 12.10** (Singlet and triplet). The program builds `S = S₁ ⊗ 1 + 1 ⊗ S₂` with `kron`, diagonalizes `S²` and evaluates four operators on the four states:

```text
--- Example 12.10: Singlet and triplet
  eigenvalues of S^2 = (S1 + S2)^2: 0, 2, 2, 2   (s(s+1): 0 once, 2 three times)
  |uu>                  : S^2 = 2, S_z = +1, SWAP = +1, S1.S2 = +0.25
  (|ud> + |du>)/sqrt2   : S^2 = 2, S_z = +0, SWAP = +1, S1.S2 = +0.25
  |dd>                  : S^2 = 2, S_z = -1, SWAP = +1, S1.S2 = +0.25
  singlet               : S^2 = 0, S_z = +0, SWAP = -1, S1.S2 = -0.75
```

The spectrum is 0 once and 2 three times, and `SWAP` and `S₁·S₂` take the values the Dirac identity predicts; the program also checks the identity as a matrix equation. For two electrons, then:

| spin state | spin symmetry | spatial part | density at `x₁ = x₂` |
|---|---|---|---|
| singlet, `s = 0` | antisymmetric | symmetric, `ψ_+` | enhanced |
| triplet, `s = 1` | symmetric | antisymmetric, `ψ_−` | zero |

In space, electrons in the triplet behave like the "fermions" of Example 12.7, and electrons in the singlet like the "bosons".

#### Hund's Rule and Ferromagnetism

Let the electrons repel through `W(x₁ − x₂)`, treated to first order ([§11.1.1](11-approximation-methods.md#1111-expanding-in-a-small-parameter)): the shift is `⟨W⟩`. The expansion that gave `⟨(x₁ − x₂)²⟩` gives

    ⟨W⟩_± = J ± K,      J = ∫∫ a₁² b₂² W dx₁dx₂,      K = ∫∫ a₁b₁ a₂b₂ W dx₁dx₂.

The **direct integral** `J` is the classical repulsion of the charge clouds `a²` and `b²`. The **exchange integral** `K` is the repulsion of the exchange density `ab` with itself and has no classical meaning. For the repulsions of physics, whose Fourier transforms are positive, `K > 0` (Exercise 12.12). The singlet, symmetric in space, has `J + K`; the triplet has `J − K`, lower by `2K`.

This is **Hund's first rule**: in a partly filled shell, the state of largest total spin lies lowest. The cause is not a magnetic interaction between the spins. Aligned spins force an antisymmetric spatial state, which keeps the electrons apart and lowers their Coulomb repulsion. The 1s2s triplet of helium (orthohelium) therefore lies below the 1s2s singlet (parahelium). Between neighbouring atoms in a crystal the same mechanism can favour parallel spins throughout, which is the origin of **ferromagnetism** in iron; the magnetic forces between the electrons' moments are far too weak to do it.

**Example 12.11** (Hund's rule in a box). Two electrons in the box orbitals `n = 1, 2` repel through `W = g e^{−(x₁ − x₂)²/(2w²)}`, `g = 1`, `w = 0.05 L`. The program computes `J` and `K` from the orbitals and, independently, `⟨W⟩` in the full grid states `ψ_±` and in the product, then shrinks `w` toward a contact interaction `g√(2π)w δ(x₁ − x₂)`:

```text
--- Example 12.11: Hund's rule in a box
  repulsion g exp(-(x1-x2)^2/(2w^2)), g = 1, w = 0.05
  direct J = 0.125319   exchange K = 0.117965
  singlet (symmetric space) 0.243285 = J + K;  triplet (antisymmetric space) 0.007354 = J - K
  distinguishable 0.125319 = J;  splitting E_S - E_T = 0.235931 = 2K
  contact limit, w -> 0:   w       J / (g sqrt(2 pi) w)   K / (g sqrt(2 pi) w)
                           0.05    0.9999                 0.9412
                           0.02    1.0000                 0.9902
                           0.01    1.0000                 0.9975
```

The two-dimensional averages equal `J + K`, `J − K` and `J`. `K` is almost as large as `J` because a short-range interaction samples the diagonal, where the exchange density equals the direct density. The triplet scarcely feels the repulsion (0.007 against 0.243), because its spatial state vanishes where the particles meet. As `w → 0` both `J` and `K` approach `g√(2π)w ∫ψ₁²ψ₂² dx = g√(2π)w`, and the triplet's energy goes to zero. For smooth densities `u` and `v` that vanish at the walls, expanding the Gaussian about the diagonal gives `∫∫ u(x₁)v(x₂)W ≈ g√(2π)w[∫uv − (w²/2)∫u′v′]`. For `J` the correction contains `∫(ψ₁²)′(ψ₂²)′ dx ∝ ∫ sin(2πx) sin(4πx) dx = 0`, so `J` converges very fast. For `K` it contains `∫((ψ₁ψ₂)′)² dx = 5π²`, so `K/(g√(2π)w) ≈ 1 − (5π²/2)w²`: 0.938 at `w = 0.05` and 0.990 at `w = 0.02`, close to the table.

#### Exercises

**Exercise 12.10.** Compute the three mean square separations for the orbitals `n = 1` and `n = 4`, by the closed forms and with `two_particle_box_state(1, 4, x, kind)`.

<details><summary>Answer</summary>

Distinguishable: `1/6 − 1/(2π²) − 1/(32π²) = 1/6 − 17/(32π²) = 0.112840 L²`. With `⟨1|x|4⟩ = −32L/(225π²) = −0.014410 L` the exchange term is `0.000415 L²`, so bosons give 0.112424 and fermions 0.113255. The grid reproduces all three.

</details>

**Exercise 12.11.** Show that `(|↑↓⟩ + |↓↑⟩)/√2` has `s = 1` by applying `S₋ = S₁₋ + S₂₋` to `|↑↑⟩`, with `S₋|↑⟩ = |↓⟩` and `S₋|↓⟩ = 0`.

<details><summary>Answer</summary>

`S₋|↑↑⟩ = |↓↑⟩ + |↑↓⟩`. The lowering operator stays within a multiplet ([§9.1.2](09-angular-momentum.md#912-ladder-operators-and-the-spectrum)), and `|↑↑⟩`, with `S_z = 1`, can only belong to `s = 1`. Normalizing gives the `S_z = 0` member; lowering again gives `2|↓↓⟩`, the `S_z = −1` member. The singlet is the remaining orthogonal state.

</details>

**Exercise 12.12.** (a) Why does the triplet get exactly zero from a contact interaction `g δ(x₁ − x₂)`, and what do the singlet and the product get? (b) Show that `K ≥ 0` whenever `W` has a non-negative Fourier transform.

<details><summary>Answer</summary>

(a) `⟨g δ(x₁ − x₂)⟩ = g∫|ψ(x, x)|² dx`, `g` times the diagonal integrals of Example 12.8: 0 for the antisymmetric spatial state, `2g` for the symmetric one and `g` for the product, so `J = K = g`. (b) With `f = ab`, `K = ∫∫ f(x₁) W(x₁ − x₂) f(x₂)` is a convolution, and in Fourier space `K = ∫|f̃(k)|² W̃(k) dk/2π ≥ 0` if `W̃ ≥ 0`. The Gaussian's transform is a Gaussian, and the three-dimensional Coulomb repulsion's is `4π/k²`, also positive.

</details>

## 12.3 Entanglement

The rest of the chapter turns to two *distinguishable* subsystems A and B, held by Alice and Bob: two spins flying apart, or two photons in separate fibres. The question is now how much of the pair's state belongs to either half. For most states the answer is: none of it. This sub chapter gives entanglement a test, a measure, and a description of each half.

### 12.3.1 Tensor Products

Two quantum systems together live in a space whose dimension is the *product* of theirs. This multiplication, where classical physics adds, is the source of entanglement.

#### Composite Systems

If A has an orthonormal basis `|i⟩` (`i = 1, …, d_A`) and B has `|j⟩` (`j = 1, …, d_B`), the pair has the basis of products `|i⟩|j⟩` (also `|i⟩ ⊗ |j⟩` or `|ij⟩`) and lives in the **tensor product** `H_A ⊗ H_B`, of dimension `d_A d_B`. A general state is

    |ψ⟩ = Σ_ij c_ij |i⟩|j⟩,      Σ_ij |c_ij|² = 1.

The two-particle wave function of [§12.1](#121-identical-particles) is the same thing with continuous labels: `ψ(x₁, x₂)` is the coefficient of `|x₁⟩|x₂⟩`. Operators act factor by factor, `(A ⊗ B)(|α⟩|β⟩) = (A|α⟩)(B|β⟩)`, and an operator on A alone is `A ⊗ 1`. In components the tensor product is the Kronecker product of the core function `kron`. For two qubits the module orders the basis `|00⟩, |01⟩, |10⟩, |11⟩`, with `|0⟩ = |↑⟩` and `|1⟩ = |↓⟩`, so `c_ij` sits at position `i·d_B + j`; reshaped into a `d_A × d_B` array, the state vector *is* the coefficient matrix `c`.

Compare classical physics: ten classical spins are ten directions, twenty angles, but ten quantum spins need `2¹⁰ = 1024` complex amplitudes, one for every pattern of ups and downs. That exponential growth is why many-particle quantum systems are hard to simulate classically.

**Example 12.12** (Building two-qubit states with kron). The program builds `|0⟩|+⟩`, with `|+⟩ = (|0⟩ + |1⟩)/√2`, applies `σ_x ⊗ σ_z` and compares with `(σ_x|0⟩)(σ_z|+⟩) = |1⟩|−⟩`. It then counts the real parameters of a general and a product state of `n` qubits:

```text
--- Example 12.12: Building two-qubit states with kron
  |0>|+> = [0.707107, 0.707107, 0.0, 0.0]   (basis |00>, |01>, |10>, |11>)
  (sigma_x (x) sigma_z)|0>|+> = [0.0, 0.0, 0.707107, -0.707107] = (sigma_x|0>)(sigma_z|+>)
  qubits n   amplitudes 2^n   real parameters: general 2^(n+1) - 2, product 2n
   1        2                2                   2
   2        4                6                   4
  10        1024             2046                20
  20        1048576          2097150             40
```

The operator acts on each factor separately. In the table, `2ⁿ` complex amplitudes are `2^{n+1}` real numbers, less one for normalization and one for the unobservable overall phase, while a product needs two Bloch angles per qubit. At 20 qubits the ratio is 2,097,150 to 40.

#### Product States and Entangled States

A **product state** `|α⟩|β⟩` has `c_ij = α_i β_j`, so `c = αβᵀ` has **rank 1**, and every rank-1 matrix is such an outer product. Hence

> `|ψ⟩` is a product state exactly when its coefficient matrix has rank 1.

A state that is not a product is **entangled**. For two qubits the test is one number: `|ψ⟩` is a product when `det c = c₀₀c₁₁ − c₀₁c₁₀ = 0`. Entanglement is a property of the *state*, not of a force acting now: a pair entangled long ago stays entangled kilometres apart. Nor can it be judged by eye.

**Example 12.13** (Product or entangled? The rank test). The rank and determinant of the coefficient matrix for five states, with the product `s₁s₂` of the singular values introduced in [§12.3.2](#1232-the-schmidt-decomposition):

```text
--- Example 12.13: Product or entangled? The rank test
  state                          rank of c   |det c|    s_1 s_2
  |0>|+>                         1           0.000000   0.000000
  (|00>+|01>+|10>+|11>)/2        1           0.000000   0.000000
  (|00>+|01>+|10>-|11>)/2        2           0.500000   0.500000
  cos(pi/8)|00>+sin(pi/8)|11>    2           0.353553   0.353553
  singlet                        2           0.500000   0.500000
```

`(|00⟩ + |01⟩ + |10⟩ + |11⟩)/2` looks like four terms, but `c = [[1, 1], [1, 1]]/2` has rank 1: it is `|+⟩|+⟩` in disguise. Flipping the sign of `|11⟩` gives `det c = −½`, as entangled as the singlet. The last column equals `|det c|`, which turns the yes-or-no test into a graded one, from 0 for products to ½ for the most entangled two-qubit states.

#### Exercises

**Exercise 12.13.** Factor `(|00⟩ + |01⟩ + |10⟩ + |11⟩)/2`. Show that `(|00⟩ + |01⟩ + |10⟩ − |11⟩)/2` is entangled and find its Schmidt coefficients with `schmidt_decomposition`.

<details><summary>Answer</summary>

`(|0⟩ + |1⟩)(|0⟩ + |1⟩)/2 = |+⟩|+⟩`. The second state has `det c = −½ ≠ 0`, Schmidt coefficients `(0.707107, 0.707107)` and entropy 1 bit, the maximum for two qubits. It is `(|0⟩|+⟩ + |1⟩|−⟩)/√2`.

</details>

**Exercise 12.14.** Show that a pure state of `n` qubits has `2^{n+1} − 2` real parameters and a product state `2n`. For which `n` are they equal?

<details><summary>Answer</summary>

`2ⁿ` complex amplitudes are `2^{n+1}` real numbers, less normalization and overall phase. A product is `n` points on the Bloch sphere, two angles each. The counts agree only for `n = 1`; from `n = 2` (6 against 4) the products are a thin subset, and almost every state is entangled.

</details>

### 12.3.2 The Schmidt Decomposition

The singular value decomposition brings any two-part state to a standard form with a single sum, whose coefficients measure the entanglement.

#### From the SVD to the Schmidt Form

Every complex `d_A × d_B` matrix has a **singular value decomposition** (SVD) `c = U S V†`, with `U`, `V` unitary and `S` diagonal with **singular values** `s₁ ≥ s₂ ≥ ⋯ ≥ 0`. Substituting `c_ij = Σ_k U_ik s_k V*_jk` and collecting the sums,

    |ψ⟩ = Σ_k s_k (Σ_i U_ik|i⟩)(Σ_j V*_jk|j⟩) = Σ_k s_k |a_k⟩|b_k⟩.

This is the **Schmidt decomposition**. The `|a_k⟩` (columns of `U`) are orthonormal in A, the `|b_k⟩` (conjugated columns of `V`) orthonormal in B, and `Σ s_k² = Σ|c_ij|² = 1` because unitaries preserve sums of squares. The number of nonzero `s_k`, the *Schmidt rank*, is the rank of `c`, at most `min(d_A, d_B)`.

A double sum has become a single sum of matched pairs: "if A is in `|a_k⟩`, then B is in `|b_k⟩`", with probability `s_k²`. The SVD finds the bases in which the correlations are one-to-one, as the principal axes of an ellipse are the coordinates without a cross term. The module does exactly this; `vh` is `V†`, so the columns of `vh.T` are the `|b_k⟩`:

```python
def schmidt_decomposition(psi, dims):
    u, s, vh = np.linalg.svd(np.asarray(psi).reshape(dims))
    return s, u, vh.T
```

**Example 12.14** (Schmidt coefficients from the SVD). Three states, with `Σs²` and a rebuild from `Σ_k s_k |a_k⟩ ⊗ |b_k⟩`:

```text
--- Example 12.14: Schmidt coefficients from the SVD
entanglement of two-qubit states:
  product |0>|+>                : Schmidt s = 1.000000, 0.000000;  sum s^2 = 1.000000;  reconstruction error < 1e-15
  cos(pi/8)|00> + sin(pi/8)|11> : Schmidt s = 0.923880, 0.382683;  sum s^2 = 1.000000;  reconstruction error < 1e-15
  singlet                       : Schmidt s = 0.707107, 0.707107;  sum s^2 = 1.000000;  reconstruction error < 1e-15
```

The product has a single coefficient. `cos(π/8)|00⟩ + sin(π/8)|11⟩` is already in Schmidt form, with coefficients `cos(π/8) = 0.923880` and `sin(π/8) = 0.382683`. The singlet has two equal coefficients `1/√2`.

#### Entanglement Entropy

The `p_k = s_k²` form a probability distribution, and its Shannon entropy in bits,

    S = −Σ_k s_k² log₂ s_k²,

is the **entanglement entropy**: 0 for one term (a product), at most `log₂ min(d_A, d_B)`, which is 1 bit for two qubits, reached at `s₁ = s₂ = 1/√2`. One bit of entanglement, as in the singlet, is called an *ebit*. The entropy is the uncertainty about A when the whole pair is known exactly. Classically, complete knowledge of a whole includes complete knowledge of its parts. As Schrödinger observed, in quantum mechanics it does not: the singlet is a pure, completely specified state, and each half is as uncertain as a fair coin.

For `cos t|00⟩ + sin t|11⟩` the coefficients are `|cos t|`, `|sin t|`, so `S(t) = H₂(cos²t)`, the binary entropy `H₂(p) = −p log₂ p − (1 − p) log₂(1 − p)`, rising from 0 at `t = 0` to 1 bit at `t = π/4`.

**Example 12.15** (Entanglement entropy and purity along a family). `entanglement_entropy` against `H₂(cos²t)`, with the purity `Tr ρ_A²` of [§12.3.3](#1233-density-matrices-and-the-partial-trace) against its closed form `cos⁴t + sin⁴t = 1 − ½ sin²2t`:

```text
--- Example 12.15: Entanglement entropy and purity along a family
  t/pi     s_1       s_2       S (bits)   H2(cos^2 t)   Tr rho_A^2   1 - sin^2(2t)/2
  0.0000   1.000000  0.000000  0.000000   0.000000      1.000000     1.000000
  0.0625   0.980785  0.195090  0.233327   0.233327      0.926777     0.926777
  0.1250   0.923880  0.382683  0.600876   0.600876      0.750000     0.750000
  0.1875   0.831470  0.555570  0.891619   0.891619      0.573223     0.573223
  0.2500   0.707107  0.707107  1.000000   1.000000      0.500000     0.500000
```

At `t = π/8` the entropy is already 0.600876 bits, although the larger coefficient carries 85% of the weight: `−p log₂ p` rises steeply near `p = 0`. The purity falls from 1 to ½ along the same path; entropy and purity are two measures of one spread.

#### The Singlet Has No Preferred Axis

The singlet has total spin zero, and a state with no angular momentum looks the same in every direction. Rotate both spins by `U = e^{−iϑ n̂·σ/2}` ([§8.4.2](08-spin.md#842-rotations-of-spinors)). The coefficient matrix becomes `U c Uᵀ`, and for the antisymmetric singlet matrix `c = [[0, 1], [−1, 0]]/√2`, `U c Uᵀ = det(U) c = c`, since a rotation has `det U = 1`. So `(U ⊗ U)|singlet⟩ = |singlet⟩`: up to a phase, the singlet is `(|+n̂, −n̂⟩ − |−n̂, +n̂⟩)/√2` in the basis of *any* axis `n̂`. Whatever axis Alice and Bob share, they find opposite results.

**Example 12.16** (The singlet looks the same along every axis). Three seeded random rotations applied to both spins, and the singlet rewritten in the `x` basis:

```text
--- Example 12.16: The singlet looks the same along every axis
  random rotation U = exp(-i theta n.sigma/2) on both spins:  <singlet|U (x) U|singlet>
  axis (+0.353, -0.878, -0.323), angle 3.6917: overlap +1.000000 +0.000000i
  axis (-0.847, -0.524, +0.091), angle 6.0296: overlap +1.000000 +0.000000i
  axis (-0.519, -0.207, +0.829), angle 5.1628: overlap +1.000000 +0.000000i
  singlet in the x basis |+x>, |-x>: coefficients [0.0, -0.707107, 0.707107, 0.0]
```

Every overlap is exactly 1. In the `x` basis the singlet has the same form with an overall sign `−1`, the determinant of the basis change from `z` to `x`, which is a reflection; an overall sign is unobservable.

#### Exercises

**Exercise 12.15.** Find the entanglement entropy of `cos t|00⟩ + sin t|11⟩` as a function of `t`, and evaluate it at `t = π/8`, `π/6` and `π/4`.

<details><summary>Answer</summary>

`S = H₂(cos²t) = −cos²t log₂cos²t − sin²t log₂sin²t`: 0.600876 bits at `π/8`, `H₂(¾) = 0.811278` bits at `π/6`, and 1 bit at `π/4`.

</details>

**Exercise 12.16.** A qubit A is entangled with a three-level system B. What is the largest possible entanglement entropy? Check with a random state.

<details><summary>Answer</summary>

The Schmidt rank is at most `min(2, 3) = 2`, so `S ≤ 1` bit. The program's seeded random 2 × 3 state has two Schmidt coefficients and `S = 0.533623` bits.

</details>

**Exercise 12.17.** Find the Schmidt coefficients of `cos t|00⟩ + sin t|11⟩` without the SVD, and show that the purity `Σ s_k⁴` is `1 − ½ sin²2t`. Evaluate it at `t = π/8`.

<details><summary>Answer</summary>

The state is already a sum of products with orthonormal partners on each side, so `s = |cos t|, |sin t|`. Then `cos⁴t + sin⁴t = (cos²t + sin²t)² − 2cos²t sin²t = 1 − ½ sin²2t`, which is 0.75 at `t = π/8`.

</details>

### 12.3.3 Density Matrices and the Partial Trace

The state of one half of an entangled pair is not a vector but a density matrix.

#### The Reduced Density Matrix

Alice can measure only observables `O_A ⊗ 1`, and in `|ψ⟩ = Σ c_ij|i⟩|j⟩`

    ⟨ψ|O_A ⊗ 1|ψ⟩ = Σ_{i,i′,j} c*_{i′j} ⟨i′|O_A|i⟩ c_ij = Tr(ρ_A O_A),      (ρ_A)_{ii′} = Σ_j c_ij c*_{i′j},

so `ρ_A = c c†`. This **reduced density matrix** gives every statistic Alice can measure. It is obtained from `ρ = |ψ⟩⟨ψ|` by summing over B's index, the **partial trace** `ρ_A = Tr_B ρ`. The core function reshapes `ρ` into one index pair per subsystem and traces out the unwanted ones:

```python
def partial_trace(rho, dims, keep):
    dims = list(dims)
    n = len(dims)
    rho = np.asarray(rho).reshape(dims + dims)
    keep = sorted(keep)
    trace_out = [i for i in range(n) if i not in keep]
    for count, i in enumerate(sorted(trace_out, reverse=True)):
        m = n - count  # current number of subsystems
        rho = np.trace(rho, axis1=i, axis2=i + m)
    d = int(np.prod([dims[i] for i in keep]))
    return rho.reshape(d, d)
```

A density matrix is Hermitian, positive and of trace 1. With the SVD, `ρ_A = U SS† U†`: its eigenvectors are the `|a_k⟩` and its eigenvalues the `s_k²`. The **purity** `Tr ρ_A² = Σ s_k⁴` is 1 for a product, where `ρ_A` is a projector, and smaller otherwise. For the singlet `ρ_A = 𝟙/2`, the **maximally mixed** state, with purity ½.

**Example 12.17** (Reduced density matrices by the partial trace). For the states of Example 12.14 the program computes `ρ_A`, its eigenvalues against the `s_k²`, and the Bloch vector `Tr(ρ_A σ)` against `⟨ψ|σ ⊗ 1|ψ⟩` on the full state:

```text
--- Example 12.17: Reduced density matrices by the partial trace
  product |0>|+>                : rho_A = [[1.000000, 0.000000], [0.000000, 0.000000]]  eigenvalues 1.000000, 0.000000  Bloch r = (0.0000, 0.0000, 1.0000)
  cos(pi/8)|00> + sin(pi/8)|11> : rho_A = [[0.853553, 0.000000], [0.000000, 0.146447]]  eigenvalues 0.853553, 0.146447  Bloch r = (0.0000, 0.0000, 0.7071)
  singlet                       : rho_A = [[0.500000, 0.000000], [0.000000, 0.500000]]  eigenvalues 0.500000, 0.500000  Bloch r = (0.0000, 0.0000, 0.0000)
```

The eigenvalues are the squared Schmidt coefficients. Geometrically, the product's half sits on the Bloch sphere at the north pole, the partially entangled half inside at height `cos²(π/8) − sin²(π/8) = cos(π/4) = 0.7071`, and the singlet's half at the centre.

#### Mixed Is Not the Same as Superposed

[§8.3.2](08-spin.md#832-measuring-along-an-arbitrary-axis) wrote every spin state as `ρ = (1 + r·σ)/2` with `|r| ≤ 1`: pure states on the surface, mixed states inside. Picture the Bloch sphere as a globe. A pure state is a city on the surface, with a direction from the centre; a mixed state is underground; half a singlet is at the Earth's centre, with no direction at all.

"Up or down with probability ½" can mean two different things, as Example 8.17 found for an atomic beam. The superposition `|+x⟩ = (|↑⟩ + |↓⟩)/√2` is a pure state pointing along `+x`; the mixture `𝟙/2` points nowhere. Along `z` they agree. Along `x` the superposition gives `+1` every time, the mixture half the time. A mixture can also be made in many ways: a coin deciding between `|↑⟩` and `|↓⟩` gives `𝟙/2`, and so does a coin deciding between `|+x⟩` and `|−x⟩`. Since every statistic follows from `ρ`, *no measurement whatever* can tell these preparations apart. [§12.4.3](#1243-no-signaling) rests on that fact.

**Example 12.18** (Mixed is not the same as superposed). `𝟙/2` against `|+⟩⟨+|`, and the two 50/50 mixtures:

```text
--- Example 12.18: Mixed is not the same as superposed
  1/2 (half of a singlet)  : Bloch vector (0.0000, 0.0000, 0.0000), purity 0.5000, P(+x) = 0.5000, P(+z) = 0.5000
  |+><+| (superposition)   : Bloch vector (1.0000, 0.0000, 0.0000), purity 1.0000, P(+x) = 1.0000, P(+z) = 0.5000
  50/50 of |0>,|1> vs 50/50 of |+x>,|-x>: max |difference| < 1e-15
```

Half a singlet is therefore not "really up or down, we just do not know which": the same `ρ_A = 𝟙/2` would equally be "really `+x` or `−x`", and the pair as a whole has nothing unknown about it. The mixedness of each half is the shadow, on one side, of correlations that belong to the pair.

#### Exercises

**Exercise 12.18.** Show that `ρ_A = c c†` has eigenvalues `s_k²` and purity `Σ s_k⁴`, and that `ρ_B = cᵀc*` has the same nonzero eigenvalues.

<details><summary>Answer</summary>

`c c† = U(SS†)U†` is a unitary similarity of `diag(s_k²)`, so the eigenvalues are `s_k²` and `Tr ρ_A² = Σ s_k⁴`. Tracing over A gives `(ρ_B)_{jj′} = Σ_i c_ij c*_{ij′}`, the matrix `cᵀc* = (c†c)*`; `c†c = V(S†S)V†` has the same nonzero eigenvalues, and conjugation leaves real eigenvalues unchanged. Both halves of a pure state are equally mixed.

</details>

**Exercise 12.19.** One source emits `|00⟩` or `|11⟩` at random; another emits `(|00⟩ + |11⟩)/√2`. Show that both give `ρ_A = 𝟙/2` and `⟨σ_z ⊗ σ_z⟩ = 1`. Which measurement tells them apart?

<details><summary>Answer</summary>

Both give equal `z` results every time and `ρ_A = ρ_B = 𝟙/2`. Along `x` the entangled state, which is also `(|++⟩ + |−−⟩)/√2`, has `⟨σ_x ⊗ σ_x⟩ = +1`, while the classical mixture has 0. Classical correlation lives in one basis; the entangled state is correlated perfectly along `x` and `z` and anticorrelated along `y`, so every axis of Alice's has a perfectly correlated partner axis for Bob, which is what the Bell test of [§12.4](#124-epr-bell-and-no-signaling) exploits.

</details>

## 12.4 EPR, Bell and No Signaling

Each half of a singlet is maximally mixed, yet the halves are perfectly anticorrelated along every axis. Einstein, Podolsky and Rosen took this as proof that quantum mechanics is incomplete. Bell showed that their alternative, outcomes fixed in advance by local instructions, makes a prediction quantum mechanics violates, and experiment has sided with quantum mechanics. None of it, as the last section shows, can carry a message.

### 12.4.1 Perfect Anticorrelation and the EPR Argument

What does the singlet predict for analyzers along different axes, and how far can predetermined answers reproduce it?

#### The Singlet's Correlation Function

Alice measures along the unit vector `a`, Bob along `b`, each recording `±1`, the eigenvalues of `a·σ` and `b·σ`. Their **correlation** is the average product of the results,

    E(a, b) = ⟨(a·σ) ⊗ (b·σ)⟩,

`+1` if they always agree, `−1` if they always disagree, 0 if unrelated. Take `a = ẑ` and `b = cos θ ẑ + sin θ x̂`. Then `(a·σ) ⊗ (b·σ) = cos θ σ_z ⊗ σ_z + sin θ σ_z ⊗ σ_x`. On the singlet, `σ_z ⊗ σ_z` gives `−1` on both `|↑↓⟩` and `|↓↑⟩`, while `σ_z ⊗ σ_x` turns it into `(|↑↑⟩ + |↓↓⟩)/√2`, which is orthogonal to it. Hence

    E(a, b) = −cos θ = −a·b,

the last form for any axes by the rotational invariance of [§12.3.2](#1232-the-schmidt-decomposition) (Exercise 12.20). Each marginal is ½, and the joint probabilities are `P(same) = sin²(θ/2)` and `P(opposite) = cos²(θ/2)`, whose difference is `E`. The module's version, for analyzers in the `x–z` plane, is two lines:

```python
def spin_correlation(state, theta_a, theta_b):
    op = kron(spin_observable(theta_a), spin_observable(theta_b))
    return expectation(op, state).real
```

**Example 12.19** (Singlet correlations and joint probabilities). `spin_correlation` at five angles, and the joint probabilities computed independently from the projectors `P_± = (1 ± n̂·σ)/2`:

```text
--- Example 12.19: Singlet correlations and joint probabilities
  theta/deg   E = spin_correlation   -cos(theta)   P(same)   P(opposite)   P(same) - P(opp)
      0       -1.000000              -1.000000     0.000000  1.000000      -1.000000
     60       -0.500000              -0.500000     0.250000  0.750000      -0.500000
     90       +0.000000              +0.000000     0.500000  0.500000      +0.000000
    120       +0.500000              +0.500000     0.750000  0.250000      +0.500000
    180       +1.000000              +1.000000     1.000000  0.000000      +1.000000
```

The correlation depends only on the angle between the analyzers: the singlet's rotational invariance, read off from experiment.

#### Gloves in Boxes

Perfect anticorrelation alone is not mysterious. Ship the left glove of a pair to Alice and the right to Bob in closed boxes. When Alice finds a left glove she knows at once that Bob's is right, yet nothing travelled between the boxes: the handedness was fixed at packing. Bell made the same point with his colleague Bertlmann's odd socks.

Einstein, Podolsky and Rosen (1935) argued that the singlet must be like the gloves. Alice can choose any axis and then predict with certainty Bob's result along it, without disturbing his distant particle. A quantity predictable with certainty without disturbance was, for them, an "element of reality", so Bob's particle must carry a definite answer for every axis, fixed at the source. The quantum state assigns no such answers, so quantum mechanics would be incomplete, awaiting **hidden variables**.

The glove picture can be made quantitative. Let each pair carry a random unit vector `λ`, uniform on the sphere, with outcomes

    A = sign(a·λ),      B = −sign(b·λ).

Along a common axis the results are always opposite. For analyzers at angle `θ` the results agree when `λ` lies between the great circles perpendicular to `a` and `b`: two lunes of angle `θ`, a fraction `θ/π` of the sphere. So

    E_local(θ) = −1 + 2θ/π,      0 ≤ θ ≤ π.

**Example 12.20** (The glove picture: hidden directions on a sphere). 400,000 seeded random directions, averaged at five angles:

```text
--- Example 12.20: The glove picture: hidden directions on a sphere
  theta/deg   local model (N = 400000)   -1 + 2 theta/pi   quantum -cos(theta)
      0       -1.000                    -1.000            -1.000
     45       -0.499                    -0.500            -0.707
     90       -0.000                    +0.000            +0.000
    135       +0.500                    +0.500            +0.707
    180       +1.000                    +1.000            +1.000
```

The sample follows the straight line within its sampling error of about 0.002. It matches quantum mechanics at 0°, 90° and 180° and falls short in between: at 45° it gives `−0.500` where the singlet gives `−0.707`. Could a cleverer model reproduce the cosine? Bell's theorem says no.

#### Exercises

**Exercise 12.20.** Show that `E(a, b) = −a·b` for the singlet, using only its rotational invariance and the value of `σ₁·σ₂` on it.

<details><summary>Answer</summary>

`E = Σ_ij a_i b_j T_ij` with `T_ij = ⟨σ_i ⊗ σ_j⟩`. Invariance under every `U ⊗ U` makes `T = RTRᵀ` for every rotation `R`, so `T_ij = c δ_ij`. Its trace is `⟨σ₁·σ₂⟩ = 4⟨S₁·S₂⟩ = 2⟨S² − S₁² − S₂²⟩ = 2(0 − ¾ − ¾) = −3`, so `c = −1` and `E = −a·b`.

</details>

**Exercise 12.21.** For the singlet with analyzers 60° apart, find `P(+, +)` and check it with the projectors.

<details><summary>Answer</summary>

`P(same) = sin²30° = ¼`, split equally between `++` and `−−`, so `P(+, +) = ⅛ = 0.125`. The program's `⟨P_+(0) ⊗ P_+(60°)⟩` on the singlet is 0.125000.

</details>

### 12.4.2 Bell's Theorem and the CHSH Inequality

Bell (1964) found a combination of correlations that every local hidden-variable model keeps bounded and quantum mechanics exceeds. Experiments, and the module, use the form of Clauser, Horne, Shimony and Holt (1969), CHSH.

#### Local Hidden Variables and the Bound |S| ≤ 2

Let each pair carry a hidden variable `λ` of any kind, with density `ρ(λ)`. **Locality**: Alice's result `A(a, λ) = ±1` depends on her own setting and `λ` only, and Bob's `B(b, λ)` likewise. **Measurement independence**: `ρ(λ)` does not depend on the settings, which are chosen freely after the pair has left. Then `E(a, b) = ∫ρ(λ) A(a, λ) B(b, λ) dλ`. Alice chooses between `a` and `a′`, Bob between `b` and `b′`, and

    S = E(a, b) − E(a, b′) + E(a′, b) + E(a′, b′).

For fixed `λ`, abbreviating `A = A(a, λ)` and so on, the integrand is

    AB − AB′ + A′B + A′B′ = A(B − B′) + A′(B + B′).

If `B = B′`, the first bracket is 0 and the second `±2`; if `B = −B′`, the reverse. So the integrand is `±2` for every `λ`, and its average obeys the **CHSH inequality**

    |S| ≤ 2.

The proof uses nothing about spins or about the nature of `λ`. Random outcomes do not help: the coin flips can be included in `λ`. So every local model is a mixture of the `2⁴ = 16` **deterministic local strategies** `(A, A′, B, B′)`, which the module lists:

```python
def chsh_local_strategies():
    from itertools import product
    return [((p, q, r, s), p * r - p * s + q * r + q * s)
            for p, q, r, s in product((1, -1), repeat=4)]
```

**Example 12.21** (Sixteen local strategies and their mixtures). The strategies, the bracket argument checked on each, and 20,000 seeded random mixtures:

```text
--- Example 12.21: Sixteen local strategies and their mixtures
  (A, A', B, B')  ->  S = AB - AB' + A'B + A'B'
  (1, 1, 1, 1)  ->  S = +2
  (1, 1, 1, -1)  ->  S = +2
  (1, 1, -1, 1)  ->  S = -2
  (1, 1, -1, -1)  ->  S = -2
  ... all 16 strategies: values taken [-2, 2], +2 for 8, -2 for 8
  20000 random mixtures of strategies: max |S| = 2.0000
```

Every strategy gives `±2`, eight of each, and no mixture leaves `[−2, 2]`. As a game: Alice and Bob, separated, each receive one of two questions at random and answer `±1`. They win if their answers are equal, except for the pair `(a, b′)`, which needs different answers. Each round is won with probability `(1 ± E)/2`, so the average is `½ + S/8`, and no prearranged strategy wins more than `¾` of the rounds.

#### The Quantum Violation

For the singlet with `a = 0`, `a′ = π/2`, `b = π/4`, `b′ = 3π/4` in the `x–z` plane, three pairs are 45° apart and `(a, b′)` is 135° apart:

    S = −cos 45° + cos 135° − cos 45° − cos 45° = −4 cos(π/4) = −2√2.

`|S| = 2.828` exceeds the local bound by 41%: no local model, with any hidden variables whatever, reproduces the singlet.

Why does the cosine win? Read the bound as a triangle inequality. Let `M = (1 + E)/2` be the probability of equal results, a "mismatch" against perfect anticorrelation. `S ≥ −2` is equivalent to

    M(a, b′) ≤ M(a, b) + M(a′, b) + M(a′, b′):

if the three links of the chain `a, b, a′, b′` were all anticorrelated, `A = −B = A′ = −B′`, the ends would differ, so an equal pair of ends needs a mismatch somewhere along the chain. In a local model mismatches add at most like lengths along a path. The singlet's `M = sin²(θ/2) ≈ θ²/4` grows quadratically, so three short links cost far less than one long one. The glove model's `M = θ/π` is exactly additive and just reaches the bound.

**Example 12.22** (The quantum violation). `S` at the optimal angles; along the family `a = 0`, `b = φ`, `a′ = 2φ`, `b′ = 3φ`, against `S(φ) = cos 3φ − 3 cos φ`; the chain of mismatches; and the game:

```text
--- Example 12.22: The quantum violation
CHSH, singlet, a = 0, a' = pi/2, b = pi/4, b' = 3pi/4: S = -2.828427   |S| = 2 sqrt 2 = 2.828427
  family a = 0, b = phi, a' = 2 phi, b' = 3 phi:
  phi/pi    S = chsh_value   cos 3phi - 3 cos phi
  0.000     -2.000000        -2.000000
  0.125     -2.388955        -2.388955
  0.250     -2.828427        -2.828427
  0.375     -2.071930        -2.071930
  0.500     +0.000000        +0.000000
  P(equal results): three 45-degree links 0.146447 each, sum 0.439340;  135-degree ends 0.853553
  S = 2 (M_ab - M_ab' + M_a'b + M_a'b') - 2 = -2.828427;  linear model: 3 x 1/4 = 0.75 vs 3/4
  CHSH game, win probability 1/2 + |S|/8: local 0.750000, quantum 0.853553   cos^2(pi/8) = 0.853553
```

Along the family `|S|` rises from 2 (all axes equal) to `2√2` at `φ = π/4` and falls to 0 at `π/2`. The three links have mismatch 0.439340 in all, the ends 0.853553: the triangle inequality fails twofold. The singlet wins the game `cos²(π/8) = 85.4%` of the time against the local 75%, once Bob flips the sign of his answers to make `S` positive.

#### Tsirelson's Bound and the Experiments

Tsirelson (1980) proved that nothing beats `2√2`. Take observables with eigenvalues `±1`, so `A² = A′² = B² = B′² = 1`, and form the **CHSH operator** `𝓑 = A ⊗ (B − B′) + A′ ⊗ (B + B′)`. Squaring, the terms `BB′ + B′B` cancel between the two squares, and

    𝓑² = 4 · 1 + [A, A′] ⊗ [B, B′].

Each commutator has norm at most 2, so `𝓑²` has no eigenvalue above 8 and `|S| = |⟨𝓑⟩| ≤ 2√2`. The identity shows where the excess comes from: if Alice's or Bob's two observables commuted, `𝓑² = 4` and `|S| ≤ 2`. The violation needs incompatible observables ([§3.3.1](03-uncertainty.md#331-commutators)) on *both* sides, together with entanglement.

Weaker entanglement gives a weaker violation. For `cos t|00⟩ + sin t|11⟩`, `⟨σ_z ⊗ σ_z⟩ = 1`, `⟨σ_x ⊗ σ_x⟩ = sin 2t` and the mixed `x–z` terms vanish, so in the `x–z` plane `E(a, b) = â·T b̂` with `T = diag(sin 2t, 1)` in `(x, z)`. Then `S = â·T(b̂ − b̂′) + â′·T(b̂ + b̂′)`. Alice's best `â`, `â′` align with these vectors, giving `|T(b̂ − b̂′)| + |T(b̂ + b̂′)|`. With `b̂ ± b̂′` perpendicular, of lengths `2 sin β` and `2 cos β`, the maximum over `β` is `2√(|Tu|² + |Tv|²)` for orthonormal `u`, `v`, that is

    max |S| = 2√(1 + sin²2t),

above 2 for every entangled member, and `2√2` only at `sin 2t = 1`.

**Example 12.23** (Tsirelson's bound and a weaker violation). BFGS maximization of `|S|` (`scipy.optimize`) from 20 seeded starts for the singlet, the spectrum of `𝓑` and the identity for `𝓑²`, and the optimum for the family:

```text
--- Example 12.23: Tsirelson's bound and a weaker violation
  singlet: max |S| over all x-z angles (20 seeded BFGS starts): 2.828427   2 sqrt 2 = 2.828427
  CHSH operator at the optimal angles: eigenvalues -2.828427, +0.000000, +0.000000, +2.828427
  B^2 = 4 + [A, A'] (x) [B, B']: max deviation < 1e-14;  largest eigenvalue of B^2 = 8.000000 = 8
  cos t|00> + sin t|11>:  t/pi   max |S| (BFGS)   2 sqrt(1 + sin^2 2t)
                          0.0000   2.000000         2.000000
                          0.0625   2.141445         2.141445
                          0.1250   2.449490         2.449490
                          0.2500   2.828427         2.828427
```

No start beats `2√2`; `𝓑` has eigenvalues `±2√2` and two zeros, and the singlet is the eigenvector of `−2√2`. The family follows `2√(1 + sin²2t)`: 2.141 at `t = π/16`, 2.449 at `π/8`.

Aspect, Dalibard and Roger (1982) switched the analyzer settings for entangled photon pairs while the photons were in flight (periodically, a weakness later removed), so that no light-speed signal could inform one side of the other's setting, and found a clear violation. Two loopholes remained: the *locality loophole*, closed by fast setting choices at large separation, and the *detection loophole*, in which a local model exploits undetected pairs, closed by detecting nearly every pair. Hensen et al. (2015) closed both at once, with electron spins in diamond 1.3 km apart, and two photonic experiments did so the same year. Local hidden variables of the kind EPR hoped for are ruled out.

#### Exercises

**Exercise 12.22.** Bell's own local model: `λ` uniform on a circle, `A = sign cos(a − λ)` and `B = −sign cos(b − λ)`. Compute `E(θ)` and `S` at the CHSH angles.

<details><summary>Answer</summary>

`sign cos(a − λ)` is `+1` on a half-circle centred at `a`. The half-circles for `a` and `b` differ on arcs of total length `2θ`, a fraction `θ/π`, where `A = B`. So `E(θ) = −1 + 2θ/π` for `0 ≤ θ ≤ π`, linear where quantum mechanics has `−cos θ`: `−0.5` at `π/4` against `−0.707`. At the CHSH angles `S = −½ − ½ − ½ − ½ = −2`: the model reaches the local bound exactly and cannot pass it. The program's quadrature over 7200 points of the circle gives `S = −2.0000`.

</details>

**Exercise 12.23.** For `cos(π/8)|00⟩ + sin(π/8)|11⟩`, find the largest `|S|` along the family `a = 0`, `b = φ`, `a′ = 2φ`, `b′ = 3φ`, and compare with the best over all angles.

<details><summary>Answer</summary>

A scan in `φ` refined by a bounded minimizer gives `|S| = 2.4300` at `φ = 0.2729π`, below the optimum `2√(3/2) = 2.4495`: the optimal analyzers for a less entangled state are not equally spaced.

</details>

**Exercise 12.24.** The proof of `|S| ≤ 2` used locality and measurement independence. Show by a model that `|S| = 4` becomes possible when locality is dropped. What about measurement independence?

<details><summary>Answer</summary>

Let `A = +1` always and let Bob answer `−1` if Alice measured `a` and he `b′`, else `+1`. Then three correlations are `+1`, `E(a, b′) = −1` and `S = 4`. Without measurement independence, a source that knows the coming settings can send `λ` values implementing the same table. Either way the two brackets of `A(B − B′) + A′(B + B′)` no longer constrain each other. Experiments separate the sides beyond light-speed contact and choose the settings with fast random generators.

</details>

### 12.4.3 No Signaling

Could Alice use the singlet's correlations to send Bob a message faster than light? No, and the proof is a short calculation with the partial trace.

#### What Bob Holds When Alice Has Looked

Alice measures along `n̂` and finds `+1`. The pair is projected by `P_+ ⊗ 1`, `P_+ = (1 + n̂·σ)/2`. Since the singlet is `(|+n̂, −n̂⟩ − |−n̂, +n̂⟩)/√2`, what remains is `|+n̂⟩|−n̂⟩`: Bob's spin now points along `−n̂`, or along `+n̂` if she found `−1`, each with probability ½. Her choice of axis does decide the axis of Bob's spin in each run; this state reduction is what troubled EPR. The module traces Alice out of each projected branch and normalizes:

```python
for sign in (1, -1):
    proj = kron((SIGMA_0 + sign * spin_observable(theta)) / 2, SIGMA_0)
    branch = partial_trace(proj @ rho @ proj, (2, 2), keep=[1])
    p = np.trace(branch).real
    probs.append(p)
    conds.append(branch / p)
```

The division assumes `p > 0`, which holds for every state below.

**Example 12.24** (What Bob holds when Alice has looked). For four of Alice's axes at angle `θ` from `z`, the outcome probabilities and Bob's conditional Bloch vectors:

```text
--- Example 12.24: What Bob holds when Alice has looked
Bob's conditional Bloch vector after Alice measures along theta and finds +1 or -1
  theta = 0.0000: P(+-) = 0.5000, 0.5000;  Bob | +1: (+0.0000, 0, -1.0000)   Bob | -1: (+0.0000, 0, +1.0000)
  theta = 1.0000: P(+-) = 0.5000, 0.5000;  Bob | +1: (-0.8415, 0, -0.5403)   Bob | -1: (+0.8415, 0, +0.5403)
  theta = 1.5708: P(+-) = 0.5000, 0.5000;  Bob | +1: (-1.0000, 0, +0.0000)   Bob | -1: (+1.0000, 0, +0.0000)
  theta = 2.5000: P(+-) = 0.5000, 0.5000;  Bob | +1: (-0.5985, 0, +0.8011)   Bob | -1: (+0.5985, 0, -0.8011)
```

Given Alice's `+1`, Bob's Bloch vector is `(−sin θ, 0, −cos θ) = −n̂`; given `−1`, `+n̂`. Each conditional state is pure, pointing along Alice's axis.

#### Averaged Over Alice's Outcomes, Nothing Moves

But Bob does not know her result, so his state is the probability-weighted average of the two. For any state `ρ` of the pair,

    Σ_± p_± ρ_B|± = Σ_± Tr_A[(P_± ⊗ 1) ρ (P_± ⊗ 1)] = Tr_A[(Σ_± P_±) ρ] = Tr_A ρ = ρ_B.

The middle step moves the right-hand projector to the left by the cyclic property of the partial trace for operators acting on A alone, `Tr_A[(X ⊗ 1)Y] = Tr_A[Y(X ⊗ 1)]`, and uses `P_±² = P_±`; the next uses `P_+ + P_− = 1`. The result is Bob's state before Alice did anything, *whatever axis she chose*. For the singlet her measurement makes Bob's half a 50/50 mixture of `±n̂`, and by Example 12.18 all such antipodal mixtures are the same matrix `𝟙/2`.

**Example 12.25** (Averaged over Alice's outcomes, nothing moves). Bob's unconditional state for five of Alice's axes, for the singlet and for `cos(π/8)|00⟩ + sin(π/8)|11⟩`, against the partial trace of the untouched pair:

```text
--- Example 12.25: Averaged over Alice's outcomes, nothing moves
  Alice's axis theta     singlet: max |rho_B - 1/2|    cos(pi/8)|00> + sin(pi/8)|11>: Bob's <sigma_z>
  0.0000                 < 1e-14                     0.707107
  0.7000                 < 1e-14                     0.707107
  1.5708                 < 1e-14                     0.707107
  2.5000                 < 1e-14                     0.707107
  3.1416                 < 1e-14                     0.707107
```

The singlet gives `𝟙/2` to `10⁻¹⁴` for every axis. The partially entangled state gives Bob `⟨σ_z⟩ = cos²(π/8) − sin²(π/8) = 0.707107`, unchanged by anything Alice does; the proof never used the form of the state.

#### Two Notebooks, Compared Afterwards

The correlations live in the *comparison* of the records. Alice and Bob each write a list of `±1` results. Bob's list alone is a sequence of fair coin flips, whatever Alice did. Only when the two notebooks are brought together, over an ordinary channel, does `E = −cos θ` appear in the products of matching entries.

**Example 12.26** (Two notebooks, compared afterwards). 20,000 singlet pairs for each of three axes of Alice, each pair's two results drawn from the Born-rule joint probabilities; Bob always measures along `z`:

```text
--- Example 12.26: Two notebooks, compared afterwards
  20000 singlet pairs per setting; Bob always measures along z
  Alice's axis   Bob's fraction of +1   correlation <AB> (records compared)   -cos(theta)
  0.0000         0.4948                 -1.0000                                -1.0000
  1.5708         0.5028                 +0.0017                                +0.0000
  1.0472         0.5052                 -0.5059                                -0.5000
```

Bob's fraction of `+1` stays within two standard deviations (`0.5/√20000 ≈ 0.0035`) of ½ for every choice of Alice's, while the matched records follow `−cos θ`. Nothing in Bob's notebook depends on Alice's axis, so she cannot send a bit with it.

Quantum mechanics is nonlocal in Bell's sense: its correlations cannot be explained by instructions carried from the source. It is local in the sense that matters for causality: no choice on one side changes the statistics on the other, and relativity is safe. Its uses as a resource, in teleportation and key distribution, belong to a second course.

#### Exercises

**Exercise 12.25.** Show that a unitary `U` applied by Alice to her half leaves `ρ_B` unchanged. What general statement covers this and the measurement of the text?

<details><summary>Answer</summary>

`Tr_A[(U ⊗ 1)ρ(U† ⊗ 1)] = Tr_A[(U†U ⊗ 1)ρ] = Tr_A ρ = ρ_B` by the same cyclic property. A measurement with an unreported outcome is `ρ → Σ_k (P_k ⊗ 1)ρ(P_k ⊗ 1)` with `Σ P_k = 1`, which the text showed leaves `ρ_B` alone. No operation confined to A changes B's reduced state: the no-signaling theorem.

</details>

**Exercise 12.26.** For `cos(π/8)|00⟩ + sin(π/8)|11⟩`, what is Bob's probability of spin up along `z`, before and after Alice measures along any axis? Can he learn anything about her choice from it?

<details><summary>Answer</summary>

`P(up) = (1 + ⟨σ_z⟩_B)/2 = cos²(π/8) = 0.853553`, before and after, for every axis. It tells Bob which state the source makes, nothing about Alice: a message needs a statistic that changes with the sender's choice, and none does.

</details>

## Further reading

- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press, 2018.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- W. Pauli, *The connection between spin and statistics*, Physical Review, 1940.
- A. Einstein, B. Podolsky and N. Rosen, *Can quantum-mechanical description of physical reality be considered complete?*, Physical Review, 1935.
- J. S. Bell, *On the Einstein Podolsky Rosen paradox*, Physics Physique Fizika, 1964.
- J. F. Clauser, M. A. Horne, A. Shimony and R. A. Holt, *Proposed experiment to test local hidden-variable theories*, Physical Review Letters, 1969.
- B. S. Tsirelson, *Quantum generalizations of Bell's inequality*, Letters in Mathematical Physics, 1980.
- A. Aspect, J. Dalibard and G. Roger, *Experimental test of Bell's inequalities using time-varying analyzers*, Physical Review Letters, 1982.
- B. Hensen et al., *Loophole-free Bell inequality violation using electron spins separated by 1.3 kilometres*, Nature, 2015.
- M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum Information*, Cambridge University Press, 2000.
