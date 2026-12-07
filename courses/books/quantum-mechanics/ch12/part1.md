# Chapter 12 — Identical Particles, Entanglement and Bell's Theorem

Every chapter so far has followed one particle at a time. With two particles, two features appear that a single particle cannot show. The first is **identity**. Two electrons are not merely similar, like two coins from one mint. They are interchangeable, and the wave function of a pair must be symmetric or antisymmetric when the two are swapped. That rule gives the Pauli exclusion principle, the shell structure of atoms, and an apparent "exchange force" that pushes electrons apart and aligns their spins in a magnet, although no such force appears in the Hamiltonian. The second feature is **entanglement**. A pair can be in a definite state while neither member is. Its correlations are stronger than any mechanism with local instructions can produce, as Bell's theorem proves, and yet they cannot carry a message.

Both features come from one piece of mathematics: the state of two particles is a function of *both* coordinates, `ψ(x₁, x₂)`, a vector in the tensor product of the one-particle spaces, not a pair of one-particle states. Sub chapters 12.1 and 12.2 ask what follows when the particles are identical and the function must respect the exchange of its arguments. Sub chapters 12.3 and 12.4 ask what follows when the subsystems are distinguishable but the function does not factorize.

After this chapter you will be able to build symmetrized states and Slater determinants; compute the exchange shift of two particles in a box and the singlet–triplet splitting behind Hund's rule; test a state for entanglement with a singular value decomposition and compute its entropy and reduced density matrix; derive the CHSH bound `|S| ≤ 2` and its quantum violation `2√2`; and show that Alice's measurement cannot change anything Bob can measure.

The chapter draws on the box of [Chapter 4](04-square-wells.md), the Dirac notation of [Chapter 7](07-two-level-systems.md), the spin of [Chapter 8](08-spin.md), `s(s + 1)` from [Chapter 9](09-angular-momentum.md) and perturbation theory from [Chapter 11](11-approximation-methods.md). Lengths are in units of the box width `L` (`L = 1` in the computations), and spin operators in units of `ħ`, so `S = σ/2`. The program `book/examples/ch12.py` calls the functions of `qm.py`, prints every number quoted below and checks each against an independent value. The notebook `notebooks/ch12-entanglement-and-bell.ipynb` draws the densities and curves that this chapter describes in words.

## 12.1 Identical Particles

Two classical billiard balls can always be told apart: follow each along its trajectory, or paint a dot on one. Quantum particles have no trajectories ([§3.4.3](03-uncertainty.md#343-what-the-uncertainty-principle-says)), and when two electrons' wave packets overlap there is no fact about which is which. This sub chapter turns that observation into a rule for the wave function and draws its first consequences.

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

@@OUT 12.1@@

"Particle 1 at `1/4`, particle 2 at `1/2`" is impossible while the reverse is likely, a distinction that means nothing for identical particles. The two combinations treat the labels evenhandedly.

#### Bosons and Fermions

The **exchange operator** swaps the arguments, `P₁₂ ψ(x₁, x₂) = ψ(x₂, x₁)`. Swapping twice changes nothing, `P₁₂² = 1`, so if `P₁₂ψ = λψ` then `λ² = 1`: the only eigenvalues are `+1` (symmetric functions) and `−1` (antisymmetric ones). `P₁₂` is Hermitian and unitary, both an observable and a symmetry in the sense of [§7.2.1](07-two-level-systems.md#721-hermitian-operators).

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

@@OUT 12.2@@

`ψ_±` are eigenfunctions with eigenvalues `±1`. The product is not: its `⟨P₁₂⟩ = |⟨1|2⟩|² = 0` is the equal-weight average of `+1` and `−1`. Indeed `ψ₁(x₁)ψ₂(x₂) = (ψ_+ + ψ_−)/√2`, so a "distinguishable" pair in orthogonal orbitals is half boson pair and half fermion pair. That is why, in Sub chapter 12.2, the distinguishable result is always the average of the other two.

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

`d²` products; `d(d + 1)/2` symmetric states (`d` with both in one orbital, `d(d − 1)/2` symmetrized pairs); `d(d − 1)/2` antisymmetric pairs. The last two add to `d²`. The program finds 3 and 1 for `d = 2`, 6 and 3 for `d = 3`, 10 and 6 for `d = 4`. For two spins (`d = 2`) they are the triplet and the singlet of Section 12.2.2.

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

@@OUT 12.3@@

The LU-based `np.linalg.det` agrees with the Leibniz sum. One swap flips the sign; the cyclic shift, two swaps, does not. `|Ψ|²` depends only on *which* positions are occupied.

#### Pauli Exclusion

A determinant with two equal rows vanishes, so **no two identical fermions can occupy the same orbital**: the **Pauli exclusion principle**. Picture a theatre. Fermions hold numbered tickets, one patron per seat, so a crowd fills the hall from the front row back. Bosons may share seats, and a cold crowd of them piles into the best one: a Bose–Einstein condensate.

A determinant with two equal columns vanishes too, so two identical fermions are never found at the same point. "Point" must include every label of the orbital: for electrons, the statement is that two electrons *of the same spin* never coincide. Two electrons of opposite spin may share a spatial orbital and a point, as the two 1s electrons of helium do. Neither zero comes from a force. The Hamiltonian has no term that keeps fermions apart; the symmetry of the state alone does it.

**Example 12.4** (Pauli exclusion, two ways). The program builds a determinant with a repeated orbital, one with two particles at one point, and checks the diagonal of the two-fermion grid state:

@@OUT 12.4@@

All three vanish to rounding. In the notebook's density plot the fermion zero is a dark valley along `x₁ = x₂`, where the boson density is enhanced.

#### Filling the Levels

For `N` non-interacting particles, `H = h(x₁) + ⋯ + h(x_N)`, and a product or Slater determinant of eigenorbitals has the sum of their energies. The ground state is the lowest sum the symmetry allows: bosons all take the lowest orbital (`E = N E₁`); spinless fermions take one orbital each from the bottom up; spin-½ fermions take two per spatial orbital, one of each spin. In the box `E_n = n²E₁`, `E₁ = π²ħ²/(2mL²)` ([§4.1.1](04-square-wells.md#411-standing-waves-between-hard-walls)), so `N` spinless fermions have `Σn² = N(N + 1)(2N + 1)/6` units. The energy grows like `N³`, and that growth is a pressure: squeezing the gas raises every filled level. This *degeneracy pressure* holds up the electron gas of a metal and a white dwarf star, even at zero temperature.

**Example 12.5** (Filling the box: fermions, bosons, electrons). For `N = 1, …, 5` the program adds up the levels for each kind and, as an independent check on the spinless fermions, sums the lowest `N` levels of the 400-point finite-difference Hamiltonian of [§4.4.1](04-square-wells.md#441-the-grid-hamiltonian-in-a-box):

@@OUT 12.5@@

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

