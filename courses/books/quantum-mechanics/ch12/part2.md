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

@@OUT 12.6@@

Both orbitals have their mean at the centre, so the distinguishable separation, `0.103341 L²`, comes from the spreads alone. The exchange term 0.064891 is more than half of it: no small correction.

#### Three Kinds of Pair

The grid version of the double integral is `mean_square_separation`, where `sep2` holds `(x₁ − x₂)²` at every point of the plane:

```python
def mean_square_separation(psi2, x, h):
    sep2 = (x[:, None] - x[None, :]) ** 2
    return float(np.sum(np.abs(psi2) ** 2 * sep2) * h * h)
```

**Example 12.7** (Three kinds of pair in one box). For the three states of Example 12.2 the program compares the grid with the closed forms `L²(1/6 − 5/(8π²)) ∓ 2(16/(9π²))²L²`:

@@OUT 12.7@@

The grid agrees to all six digits. The rms separations are 0.20 L for bosons, 0.41 L for fermions and 0.32 L for distinguishable particles, with the same orbitals, the same energy and no interaction. The shifts are equal and opposite, as the 50/50 split of Example 12.2 requires.

The phrase "exchange force" is common, but nothing in the Hamiltonian distinguishes the three cases, and their energies are identical. Think of a dance floor with a house rule about how partners mirror each other's steps: nobody pushes or pulls, yet the rule alone changes how close the partners end up.

#### Bunching and Antibunching

On the diagonal `x₁ = x₂ = x` the densities are `a²b²` (distinguishable), `½(2ab)² = 2a²b²` (bosons) and 0 (fermions). Bosons are found at the same point twice as often as distinguishable particles, fermions never. In the unit box `∫ψ₁²ψ₂² dx = 4∫₀¹ sin²(πx) sin²(2πx) dx = 1`, so the diagonal integrals are exactly 1, 2 and 0. The doubling is **bunching**, the zero **antibunching**, and the depleted region around the diagonal is the *exchange hole*.

**Example 12.8** (Bunching and antibunching). The program computes the diagonal integrals on the grid, and the probability of finding the pair within `0.1 L` both by summing the grid and by two-dimensional quadrature (`scipy.integrate.dblquad`):

@@OUT 12.8@@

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

@@OUT 12.9@@

`(1, 3)` and `(2, 4)` overlap everywhere yet have no exchange term, and `(1, 4)` has one about 150 times smaller than `(1, 2)`: the rapidly oscillating `ψ₄` nearly averages out against `xψ₁`.

#### Spin and Space Share the Antisymmetry

An electron's state has a spatial part and a spin part. When `H` does not involve spin, the two-electron state can be written `Ψ = ψ(x₁, x₂) χ(spin₁, spin₂)`, and the Pauli principle requires `Ψ` to be antisymmetric under the exchange of *everything*. So either the space part is symmetric and the spin part antisymmetric, or the reverse.

Two spins have the basis `|↑↑⟩, |↑↓⟩, |↓↑⟩, |↓↓⟩` (formalized in Sub chapter 12.3). By Exercise 12.3, three combinations are symmetric and one antisymmetric:

    triplet (symmetric):      |↑↑⟩,   (|↑↓⟩ + |↓↑⟩)/√2,   |↓↓⟩;
    singlet (antisymmetric):  (|↑↓⟩ − |↓↑⟩)/√2.

The names refer to the total spin `S = S₁ + S₂`. Adding angular momenta in general belongs to a second course, but two spins need one identity. Multiplying out the Pauli matrices of [§8.2.1](08-spin.md#821-products-commutators-and-anticommutators) shows that the exchange operator on the spins is

    SWAP = (1 + σ₁·σ₂)/2,      σ₁·σ₂ = σ_x ⊗ σ_x + σ_y ⊗ σ_y + σ_z ⊗ σ_z

(the Dirac identity). So `S₁·S₂ = σ₁·σ₂/4 = (2 SWAP − 1)/4`, which is `+¼` on symmetric and `−¾` on antisymmetric states, and

    S² = S₁² + S₂² + 2S₁·S₂ = 3/2 + 2S₁·S₂

is 2 on the triplet and 0 on the singlet. With `S² = s(s + 1)` ([§9.1.2](09-angular-momentum.md#912-ladder-operators-and-the-spectrum)), the triplet has `s = 1` and three values of `S_z`, and the singlet has `s = 0`, no net spin at all.

**Example 12.10** (Singlet and triplet). The program builds `S = S₁ ⊗ 1 + 1 ⊗ S₂` with `kron`, diagonalizes `S²` and evaluates four operators on the four states:

@@OUT 12.10@@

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

@@OUT 12.11@@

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

