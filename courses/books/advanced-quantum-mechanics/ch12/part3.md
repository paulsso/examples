
## 12.3 The Non-Relativistic Limit: g = 2 and Hydrogen

The Dirac equation reproduces the Pauli equation of slow electrons and, exactly, the hydrogen fine structure.

### 12.3.1 The Pauli Equation and g = 2

The Pauli equation of the quantum mechanics book (its Chapter 8) contains a spin term `−g(q/2m)S·B` with `g = 2` taken from experiment. Here `g = 2` comes out.

#### Eliminating the Small Component

Couple the Dirac equation to the potential `A^μ = (A⁰, A)` by minimal substitution, `p → π = p − qA` and `i∂_t → i∂_t − qA⁰`, and remove the rest energy with `ψ = e^{−imt}(φ, χ)`:

    i∂_tφ = σ·π χ + qA⁰ φ,
    (2m + i∂_t − qA⁰) χ = σ·π φ.

For a slow electron in a weak potential, `i∂_t` and `qA⁰` acting on `χ` are small compared with `2m`, so `χ ≈ σ·πφ/2m`, the small component again, and

    i∂_tφ = [(σ·π)²/2m + qA⁰] φ.

The magnetic moment hides in `(σ·π)²`. The identity `(σ·a)(σ·b) = a·b + iσ·(a × b)` of the quantum mechanics book's §8.2.2 needs commuting components, and the components of `π` do not commute: `[π_x, π_y] = −q([p_x, A_y] + [A_x, p_y]) = iq(∂_xA_y − ∂_yA_x) = iqB_z`, so `π × π = iqB`. Keeping the order of factors,

    (σ·π)² = π² + iσ·(π × π) = π² − qσ·B,

and the result is the Pauli Hamiltonian

    H = π²/2m + qA⁰ − (q/2m)σ·B = π²/2m + qA⁰ − g(q/2m)S·B,    g = 2.

The orbital moment inside `π²/2m` is `(q/2m)L`, with `g_l = 1`, as for a classical spinning ball; the spin carries twice that per unit of angular momentum. In the Pauli equation the 2 was a fit to the anomalous Zeeman effect; in the Dirac equation it is a prediction whose only input is minimal coupling. (An extra "Pauli term" added by hand describes the proton's `g_p = 5.586`.)

**Example 12.15** (`(σ·π)² = π² − qσ·B` on a Fock space). In a uniform field `B ẑ`, `[π_x, π_y] = iqB` is the commutator of a position and a momentum scaled by `qB`. The course writes `π_x = √(qB/2)(a + a†)`, `π_y = i√(qB/2)(a† − a)` with ladder operators on 40 Fock levels. The program checks the commutator and the identity away from the top of the truncated space:

<<OUT 12.15>>

`π_x² + π_y² = qB(2a†a + 1)` is the Landau ladder `qB(2n_L + 1)`, whose rungs, divided by `2m`, are spaced by `ω_c = qB/m`. The spin term `−qBσ_z` moves spin-up (along `qB`) down and spin-down up by `qB`, together exactly one rung.

#### Landau Levels and the Pairing That Is g = 2

The uniform field is solvable exactly. With `p_z = 0`, `H = α_xπ_x + α_yπ_y + βm`, and since the `α`s anticommute with `β`,

    H² = (α·π)² + m² = (σ·π)² + m² = qB(2n_L + 1) − qBσ + m²

on each block, with `σ = ±1` the spin along `qB`. The positive levels are

    E_n = √(m² + 2n|qB|),    n = n_L + ½ − σ/2.

Spin-up in `n_L` has `n = n_L`, spin-down has `n = n_L + 1`, so spin-down in `n_L` is degenerate with spin-up in `n_L + 1`, and only the lowest level is single. Picture two identical staircases, one per spin, offset by exactly one step so that their treads line up. The offset is the spin splitting `g(q/2m)B`, the step is the cyclotron spacing `qB/m`, and they are equal because `g = 2`.

The course's `dirac_landau_levels(m, qb, n_fock)` diagonalizes `α_xπ_x + α_yπ_y + βm` on the truncated Fock space and drops eigenvectors with most of their weight on the top Fock level, where the truncation produces artefacts (Exercise 12.14).

**Example 12.16** (Dirac Landau levels and g = 2). This is worked example (c) of the theory text. For `m = 1`, `qB = 0.1` the program prints the lowest seven positive levels against `√(1 + 0.2n)`:

<<OUT 12.16>>

A 320×320 diagonalization that knows nothing of Landau levels or spin gives `√(1 + 0.2n)` with `n = 0` once and every other `n` twice, to `10⁻¹⁰`. That pairing is the statement `g = 2`. For `qB ≪ m²`, `E_n − m = nqB/m − (nqB)²/2m³ + …`: the Pauli ladder `(n_L + ½)ω_c − σω_c/2`, then the `−p⁴/8m³` of Example 12.2 on the cyclotron orbit, which is why `E_1 − m = 0.0954` falls short of `0.1`. In the real electron `g = 2(1 + a_e)` with `a_e ≈ 0.00116` (Example 12.29), so each pair splits by `a_e ω_c`; Penning-trap experiments measure the anomaly from exactly this splitting in a single trapped electron.

#### Exercises

**Exercise 12.14.** Run `dirac_landau_levels(1.0, 0.1, n_fock=20)`. How many levels survive the truncation, and are they still paired?

<details><summary>Answer</summary>

38 levels survive, each equal to `√(1 + 0.2n)` to `10⁻⁹`, with multiplicity 1 for `n = 0`, 2 for `n = 1, …, 18` and 1 for `n = 19`. Each exact eigenvector lives on two adjacent Fock levels: upper-spin-up `|n⟩` with lower-spin-down `|n − 1⟩`, or upper-spin-down `|n − 1⟩` with lower-spin-up `|n⟩`. For `n = 19` both are exact, but the first has 73% of its weight on the top level and is dropped by the module's rule. The real artefact is built on upper-spin-down `|19⟩`, whose partner `|20⟩` is missing. It sits at `E = m` and, if kept, would counterfeit a second `n = 0` level and hide the signature of `g = 2`.

</details>

**Exercise 12.15.** For an electron in `B = 1 T`, compare the cyclotron energy `ħeB/m` with `2μ_B B` and `mc²`. At what field is the relativistic correction to the `n = 1` level 1% of its Newtonian value?

<details><summary>Answer</summary>

`ħeB/m = 1.157676 × 10⁻⁴ eV = 2μ_B B`, since `μ_B = eħ/2m`: a spin flip costs exactly one cyclotron quantum. The ratio to `mc²` is `2.266 × 10⁻¹⁰ = B/B_c`, with `B_c = m²c²/eħ = 4.414 × 10⁹ T` (Example 12.28). The relative correction `nqB/2m² = n(B/B_c)/2` reaches 1% for `n = 1` at `B = 0.02B_c = 8.8 × 10⁷ T`, far beyond the laboratory; only magnetars come near `B_c`.

</details>

### 12.3.2 Hydrogen from the Dirac Equation

Darwin (1928) and Gordon (1928) solved the Dirac–Coulomb problem within months of Dirac's paper.

#### The Exact Dirac–Coulomb Levels

With `V = −Zα/r`, the conserved `J` and parity let the spinor be written as radial functions times two-component spherical spinors, built from `Y_lm` and spin ½ with the Clebsch–Gordan coefficients of [§3.2.2](03-clebsch-gordan.md#322-racahs-closed-form); large and small components carry `l = j ∓ ½` and `l = j ± ½`. Near the origin the coupled first-order radial equations give `r^{γ−1}` with `γ = √((j + ½)² − Z²α²)`, the analogue of the `λ` of §12.1.3, and the bound-state condition gives

    E_nj = mc² [1 + (Zα/(n − δ_j))²]^{−1/2},    δ_j = j + ½ − √((j + ½)² − Z²α²).

The levels depend on `n` and `j` only. `δ_j` is a *quantum defect*, as for a valence electron that penetrates a core; here what the electron penetrates is the region near the nucleus where its speed approaches `c`. Sommerfeld had found the same formula in 1916 from the old quantum theory, a famous lucky accident.

The course's `dirac_hydrogen_energy(n, j, Z, binding=True)` returns `1 − E/mc²` with the same `log1p`/`expm1` care as the Klein–Gordon function; the differences below are `10⁻¹⁴` of `mc²`, at the rounding level of `E` itself.

**Example 12.17** (The exact 1s level of hydrogen). This is the theory text's fourth exercise. For 1s, `n − δ_j = √(1 − α²)`, the bracket is `1/(1 − α²)`, and `E_1s = mc²√(1 − α²)`. The binding `mc²(1 − √(1 − α²)) = α²mc²/2 + α⁴mc²/8 + α⁶mc²/16 + …` is `Ry` plus a correction:

<<OUT 12.17>>

The exact binding, 13.605874 eV, exceeds `Ry` by 181.14 μeV, which is `α²Ry/4`, the fine-structure formula with `n = 1`, `j = ½`, plus an `α⁶` term too small to see here.

#### Expanding in Zα: Chapter 9 Recovered

To order `(Zα)⁴` (Exercise 12.17),

    E_nj = mc² − (Z²Ry/n²) [1 + (Z²α²/n²)(n/(j + ½) − ¾)] + O((Zα)⁶ mc²):

rest energy, Bohr levels, and exactly the fine-structure formula of [§9.1.3](09-atomic-structure.md#913-spinorbit-coupling-and-the-j-only-formula). [Chapter 9](09-atomic-structure.md)'s three perturbations are one term of a Taylor series.

**Example 12.18** (Dirac levels against the fine-structure formula). This is worked example (b) of the theory text. The program compares the three `n ≤ 2` levels with the `α⁴` formula, finds the `α⁶` coefficient for 1s, and computes the `2p` interval:

<<OUT 12.18>>

The formula is good to nano-electronvolts. For 1s the difference over `(Zα)⁶` tends to `−1/16`, the next term of `√(1 − x²) = 1 − x²/2 − x⁴/8 − x⁶/16 − …`. The `2p₃/₂–2p₁/₂` interval is 10.94965 GHz exactly, 10.94928 GHz to leading order; the measured value, about 10.97 GHz, is larger mainly because of the anomalous moment of Example 12.29. `2s₁/₂` and `2p₁/₂` are degenerate to the last digit.

#### Three Corrections from One Equation

Eliminating the small component to one more order in `v/c` (systematically, the Foldy–Wouthuysen transformation in Bjorken and Drell (1964)) gives, for an electrostatic `V(r)`,

    H = m + p²/2m + V − p⁴/8m³ + (1/2m²)(1/r)(dV/dr) L·S + (1/8m²)∇²V.

These are the three corrections of [§9.1.2](09-atomic-structure.md#912-the-relativistic-kinetic-energy-and-the-darwin-term) and [§9.1.3](09-atomic-structure.md#913-spinorbit-coupling-and-the-j-only-formula). The spin–orbit coefficient is half the naive rest-frame estimate, because that frame rotates (Thomas precession), and the Dirac equation knows the ½ without being told. The Darwin term, `(πZα/2m²)δ³(r)` for the Coulomb potential and so felt only by `s` states, is what remains of the electron's trembling over a Compton wavelength (§12.4.2): an electron smeared over a region of size `ħ/mc` samples the potential averaged over it, which differs from its central value by a term in `∇²V`.

**Example 12.19** (Three corrections from one equation). The [Chapter 9](09-atomic-structure.md) function `fine_structure_terms(n, l, j)` returns the three first-order shifts in eV. The program adds them and compares with the exact Dirac level minus Bohr:

<<OUT 12.19>>

For `2s₁/₂` the shift is kinetic plus Darwin; for `2p₁/₂` kinetic plus spin–orbit. Different pieces, the same sum, `−(5/128)α⁴mc²`, which agrees with the exact shift to 1.6 neV, order `α⁶mc²`. What [Chapter 9](09-atomic-structure.md) saw as a coincidence is a symmetry: the Dirac–Coulomb Hamiltonian commutes with a relativistic relative of the Runge–Lenz vector behind hydrogen's `l`-degeneracy (the quantum mechanics book's §10.2.3), which links the two `j = ½` states of opposite parity. Nature breaks the degeneracy by the Lamb shift ([§9.4.2](09-atomic-structure.md#942-the-lamb-shift)), measured by Lamb and Retherford (1947), today 1057.8 MHz, which comes from the quantized radiation field that no one-particle equation contains.

#### Exercises

**Exercise 12.16.** Compute the `n = 2` interval `2p₃/₂ − 2s₁/₂` of hydrogen and compare it with the Lamb shift of 1057.8 MHz.

<details><summary>Answer</summary>

The exact Dirac interval is 45.284 μeV, or 10.94965 GHz, `α⁴mc²/32` to leading order. The Lamb shift is 4.3747 μeV, 9.7% of it: small against the fine structure, but enormous against the nano-eV accuracy of the Dirac formula's own expansion. The limit of the Dirac equation is physics, not mathematics.

</details>

**Exercise 12.17.** Expand `E_nj` to order `(Zα)⁴` and check numerically for `n = 3`.

<details><summary>Answer</summary>

With `x = Zα`, `δ_j = x²/(2j + 1) + O(x⁴)`, so `(n − δ_j)^{−2} = n^{−2}(1 + 2x²/(n(2j + 1)))`. With `y = x²/(n − δ_j)²` and `(1 + y)^{−1/2} = 1 − y/2 + 3y²/8`,

    E/m = 1 − x²/2n² − x⁴/(n³(2j + 1)) + 3x⁴/8n⁴ = 1 − (x²/2n²)[1 + (x²/n²)(n/(j + ½) − ¾)],

the calculation of Exercise 12.6 with `l → j`. For `n = 3` the program finds `|Dirac − formula| ≤ 0.007α⁶mc²`.

</details>

### 12.3.3 Heavy Ions and the Collapse at Zα = 1

For heavy hydrogen-like ions, made by stripping all electrons but one, `Zα` is not small.

#### Hydrogen-like Uranium

**Example 12.20** (Hydrogen-like uranium in three approximations). This is the theory text's fifth exercise. The program computes the 1s binding of `U⁹¹⁺` from Bohr, `Z²Ry`, from the `α⁴` formula, and from the exact `mc²(1 − √(1 − (Zα)²))`:

<<OUT 12.20>>

The `α⁴` formula adds 13 keV to Bohr's 115 keV, and the exact level another 4 keV: at `Zα = 0.67` successive terms of `1 − √(1 − x²) = x²/2 + x⁴/8 + x⁶/16 + …` shrink by factors growing from `x²/4 ≈ 0.11` towards `x² ≈ 0.45`, too slowly for the first correction to suffice. The measured binding differs from the Dirac value by less than one percent (finite nuclear size and QED), so the Dirac equation, not the `α⁴` formula, is the right starting point.

#### Where the Level Disappears

For `Zα > j + ½` the square root in `δ_j` is imaginary and there is no real energy. For 1s this happens at `Z = 1/α = 137.036`, and on the way `E_1s = mc²√(1 − Z²α²)` falls from `mc²` to zero: the binding approaches the whole rest energy. The physics is a fall to the centre. Classically, a relativistic orbit with angular momentum below `Zα` (in units of `ħ`) spirals into the nucleus, since the speed cannot exceed `c`. The 1s state has effective angular momentum `j + ½ = 1`; for `Zα > 1`, `γ` turns complex and the wave function oscillates infinitely often as `r → 0`, with nothing left to fix the energy.

**Example 12.21** (Where the 1s level disappears). The program evaluates the 1s level for `Z = 1, …, 140` for Dirac and for Klein–Gordon:

<<OUT 12.21>>

The Dirac level lasts to `Z = 137`, at `E = 0.0229mc²`; the Klein–Gordon level ends at `Z = 68`, still at `0.749mc²`. Spin ½ doubles the critical charge. Real nuclei are not points: with a finite radius the potential is regular, the level continues past `Zα = 1`, and calculations find it reaching the bottom of the gap, `E = −mc²`, near `Z ≈ 170`. There a bound state meets the negative-energy continuum and the one-particle theory gives up: field theory predicts that an empty 1s level of such a supercritical nucleus fills spontaneously by creating an electron–positron pair.

#### Exercises

**Exercise 12.18.** For `Z = 137`, compute the 1s binding energy in MeV and compare it with the Bohr value.

<details><summary>Answer</summary>

`E/mc² = √(1 − (137α)²) = 0.022920`, a binding of `0.9771mc² = 0.4993 MeV`. Bohr gives `137²Ry = 0.2554 MeV`, about half, and notices nothing special as `Zα → 1`.

</details>

**Exercise 12.19.** Compute the `n = 2` levels of `U⁹¹⁺` and the charge at which `2p₃/₂` ceases to exist.

<details><summary>Answer</summary>

`2s₁/₂` and `2p₁/₂` are bound by 34.215 keV and `2p₃/₂` by 29.650 keV, against Bohr's `Z²Ry/4 = 28.790 keV`. The `j = ½` levels are pulled down more because one of their components is an `s` wave that reaches the nucleus. `2p₃/₂` has `j + ½ = 2` and survives to `Zα = 2`, `Z = 274` (`2/α = 274.07`).

</details>
