## 12.4 Electroweak Symmetry Breaking at Tree Level

The weak and electromagnetic interactions form one gauge theory with group `SU(2)_L × U(1)_Y`, hidden by a Higgs doublet: Glashow's gauge group, completed with the Higgs mechanism by Weinberg (1967) and Salam. It is the Abelian Higgs model with four gauge fields. Three eat the three Goldstones of Example 12.13; the fourth, coupled to the unbroken charge `Q`, stays massless and is the photon.

### 12.4.1 The Higgs Doublet and Its Mass Matrix

#### Generators and the Mass Matrix

Three generators belong to SU(2); on a doublet they are `T_a = σ_a/2`, with `[T_a, T_b] = iε_{abc}T_c`, gauge fields `W^a_μ` and coupling `g`. The fourth is the *hypercharge* `Y`, a number for each multiplet, with gauge field `B_μ` and coupling `g′`. The `L` records that the SU(2) acts only on left-handed fermions; for the scalars it plays no role. The Higgs field is a complex doublet with `Y = ½`,

    D_μΦ = (∂_μ − igW^a_μ σ_a/2 − ig′Y B_μ)Φ,     V = −μ²Φ†Φ + λ(Φ†Φ)²,

so the generators with their couplings are `X_a = gσ_a/2` and `X_4 = g′/2 · 1`, which `qft.electroweak_tree_level` builds from the core's Pauli matrices:

```python
gens = [g * s / 2 for s in PAULI] + [gp * 0.5 * SIGMA_0]          # hypercharge Y = ½
```

The vacuum is `Φ₀ = (0, v/√2)` (`qft.higgs_doublet_vacuum(v)`); any other doublet of the same length is a gauge rotation of it. The mass matrix `M²_{ab} = Φ₀†{X_a, X_b}Φ₀` follows by hand:

- `a, b ≤ 3`: `{σ_a, σ_b} = 2δ_ab`, so `M²_{ab} = (g²/2)δ_ab Φ₀†Φ₀ = g²v²/4 δ_ab`;
- `a ≤ 3, b = 4`: `{X_a, X_4} = gg′σ_a/2` and `Φ₀†σ_aΦ₀ = (v²/2)(σ_a)_{22}`, which is −1 for `σ₃` and 0 otherwise, so `M²_{34} = −gg′v²/4`;
- `a = b = 4`: `M²_{44} = g′²v²/4`.

In the basis `(W¹, W², W³, B)`,

    M² = (v²/4) ×  | g²   0    0     0    |
                   | 0    g²   0     0    |
                   | 0    0    g²   −gg′  |
                   | 0    0   −gg′   g′²  |

The `(W³, B)` block is `(v²/4)uuᵀ` with `u = (g, −g′)`, a rank-one matrix: its eigenvalues are 0 and `(g² + g′²)v²/4`.

**Example 12.20** (The mass matrix against its closed form). `qft.gauge_boson_mass_matrix(ew["generators"], qft.higgs_doublet_vacuum(v))`, with the inputs of Section 12.4.3:

```text
--- Example 12.20: The mass matrix against its closed form
```

The matrix agrees entry by entry with the hand computation, and its `(W³, B)` block is singular. The off-diagonal element mixes `W³` with `B`, so neither is a mass eigenstate.

#### The Mass Eigenstates

The charged bosons `W^±_μ = (W¹_μ ∓ iW²_μ)/√2` have `m_W = gv/2`. The `(W³, B)` block is diagonalized by a rotation through the *weak mixing angle* `θ_W`:

    Z_μ = cos θ_W W³_μ − sin θ_W B_μ,     m_Z = √(g² + g′²) v/2,
    A_μ = sin θ_W W³_μ + cos θ_W B_μ,     m_A = 0,      tan θ_W = g′/g,

since the massless vector is orthogonal to `u = (g, −g′)`, that is, along `(g′, g)`. Compactly, `m_W = m_Z cos θ_W`.

**Example 12.21** (W, Z and the photon). Diagonalizing with `numpy.linalg.eigh`:

```text
--- Example 12.21: W, Z and the photon
```

One massless photon, two `W`s at `gv/2 = 79.96 GeV`, and a `Z` at 91.1876 GeV, the input `M_Z` returned unchanged. That checks the whole chain: inputs to couplings by formula, couplings to generators, generators to a matrix, and an eigenvalue back to `M_Z`. The eigenvectors are the rotation by `θ_W`.

#### Exercises

**Exercise 12.18.** The module's generators include the couplings. Divide them out and check the su(2) algebra, the commutation of `Y` with SU(2), and the normalization `Tr T_aT_b = δ_ab/2`. Why does that normalization matter?

<details><summary>Answer</summary>

`T_a = X_a/g` satisfy `[T₁, T₂] = iT₃` and cyclic, `Y = X_4/g′ = ½·1` commutes with all of them, and `Tr T_aT_b = δ_ab/2`; the program confirms each. The normalization defines `g`: rescaling the generators by a factor would rescale `g` inversely, and `m_W = gv/2` assumes this standard choice.

</details>

**Exercise 12.19.** Show that `T_± = T₁ ± iT₂` satisfy `[Q, T_±] = ±T_±` with `Q = T₃ + Y`. Why does this mean that `W^±` carry charge ±1?

<details><summary>Answer</summary>

`Y` commutes with everything, so `[Q, T_±] = [T₃, T₁] ± i[T₃, T₂] = iT₂ ± T₁ = ±T_±`. The charged-current terms are `g(W¹T₁ + W²T₂) = (g/√2)(W⁺T₊ + W⁻T₋)`, and an operator that changes `Q` by one unit must come with a field carrying one unit of charge.

</details>

### 12.4.2 The Weinberg Angle, the Photon and ρ

#### The Unbroken Charge

The doublet vacuum is annihilated by `Q = T₃ + Y = diag(1, 0)` (Example 12.13), so the gauge field coupling to `Q` is massless: its row of `M²` is `Φ₀†{Q, X_b}Φ₀`, and every term contains `QΦ₀ = 0`. Insert `W³ = sin θ_W A + cos θ_W Z` and `B = cos θ_W A − sin θ_W Z` into the neutral part of `D_μ`:

    gW³T₃ + g′BY = A (g sin θ_W T₃ + g′ cos θ_W Y) + Z (g cos θ_W T₃ − g′ sin θ_W Y).

For the photon to couple to `eQ`, equally to `T₃` and `Y`,

    e = g sin θ_W = g′ cos θ_W,

and then the `Z` couples to `(g/cos θ_W)(T₃ − sin²θ_W Q)`. One angle rotates the mass matrix, relates `e` to `g` and `g′`, and sets the `Z` couplings. That web made the theory testable: the angle measured in neutrino scattering must predict `m_W/m_Z`.

**Example 12.22** (The photon couples to Q, the Z to T_3 − sin²θ_W Q). The program builds both generators from the module's `X_3` and `X_4`:

```text
--- Example 12.22: The photon couples to Q, the Z to T_3 - sin^2 theta_W Q
```

The photon's generator is `e·diag(1, 0)`: the upper component of the doublet has charge +1, the lower one, which holds the vev, is neutral. A vev gives mass only to gauge bosons whose generators move it. If the vacuum carried electric charge, the photon would be massive everywhere, as it is inside a superconductor.

#### ρ = 1 and Custodial Symmetry

The relation `m_W = m_Z cos θ_W` is expressed through

    ρ = m_W²/(m_Z² cos²θ_W),

equal to 1 at tree level for any doublet vacuum. Its origin: with `Φ = (φ₁ + iφ₂, φ₃ + iφ₄)/√2`, `Φ†Φ = ½Σφ_i²`, so the Higgs potential has an O(4) symmetry, larger than the gauged one. O(4) is locally `SU(2)_L × SU(2)_R`, and the vacuum breaks it to the diagonal SU(2), *custodial symmetry*, which rotates `W¹`, `W²`, `W³` into each other and forces equal masses when `g′ = 0`; switching on `g′` mixes `W³` with `B` in just the way that keeps `ρ = 1`. The symmetry is accidental: a doublet's renormalizable potential cannot avoid it.

Other representations break it. For multiplets with isospin `T_i`, hypercharge `Y_i` and vevs `v_i` in their neutral components (`T₃ = −Y_i`), the same computation gives

    ρ = Σ_i [T_i(T_i + 1) − Y_i²] v_i² / (2 Σ_i Y_i² v_i²),

which is 1 for doublets but not in general. Since `ρ` is measured within a fraction of a percent of 1 after loop corrections, most of the electroweak vev must come from doublets.

**Example 12.23** (ρ = 1 for any doublet vacuum, 1/2 for a triplet). Three random complex doublet vacua of length `v/√2`, then a triplet (`T = 1`, built from the spin-1 matrices of the quantum mechanics book, §9.1.3, with `Y = 1`) with its vev in the `T₃ = −1` component:

```text
--- Example 12.23: rho = 1 for any doublet vacuum, 1/2 for a triplet
```

Each random doublet leaves a different combination of generators unbroken, yet the spectrum is always a photon, two `W`s and a `Z` with `ρ = 1`. The triplet also keeps a massless photon, since its neutral component has `Q = 0`, but its `W` is too light: `ρ = (2 − 1)/2 = 1/2`. A Higgs sector made mainly of such triplets is excluded.

#### Exercises

**Exercise 12.20.** Show that `Q = T₃ + Y = diag(1, 0)` annihilates `Φ₀`, and explain why that makes the photon massless.

<details><summary>Answer</summary>

`Φ₀ = (0, v/√2)` has `T₃ = −½`, `Y = ½`, so `QΦ₀ = 0`, exactly also in the program. The photon's row of the mass matrix, `Φ₀†{Q, X_b}Φ₀`, contains `QΦ₀` in every term and vanishes; numerically `|M² A|` is below `10⁻⁹ GeV²`, rounding error on entries of order 6000 GeV².

</details>

**Exercise 12.21.** Evaluate `T₃ − sin²θ_W Q` for `ν_L`, `e_L`, `e_R` (`T₃ = 0`) and `u_L`, with `sin²θ_W = 0.2311`.

<details><summary>Answer</summary>

`ν_L`: `+0.5000`. `e_L`: `−½ + 0.2311 = −0.2689`. `e_R`: `+0.2311`. `u_L`: `½ − (2/3)(0.2311) = +0.3459`. Left- and right-handed electrons couple differently: neutral currents violate parity. The electron's vector coupling `T₃ − 2 sin²θ_W Q = −½ + 2 × 0.2311 = −0.038` nearly cancels, which makes asymmetries at the `Z` pole very sensitive to `sin²θ_W`.

</details>

**Exercise 12.22.** Show with the ρ formula that a multiplet with `T = 3`, `Y = 2` and its vev in `T₃ = −2` also gives `ρ = 1`, and check with `qft.gauge_boson_mass_matrix` and the spin-3 matrices.

<details><summary>Answer</summary>

`[T(T + 1) − Y²]/(2Y²) = (12 − 4)/8 = 1`. With the vev in the neutral `m = −2` component of the `7 × 7` spin-3 representation, the program finds a massless photon and `ρ = 1.00000000`. Such a septet passes this test; the doublet is the simplest representation that does.

</details>

### 12.4.3 Numbers from Three Inputs

The gauge sector has three parameters, `g`, `g′` and `v`, so three measurements fix it and the rest are predictions. The three best-measured inputs are `α` at the `Z` mass, the Fermi constant from the muon lifetime, and `M_Z` from the `Z` line shape at LEP.

#### The Fermi Constant and v

Far below `m_W`, `W` exchange looks like a contact interaction. The charged current couples as `(g/√2)W⁺_μJ^μ + h.c.` with `J^μ ⊃ ν̄γ^μ(1 − γ⁵)e/2`, and at `q² ≪ m_W²` the propagator is `ig_{μν}/m_W²`. Matching to Fermi's `(G_F/√2)[ν̄γ^μ(1 − γ⁵)μ][ēγ_μ(1 − γ⁵)ν]`, the factors `(g/√2)²/m_W² × (½)²` give

    G_F/√2 = g²/(8m_W²),

and with `m_W = gv/2`, `G_F/√2 = 1/(2v²)`:

    v = (√2 G_F)^{−1/2}.

`G_F` is measured through the muon lifetime, `1/τ_μ = G_F²m_μ⁵/(192π³)` at tree level, times corrections for the electron mass and for QED, the latter `1 + (α/2π)(25/4 − π²)` (Kinoshita and Sirlin; Berman).

**Example 12.24** (The Fermi constant, v and the muon lifetime). With `qft.G_FERMI` (CODATA 2022) and the muon mass of `qft.LEPTON_MASSES_GEV`:

```text
--- Example 12.24: The Fermi constant, v and the muon lifetime
```

The scale of electroweak symmetry breaking is `v = 246.22 GeV`, and the `W` of Example 12.21 reproduces `G_F` exactly. The tree-level lifetime is 0.44% short; the two corrections bring it to within `10⁻⁵` of the measured 2.19698 μs. That is a consistency check rather than a prediction, since `G_F` is extracted from this lifetime with these corrections; it confirms that `qft.G_FERMI` means what the chapter assumes.

#### Predicting the W Mass

Combine `m_W² = g²v²/4` with `g = e/sin θ_W`, `e² = 4πα` and `v² = 1/(√2G_F)`:

    m_W² = πα/(√2 G_F sin²θ_W).

With `m_Z = m_W/cos θ_W`, `m_Z² sin²θ_W cos²θ_W = πα/(√2G_F)`, so

    sin²2θ_W = 4πα/(√2 G_F M_Z²),

which fixes `θ_W` (the root with `sin²θ_W < ½`) and then `g`, `g′` and `m_W`; `qft.electroweak_tree_level(alpha_mz)` does exactly this. Which `α`? The coupling runs ([§11.3.3](11-running-alpha.md#1133-the-running-coupling)): vacuum polarization screens the charge, so `α` grows from `1/137.036` at long distances to about `1/128.9` at `M_Z`, where the electroweak relations are applied.

**Example 12.25** (Predicting the W mass). Tree level with `α(M_Z) = 1/128.9` and with `α(0)`, against the measured `W` mass, CODATA's ratio `m_W/m_Z = 0.88145` times `M_Z`:

```text
--- Example 12.25: Predicting the W mass
```

Three inputs predict `m_W` to half a percent. The low-energy `α` would make it 0.70% high instead, so the running of `α` moves the prediction by 1.2%, more than the whole remaining discrepancy: it is the largest single correction. The corrections also split two definitions of the mixing angle that agree at tree level: 0.2311 from the couplings, and the *on-shell* `1 − m_W²/m_Z² = 0.2230` from the measured masses, which is CODATA's tabulated value. The 3.6% difference is the size of the loop corrections in this observable.

#### The Top Quark's Shadow

Most of the remaining 0.5% comes from a particle that never appears in the final state. Top and bottom quarks have very different masses, so their loops in the `W` and `Z` self-energies break custodial symmetry and shift ρ by Veltman's

    Δρ = 3G_F m_t²/(8√2 π²).

It grows with the top mass instead of decoupling, a rare exception to the rule that heavy particles have small low-energy effects, and it is how LEP data pointed to the top mass before the Tevatron discovered the quark in 1995. In `m_W² = πα/(√2G_F sin²θ_W (1 − Δr))` it enters as `Δr ⊃ −(cos²θ_W/sin²θ_W)Δρ`, raising `m_W`.

**Example 12.26** (The top quark's contribution to rho). With `m_t = 172.6 GeV`, keeping only this term in `Δr`:

```text
--- Example 12.26: The top quark's contribution to rho
```

The top quark alone moves the prediction from 0.52% low to about 0.1 GeV high: the right sign and size, with a modest overshoot that the other one-loop terms, including those of the Higgs boson (logarithmic in its mass), take back. A full one-loop calculation agrees with the measured `W` mass within the uncertainties, a test of the electroweak theory as a quantum field theory that belongs to a second course.

The Higgs boson was found at the Large Hadron Collider in 2012 with `m_h = 125.2 GeV`, fixing the last parameter, `λ = m_h²/(2v²)`. The degrees of freedom balance: a complex doublet (4) and four massless gauge fields (`4 × 2 = 8`), 12 in all, become one Higgs boson (1), the massive `W⁺`, `W⁻`, `Z` (`3 × 3 = 9`) and the photon (2), again 12. Three doublet fields are now longitudinal polarizations; the fourth is the Higgs boson.

#### Exercises

**Exercise 12.23.** Given `m_h = 125.2 GeV`, find the doublet's `λ` and `μ`, and check them by minimizing the O(4) potential.

<details><summary>Answer</summary>

`m_h² = 2μ² = 2λv²`: `λ = m_h²/(2v²) = G_F m_h²/√2 = 0.1293`, `μ = m_h/√2 = 88.53 GeV`. As a real 4-vector the doublet potential is `−½μ²|φ|² + ¼λ|φ|⁴`; `qft.mexican_hat_minimum(4, μ, λ)` lands on `|φ| = 246.2197 GeV`, and the Hessian with a step of `10⁻²` GeV gives `m_h = 125.2000 GeV`. The small `λ` means a weakly coupled Higgs sector.

</details>

**Exercise 12.24.** Which `1/α`, used in the tree-level relations, would reproduce `m_W = 80.377 GeV`? What does the answer mean?

<details><summary>Answer</summary>

A root finder on `qft.electroweak_tree_level(1/x)["m_w"]` gives `1/α = 132.17`, between `1/α(M_Z) = 128.9` and `1/α(0) = 137.036`. No single `α` is "correct" at tree level: the running of `α` lowers `m_W`, the top loops raise it, and only a full one-loop calculation separates the effects. Tree level is good to about 1% for any reasonable `α`.

</details>

## Further reading

- J. Goldstone, *Field theories with «Superconductor» solutions*, Il Nuovo Cimento, 1961.
- J. Goldstone, A. Salam and S. Weinberg, *Broken Symmetries*, Physical Review, 1962.
- F. Englert and R. Brout, *Broken Symmetry and the Mass of Gauge Vector Mesons*, Physical Review Letters, 1964.
- P. W. Higgs, *Broken Symmetries and the Masses of Gauge Bosons*, Physical Review Letters, 1964.
- N. D. Mermin and H. Wagner, *Absence of Ferromagnetism or Antiferromagnetism in One- or Two-Dimensional Isotropic Heisenberg Models*, Physical Review Letters, 1966.
- S. Weinberg, *A Model of Leptons*, Physical Review Letters, 1967.
- S. Coleman, *There are no Goldstone bosons in two dimensions*, Communications in Mathematical Physics, 1973.
- S. Elitzur, *Impossibility of spontaneously breaking local symmetries*, Physical Review D, 1975.
- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
