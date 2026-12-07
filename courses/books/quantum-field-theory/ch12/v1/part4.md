## 12.4 Electroweak Symmetry Breaking at Tree Level

The weak and electromagnetic interactions are described by one gauge theory, with gauge group `SU(2)_L × U(1)_Y`, whose symmetry is hidden by a Higgs doublet. Glashow proposed the gauge group, and Weinberg (1967) and Salam completed the theory with the Higgs mechanism. Everything in this sub chapter is the Abelian Higgs model of Section 12.3 with four gauge fields instead of one: three of them eat the three Goldstones of Example 12.13, and the fourth, the combination that couples to the unbroken charge `Q`, stays massless and is the photon.

### 12.4.1 The Higgs Doublet and Its Mass Matrix

#### SU(2)_L × U(1)_Y and the Doublet

The gauge group has four generators. Three belong to SU(2), the group of `2 × 2` unitary matrices of determinant 1; on a doublet they are `T_a = σ_a/2`, the spin-½ matrices of the quantum mechanics book, §8.1.2, with the algebra `[T_a, T_b] = iε_{abc}T_c`. Their gauge fields are `W^a_μ`, `a = 1, 2, 3`, with coupling `g`. The fourth generator is the *hypercharge* `Y`, a number for each multiplet, with gauge field `B_μ` and coupling `g′`. The subscript `L` records that the SU(2) acts only on left-handed fermions, which is how the weak interaction violates parity; for the scalar sector it plays no role.

The Higgs field is a complex SU(2) doublet `Φ = (Φ⁺, Φ⁰)` with hypercharge `Y = ½`, so the covariant derivative is

    D_μΦ = (∂_μ − igW^a_μ σ_a/2 − ig′Y B_μ)Φ,

and its potential is `V = −μ²Φ†Φ + λ(Φ†Φ)²`. In the module's language the four generators with their couplings are

    X_a = g σ_a/2  (a = 1, 2, 3),     X_4 = g′Y = g′/2 · 1,

and `qft.electroweak_tree_level` returns them in the list `generators`, built from the Pauli matrices of the module's shared core:

```python
gens = [g * s / 2 for s in PAULI] + [gp * 0.5 * SIGMA_0]          # hypercharge Y = ½
```

The vacuum is chosen as `Φ₀ = (0, v/√2)` (`qft.higgs_doublet_vacuum(v)`), with `v` real. Any other doublet of the same length is an `SU(2) × U(1)` rotation of this one, so the choice costs nothing.

**Example 12.22** (The SU(2) × U(1) generators on the doublet). The program divides the couplings back out of the module's generators and checks their algebra with `qft.commutator`:

```text
--- Example 12.22: The SU(2) x U(1) generators on the doublet
g = 0.6495, g' = 0.3561: X_a = g sigma_a/2 (a = 1, 2, 3), X_4 = g' Y with Y = 0.5
[T_1, T_2] = i T_3: True;  [T_2, T_3] = i T_1: True;  [T_a, Y] = 0: True;  Tr T_a T_b = delta_ab/2: True
```

The values of `g` and `g′` come from the inputs of Section 12.4.3. The generators close into the su(2) algebra, the hypercharge commutes with all of them (it is an independent U(1) factor), and the normalization `Tr T_aT_b = δ_ab/2` is the standard one, which fixes what `g` means.

#### Building M²

The mass matrix is the formula of Section 12.3.1, `M²_{ab} = Φ₀†{X_a, X_b}Φ₀`, now with four generators. It can be worked out by hand.

- For `a, b ≤ 3`: the Pauli matrices anticommute, `{σ_a, σ_b} = 2δ_ab`, so `{X_a, X_b} = (g²/2)δ_ab` and `M²_{ab} = (g²/2)δ_ab Φ₀†Φ₀ = g²v²/4 δ_ab`.
- For `a ≤ 3`, `b = 4`: `{X_a, X_4} = gg′σ_a/2`, and `Φ₀†σ_aΦ₀ = (v²/2)(σ_a)_{22}`, which is 0 for `σ₁`, `σ₂` and −1 for `σ₃`. So `M²_{34} = −gg′v²/4`, and `M²_{14} = M²_{24} = 0`.
- For `a = b = 4`: `{X_4, X_4} = g′²/2`, so `M²_{44} = g′²v²/4`.

Altogether, in the basis `(W¹, W², W³, B)`,

    M² = (v²/4) ×  | g²   0    0     0    |
                   | 0    g²   0     0    |
                   | 0    0    g²   −gg′  |
                   | 0    0   −gg′   g′²  |

The first two fields are already mass eigenstates with `m² = g²v²/4`. The `(W³, B)` block has determinant `(v²/4)²(g²g′² − g²g′²) = 0`, so one of its eigenvalues is zero; the other equals the trace, `(g² + g′²)v²/4`.

**Example 12.23** (The mass matrix against its closed form). `qft.gauge_boson_mass_matrix(ew["generators"], qft.higgs_doublet_vacuum(v))` with the inputs of Section 12.4.3:

```text
--- Example 12.23: The mass matrix against its closed form
M^2 (GeV^2), rows and columns (W1, W2, W3, B):
     6393.53       0.00       0.00       0.00
        0.00    6393.53       0.00       0.00
        0.00       0.00    6393.53   -3505.15
        0.00       0.00   -3505.15    1921.64
closed form v^2/4 [g^2, g^2, (g^2, -g g'; -g g', g'^2)]: g^2 v^2/4 = 6393.53, -g g' v^2/4 = -3505.15, g'^2 v^2/4 = 1921.64
```

The numerical matrix agrees with the hand computation entry by entry, and the program confirms that the `(W³, B)` block is singular. Its off-diagonal element is what mixes `W³` and `B`, and is the reason why neither of them is a mass eigenstate.

#### The Mass Eigenstates

Diagonalizing gives the physical vector bosons. The charged ones are usually written as

    W^±_μ = (W¹_μ ∓ iW²_μ)/√2,     m_W = gv/2,

combinations that carry electric charge ±1 (Exercise 12.26). The `(W³, B)` block is diagonalized by a rotation through the *weak mixing angle* `θ_W` (the Weinberg angle):

    Z_μ = cos θ_W W³_μ − sin θ_W B_μ,     m_Z = √(g² + g′²) v/2,
    A_μ = sin θ_W W³_μ + cos θ_W B_μ,     m_A = 0,      tan θ_W = g′/g.

To check the photon: `(sin θ_W, cos θ_W) ∝ (g′, g)`, and the `(W³, B)` block applied to `(g′, g)` gives `(v²/4)(g²g′ − gg′g, −gg′g′ + g′²g) = 0`. A compact form of the result is

    m_W = m_Z cos θ_W.

**Example 12.24** (W, Z and the photon). The program diagonalizes the matrix of Example 12.23 with `numpy.linalg.eigh` and reads off the masses and the eigenvectors of the photon and the `Z`:

```text
--- Example 12.24: W, Z and the photon
inputs alpha(M_Z) = 1/128.9, G_F = 1.1663787e-05 GeV^-2, M_Z = 91.1876 GeV
v = 246.2197 GeV, sin^2 theta_W = 0.2311, g = 0.6495, g' = 0.3561
masses: 0.0000, 79.9596, 79.9596, 91.1876 GeV
photon = 0.4807 W3 + 0.8769 B;  Z = 0.8769 W3 -0.4807 B;  sin theta_W = 0.4807, cos theta_W = 0.8769
```

One massless state (the photon), two degenerate states at `gv/2 = 79.96 GeV` (the `W±`), and one at 91.1876 GeV, which is the input `M_Z` returned unchanged. That last point is a strong check of the whole chain: the inputs `(α, G_F, M_Z)` were turned into `(g, g′, v)` by formulas, the couplings into generators, the generators into a matrix, and an eigenvalue of the matrix gives back `M_Z` to all printed digits. The eigenvectors are exactly the rotation by `θ_W`, with `sin θ_W = 0.4807`.

#### Exercises

**Exercise 12.25.** Find the eigenvalues of the `2 × 2` block `(v²/4)[[g², −gg′], [−gg′, g′²]]` by hand, and show that the massless eigenvector is `(g′, g)/√(g² + g′²)`.

<details><summary>Answer</summary>

The block is `(v²/4) u uᵀ` with `u = (g, −g′)`: a rank-one matrix. Its eigenvalues are 0 (for vectors orthogonal to `u`) and `(v²/4)|u|² = (g² + g′²)v²/4` (for `u` itself). The vector orthogonal to `(g, −g′)` is `(g′, g)`, normalized by `√(g² + g′²)`: `(sin θ_W, cos θ_W)` with `tan θ_W = g′/g`. The `Z` is along `u`, `(cos θ_W, −sin θ_W)`.

</details>

**Exercise 12.26.** Show that `T_± = T₁ ± iT₂` satisfy `[Q, T_±] = ±T_±` with `Q = T₃ + Y`. Explain why this means that `W^±` carry electric charge ±1.

<details><summary>Answer</summary>

`Y` commutes with everything, so `[Q, T_±] = [T₃, T₁ ± iT₂] = iT₂ ± i(−iT₁) = ±(T₁ ± iT₂)`, using `[T₃, T₁] = iT₂` and `[T₃, T₂] = −iT₁`. The charged-current terms of the Lagrangian are `g(W¹T₁ + W²T₂) = (g/√2)(W⁺T₊ + W⁻T₋)`, and an operator that raises `Q` by one unit must be accompanied by a field that carries one unit of charge. The program confirms both commutators numerically.

</details>

### 12.4.2 The Weinberg Angle, the Photon and ρ

#### The Unbroken Charge

Section 12.2.2 found that the doublet vacuum is annihilated by one combination of generators, `Q = T₃ + Y = diag(1, 0)`. The gauge field that couples to `Q` must be massless, because its row of the mass matrix is `Φ₀†{Q, X_b}Φ₀ = (QΦ₀)†X_bΦ₀ + Φ₀†X_b(QΦ₀) = 0`. Which combination is that? Insert `W³ = sin θ_W A + cos θ_W Z` and `B = cos θ_W A − sin θ_W Z` into the neutral part of the covariant derivative:

    gW³T₃ + g′BY = A (g sin θ_W T₃ + g′ cos θ_W Y) + Z (g cos θ_W T₃ − g′ sin θ_W Y).

The photon must couple to `e(T₃ + Y) = eQ`, the same strength for `T₃` and `Y`. That requires

    e = g sin θ_W = g′ cos θ_W.

With this, the `Z` coupling simplifies to `(g/cos θ_W)(T₃ − sin²θ_W Q)`. The weak mixing angle therefore does three jobs: it is the rotation angle of the mass matrix, it relates the electric charge to the two gauge couplings, and it sets the size of the `Z` couplings. This web of relations is what made the theory testable: the angle measured in neutrino scattering by the `Z` must agree with the angle that predicts `m_W/m_Z`.

**Example 12.25** (The photon couples to Q, the Z to T_3 − sin²θ_W Q). The program builds the photon's and the `Z`'s generators from the module's `X_3` and `X_4`:

```text
--- Example 12.25: The photon couples to Q, the Z to T_3 - sin^2 theta_W Q
e = sqrt(4 pi alpha) = 0.31223;  g sin theta_W = 0.31223;  g' cos theta_W = 0.31223
sin theta_W X_3 + cos theta_W X_4 = diag(0.31223, 0.00000) = e Q;  |X_A Phi_0| = 0.0e+00
cos theta_W X_3 - sin theta_W X_4 = (g/cos theta_W)(T_3 - sin^2 theta_W Q): True
```

The photon's generator is `e·diag(1, 0)`: the upper component of the doublet has charge +1 and the lower one, which holds the vev, is neutral. It annihilates `Φ₀` exactly. That is the whole reason the photon stays massless: a vev can only give mass to gauge bosons whose generators move it, and the vacuum carries no electric charge. If it did, the vacuum would be a charged medium, and the photon would be massive everywhere, as it is inside a superconductor.

#### ρ = 1 and Custodial Symmetry

The relation `m_W = m_Z cos θ_W` is usually expressed through the parameter

    ρ = m_W²/(m_Z² cos²θ_W),

which equals 1 at tree level. It is not a coincidence of the doublet's particular vacuum: any other doublet vacuum is a gauge rotation of `Φ₀`, and gives the same masses. Where does it come from? Write the doublet as four real fields, `Φ = (φ₁ + iφ₂, φ₃ + iφ₄)/√2`. Then `Φ†Φ = ½Σφ_i²`, so the Higgs potential has an O(4) symmetry, larger than the gauged `SU(2) × U(1)`. O(4) is locally `SU(2)_L × SU(2)_R`, and the vacuum breaks it to the diagonal SU(2), called *custodial symmetry*. That residual SU(2) rotates `W¹`, `W²` and `W³` into each other, which forces them to have equal masses when `g′ = 0`; switching on `g′` mixes `W³` with `B` in just the way that gives `ρ = 1`. The symmetry is accidental: nothing required it, but a doublet's renormalizable potential cannot avoid it.

Higgs fields in other representations break custodial symmetry. For several multiplets with isospin `T_i`, hypercharge `Y_i` and vevs `v_i` in their neutral components (`T₃ = −Y_i`), the same mass-matrix computation gives

    ρ = Σ_i [T_i(T_i + 1) − Y_i²] v_i² / (2 Σ_i Y_i² v_i²),

which is 1 for doublets (`T = Y = ½`) and also for a few larger multiplets, but not in general. Since measurements put `ρ` within a fraction of a percent of 1 (after the loop corrections of Section 12.4.3), most of the electroweak vev must come from doublets.

**Example 12.26** (ρ = 1 for any doublet vacuum, 1/2 for a triplet). The program draws three random complex doublet vacua of length `v/√2`, then builds a triplet (`T = 1` with the spin-1 matrices of the quantum mechanics book, §9.1.3, and `Y = 1`) with a vev in its `T₃ = −1` component:

```text
--- Example 12.26: rho = 1 for any doublet vacuum, 1/2 for a triplet
  random doublet vacuum (-82.3+49.3j, -129.0+66.8j) GeV: masses 0.0000, 79.9596, 79.9596, 91.1876;  rho = 1.00000000
  random doublet vacuum (+162.0-8.9j, -52.3-35.5j) GeV: masses 0.0000, 79.9596, 79.9596, 91.1876;  rho = 1.00000000
  random doublet vacuum (+134.5+5.7j, +85.7+69.6j) GeV: masses 0.0000, 79.9596, 79.9596, 91.1876;  rho = 1.00000000
  triplet T = 1, Y = 1, vacuum in T_3 = -1, u = 50.0: masses 0.0000, 32.4749, 32.4749, 52.3755;  rho = 0.50000000
```

The random doublets point in arbitrary directions of `C²`, and each one leaves a different combination of generators unbroken, yet the spectrum is the same every time: a massless photon, two `W`s and a `Z`, with `ρ = 1`. The triplet also leaves a massless photon, since its neutral component has `Q = T₃ + Y = 0`, but its `W` is too light relative to its `Z`: `ρ = [2 − 1]/2 = 1/2`, as the formula says. A Higgs sector made mainly of such triplets is excluded.

#### Exercises

**Exercise 12.27.** Show that `Q = T₃ + Y = diag(1, 0)` annihilates `Φ₀`, and explain why that makes the photon massless.

<details><summary>Answer</summary>

`Φ₀ = (0, v/√2)` has `T₃ = −½` and `Y = ½`, so `QΦ₀ = 0`; numerically `|QΦ₀| = 0` exactly. The photon's row of the mass matrix is `Φ₀†{Q, X_b}Φ₀`, and every term contains `QΦ₀` or its conjugate, so it vanishes: the combination of gauge fields coupling to `Q` stays massless. The program finds `|M² A| = 5 × 10⁻¹³ GeV²`, rounding error on entries of order 6000 GeV².

</details>

**Exercise 12.28.** The `Z` couples to a fermion with strength proportional to `T₃ − sin²θ_W Q`. Evaluate this for the left-handed neutrino and electron, the right-handed electron (`T₃ = 0`), and the left-handed up quark, with `sin²θ_W = 0.2311`.

<details><summary>Answer</summary>

`ν_L`: `½ − 0 = +0.5000`. `e_L`: `−½ + 0.2311 = −0.2689`. `e_R`: `0 + 0.2311 = +0.2311`. `u_L`: `½ − (2/3)(0.2311) = +0.3459`. The left- and right-handed electrons couple differently to the `Z`, which is the parity violation of neutral currents, and the near-cancellation in the electron's vector coupling `g_V = T₃ − 2 sin²θ_W Q = −½ + 2 × 0.2311 = −0.038` is why the forward–backward asymmetries at the `Z` pole measure `sin²θ_W` so sensitively.

</details>

**Exercise 12.29.** Use the ρ formula to show that a multiplet with `T = 3` and `Y = 2`, with its vev in the `T₃ = −2` component, also gives `ρ = 1`. Check with `qft.gauge_boson_mass_matrix` and the spin-3 matrices.

<details><summary>Answer</summary>

`[T(T + 1) − Y²]/(2Y²) = (12 − 4)/8 = 1`. The program builds the `7 × 7` spin-3 matrices, puts the vev in the `m = −2` component (neutral, since `Q = −2 + 2 = 0`), and finds a massless photon and `ρ = 1.00000000`. Such a "septet" passes the ρ test at tree level, though it has other problems; the doublet is the simplest representation that works.

</details>

### 12.4.3 Numbers from Three Inputs

The tree-level electroweak theory has three parameters in its gauge sector, `g`, `g′` and `v`, so three measurements fix it, and everything else is a prediction. The three best-measured quantities are the fine-structure constant at the `Z` mass, the Fermi constant from the muon lifetime, and the `Z` mass from the line shape of the `Z` resonance at LEP. This section turns them into the rest.

#### The Fermi Constant and v

At energies far below `m_W`, the exchange of a `W` between two weak currents looks like a contact interaction. The charged-current coupling is `(g/√2)W⁺_μ J^{μ}_− + h.c.`, where for leptons `J^μ_−` contains `ν̄γ^μ(1 − γ⁵)/2 e`. Exchange of a `W` with momentum `q` gives the propagator `−i(g_{μν} − q_μq_ν/m_W²)/(q² − m_W²)`, which at `q² ≪ m_W²` is `ig_{μν}/m_W²`. The resulting four-fermion amplitude has the strength `(g/√2)² /m_W² × (½)²` per pair of `(1 − γ⁵)` currents, and comparing it with Fermi's `(G_F/√2)[ν̄γ^μ(1 − γ⁵)μ][ēγ_μ(1 − γ⁵)ν]` gives

    G_F/√2 = g²/(8m_W²).

With `m_W = gv/2` the coupling cancels, `G_F/√2 = 1/(2v²)`, and

    v = (√2 G_F)^{−1/2}.

The Fermi constant is measured through the muon lifetime, `1/τ_μ = G_F²m_μ⁵/(192π³)` at tree level, times small corrections for the electron mass and for photon emission and exchange. The QED correction factor `1 + (α/2π)(25/4 − π²)` was computed by Kinoshita and Sirlin and by Berman.

**Example 12.27** (The Fermi constant, v and the muon lifetime). The program uses `qft.G_FERMI` (CODATA 2022) and the muon mass from `qft.LEPTON_MASSES_GEV`, with `ħ` converted to GeV s:

```text
--- Example 12.27: The Fermi constant, v and the muon lifetime
G_F = 1.1663787e-05 GeV^-2:  v = (sqrt2 G_F)^(-1/2) = 246.2197 GeV;  g^2/(8 m_W^2) sqrt2 = 1.1663787e-05 GeV^-2
muon: tau = 192 pi^3 hbar/(G_F^2 m_mu^5) = 2.1873 us; with the electron-mass factor 0.999813 and QED factor 0.995796: 2.19699 us; measured 2.19698 us
```

The scale of electroweak symmetry breaking is `v = 246.22 GeV`, and the `W` mass and coupling of Example 12.24 reproduce `G_F` exactly, as they must. The tree-level muon lifetime is 0.44% short; the two corrections bring it to within `10⁻⁵` of the measured 2.19698 μs. That agreement is a consistency check rather than a prediction, because `G_F` is defined by extracting it from this very lifetime with these corrections included (and a small two-loop term). What it shows is that the number `qft.G_FERMI` means what the chapter takes it to mean.

#### Predicting the W Mass

Combine `m_W² = g²v²/4` with `g = e/sin θ_W`, `e² = 4πα` and `v² = 1/(√2G_F)`:

    m_W² = πα/(√2 G_F sin²θ_W).

Then `m_Z = m_W/cos θ_W` gives `m_Z² sin²θ_W cos²θ_W = πα/(√2G_F)`, and with `sin 2θ = 2 sin θ cos θ`

    sin²2θ_W = 4πα/(√2 G_F M_Z²).

Given `α`, `G_F` and `M_Z`, this fixes `θ_W` (taking the root with `sin²θ_W < ½`), then `g`, `g′` and `m_W`. `qft.electroweak_tree_level(alpha_mz)` does exactly this.

Which `α`? The coupling runs (Chapter 11): vacuum polarization by lighter charged particles screens the bare charge, so that the effective `α` grows from `1/137.036` at long distances to about `1/128.9` at the scale `M_Z`. The electroweak relations are applied at that scale, so `α(M_Z)` is the natural input.

**Example 12.28** (Predicting the W mass). The program evaluates the tree-level relations with `α(M_Z) = 1/128.9` and with `α(0)`, and compares with the measured `W` mass, taken as CODATA's ratio `m_W/m_Z = 0.88145` times `M_Z`:

```text
--- Example 12.28: Predicting the W mass
sin^2 2theta_W = 4 pi alpha/(sqrt2 G_F M_Z^2) = 0.7107728
tree level m_W = 79.9596 GeV; measured 0.88145 M_Z = 80.377 GeV (-0.52%)
with alpha(0) = 1/137.036: m_W = 80.94 GeV (+0.70%)
sin^2 theta_W: 0.2311 from the couplings, 1 - m_W^2/m_Z^2 = 0.2230 on shell (CODATA weak mixing angle 0.22305)
```

A theory with three inputs predicts the `W` mass to half a percent: 79.96 GeV against 80.377 GeV. With the low-energy `α` the prediction would be 0.70% high instead. The running of `α` from Chapter 11 therefore moves the prediction by 1.2%, more than the whole remaining discrepancy, and is the largest single correction. The same corrections show up as a mismatch between two definitions of the mixing angle that agree at tree level: 0.2311 from the couplings, and the *on-shell* definition `1 − m_W²/m_Z²`, which with the measured masses is 0.2230 (CODATA's tabulated weak mixing angle is this on-shell value, 0.22305). At tree level the two are identical; the 3.6% difference between them is the size of the loop corrections in this observable.

#### The Top Quark's Shadow

Most of the remaining 0.5% comes from a heavy particle that never appears in the final state: the top quark, through loops in the `W` and `Z` self-energies. Because the top and bottom quarks have very different masses, their loops break custodial symmetry, and they shift ρ by (Veltman's result)

    Δρ = 3G_F m_t²/(8√2 π²).

This grows with the square of the top mass instead of decoupling, a rare exception to the rule that heavy particles have small effects at low energy. It is how precision measurements at LEP pointed to a top quark of about the right mass before the Tevatron discovered it in 1995. Through `m_W² = πα/(√2G_F sin²θ_W (1 − Δr))`, a positive `Δρ` enters the correction `Δr` as `−(cos²θ_W/sin²θ_W)Δρ` and raises the predicted `W` mass.

**Example 12.29** (The top quark's contribution to ρ). With `m_t = 172.6 GeV`, keeping only this leading term in `Δr` and the tree-level angle in its coefficient:

```text
--- Example 12.29: The top quark's contribution to rho
m_t = 172.6 GeV: Delta rho = 3 G_F m_t^2/(8 sqrt2 pi^2) = 0.00934
Delta r = -(cos^2/sin^2) Delta rho = -0.03106  ->  m_W = 80.47 GeV (tree 79.96, measured 80.38)
```

The top quark alone moves the prediction from 0.52% low to about 0.1 GeV high: the right sign and the right size, with a modest overshoot. The rest of the one-loop corrections, including the loops of the Higgs boson itself (which depend only logarithmically on its mass), account for the difference. A full one-loop calculation, with these and the running of `α` treated consistently, agrees with the measured `W` mass within the experimental uncertainties. That is a test of the electroweak theory as a quantum field theory, and it belongs to a second course in quantum field theory.

The Higgs boson itself was discovered at the Large Hadron Collider in 2012, with mass `m_h = 125.2 GeV`. That fixes the last parameter of the scalar sector, `λ = m_h²/(2v²)` (Exercise 12.30). Counting degrees of freedom once more: before symmetry breaking, a complex doublet (4 real fields) and four massless gauge fields (`4 × 2 = 8` polarizations), 12 in all; after it, one Higgs boson (1), three massive vectors `W⁺`, `W⁻`, `Z` (`3 × 3 = 9`) and the photon (2), again 12. Three of the four doublet fields have become the longitudinal polarizations of the `W` and `Z`, and the fourth is the Higgs boson.

#### Exercises

**Exercise 12.30.** Given `m_h = 125.2 GeV`, find the doublet's `λ` and `μ`. Check them by minimizing the O(4) potential with these parameters.

<details><summary>Answer</summary>

`m_h² = 2μ² = 2λv²`, so `λ = m_h²/(2v²) = G_F m_h²/√2 = 0.1293` and `μ = m_h/√2 = 88.53 GeV`. As a real 4-vector the doublet potential is `−½μ²|φ|² + ¼λ|φ|⁴`, so `qft.mexican_hat_minimum(4, 88.53, 0.1293)` lands on `|φ| = 246.2197 GeV`, and the radial eigenvalue of its Hessian (with a step of `10⁻²` GeV, suited to the GeV scale) gives `m_h = 125.2000 GeV`. The self-coupling is small, so the Higgs sector is weakly coupled.

</details>

**Exercise 12.31.** Which value of `1/α`, used as the input of the tree-level relations, would reproduce the measured `m_W = 80.377 GeV`? Interpret the answer.

<details><summary>Answer</summary>

A root finder on `qft.electroweak_tree_level(1/x)["m_w"] = 80.377` gives `1/α = 132.17`, between `1/α(M_Z) = 128.9` and `1/α(0) = 137.036`. No single choice of `α` is "correct" at tree level: the corrections include the running of `α` and the top and Higgs loops, which pull in opposite directions, and only a full one-loop calculation separates them. The tree level is accurate to about 1% whichever reasonable `α` one picks.

</details>

**Exercise 12.32.** Verify the degree-of-freedom count `4 + 8 = 1 + 9 + 2`, and explain why a theory with one Higgs doublet predicts exactly one physical Higgs boson.

<details><summary>Answer</summary>

Both sides are 12. The doublet has 4 real fields; three directions of its vacuum manifold (`dim G − dim H = 4 − 1 = 3`, Example 12.13) are would-be Goldstones, eaten by the three massive vectors, and only the radial direction is left over as a physical particle. A theory with two doublets would have `8 − 3 = 5` physical scalars, among them charged ones; their absence so far is one of the tests of the minimal theory.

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
