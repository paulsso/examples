
## 7.2 The Dirac Lagrangian and Its Plane Waves

With the transformation law in hand, the Dirac field is treated like the scalar field of [Chapter 2](02-classical-fields.md): a Lagrangian, its field equation, Hamiltonian and conserved current, and then the classical solutions in which the quantum field will be expanded.

### 7.2.1 The Lagrangian and the Hamiltonian

The Lagrangian is the simplest Lorentz scalar that is first order in derivatives and quadratic in the field.

#### The Lagrangian and the Field Equation

[§7.1.2](#712-the-spinor-representation-of-the-lorentz-group) offers two scalars, `ψ̄ψ` and `ψ̄γ^μ∂_μψ`. The Dirac Lagrangian density combines them:

    ℒ = ψ̄(iγ^μ∂_μ − m)ψ = ψ̄(i∂̸ − m)ψ.

Treat `ψ` and `ψ̄` as independent, as `φ` and `φ*` were for the complex scalar of [§2.3.3](02-classical-fields.md#233-the-u1-charge-of-the-complex-field). `ℒ` contains no derivative of `ψ̄`, so its Euler–Lagrange equation is `∂ℒ/∂ψ̄ = 0`, which is the Dirac equation `(i∂̸ − m)ψ = 0`. Varying `ψ` gives the adjoint equation `i∂_μψ̄γ^μ + mψ̄ = 0`, the Hermitian conjugate of the first multiplied by `γ⁰`. Unlike the scalar case, the equation is first order, and `ℒ` vanishes on every solution, being `ψ̄` times the field equation.

**Example 7.9** (The field equation from the Lagrangian). For `ψ = u(p, s)e^{−ip·x}`, `i∂̸` becomes `p̸` and the equation is `(p̸ − m)u = 0`; for `ψ = v(p, s)e^{+ip·x}` it is `(p̸ + m)v = 0`. The program checks both, evaluates `ℒ` on shell and with the energy shifted by 0.1 GeV, and applies `iγ^μ∂_μ − m` to the plane wave by central differences with step `h = 10⁻⁴`:

@@OUT 7.9@@

On shell `ℒ` vanishes. Off shell it is `ūγ⁰u δE = u†u δE = 2E δE`: the Lagrangian measures how far the wave is from its equation. The finite-difference residual is `O(h²)`.

#### Canonical Momentum and the Hamiltonian

The momentum conjugate to `ψ` is `π = ∂ℒ/∂(∂₀ψ) = iψ†`. It is not an independent variable but the conjugate field itself, the hallmark of a first-order system, like a Lagrangian `L = iq*q̇ − ωq*q` whose momentum is `iq*`. The Hamiltonian density is

    ℋ = π∂₀ψ − ℒ = ψ̄(−iγ^i∂_i + m)ψ = ψ†(−iα·∇ + βm)ψ,

with `β = γ⁰`, `α_i = γ⁰γ^i`; the time derivatives cancel. `ℋ` is the one-particle Dirac Hamiltonian `h = α·p + βm` of the advanced quantum mechanics book (§12.2.1), sandwiched between `ψ†` and `ψ`. In momentum space `h(p) = γ⁰(γ·p + m)`, with eigenvalues `±E_p`, two of each.

**Example 7.10** (The single-particle Hamiltonian α·p + βm). The program diagonalizes `h(p)` and checks that `u(p, s)` and `v(p, s)` are eigenvectors, the latter of `h(−p)`, because `v(p)e^{+ip·x}` has energy `−E` and momentum `−p`:

@@OUT 7.10@@

The spectrum is `±√2.43 = ±1.558846` GeV, each twice. So the classical `H = ∫ψ†hψ` has no lower bound: the negative half of the spectrum counts with a minus sign. Only the quantum theory, with anticommutators, repairs this ([§7.4.1](#741-mode-expansion-and-the-sign-problem)).

#### The Conserved Current

`ℒ` is unchanged by a constant phase, `ψ → e^{−iα}ψ`, `ψ̄ → e^{iα}ψ̄`. Noether's theorem ([§2.3.1](02-classical-fields.md#231-symmetries-and-conserved-currents)) gives, with `δψ = −iαψ`, the current `(∂ℒ/∂(∂_μψ))δψ/α = ψ̄γ^μψ`:

    j^μ = ψ̄γ^μψ,     ∂_μ j^μ = 0,     Q = ∫d³x ψ†ψ.

Conservation follows from the two field equations, `γ^μ∂_μψ = −imψ` and `∂_μψ̄γ^μ = imψ̄`, whose contributions cancel. The density `j⁰ = ψ†ψ` is positive for every spinor, which is how Dirac's equation escaped the negative densities of Klein–Gordon. After quantization `Q` counts electrons minus positrons ([§7.4.3](#743-spin-statistics-and-causality)), and `e j^μ` is the electromagnetic current of [Chapter 9](09-qed-tree-level.md).

**Example 7.11** (The current of a plane wave). For a plane wave the current is `ūγ^μu`. The program evaluates it for both spins, for `u` and for `v`:

@@OUT 7.11@@

Every one is `2p^μ`: the current of a plane wave points along its four-momentum, with density `2E`. The `v` current is `+2p^μ` too; the charge `−1` of the antiparticle only appears after quantization, through the reordering `bb† = −b†b + …` of [§7.4.1](#741-mode-expansion-and-the-sign-problem).

#### Exercises

**Exercise 7.7.** Derive `ℋ = ψ†(−iα·∇ + βm)ψ` from `ℒ` and `π = iψ†`.

<details><summary>Answer</summary>

`ℋ = π∂₀ψ − ℒ = iψ†∂₀ψ − iψ†γ⁰γ⁰∂₀ψ − iψ̄γ^i∂_iψ + mψ̄ψ`. The first two terms cancel since `(γ⁰)² = 1`, and with `ψ̄ = ψ†γ⁰` the rest is `ψ†(−iγ⁰γ^i∂_i + γ⁰m)ψ = ψ†(−iα·∇ + βm)ψ`.

</details>

**Exercise 7.8.** `ℒ` is not real. Show that `ℒ − ℒ* = i∂_μ(ψ̄γ^μψ)`, so that the action is real for fields that vanish at infinity, and write a manifestly real form.

<details><summary>Answer</summary>

`(ψ̄γ^μ∂_μψ)* = (∂_μψ†)γ^μ†γ⁰ψ = (∂_μψ̄)γ^μψ`, using `γ^μ†γ⁰ = γ⁰γ^μ`. So `ℒ* = −i(∂_μψ̄)γ^μψ − mψ̄ψ` and `ℒ − ℒ* = i∂_μ(ψ̄γ^μψ)`. The form `ℒ_s = (i/2)(ψ̄γ^μ∂_μψ − (∂_μψ̄)γ^μψ) − mψ̄ψ` is real and differs from `ℒ` by a total derivative.

</details>

### 7.2.2 Plane-Wave Spinors u and v

The free field will be a superposition of plane waves, so the spinors that multiply them are needed explicitly.

#### Solving for u

At rest, `(p̸ − m)u = m(γ⁰ − 1)u = 0` says that the lower components vanish: `u(0, s) = √(2m)(χ_s, 0)`, with `χ₀ = (1, 0)` (spin up along `z`) and `χ₁ = (0, 1)`. For a moving particle, boost the rest spinor (Example 7.5) or solve directly. In 2×2 blocks `p̸ = [[E, −σ·p], [σ·p, −E]]`, and the lower row gives the lower block in terms of the upper:

    u(p, s) = ( √(E + m) χ_s ,  (σ·p) χ_s/√(E + m) ).

With `(σ·p)² = E² − m²`, `ūu = (E + m) − (E − m) = 2m` and `u†u = (E + m) + (E − m) = 2E`. The ratio of the lower ("small") to the upper ("large") block is `|p|/(E + m)`, about `v/2` for a slow particle and tending to 1 for a fast one. `dirac_spinor_u` is a direct transcription:

```python
chi = np.eye(2, dtype=complex)[s]
sp = p3[0] * SIGMA_X + p3[1] * SIGMA_Y + p3[2] * SIGMA_Z
return np.concatenate([np.sqrt(e + m) * chi, sp @ chi / np.sqrt(e + m)])
```

**Example 7.12** (The positive-energy spinors). At the test momentum `√(E + m) = 1.5359`. The program prints both spinors and their two inner products:

@@OUT 7.12@@

The invariant `ūu` is `2m = 1.6`, the non-invariant `u†u` is `2E = 3.117691`, both diagonal in the spin label. At `|p|/m = 1.67` the small components are already 57% of the large ones.

#### Negative Frequencies and v

The wave `v e^{+ip·x}` oscillates as `e^{+iEt}`: negative frequency. Its equation `(p̸ + m)v = 0` gives the upper block in terms of the lower, `v = ((σ·p)η_s/√(E + m), √(E + m)η_s)`. The module picks `η₀ = (0, 1)`, `η₁ = (−1, 0)`, so that

    v(p, s) = iγ²u(p, s)*,

the charge conjugate of `u` ([§7.3.2](#732-charge-conjugation-parity-and-chirality)). The normalization is `v̄v = (E − m) − (E + m) = −2m` and `v†v = 2E`, and `ū(p, r)v(p, s) = 0`, because `0 = ū(p̸ + m)v = ū(p̸ − m)v + 2mūv` and `ū(p̸ − m) = 0`.

**Example 7.13** (The negative-energy spinors). The program prints both `v` spinors and checks the normalization, the orthogonality and the relation to `u`:

@@OUT 7.13@@

The large components now sit below. `v(p, 0)` carries `η₀ = (0, 1)`, spin *down*, in its large block, yet it will describe a positron with spin *up* (Example 7.30): a missing spin-down negative-energy electron looks like a spin-up positron, as a missing debt looks like credit.

#### Helicity, Chirality and the Massless Limit

Helicity, the spin along the momentum `Σ·p̂`, commutes with the Hamiltonian (the advanced quantum mechanics book, §12.2.3). Take `χ` an eigenvector of `σ·p̂` with eigenvalue `h = ±1`; then `u = (√(E + m)χ, h|p|χ/√(E + m))`. The Dirac-representation `γ⁵` swaps the two blocks, so `P_Ru` has both blocks equal to `(E + m + h|p|)χ/(2√(E + m))`, and with `(E + m + h|p|)² = 2(E + m)(E + h|p|)` the right-handed fraction is

    |P_R u|²/|u|² = (E + h|p|)/(2E).

For a massless particle `E = |p|`: helicity `+1` is purely right-handed, `−1` purely left-handed, and chirality and helicity coincide. For a massive particle they differ at order `m/E`. This is why `π⁺ → e⁺ν` is suppressed: the weak interaction couples to left-handed chirality only, and the decay needs the "wrong" helicity, which costs a factor of order `m_e²`.

**Example 7.14** (Helicity and chirality). The program builds the helicity spinors at the test momentum, checks that they solve the Dirac equation and are helicity eigenstates, and measures their right-handed fraction; then it evaluates `(E + |p|)/2E` at higher momenta:

@@OUT 7.14@@

At `|p|/m = 1.67`, 93% of the helicity `+1` spinor is right-handed; at `|p|/m = 125`, all but `1.6 × 10⁻⁵`. The wrong-chirality fraction falls like `m²/(4p²)`.

#### Exercises

**Exercise 7.9.** Evaluate `Σ_s u(0, s)ū(0, s)` at rest and interpret it.

<details><summary>Answer</summary>

`u(0, s) = √(2m)(χ_s, 0)` and `ū = √(2m)(χ_s†, 0)`, so the sum is `2m diag(1, 1, 0, 0) = m(1 + γ⁰)`: `2m` times the projector onto the upper, positive-energy components at rest. It is `p̸ + m` at `p = (m, 0)`. The program finds `diag(2, 2, 0, 0)` for `m = 1`.

</details>

**Exercise 7.10.** Show that the wrong-chirality fraction `(E − |p|)/2E` tends to `m²/(4p²)` for `|p| ≫ m`, and evaluate it for an electron of momentum 1 GeV.

<details><summary>Answer</summary>

`E − |p| = m²/(E + |p|) ≈ m²/(2|p|)`, so `(E − |p|)/2E ≈ m²/(4p²)`. For `m_e = 0.51099895` MeV and `|p| = 1` GeV both give `6.528 × 10⁻⁸`, as the program checks.

</details>

### 7.2.3 Spin Sums and Completeness

In most experiments the incoming spins are not prepared and the outgoing ones not measured. The rate is then averaged over initial spins and summed over final ones, and one identity turns that sum into a trace.

#### Completeness Relations

`Σ_s u(p, s)ū(p, s)` is a 4×4 matrix of rank 2, annihilated from the left by `p̸ − m`. So is `p̸ + m`, since `(p̸ − m)(p̸ + m) = p² − m² = 0`. The two agree at rest (Exercise 7.9) and transform alike under boosts, so they are equal:

    Σ_s u(p, s)ū(p, s) = p̸ + m,     Σ_s v(p, s)v̄(p, s) = p̸ − m.

These *completeness relations* (spin sums), divided by `2m`, are the energy projectors `Λ± = (m ± p̸)/2m`: `Λ₊² = (m² + 2mp̸ + p̸²)/4m² = Λ₊` and `Λ₊Λ₋ = (m² − p̸²)/4m² = 0`. As `Σ|n⟩⟨n| = 1` removes a set of states from a formula, the spin sum removes the spinors.

**Example 7.15** (Completeness: the spin sums). `dirac_spin_sum(p3, m, kind)` adds the outer products `u ū` or `v v̄`. The program compares them with `p̸ ± m` at the test momentum and at 50 seeded random momenta and masses, and checks the projectors:

@@OUT 7.15@@

`Λ₊` is idempotent with trace 2: it projects onto the two positive-energy states at momentum `p`.

#### From Spin Sums to Traces

A typical amplitude is `ū(q, r)Γu(p, s)` for some matrix `Γ` (in QED, a `γ^μ`). Its complex conjugate is `ū(p, s)Γ̄u(q, r)` with `Γ̄ = γ⁰Γ†γ⁰`, so the spin-summed square closes into a loop of indices:

    Σ_{r,s} |ū(q, r)Γu(p, s)|² = Tr[(q̸ + m)Γ(p̸ + m)Γ̄].

The spinors are gone; only gammas and momenta remain, and [§7.3.1](#731-the-trace-theorems) evaluates such traces in closed form. This is Casimir's trick, and every cross section of [Chapter 9](09-qed-tree-level.md) and [Chapter 10](10-compton-mott-bhabha.md) is computed with it.

**Example 7.16** (From a spin sum to a trace). Take a scalar vertex `Γ = 1`, as in Yukawa theory, and a second on-shell momentum `q = (E_q, 0.4, 0.1, −1.3)` GeV of the same mass, `E_q = √2.5`. The spin sum should be `Tr[(q̸ + m)(p̸ + m)] = 4(p·q + m²)`. The program computes it from the four explicit spinor products and from the trace, and repeats with `Γ = γ⁰`, for which the trace is `4(2E_pE_q − p·q + m²)`:

@@OUT 7.16@@

The four products add up to the trace formula in every printed digit. A spin-summed rate needs no spinor at all.

#### Exercises

**Exercise 7.11.** Show that `Tr[(p̸ + m)(q̸ + m)] = 4(p·q + m²)`, and evaluate it for the test momentum `p`, `m = 0.8` GeV and the off-shell `q = (2, 0.4, 0.1, −1.3)`.

<details><summary>Answer</summary>

The terms linear in `m` have an odd number of gammas and vanish, so the trace is `Tr p̸q̸ + 4m² = 4(p·q + m²)`. With `p·q = 4.497691` (Example 7.3) it is `4(4.497691 + 0.64) = 20.5508`. The identity does not need `q` on shell.

</details>

**Exercise 7.12.** Show that `Σ_{r,s}|ū(q, r)v(p, s)|² = 4(p·q − m²)` and evaluate it for the two on-shell momenta of Example 7.16.

<details><summary>Answer</summary>

The sum is `Tr[(q̸ + m)(p̸ − m)] = 4p·q − 4m²`. With `p·q = 3.844752` it is `12.819006`, which the program reproduces from the explicit spinors.

</details>
