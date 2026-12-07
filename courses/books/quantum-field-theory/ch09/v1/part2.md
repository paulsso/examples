
## 9.2 Electron–Positron Annihilation into Muons: The Squared Amplitude

The process `e⁻e⁺ → μ⁻μ⁺` is the hydrogen atom of QED calculations: one diagram, no identical particles, nothing inessential. It is also the standard candle of electron–positron colliders, against which other rates are quoted. This sub chapter turns `M = (e²/s)[v̄₂γ^μu₁][ū₃γ_μv₄]` into the spin-averaged `|M|²` three ways, by explicit spinors, by numerical traces and by traces done by hand, and checks that they agree.

### 9.2.1 One Diagram, Sixteen Amplitudes

Each of the four particles has two spin states, so there are `2⁴ = 16` amplitudes. This section sets up the kinematics and computes all sixteen.

#### Kinematics in the Centre-of-Mass Frame

In the centre-of-mass (CM) frame the electron and positron collide head on with equal energies `E = √s/2`. Put the beam along `z`, with the electron moving towards `+z`, and let the muon come out at polar angle `θ` in the `x–z` plane. Then

    p₁ = (E, 0, 0, |p_i|),   p₂ = (E, 0, 0, −|p_i|),
    p₃ = (E, |p_f| sin θ, 0, |p_f| cos θ),   p₄ = (E, −|p_f| sin θ, 0, −|p_f| cos θ),

with `|p_i| = √(E² − m_e²)` and `|p_f| = √(E² − m_μ²)`. This is what `qft.qed_cm_kinematics(sqrt_s, m_in, m_out, theta)` returns. The Mandelstam variables of Chapter 6 are `s = (p₁ + p₂)² = 4E²`, `t = (p₁ − p₃)²` and `u = (p₁ − p₄)²`. Expanding `t`,

    t = m_e² + m_μ² − 2p₁·p₃ = m_e² + m_μ² − 2(E² − |p_i||p_f| cos θ),

and `u` is the same with `cos θ → −cos θ`. Only two are independent, since `s + t + u = 2m_e² + 2m_μ²` (Exercise 9.10): `s` is the squared energy available, `−t` the squared momentum handed from the electron to the muon, `−u` the same for the antimuon.

**Example 9.9** (Kinematics in the centre-of-mass frame). At `√s = 0.5 GeV`, `cos θ = 0.3`, with the physical masses from `qft.LEPTON_MASSES_GEV`:

```text
@@OUT 9.9@@
```

Each `p²` is its particle's squared mass; `t` and `u` are negative, as they must be at physical angles, and the program checks `t` against the closed form.

#### The Spin Table

The module's `qft.dirac_spinor_u(p3, m, s)` and `qft.dirac_spinor_v(p3, m, s)` give Chapter 7's spinors,

    u(p, s) = ( √(E + m) χ_s,  (σ·p) χ_s/√(E + m) ),    v(p, s) = iγ²u(p, s)*,

with `χ₀ = (1, 0)` (spin up along `z`) and `χ₁ = (0, 1)` (spin down). This `v` describes an antiparticle of physical spin `s`, because charge conjugation, `ψ → iγ²ψ*`, swaps particle and antiparticle without turning the spin. `qft.ee_mumu_msq_spinors` forms, for each spin label, the currents `j_e^μ = v̄(p₂)γ^μu(p₁)` and `j_μ^μ = ū(p₃)γ^μv(p₄)`, contracts them and squares; its inner loop is

```python
amp = e**2 / s * (j_e @ METRIC @ j_m)
total += abs(amp) ** 2
```

with `METRIC` lowering one index, and the function returns `total / 4`. The `¼` averages over the four equally likely initial spin states of unpolarized beams; the final spins, which the detector does not measure, are summed. Average over what you do not prepare, sum over what you do not observe.

**Example 9.10** (Sixteen spin amplitudes at 20 GeV). The program prints the full table of `|M|²/e⁴` at `√s = 20 GeV`, `cos θ = 0.6`:

```text
@@OUT 9.10@@
```

Half the table vanishes: the rows with opposite spins along `z` have `J_z = 0`, the pairs that Example 9.7 found cannot annihilate (their entries are of order `m_e²/s ~ 10⁻⁹`). Each surviving row sums to about `2.72 = 2(1 + cos²θ)`, so the average is `1.36` up to a muon-mass term (§9.2.3). How a row splits over its four entries has no simple meaning, since the muon spins are quantized along `z`, not along the flight direction; §9.3.2 redoes the table with helicities. The spin sum, unlike a single entry, is a Lorentz scalar, and the program checks that it is unchanged when all four momenta are boosted, a useful test of any amplitude code.

#### Exercises

**Exercise 9.10.** Prove `s + t + u = m₁² + m₂² + m₃² + m₄²` for any `1 + 2 → 3 + 4`, using `p₄ = p₁ + p₂ − p₃`.

<details><summary>Answer</summary>

`s + t + u = (p₁ + p₂)² + (p₁ − p₃)² + (p₁ − p₄)² = 3m₁² + m₂² + m₃² + m₄² + 2p₁·(p₂ − p₃ − p₄)`. With `p₃ + p₄ = p₁ + p₂`, the last term is `2p₁·(−p₁) = −2m₁²`, which leaves `m₁² + m₂² + m₃² + m₄²`.

</details>

**Exercise 9.11.** Why is the spin-averaged `|M|²` `¼Σ|M|²` and not `(1/16)Σ|M|²`? What would you compute for a polarized beam of electrons, all with spin up along `z`, colliding with unpolarized positrons?

<details><summary>Answer</summary>

The `¼` is the probability of each initial spin state. The final spins are not averaged, because each final state is a separate outcome and their probabilities add. With polarized electrons, the electron spin is fixed: `½Σ_{s₂,s₃,s₄}|M(up, s₂, s₃, s₄)|²`. In Example 9.10 that is half the first two rows' sum, `½(2.72 + 0) = 1.36`; at this energy only the positron spin up contributes.

</details>

### 9.2.2 Spin Sums and Traces

Sixteen amplitudes are easy for a computer but give numbers, not formulas, and grow fast with more legs. The **trace technique** (Casimir's trick) does the spin sum once and for all.

#### Closing the Spinor Chains into Traces

Write `M = (e²/s) a^μ b_μ` with `a^μ = v̄₂γ^μu₁` and `b_μ = ū₃γ_μv₄`. The complex conjugate of a chain is the reversed chain, because `(v̄₂γ^μu₁)* = u₁†γ^{μ†}γ⁰†v₂ = ū₁γ^μv₂`, using `γ^{μ†} = γ⁰γ^μγ⁰`. So

    |M|² = (e⁴/s²) [v̄₂γ^μu₁][ū₁γ^νv₂] [ū₃γ_μv₄][v̄₄γ_νu₃].

Write out the spinor indices of the first pair: `v̄₂_a γ^μ_{ab} u₁_b ū₁_c γ^ν_{cd} v₂_d`. Summing over the electron spin `s₁` replaces `u₁_b ū₁_c` by `(p̸₁ + m_e)_{bc}`, by the **completeness relation**

    Σ_s u(p, s)ū(p, s) = p̸ + m,   Σ_s v(p, s)v̄(p, s) = p̸ − m.

Summing over `s₂` replaces `v₂_d v̄₂_a` by `(p̸₂ − m_e)_{da}`. The indices now run in a closed loop, `a → b → c → d → a`, and a closed loop of matrix indices is a trace:

    Σ_{s₁,s₂} [v̄₂γ^μu₁][ū₁γ^νv₂] = Tr[(p̸₂ − m_e)γ^μ(p̸₁ + m_e)γ^ν].

The muon chain closes the same way. With the `¼` average,

    ¼Σ|M|² = (e⁴/4s²) Tr[(p̸₂ − m_e)γ^μ(p̸₁ + m_e)γ^ν] Tr[(p̸₃ + m_μ)γ_μ(p̸₄ − m_μ)γ_ν].

A sum over spin states has become a product of known 4 × 4 matrices: rather than counting votes ballot by ballot, we read the total off a tally sheet, and the completeness relation is that sheet.

**Example 9.12** (Completeness relations). The program checks both relations with `qft.dirac_spin_sum` for `m = 0.7` and an arbitrary momentum:

```text
@@OUT 9.12@@
```

The sign in `p̸ − m` comes from `v̄v = −2m` and is the commonest sign error in hand calculations. `qft.ee_mumu_msq_traces` builds exactly these matrices:

```python
a = feynman_slash(p2) - m_e * one
b = feynman_slash(p1) + m_e * one
c = feynman_slash(p3) + m_mu * one
d = feynman_slash(p4) - m_mu * one
le = np.array([[np.trace(a @ g[m] @ b @ g[n]) for n in range(4)] for m in range(4)])
lm = np.array([[np.trace(c @ g[m] @ d @ g[n]) for n in range(4)] for m in range(4)])
```

and contracts `le^{μν}` with `lm_{μν}`.

#### The Trace Theorems

The traces by hand need a few identities, all from the Clifford algebra `{γ^μ, γ^ν} = 2g^{μν}` (the advanced quantum mechanics book, §12.2.1) and the cyclicity of the trace:

- `Tr 1 = 4`.
- The trace of an odd number of γ-matrices vanishes. Insert `1 = γ⁵γ⁵`, move one `γ⁵` through the `n` matrices (each move gives `−1`, since `γ⁵` anticommutes with every `γ^μ`), and use cyclicity to bring it back: `Tr(γ^{μ₁}…γ^{μ_n}) = (−1)ⁿ Tr(γ^{μ₁}…γ^{μ_n})`, so the trace is zero for odd `n`.
- `Tr γ^μγ^ν = 4g^{μν}`. By cyclicity `Tr γ^μγ^ν = Tr γ^νγ^μ = ½Tr{γ^μ, γ^ν} = g^{μν} Tr 1`.
- `Tr γ^μγ^νγ^ργ^σ = 4(g^{μν}g^{ρσ} − g^{μρ}g^{νσ} + g^{μσ}g^{νρ})`. Anticommute `γ^μ` step by step to the right end, picking up `2g^{μν}γ^ργ^σ − 2g^{μρ}γ^νγ^σ + 2g^{μσ}γ^νγ^ρ` and finally `−γ^νγ^ργ^σγ^μ`, whose trace equals minus the original by cyclicity. Exercise 9.13 fills in the steps.
- With `γ⁵ = iγ⁰γ¹γ²γ³` and `ε^{0123} = +1`: `Tr γ⁵ = 0`, `Tr γ^μγ^νγ⁵ = 0`, and `Tr γ^μγ^νγ^ργ^σγ⁵ = −4iε^{μνρσ}`.

The sign of the last identity depends on two conventions, the definition of `γ⁵` and the sign of `ε^{0123}`, and textbooks differ on both, so the printed sign of this formula varies from book to book for the same physics. Before borrowing a `γ⁵` trace from another book, check its conventions; a numerical check settles the sign for whatever conventions a program uses.

**Example 9.13** (The trace theorems, with γ⁵). The program evaluates every trace of two, three and four Dirac-representation γ-matrices, and all 256 traces with `γ⁵`, against the formulas:

```text
@@OUT 9.13@@
```

The `γ⁵` trace is not needed in pure QED, which does not distinguish left from right; it appears with the weak interaction (§9.4.2), and it is where parity violation lives in a trace calculation.

#### Contracting the Two Tensors

Now do the electron trace by hand. Expand `(p̸₂ − m)γ^μ(p̸₁ + m)γ^ν` into four terms. The terms with one `m` have three γ-matrices and trace to zero. The others give

    Tr[p̸₂γ^μp̸₁γ^ν] − m² Tr[γ^μγ^ν] = 4(p₂^μp₁^ν − g^{μν}(p₂·p₁) + p₂^νp₁^μ) − 4m²g^{μν},

so the **electron tensor** is

    L_e^{μν} = 4[p₂^μp₁^ν + p₁^μp₂^ν − g^{μν}(p₁·p₂ + m_e²)],

and the muon tensor is the same with `p₁, p₂, m_e → p₃, p₄, m_μ` (and indices lowered). Both are symmetric, and both are conserved: `q_μL_e^{μν} = 0` with `q = p₁ + p₂` (Exercise 9.14), the Ward identity again. The contraction of two such tensors, `4[a^μb^ν + b^μa^ν − g^{μν}(a·b + m²)]` and `4[c_μd_ν + d_μc_ν − g_{μν}(c·d + M²)]`, takes four lines. Using `g^{μν}g_{μν} = 4`:

    16[ 2(a·c)(b·d) + 2(a·d)(b·c) − 2(a·b)(c·d + M²) − 2(a·b + m²)(c·d) + 4(a·b + m²)(c·d + M²) ]
      = 32[ (a·c)(b·d) + (a·d)(b·c) + M²(a·b) + m²(c·d) + 2m²M² ].

With `a = p₂`, `b = p₁`, `c = p₃`, `d = p₄`, `m = m_e` and `M = m_μ`, and the prefactor `e⁴/(4s²)`,

    ¼Σ|M|² = (8e⁴/s²)[(p₁·p₃)(p₂·p₄) + (p₁·p₄)(p₂·p₃) + m_μ²(p₁·p₂) + m_e²(p₃·p₄) + 2m_e²m_μ²].

This is the **dot-product formula**. Dropping the electron mass, which is negligible at any collider energy, leaves the form quoted in most textbooks, `(8e⁴/s²)[(p₁·p₃)(p₂·p₄) + (p₁·p₄)(p₂·p₃) + m_μ²(p₁·p₂)]`.

**Example 9.14** (Two tensors and their contraction). At `√s = 0.5 GeV`, `cos θ = 0.3`, the program compares the numerical traces with the closed-form tensors, and the full contraction with the bracket:

```text
@@OUT 9.14@@
```

Each tensor has dimension GeV² and the contraction GeV⁴; the `1/s²` makes `|M|²` dimensionless, as a `2 → 2` amplitude must be (Chapter 6).

#### Exercises

**Exercise 9.13.** Fill in the steps of the four-γ trace: show that `γ^μγ^νγ^ργ^σ = 2g^{μν}γ^ργ^σ − 2g^{μρ}γ^νγ^σ + 2g^{μσ}γ^νγ^ρ − γ^νγ^ργ^σγ^μ`, then take the trace.

<details><summary>Answer</summary>

Use `γ^μγ^α = 2g^{μα} − γ^αγ^μ` three times, moving `γ^μ` one place to the right each time. Taking the trace and using `Tr(γ^νγ^ργ^σγ^μ) = Tr(γ^μγ^νγ^ργ^σ)` gives `2Tr(γ^μγ^νγ^ργ^σ) = 2g^{μν}·4g^{ρσ} − 2g^{μρ}·4g^{νσ} + 2g^{μσ}·4g^{νρ}`, which is the theorem.

</details>

**Exercise 9.14.** Show that `q_μL_e^{μν} = 0` for `q = p₁ + p₂`, using only `p₁² = p₂² = m_e²`.

<details><summary>Answer</summary>

`q_μL_e^{μν}/4 = (q·p₂)p₁^ν + (q·p₁)p₂^ν − q^ν(p₁·p₂ + m²)`. With `q·p₂ = p₁·p₂ + m²` and `q·p₁ = m² + p₁·p₂`, this is `(p₁·p₂ + m²)(p₁^ν + p₂^ν − q^ν) = 0`.

</details>

**Exercise 9.15.** Verify the sign `Tr γ⁰γ¹γ²γ³γ⁵ = −4i` printed in Example 9.13 without any matrices, using only `γ⁵ = iγ⁰γ¹γ²γ³` and `(γ⁵)² = 1`.

<details><summary>Answer</summary>

`γ⁰γ¹γ²γ³ = −iγ⁵`, so `Tr(γ⁰γ¹γ²γ³γ⁵) = −i Tr(γ⁵γ⁵) = −i Tr 1 = −4i`. With `ε^{0123} = +1` this is `−4iε^{0123}`, the sign of the trace theorem in this book's convention.

</details>

### 9.2.3 Three Methods, One Number

We now have three independent routes to one number.

#### Spinors, Traces and the Dot-Product Formula

The three share almost nothing: the spinor sum never forms `p̸ ± m`, the traces never see a spinor, and the formula uses only four-vectors. A wrong normalization, a sign in `Σvv̄` or a misplaced metric would make one disagree with the other two.

**Example 9.15** (Three methods, one number). The program compares the three at three energies: just above the muon pair threshold (`√s = 0.22 GeV`, while `2m_μ = 0.2113 GeV`), at an intermediate energy, and at 20 GeV, with both masses kept everywhere:

```text
@@OUT 9.15@@
```

The columns agree to 12 digits. Near threshold the value at `cos θ = −0.7` is 1.96, not `1 + cos²θ = 1.49`: slow muons are emitted nearly isotropically (§9.3.3).

#### The Massless Limit

At energies far above both masses, drop `m_e` and `m_μ`. Then `s = 2p₁·p₂ = 2p₃·p₄`, `t = −2p₁·p₃ = −2p₂·p₄` and `u = −2p₁·p₄ = −2p₂·p₃`, so `p₁·p₃ = p₂·p₄ = −t/2` and `p₁·p₄ = p₂·p₃ = −u/2`, and the dot-product formula becomes

    ¼Σ|M|² = (8e⁴/s²)[t²/4 + u²/4] = 2e⁴(t² + u²)/s².

This is `qft.ee_mumu_msq_massless`. In the CM frame with massless particles, `t = −(s/2)(1 − cos θ)` and `u = −(s/2)(1 + cos θ)`, so

    t² + u² = (s²/4)[(1 − cos θ)² + (1 + cos θ)²] = (s²/2)(1 + cos²θ),

and

    ¼Σ|M|² = e⁴(1 + cos²θ).

The energy has dropped out: without masses QED has no scale.

How good is the massless limit at 20 GeV? With the muon mass kept and the electron mass dropped, the exact result in the CM frame is (Exercise 9.16)

    ¼Σ|M|²/e⁴ = 1 + r + (1 − r)cos²θ = (1 + cos²θ) + r sin²θ,   r = 4m_μ²/s.

The correction `r sin²θ` is positive. But a subtlety appears if one feeds the *massive* `t` and `u` into the massless formula, a common shortcut: with `t, u = m_μ² − (s/2)(1 ∓ β cos θ)` and `β² = 1 − r`, `2(t² + u²)/s² = (1 − r/2)² + (1 − r)cos²θ`, which falls *below* `1 + cos²θ` by about `r(1 + cos²θ)`. The shortcut therefore misses the exact answer by about `2r`, twice the size of the mass correction it was meant to neglect, with the opposite sign.

**Example 9.16** (The massless limit and its mass corrections). At `√s = 20 GeV`, `cos θ = 0.6`:

```text
@@OUT 9.16@@
```

Each difference matches its formula, up to electron-mass terms of order `m_e²/s ~ 10⁻⁹` and terms of order `r²`. The effects are far below any measurement; the lesson is bookkeeping: the massless formula belongs to massless kinematics, and evaluating it on massive kinematics mixes orders. The program also checks that massless `t` and `u` give `1 + cos²θ` exactly.

#### Exercises

**Exercise 9.16.** Starting from the dot-product formula with `m_e = 0`, derive `¼Σ|M|²/e⁴ = 1 + r + (1 − r)cos²θ` in the CM frame.

<details><summary>Answer</summary>

With `E = √s/2`, `|p_f| = βE`: `p₁·p₂ = s/2`, `p₁·p₃ = p₂·p₄ = E²(1 − β cos θ)`, `p₁·p₄ = p₂·p₃ = E²(1 + β cos θ)`. The bracket is `E⁴[(1 − βc)² + (1 + βc)²] + m_μ²s/2 = E⁴(2 + 2β²c²) + m_μ²s/2`. With `E⁴ = s²/16` and `8/s²` in front: `(1 + β²c²) + 4m_μ²/s = 1 + r + (1 − r)c²`.

</details>

**Exercise 9.17.** Estimate the size of the electron-mass terms in the dot-product formula at `√s = 20 GeV`, and explain why Example 9.15 can still distinguish all three methods to 12 digits.

<details><summary>Answer</summary>

They are of relative order `m_e²/s = (0.000511/20)² ≈ 6.5 × 10⁻¹⁰`. The three methods keep `m_e` exactly, so they agree with each other to rounding (`10⁻¹⁵`), far more precisely than the size of the terms. The comparison tests the algebra, not the approximation.

</details>
