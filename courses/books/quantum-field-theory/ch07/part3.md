
## 7.3 Traces and Discrete Symmetries

Spin sums turn rates into traces of gamma matrices. This sub chapter derives the trace theorems from the Clifford algebra alone, and then the three discrete operations on spinors: charge conjugation, parity and chirality.

### 7.3.1 The Trace Theorems

Every trace of gammas reduces, by the Clifford algebra and cyclicity, to products of the metric.

#### Odd Traces Vanish

`Tr 1 = 4`, the dimension of spinor space. For a product of an odd number `n` of gammas, insert `1 = (γ⁵)²` in front, anticommute one `γ⁵` through all `n` gammas, and bring it back to the front by cyclicity:

    Tr(γ^{μ₁}⋯γ^{μ_n}) = Tr(γ⁵γ⁵γ^{μ₁}⋯γ^{μ_n}) = (−1)ⁿ Tr(γ⁵γ^{μ₁}⋯γ^{μ_n}γ⁵) = (−1)ⁿ Tr(γ^{μ₁}⋯γ^{μ_n}).

For odd `n` the trace equals minus itself and vanishes. In a trace such as `Tr[(q̸ + m)Γ(p̸ + m)Γ̄]`, every term with an odd number of gammas can be dropped on sight.

**Example 7.17** (Tr 1 = 4 and the odd traces). The program evaluates every trace of one, three and five gammas, 4 + 64 + 1024 index combinations, and repeats the three-gamma case in the Weyl representation:

@@OUT 7.17@@

All 1092 odd traces vanish, in either representation.

#### Two and Four Gammas

By cyclicity `Tr γ^μγ^ν = ½Tr{γ^μ, γ^ν} = 4g^{μν}`. For four, anticommute `γ^μ` to the right step by step with `γ^μγ^α = 2g^{μα} − γ^αγ^μ`:

    γ^μγ^νγ^ργ^σ = 2g^{μν}γ^ργ^σ − 2g^{μρ}γ^νγ^σ + 2g^{μσ}γ^νγ^ρ − γ^νγ^ργ^σγ^μ.

The last term has the same trace as the left side, so

    Tr γ^μγ^νγ^ργ^σ = 4(g^{μν}g^{ρσ} − g^{μρ}g^{νσ} + g^{μσ}g^{νρ}).

It is a sum over the three ways of pairing four indices, the crossed pairing `(μρ)(νσ)` with a minus sign. Six gammas give `5 × 3 = 15` pairings (Exercise 7.14): this is Wick's theorem of [§5.2.2](05-feynman-diagrams.md#522-the-theorem-and-its-proof) again, a trace is a sum over contractions. Contracted with momenta, `Tr p̸q̸ = 4p·q`.

**Example 7.18** (Two and four gammas). The program checks both formulas for every index combination, counts the non-zero four-gamma traces, and evaluates `Tr p̸q̸` for the on-shell momenta of Example 7.16:

@@OUT 7.18@@

Only 40 of the 256 are non-zero: the 4 with all indices equal and the `3 × 12` in which two different indices each appear twice. An index that appears an odd number of times kills the trace.

#### Contraction Identities

When a gamma index is summed against another in the same product, the product simplifies without a trace. From `{γ^μ, γ^ν} = 2g^{μν}` and `g^μ_μ = 4`,

    γ^μγ_μ = 4,     γ^μp̸γ_μ = −2p̸,     γ^μp̸q̸γ_μ = 4p·q,     γ^μp̸q̸k̸γ_μ = −2k̸q̸p̸.

The second is `γ^μ(2p_μ − γ_μp̸) = 2p̸ − 4p̸`; each later one follows by anticommuting one more slash past `γ_μ`. Photon exchange produces exactly these strings, the propagator's `g_{μν}` contracting the `γ^μ` and `γ^ν` of two vertices ([Chapter 9](09-qed-tree-level.md)).

**Example 7.19** (Contraction identities). With a third vector `k = (0.9, 0.2, 0.5, −0.4)`, the program forms each sum `Σ_μ γ^μ⋯γ_μ` explicitly:

@@OUT 7.19@@

The reversed order in the last identity, `p̸q̸k̸ → k̸q̸p̸`, is easy to forget.

#### Traces with γ⁵ and the Sign of ε

`γ⁵` is a product of four different gammas, so `Tr γ⁵ = 0`, and `Tr γ^μγ^νγ⁵ = 0` because at least two indices appear once. The first non-zero trace has four more gammas, and it must be totally antisymmetric in their indices:

    Tr γ^μγ^νγ^ργ^σγ⁵ = −4iε^{μνρσ},     ε^{0123} = +1,     γ⁵ = iγ⁰γ¹γ²γ³.

One case fixes the coefficient: `γ⁰γ¹γ²γ³ = −iγ⁵`, so `Tr γ⁰γ¹γ²γ³γ⁵ = −i Tr(γ⁵)² = −4i`. Books differ on the sign of `ε^{0123}` and sometimes on that of `γ⁵`, and a sign slip here reverses every parity-violating term computed with it. The safe habit is to evaluate the `0123` case directly in the convention in use. Lowering all four indices flips the sign, `ε_{0123} = −ε^{0123}`, since three of the four lowerings bring a minus sign.

**Example 7.20** (Traces with γ⁵ and the sign of ε). The program checks the vanishing traces, all 256 four-gamma `γ⁵` traces against the Levi-Civita symbol computed by counting inversions, the `0123` case directly, and the Weyl representation:

@@OUT 7.20@@

The sign belongs to the convention, not to the representation.

#### Exercises

**Exercise 7.13.** Show that `Tr(γ^μp̸γ_μq̸) = −8p·q` and evaluate it for the momenta of Example 7.16.

<details><summary>Answer</summary>

`γ^μp̸γ_μ = −2p̸`, so the trace is `−2Tr p̸q̸ = −8p·q = −8 × 3.844752 = −30.758012`, as the program finds.

</details>

**Exercise 7.14.** How many terms does the trace of six gammas have? Check one case.

<details><summary>Answer</summary>

Pair the first index with any of the other five, then the first remaining index with any of the three left, then the last two: `5 × 3 × 1 = 15` pairings, each a product of three metrics with the sign of its crossings, times 4. For `Tr γ⁰γ⁰γ¹γ¹γ²γ²` only the adjacent pairing survives, `4g^{00}g^{11}g^{22} = +4`, as the program finds.

</details>

**Exercise 7.15.** Evaluate `Tr γ_0γ_1γ_2γ_3γ⁵`, with all indices lowered, in this chapter's convention.

<details><summary>Answer</summary>

`γ_0 = γ⁰` and `γ_i = −γ^i`, so `γ_0γ_1γ_2γ_3 = −γ⁰γ¹γ²γ³` and the trace is `+4i`. Written as `−4iε_{0123}`, this needs `ε_{0123} = −1`, consistent with lowering four indices of `ε^{0123} = +1`.

</details>

### 7.3.2 Charge Conjugation, Parity and Chirality

Three discrete operations act on spinors: exchanging particle and antiparticle, reflecting space, and splitting a spinor into left- and right-handed parts.

#### Charge Conjugation

Couple the field to a potential with charge `q`, `(iγ^μ(∂_μ + iqA_μ) − m)ψ = 0` ([Chapter 9](09-qed-tree-level.md) fixes the sign conventions; only the flip matters here). The complex conjugate, `(−iγ^{μ*}(∂_μ − iqA_μ) − m)ψ* = 0`, has the opposite charge but the wrong matrices, `−γ^{μ*}`. In the Dirac representation `γ⁰`, `γ¹`, `γ³` are real and anticommute with `γ²`, while `γ²` is imaginary, `γ^{2*} = −γ²`; in every case `γ²γ^{μ*} = −γ^μγ²`. Multiplying by `iγ²` and writing `γ²ψ* = −iψ^c` gives

    (iγ^μ(∂_μ − iqA_μ) − m)ψ^c = 0,     ψ^c = iγ²ψ* = Cψ̄^T,     C = iγ²γ⁰.

`ψ^c` obeys the Dirac equation with the opposite charge. The matrix `C` satisfies `Cγ^{μT}C⁻¹ = −γ^μ`; since `γ⁰` and `γ²` are symmetric, `C^T = iγ⁰γ² = −C`, and `C² = −γ²γ⁰γ²γ⁰ = (γ²)²(γ⁰)² = −1`. On plane waves, conjugation turns `u(p, s)e^{−ip·x}` into `iγ²u*e^{+ip·x} = v(p, s)e^{+ip·x}`: a positive-energy electron wave becomes the negative-frequency wave that, after quantization, describes the positron. That is why the module defines `v` through `iγ²u*`.

**Example 7.21** (Charge conjugation). The program builds `C`, checks its properties, and applies `ψ → iγ²ψ*` to the spinors in both directions:

@@OUT 7.21@@

Conjugation maps `u(p, s)` to `v(p, s)` and back with the same label `s`. In the quantized field it exchanges `a_p^s` and `b_p^s`: electron and positron of the same momentum and spin.

#### Parity

Under `x → −x` the field must transform as `ψ(t, x) → Pψ(t, −x)` with a matrix `P` that commutes with `γ⁰` and anticommutes with `γ^i`, so that the Dirac equation survives `∂_i → −∂_i`. `γ⁰` does both, so `P = η_Pγ⁰` with a phase `η_P`. On the spinors `γ⁰` flips the sign of the lower block, which is the sign of `σ·p`:

    γ⁰u(p, s) = u(−p, s),     γ⁰v(p, s) = −v(−p, s).

Parity reverses the momentum and keeps the spin, as it should for an axial vector, and the extra sign for `v` means that a fermion and its antiparticle have *opposite intrinsic parity*. This is observable: ground-state positronium (`l = 0`) has parity `−1`, which fixes the relative polarization of the two photons it decays into. Bilinears sort themselves by parity: `ψ̄ψ` is a scalar, `ψ̄iγ⁵ψ` a pseudoscalar.

**Example 7.22** (Parity). The program checks the spinor relations, and the scalar and pseudoscalar bilinears of a generic spinor `ψ = (1, 0.5i, −0.3, 0.2)` under `ψ → γ⁰ψ`:

@@OUT 7.22@@

The pseudoscalar flips sign because `γ⁰` anticommutes with `γ⁵`; a Yukawa coupling `gφψ̄iγ⁵ψ` conserves parity only if `φ` is a pseudoscalar, like the pion.

#### Chirality and the Weak Interaction

Split `ψ = ψ_L + ψ_R` with `ψ_{L,R} = P_{L,R}ψ`. Because `P_Lγ⁰ = γ⁰P_R`, the adjoint of a left-handed spinor projects on the right, `ψ̄_L = ψ̄P_R`, and

    ψ̄γ^μψ = ψ̄_Lγ^μψ_L + ψ̄_Rγ^μψ_R,     ψ̄ψ = ψ̄_Lψ_R + ψ̄_Rψ_L.

The kinetic term and every vector coupling, the photon's included, keep the chiralities apart; only the mass term connects them. A massless Dirac field is two independent Weyl fields. In the Weyl representation `p̸ = [[0, p·σ], [p·σ̄, 0]]` with `σ^μ = (1, σ)`, `σ̄^μ = (1, −σ)`, and the massless equation splits into `(p·σ̄)ψ_L = 0` and `(p·σ)ψ_R = 0`. The weak interaction uses only `ψ̄γ^μP_Lψ = ψ̄_Lγ^μψ_L`, the "V − A" current, which is why it violates parity maximally. A mass term is the mirror a particle needs to turn from left- into right-handed.

**Example 7.23** (Chirality blocks of the bilinears). A bilinear `ψ̄Γψ = ψ†γ⁰Γψ` couples `ψ_L` to `ψ_R` through the block `P_Lγ⁰ΓP_R`. The program measures the largest entry of each block for `Γ = γ^μ` and `Γ = 1`, checks the V − A current, and the block structure of a massless `p̸` in the Weyl representation:

@@OUT 7.23@@

The vector current has no left–right block and the mass term no left–left block. The massless `p̸` for `k = (1, 0, 0, 1)` has a two-dimensional null space: one left- and one right-handed solution.

#### Exercises

**Exercise 7.16.** Show that `ψ̄iγ⁵ψ` is real and that it changes sign under `ψ → γ⁰ψ`.

<details><summary>Answer</summary>

`(ψ†γ⁰iγ⁵ψ)* = −iψ†γ⁵γ⁰ψ = iψ†γ⁰γ⁵ψ`, using `γ⁵γ⁰ = −γ⁰γ⁵`, so it equals its conjugate. Under `ψ → γ⁰ψ`, `ψ̄ → ψ̄γ⁰`, and `ψ̄γ⁰iγ⁵γ⁰ψ = −ψ̄iγ⁵ψ`.

</details>

**Exercise 7.17.** Derive the Weyl equations `iσ̄^μ∂_μψ_L = 0` and `iσ^μ∂_μψ_R = 0` from the massless Dirac equation in the Weyl representation, and find the helicity of a left-handed plane wave.

<details><summary>Answer</summary>

In the Weyl representation `γ^μ = [[0, σ^μ], [σ̄^μ, 0]]` and `ψ = (ψ_L, ψ_R)`, so `iγ^μ∂_μψ = (iσ^μ∂_μψ_R, iσ̄^μ∂_μψ_L)`, and with `m = 0` each block vanishes separately. For `ψ_L ∝ e^{−ip·x}` the equation is `(E + σ·p)ψ_L = 0`; with `E = |p|`, `σ·p̂ = −1`: negative helicity.

</details>
