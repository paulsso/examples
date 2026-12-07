## 3.3 Fock Space and Particles

This sub chapter builds the space of states. It needs only the commutators and a lowest state, and yields the vacuum, single particles with a Lorentz-invariant normalization, and many-particle states symmetric under exchange.

### 3.3.1 The Vacuum and One-Particle States

The vacuum is the state with no quanta in any mode. It is not, however, a state in which the field is zero.

#### The Vacuum Is Not Empty

Define the vacuum `|0⟩` by `a_p|0⟩ = 0` for every `p`, with `⟨0|0⟩ = 1`. Since every `a_p†a_p` is non-negative, it is the state of lowest energy. On the chain it is the product of the normal-mode ground states, a Gaussian

    ψ₀(φ) ∝ exp(−½ Σ_k ω_k Q_k²) = exp(−½ φᵀ√K φ),

with `√K = O diag(ω_k) Oᵀ`. The field averages to zero but fluctuates: `⟨Q_kQ_l⟩ = δ_kl/(2ω_k)`, and with `φ_i = Σ_k O_ikQ_k`,

    ⟨0|φ_iφ_j|0⟩ = Σ_k O_ik O_jk / (2ω_k) = ½ (K^{−1/2})_ij.

The vacuum is a mattress with nobody lying on it: no spring is pushed on average, yet every spring jiggles, and coupled neighbours jiggle together.

**Example 3.11** (Vacuum fluctuations of the chain). The program evaluates `⟨0|φ_iφ_j|0⟩` in the ground-state vector of Example 3.4, with `φ_j = (b_j + b_j†)/√(2Ω)`, and compares it with `½K^{−1/2}`:

```text
--- Example 3.11: Vacuum fluctuations of the chain
<0|phi_i phi_j|0> from the 1728-state ground vector:
   +0.407747 +0.135299 +0.054193
   +0.135299 +0.461940 +0.135299
   +0.054193 +0.135299 +0.407747
(1/2) K^(-1/2) = sum_k O_ik O_jk/(2 omega_k):
   +0.407747 +0.135299 +0.054193
   +0.135299 +0.461940 +0.135299
   +0.054193 +0.135299 +0.407747
uncoupled sites: <phi_j^2> = 1/(2 Omega) = 0.353553
```

The brute-force vacuum and the formula agree to six digits. Coupling raises each site's fluctuation above the uncoupled `1/(2√2) = 0.353553`, because every site shares in the soft mode's large spread `1/(2ω_1)`. The end sites are less correlated (0.054) than neighbours (0.135): vacuum fluctuations are correlated over a finite distance. In the continuum,

    ⟨0|φ(x)φ(y)|0⟩ = ∫ d³p/(2π)³ e^{ip·(x − y)} / (2E_p),

which falls off like `e^{−m|x − y|}` and becomes the propagator of Chapter 4. At `x = y` it diverges (Exercise 3.21): only field values averaged over a region have finite fluctuations, a first sign that a quantum field is too rough to evaluate at a point.

#### One-Particle States and Their Normalization

A *one-particle state* of momentum `p` is

    |p⟩ = √(2E_p) a_p†|0⟩.

It satisfies `H|p⟩ = E_p|p⟩` (after normal ordering, §3.4.1) and `P|p⟩ = p|p⟩`, because `[a_q†a_q, a_p†] = (2π)³δ³(p − q)a_p†`. Its normalization follows from the commutator,

    ⟨p|q⟩ = 2√(E_pE_q) ⟨0|a_pa_q†|0⟩ = 2E_p (2π)³ δ³(p − q).

The factor `√(2E_p)` is a convention, chosen with care. Without it the states would be normalized to `(2π)³δ³(p − q)`, which is not Lorentz invariant, because `d³p` is not and a delta function is defined by its integral against `d³p`. To find the invariant measure, start from invariant pieces: `d⁴p` (a Lorentz transformation has unit determinant) and the *mass-shell* condition `δ(p² − m²)θ(p⁰)` (orthochronous transformations keep the sign of `p⁰`). Integrate over `p⁰` with `δ(f(p⁰)) = δ(p⁰ − E_p)/|f′(E_p)|`, `f′ = 2p⁰`:

    ∫ d⁴p δ(p² − m²) θ(p⁰) g(p) = ∫ d³p/(2E_p) g(E_p, p).

So `d³p/(2E_p)` is invariant, and so is `2E_p δ³(p − q)`, whose integral against it is 1. The one-particle completeness relation is `1₁ = ∫ d³p/((2π)³2E_p) |p⟩⟨p|`, and a Lorentz transformation acts simply as `U(Λ)|p⟩ = |Λp⟩`.

**Example 3.12** (The invariant measure d^3p/(2E)). Invariance of `d³p/(2E_p)` means the Jacobian of `p → p′` (the spatial part of `Λp`, on shell) is `E′/E`. The program boosts `p = (0.3, −0.4, 1.2)` (mass 1) with `boost_matrix` along `z` and along `(1, 1, 1)`, and compares the determinant of the numerical Jacobian with `E′/E`:

```text
--- Example 3.12: The invariant measure d^3p/(2E)
m = 1, p = (0.3, -0.4, 1.2)
boost eta = 0.8 along (0, 0, 1): E = 1.640122, E' = 3.259284, det(dp'/dp) = 1.98722028, E'/E = 1.98722028
boost eta = 1.3 along (1, 1, 1): E = 1.640122, E' = 4.311157, det(dp'/dp) = 2.62855906, E'/E = 2.62855906
```

A cell `d³p` is stretched by exactly the factor by which the energy grows, so `d³p/E` is the same in both frames although `d³p` is not. Every phase-space integral of [§6.3.2](06-scattering.md#632-two-body-phase-space) carries this `1/(2E_p)`.

The field connects these states to space-time. Projecting `φ(x)|p⟩` on the vacuum, the commutator leaves one term:

    ⟨0|φ(x)|p⟩ = e^{−ip·x}    (four-vector product, p⁰ = E_p),

a plane wave of unit amplitude. So `φ(x)|0⟩` is a superposition of one-particle states, but not a particle localized at `x`: the weights `1/√(2E_p)` smear it over a Compton wavelength `1/m`, the limit on localization found in [§1.4.3](01-why-fields.md#143-localization-and-the-way-out).

#### Exercises

**Exercise 3.14.** Derive `⟨0|φ_iφ_j|0⟩ = ½(K^{−1/2})_ij` for the chain, and its continuum version `∫ d³p/(2π)³ e^{ip·(x − y)}/(2E_p)`, from the mode expansions.

<details><summary>Answer</summary>

With `φ_i = Σ_k O_ik(A_k + A_k†)/√(2ω_k)` and `⟨0|(A_k + A_k†)(A_l + A_l†)|0⟩ = δ_kl`, `⟨φ_iφ_j⟩ = Σ_k O_ikO_jk/(2ω_k) = ½(K^{−1/2})_ij`. In the continuum only `⟨0|a_pa_q†|0⟩ = (2π)³δ³(p − q)` survives, leaving `∫ d³p/(2π)³ e^{ip·(x − y)}/(2E_p)`.

</details>

**Exercise 3.15.** Show that `2E_p δ³(p − q)` is unchanged by a boost along `z`, using the Jacobian of Example 3.12.

<details><summary>Answer</summary>

For any test function `g`, `∫ d³p g(p) 2E_pδ³(p − q) = 2E_q g(q)`. Change variables to `p′`: `d³p = d³p′ E/E′`, so `∫ d³p′ (E/E′) g 2E δ³(p − q) = 2E_q g(q)`, which requires `δ³(p − q) = (E′/E)δ³(p′ − q′)`. Then `2Eδ³(p − q) = 2E′δ³(p′ − q′)`: the product is invariant even though neither factor is.

</details>

**Exercise 3.16.** In Example 3.11 the middle site fluctuates more than the end sites, though all three have the same diagonal `K_jj = 2`. Explain why.

<details><summary>Answer</summary>

Each end site is tied to a wall held at `φ = 0`, which does not fluctuate; the middle site is tied only to fluctuating sites, and moves most in the soft mode (`O_21 = 0.707`). Dirichlet walls suppress vacuum fluctuations near them, the change that the Casimir effect of Sub chapter 3.4 measures.

</details>

### 3.3.2 Many Particles and Bose Statistics

Repeated creation operators make many-particle states, and the commutators make the particles indistinguishable bosons.

#### Symmetric States and Occupation Numbers

A two-particle state is `|p_1, p_2⟩ = √(2E_1 2E_2) a_{p_1}†a_{p_2}†|0⟩`, and since `[a_{p_1}†, a_{p_2}†] = 0`, `|p_1, p_2⟩ = |p_2, p_1⟩`. The quantum mechanics book, §12.1.1, had to postulate exchange symmetry; here it is built in. A state is described by its *occupation numbers* `{n_p}`, how many quanta are in each mode, and "which quantum is in which mode" has no meaning, as a bank balance records how many pounds are in an account but not which pound is which.

Counting differs accordingly. With `M` modes, two distinguishable particles have `M²` states; bosons have one per unordered pair, doubles included, `M(M + 1)/2`; fermions (Chapter 7) cannot double up and have `M(M − 1)/2`.

**Example 3.13** (Two quanta: six symmetric states). For the three-mode chain, the program lists the six ways to put two quanta into three modes and finds each one in the exact spectrum of Example 3.4:

```text
--- Example 3.13: Two quanta: six symmetric states
  (n1 n2 n3)   E0 + n.omega   nearest exact level   index
   2 0 0       3.544403       3.544404          3
   1 1 0       4.193250       4.193250          5
   1 0 1       4.626796       4.626796          7
   0 2 0       4.842097       4.842097          8
   0 1 1       5.275642       5.275642          11
   0 0 2       5.709188       5.709188          14
count: bosons M(M+1)/2 = 6, distinguishable M^2 = 9, fermions M(M-1)/2 = 3
```

There are six two-quantum levels, not nine: `(1 1 0)` appears once, not as "A in mode 1, B in mode 2" and the reverse. The levels between them, at indices 4, 6, 9, 10, 12 and 13, hold one, three or four quanta: `ω_3`, `3ω_1`, `2ω_1 + ω_2`, `4ω_1`, `2ω_1 + ω_3` and `ω_1 + 2ω_2`.

#### The Number Operator and Fock Space

The *number operator* `N = ∫ d³p/(2π)³ a_p†a_p` obeys `[N, a_p†] = a_p†`, and for the free field `[H, N] = 0`. The space of states is the direct sum of `n`-particle sectors,

    𝓕 = 𝓗₀ ⊕ 𝓗₁ ⊕ 𝓗₂ ⊕ …,

the *Fock space*, spanned by `|0⟩`, the `|p⟩`, the symmetric `|p_1, p_2⟩`, and so on, with `a_p` and `a_p†` moving between sectors. Nothing fixes the number of particles, as [§1.4](01-why-fields.md#14-why-one-relativistic-particle-is-not-enough) demanded. In the free theory the sectors never mix; in [Chapter 5](05-feynman-diagrams.md) an interaction such as `φ⁴` contains terms like `a†a†a†a`, and particle number stops being conserved. Compared with ordinary quantum mechanics:

| One-particle quantum mechanics | Free quantum field |
|---|---|
| wave function `ψ(x, t)` is the state | field `φ(x)` is an operator; states live in Fock space |
| fixed number of particles | any number; `a_p†`, `a_p` change it |
| identical particles symmetrized by postulate | symmetry follows from `[a_p†, a_q†] = 0` |
| KG negative-energy solutions are a problem | they multiply `a_p†` and create positive-energy states |
| position `x` is an operator | `x` is a label, like the site index `j` |

**Example 3.14** (Counting quanta with the number operator). The program builds the normal-mode operators `A_k = Σ_j O_jk(√(ω_k/2)φ_j + iπ_j/√(2ω_k))` out of the truncated site operators and evaluates `⟨A_k†A_k⟩` in the eight lowest eigenstates of the 1728-dimensional matrix:

```text
--- Example 3.14: Counting quanta with the number operator
  level   energy      <N> = sum_k <a_k+ a_k>    (n1 n2 n3) expected
     0   2.013670   0.00000  = 0.00000 + 0.00000 + 0.00000    0 0 0
     1   2.779037   1.00000  = 1.00000 + 0.00000 + 0.00000    1 0 0
     2   3.427883   1.00000  = 0.00000 + 1.00000 + 0.00000    0 1 0
     3   3.544404   2.00000  = 2.00000 + 0.00000 + 0.00000    2 0 0
     4   3.861429   1.00000  = 0.00000 + 0.00000 + 1.00000    0 0 1
     5   4.193250   2.00000  = 1.00000 + 1.00000 + 0.00000    1 1 0
     6   4.309773   3.00000  = 3.00000 + 0.00000 + 0.00000    3 0 0
     7   4.626796   2.00000  = 1.00000 + 0.00000 + 1.00000    1 0 1
```

Each brute-force eigenstate has an integer number of quanta in each normal mode, to five decimals, as the labels of Example 3.4 claimed. The vacuum, which contains pairs of *site* quanta (Example 3.3), contains no normal-mode quanta. "Particle" refers to normal modes, not sites; the same state can be empty in one basis and not in another.

#### The Complex Field: Particles and Antiparticles

[§2.3.3](02-classical-fields.md#233-the-u1-charge-of-the-complex-field) found that the complex field `φ = (φ_1 + iφ_2)/√2` has a conserved U(1) charge `Q = ∫ d³x i(φ*φ̇ − φφ̇*)`, positive for positive frequencies and negative for negative ones. Quantize `φ_1` and `φ_2` as two real fields, each with its own ladders `a_{1p}`, `a_{2p}`, and recombine them as `a_p = (a_{1p} + ia_{2p})/√2` and `b_p = (a_{1p} − ia_{2p})/√2`. These also obey `[a_p, a_q†] = [b_p, b_q†] = (2π)³δ³(p − q)`, with all other commutators zero, and the field becomes

    φ(x) = ∫ d³p/(2π)³ (2E_p)^{−1/2} ( a_p e^{−ip·x} + b_p† e^{ip·x} ).

Now the positive-frequency part annihilates an `a` quantum and the negative-frequency part creates a *different* quantum, a `b`. Substituting, `:H: = ∫ d³p/(2π)³ E_p(a_p†a_p + b_p†b_p)` and

    :Q: = ∫ d³p/(2π)³ ( a_p†a_p − b_p†b_p ).

Both kinds of quanta have mass `m` and positive energy, and opposite charge: *particles* and *antiparticles*. The negative-charge solutions of Chapter 2 have become antiparticles of positive energy. A real field is the case `a_p = b_p`, whose quanta are their own antiparticles.

**Example 3.15** (The complex field: particles and antiparticles). One mode of a complex field is two real oscillators, here with `ω = 1` and eight levels each (`chain_fock_hamiltonian` with `K = diag(1, 1)`). In terms of `φ_1`, `φ_2` and their momenta the charge is `Q = φ_2π_1 − φ_1π_2`, minus the angular momentum of the two-dimensional oscillator. The program forms it from the site operators and evaluates energy and charge on states built with `a†` and `b†`:

```text
--- Example 3.15: The complex field: particles and antiparticles
```

The Noether charge is `a†a − b†b` as an operator identity. A particle and an antiparticle have equal energy and opposite charge; a pair has charge 0, two particles charge 2, like the angular-momentum states of the isotropic oscillator in the plane.

#### Exercises

**Exercise 3.17.** How many Fock states have three quanta in three modes? Give the general count for `n` quanta in `M` modes.

<details><summary>Answer</summary>

Distributing `n` identical quanta over `M` modes gives `C(n + M − 1, n)` states ("stars and bars"). For `n = M = 3`, `C(5, 3) = 10` (three like `(3,0,0)`, six like `(2,1,0)`, and `(1,1,1)`), as the program confirms.

</details>

**Exercise 3.18.** Compute the two-particle "wave function" `⟨0|φ(x)φ(y)|p_1, p_2⟩` at equal times and show it is symmetric under `x ↔ y`.

<details><summary>Answer</summary>

Only the annihilation parts contribute, and the first can remove either quantum, so `⟨0|φ(x)φ(y)|p_1, p_2⟩ = e^{ip_1·x}e^{ip_2·y} + e^{ip_2·x}e^{ip_1·y}` (times `e^{−i(E_1 + E_2)t}`). Swapping `x` and `y` swaps the terms: the symmetric wave function, derived rather than postulated.

</details>

**Exercise 3.19.** Suppose the scalar field were quantized with anticommutators, `{a_p, a_q†} = (2π)³δ³(p − q)`. What would happen to `(a_p†)²` and to the occupation numbers? Why is this not allowed for a scalar?

<details><summary>Answer</summary>

`{a_p†, a_p†} = 0` gives `(a_p†)² = 0`: no mode holds two quanta (exclusion), and states are antisymmetric. For a spin-0 field this breaks causality: observables built from the field would fail to commute at spacelike separation. Pauli (1940) proved that integer-spin fields need commutators and half-integer-spin fields anticommutators, the spin–statistics theorem. Chapter 4 computes the commutator outside the light cone; Chapter 7 quantizes the Dirac field with anticommutators.

</details>

