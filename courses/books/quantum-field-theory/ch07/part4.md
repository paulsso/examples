
## 7.4 Quantizing the Dirac Field

The classical Dirac field is now fully known. Quantizing it the way [Chapter 3](03-canonical-quantization.md) quantized the scalar field fails, and the way it fails is the central lesson of the chapter.

### 7.4.1 Mode Expansion and the Sign Problem

The recipe of [§3.2.1](03-canonical-quantization.md#321-the-mode-expansion-of-the-field) is to expand the field in plane waves, promote the coefficients to operators, and impose canonical relations on them. The first two steps carry over unchanged.

#### The Mode Expansion

A general solution is a superposition of positive-frequency waves `u e^{−ip·x}` and negative-frequency waves `v e^{+ip·x}`, two spins each:

    ψ(x) = ∫ d³p/((2π)³√(2E_p)) Σ_s ( a_p^s u(p, s) e^{−ip·x} + b_p^{s†} v(p, s) e^{+ip·x} ),

with `p⁰ = E_p`. As for the complex scalar, the coefficient of the negative-frequency wave is written as the creation operator `b†` of a second kind of particle; whether that is a good idea depends on the relations imposed next. Insert the expansion into `H = ∫d³x ψ†hψ`, with `h u e^{−ip·x} = E u e^{−ip·x}` and `h v e^{ip·x} = −E v e^{ip·x}` (Example 7.10). The `x`-integral sets the momenta of `ψ†` and `ψ` equal in the `a†a` and `bb†` terms and opposite in the cross terms, and the spinor products that remain are

    u†(p, r)u(p, s) = v†(p, r)v(p, s) = 2E_pδ^{rs},     u†(p, r)v(−p, s) = 0.

The first two cancel the `1/(2E_p)` of the measure, and the last kills the cross terms `a†b†` and `ba`. What is left is

    H = ∫ d³p/(2π)³ Σ_s E_p ( a_p^{s†}a_p^s − b_p^s b_p^{s†} ).

**Example 7.24** (Orthogonality for the mode expansion). The program checks the three spinor relations, and shows that the cross term would not vanish at the *same* momentum:

@@OUT 7.24@@

The orthogonality holds between `u(p)` and `v(−p)`, the partners the `x`-integral pairs; `u†(p)v(p)` reaches `2|p_z|` in this basis.

#### Commutators Fail

Impose commutators, as for the scalar field: `[b_p^r, b_q^{s†}] = (2π)³δ³(p − q)δ^{rs}`. Then

    −E_p b b† = −E_p b†b − E_p(2π)³δ³(0).

The constant is a zero-point energy and can be dropped as in [§3.4.1](03-canonical-quantization.md#341-the-infinite-zero-point-energy-and-normal-ordering); the operator cannot. Every b-quantum *lowers* the energy by `E_p`, the state `(b_p†)ⁿ|0⟩` has energy `−nE_p`, and since bosons pile into one mode without limit there is no lowest state. The scalar field escaped this because its Hamiltonian is a sum of squares; the Dirac Hamiltonian is first order and has the negative half of the spectrum of `h` built in. Swapping the roles of `b` and `b†` makes the energy positive but gives the states negative norm, so probabilities are lost: a bosonic Dirac field must give up either a stable vacuum or a positive norm.

**Example 7.25** (One mode, two statistics). Take one negative-frequency mode with `E = 1` and the operator `−E b b†`. With bosons truncated to occupations `n = 0…n_max`, the lowest eigenvalue falls as the truncation is raised; with a fermion, `b = [[0, 1], [0, 0]]`, there are two levels:

@@OUT 7.25@@

The bosonic floor `−n_max E` is set by the truncation and disappears in the infinite space. The fermionic operator is `E b†b − E`: an occupied mode costs `+E`.

#### Anticommutators and the Pauli Principle

Impose instead

    {a_p^r, a_q^{s†}} = {b_p^r, b_q^{s†}} = (2π)³δ³(p − q)δ^{rs},

with all other anticommutators zero. Then `−bb† = +b†b − (2π)³δ³(0)`, and

    H = ∫ d³p/(2π)³ Σ_s E_p ( a_p^{s†}a_p^s + b_p^{s†}b_p^s ) + E₀.

Both kinds of quanta carry positive energy, and the vacuum, annihilated by every `a` and `b`, is the lowest state. Anticommutation also builds in the exclusion principle: `{b†, b†} = 0` means `(b†)² = 0`, so no mode holds two quanta, and `a_p†a_q†|0⟩ = −a_q†a_p†|0⟩` is antisymmetric, where the bosonic states of [§3.3.2](03-canonical-quantization.md#332-many-particles-and-bose-statistics) were symmetric. The quanta are fermions. The field obeys `{ψ_a(t, x), ψ_b†(t, y)} = δ_{ab}δ³(x − y)` (Exercise 7.19), the fermionic version of `[φ, π] = iδ³` with `π = iψ†`. Normal ordering for fermions carries a sign, `:bb†: = −b†b`, and drops `E₀`, which is negative: each fermionic oscillator contributes `−E/2`, the opposite of a boson's `+E/2` (Exercise 7.18).

Anticommuting operators can be written as matrices. For `n` modes the *Jordan–Wigner construction* acts on the `2ⁿ` occupation patterns with `c_j = Z ⊗ ⋯ ⊗ Z ⊗ a ⊗ 1 ⊗ ⋯ ⊗ 1`, where `a = |0⟩⟨1|` empties mode `j` and the string of `Z = σ_z` on the earlier modes supplies the sign that makes different modes anticommute. `jordan_wigner_annihilators(n_modes)` is one line:

```python
return [kron(*([SIGMA_Z] * j + [a] + [ident] * (n_modes - j - 1))) for j in range(n_modes)]
```

**Example 7.26** (Jordan–Wigner fermions). For four modes the program checks the anticommutation relations, the exclusion principle and the antisymmetry of a two-fermion state, then removes the `Z` strings:

@@OUT 7.26@@

Without the strings, operators on different modes commute, and `{a₀, a₁†} = 2a₀a₁†` has entries 2.

#### Exercises

**Exercise 7.18.** Show that a fermionic mode `ε(c†c − ½)`, written symmetrically, has ground-state energy `−|ε|/2` whatever the sign of `ε`, and check that the six-mode sea of [§7.4.2](#742-a-dirac-sea-you-can-diagonalize) has `E₀ = −½Σ_i|ε_i|`. What is the zero-point energy per momentum of the Dirac field, and of a complex scalar?

<details><summary>Answer</summary>

For `ε > 0` the ground state is empty, at `−ε/2`; for `ε < 0` it is filled, at `ε/2 = −|ε|/2`. Over the levels `±0.802985` (twice) and `±0.5`, `−½Σ|ε_i| = −2.1059691 = E₀`, as the program checks. The Dirac field has four fermionic oscillators per momentum (two spins, particle and antiparticle), so `−2E_p`; a complex scalar has two bosonic ones, `+E_p`. A supersymmetric theory pairs each Dirac fermion with two complex scalars of the same mass, and the zero-point energies cancel.

</details>

**Exercise 7.19.** Show that the anticommutators of `a` and `b` give `{ψ_a(t, x), ψ_b†(t, y)} = δ_{ab}δ³(x − y)`.

<details><summary>Answer</summary>

Only `{a, a†}` and `{b†, b}` contribute: at equal times `{ψ(x), ψ†(y)} = ∫d³p/((2π)³2E_p)[Σ_s uu† e^{ip·(x−y)} + Σ_s vv† e^{−ip·(x−y)}]`. The spin sums give `Σuu† = (p̸ + m)γ⁰` and `Σvv† = (p̸ − m)γ⁰`. Change `p → −p` in the second term, where `p̸ − m` becomes `Eγ⁰ + p·γ − m`. The sum is `(Eγ⁰ − p·γ + m + Eγ⁰ + p·γ − m)γ⁰ = 2E`, which cancels the `2E_p`, and `∫d³p/(2π)³ e^{ip·(x−y)} = δ³(x − y)`.

</details>

### 7.4.2 A Dirac Sea You Can Diagonalize

Before field theory, Dirac's way out was to fill every negative-energy state and call the full sea the vacuum. With anticommuting operators the two pictures are the same, and a field with six modes shows it.

#### Six Modes and Sixty-Four States

In one space dimension the Dirac equation needs only two anticommuting matrices, `α = σ_x` and `β = σ_z`, so `h(k) = kσ_x + mσ_z`, with eigenvalues `±√(k² + m²)`. On a ring of length `L`, `k = 2πn/L`; keep `n = −1, 0, 1`. Two components each make six modes. `lattice_dirac_fock_hamiltonian(momenta, m)` builds `H = Σ_k Σ_{ab} c_{ka}†h(k)_{ab}c_{kb}` with Jordan–Wigner operators on the `2⁶ = 64` states:

```python
for i, k in enumerate(momenta):
    h = k * SIGMA_X + m * SIGMA_Z
    single.extend(np.linalg.eigvalsh(h))
    for a in range(2):
        for b in range(2):
            if h[a, b] != 0:
                ham += h[a, b] * dagger(c[2 * i + a]) @ c[2 * i + b]
```

This is the field in its original components, before anyone decides which states are "particles". `H` conserves the fermion number `N = Σc†c`.

**Example 7.27** (Six modes and sixty-four states). With `L = 10` and `m = 0.5`:

@@OUT 7.27@@

The levels are `±√(0.6283² + 0.25) = ±0.802985` (from `n = ±1`) and `±0.5` (from `n = 0`): three below zero, three above.

#### Fermions Have a Floor

Fermions fill levels one at a time, so the lowest energy with `N` fermions is the sum of the `N` lowest levels. It falls while negative levels are being filled and rises after: the minimum is at `N = 3`, every negative level full. That state is the Dirac sea. Bosons in the same modes could all sit in the lowest level, at `−0.803N`, without limit.

**Example 7.28** (Fermions have a floor, bosons do not). Exact diagonalization of the 64×64 matrix, sector by sector, against the sum of the `N` lowest levels and the bosonic `N × (lowest level)`:

@@OUT 7.28@@

The fermionic column is a valley with its floor at `N = 3`, `E₀ = −(0.5 + 2 × 0.8029845) = −2.1059691`; the bosonic column falls in a straight line (the notebook plots both against `N`). This is the argument of [§7.4.1](#741-mode-expansion-and-the-sign-problem), computed.

#### Particles and Holes

Measure energies from the sea. Adding a fermion to an empty level `+ε` costs `ε`; removing one from a full level `−ε` also costs `+ε`, since the missing negative energy is a positive energy. So rename: for each negative level let `b = c†` (making a hole annihilates a fermion), for each positive level `a = c`. Then

    H = E₀ + Σ_{positive levels} ε a†a + Σ_{negative levels} |ε| b†b,

the anticommutator Hamiltonian of [§7.4.1](#741-mode-expansion-and-the-sign-problem) in miniature. The renaming is allowed because `{c, c†} = 1` is symmetric in `c` and `c†`. A hole carries the opposite charge, `Q = N − 3`: it is the antiparticle. Dirac's sea and the field theory with `a` and `b` are one theory in two languages; only the field language survives for bosons, where no sea can be filled.

**Example 7.29** (Particles and holes). If the picture is right, every eigenvalue of `H` is `E₀` plus the energies `|ε_i|` of some set of particles and holes. The program compares all 64 eigenvalues with the 64 subset sums:

@@OUT 7.29@@

Every eigenvalue is accounted for. The cheapest excitation, one particle (`N = 4`) or one hole (`N = 2`), costs `m = 0.5`, the mass gap: one quantum at rest.

#### Exercises

**Exercise 7.20.** In the six-mode model, what does the cheapest charge-neutral excitation cost?

<details><summary>Answer</summary>

A particle–hole pair at `k = 0`: empty the `−0.5` level and fill the `+0.5` level, at a cost of `2m = 1.0`. The program finds 1.000000 for the lowest excited state with `N = 3`: the threshold for making a pair.

</details>

**Exercise 7.21.** Keep five momenta, `n = −2 … 2`. Predict the ground-state `N`, `E₀` and the gap, and check with `lattice_dirac_fock_hamiltonian`.

<details><summary>Answer</summary>

Ten modes, five negative levels: the sea has `N = 5` and `E₀ = −Σ_{n=−2}^{2}√((2πn/10)² + 0.25) = −4.8108807`. The gap is still `m = 0.5`, from `k = 0`. The 1024×1024 diagonalization confirms all three.

</details>

### 7.4.3 Spin, Statistics and Causality

Two questions remain: what the quanta of `b†` are, and whether anticommuting fields are compatible with relativity.

#### The Charge and Spin of an Antiparticle

The charge `Q = ∫d³x ψ†ψ` of [§7.2.1](#721-the-lagrangian-and-the-hamiltonian) becomes, by the steps that gave `H`,

    Q = ∫ d³p/(2π)³ Σ_s ( a_p^{s†}a_p^s − b_p^{s†}b_p^s ) + const.

The reordering that made `H` positive makes `Q` count `b`-quanta negatively: they are antiparticles. Spin works the same way. At rest the spin is `∫ψ†(Σ_z/2)ψ`, and a `b†b` term enters with the opposite sign of the spinor matrix element. Since `v(0, 0)` has its large components along `η₀ = (0, 1)`, spin down, `b^{0†}|0⟩` has spin *up*: electron and positron with the same label `s` have the same spin, as charge conjugation (Example 7.21) requires.

**Example 7.30** (The charge and spin of an antiparticle). The program evaluates `w†(Σ_z/2)w/2m` for the rest spinors `w = u(0, s)` and `v(0, s)`, and the spin of the corresponding quanta:

@@OUT 7.30@@

The positron column is the negative of the `v` column, as the reordering requires.

#### Causality and the Spin–Statistics Theorem

A measurement of `ψ(x)` itself would change the number of fermions by one; observables are bilinears, such as `ψ†ψ`. The identity `[AB, CD] = A{B, C}D − AC{B, D} + {A, C}DB − C{A, D}B` (Exercise 7.22) turns their commutators into anticommutators of fields, so causality requires `{ψ(x), ψ̄(y)} = 0` at spacelike separation. With the spin sums,

    {ψ(x), ψ̄(y)} = (i∂̸_x + m)[D(x − y) − D(y − x)],

with `D` the scalar two-point function of [§4.1.1](04-propagators.md#411-from-the-mode-expansion-to-dx--y). The bracket is the scalar commutator function of [§4.2.1](04-propagators.md#421-a-c-number-commutator), zero everywhere outside the light cone, and so are its derivatives. With commutators the same calculation gives `(i∂̸ + m)[D(x − y) + D(y − x)]`, and at spacelike separation both terms equal `D = mK₁(ms)/(4π²s)` at the invariant distance `s`: they add instead of cancelling. The Dirac field with commutators fails twice, on energy and on causality.

**Example 7.31** (Causality: the anticommutator vanishes outside the light cone). At the spacelike point `t = 0.5`, `r = 1` with `m = 1`, the program evaluates the regulated `D(t − iε, r) ∓ D(−t − iε, r)` from `wightman_function` for decreasing `ε` (cross-checking one value against the momentum integral of `pauli_jordan_numeric`), and compares a timelike point with the closed form in `pauli_jordan`:

@@OUT 7.31@@

The difference shrinks in proportion to `ε`; the sum tends to `2D(s) = 0.044571` at `s = 0.866`. Inside the light cone the difference tends to `i mJ₁(mσ)/(4πσ)`, the propagation of a real particle, which causality allows.

This is a case of the *spin–statistics theorem*, proved for free fields by Pauli (1940): in a Lorentz-invariant theory with positive energy and observables that commute at spacelike separation, fields of half-integer spin anticommute and fields of integer spin commute. Half-integer spin with commutators loses the positive energy, as here; integer spin with anticommutators loses causality. The exclusion principle behind the periodic table and the stability of matter follows from relativity and quantum mechanics together. In the path integral, fermions need anticommuting Grassmann variables, which a second course in quantum field theory develops.

#### Exercises

**Exercise 7.22.** Prove `[B, CD] = {B, C}D − C{B, D}`, deduce the four-term identity for `[AB, CD]`, and use it to show that `ψ̄(x)ψ(x)` and `ψ̄(y)ψ(y)` commute at spacelike separation.

<details><summary>Answer</summary>

Expand: `{B, C}D − C{B, D} = BCD + CBD − CBD − CDB = BCD − CDB`. Then `[AB, CD] = A[B, CD] + [A, CD]B`, and each commutator is replaced by the first identity. With `A = ψ̄(x)`, `B = ψ(x)`, `C = ψ̄(y)`, `D = ψ(y)`, every term contains `{ψ(x), ψ̄(y)}`, `{ψ̄(x), ψ(y)}`, or an anticommutator such as `{ψ(x), ψ(y)}` that vanishes identically; the first two vanish at spacelike separation.

</details>

**Exercise 7.23.** Why can't one decide to measure `ψ(x)`, as one measures `φ(x)` for a scalar?

<details><summary>Answer</summary>

`ψ(x)` changes the fermion number by one and anticommutes, rather than commutes, with `ψ(y)` at spacelike separation. As an observable it would let a measurement at `x` disturb one at `y` outside the light cone. Observables contain an even number of fermion fields, and no process changes the fermion number by an odd amount.

</details>

## Further reading

- P. A. M. Dirac, *The quantum theory of the electron*, Proceedings of the Royal Society of London A, 1928.
- P. Jordan and E. Wigner, *Über das Paulische Äquivalenzverbot*, Zeitschrift für Physik, 1928.
- W. Pauli, *The connection between spin and statistics*, Physical Review, 1940.
- H. Rauch, A. Zeilinger, G. Badurek, A. Wilfing, W. Bauspiess and U. Bonse, *Verification of coherent spinor rotation of fermions*, Physics Letters A, 1975.
- S. A. Werner, R. Colella, A. W. Overhauser and C. F. Eagen, *Observation of the phase shift of a neutron due to precession in a magnetic field*, Physical Review Letters, 1975.
- R. F. Streater and A. S. Wightman, *PCT, Spin and Statistics, and All That*, W. A. Benjamin, 1964.
- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
