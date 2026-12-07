# Chapter 3 — Canonical Quantization of the Free Scalar Field

A classical field is a mattress of springs: at every point of space there is a coordinate, the value of the field, and neighbouring coordinates are tied together so that a disturbance spreads. [Chapter 2](02-classical-fields.md) wrote that mattress down as a Lagrangian, derived the Klein–Gordon equation from it, and built it as a chain of masses and springs with normal-mode frequencies `ω(k) = √(m² + (2/a)² sin²(ka/2))`. This chapter quantizes it. The recipe is the one you know from the harmonic oscillator, applied to every normal mode at once, and the result is the book's first quantum field theory, with particles appearing as the quanta of the field.

The chapter does this twice. First on a computer, where three coupled sites are quantized by brute force as a 1728 × 1728 matrix whose spectrum is that of three independent oscillators. Then in the continuum, where the field `φ(x)` is expanded in creation and annihilation operators `a_p†` and `a_p`, the canonical commutator is shown to be equivalent to `[a_p, a_q†] = (2π)³δ³(p − q)`, and the Hamiltonian becomes a sum over modes. Fock space, the space of states with any number of particles, follows with no further assumption, and so does the fact that the particles are bosons.

The same calculation produces an embarrassment: every mode carries a zero-point energy `½E_p`, so the energy of the empty vacuum is infinite. Normal ordering removes the infinite constant, because without gravity only energy differences are observable. What cannot be removed is how the zero-point energy changes when boundaries move, and that change is finite and attractive. It is the Casimir effect, which the last sub chapter computes in one dimension with three regulators, finding `E_Cas = −π/(24L)` each time.

After this chapter you will be able to quantize coupled oscillators through their normal modes, write the free scalar field in terms of `a_p` and `a_p†`, build and normalize multi-particle states, explain why `d³p/(2E_p)` is the natural momentum measure, and separate the cutoff-dependent from the physical part of a divergent mode sum. Chapter 4 uses the mode expansion to compute the propagator; Chapter 5 adds interactions. Units are natural, `ħ = c = 1`, with metric `(+, −, −, −)`, and momentum states are normalized as `⟨p|q⟩ = 2E_p(2π)³δ³(p − q)`. The module `qft.py` supplies the chain and Casimir functions, the program `book/examples/ch03.py` checks every number quoted below, and the notebook `notebooks/ch03-canonical-quantization.ipynb` draws the plots described in words.

## 3.1 From Oscillators to a Quantum Field

A quantum field is a very large number of coupled quantum oscillators. This sub chapter takes that literally: it quantizes one oscillator, then a few coupled ones, and checks on a computer that "quantize, then find the normal modes" and "find the normal modes, then quantize" agree. The continuum theory of Sub chapter 3.2 is this calculation with the number of oscillators sent to infinity.

### 3.1.1 One Oscillator, Then Many

The harmonic oscillator is the hydrogen atom of field theory: every free field is a collection of them.

#### Canonical Quantization of One Oscillator

*Canonical quantization* is the rule that turns a classical Hamiltonian system into a quantum one. Take the generalized coordinate `q` and its conjugate momentum `p = ∂L/∂q̇`, promote both to Hermitian operators, and impose

    [q, p] = i,

with every other relation following from the Hamiltonian. For an oscillator of unit mass and angular frequency `ω`, `H = ½p² + ½ω²q²`. The quantum mechanics book, §5.1.2, factors this Hamiltonian with the *ladder operators*

    a = √(ω/2) q + i p/√(2ω),        a† = √(ω/2) q − i p/√(2ω).

Their commutator follows from `[q, p] = i`. Write `a = αq + iβp` with `α = √(ω/2)` and `β = 1/√(2ω)`, so that `αβ = ½`. The terms `[q, q]` and `[p, p]` vanish, and

    [a, a†] = [αq + iβp, αq − iβp] = −iαβ[q, p] + iαβ[p, q] = αβ + αβ = 1.

Inverting, `q = (a + a†)/√(2ω)` and `p = −i√(ω/2)(a − a†)`, and with `aa† = a†a + 1`,

    H = ω (a†a + ½).

The number operator `N = a†a` has eigenvalues `n = 0, 1, 2, …`, so the spectrum is `ω(n + ½)`, with `|n⟩ = (a†)ⁿ|0⟩/√(n!)` and `a|0⟩ = 0`. The ground energy `½ω` is the zero-point energy, the price the uncertainty principle charges for confining `q` and `p` near zero at once (the quantum mechanics book, §5.1.3). Three features carry over to the field: equally spaced levels, so that one can speak of `n` *quanta* of energy `ω`; a ground state above zero; and operators `a`, `a†` that remove and add one quantum, which will become the annihilation and creation operators of particles.

On a computer the ladder is a matrix. The module function `chain_fock_hamiltonian(stiffness, nmax)` builds `H` for a chain of oscillators in the *occupation-number basis* `|n⟩`, truncated at `nmax` levels. For a single site the "chain" has a `1 × 1` stiffness matrix `K = [[ω²]]`, and the function returns the diagonal ladder.

**Example 3.1** (One oscillator in a truncated Fock basis). Take `K = [[4]]`, so `ω = 2`, and keep six levels. The program prints the diagonal of `H`, the prediction `ω(n + ½)`, and the diagonal of the truncated commutator `[b, b†]`, where `b` is the `6 × 6` matrix with `√1, …, √5` above the diagonal:

```text
--- Example 3.1: One oscillator in a truncated Fock basis
K = [[4]], omega = 2, nmax = 6
diag H         = 1.0 3.0 5.0 7.0 9.0 11.0
omega (n + 1/2) = 1.0 3.0 5.0 7.0 9.0 11.0
diag [b, b+]   = 1 1 1 1 1 -5   trace 0.0
```

The Hamiltonian is exact on every level kept. The commutator is `1` on five levels and `−5` on the sixth, so its trace vanishes: for finite matrices `Tr AB = Tr BA`, and no finite matrices satisfy `[b, b†] = 1` (the quantum mechanics book, §5.2.3). A truncated Fock basis is a ladder with its top rung sawn off. Every calculation in this chapter keeps the states it needs well below the top.

#### Normal Modes Decouple a Chain

Now couple several oscillators. [§2.2.1](02-classical-fields.md#221-the-chain-as-a-discretized-field) discretized the Klein–Gordon field on a chain of sites `x_j = ja` and obtained the equations of motion `φ̈ = −Kφ`, with the *stiffness matrix*

    K_jj = 2/a² + m²,        K_{j,j±1} = −1/a²,

and zero elsewhere. The module builds it with `lattice_kg_stiffness(n, a, m, periodic)`, as a ring (periodic) or with fixed ends (Dirichlet, `φ_0 = φ_{n+1} = 0`). Take for now a chain of unit masses, with Lagrangian `L = ½φ̇ᵀφ̇ − ½φᵀKφ`. The conjugate momenta are `π_j = φ̇_j`, and the Hamiltonian is

    H = ½ Σ_j π_j² + ½ Σ_ij K_ij φ_i φ_j.

The coupling sits in the off-diagonal entries of `K`. Because `K` is real and symmetric, it has an orthogonal eigenvector matrix `O` (`OᵀO = 1`) with `OᵀKO = diag(ω_1², …, ω_n²)`. Define *normal coordinates* and momenta

    Q_k = Σ_j O_jk φ_j,        P_k = Σ_j O_jk π_j.

Then `Σπ_j² = Σ P_k²` because `O` is orthogonal, and `φᵀKφ = Σ_k ω_k² Q_k²` because `O` diagonalizes `K`. The Hamiltonian falls apart into independent oscillators,

    H = Σ_k ( ½P_k² + ½ω_k² Q_k² ).

In classical mechanics this is the normal-mode analysis of the computational-physics book, §4.1.2. The quantum statement needs one more line: the new variables must be canonical. They are, since

    [Q_k, P_l] = Σ_ij O_ik O_jl [φ_i, π_j] = i Σ_i O_ik O_il = i δ_kl,

and `[Q_k, Q_l] = [P_k, P_l] = 0` for the same reason. An orthogonal change of coordinates, applied to `φ` and `π` alike, preserves the canonical commutators. So each normal mode gets its own ladder, `A_k = √(ω_k/2) Q_k + iP_k/√(2ω_k)`, and

    H = Σ_k ω_k ( A_k†A_k + ½ ).

That is free field theory in finite form. Tuning forks joined by rubber bands sound a muddle when one is plucked, because the bands pass the vibration around. But in the normal modes every fork swings at one common frequency, and the modes ignore one another. Quantization respects them: each becomes its own quantum oscillator.

**Example 3.2** (Normal modes of three coupled sites). Take three massless sites with fixed ends and `a = 1`. Then `K = tridiag(−1, 2, −1)`. The computational-physics book, §4.2.1, derives its eigenvalues, `4 sin²(kπ/8)` for `k = 1, 2, 3`, so `ω_k = 2 sin(kπ/8)`, with eigenvectors proportional to `sin(jkπ/4)`. The program diagonalizes `K` with NumPy and compares:

```text
--- Example 3.2: Normal modes of three coupled sites
K = tridiag(-1, 2, -1); eigenvalues 0.585786 2.000000 3.414214
omega_k  = 0.765367 1.414214 1.847759
2 sin(k pi/8) = 0.765367 1.414214 1.847759
mode 1: O_jk = +0.500000 +0.707107 +0.500000
mode 2: O_jk = +0.707107 +0.000000 -0.707107
mode 3: O_jk = +0.500000 -0.707107 +0.500000
max |O^T O - 1| < 1e-15: True
```

The eigenvalues are `2 − √2`, `2` and `2 + √2`. Mode 1 moves all sites together, the middle one most, like the fundamental of a clamped string; mode 2 holds the middle still while the ends swing in opposition; mode 3 alternates. These frequencies are what the quantum chain must reproduce.

#### Exercises

**Exercise 3.1.** Let `O` be any real orthogonal `n × n` matrix and define `Q = Oᵀφ`, `P = Oᵀπ`. Show that `[Q_k, P_l] = iδ_kl`. What goes wrong if you transform `φ` with `O` but leave `π` alone?

<details><summary>Answer</summary>

`[Q_k, P_l] = Σ_ij O_ik O_jl [φ_i, π_j] = iΣ_i O_ik O_il = i(OᵀO)_kl = iδ_kl`. If only `φ` is transformed, `[Q_k, π_l] = iO_lk`, not `iδ_kl`: the pair is not canonical. In general `φ → Oᵀφ` needs `π → O⁻¹π`, which for orthogonal `O` is `Oᵀπ`.

</details>

**Exercise 3.2.** Without diagonalizing, show that `ω_1² + ω_2² + ω_3² = 6` for the chain of Example 3.2.

<details><summary>Answer</summary>

The sum of the eigenvalues of `K` is its trace, `2 + 2 + 2 = 6`. The program confirms `Σω_k² = 6.000000`. In general `Σ_k ω_k² = Tr K = n(2/a² + m²)`.

</details>

**Exercise 3.3.** Give the three sites a mass `m = 1`. Find the frequencies and the ground-state energy, and check them with `chain_fock_hamiltonian`.

<details><summary>Answer</summary>

The mass adds `m²` to the diagonal of `K` without changing its eigenvectors, so `ω_k² = 1 + 4 sin²(kπ/8)`: `ω_k = 1.259280, 1.732051, 2.101003`, and `E₀ = ½Σω_k = 2.546167`. The Fock matrix with `nmax = 10` gives `E₀ = 2.546167` and a first gap of `1.259280 = ω_1`. The middle frequency is `√3` exactly.

</details>

### 3.1.2 The Quantized Chain in a Fock Basis

The argument above quantized the chain *after* decoupling it. A sceptic can ask for the opposite order: write the quantum Hamiltonian in the basis of the *uncoupled* sites, where the couplings are off-diagonal matrix elements, and diagonalize it. If the field picture is right, independent ladders must come out. `chain_fock_hamiltonian` makes that check.

#### Building H in the Site Basis

The function treats each site `j` as an oscillator of its own, with the frequency it would have if its neighbours were held fixed, `Ω_j = √K_jj`. Each site gets ladder operators `b_j`, `b_j†` with `φ_j = (b_j + b_j†)/√(2Ω_j)` and `π_j = i√(Ω_j/2)(b_j† − b_j)`. The diagonal part of `H` is then `Σ_j Ω_j(b_j†b_j + ½)`, exactly, and the off-diagonal springs are

    ½ Σ_{i≠j} K_ij φ_i φ_j = Σ_{i<j} K_ij (b_i + b_i†)(b_j + b_j†) / (2√(Ω_iΩ_j)).

The basis is the product of the site ladders, `|n_1 n_2 … n_n⟩`, each truncated at `nmax` levels, so the matrix has dimension `nmaxⁿ`. The code is short:

```python
om = np.sqrt(np.diag(k))
b = np.diag(np.sqrt(np.arange(1.0, nmax)), 1)
num = np.diag(np.arange(nmax, dtype=float))
x = b + b.T                                   # √(2Ω) φ on one site
eye = np.eye(nmax)
...
h = sum(om[j] * site(num + 0.5 * eye, j) for j in range(n))   # diagonal terms are exact
for i in range(n):
    for j in range(i + 1, n):
        ops = [eye] * n
        ops[i], ops[j] = x, x
        h = h + k[i, j] * kron(*ops).real / (2.0 * np.sqrt(om[i] * om[j]))
```

Each `site(op, j)` is a Kronecker product with `op` in slot `j` and identities elsewhere (the tensor product of the quantum mechanics book, §12.3.1). The coupling `(b_i + b_i†)(b_j + b_j†)` contains `b_i†b_j†`, which creates a quantum on each of two sites, so the site vacuum `|00…0⟩` is *not* the ground state of the coupled chain. By the variational principle its energy `½ΣΩ_j` is an upper bound on the true one.

**Example 3.3** (The chain Hamiltonian in the site basis). For the three-site chain of Example 3.2 with `nmax = 12`, every site has `Ω = √K_jj = √2`, and the coupling coefficient is `K_ij/(2Ω) = −1/(2√2)`. The program also computes the probability that the site vacuum is found in the true ground state, `|⟨000|0⟩|²`, and compares it with the overlap of two Gaussians. The coupled ground state is `ψ₀ ∝ exp(−½φᵀ√K φ)`, the site vacuum is `exp(−½Ωφᵀφ)`, and for normalized Gaussians `exp(−½φᵀAφ)` and `exp(−½φᵀBφ)` the overlap is `(det A det B)^{1/4}/det((A + B)/2)^{1/2}`:

```text
--- Example 3.3: The chain Hamiltonian in the site basis
dimension 1728 = 12^3;  max |H - H^T| = 0.0
site frequency Omega = sqrt(K_jj) = 1.414214;  coupling K_ij/(2 Omega) = -0.353553
<000|H|000> = 3 Omega/2 = 2.121320   true ground energy 2.013670
|<000|0>|^2 = 0.946192   Gaussian overlap formula 0.946192
```

The bound `3/√2 = 2.121320` lies above the true `2.013670`. The site vacuum has 94.6% of its weight in the true vacuum; the rest is in states with pairs of site quanta, created by the `b_i†b_j†` terms. The vacuum of coupled oscillators is not the product of the uncoupled vacua, as the interacting vacuum of [§5.1.3](05-feynman-diagrams.md#513-the-interacting-vacuum-and-the-gell-mannlow-formula) is not the free one.

#### Three Oscillators Are Three Independent Modes

The decoupling argument of §3.1.1 predicts the whole spectrum. Every eigenstate is labelled by three occupation numbers `(n_1, n_2, n_3)`, the number of quanta in each normal mode, with energy

    E = E₀ + n_1ω_1 + n_2ω_2 + n_3ω_3,        E₀ = ½(ω_1 + ω_2 + ω_3).

For Example 3.2 the ground energy is `E₀ = ½(√(2 − √2) + √2 + √(2 + √2)) = 2.013670`.

**Example 3.4** (Three coupled oscillators are three independent modes). The program diagonalizes the 1728 × 1728 matrix and lists the six lowest levels beside the sorted `E₀ + Σn_kω_k`:

```text
--- Example 3.4: Three coupled oscillators are three independent modes
  level   exact        E0 + n.omega   occupation (n1 n2 n3)
     0   2.013670     2.013670       0 0 0   vacuum
     1   2.779037     2.779037       1 0 0   w1
     2   3.427883     3.427883       0 1 0   w2
     3   3.544404     3.544403       2 0 0   2w1
     4   3.861429     3.861429       0 0 1   w3
     5   4.193250     4.193250       1 1 0   w1 + w2
largest deviation 1.3e-07 (level 3)
```

Nothing in the matrix knows about normal modes, yet its levels are the vacuum, one quantum in mode 1, one in mode 2, two in mode 1, one in mode 3, and one each in modes 1 and 2. Two quanta of the soft mode, `2ω_1 = 1.531`, cost less than one of the stiffest, `ω_3 = 1.848`, so a two-quantum state sits below level 4. The only disagreement is a truncation error of `1.3 × 10⁻⁷` in level 3, explained next. In the language of particles: the vacuum has none, single particles cost `ω_1`, `ω_2` or `ω_3`, and the energies of several particles simply add. That is what "free" means in "free field".

#### Truncation Error

A state with two quanta in normal mode 1 spreads them over all three sites and needs site components with several quanta. Truncation removes the top components, so levels with more quanta converge more slowly.

**Example 3.5** (Truncation error against levels per site). The program repeats the diagonalization for `nmax = 4, 6, …, 12` and prints the errors of the ground state and of the two-quantum level 3:

```text
--- Example 3.5: Truncation error against levels per site
  nmax   dimension   |E0 error|   |E3 error| (two quanta in mode 1)
     4          64   4.7e-04      6.5e-02
     6         216   9.7e-06      3.5e-03
     8         512   1.9e-07      1.4e-04
    10        1000   3.8e-09      4.4e-06
    12        1728   7.4e-11      1.3e-07
```

Both errors fall geometrically as levels are added: by about 50 per two levels for the ground state, and by a factor growing from about 20 to 35 for level 3. The excited level is always worse, by a factor of about 140 at `nmax = 4` and 1800 at `nmax = 12`, because its wave function reaches further up each site's ladder. Geometric convergence is typical of a smooth, Gaussian-like wave function in oscillator states. The notebook plots these errors.

#### Exercises

**Exercise 3.4.** Why does the ground-state error in Example 3.5 fall faster than the error of the two-quantum level?

<details><summary>Answer</summary>

The ground state is close to the site vacuum (94.6% overlap, Example 3.3); its high site levels are reached only by repeated pair creation `b_i†b_j†`. The level with two quanta in mode 1 starts with two quanta to distribute, so it has more weight on every high site level, and the truncation throws away more of it.

</details>

**Exercise 3.5.** Quantize a periodic ring of three sites with `a = 1` and `m = 1` (`lattice_kg_stiffness(3, 1.0, 1.0)`). Predict its six lowest levels, including degeneracies, and check them with `chain_fock_hamiltonian` at `nmax = 10`.

<details><summary>Answer</summary>

On the ring `K = 3·1 − (shift + shift⁻¹)`, with eigenvalues `3 − 2cos(2πn/3)`: `1` for `n = 0` and `4` for `n = ±1`. So `ω = 1, 2, 2` and `E₀ = 2.5`. The levels are `2.5` (vacuum), `3.5` (one quantum in the uniform mode), `4.5` three times (two quanta in the uniform mode, or one in either of the two `ω = 2` modes) and `5.5`. The program finds `2.500000, 3.500000, 4.500000, 4.500000, 4.500000, 5.500000`. The two `ω = 2` modes are the running waves `k = ±2π/3`: a particle moving to the left and one moving to the right.

</details>

**Exercise 3.6.** How large is the site-basis matrix for ten sites with `nmax = 12`? What does this say about solving a field theory by diagonalizing it in the site basis, and what does the normal-mode picture buy?

<details><summary>Answer</summary>

`12¹⁰ ≈ 6.2 × 10¹⁰` states; a dense matrix would need about `3 × 10²²` bytes. Brute force fails beyond a few sites. Normal modes reduce the free problem to diagonalizing the `n × n` matrix `K`, which is why the free field is solvable; interactions, which couple the modes, bring the difficulty back (Chapter 5).

</details>

