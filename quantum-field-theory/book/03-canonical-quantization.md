# Chapter 3 — Canonical Quantization of the Free Scalar Field

A classical field is a mattress of springs: at every point of space there is a coordinate, the value of the field, and neighbouring coordinates are tied together so that a disturbance spreads. [Chapter 2](02-classical-fields.md) wrote that mattress down as a Lagrangian, derived the Klein–Gordon equation from it, and built it as a chain of masses and springs with normal-mode frequencies `ω(k) = √(m² + (2/a)² sin²(ka/2))`. This chapter quantizes it. The recipe is the one you know from the harmonic oscillator, applied to every normal mode at once, and the result is the book's first quantum field theory, with particles appearing as the quanta of the field.

The chapter does this twice. First on a computer, where three coupled sites are quantized by brute force as a 1728 × 1728 matrix whose spectrum is that of three independent oscillators. Then in the continuum, where the field `φ(x)` is expanded in creation and annihilation operators `a_p†` and `a_p`, the canonical commutator is shown to be equivalent to `[a_p, a_q†] = (2π)³δ³(p − q)`, and the Hamiltonian becomes a sum over modes. Fock space, the space of states with any number of particles, follows with no further assumption, and so does the fact that the particles are bosons.

The same calculation produces an embarrassment: every mode carries a zero-point energy `½E_p`, so the energy of the empty vacuum is infinite. Normal ordering removes the infinite constant, because without gravity only energy differences are observable. What cannot be removed is how the zero-point energy changes when boundaries move, and that change is finite and attractive. It is the Casimir effect, which the last sub chapter computes in one dimension with three regulators, finding `E_Cas = −π/(24L)` each time.

After this chapter you will be able to quantize coupled oscillators through their normal modes, write the free scalar field in terms of `a_p` and `a_p†`, build and normalize multi-particle states, explain why `d³p/(2E_p)` is the natural momentum measure, and separate the cutoff-dependent from the physical part of a divergent mode sum. [Chapter 4](04-propagators.md) uses the mode expansion to compute the propagator; [Chapter 5](05-feynman-diagrams.md) adds interactions. Units are natural, `ħ = c = 1`, with metric `(+, −, −, −)`, and momentum states are normalized as `⟨p|q⟩ = 2E_p(2π)³δ³(p − q)`. The module `qft.py` supplies the chain and Casimir functions, the program `book/examples/ch03.py` checks every number quoted below, and the notebook `notebooks/ch03-canonical-quantization.ipynb` draws the plots described in words.

## 3.1 From Oscillators to a Quantum Field

A quantum field is a very large number of coupled quantum oscillators. This sub chapter takes that literally: it quantizes one oscillator, then a few coupled ones, and checks on a computer that "quantize, then find the normal modes" and "find the normal modes, then quantize" agree. The continuum theory of [Sub chapter 3.2](#32-the-free-scalar-field-as-operators) is this calculation with the number of oscillators sent to infinity.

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

**Example 3.3** (The chain Hamiltonian in the site basis). For the three-site chain of Example 3.2 with `nmax = 12`, every site has `Ω = √K_jj = √2`, and the coupling coefficient is `K_ij/(2Ω) = −1/(2√2)`. The program also computes the probability that the site vacuum is found in the true ground state, `|⟨000|0⟩|²`, and compares it with the squared overlap of two Gaussians. The coupled ground state is `ψ₀ ∝ exp(−½φᵀ√K φ)`, the site vacuum is `exp(−½Ωφᵀφ)`, and for normalized Gaussians `exp(−½φᵀAφ)` and `exp(−½φᵀBφ)` the overlap is `(det A det B)^{1/4}/det((A + B)/2)^{1/2}`, so the probability is `(det A det B)^{1/2}/det((A + B)/2)`:

```text
--- Example 3.3: The chain Hamiltonian in the site basis
dimension 1728 = 12^3;  max |H - H^T| = 0.0
site frequency Omega = sqrt(K_jj) = 1.414214;  coupling K_ij/(2 Omega) = -0.353553
<000|H|000> = 3 Omega/2 = 2.121320   true ground energy 2.013670
|<000|0>|^2 = 0.946192   Gaussian overlap formula 0.946192
```

The bound `3/√2 = 2.121320` lies above the true `2.013670`. The site vacuum has 94.6% of its weight in the true vacuum; the rest is in states with pairs of site quanta, created by the `b_i†b_j†` terms. The vacuum of coupled oscillators is not the product of the uncoupled vacua, as the interacting vacuum of [§5.1.3](05-feynman-diagrams.md#513-the-interacting-vacuum-and-the-gell-mannlow-formula) is not the free one.

#### Three Oscillators Are Three Independent Modes

The decoupling argument of [§3.1.1](#311-one-oscillator-then-many) predicts the whole spectrum. Every eigenstate is labelled by three occupation numbers `(n_1, n_2, n_3)`, the number of quanta in each normal mode, with energy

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

`12¹⁰ ≈ 6.2 × 10¹⁰` states; a dense matrix would need about `3 × 10²²` bytes. Brute force fails beyond a few sites. Normal modes reduce the free problem to diagonalizing the `n × n` matrix `K`, which is why the free field is solvable; interactions, which couple the modes, bring the difficulty back ([Chapter 5](05-feynman-diagrams.md)).

</details>

## 3.2 The Free Scalar Field as Operators

The chain of [Sub chapter 3.1](#31-from-oscillators-to-a-quantum-field) had a handful of sites; the Klein–Gordon field has one at every point of space. This sub chapter does the bookkeeping on a periodic lattice, where every sum is finite and checkable, and then lets the spacing go to zero and the box grow. The result is the mode expansion of the free scalar field, the most used formula of the rest of the book.

### 3.2.1 The Mode Expansion of the Field

On a ring every site looks like every other, so the normal modes are waves `e^{ikx}`, and their quantized amplitudes are the operators `a_k`.

#### From the Ring to Fourier Modes

Start from the lattice Lagrangian of [§2.2.1](02-classical-fields.md#221-the-chain-as-a-discretized-field), in which each site carries the mass `a` of a length `a` of field:

    L = a Σ_j [ ½φ̇_j² − (φ_{j+1} − φ_j)²/(2a²) − ½m²φ_j² ].

The momentum conjugate to `φ_j` is `π_j = ∂L/∂φ̇_j = aφ̇_j`, and the Hamiltonian is

    H = Σ_j [ π_j²/(2a) + a(φ_{j+1} − φ_j)²/(2a²) + (a/2)m²φ_j² ] = Σ_j π_j²/(2a) + (a/2) φᵀKφ.

A rescaling `φ̃_j = √a φ_j`, `π̃_j = π_j/√a` keeps `[φ̃_j, π̃_l] = iδ_jl` and turns this into the unit-mass form `H = ½Σπ̃_j² + ½φ̃ᵀKφ̃` of [§3.1.1](#311-one-oscillator-then-many), so the frequencies are those of `K` whatever the masses. The continuum quantities are the field `φ(x_j) = φ_j` and the *momentum density* `Π(x_j) = π_j/a = φ̇_j`, with

    [φ(x_j), Π(x_l)] = iδ_jl/a.

As `a → 0`, `δ_jl/a` becomes `δ(x − y)`: zero unless the points coincide, with `aΣ_l`, the lattice `∫ dy`, equal to 1. This is the equal-time commutator `[φ(x), π(y)] = iδ(x − y)` in finite form.

On a ring of `N` sites with `L = Na`, the matrix `K` commutes with a shift by one site, so its eigenvectors are the plane waves `e^{ikx_j}` with `e^{ikL} = 1`, that is `k = 2πn/L`. Substituting into `Kφ = ω²φ` gives the lattice dispersion relation of [§2.2.2](02-classical-fields.md#222-normal-modes-and-the-lattice-dispersion-relation),

    ω(k)² = m² + (2/a)² sin²(ka/2),

computed by `lattice_kg_dispersion(k, a, m)`. Distinct modes have `n = −N/2 + 1, …, N/2`, because `k` and `k + 2π/a` give the same values on the sites. At fixed `k`, as `a → 0`, `(2/a) sin(ka/2) → k` and the frequency becomes `E_k = √(k² + m²)`, the relativistic energy of a particle of momentum `k` and mass `m`.

**Example 3.6** (Normal modes of a ring are Fourier modes). The program builds a ring with `N = 16`, `a = 0.5`, `m = 1` (so `L = 8`), takes the square roots of the eigenvalues of `K`, and compares them with the dispersion relation at `k = 2πn/L` and with the continuum energy:

```text
--- Example 3.6: Normal modes of a ring are Fourier modes
ring N = 16, a = 0.5, m = 1.0, L = 8: k = 2 pi n/L, n = -7 ... 8
    n      k       omega (eigenvalues of K)   lattice dispersion   continuum sqrt(k^2 + m^2)
    0   0.0000        1.000000              1.000000            1.000000
    1   0.7854        1.268449              1.268449            1.271554
    2   1.5708        1.828427              1.828427            1.862096
    4   3.1416        3.000000              3.000000            3.296908
    8   6.2832        4.123106              4.123106            6.362265
max |sorted eigenfrequencies - sorted dispersion| < 1e-12: True
```

All sixteen eigenfrequencies are the dispersion relation at the allowed `k`. The uniform mode `n = 0` oscillates at `ω = m`, the whole field rising and falling together. Low modes agree with `√(k² + m²)` to a fraction of a percent, while the top of the band, `k = π/a`, sits at `√(m² + 4/a²) = 4.123106` instead of 6.36: the lattice is a good field theory only for wavelengths much longer than `a`. Every mode except `n = 0` and `n = 8` is doubly degenerate, a wave running left and one running right.

#### The Mode Expansion

Each mode `k` of the ring is an oscillator of frequency `ω_k` with ladders `a_k`, `a_k†`, `[a_k, a_q†] = δ_kq`. Since the modes are complex waves, the field contains `a_k e^{ikx}` and its Hermitian conjugate. Define the *mode functions*

    u_k(x) = e^{ikx} / √(2ω_k L),

and expand

    φ(x_j) = Σ_k [ u_k(x_j) a_k + u_k*(x_j) a_k† ],      Π(x_j) = Σ_k (−iω_k) [ u_k(x_j) a_k − u_k*(x_j) a_k† ].

The second line follows because each `a_k` oscillates as `e^{−iω_kt}` ([§3.2.2](#322-hamiltonian-momentum-and-time-evolution)) and `Π = φ̇`. In the normalization `1/√(2ω_kL)`, the `1/√L` makes the plane waves orthonormal under `aΣ_j`, and the `1/√(2ω_k)` is the oscillator's own `q = (a + a†)/√(2ω)` from [§3.1.1](#311-one-oscillator-then-many). Only `[a_k, a_k†] = 1` contributes to the commutator:

    [φ(x), Π(y)] = Σ_k iω_k [ u_k(x)u_k*(y) + u_k*(x)u_k(y) ] = (i/L) Σ_k cos k(x − y).

The `ω_k` from `Π` cancels the `1/(2ω_k)` of the mode functions, the two terms supplying the 2. On the lattice `Σ_k e^{ik(x_j − x_l)} = Nδ_jl`, the completeness of the discrete Fourier transform, so

    [φ(x_j), Π(x_l)] = (i/L)·Nδ_jl = iδ_jl/a,

exactly the canonical commutator. The same algebra gives `[φ(x), φ(y)] = (i/L)Σ_k sin k(x − y)/ω_k`, which vanishes because the summand is odd in `k` while `ω_k` is even.

**Example 3.7** (The mode expansion gives the canonical commutator). On a ring with `N = 8`, `a = 0.5`, `m = 1`, the program forms the three commutator sums as `8 × 8` matrices of numbers, and repeats the first with a wrong normalization:

```text
--- Example 3.7: The mode expansion gives the canonical commutator
ring N = 8, a = 0.5, m = 1.0:  [phi(x_j), Pi(x_l)] = sum_k i omega_k (u_k(x_j) u_k*(x_l) + c.c.)
diag of [phi, Pi]/i = 2.000000 2.000000 2.000000 2.000000 2.000000 2.000000 2.000000 2.000000   (1/a = 2)
off-diagonal [phi, Pi], [phi, phi] and [Pi, Pi] all below 1e-13: True
with 1/sqrt(omega L) in place of 1/sqrt(2 omega L): [phi, Pi]/i on the diagonal = 4.000000
```

The commutator is `i/a` on the diagonal and zero elsewhere. The last line shows a common slip: forgetting the `2` in `√(2ω)` doubles the commutator.

The continuum limit is now renaming. In three dimensions, put the field in a periodic box of volume `V`; each momentum cell has volume `(2π)³/V`, so

    Σ_p f(p) → V ∫ d³p/(2π)³ f(p),

and `V δ_pq → (2π)³δ³(p − q)`, since both give the same result against a smooth function. With `a_p = √V a_k` the volume drops out, and

    φ(x) = ∫ d³p/(2π)³ (2E_p)^{−1/2} ( a_p e^{ip·x} + a_p† e^{−ip·x} ),
    π(x) = ∫ d³p/(2π)³ (−i)(E_p/2)^{1/2} ( a_p e^{ip·x} − a_p† e^{−ip·x} ),

at time `t = 0`, with `E_p = √(p² + m²)`, `p·x` the ordinary three-dimensional dot product, and

    [a_p, a_q†] = (2π)³ δ³(p − q),        [a_p, a_q] = [a_p†, a_q†] = 0.

Every `d³p` comes with `(2π)⁻³` and every momentum delta with `(2π)³`; with that rule the `2π`s take care of themselves.

#### Inverting the Expansion

The converse shows that the `a_p` are no extra assumption: defined from any field with `[φ(x), π(y)] = iδ³(x − y)`, they are ladder operators. Project onto a plane wave, using `∫ d³x e^{i(q − p)·x} = (2π)³δ³(p − q)`:

    ∫ d³x e^{−ip·x} φ(x) = (2E_p)^{−1/2} ( a_p + a_{−p}† ),
    ∫ d³x e^{−ip·x} π(x) = −i(E_p/2)^{1/2} ( a_p − a_{−p}† ).

Multiply the first line by `√(E_p/2)`, the second by `i/√(2E_p)`, and add. The coefficients of `a_p` are `½ + ½`, and those of `a_{−p}†` cancel:

    a_p = ∫ d³x e^{−ip·x} [ √(E_p/2) φ(x) + i π(x)/√(2E_p) ].

Now compute `[a_p, a_q†]` from the canonical commutator alone. The cross terms give `[√(E_p/2)φ(x), −iπ(y)/√(2E_q)] = ½√(E_p/E_q) δ³(x − y)` and `[iπ(x)/√(2E_p), √(E_q/2)φ(y)] = ½√(E_q/E_p) δ³(x − y)`. The `y` integral sets `y = x`, and the `x` integral gives `(2π)³δ³(p − q)`, at which point `E_p = E_q` and the two halves add to 1:

    [a_p, a_q†] = (2π)³δ³(p − q) · ½(√(E_p/E_q) + √(E_q/E_p)) = (2π)³δ³(p − q).

In the same way `[a_p, a_q] = 0`, because there the two halves enter with opposite signs. So the canonical commutator holds *if and only if* the ladder commutators do: the two are the same statement in two bases, one labelled by position and one by momentum.

**Example 3.8** (Inverting the expansion: a_k and a_k+ are canonical). On the ring of Example 3.7 the program writes each `a_k` as a linear combination `a Σ_j e^{−ikx_j}(ω_kφ_j + iΠ_j)/√(2ω_kL)`, the lattice form of the inversion. It then computes every commutator `[a_k, a_q†]` and `[a_k, a_q]` from `[φ_j, Π_l] = iδ_jl/a` alone, and finally rebuilds `φ_j` from the `a_k`:

```text
--- Example 3.8: Inverting the expansion: a_k and a_k+ are canonical
8 modes: max |[a_k, a_q+] - delta_kq| < 1e-14: True
         max |[a_k, a_q]| < 1e-14: True
phi_j rebuilt from a_k, a_k+ equals phi_j (no Pi part) to 1e-14: True
```

The map from the sixteen `(φ_j, Π_j)` to the sixteen `(a_k, a_k†)` preserves every commutator and is invertible: it is *canonical*, or *symplectic*. Quantizing a field mode by mode is legitimate because the weighted Fourier transform is such a map.

#### Exercises

**Exercise 3.7.** Fill in the step from the projections `∫ d³x e^{−ip·x}φ(x)` and `∫ d³x e^{−ip·x}π(x)` to the formula for `a_p`. Then write the corresponding formula for `a_p†`.

<details><summary>Answer</summary>

In the `φ` projection the `a_q` term forces `q = p` and the `a_q†` term `q = −p`, with `E_{−p} = E_p`; the `π` projection has the extra factors `∓i√(E_p/2)`. Weighting and adding gives `a_p`. Its conjugate is `a_p† = ∫ d³x e^{ip·x}[√(E_p/2)φ(x) − iπ(x)/√(2E_p)]`, since `φ` and `π` are Hermitian.

</details>

**Exercise 3.8.** Show that `[φ(x), φ(y)] = 0` at equal times relies on `E_p = E_{−p}`. Is that an accident of the Klein–Gordon field?

<details><summary>Answer</summary>

`[φ(x), φ(y)] = ∫ d³p/(2π)³ (1/2E_p)(e^{ip·(x − y)} − e^{−ip·(x − y)})`. Relabelling `p → −p` in the second term makes it equal to the first if `E_{−p} = E_p`, and they cancel. That symmetry is rotation invariance of the dispersion relation, which `√(p² + m²)` has; no accident.

</details>

**Exercise 3.9.** On the ring of Example 3.6 (`a = 0.5`, `L = 8`, `m = 1`), find the smallest `n > 0` for which the lattice frequency differs from `E_k` by more than 1%. Compare the `n = 1` error with the estimate `−k⁴a²/(24ω²)` of [§2.2.2](02-classical-fields.md#222-normal-modes-and-the-lattice-dispersion-relation).

<details><summary>Answer</summary>

The relative errors `ω/E_k − 1` for `n = 1, …, 4` are `−0.0024, −0.0181, −0.0479, −0.0901`, so `n = 2` is the first beyond 1%. For `n = 1`, `k = π/4` and `−k⁴a²/(24ω²) = −0.0024`, in agreement.

</details>

### 3.2.2 Hamiltonian, Momentum and Time Evolution

In modes, energy and momentum become sums and time dependence becomes a phase per mode: "independent oscillators" in operator form.

#### The Hamiltonian as a Sum over Modes

Substitute the mode expansions into `ℋ = ½π² + ½(∇φ)² + ½m²φ²` of [§2.1.2](02-classical-fields.md#212-the-kleingordon-field-and-its-hamiltonian), with `∇φ = ∫ d³p/(2π)³ (2E_p)^{−1/2}(ip a_p e^{ip·x} − ip a_p† e^{−ip·x})`. Each term of `H = ∫ d³x ℋ` is a double momentum integral, and the `x` integral turns the exponentials into a delta function. There are three kinds of term.

*Terms with `a_pa_q`.* The exponential is `e^{i(p + q)·x}`, so `q = −p`. The three pieces of `ℋ` contribute, per unit of `a_pa_{−p}`,

    π²: (−i)²(E_p/2) = −E_p/2,     (∇φ)²: (ip)·(−ip)/(2E_p) = p²/(2E_p),     m²φ²: m²/(2E_p),

which add to `−E_p/2 + (p² + m²)/(2E_p) = 0`, and the `a_p†a_q†` terms vanish likewise. They would change the number of quanta by two, and they cancel precisely because `E_p² = p² + m²`.

*Terms with `a_pa_q†` and `a_p†a_q`.* The exponential is `e^{i(p − q)·x}`, so `q = p`, and the three pieces contribute `E_p/2 + p²/(2E_p) + m²/(2E_p) = E_p` to each ordering. With the overall `½` of `ℋ`,

    H = ∫ d³p/(2π)³ (E_p/2) ( a_pa_p† + a_p†a_p ) = ∫ d³p/(2π)³ E_p ( a_p†a_p + ½[a_p, a_p†] ).

The first term counts quanta of energy `E_p`; the second is the constant sum of `½E_p` over modes, the subject of [Sub chapter 3.4](#34-the-vacuum-energy-and-the-casimir-effect).

**Example 3.9** (Zero-point energy of a ring: mode sum and energy density). For a ring with `m = 1`, `a = 0.5`, the program computes `E₀ = ½Σ_kω_k` from the eigenvalues of `K` (`chain_zero_point_energy`) and from the dispersion relation, and compares both with `L` times the infinite lattice's vacuum energy density `ε_vac = ½∫_{−π/a}^{π/a} (dk/2π) ω(k)`, found by quadrature:

```text
--- Example 3.9: Zero-point energy of a ring: mode sum and energy density
  m = 1, a = 0.5:  E0 = (1/2) sum_k omega_k  against  L x eps_vac,  eps_vac = (1/2) int dk/(2 pi) omega(k)
  vacuum energy density eps_vac = 2.8056710511
     N     L    E0 (eigenvalues)   sum of dispersion   L x eps_vac       difference
    16     8   22.4453136793      22.4453136793     22.4453684089   -5.47e-05
    32    16   44.8907368041      44.8907368041     44.8907368178   -1.37e-08
    64    32   89.7814736356      89.7814736356     89.7814736356    < 1e-12
  m' = (2/a) asinh(ma/2) = 0.989866;  ratio of differences L = 8 -> 16: 2.511e-04,  e^(-8 m')/sqrt(2) = 2.572e-04
```

The interesting column is the last: the zero-point energy is almost exactly a density times the length, because `Σ_k` over `k = 2πn/L` is a Riemann sum for `L∫dk/2π`, and for a smooth periodic integrand such sums converge exponentially. The leftover, the part that "knows" the size of the box, is `−5.5 × 10⁻⁵` at `L = 8` and shrinks by `2.5 × 10⁻⁴` when `L` doubles, close to `e^{−8m′}/√2` with `m′ = (2/a) asinh(ma/2)`, the lattice's version of the mass. A massive field feels its box only through quanta that wrap around it, at a cost `e^{−mL}`. For `m = 0` the leftover falls only like `1/L`: it is the Casimir energy of [Sub chapter 3.4](#34-the-vacuum-energy-and-the-casimir-effect).

#### Momentum and the Heisenberg Picture

The momentum of the field is the Noether charge of spatial translations, `P = −∫ d³x π∇φ` ([§2.3.2](02-classical-fields.md#232-energy-and-momentum-the-canonical-tensor)). Substituting the mode expansions, the same three kinds of term appear. The `a_pa_{−p}` terms carry a factor `p` times an expression even in `p`, and vanish when integrated over all `p`. So do the constant terms, which are `∫ d³p p` times a constant. What remains is

    P = ∫ d³p/(2π)³ p a_p†a_p.

Each quantum carries momentum `p` and energy `E_p = √(p² + m²)`: a relativistic particle of mass `m`, put in by nobody.

The time dependence follows from the Heisenberg equation `ȧ_p = i[H, a_p]`. Since `[a_q†a_q, a_p] = −(2π)³δ³(p − q)a_p`, we have `[H, a_p] = −E_pa_p`, and therefore

    a_p(t) = e^{iHt} a_p e^{−iHt} = a_p e^{−iE_pt},        a_p†(t) = a_p† e^{iE_pt}.

Putting these phases into the expansion gives the field at any time,

    φ(x, t) = ∫ d³p/(2π)³ (2E_p)^{−1/2} ( a_p e^{−i(E_pt − p·x)} + a_p† e^{i(E_pt − p·x)} ).

In four-vector notation the exponent is `∓ip·x`, with the Lorentz scalar `p·x = p⁰t − p·x` and `p⁰ = E_p`. The operator `a_p` multiplies the *positive-frequency* solution `e^{−iE_pt}`, and `a_p†` the *negative-frequency* one `e^{+iE_pt}`. The negative-energy solutions that troubled the one-particle Klein–Gordon equation (the advanced quantum mechanics book, §12.1.2) are no longer states: they are the coefficients of creation operators, and every state the field creates has positive energy.

**Example 3.10** (Heisenberg picture: a(t) = a e^{-i omega t}). For one oscillator with `ω = 2`, the program forms `e^{iHt}ae^{−iHt}` with SciPy's matrix exponential on 30 levels. It then prepares a *coherent state* `|α⟩ = e^{−|α|²/2}Σ_n αⁿ/√(n!)|n⟩` with `α = 1.5` (the quantum mechanics book, §5.3.1), evolves it, and compares the expectation value of `φ = (a + a†)/√(2ω)` with the classical oscillation `√(2/ω) α cos ωt`:

```text
--- Example 3.10: Heisenberg picture: a(t) = a e^{-i omega t}
omega = 2, t = 0.7: max |e^(iHt) a e^(-iHt) - a e^(-i omega t)| < 1e-13: True
coherent state alpha = 1.5:   t    <phi(t)>     sqrt(2/omega) alpha cos(omega t)
                             0.0   +1.50000000   +1.50000000
                             0.4   +1.04506006   +1.04506006
                             0.7   +0.25495071   +0.25495071
                             1.2   -1.10609057   -1.10609057
```

The annihilation operator turns at the mode's frequency, and the coherent state's field follows the classical solution to eight digits. A classical field, such as a radio wave, sits inside the quantum field as a coherent state of many quanta in one mode. [Chapter 8](08-photons.md#822-mode-expansion-and-fock-space) quantizes the electromagnetic field the same way, mode by mode.

#### Exercises

**Exercise 3.10.** Derive `P = ∫ d³p/(2π)³ p a_p†a_p` from `P = −∫ d³x π∇φ`, showing explicitly why the `a_pa_{−p}` terms and the constant term drop out.

<details><summary>Answer</summary>

The `a_pa_q` term has `q = −p`, and the product of `−(−i)√(E_p/2)` from `−π` with `iq(2E_q)^{−1/2}` from `∇φ` makes it `∫ d³p/(2π)³ (p/2) a_pa_{−p}`. Since `a_pa_{−p} = a_{−p}a_p`, relabelling `p → −p` shows the integral equals minus itself, hence zero; likewise for `a_p†a_{−p}†`. The mixed terms give `½∫ p (a_pa_p† + a_p†a_p) = ∫ p a_p†a_p + ½∫ p [a_p, a_p†]`, and the last term is `½(2π)³δ³(0)∫ d³p p/(2π)³ = 0` by symmetry. Unlike the energy, the vacuum momentum needs no subtraction.

</details>

**Exercise 3.11.** Show that the field `φ(x, t)` above satisfies the Klein–Gordon equation `(∂_t² − ∇² + m²)φ = 0` as an operator equation.

<details><summary>Answer</summary>

On `e^{∓i(E_pt − p·x)}`, `∂_t² − ∇² + m²` gives `−E_p² + p² + m² = 0`, and `a_p`, `a_p†` are constants. The quantum field obeys the classical equation; the quantum content is in the commutators.

</details>

**Exercise 3.12.** In Example 3.10 the identity `e^{iHt}ae^{−iHt} = ae^{−iωt}` held to `10⁻¹³` although the truncated `[a, a†]` is wrong on the top level. Why?

<details><summary>Answer</summary>

The truncated `H` is exactly `diag(ω(n + ½))` and the truncated `a` keeps its true elements, so `⟨n − 1|e^{iHt}ae^{−iHt}|n⟩ = √n e^{iω(n − ½)t}e^{−iω(n + ½)t} = √n e^{−iωt}` exactly. The truncation preserves `[H, a] = −ωa`; it spoils only `[a, a†]`.

</details>

**Exercise 3.13.** In the continuum, the finite-size part of the zero-point energy of a massive scalar on a circle of length `L` is `−(m/π)Σ_{n≥1} K₁(nmL)/n`, with `K₁` a modified Bessel function. Evaluate it for `m = 1`, `L = 4`, compare with a fine lattice (`N = 256`, `a = L/N`), and show that it tends to `−π/(6L)` as `m → 0`.

<details><summary>Answer</summary>

The formula gives `−0.00399859`; the lattice `E₀ − Lε_vac` is `−0.00400292` at `N = 64` and `−0.00399887` at `N = 256`, converging to it. For small argument `K₁(z) ≈ 1/z`, so the sum becomes `−(1/(πL))Σ1/n² = −(1/(πL))(π²/6) = −π/(6L)`, which is the periodic Casimir energy of Exercise 3.26. For large `mL` only `n = 1` matters, and `K₁(z) ≈ √(π/2z)e^{−z}` gives the `L^{−1/2}e^{−mL}` decay seen in Example 3.9.

</details>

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

which falls off like `e^{−m|x − y|}` and becomes the propagator of [Chapter 4](04-propagators.md). At `x = y` it diverges (Exercise 3.21): only field values averaged over a region have finite fluctuations, a first sign that a quantum field is too rough to evaluate at a point.

#### One-Particle States and Their Normalization

A *one-particle state* of momentum `p` is

    |p⟩ = √(2E_p) a_p†|0⟩.

It satisfies `H|p⟩ = E_p|p⟩` (after normal ordering, [§3.4.1](#341-the-infinite-zero-point-energy-and-normal-ordering)) and `P|p⟩ = p|p⟩`, because `[a_q†a_q, a_p†] = (2π)³δ³(p − q)a_p†`. Its normalization follows from the commutator,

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

Each end site is tied to a wall held at `φ = 0`, which does not fluctuate; the middle site is tied only to fluctuating sites, and moves most in the soft mode (`O_21 = 0.707`). Dirichlet walls suppress vacuum fluctuations near them, the change that the Casimir effect of [Sub chapter 3.4](#34-the-vacuum-energy-and-the-casimir-effect) measures.

</details>

### 3.3.2 Many Particles and Bose Statistics

Repeated creation operators make many-particle states, and the commutators make the particles indistinguishable bosons.

#### Symmetric States and Occupation Numbers

A two-particle state is `|p_1, p_2⟩ = √(2E_1 2E_2) a_{p_1}†a_{p_2}†|0⟩`, and since `[a_{p_1}†, a_{p_2}†] = 0`, `|p_1, p_2⟩ = |p_2, p_1⟩`. The quantum mechanics book, §12.1.1, had to postulate exchange symmetry; here it is built in. A state is described by its *occupation numbers* `{n_p}`, how many quanta are in each mode, and "which quantum is in which mode" has no meaning, as a bank balance records how many pounds are in an account but not which pound is which.

Counting differs accordingly. With `M` modes, two distinguishable particles have `M²` states; bosons have one per unordered pair, doubles included, `M(M + 1)/2`; fermions ([Chapter 7](07-dirac-field.md)) cannot double up and have `M(M − 1)/2`.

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

Both kinds of quanta have mass `m` and positive energy, and opposite charge: *particles* and *antiparticles*. The negative-charge solutions of [Chapter 2](02-classical-fields.md#233-the-u1-charge-of-the-complex-field) have become antiparticles of positive energy. A real field is the case `a_p = b_p`, whose quanta are their own antiparticles.

**Example 3.15** (The complex field: particles and antiparticles). One mode of a complex field is two real oscillators, here with `ω = 1` and eight levels each (`chain_fock_hamiltonian` with `K = diag(1, 1)`). In terms of `φ_1`, `φ_2` and their momenta the charge is `Q = φ_2π_1 − φ_1π_2`, minus the angular momentum of the two-dimensional oscillator. The program forms it from the site operators and evaluates energy and charge on states built with `a†` and `b†`:

```text
--- Example 3.15: The complex field: particles and antiparticles
phi = (phi_1 + i phi_2)/sqrt2, omega = 1, 8 levels per real mode
Noether charge phi_2 pi_1 - phi_1 pi_2 equals a+a - b+b to 1e-14: True
  state        energy   charge
  |0>          1.000000   +0.000000
  a+|0>        2.000000   +1.000000
  b+|0>        2.000000   -1.000000
  a+ b+|0>     3.000000   +0.000000
  a+ a+|0>     3.000000   +2.000000
charges of the three two-quantum states: -2 +0 +2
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

`{a_p†, a_p†} = 0` gives `(a_p†)² = 0`: no mode holds two quanta (exclusion), and states are antisymmetric. For a spin-0 field this breaks causality: observables built from the field would fail to commute at spacelike separation. Pauli (1940) proved that integer-spin fields need commutators and half-integer-spin fields anticommutators, the spin–statistics theorem. [Chapter 4](04-propagators.md#421-a-c-number-commutator) computes the commutator outside the light cone; [Chapter 7](07-dirac-field.md#741-mode-expansion-and-the-sign-problem) quantizes the Dirac field with anticommutators.

</details>

## 3.4 The Vacuum Energy and the Casimir Effect

The Hamiltonian of [§3.2.2](#322-hamiltonian-momentum-and-time-evolution) contains the constant `∫ d³p/(2π)³ ½E_p[a_p, a_p†]`, the zero-point energy of every mode added up. This sub chapter shows that it is infinite, why that harms nothing measured without gravity, and how the same divergent sum yields a finite, physical force.

### 3.4.1 The Infinite Zero-Point Energy and Normal Ordering

Each of infinitely many oscillators contributes `½ω`.

#### The Vacuum Energy Diverges

The commutator `[a_p, a_p†] = (2π)³δ³(0)` is infinite, but in a box it has a meaning: `V δ_pq → (2π)³δ³(p − q)` from [§3.2.1](#321-the-mode-expansion-of-the-field) gives `(2π)³δ³(0) = V`. So

    E₀ = V ∫ d³p/(2π)³ ½E_p,

an energy density times the volume, which is what one expects of a uniform vacuum. The density diverges at large `p`. With a momentum cutoff `|p| < Λ` and `m = 0`, it is `(1/2π²)∫_0^Λ p²·½p dp = Λ⁴/(16π²)`. A divergence at large momentum, that is, at short distance, is called *ultraviolet*. The cutoff `Λ` stands for the scale where the theory stops being trusted, much as the lattice spacing `a` did for the chain.

**Example 3.16** (Vacuum energy density with a momentum cutoff). The program integrates the density `ρ(Λ, m) = ∫_{|p|<Λ} d³p/(2π)³ ½E_p` numerically and compares it with its closed form, `ρ = [Λ(2Λ² + m²)√(Λ² + m²) − m⁴ asinh(Λ/m)]/(32π²)`. It also computes the vacuum energy density of the one-dimensional massless lattice, `½∫_{−π/a}^{π/a} (dk/2π)(2/a)|sin(ka/2)|`:

```text
--- Example 3.16: Vacuum energy density with a momentum cutoff
  rho(Lambda, m) = int_{|p|<Lambda} d^3p/(2 pi)^3 E_p/2
    Lambda   m   numeric        closed form    rho/(Lambda^4/16 pi^2)
         1    0   6.332574e-03   6.332574e-03   1.00000000
        10    1   6.395030e+01   6.395030e+01   1.00986259
       100    1   6.333207e+05   6.333207e+05   1.00009997
  1D massless lattice, a = 1: (1/2) int_BZ dk/(2 pi) omega(k) = 0.63661977;  2/pi = 0.63661977
```

The density grows as `Λ⁴/(16π²)`, with a correction `m²Λ²/(16π²)`, the `1 + m²/Λ²` of the last column: the leading divergence comes from short wavelengths, where the mass is irrelevant. On the lattice the density is `2/(πa²)`, finite for any `a`; it returns in [§3.4.3](#343-a-lattice-regulator-and-regulator-independence).

#### Normal Ordering

Without gravity, experiments measure only energy differences: the energy carried off by a particle, the work done moving a wall. A kitchen scale with a bowl on it can be *tared* before the flour goes in, so that it reads the flour alone. *Normal ordering* is the tare of quantum field theory: the normal-ordered product `:…:` moves every `a†` to the left of every `a`, as if they commuted, so `:a_pa_q†: = a_q†a_p`. Then

    :H: = ∫ d³p/(2π)³ E_p a_p†a_p,        :H:|0⟩ = 0,

and all energies are measured from the vacuum. Any normal-ordered product has zero vacuum expectation value, since `a` acts first on the right and `a†` on the left. In [§5.2.1](05-feynman-diagrams.md#521-normal-ordering-and-contractions) normal ordering becomes half of Wick's theorem.

**Example 3.17** (What normal ordering subtracts). In a six-level truncation with `ω = 1`, the program compares the symmetric ordering `½(aa† + a†a)`, which is what the classical `½(p² + q²)` becomes, with its normal-ordered form `a†a`:

```text
--- Example 3.17: What normal ordering subtracts
nmax = 6, omega = 1
diag (1/2)(a a+ + a+ a) = 0.5 1.5 2.5 3.5 4.5 2.5
diag :same: = a+ a      = 0.0 1.0 2.0 3.0 4.0 5.0
difference              = 0.5 0.5 0.5 0.5 0.5 -2.5
```

On every correctly kept level, normal ordering subtracts exactly `½ω`; the `−2.5` on top is the sawn-off rung of Example 3.1. For the field the subtraction is `½E_p` per mode, the infinite `E₀`.

Is discarding an infinite constant legitimate? For the free field's dynamics, yes: a constant in `H` changes no equation of motion and no energy difference. It is not harmless in two places. Gravity couples to all energy, so a vacuum energy density acts as a cosmological constant, and the cutoff estimate is wrong by about 120 orders of magnitude (Exercise 3.20). And the zero-point energy depends on the boundary conditions: when a boundary moves, the change in `E₀` is an energy difference, and no tare removes it.

#### Exercises

**Exercise 3.20.** Take `Λ` equal to the Planck mass `M_Pl = √(ħc/G)c² ≈ 1.22 × 10¹⁹ GeV`, and compare `Λ⁴/(16π²)` with the observed dark-energy density, `ρ_Λ = Ω_Λ·3H₀²c²/(8πG)` with `H₀ = 67.4 km s⁻¹ Mpc⁻¹` and `Ω_Λ = 0.685`. Use `(ħc)³` to convert J/m³ to GeV⁴.

<details><summary>Answer</summary>

`ρ_Λ = 5.253 × 10⁻¹⁰ J/m³ = (2.24 meV)⁴`, `M_Pl = 1.2209 × 10¹⁹ GeV` and `M_Pl⁴/(16π²) = 1.41 × 10⁷⁴ GeV⁴`: a ratio of `10^{120.7}`. Either the estimate means nothing for gravity, or something cancels the vacuum energy to 120 digits. This is the cosmological-constant problem.

</details>

**Exercise 3.21.** Show that `⟨0|φ(x)²|0⟩ = ∫ d³p/(2π)³ 1/(2E_p)`, and that with a cutoff it grows like `Λ²/(8π²)`. What is `⟨0|:φ(x)²:|0⟩`?

<details><summary>Answer</summary>

Set `x = y` in Exercise 3.14. For `m = 0`, `(1/2π²)∫_0^Λ p²/(2p) dp = Λ²/(8π²)`, a quadratic divergence, which normal ordering removes: `⟨0|:φ²:|0⟩ = 0`. A product of fields at one point needs such a subtraction to be defined.

</details>

**Exercise 3.22.** Why can normal ordering not remove the Casimir energy of the next section?

<details><summary>Answer</summary>

Normal ordering subtracts `½ω` for each mode of a *given* set. Moving a wall changes the set, so the amount subtracted would depend on `L`, which is no longer a shift of the zero of energy. The physical question is how `½Σω` changes with `L`, independent of how the divergence is handled.

</details>

### 3.4.2 The Casimir Energy in One Dimension

Casimir (1948) predicted that two uncharged conducting plates in vacuum attract, because they change the zero-point energy of the electromagnetic field between them. A massless scalar between two points contains all the logic, and every step can be checked.

#### Modes Between Two Points and an Exponential Cutoff

A massless field with `φ = 0` at `x = 0` and `x = L` has standing waves `sin(nπx/L)`, `ω_n = nπ/L`, like the notes of a clamped guitar string. The zero-point energy `½Σ_n nπ/L` diverges. To *regulate* it, multiply each term by a factor that is 1 at low frequency and suppresses high ones; with `e^{−εω_n}` the sum is geometric. With `t = επ/L`,

    E(L, ε) = (π/2L) Σ_n n e^{−nt} = (π/2L) e^t/(e^t − 1)².

The second step uses `Σ_n n xⁿ = x/(1 − x)²` with `x = e^{−t}`. For small `t` the Laurent expansion of `e^t/(e^t − 1)²` is `1/t² − 1/12 + t²/240 − t⁴/6048 + …`, so

    E(L, ε) = L/(2πε²) − π/(24L) + O(ε²).

The first term diverges as `ε → 0` but is a density `1/(2πε²)` times `L`, the analogue of `Λ⁴/(16π²)`. The second, `E_Cas = −π/(24L)`, is finite and independent of `ε`, and gives `F = −dE_Cas/dL = −π/(24L²)`: the walls attract. The module sums term by term in `casimir_cutoff_energy(length, eps)`; `casimir_cutoff_finite_part` subtracts `L/(2πε²)`.

**Example 3.18** (The 1D Casimir energy with an exponential cutoff). At `L = 1`:

```text
--- Example 3.18: The 1D Casimir energy with an exponential cutoff
  L = 1: E(eps) = (1/2) sum (n pi/L) e^{-eps n pi/L}
      eps        E(eps)          L/(2 pi eps^2)    E - L/(2 pi eps^2)   -pi/24 + (pi/2)(t^2/240 - t^4/6048)
     0.100       15.785238        15.915494      -0.13025625          -0.13025626
     0.010     1591.418538      1591.549431      -0.13089323          -0.13089323
     0.001   159154.812192    159154.943092      -0.13089963          -0.13089963
  -pi/24 = -0.13089969
```

The energy grows a hundredfold per tenfold decrease of `ε`, nearly all bulk. The rest converges to `−π/24 = −0.1309` and matches the series through `t⁴` (at `ε = 0.1` the omitted `t⁶` term moves the last digit).

#### Why the Divergent Term Exerts No Force

The bulk term alone would exert an infinite force on the walls (with this cutoff, `−d/dL` of `L/(2πε²)` is `−1/(2πε²)`, a pull). It does not act, because the field also lives *outside*, and pushes back with the same energy density. Take a piston in a closed cylinder of length `L_tot`, with the partition at `L_1`: the bulk energy `(L_1 + L_2)/(2πε²) = L_tot/(2πε²)` does not depend on `L_1`, and only the finite parts do:

    E_piston = −(π/24)(1/L_1 + 1/L_2),        F = −∂E/∂L_1 = −(π/24)(1/L_1² − 1/L_2²).

**Example 3.19** (A piston: the bulk term exerts no force). With `L_tot = 10` and `ε = 0.01`, the program sums both chambers with `casimir_cutoff_energy`, subtracts `L_tot/(2πε²)`, and differentiates numerically:

```text
--- Example 3.19: A piston: the bulk term exerts no force
  box of total length 10, partition at L1, eps = 0.01:  E(L1) + E(L - L1) - L/(2 pi eps^2)
     L1     regulated sum      -pi/24 (1/L1 + 1/L2)     force, numeric    -(pi/24)(1/L1^2 - 1/L2^2)
     2.0     -0.08181149          -0.08181231            -0.030678          -0.030680
     3.0     -0.06233293          -0.06233319            -0.011873          -0.011873
     4.0     -0.05454141          -0.05454154            -0.004545          -0.004545
     5.0     -0.05235977          -0.05235988            +0.000000          +0.000000
```

The regulated energy follows the finite formula, up to the `t²/240` term. The force pulls the partition toward the nearer end. Each chamber's zero-point energy is infinite, yet what moves the partition is finite and regulator-free. The force comes from the modes *missing* between close walls: long wavelengths that fit outside but not inside.

#### Zeta-Function Regularization

There is a one-line shortcut. The *Riemann zeta function* `ζ(s) = Σ_n n^{−s}` converges for `s > 1` and has a unique analytic continuation to the rest of the complex plane, with `ζ(−1) = −B₂/2 = −1/12`, where `B₂ = 1/6` is a Bernoulli number. Replacing the divergent `Σn` by `ζ(−1)`,

    ½Σ_n nπ/L → (π/2L)ζ(−1) = −π/(24L).

This does not prove `1 + 2 + 3 + … = −1/12`. Every smooth regulator gives the bulk term plus the same constant, and the zeta continuation is a regulator whose bulk term is zero. The constant is visible in `Σ n e^{−nt} − 1/t² → −1/12`.

**Example 3.20** (Zeta-function regularization). The program evaluates `ζ(−1)` with `scipy.special.zeta`, and the subtracted exponential sum at two values of `t`:

```text
--- Example 3.20: Zeta-function regularization
scipy zeta(-1) = -0.0833333333   -B_2/2 = -1/12 = -0.0833333333
t = 0.1: sum n e^(-nt) - 1/t^2 = -0.0832916832   -1/12 + t^2/240 = -0.0832916667
t = 0.01: sum n e^(-nt) - 1/t^2 = -0.0833329167   -1/12 + t^2/240 = -0.0833329167
(pi/(2L)) zeta(-1) at L = 1: -0.13089969 = -pi/24
```

The exponential sum approaches `−1/12` with a `t²/240` correction, and the zeta value reproduces `−π/24` without any divergent term to subtract. Exercise 3.25 shows that a Gaussian cutoff leaves the same constant.

#### Exercises

**Exercise 3.23.** Replace the smooth cutoff by a sharp one, keeping modes with `n ≤ x = ΛL/π`. Show that the finite part then depends on the fractional part `f` of `x`, and that its average over `f` is `−1/12`.

<details><summary>Answer</summary>

`Σ_{n≤N} n = N(N + 1)/2` with `N = x − f` gives `x²/2 + x(½ − f) + (f² − f)/2`. At `x = 100, 100.25, 100.5` the program finds `Σn − x²/2 = 50.0000, 24.9688, −0.1250`. The term `x(½ − f)` grows with the cutoff and jumps whenever a mode crosses it, so the force acquires a cutoff-sized sawtooth: a sharp cutoff is a bad regulator. The constant `(f² − f)/2` averages to `(1/3 − 1/2)/2 = −1/12`.

</details>

**Exercise 3.24.** The Casimir force between plates in three dimensions needs `Σn³`. What value does zeta regularization assign to it?

<details><summary>Answer</summary>

`ζ(−3) = −B₄/4 = 1/120`, with `B₄ = −1/30`; SciPy gives `0.0083333333`. [Chapter 8](08-photons.md#841-zero-point-energy-between-plates) turns it into the `−π²/720` of the energy per unit area between plates.

</details>

**Exercise 3.25.** Use the Gaussian cutoff `e^{−(εω_n)²}` instead. Show with the Euler–Maclaurin formula that `Σ n e^{−(nt)²} = 1/(2t²) − 1/12 − t²/120 + …`, and check it numerically at `t = 0.01` and `t = 0.003`.

<details><summary>Answer</summary>

For `g(x) = x e^{−t²x²}`, Euler–Maclaurin gives `Σ_{n≥1} g(n) = ∫_0^∞ g − g(0)/2 − (B₂/2!)g′(0) − (B₄/4!)g‴(0) − …`. Here `∫g = 1/(2t²)`, `g(0) = 0`, `g′(0) = 1` and `g‴(0) = −6t²`, which gives `1/(2t²) − 1/12 − t²/120`. The program finds `−0.08333417` at `t = 0.01` and `−0.08333341` at `t = 0.003` for the sum minus `1/(2t²)`. The constant `−1/12` comes from `g′(0) = 1`, which any cutoff equal to 1 at zero frequency shares.

</details>

### 3.4.3 A Lattice Regulator and Regulator Independence

The chain of [Sub chapter 3.1](#31-from-oscillators-to-a-quantum-field) is a third regulator, and a physical one: a real conductor stops responding at short distances. It disagrees with the exponential cutoff about every divergent term and agrees about the finite one.

#### The Lattice Closed Form

Put `N` sites with spacing `a` between fixed ends, so `L = (N + 1)a`. The massless frequencies are `ω_j = (2/a) sin(jθ)` with `θ = π/(2(N + 1)) = πa/(2L)`, the fixed-end modes of Example 3.2 generalized. The sum `Σ_{j=1}^N sin(jθ) = sin(Nθ/2) sin((N + 1)θ/2)/sin(θ/2)` simplifies because `(N + 1)θ/2 = π/4`, and gives

    E₀ = ½Σ_j ω_j = (1/(2a)) [cot(πa/(4L)) − 1].

With `cot x = 1/x − x/3 − x³/45 − 2x⁵/945 − …` and `x = πa/(4L)`,

    E₀ = 2L/(πa²) − 1/(2a) − π/(24L) − π³a²/(5760L³) − π⁵a⁴/(967680L⁵) − … .

**Example 3.21** (The lattice regulator). The program diagonalizes `K` with `casimir_lattice_energy(n)`, compares with the closed form, subtracts the bulk and boundary terms and multiplies by `L`:

```text
--- Example 3.21: The lattice regulator
  massless chain, a = 1, fixed ends, L = (N + 1)a
      N      L       E0 (eigenvalues)   closed form      E0 - 2L/pi + 1/2     (that) x L
     10     11        6.4909135        6.4909135     -1.1904018e-02       -0.1309442
     40     41       25.5982179       25.5982179     -3.1927536e-03       -0.1309029
    160    161      101.9949703      101.9949703     -8.1304287e-04       -0.1308999
  N = 160: -pi/24 - pi^3/(5760 L^2) = -0.1308999
```

The eigenvalue sum equals the closed form to `10⁻⁹`, and `L` times the finite part approaches `−π/24 = −0.1309`, with the `π³/(5760L²)` correction accounting for the rest.

#### One Finite Part, Many Regulators

Set the two regulated energies side by side:

| | exponential cutoff | lattice |
|---|---|---|
| bulk energy density | `1/(2πε²)` | `2/(πa²)` |
| boundary energy | none | `−1/(2a)`, independent of `L` |
| finite part | `−π/(24L)` | `−π/(24L)` |
| first correction | `+π³ε²/(480L³)` | `−π³a²/(5760L³)` |

The divergent terms differ in coefficient and even in kind: the lattice has a boundary energy that the smooth cutoff lacks. But it does not depend on `L`, so it exerts no force, and the bulk term is cancelled by the outside field. Surveyors with different reference levels disagree about every mountain's height but agree how far one summit rises above another. The `L`-dependent part that survives as the cutoff is removed is *universal*: a property of the field and the boundary, not of the regulator.

**Example 3.22** (Two regulators, one Casimir energy). The program compares `L` times the finite part from the lattice (`a = 1`) and from the exponential cutoff (`ε = 0.05`) at the same lengths, each with its own predicted correction:

```text
--- Example 3.22: Two regulators, one Casimir energy
  L x (E - divergent terms):  lattice a = 1 against exponential cutoff eps = 0.05
     L     lattice        prediction      cutoff         prediction
     10   -0.13095356    -0.13095356    -0.13089808    -0.13089808
     20   -0.13091315    -0.13091315    -0.13089929    -0.13089929
     40   -0.13090306    -0.13090306    -0.13089959    -0.13089959
     80   -0.13090054    -0.13090054    -0.13089967    -0.13089967
```

The lattice approaches `−π/24` from below and the cutoff from above, as their corrections predict, and at `L = 80` they agree to `10⁻⁶`. (The lattice prediction includes the next term, `−π⁵/(967680L⁴)`.) This is the pattern of renormalization, met in QED in [Chapter 11](11-running-alpha.md#113-vacuum-polarization-and-the-running-of-α): divergences sit in a few terms of fixed form, which are absorbed or shown unobservable, and predictions do not depend on how the divergence was tamed. A second course in quantum field theory makes this systematic.

#### Restoring Units

With `ħ` and `c` restored, `E_Cas = −πħc/(24L)`: quantum (it vanishes as `ħ → 0`), and independent of any charge or mass.

**Example 3.23** (Restoring units). With `ħc = 197.327 eV nm`, the program evaluates the energy and the force `|F| = πħc/(24L²)` at `L = 100 nm`:

```text
--- Example 3.23: Restoring units
hbar c = 197.326980 MeV fm = 197.326980 eV nm
L = 100 nm: E_Cas = -pi hbar c/(24 L) = -0.258300 eV,  |F| = pi hbar c/(24 L^2) = 0.4138 pN
```

A quarter of an electronvolt and about 0.4 pN. The model is a one-dimensional toy, but the scales are realistic: Casimir forces matter at separations around a micrometre, where Lamoreaux (1997) and Bressi, Carugno, Onofrio and Ruoso (2002) measured them.

#### Exercises

**Exercise 3.26.** On a periodic ring of `N` sites (`L = Na`, massless), show that `E₀ = (1/a)cot(π/(2N))`, and find the Casimir energy. Check it numerically at `N = 160`.

<details><summary>Answer</summary>

`ω_j = (2/a)|sin(πj/N)|` and `Σ_j |sin(πj/N)| = cot(π/(2N))`, so `E₀ = (1/a)cot(π/(2N))`. Expanding, `E₀ = 2L/(πa²) − π/(6L) − π³a²/(360L³) + …`. There is no boundary term on a ring, and the Casimir energy is `−π/(6L)`, four times the Dirichlet value. At `N = 160`, `E₀ = 101.8558911 = cot(π/320)` and `L(E₀ − 2L/π) = −0.523602`, against `−π/6 − π³/(360N²)`.

</details>

**Exercise 3.27.** Restore units and evaluate `E_Cas = −πħc/(24L)` at `L = 1 μm` in eV. Compare it with `k_BT` at 300 K.

<details><summary>Answer</summary>

`−π × 0.19733 eV μm/24 = −0.025830 eV`, almost exactly `k_BT` at 300 K (0.025852 eV). The scale is right: Casimir forces matter at micrometres, where thermal fluctuations compete with them.

</details>

**Exercise 3.28.** Derive `Σ_{j=1}^N sin(jθ) = sin(Nθ/2) sin((N + 1)θ/2)/sin(θ/2)`, then the `cot` formula, and expand it to the `π³a²/(5760L³)` term.

<details><summary>Answer</summary>

Sum the geometric series `Σ e^{ijθ} = e^{i(N+1)θ/2} sin(Nθ/2)/sin(θ/2)` and take the imaginary part. With `(N + 1)θ/2 = π/4`, `sin(π/4 − θ/2) sin(π/4) = ½(cos(θ/2) − sin(θ/2))`, so the sum is `½[cot(θ/2) − 1]`, and `E₀ = (1/(2a))[cot(θ/2) − 1]` with `θ/2 = πa/(4L)`. The terms `1/x`, `−x/3`, `−x³/45` of `cot x` give `2L/(πa²)`, `−π/(24L)` and `−π³a²/(5760L³)`.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton University Press, 2010.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- H. B. G. Casimir, *On the attraction between two perfectly conducting plates*, Proceedings of the Royal Netherlands Academy of Arts and Sciences, 1948.
- S. K. Lamoreaux, *Demonstration of the Casimir force in the 0.6 to 6 μm range*, Physical Review Letters, 1997.
- G. Bressi, G. Carugno, R. Onofrio and G. Ruoso, *Measurement of the Casimir force between parallel metallic surfaces*, Physical Review Letters, 2002.
- W. Pauli, *The connection between spin and statistics*, Physical Review, 1940.
