# Chapter 10 — The 2D Ising Model

The magnetic moments of a magnet interact only with their nearest neighbours, yet below a sharp temperature they line up across the whole sample, with no external field. No single moment knows about temperature or about the sample; the order *emerges* from the collective. The two-dimensional Ising model is the simplest system with such a phase transition, and one of the few solved exactly: Onsager (1944) computed its free energy and found the critical temperature `T_c = 2/ln(1 + √2) = 2.2692`. That makes it the ideal test bed for computational physics, because every algorithm can be checked against an exact answer.

A picture helps. Think of each spin as a voter who answers yes or no and prefers to agree with the four people next to it, and think of temperature as how much each voter ignores the neighbours and decides at random. With a lot of noise the answers form a salt-and-pepper pattern and the overall vote is close to even. With little noise, agreement spreads from neighbour to neighbour until one opinion holds the whole lattice, although nobody ever talked to anyone more than one site away. Between the two lies a temperature where blocs of every size coexist, and that is where the interesting physics, and the hardest computing, lives.

We attack the model from three directions. On small lattices the partition function is summed exactly. On larger lattices that sum has `2^{L²}` terms, and **Markov chain Monte Carlo** replaces it by a random walk that visits each configuration with its Boltzmann probability; the course's `demo_ising` in `main.c` does this with the Metropolis rule. Near `T_c` the walk itself slows down, and we measure, explain and cure that slowing down.

After this chapter you can enumerate small lattices, prove that the Metropolis, heat-bath and Wolff rules sample the Boltzmann distribution, derive `T_c` from duality, compare simulations with Onsager's and Yang's results, and put honest error bars on correlated data. The chapter uses the Boltzmann distribution of [Chapter 9](09-information-theory.md), the cancellation errors of [Chapter 1](01-floating-point.md), and the symmetric eigenproblems of [Chapter 2](02-linear-algebra.md): a transition matrix is a linear operator whose spectrum sets how fast a simulation forgets its start, as the spectrum of a propagator sets the stability of an integrator in [Chapter 3](03-ode-integrators.md). All numbers come from `book/examples/ch10.c`, whose seeded runs use lattices of at most 32×32 spins.

Much of the machinery is not new; it appears here in a new role. The table lists the main reunions.

| Idea in this chapter | Where it appeared before | What changes here |
|---|---|---|
| `C = Var(E)/T²` and its cancellation | one-pass variance, [§1.5.2](01-floating-point.md#152-mean-and-variance) | the data are energies of a magnet, and the condition number grows as `T` falls |
| Boltzmann `π` minimises `F = ⟨E⟩ − TS` | variational principle, [§9.3.1](09-information-theory.md#931-the-variational-principle) | the states are `2^N` spin configurations, too many to list |
| `p_{n+1} = p_n P` converges to `π` | H-theorem, [§9.3.2](09-information-theory.md#932-the-h-theorem-for-markov-chains) | we follow one random walker instead of the whole vector `p_n` |
| speed set by the second eigenvalue `λ_2` | power iteration, [§2.3.2](02-linear-algebra.md#232-power-and-inverse-iteration) | at `T_c` the gap `1 − λ_2` closes as `L` grows: critical slowing down |

## 10.1 The Ising Model and Exact Thermodynamics

We define the model and its thermodynamics, then compute them exactly on lattices small enough to sum over every state.

### 10.1.1 Spins, Bonds and the Boltzmann Weight

The model is a set of spins, a nearest-neighbour energy, and a temperature.

#### The Hamiltonian on a Torus

Place a *spin* `s_i ∈ {+1, −1}` on each site of an `L×L` square lattice, `N = L²` sites. The energy of a configuration `s` is the **Ising Hamiltonian**

    E(s) = −J Σ_⟨ij⟩ s_i s_j − h Σ_i s_i ,

where `⟨ij⟩` runs over nearest-neighbour pairs (*bonds*), each counted once. We set the coupling `J = 1` (ferromagnetic), the field `h = 0` and `k_B = 1`, so temperature is in units of `J/k_B`. A *satisfied* bond (`s_i = s_j`) contributes `−1`, an *unsatisfied* one `+1`.

With **periodic boundary conditions** the last column neighbours the first, and likewise for rows. The lattice is a *torus*: every site has four neighbours and there are no edges to dominate a small system. It is the screen of an old arcade game, where a ship leaving on the right re-enters on the left. On a 4×4 lattice with open edges, 12 of the 16 sites would sit on the border with fewer neighbours, and the "bulk" we want to study would barely exist. Each site owns two bonds (right and down), so there are `2N` bonds and `−2N ≤ E ≤ 2N`.

Flipping spin `i` changes the sign of its four bonds only. Before the flip, the four bonds of site `i` contribute `−s_i h_i` to `E`; after it, `s_i → −s_i` and they contribute `+s_i h_i`. The difference is

    ΔE_i = 2 s_i h_i ,    h_i = Σ_{j nn i} s_j ∈ {−4, −2, 0, 2, 4},

where `h_i` is the *local field*, the net vote of the four neighbours. So `ΔE ∈ {−8, −4, 0, 4, 8}`, five values a program can tabulate once. The locality is what makes the model cheap to simulate: recomputing `E(s)` from scratch touches all `2N` bonds, while `ΔE` touches four, whatever the size of the lattice. Every algorithm in this chapter, the enumeration included, is organised around single-spin changes for this reason.

**Example 10.1** (energies and local fields on the 4x4 torus). The all-up state has `E = −2N = −32`; the checkerboard, every bond unsatisfied, has `E = +32`. Over all `2^16` states the four neighbours of a site are independent fair coins, so `ΔE` takes the values `−8, …, 8` with binomial probabilities `1, 4, 6, 4, 1` over 16:

```text
--- Example 10.1: energies and local fields on the 4x4 torus
N = 16, bonds = 32, E(all up) = -32, E(checkerboard) = 32
dE over all states and sites: -8: 0.0625, -4: 0.2500, +0: 0.3750, +4: 0.2500, +8: 0.0625
```

The checkerboard needs `L` even: a row of odd length cannot alternate all the way round (Exercise 10.1).

#### Partition Function and Thermodynamics

In equilibrium at temperature `T` configuration `s` has the **Boltzmann probability**

    π(s) = e^{−βE(s)} / Z,    β = 1/T,    Z = Σ_s e^{−βE(s)},

the maximum-entropy distribution at fixed mean energy of [Chapter 9](09-information-theory.md). The **partition function** `Z` generates everything else. The free energy is `F = −T ln Z`, and differentiating `ln Z` brings down `−E` from each exponential:

    −∂ ln Z/∂β = ⟨E⟩,    ∂² ln Z/∂β² = ⟨E²⟩ − ⟨E⟩² = Var(E).

Both identities take one line each. Differentiating `Z` brings down a factor `−E(s)` from every term, `∂Z/∂β = −Σ_s E(s) e^{−βE(s)}`, and dividing by `Z` turns the sum into an average: `∂ ln Z/∂β = −⟨E⟩`. Differentiating `−⟨E⟩ = (∂Z/∂β)/Z` once more by the quotient rule gives `⟨E²⟩ − ⟨E⟩²`. In the language of probability, `ln Z` is a *cumulant generating function*: its first derivative is the mean, its second the variance. That is why one function holds all of the thermodynamics.

With `d/dT = −β² d/dβ`, the **specific heat** is

    C = d⟨E⟩/dT = β² Var(E) = (⟨E²⟩ − ⟨E⟩²)/T².

This *fluctuation–response relation* lets a simulation that only measures `E` compute a derivative. As a variance, `C ≥ 0`. The relation has an everyday reading: how strongly the energy *responds* to a change of temperature is set by how much it already *fluctuates* at fixed temperature. A thermometer pressed against a system that wobbles a lot in energy can push heat in and out easily, and a large specific heat is exactly that. The same idea reads a spring's stiffness from its thermal jiggling. Per spin, `Var(E)` is the sum of many local contributions; as long as distant spins are nearly independent it grows like `N`, and `c = C/N` has a finite limit. Near the transition, correlations reach across the lattice, and that limit fails (Section 10.3.2).

The entropy is `S = (⟨E⟩ − F)/T`. Rearranged as `F = ⟨E⟩ − TS`, this is the free energy of [§9.3.1](09-information-theory.md#931-the-variational-principle) evaluated at the Boltzmann distribution, where `F[p]` reaches its minimum `−T ln Z`, and `S` is the Shannon entropy `−Σ_s π(s) ln π(s)` of [§9.1.1](09-information-theory.md#911-shannon-entropy) in nats. At low `T` the minimum is won by energy (few states, all ordered); at high `T` by entropy (many states, mostly disordered). The phase transition is the temperature at which the winner changes.

**Example 10.2** (partition function of the 3x3 torus at T = 2). The program sums the 512 states and checks both identities by central differences:

```text
--- Example 10.2: partition function of the 3x3 torus at T = 2
ln Z = 9.9251503709, F/N = -2.2055889713
<E>/N direct = -1.76767847, -dlnZ/dbeta / N = -1.76767847
C/N as variance = 0.51966271, as dU/dT = 0.51966271
```

They agree to eight digits. We quote quantities per spin: `u = ⟨E⟩/N`, `c = C/N`, `f = F/N`.

#### Exercises

**Exercise 10.1.** Show that on an `L×L` torus with `L` odd the largest energy is `2N − 4L`, which is 6 for `L = 3`.

<details><summary>Answer</summary>

Going round a row (an odd cycle) the spin returns to itself, so the number of sign changes is even and at most `L − 1`: each of the `L` rows and `L` columns has a satisfied bond. With at least `2L` satisfied bonds, `E ≤ (2N − 2L) − 2L = 2N − 4L`, and one satisfied bond per row and column attains it. For `L = 3`: `18 − 12 = 6`, confirmed by enumeration.

</details>

**Exercise 10.2.** At infinite temperature all states are equally likely. Show that `⟨E⟩ = 0`, `Var(E) = 2N` and `S/N = ln 2`, so that `C/N ≈ 2/T²` at high `T`.

<details><summary>Answer</summary>

Each bond variable `s_i s_j` has mean 0 and variance 1, and distinct bonds are uncorrelated (`⟨s_i s_j s_k s_l⟩ = 0`), so the variances add: `Var(E) = 2N`. With `2^N` equally likely states, `S = N ln 2`. Then `C ≈ Var(E)/T² = 2N/T²`. The program finds `Var(E) = 32.000000` for the 4×4 torus at `T = 10¹²`.

</details>

### 10.1.2 Exact Enumeration of Small Lattices

For `N ≤ 25` a computer can visit all `2^N` states. These exact results test every Monte Carlo code in the chapter.

#### The Density of States

The partition function needs only the **density of states** `g(E)`, the number of configurations with energy `E`:

    Z(T) = Σ_E g(E) e^{−E/T}.

One enumeration gives `Z`, `⟨E⟩` and `C` at every temperature. The temperature no longer appears in the expensive part: `g(E)` is a census of configurations sorted by energy, taken once, and each temperature only reweights the census. The weight `e^{−E/T}` acts as a price on energy, and `T` sets the exchange rate between energy and number of states. Writing `g(E) = e^{S(E)}`, with `S(E) = ln g(E)` the entropy of the energy shell, each term is

    g(E) e^{−E/T} = e^{S(E) − E/T},

which is largest where `dS/dE = 1/T`. At low `T` the price is steep and the few low-energy states win; at high `T` the price is mild and the vast number of states near `E = 0` wins. This is the energy–entropy competition of the free energy `F = E − TS`, read off one histogram.

Visiting all `2^N` states is the costly step, and its cost depends on how one walks through them. The program records the joint density `g(E, M)` with the magnetization `M = Σ_i s_i`, walking through the states in **Gray-code** order, where consecutive states differ by one spin (the lowest set bit of the counter `k`). Energy and magnetization then update in `O(1)` per state, like a Monte Carlo move:

```c
for (uint64_t k = 1; k < (1ULL << N); k++) {
    int i = __builtin_ctzll(k), r = i / L, c = i % L;
    int h = s[((r + 1) % L) * L + c] + s[((r + L - 1) % L) * L + c]
          + s[r * L + (c + 1) % L] + s[r * L + (c + L - 1) % L];
    b += s[i] * h;               /* dE = 2 s h, db = dE / 2 */
    M -= 2 * s[i];
    s[i] = -s[i];
    d->g[b][(M + N) / 2] += 1;
}
```

Here `b` counts unsatisfied bonds, `E = −2N + 2b`; on the torus `b` is even, so `E` moves in steps of 4.

The Gray code is an odometer in which only one wheel turns at a time. A binary counter going from `0111` to `1000` changes four bits at once; the reflected Gray code changes exactly one at every step, and the bit that changes at step `k` is the position of the lowest set bit of `k`. Each new state is therefore one spin flip away from the last, and the update costs the four-neighbour sum of the Hamiltonian section rather than a full recount of `2N` bonds, a saving of a factor of order `N` per state. The loop never stores the Gray-code value itself; the spin array plays that role.

**Example 10.3** (density of states of the 4x4 torus).

```text
--- Example 10.3: density of states of the 4x4 torus
  E    g(E)
 -32       2
 -24      32
 -20      64
 -16     424
 -12    1728
  -8    6688
  -4   13568
   0   20524
sum of g(E) = 65536, max |g(E) - g(-E)| = 0
```

The first entries can be counted by hand. Flipping one spin of either ground state breaks four bonds: `2N = 32` states at `E = −24`. Flipping an adjacent pair breaks six: `2 × 2N = 64` at `E = −20`. No region has a boundary of two bonds, so `g(−28) = 0`. The symmetry `g(E) = g(−E)` holds because the lattice is *bipartite*: flipping one checkerboard sublattice exchanges satisfied and unsatisfied bonds.

#### The Finite-Lattice Specific Heat

With `g(E)` in hand, `c(T)` is a smooth function. A golden-section search finds its maximum, the same bracketing minimiser that located the optimal finite-difference step in [§1.4.1](01-floating-point.md#141-the-error-model), confirmed by a grid scan in steps of `10⁻⁴`.

Why should there be a maximum at all? At low `T` almost every configuration is a ground state with a few flipped spins, and adding heat creates more such excitations at a modest rate: `c` is exponentially small (Exercise 10.4). At high `T` the spins are already nearly random and there is little order left to destroy: `c` falls like `2/T²` (Exercise 10.2). In between lies a temperature where a small warming dissolves whole ordered regions, `⟨E⟩` rises steeply, and `c`, the slope of `⟨E⟩(T)`, peaks. A finite sum of exponentials can only produce a smooth hill, never a spike; the hill is the finite lattice's version of the transition.

**Example 10.4** (exact specific-heat peak of the 4x4 torus).

```text
--- Example 10.4: exact specific-heat peak of the 4x4 torus
C/N peak 0.8165 at T = 2.4390 (7.5% above Tc = 2.2692)
<E>/N at T = 2.5: -1.379116
```

Sixteen spins already show the fingerprint of the transition, but the peak is finite and 7.5% above `T_c`; Section 10.3.3 explains both. The exact `u(2.5) = −1.379116` is the reference for the samplers of Section 10.2.

#### Cancellation in ⟨E²⟩ − ⟨E⟩²

The formula `Var(E) = ⟨E²⟩ − ⟨E⟩²`, which `main.c` uses to accumulate `C`, is the catastrophic cancellation of [Chapter 1](01-floating-point.md). At low temperature the two terms are large and nearly equal, and the relative rounding error of their difference is about `κu`, with `u` the unit roundoff and `κ = ⟨E²⟩/Var(E)` the condition number. The *two-pass* formula `⟨(E − ⟨E⟩)²⟩` subtracts the mean first and avoids it.

The old puzzle of weighing a ship's captain makes the point. Weigh the ship with the captain aboard, weigh it again without him, and subtract: both weighings are huge and nearly equal, and the captain's weight is lost in the scale's last digit. Weighing the captain directly is easy. In the Ising model the ship is `⟨E⟩²`, close to `(2N)²` when the lattice is nearly ordered, and the captain is the variance, which vanishes exponentially as `T → 0` because excitations become rare. The experiment of [§1.2.1](01-floating-point.md#121-catastrophic-cancellation) showed that the subtraction itself is exact and merely exposes the rounding committed earlier, when `⟨E²⟩` and `⟨E⟩` were formed; [§1.2.2](01-floating-point.md#122-condition-numbers-and-stable-rewriting) separated an ill-conditioned problem from an unstable formula. Here the problem, a variance of well-spread data, is well conditioned, and only the formula is at fault, exactly as for `1 − cos x`.

A simulation has a further constraint: it sees `E` one sweep at a time and may not want to store the whole series. Welford's update of [§1.5.2](01-floating-point.md#152-mean-and-variance) is then the cure, a one-pass method that only ever squares deviations from the running mean and so keeps the accuracy of the two-pass formula. The Ising model also offers a special escape: its energies are integers, so the sums `ΣE` and `ΣE²` of a run of moderate length are exact in double precision, and the combination `nΣE² − (ΣE)²` can be formed in integer arithmetic before dividing. Either fix costs almost nothing; finding the bug after a production run costs a great deal.

**Example 10.5** (cancellation in <E^2> - <E>^2). The exact 4×4 variance computed three ways, so that only rounding differs:

```text
--- Example 10.5: cancellation in <E^2> - <E>^2
  T     Var(E)       <E^2>/Var   rel. error: float naive  double naive  float two-pass
 1.0  3.7455e-01   2.727e+03     4.3e-04       2.7e-13         4.5e-08
 0.7  1.1309e-02   9.054e+04     3.8e-03       6.4e-11         5.0e-08
 0.5  1.1541e-04   8.873e+06     5.8e-02       2.0e-09         6.4e-08
```

In single precision (`u = 2⁻²⁴ ≈ 6×10⁻⁸`) the naive error grows with `κ` to 6% at `T = 0.5`; double precision shows the same growth, postponed. The two-pass formula stays at full precision. The course's run accumulates in double at `T ≥ 1.5`, where `κ` is modest, so its numbers are safe.

#### Exercises

**Exercise 10.3.** Why is `g(−28) = 0` on the 4×4 torus? What are the lowest excitations for large `L`?

<details><summary>Answer</summary>

Unsatisfied bonds form closed walls on the dual lattice, the boundaries of flipped regions. The shortest wall around a region is the four-bond square around one spin. A winding wall has length `L`, but a region needs two of them, `2L = 8` bonds. So two unsatisfied bonds are impossible. For large `L` the lowest excitations are single flipped spins, `g = 2N` at `E = −2N + 8`.

</details>

**Exercise 10.4.** Keeping only the ground states and single-spin excitations, show that `C/N ≈ (64/T²) e^{−8/T}` for the 4×4 torus, and compare with the exact value at `T = 0.5`.

<details><summary>Answer</summary>

The two levels `E_0 = −32` (`g = 2`) and `E_1 = −24` (`g = 32`) give an excitation probability `p ≈ 16 e^{−8/T}`. A two-level variance is `ΔE² p(1 − p) ≈ 64p`, so `C/N = 64p/(16T²) = (64/T²) e^{−8/T}`. At `T = 0.5`: `2.8809×10⁻⁵` against the exact `2.8853×10⁻⁵`, 0.15% apart. An exponentially small `C` signals an energy gap.

</details>

**Exercise 10.5.** Enumeration costs `2^{L²}` steps. Compare `L = 5` with `L = 6`, and explain how a *transfer matrix* reduces the cost.

<details><summary>Answer</summary>

`2^25 ≈ 3.4×10⁷` states take a fraction of a second, `2^36 ≈ 6.872×10¹⁰` take hours. The transfer matrix `T` (`2ᴸ×2ᴸ`, Boltzmann weights between adjacent rows) gives `Z = Tr(Tᴸ)` for about `L · 2^{2L}` operations. Onsager's solution diagonalizes `T` analytically.

</details>

## 10.2 Markov Chain Monte Carlo

For 16×16 spins the sum over `2^256 ≈ 10^77` states is out of reach. Markov chain Monte Carlo generates configurations in which each appears with its Boltzmann probability. We prove that the Metropolis and heat-bath rules do so and test them against Section 10.1.

Two simpler ideas fail first, and their failures explain the design. Drawing configurations *uniformly at random* and weighting each by `e^{−E/T}` is correct in principle but useless in practice: random spins almost always have `E` near 0, while at `T = 2` the Boltzmann weight sits on a minute fraction of nearly ordered states that a uniform draw essentially never hits. It is like learning a country's opinions by polling random map coordinates: most land in empty fields. The cure is *importance sampling*, drawing states in proportion to `π(s)` itself, so that the poll goes where the people are. But drawing from `π` directly needs `Z`, which is the sum we cannot do. The way out is that the *ratio* `π(s′)/π(s) = e^{−(E(s′) − E(s))/T}` contains no `Z`. A random walk that only ever compares a state with a neighbouring one needs only such ratios, and a cleverly built walk visits states with frequencies proportional to `π`.

### 10.2.1 Markov Chains and Detailed Balance

A random walk through configurations is a matrix; its stationary vector and spectrum decide everything.

#### Stationarity and Global Balance

A **Markov chain** moves from state `i` to state `j` with a probability `P_ij` that ignores the earlier history. The **transition matrix** `P` is *stochastic*: `P_ij ≥ 0`, rows sum to 1. A distribution `p_n` (a row vector) evolves as `p_{n+1} = p_n P`, and `π` is **stationary** if

    π P = π,    i.e.    Σ_i π_i P_ij = π_j  for every j,

which is **global balance**. By the **Perron–Frobenius theorem**, if the chain is *irreducible* (every state reaches every other) and *aperiodic* (no fixed cycle), then `π` is unique, the eigenvalue 1 is simple, every other eigenvalue has `|λ| < 1`, and `p_n → π` from any start. Expanding in eigenvectors, the distance to `π` shrinks like `|λ_2|^n`, with `λ_2` the eigenvalue of second-largest modulus: the **spectral gap** `1 − |λ_2|` sets the speed of convergence.

The two conditions exclude the two ways a walk can fail to forget its start. A *reducible* chain is a country of islands with no ferries: a walker that starts on one island stays there, and which island it started on is never forgotten. A *periodic* chain is a pendulum clock: it remembers the parity of the step count forever. With both excluded, every memory of the start fades geometrically.

The iteration `p_{n+1} = p_n P` is power iteration, [§2.3.2](02-linear-algebra.md#232-power-and-inverse-iteration), applied to `Pᵀ`. There we multiplied repeatedly by a matrix to extract its dominant eigenvector, at a rate set by the ratio of the two largest eigenvalues. Here the dominant eigenvalue is 1 and its eigenvector `π` is known in advance; the ratio is just `|λ_2|`, and the "convergence of power iteration" is the *equilibration* of the simulation. Two differences matter. The vector `p_n` has `2^N` entries, so a simulation never stores it: it carries a single random configuration drawn from `p_n`, one walker standing in for the whole distribution. And [§9.3.2](09-information-theory.md#932-the-h-theorem-for-markov-chains) added a statement power iteration does not make: the relative entropy `D(p_n ‖ π)` never increases along the way, so the approach to equilibrium is monotone in free energy, step by step.

**Example 10.6** (a single spin in a field: the two-state chain). One spin, `E = −hs`, `h = 1`, `T = 2`, always proposed to flip. Metropolis (below) accepts the uphill move with `a = e^{−2h/T}` and the downhill move always:

    P = [ 1 − a   a ]
        [   1     0 ],    π_up = 1/(1 + a),    λ_2 = −a = −e^{−2h/T}.

The eigenvalue takes one line. A 2×2 stochastic matrix always has the eigenvalue 1 (its rows sum to 1), and the two eigenvalues add up to the trace, `1 + λ_2 = (1 − a) + 0`. The stationary vector follows from global balance for the down state: `π_up · a = π_down · 1`.

The heat-bath rule picks each state with its Boltzmann probability whatever the current one, so both rows equal `π` and `λ_2 = 0`:

```text
--- Example 10.6: a single spin in a field: the two-state chain
Boltzmann pi_up = 0.731059; Metropolis stationary pi_up = 0.731059, lambda_2 = -0.367879
Glauber stationary pi_up = 0.731059, lambda_2 = 0.0e+00
after 10 Metropolis steps from 'down': |p - pi| = 3.319e-05 = |lambda_2|^10 x 0.731059
```

Both chains are stationary at Boltzmann. The Metropolis error shrinks by exactly `|λ_2|` per step, alternating in sign. At `h = 0`, `λ_2 = −1`: the spin flips every step forever, a periodic chain that Perron–Frobenius excludes.

The two rules differ in a way that returns throughout the chapter. Metropolis is *eager*: it always moves downhill and often uphill, so it overshoots and the deviation from `π` alternates in sign, a negative `λ_2`. The heat bath is *forgetful*: it draws the new state afresh, so a single step erases the past and `λ_2 = 0`. For one isolated spin forgetting is ideal. On a lattice each spin's draw is conditioned on its neighbours, who remember the past, and the comparison turns out the other way (Example 10.10).

#### Detailed Balance for Metropolis and Heat Bath

A simpler, sufficient condition than global balance is **detailed balance**:

    π_i P_ij = π_j P_ji    for every pair i, j.

Summing over `i` with `Σ_i P_ji = 1` gives global balance. Each transition is as frequent as its reverse; such a chain is **reversible**.

Picture the probability as a population migrating between cities, `π_i P_ij` being the number of people moving from city `i` to city `j` per day. Global balance says each city's population is steady: total arrivals equal total departures. Detailed balance says more, that every *pair* of cities exchanges equal numbers in both directions, so no traffic circulates around loops. A film of a reversible chain in equilibrium looks the same played backwards. Detailed balance is easier to impose because it is a condition on one pair of states at a time, with no global sum, and the pair condition involves only the ratio `π_j/π_i`, never `Z`.

The **Metropolis algorithm** (Metropolis et al. 1953) proposes to flip a random site, probability `1/N` each. The proposal is *symmetric*, and the flip is accepted with

    a(ΔE) = min(1, e^{−ΔE/T}).

For `j` = `i` with one flip and `ΔE = E_j − E_i > 0`, `a(ΔE) = e^{−ΔE/T}` and `a(−ΔE) = 1`, so

    P_ij / P_ji = a(ΔE)/a(−ΔE) = e^{−ΔE/T} = π_j/π_i ,

and `ΔE ≤ 0` follows by swapping `i` and `j`. Any rule with this ratio works. The **heat-bath** (**Glauber**) rule `a = 1/(1 + e^{ΔE/T})` has ratio `(1 + e^{−ΔE/T})/(1 + e^{ΔE/T}) = e^{−ΔE/T}`; it draws the spin from its exact conditional distribution given the neighbours. Single flips connect all configurations (irreducibility), and rejections allow the chain to stay put (aperiodicity).

The conditional-distribution reading is worth checking, because it explains the name. With the neighbours frozen, site `i` sees the energy `−s_i h_i`, so its two values have probabilities proportional to `e^{s h_i/T}`, `s = ±1`. The probability that a draw from this distribution lands on `−s_i`, i.e. flips the spin, is

    e^{−s_i h_i/T} / (e^{s_i h_i/T} + e^{−s_i h_i/T}) = 1/(1 + e^{2 s_i h_i/T}) = 1/(1 + e^{ΔE/T}).

The spin is put in contact with a small heat bath made of its four neighbours and allowed to reach equilibrium with them, forgetting its old value. The two rules side by side:

| | Metropolis | Heat bath (Glauber) |
|---|---|---|
| acceptance at `ΔE < 0` | 1 | between ½ and 1 |
| acceptance at `ΔE = 0` | 1 | ½ |
| acceptance at `ΔE > 0` | `e^{−ΔE/T}` | below `e^{−ΔE/T}` |
| ratio `a(ΔE)/a(−ΔE)` | `e^{−ΔE/T}` | `e^{−ΔE/T}` |
| depends on the current spin | yes | no |

What they share, the last-but-one row, is all that detailed balance needs; what differs is how often they move, which decides efficiency (Exercise 10.8).

**Example 10.7** (detailed balance on the 3x3 torus, every pair of states). The full 512×512 matrices at `T = 2`:

```text
--- Example 10.7: detailed balance on the 3x3 torus, every pair of states
random-site Metropolis: max |pi_i P_ij - pi_j P_ji| = 3.4e-21, max |(pi P)_j - pi_j| = 5.6e-17
random-site Glauber (heat bath): max |pi_i P_ij - pi_j P_ji| = 3.4e-21, max |(pi P)_j - pi_j| = 5.6e-17
```

Both residuals are rounding. Reversibility has an algebraic payoff: with `D = diag(π)`, `DP` is symmetric, so `A = D^{1/2} P D^{−1/2}` is a real symmetric matrix with the spectrum of `P`. The eigenvalues are real, and the methods of [Chapter 2](02-linear-algebra.md) apply (Section 10.4.2).

The symmetrisation is a change of units, one per state. Measuring the probability in state `i` in units of `√π_i` rather than of 1 stretches each axis by a different factor; that is the similarity transform `D^{1/2} ⋯ D^{−1/2}`, which cannot change eigenvalues, only eigenvectors. Detailed balance is precisely the statement that in these units the flow from `i` to `j` equals the flow from `j` to `i`. Chapter 9 used the same trick on the energy ladder of [§9.3.2](09-information-theory.md#932-the-h-theorem-for-markov-chains) to hand the chain to the Jacobi method of [§2.4.1](02-linear-algebra.md#241-the-jacobi-method); for the 512 states of the 3×3 torus we will use power iteration instead.

#### Exercises

**Exercise 10.6.** Metropolis–Hastings: for a non-symmetric proposal `g(i → j)`, show that `a(i → j) = min(1, π_j g(j→i) / (π_i g(i→j)))` satisfies detailed balance.

<details><summary>Answer</summary>

We need `π_i g(i→j) a(i→j) = π_j g(j→i) a(j→i)`, i.e. `a(i→j)/a(j→i) = R = π_j g(j→i)/(π_i g(i→j))`. With `a = min(1, R)` one direction has `a = R`, the other `a = 1`, so the ratio is `R`. It is the maximal symmetric solution (Hastings 1970).

</details>

**Exercise 10.7.** Construct a three-state chain with stationary `π` that violates detailed balance.

<details><summary>Answer</summary>

Take `P_12 = P_23 = P_31 = ½` with diagonal `½`. Columns sum to 1, so the uniform `π` is stationary, but `π_1 P_12 = 1/6 ≠ π_2 P_21 = 0`. Probability circulates 1→2→3→1: stationarity needs zero net flow into each state, detailed balance zero flow between each pair.

</details>

### 10.2.2 Implementing the Sweep

We turn the rule into code, examine a common non-reversible variant, and test the samplers.

#### The Metropolis Rule in Code

`main.c` computes `ΔE` from the four neighbours and looks up the Boltzmann factor in a table, since `ΔE` takes five values and `exp` is expensive:

```c
static int ising_dE(const int *s, int i, int j)
{
    int L = ISING_L;
    int up    = s[((i - 1 + L) % L) * L + j];
    int down  = s[((i + 1) % L) * L + j];
    int left  = s[i * L + (j - 1 + L) % L];
    int right = s[i * L + (j + 1) % L];
    return 2 * s[i * L + j] * (up + down + left + right);
}
```

A flip is accepted if `dE <= 0` or a uniform random number falls below `w[(dE + 8) / 2] = e^{−dE/T}`. Comparing a uniform number on `[0, 1)` with `w` is a biased coin: it comes up "accept" with probability exactly `w`. A **sweep** is `N` proposals; times are measured in sweeps. A seeded xorshift generator makes every run reproducible.

The sweep is the natural clock because it gives each spin, on average, one chance to move. A 32×32 lattice and a 16×16 one then age at the same rate per sweep, and correlation times of different sizes can be compared directly. A rejected proposal also consumes time: the chain stays where it is, and that repeated state is a legitimate sample. Skipping measurements after rejections, a common beginner's mistake, under-weights the states the chain is reluctant to leave, which are the low-energy ones, and biases every average.

**Example 10.8** (the Metropolis acceptance table).

```text
--- Example 10.8: the Metropolis acceptance table
dE:          -8      -4       0       4       8
T = 2.00:  1.00000 1.00000 1.00000 0.13534 0.01832
T = Tc:    1.00000 1.00000 1.00000 0.17157 0.02944
```

At `T = 2` the entries are `e^{−2}` and `e^{−4}`; at `T_c` they are `(√2 − 1)² = 3 − 2√2` and `(√2 − 1)⁴`, because `e^{−2/T_c} = √2 − 1` (Section 10.3.1). Moves with `ΔE = 0`, which slide a domain wall without lengthening it, are always accepted.

#### Sequential Sweeps

Many codes visit sites in a fixed order. A sequential sweep is a product of single-site kernels, `S = K_1 K_2 ⋯ K_N`. Each `K_k` satisfies detailed balance, so `πK_k = π` and

    π S = π K_1 K_2 ⋯ K_N = π K_2 ⋯ K_N = … = π.

The sweep preserves `π` but is *not* reversible: its time reverse applies the kernels in the opposite order, `K_N ⋯ K_1`, a different matrix.

Each step of the derivation uses one fact: a single kernel leaves `π` unchanged, so `π` passes through `K_1` untouched, then through `K_2`, and so on. A line of people each passing on an exact copy of a document delivers an exact copy at the end, whatever order they stand in. Reversibility is lost because the order is visible: in a film of the sweep the updates march left to right, and played backwards they march right to left. This is a mild version of the circulating chain of Exercise 10.7. Nothing in the H-theorem of [§9.3.2](09-information-theory.md#932-the-h-theorem-for-markov-chains) needs reversibility: the data-processing inequality only asks that `π` be stationary, so a sequential sweep also lowers `D(p_n ‖ π)` monotonically.

**Example 10.9** (a sequential sweep: global but not detailed balance). The product of the nine single-site kernels of the 3×3 torus at `T = 2`:

```text
--- Example 10.9: a sequential sweep: global but not detailed balance
sequential sweep (9 sites in order): global balance error 3.9e-16, detailed-balance violation 2.5e-03
```

Stationarity holds to rounding; detailed balance fails by `2.5×10⁻³`. Correctness needs only stationarity. Reversibility matters for theory that assumes it, such as a real spectrum.

#### Testing a Sampler Against Exact Results

The course puts samplers behind a `Sampler` interface, a structure holding a name and a `sweep` function pointer, so that one measurement routine drives Metropolis, Glauber or Wolff.

The test plays the role of a calibration weight. Before a balance is trusted with unknown samples it is checked against a known mass; before a sampler is trusted on a 16×16 lattice it is checked on the 4×4 torus, where Section 10.1.2 gave the exact answer. A sampler that passes has the right stationary distribution on a lattice where every bug in the neighbour indices, the boundary wrap-around or the acceptance table would show.

**Example 10.10** (Metropolis and heat bath against the exact 4x4 energy). Each sampler runs 2000 equilibration and `2×10⁵` measured sweeps at `T = 2.5`; the error bars include the correlations of Section 10.4.1:

```text
--- Example 10.10: Metropolis and heat bath against the exact 4x4 energy
exact <E>/N at T = 2.5: -1.379116
Metropolis <E>/N = -1.37645 +- 0.00294 (+0.9 sigma), acceptance 0.222, tau_E = 2.72 sweeps
Glauber    <E>/N = -1.37255 +- 0.00318 (+2.1 sigma), acceptance 0.166, tau_E = 3.15 sweeps
```

Both agree with the exact value to within about two standard errors. The heat bath accepts less and decorrelates more slowly, as Peskun's theorem predicts (Exercise 10.8). A wrong sign or neighbour index biases every configuration and does not average out, so a test against enumeration catches it.

How to read the `σ` column: a deviation of about two standard errors is unremarkable for one of two independent runs, since honest Gaussian errors that large are not rare. The signature of a bug is different. Its bias is fixed while the error bar shrinks like `1/√n`, so a buggy sampler drifts to more and more standard errors as the run is lengthened, whereas a correct one keeps wandering within a few. When a test is marginal, the remedy is a longer run, not a hunt through the code.

#### Exercises

**Exercise 10.8.** Show that the Glauber acceptance never exceeds Metropolis's, and compare them at `ΔE = 0`. By Peskun's theorem, of two reversible chains with the same `π`, the one with larger off-diagonal elements has no larger asymptotic variances. Which sampler is more efficient?

<details><summary>Answer</summary>

For `ΔE ≤ 0`, Metropolis accepts with 1 and Glauber with `1/(1 + e^{ΔE/T}) < 1`; for `ΔE > 0`, Glauber gives `e^{−ΔE/T}/(1 + e^{−ΔE/T}) < e^{−ΔE/T}`. At `ΔE = 0`: 1 against 0.5. Metropolis dominates off the diagonal and is at least as efficient, as Example 10.10 shows (`τ_E = 2.72` against `3.15`).

</details>

**Exercise 10.9.** Make `metropolis_sweep` visit sites in order and check against `u(2.5) = −1.379116`. What error bar do `10⁶` sweeps give?

<details><summary>Answer</summary>

The sequential sweep preserves `π`, so it must reproduce `−1.379116`. The exact standard deviation of `E/N` is 0.563; with `τ_E = 2.67` the error is `0.563 √(2 × 2.67/10⁶) = 0.0013`, as in Example 10.19.

</details>

## 10.3 The Phase Transition

The exact solution tells us where to look and what to expect: duality fixes `T_c`, Onsager and Yang give the energy and magnetization, and finite-size scaling explains the rounded, shifted peaks of small lattices.

### 10.3.1 Duality and the Critical Point

Kramers and Wannier (1941) located `T_c` before the exact solution, by relating the high- and low-temperature expansions.

#### The High-Temperature Expansion

Write `K = 1/T` and `t = tanh K`. Since `s_i s_j = ±1`, each bond weight is exactly a straight line in `s_i s_j`: for `x = ±1`, `e^{Kx} = cosh K + x sinh K`, as setting `x = 1` and `x = −1` confirms. Factoring out `cosh K`,

    e^{K s_i s_j} = cosh K (1 + t s_i s_j),    Z = (cosh K)^{2N} Σ_s Π_⟨ij⟩ (1 + t s_i s_j).

Expanding the product gives a term `t^{|G|}` times `Π s_i s_j` for each bond subset `G`. Summing over `s_i = ±1` kills every term in which a site appears an odd number of times, because `Σ_{s=±1} s = 0` while `Σ_{s=±1} s² = 2`. The survivors are the **even subgraphs** (every site of even degree):

    Z = 2^N (cosh K)^{2N} Σ_k n_k t^k,

with `n_k` the number of even subgraphs with `k` bonds. At high `T`, `t` is small and short loops dominate; the smallest is a plaquette, and on the infinite lattice `ln Z/N = ln 2 + 2 ln cosh K + t⁴ + 2t⁶ + …`.

The factor `t` has a meaning of its own. In a one-dimensional chain, a spin copies its left neighbour with probability `(1 + t)/2` and reverses it with probability `(1 − t)/2`: each bond is the binary symmetric channel of [§9.1.2](09-information-theory.md#912-joint-entropy-conditional-entropy-and-mutual-information), and the correlation of two spins `r` bonds apart is `t^r`, a message degraded by `r` unreliable messengers. In two dimensions the loops are the routes along which such messages return to their sender. At high temperature every messenger is unreliable, long routes contribute nothing, and the expansion converges fast.

**Example 10.11** (high-temperature expansion of the 4x4 torus). Even subgraphs form a vector space over GF(2), the *cycle space*, of dimension bonds − sites + 1 = 17, spanned by 15 plaquettes and two loops around the torus. The program enumerates all `2^17` elements:

```text
--- Example 10.11: high-temperature expansion of the 4x4 torus
even subgraphs: 131072 = 2^17; n_0..n_8 = 1 0 0 0 24 0 128 0 876
T = 2.5: ln Z (loop expansion) = 14.561093023844, ln Z (g(E)) = 14.561093023844
```

On a finite lattice the series is a polynomial and exact. A brute-force test of all `C(32, 4)` four-bond subsets confirms `n_4 = 24`: 16 plaquettes and 8 straight lines winding around the torus.

#### The Low-Temperature Expansion and Self-Duality

At low `T` we count excitations: with `b` unsatisfied bonds, `E = −2N + 2b`. Unsatisfied bonds are crossed by closed **domain walls** on the *dual lattice* (the plaquette centres), and each wall set corresponds to two spin states:

    Z = 2 e^{2NK} Σ_{walls W} (e^{−2K})^{|W|}.

The square lattice is its own dual, so this is the same polygon sum as the loop expansion with `e^{−2K}` in place of `tanh K`. Defining the dual coupling `K*` by

    tanh K* = e^{−2K},    equivalently    sinh 2K · sinh 2K* = 1,

the free energy at `K` determines that at `K*` in the thermodynamic limit, mapping high `T` to low `T`. Duality is a mirror in temperature. Weak coupling (`K` small, `tanh K` small) is reflected into strong coupling (`e^{−2K*}` small, so `K*` large), and the disordered spins of a hot magnet are drawn with the same polygons as the domain walls of a cold one. A disordered phase on one side of the mirror is an ordered phase on the other. A singularity at `K_c` must recur at `K_c*`; if the transition is unique, it can only sit on the mirror itself, the **self-dual point** `tanh K_c = e^{−2K_c}`. With `x = e^{−2K_c}`, `(1 − x)/(1 + x) = x` gives `x² + 2x − 1 = 0`, `x = √2 − 1`, and

    K_c = ½ ln(1 + √2) = 0.4406868,    T_c = 2/ln(1 + √2) = 2.2691853,    sinh(2/T_c) = 1.

**Example 10.12** (Kramers-Wannier duality and the self-dual point).

```text
--- Example 10.12: Kramers-Wannier duality and the self-dual point
K = 0.3 -> K* = 0.6166791594, sinh(2K) sinh(2K*) = 1.000000000000000
Kc = 0.4406867935, Tc = 2.2691853142, sinh(2/Tc) = 1.000000000000000, tanh Kc = 0.4142135624 = sqrt2 - 1
domain-wall polygons g(-32+2k)/2 for k = 0, 4, 6, 8: 1 16 32 212
```

On the finite torus the duality is not exact: the wall counts `1, 16, 32, 212` differ from the loop counts `1, 24, 128, 876`. A wall must *bound* a flipped region, while winding loops bound nothing. These topological terms vanish in the thermodynamic limit.

#### Exercises

**Exercise 10.10.** Show that `tanh K* = e^{−2K}` is equivalent to `sinh 2K sinh 2K* = 1`.

<details><summary>Answer</summary>

With `x = e^{−2K}`, `e^{2K*} = (1 + x)/(1 − x)`, so `sinh 2K* = 2x/(1 − x²)`, while `sinh 2K = (1 − x²)/(2x)`. The product is 1. The relation is symmetric, so `K → K*` is an involution, and `sinh 2K_c = 1` gives `e^{2K_c} = 1 + √2`.

</details>

**Exercise 10.11.** Explain `n_6 = 128` on the 4×4 torus, given that the infinite lattice has 2 six-bond loops per site.

<details><summary>Answer</summary>

The 1×2 and 2×1 rectangles give `2N = 32`. The rest are winding loops with one jog: a horizontal one is fixed by its row (4) and the distinct columns of its up and down steps (4 × 3), giving 48, plus 48 vertical: `32 + 96 = 128`.

</details>

### 10.3.2 Onsager's Exact Solution

Onsager (1944) diagonalized the row-to-row transfer matrix of the square lattice and took the limit of infinite size. His results are the yardstick for our simulations.

#### Free Energy and Internal Energy

The free energy per spin is

    −βf = ln 2 + (1/2π²) ∫_0^π ∫_0^π ln[cosh² 2K − sinh 2K (cos θ₁ + cos θ₂)] dθ₁ dθ₂,

a sum over Fourier modes like the dispersion relations of [Chapter 4](04-normal-modes.md). Each pair `(θ₁, θ₂)` is a wave of the transfer matrix, as each wavenumber was a normal mode of the chain, and the free energy adds up independent contributions of these modes. The logarithm's argument vanishes at `θ₁ = θ₂ = 0` when `cosh² 2K = 2 sinh 2K`, i.e. `(sinh 2K − 1)² = 0`: the self-dual point. Differentiating in `K`,

    u = −coth 2K [1 + (2/π)(2 tanh² 2K − 1) K₁(κ)],    κ = 2 sinh 2K / cosh² 2K,

with `K₁(κ) = ∫_0^{π/2} dφ/√(1 − κ² sin²φ)` the complete elliptic integral, computed by the arithmetic–geometric mean as for the pendulum of [Chapter 5](05-pendulum.md). At `T_c`, `κ = 1` and `K₁` diverges logarithmically, but its prefactor vanishes linearly: `u` is continuous, `u(T_c) = −coth 2K_c = −√2`, while the specific heat diverges as

    c ≈ −(8K_c²/π) ln|1 − T/T_c|,    8K_c²/π = 0.4945,

a logarithm, critical exponent `α = 0`. In the mode picture, the long-wavelength mode at `θ₁ = θ₂ = 0` goes *soft* at `T_c`: its "gap" closes, as the lowest frequency of a chain would if its springs went slack, and the logarithm in `c` is the trace of that closing gap. Of all possible divergences a logarithm is the mildest; this is why the finite lattices of Section 10.1 show a peak that grows so slowly with `L`.

**Example 10.13** (Onsager's internal energy). The program checks `u` against a numerical derivative of the double integral and compares with 32×32 Metropolis runs of 4000 sweeps:

```text
--- Example 10.13: Onsager's internal energy
u(2.0) = -1.745565, u(Tc) = -1.414214 = -sqrt2, u(3.0) = -0.817310
-beta f from the double integral at T = 3.0: 0.815883 (ln 2 = 0.693147 at T = inf)
32x32 Metropolis T = 2.0: <E>/N = -1.7472 +- 0.0023, Onsager -1.7456
32x32 Metropolis T = 3.0: <E>/N = -0.8169 +- 0.0020, Onsager -0.8173
```

Away from `T_c` the correlation length is a few sites, and 32×32 spins reproduce the infinite lattice within the error bars. The program also checks the series `u = −2t − (4t³ + 12t⁵)(1 − t²) + …` at `T = 50` and `u → −2` as `T → 0`.

#### Spontaneous Magnetization

Below `T_c` the up–down symmetry is broken. The **spontaneous magnetization** per spin, the order parameter, is Yang's (1952) result:

    M(T) = (1 − sinh⁻⁴(2/T))^{1/8},    T < T_c;    M = 0 above.

Near `T_c`, `M ≈ (8√2 K_c (1 − T/T_c))^{1/8}`: the exponent `β = 1/8` makes `M` rise almost vertically. A finite lattice never truly breaks the symmetry; given time it flips between `±|M|`, so `⟨M⟩ = 0` and simulations measure `⟨|M|⟩`.

A pencil balanced on its tip is the standard picture. The law of motion is symmetric, yet the pencil falls one way, and the symmetry survives only in the fact that we cannot predict which. On an infinite lattice the fall is permanent. On a finite one the pencil can, very rarely, be lifted over to the other side by fluctuations; Section 10.4.2 computes how rarely. The exponent `β = 1/8` makes the onset sudden: a power `1/8` of a small number is not small, so just 1% below `T_c` the order parameter is already 0.69 (Exercise 10.12).

**Example 10.14** (spontaneous magnetization and beta = 1/8).

```text
--- Example 10.14: spontaneous magnetization and beta = 1/8
T = 2.0: <|M|> (32x32 Metropolis) = 0.9131, Onsager-Yang = 0.9113
M(T): T = 1.5 0.9865, 2.0 0.9113, 2.2 0.7848, 2.26 0.6134
d ln M / d ln(1 - T/Tc) at 1 - T/Tc ~ 1e-6: 0.12500
```

The simulation agrees to 0.2%; the small excess is finite size, since `|M|` is positive even where `M` vanishes. At `T = 2.26`, 0.4% below `T_c`, `M` is still 0.61.

#### The Course's Temperature Scan

`demo_ising` scans `T = 1.5, 1.75, …, 3.5` on a 16×16 torus: a *cold start* (all up) at each `T`, 2000 sweeps discarded, 4000 measured, two random numbers for the site and one for the test. The book's program repeats it with the same seed, 42.

**Example 10.15** (the course's 16x16 temperature scan).

```text
--- Example 10.15: the course's 16x16 temperature scan
   T    <|M|>/N   <E>/N     C/N   Onsager M   Onsager u
 1.50   0.9863   -1.9500  0.2116    0.9865     -1.9511
 1.75   0.9626   -1.8769  0.3949    0.9640     -1.8800
 2.00   0.9162   -1.7510  0.6279    0.9113     -1.7456
 2.25   0.7532   -1.4944  1.3895    0.6719     -1.4631
 2.50   0.3782   -1.1199  0.9980    0.0000     -1.1061
 2.75   0.2267   -0.9352  0.5615    0.0000     -0.9348
 3.00   0.1721   -0.8177  0.3887    0.0000     -0.8173
 3.25   0.1519   -0.7292  0.3103    0.0000     -0.7293
 3.50   0.1244   -0.6575  0.2520    0.0000     -0.6601
C peak on the grid at T = 2.25; Tc = 2.2692
```

These are the numbers of `out/ising.dat`: order `|M| = 0.986` at `T = 1.5`, disorder `|M| = 0.124` at `T = 3.5`, and a specific-heat peak at the grid point nearest `T_c`, located only to `±0.125` by the 0.25 spacing. Far from `T_c` the energies match Onsager within a few thousandths. At `T = 2.25` they differ by 0.03 in `u` and 0.08 in `|M|`, mostly a finite-size effect (Exercise 10.13). Above `T_c`, `|M|` decays like `1/L` rather than vanishing. The reason is the square-root law of independent sums: above `T_c` the lattice splits into roughly independent patches of size `ξ`, the magnetization is a sum of their random signs, its size grows like `√N`, and per spin that is `1/√N = 1/L`. The absolute value turns this noise into a positive mean.

#### Exercises

**Exercise 10.12.** Derive `M ≈ (8√2 K_c (1 − T/T_c))^{1/8}` and evaluate `8√2 K_c`.

<details><summary>Answer</summary>

With `K = K_c + δ`, `sinh 2K ≈ 1 + 2√2 δ` (since `cosh 2K_c = √2`), so `sinh⁻⁴ 2K ≈ 1 − 8√2 δ` and `M ≈ (8√2 δ)^{1/8}`, with `δ ≈ K_c(1 − T/T_c)`. The amplitude is `8√2 K_c = 4.9858`. At `T = 0.99 T_c` the exact `M = 0.6859` and the leading form gives `0.6874`.

</details>

**Exercise 10.13.** The course's 16×16 energy at `T = 2.25` differs from Onsager by 0.03. Statistics or finite size? Decide with a long Wolff run.

<details><summary>Answer</summary>

Finite-size corrections depend on `L/ξ`. Far from `T_c`, `ξ` is small and they fall off like `e^{−L/ξ}`; near `T_c`, `ξ ∝ |T − T_c|^{−1}` reaches `L`. A Wolff run of `4×10⁴` sweeps gives `u_16(2.25) = −1.5082 ± 0.0010` and `|M| = 0.7679 ± 0.0009`, off the infinite lattice by `−0.045` and `+0.096`: finite size. The course's single run has a statistical error of about 0.017 in `u` (with `τ_E = 22`), which covers its remaining distance from the long run.

</details>

### 10.3.3 Finite-Size Scaling

On a finite lattice `Z` is a finite sum of exponentials, analytic in `T`, so nothing is singular. The transition appears as a rounded peak that moves and grows with `L` in a predictable way.

#### Rounding and Shifting of the Peak

The correlation length diverges as `ξ ∝ |T − T_c|^{−ν}`, with `ν = 1` in two dimensions. The **correlation length** `ξ` is the typical size of a correlated region, the distance over which one spin still "knows" another. A lattice of size `L` follows the infinite system until `ξ ≈ L`, i.e. `|T − T_c| ≈ L^{−1/ν}`. The lattice is a window of width `L` onto an infinite magnet: as long as the domains are much smaller than the window, the view is faithful; once they would be larger, the window frames them and decides their size. This is the mirror image of the grid resolution of [§1.3.2](01-floating-point.md#132-richardson-extrapolation-and-the-spectral-view), where a grid of spacing `h` cannot represent waves shorter than `2h`; a finite lattice cannot represent correlations longer than `L`. So the peak shifts as

    T_c(L) − T_c ∝ L^{−1/ν} = 1/L,

and its height is the infinite-lattice `c` at `|1 − T/T_c| ≈ 1/L`, `c_max ≈ (8K_c²/π) ln L + const`, as Ferdinand and Fisher (1969) derived exactly for the torus.

**Example 10.16** (exact finite-size specific-heat peaks, L = 3, 4, 5). Exact enumeration up to `2^25` states:

```text
--- Example 10.16: exact finite-size specific-heat peaks, L = 3, 4, 5
 L   T_peak   (T_peak - Tc) L   C_peak
 3   2.4765   0.6219            0.6533
 4   2.4390   0.6791            0.8165
 5   2.4106   0.7069            0.9396
dC_peak/d ln L (L = 4 -> 5) = 0.552; Onsager amplitude 8 Kc^2 / pi = 0.4945
```

The peak moves toward `T_c` with `(T_peak − T_c) L` between 0.62 and 0.71, close to the `1/L` law, and its height grows within 12% of the logarithmic amplitude, even at these sizes. If the shift were exactly `a/L`, two sizes would determine both `a` and `T_c`. Eliminating the unknown coefficient of a known power is Richardson extrapolation, [§1.3.2](01-floating-point.md#132-richardson-extrapolation-and-the-spectral-view), with `1/L` in the role of the step `h` and `T_c` in the role of the exact derivative; Exercise 10.15 carries it out, and its residual error, like Richardson's, comes from the next power that was not eliminated.

#### The Binder Cumulant

A better locator of `T_c` is a *dimensionless* ratio, the **Binder cumulant** (Binder 1981):

    U = 1 − ⟨M⁴⟩ / (3⟨M²⟩²).

In the ordered phase `M ≈ ±M_0`, so `⟨M⁴⟩ = ⟨M²⟩²` and `U → 2/3`. In the disordered phase `M` is nearly Gaussian, `⟨M⁴⟩ = 3⟨M²⟩²` and `U → 0`. At infinite temperature the approach to 0 can be computed exactly: `M` is a sum of `N` independent `±1`, with `⟨M²⟩ = N` and `⟨M⁴⟩ = 3N² − 2N`, so `U = 2/(3N)`, which the program confirms as `2/75` for `L = 5`. `U` thus measures the *shape* of the histogram of `M`, two humps or one, and not its width. Shape is independent of zoom, the way one can tell a photograph of two people from one of a single person at any magnification, so `U` needs no rescaling by a power of `L`. Finite-size scaling makes `U` a function of `L^{1/ν}(T − T_c)` alone, which vanishes at `T_c` for every `L`: curves for different sizes cross at `T_c`, up to corrections that shrink with `L`, and no `1/L` shift needs fitting.

**Example 10.17** (Binder cumulant crossings). The joint density `g(E, M)` gives `U` exactly:

```text
--- Example 10.17: Binder cumulant crossings
U at T = 1.5: 0.6625 0.6640 0.6648;  at T = 5: 0.3114 0.2079 0.1414  (L = 3, 4, 5)
U at Tc: 0.6201 0.6172 0.6155
crossings: U3 = U4 at T = 2.1693 (-4.40%), U4 = U5 at T = 2.2125 (-2.50%)
compare C peaks: +7.5% (L = 4), +6.2% (L = 5)
```

`U` approaches 2/3 at low `T` and falls toward 0 with `L` at high `T`, while at `T_c` it barely depends on `L`. The crossings approach `T_c` from below; the 4/5 crossing is already 2.5 times closer than the `L = 5` peak.

#### Exercises

**Exercise 10.14.** Why do Binder curves for two `L` cross at `T_c`, while specific-heat peaks shift like `1/L`?

<details><summary>Answer</summary>

`U` is dimensionless, so to leading order it is a scaling function `Ũ(L^{1/ν} t)` with no `L`-dependent prefactor; at `t = 0` all sizes give `Ũ(0)`, up to corrections of order `L^{−ω}`. The specific-heat peak sits at the maximum of its scaling function, at some `L^{1/ν} t* ≠ 0`, which shifts like `1/L`.

</details>

**Exercise 10.15.** Assuming `T_peak(L) = T_c + a/L`, estimate `T_c` from the peaks at `L = 4` and `5`.

<details><summary>Answer</summary>

Eliminating `a`: `T_c = 5 T_peak(5) − 4 T_peak(4) = 5(2.4106) − 4(2.4390) = 2.297`, 1.2% high; corrections of order `1/L²` remain at these sizes.

</details>

## 10.4 Statistical Errors and Critical Slowing Down

Successive configurations of a Markov chain are correlated, so `n` sweeps carry less information than `n` independent samples. We quantify the correlation, use it for honest error bars, watch it explode near `T_c`, and remove it with a cluster algorithm.

### 10.4.1 Autocorrelation and Error Bars

The error of a Monte Carlo average depends on how long the chain remembers its past.

#### The Integrated Autocorrelation Time

For a stationary series `A_1, A_2, …` (one value per sweep) with variance `σ²`, the **autocorrelation function** is `ρ(t) = (⟨A_s A_{s+t}⟩ − ⟨A⟩²)/σ²`. The variance of the mean `Ā` is a double sum of covariances:

    Var(Ā) = (σ²/n) [1 + 2 Σ_{t=1}^{n−1} (1 − t/n) ρ(t)] ≈ (σ²/n) · 2τ_int,    τ_int = ½ + Σ_{t≥1} ρ(t).

The **integrated autocorrelation time** `τ_int` (½ for independent data) makes the series worth `n/(2τ_int)` independent samples, and the error bar is `σ √(2τ_int/n)`. Asking the same friend twice in one minute does not double the size of a poll; a measurement taken one sweep after the last is largely the same measurement again. The naive error `σ/√n`, which [§1.5.2](01-floating-point.md#152-mean-and-variance) taught us to compute stably, is correct only for independent data, and `2τ_int` is the factor by which correlation inflates its square. Summing the noisy `ρ(t)` to large `t` gives an estimate that does not converge, so the sum is cut at a window `W`. Sokal's rule, used by `tau_int` in `ch10.c`, stops at the first `W ≥ 6τ_int`, balancing a bias of order `e^{−W/τ}` against noise of order `√(W/n)`. It is the trade-off of the optimal finite-difference step in [§1.4.1](01-floating-point.md#141-the-error-model) once more: one error falls with `W`, the other grows, and the best window sits where neither dominates.

**Example 10.18** (testing the autocorrelation estimator on AR(1)). The process `y_{s+1} = φ y_s + ξ_s` with Gaussian noise has `ρ(t) = φ^t`, so `τ_int = ½ + φ/(1 − φ) = (1 + φ)/(2(1 − φ))`. With `φ = 0.9` and `10⁶` samples:

```text
--- Example 10.18: testing the autocorrelation estimator on AR(1)
phi = 0.9: tau_int estimated 9.49, exact (1+phi)/(2(1-phi)) = 9.50
error of mean: naive 0.0023, blocking 0.0098, ratio^2 = 18.3 = 2 tau
```

An independent check is **blocking**: the scatter of 100 block means, each block much longer than `τ`, gives the error directly, and its squared ratio to the naive `σ/√n` is `2τ_int`.

#### Error Bars on Monte Carlo Averages

**Example 10.19** (an honest error bar for the 4x4 energy). Metropolis at `T = 2.5` for `10⁶` sweeps, seeded as in the course's `theory_examples.c`:

```text
--- Example 10.19: an honest error bar for the 4x4 energy
1e6 sweeps: <E>/N = -1.378412, exact -1.379116, deviation 0.000704
tau_int(E) = 2.67 sweeps; naive error 0.000563, corrected 0.001300, blocking 0.001412
```

The naive bar puts the exact value 1.25σ away and invites a bug hunt; the corrected bar, `√(2 × 2.67) = 2.3` times larger, puts it at 0.5σ, and blocking agrees within 10%. An error bar without its `τ_int` is not an error bar.

#### The Error of a Fluctuation

The specific heat is itself a variance. A sample variance from `n_eff` independent samples has relative error `√((k − 1)/n_eff)`, with `k = ⟨δE⁴⟩/⟨δE²⟩²` the *kurtosis* (3 for a Gaussian), and `n_eff` must use the correlation time `τ_sq` of `(E − ⟨E⟩)²`. For a Gaussian process its autocorrelation is `ρ(t)²`, so `τ_sq ≈ τ_E/2`: if `ρ(t) = e^{−t/τ}`, then `ρ(t)² = e^{−2t/τ}` decays twice as fast, and the sum `Σρ²` is half of `Σρ`. Squared deviations forget faster than the deviations themselves: a correlation `ρ < 1` between two deviations becomes the weaker correlation `ρ²` between their squares. Thus

    σ_C / C ≈ √((k − 1) · 2τ_sq / n).

**Example 10.20** (how noisy is the course's specific heat?). Twenty repetitions of the course's protocol at `T = 2.25`:

```text
--- Example 10.20: how noisy is the course's specific heat?
16x16, T = 2.25, 20 runs of 2000 + 4000 sweeps: C/N = 1.447, run-to-run spread 0.108 (7.5%)
tau_int(E) = 22.3, tau_int((E-<E>)^2) = 8.4 sweeps, <dE^4>/<dE^2>^2 = 2.82
predicted relative error sqrt((k - 1) 2 tau_sq / n) = 8.7%; crude sqrt(4 tau_E / n) = 14.9%
```

The scatter, 7.5%, matches the prediction of 8.7% within the 16% uncertainty of a standard deviation from 20 runs. The crude rule with `τ_E` is pessimistic by about two. The course's `C = 1.3895` lies 0.5σ below the replica mean: its peak position is reliable, its height uncertain at the 10% level.

#### Exercises

**Exercise 10.16.** For AR(1), compare `τ_int` with the *exponential* time `τ_exp = −1/ln φ` (`ρ = e^{−t/τ_exp}`) at `φ = 0.9`.

<details><summary>Answer</summary>

`τ_exp = 9.49` and `τ_int = 9.50`; for one exponential, `τ_int = ½ coth(1/(2τ_exp)) ≈ τ_exp`. In general `τ_exp` belongs to the slowest mode of the chain, while `τ_int` depends on the observable and enters the error bars.

</details>

**Exercise 10.17.** Estimate the error of the course's 16×16 `C` at `T = 2.25` from 4000 sweeps.

<details><summary>Answer</summary>

The crude `√(2 · 2τ_E/n)` with `τ_E = 22.3` gives 15%; the refined formula with `τ_sq = 8.4` and `k = 2.82` gives about 9%; twenty runs show 7.5%. So `C(2.25) = 1.4 ± 0.1`.

</details>

### 10.4.2 Critical Slowing Down

The correlation time is a property of the transition matrix, and near `T_c` it grows with the lattice.

#### The Spectral Gap of the Metropolis Chain

In the eigenvectors of a reversible `P`, an observable's autocorrelation is `ρ_A(t) = Σ_k c_k λ_k^t` with `c_k ≥ 0`, dominated by the largest `|λ_k| < 1` among the modes `A` overlaps. On the 3×3 torus we find these modes by power iteration ([Chapter 2](02-linear-algebra.md)) on the symmetrized `A = D^{1/2} P D^{−1/2}`. Iterating the *lazy* matrix `(I + A)/2` maps the spectrum into `[0, 1]`, so the dominant eigenvalue is the slowest mode. Under the global flip `M` is odd and `E` even, and a start vector of either symmetry stays in its sector; in the even sector `√π` is projected out each step. The relaxation time is `τ = −1/(N ln λ)` sweeps.

Each ingredient has a reason. Power iteration finds the eigenvalue of largest *modulus*, and a chain like Example 10.6 can have eigenvalues near `−1` that alternate quickly but would be mistaken for slow modes; the lazy matrix maps `λ` to `(1 + λ)/2`, which keeps the order of the eigenvalues and makes them all nonnegative, a shift of the spectrum in the spirit of the shifts of [§2.3.2](02-linear-algebra.md#232-power-and-inverse-iteration). Its dominant eigenvalue is `(1 + λ)/2`, from which `λ` follows. The formula for `τ` converts units: `λ` is the decay per single-site step, `N` steps make a sweep, and `λ^{Nt} = e^{−t/τ}` gives `τ = −1/(N ln λ)`. There is an irony in the method. Power iteration converges with factor `λ` itself, so the slower the chain, the slower the power iteration that measures it: it *is* the chain, run on the whole probability vector at once.

**Example 10.21** (exact relaxation times from the spectral gap (3x3)). The eigen-residuals are checked to be below `10⁻⁹`:

```text
--- Example 10.21: exact relaxation times from the spectral gap (3x3)
   T     lambda_M (odd)     tau_M   lambda_E (even)   tau_E   (tau in sweeps)
 1.500  0.9998545546    763.88   0.9324035536    1.588
 2.269  0.9963484188     30.37   0.9443440686    1.940
 3.000  0.9864237910      8.13   0.9347415932    1.646
tau_M(1.5) / exp(12/1.5) = 0.256
```

The energy relaxes within two sweeps, slowest near `T_c`. The magnetization relaxes by *reversing the lattice*, which needs two straight walls of `L` bonds, a barrier `4L = 12`, so below `T_c` its time follows the **Arrhenius** factor `e^{12/T}`. The name comes from chemistry, where a reaction must cross an energy barrier and its rate falls like `e^{−barrier/T}`: a ball in one of two valleys, jostled by thermal noise, waits exponentially long for a kick big enough to carry it over the ridge. That is why simulations measure `|M|`, which ignores reversals.

#### Dynamic Scaling

At `T_c` domains of all sizes up to `ξ ≈ L` matter. Local moves reshape a domain of size `ℓ` by diffusing its boundary, in a time of order `ℓ²`, because each flip moves a piece of wall by one site in a random direction, and a random walk needs `ℓ²` steps to travel a distance `ℓ`. So

    τ ∝ ξ^z ∝ L^z    at T_c,

with **dynamic exponent** `z ≈ 2` for local algorithms; Nightingale and Blöte (1996) found `z = 2.17` for Metropolis from the subdominant eigenvalue of the transition matrix. The cost per independent sample at `T_c` grows like `L^{2+z}`. This is **critical slowing down**.

**Example 10.22** (critical slowing down of Metropolis). `τ_int` of `|M|` at `T_c` from `10⁵` sweeps:

```text
--- Example 10.22: critical slowing down of Metropolis
tau_int(|M|) at Tc: L = 8: 9.7 sweeps, L = 16: 39.1 sweeps
z = log2(tau16 / tau8) = 2.01 (literature 2.17)
independent samples in 4000 sweeps at L = 16: 4000 / (2 tau) = 51
```

Doubling `L` multiplies `τ` by four. A two-size estimate of `z` is noisy, but the `L²` growth is unmistakable. Near `T_c` the course's 4000 sweeps hold only about 50 independent samples of `|M|`.

#### Exercises

**Exercise 10.18.** With `τ(16) = 39` and `z = 2.17`, estimate `τ` at `L = 64` and the cost of 1000 independent samples.

<details><summary>Answer</summary>

`τ(64) ≈ 39 × 4^{2.17} = 39 × 20.2 ≈ 790` sweeps; 1000 samples need `2τ × 1000 ≈ 1.6×10⁶` sweeps, about `6.5×10⁹` spin updates. At `L = 256` the cost is more than 300 times larger.

</details>

**Exercise 10.19.** Generalize the barrier of Example 10.21 to `L×L` and estimate the reversal time of 16×16 spins at `T = 1.5`.

<details><summary>Answer</summary>

Reversal sweeps a band across the torus, two walls of `L` bonds: `ΔE = 4L`. The time grows like `e^{4L/T} = e^{42.7} ≈ 3.4×10¹⁸` for `L = 16`, `T = 1.5`, times a microscopic prefactor. It never happens, so a cold start stays magnetized and `|M| = M`.

</details>

**Exercise 10.20.** Why does the energy of the 3×3 torus relax in under two sweeps at `T = 1.5`, while the magnetization needs 764?

<details><summary>Answer</summary>

`E` is even under the global flip and has no overlap (`c_k = 0`) with the odd reversal mode. It relaxes through local excitations, single flipped spins appearing and disappearing, which are fast.

</details>

### 10.4.3 Cluster Algorithms

Local moves are slow at `T_c` because they move domain walls one spin at a time. A cluster algorithm flips whole correlated regions at once: instead of persuading voters one by one, it turns a whole like-minded neighbourhood in a single move.

#### The Wolff Algorithm

The **Wolff algorithm** (Wolff 1989) picks a random seed with spin `s_0`, adds each neighbour of the cluster that has spin `s_0` with probability `p = 1 − e^{−2K}`, repeats until nothing is added, and flips the cluster:

```c
while (sp) {
    int i = m->stack[--sp], r = i / L, c = i % L;
    m->s[i] = -s0;
    size++;
    int nb[4] = { ((r + 1) % L) * L + c, ((r + L - 1) % L) * L + c,
                  r * L + (c + 1) % L, r * L + (c + L - 1) % L };
    for (int k = 0; k < 4; k++) {
        int j = nb[k];
        if (!m->mark[j] && m->s[j] == s0 && rng_uniform() < padd) {
            m->mark[j] = 1;
            m->stack[sp++] = j;
        }
    }
}
```

*Detailed balance.* Flip a cluster `C`, taking `s` to `s'`. Of its boundary bonds, let `m` join spins of equal sign in `s` and `n` spins of opposite sign. The forward move refused the `m` aligned bonds, probability `(1 − p)^m`; the reverse move, growing the same cluster in `s'`, must refuse the `n` bonds aligned there, `(1 − p)^n`. The seed and interior probabilities are the same both ways. The flip turns `m` satisfied bonds unsatisfied and `n` the other way, `ΔE = 2m − 2n`, so

    P(s → s')/P(s' → s) = (1 − p)^{m−n} = e^{−2K(m−n)} = e^{−ΔE/T} = π(s')/π(s),

and detailed balance holds with acceptance 1. In words: the energy cost of the flip lives entirely on the cluster's boundary, and the probability of the cluster having stopped growing at exactly that boundary pays the cost in advance. Metropolis proposes blindly and then rejects; Wolff builds the Boltzmann factor into the proposal, so nothing is ever rejected. This `p` comes from the **Fortuin–Kasteleyn** representation (Fortuin and Kasteleyn 1972), which recasts the Ising model as random bonds occupied with probability `p` between aligned spins; its clusters are the physical correlated regions. Flipping each with probability ½ is the Swendsen–Wang algorithm.

**Example 10.23** (Wolff against exact enumeration (4x4, T = 2.5)). The seed falls in a cluster with probability proportional to its size, which gives the *improved estimator* `⟨|C|⟩ = ⟨M²⟩/N` (Exercise 10.22):

```text
--- Example 10.23: Wolff against exact enumeration (4x4, T = 2.5)
<E>/N = -1.37812 +- 0.00134, exact -1.379116
mean cluster size 10.4792; exact <M^2>/N = 10.4772; MC <M^2>/N = 10.4701
```

Energy and susceptibility `⟨M²⟩/N` match the enumeration, and the cluster size estimates `⟨M²⟩/N` with less noise than `M²` itself.

#### Beating Critical Slowing Down

At `T_c` Wolff clusters have the size of the critical domains, so one flip does what Metropolis needs `L^z` sweeps for. The same holds deep in the ordered phase, where `p` approaches 1 and the cluster grown from a majority spin is nearly the whole majority: Wolff reverses the magnetization in one move, the event that costs Metropolis the Arrhenius time of Example 10.21. For a fair comparison a Wolff "sweep" is clusters until `N` spins have flipped.

**Example 10.24** (Wolff at Tc: critical slowing down removed).

```text
--- Example 10.24: Wolff at Tc: critical slowing down removed
Wolff tau_int(|M|) at Tc: L = 8: 0.57, L = 16: 0.64, L = 32: 0.75 sweeps
Metropolis / Wolff at L = 16: 61 x
```

`τ` stays below one sweep and grows slowly with `L` (the two-dimensional Wolff exponent is about 0.25, against 2.17). At `L = 16` Wolff is 61 times faster, and the gap widens roughly like `L²`, which is why studies of critical behaviour use cluster methods. The lesson reaches beyond magnets: when a simulation is slow, look at the spectrum of its transition matrix, find the slow mode, and design a move that acts on that mode directly. [Chapter 11](11-quantum-stationary.md) returns to symmetric eigenproblems, now for quantum Hamiltonians.

#### Exercises

**Exercise 10.21.** Show that with any `p ≠ 1 − e^{−2K}` the Wolff move would need an acceptance test.

<details><summary>Answer</summary>

The proposal ratio is `(1 − p)^{m−n}` and the Boltzmann ratio `e^{−2K(m−n)}`. Acceptance 1 requires them to match, `1 − p = e^{−2K}`. Otherwise a Hastings test with ratio `[e^{−2K}/(1 − p)]^{m−n}` is needed, and it rejects large clusters.

</details>

**Exercise 10.22.** Show that `⟨|C|⟩_Wolff = ⟨M²⟩/N`, and compute `p` at `T_c`.

<details><summary>Answer</summary>

In the Fortuin–Kasteleyn representation the clusters `C_k` carry independent random signs, so `⟨M²⟩ = ⟨Σ_k |C_k|²⟩`. The seed lands in cluster `k` with probability `|C_k|/N`, so the mean flipped size is `⟨Σ_k |C_k|²/N⟩ = ⟨M²⟩/N`. At `T_c`, `p = 1 − (√2 − 1) = 2 − √2 = 0.5858`.

</details>

**Exercise 10.23.** Compute `p` at `T = 5`. Why is Wolff inefficient at high temperature?

<details><summary>Answer</summary>

`p = 1 − e^{−0.4} = 0.330`. Clusters are then a few spins, so Wolff becomes a single-spin method with bookkeeping overhead, while Metropolis already decorrelates in a sweep or two.

</details>

## Further reading

- L. Onsager, *Crystal statistics. I. A two-dimensional model with an order-disorder transition*, Physical Review, 1944.
- C. N. Yang, *The spontaneous magnetization of a two-dimensional Ising model*, Physical Review, 1952.
- H. A. Kramers and G. H. Wannier, *Statistics of the two-dimensional ferromagnet. Part I*, Physical Review, 1941.
- N. Metropolis, A. W. Rosenbluth, M. N. Rosenbluth, A. H. Teller and E. Teller, *Equation of state calculations by fast computing machines*, Journal of Chemical Physics, 1953.
- W. K. Hastings, *Monte Carlo sampling methods using Markov chains and their applications*, Biometrika, 1970.
- C. M. Fortuin and P. W. Kasteleyn, *On the random-cluster model. I. Introduction and relation to other models*, Physica, 1972.
- U. Wolff, *Collective Monte Carlo updating for spin systems*, Physical Review Letters, 1989.
- A. E. Ferdinand and M. E. Fisher, *Bounded and inhomogeneous Ising models. I. Specific-heat anomaly of a finite lattice*, Physical Review, 1969.
- K. Binder, *Finite size scaling analysis of Ising model block distribution functions*, Zeitschrift für Physik B, 1981.
- M. P. Nightingale and H. W. J. Blöte, *Dynamic exponent of the two-dimensional Ising model and Monte Carlo computation of the subdominant eigenvalue of the stochastic matrix*, Physical Review Letters, 1996.
- M. E. J. Newman and G. T. Barkema, *Monte Carlo Methods in Statistical Physics*, Oxford University Press, 1999.
