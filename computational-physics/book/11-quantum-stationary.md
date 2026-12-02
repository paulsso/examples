# Chapter 11 — Quantum Stationary States

A stationary state is a solution of the Schrödinger equation whose probability density does not change in time. Stationary states are the energy levels of atoms, the vibrational ladders of molecules and the bound states of nuclei. Almost every number quantum mechanics hands to experiment, from a spectral line to a binding energy, is an eigenvalue of a Hamiltonian. This chapter shows how to compute those eigenvalues and how to know how accurate they are.

Once the second derivative is replaced by a finite difference, the time-independent Schrödinger equation *is* a symmetric matrix eigenvalue problem. Nothing new has to be invented. The Jacobi routine of [Chapter 2](02-linear-algebra.md) finds the levels, the finite-difference error of [Chapter 1](01-floating-point.md) explains their error, and the discrete sine modes of [Chapter 4](04-normal-modes.md) turn out to be the exact eigenvectors of a particle in a box. Quantization is not imposed anywhere: it falls out of the boundary conditions and the matrix.

The kinship with Chapter 4 is close enough to write down as a dictionary. The fixed-end chain of [§4.2.1](04-normal-modes.md#421-eigenvalues-of-tridiag1-2-1) and the discretized particle in a box share one matrix, `tridiag(−1, 2, −1)`, and only the names of the quantities change:

| Fixed-end chain (Chapter 4) | Particle in a box (this chapter) |
|---|---|
| mass `j` and its displacement `q_j` | grid point `x_j` and the sample `ψ_j` |
| spring between neighbours | kinetic coupling `−1/(2h²)` between neighbours |
| clamped ends, `q_0 = q_{N+1} = 0` | infinite walls, `ψ_0 = ψ_{n+1} = 0` |
| squared frequency `ω²` | energy `E = ω²/(2h²)` |
| normal-mode shape | stationary wavefunction |
| dispersion `ω = 2 sin(θ/2)` | lattice kinetic energy `(2/h²) sin²(θ/2)` |
| top modes are lattice artefacts | top levels are lattice artefacts |

What the chain says about vibrations, the box says about energies. A guitar string is the everyday version of quantization: clamped at both ends, it can sound only those pitches whose standing waves fit a whole number of half-wavelengths between the clamps. A quantum particle between walls obeys the same rule, and its "pitches" are its energy levels.

After this chapter you will be able to build the finite-difference (FD) Hamiltonian for a one-dimensional potential and predict its error, derive and implement Numerov's fourth-order method, find any chosen level by shooting and bisection using Sturm's node theorem, and choose between dense diagonalization, Sturm bisection, Numerov shooting and spectral bases. This is the time-independent half of quantum mechanics. [Chapter 12](12-quantum-dynamics.md) takes the same Hamiltonian matrix and makes it move.

The units are ħ = m = 1 throughout, so the equation reads `−ψ″/2 + V(x)ψ = Eψ`. The course program `main.c` treats the box and the oscillator in `demo_quantum_stationary`. The book's program `book/examples/ch11.c` reuses the course's `jacobi_eigenvalues`, adds Numerov shooting, Sturm counting and a spectral basis, and checks every number quoted below.

## 11.1 The Schrödinger Equation as a Matrix Eigenproblem

This sub chapter turns the differential equation into a matrix, solves the matrix with the course's Jacobi routine, and examines the levels, eigenvectors and nodes that come out. Each later sub chapter refines one piece of this pipeline: 11.2 explains the error of the matrix exactly, 11.3 replaces it by a more accurate recursion, and 11.4 trades the full diagonalization for a search that finds one level at a time.

### 11.1.1 From Differential Operator to Matrix

The first step strips the equation of its physical constants. The second replaces the continuous variable `x` by a grid.

#### Units and the Time-Independent Equation

The time-dependent Schrödinger equation for a particle of mass `m` in a potential `V(x)` is `iħ ∂Ψ/∂t = −(ħ²/2m) ∂²Ψ/∂x² + VΨ`. Substitute a separated solution `Ψ(x, t) = ψ(x) e^{−iEt/ħ}`. The time derivative gives `E`, the exponential cancels, and what remains is the *time-independent* equation

    −(ħ²/2m) ψ″(x) + V(x) ψ(x) = E ψ(x).

The density `|Ψ|² = |ψ|²` is constant in time, which is why the state is called *stationary*. The left side defines the Hamiltonian `H = −(ħ²/2m) d²/dx² + V`, so the equation reads `Hψ = Eψ`, with `E` an eigenvalue of `H` and `ψ` its eigenfunction.

The separated form is worth reading slowly. The factor `ψ(x)` fixes the shape of the state once and for all. The factor `e^{−iEt/ħ}` is a complex number of modulus 1 that turns like a clock hand at the angular rate `E/ħ`. A standing wave on a string is the closest classical picture: its shape is fixed and only its amplitude rises and falls. The quantum version is quieter still, because the clock hand changes only the phase, never the magnitude, so `|Ψ|²` does not move at all. Energy is the rate at which the hand turns. Only a *superposition* of states with different energies has a density that changes, since the hands turn at different rates and their interference pattern beats. That beating is the subject of [Chapter 12](12-quantum-dynamics.md).

To remove the constants, measure lengths in a natural length `L` and energies in `ε = ħ²/(mL²)`. With `x = Lξ` and `E = εe` the equation becomes `−½ψ″(ξ) + v(ξ)ψ = eψ`, which is the course's ħ = m = 1 form. For an infinite square well of width 1 the solutions that vanish at both walls are `ψ_k = √2 sin(kπx)`, with `E_k = k²π²/2`, `k = 1, 2, …`.

Why `ħ²/(mL²)`? It is the only combination of `ħ`, `m` and `L` with the dimensions of energy, so every energy of the problem must be a pure number times it. It is also the uncertainty principle in one line. Confining a particle to a length `L` gives it a momentum of order `ħ/L`, and so a kinetic energy of order `(ħ/L)²/m`. A smaller box or a lighter particle raises every level. That is why an electron in a nanometre structure has level spacings of a fraction of an electronvolt, while a heavier particle in a wider box has levels so close together that they look continuous.

**Example 11.1** (Natural units for an electron in a 1 nm box). For an electron in a box of width `L = 1 nm`, restoring units gives `E_1 = (π²/2)ħ²/(mL²)`. This must agree with the textbook form `h²/(8mL²)`, written with Planck's constant `h = 2πħ`. The program evaluates both with the SI constants:

```text
--- Example 11.1: Natural units for an electron in a 1 nm box
energy unit hbar^2/(m L^2) = 0.0762 eV
E_1 = (pi^2/2) x unit = 0.3760 eV   h^2/(8 m L^2) = 0.3760 eV
```

A dimensionless level of 4.93 means 0.376 eV for this electron. Any number later in the chapter converts by one multiplication.

#### The Three-Point Laplacian and Dirichlet Walls

Place `n` interior points `x_j = jh`, `j = 1, …, n`, in the box `[0, 1]`, with spacing `h = 1/(n + 1)`, and write `ψ_j ≈ ψ(x_j)`. The infinite walls at `x_0 = 0` and `x_{n+1} = 1` force `ψ_0 = ψ_{n+1} = 0`. A condition that fixes the value of the solution on the boundary is called a *Dirichlet* condition. [§1.3.2](01-floating-point.md#132-richardson-extrapolation-and-the-spectral-view) showed that the three-point second difference

    ψ″(x_j) ≈ (ψ_{j+1} − 2ψ_j + ψ_{j−1}) / h²

has error `O(h²)`. Substituting it at every interior point gives `n` linear equations,

    −(1/2h²) ψ_{j−1} + (1/h² + V_j) ψ_j − (1/2h²) ψ_{j+1} = E ψ_j,

with `V_j = V(x_j)`. Because the wall values are zero, they drop out of the first and last rows. The result is `Hψ = Eψ` with the `n × n` matrix

    H_jj = 1/h² + V_j,    H_{j,j±1} = −1/(2h²),    all other entries 0.

Each row has a direct meaning. The kinetic part of row `j` can be written `(1/h²)[ψ_j − ½(ψ_{j−1} + ψ_{j+1})]`: it is the amount by which the sample `ψ_j` sticks out above the average of its two neighbours, scaled by `1/h²`. Picture beads threaded on a string. Where a bead lies on the straight line through its two neighbours, the string is not bent there and the kinetic term of that row vanishes. A bead that pokes out above the line marks a bend, and the sharper the bend, the larger the term. A wavefunction that wiggles more is bent more often and more sharply, which is why it has a higher energy, and why the smoothest admissible state is the ground state. The potential term `V_jψ_j` involves no neighbours at all: it is a local price for being at `x_j`.

`H` is real, symmetric and tridiagonal. Its symmetry is the discrete form of the Hermiticity of the continuum Hamiltonian. By the spectral theorem of [Chapter 2](02-linear-algebra.md), all `n` eigenvalues are therefore real and the eigenvectors can be chosen orthonormal. The walls are what make the problem finite, and a finite matrix has a discrete spectrum.

With `V = 0` the same matrix, apart from the factor `1/(2h²)`, is the stiffness matrix of the fixed-end chain in [§4.2.1](04-normal-modes.md#421-eigenvalues-of-tridiag1-2-1). The first and last rows correspond to the end masses, which are tied by a spring to a fixed support on one side. Two features of the continuum problem are lost on the way to the matrix. The wavefunction is known only at `n` points, and the operator has only `n` eigenvalues instead of infinitely many. The first loss is harmless for smooth states. The second means that the matrix can describe at most `n` levels, and Sub chapter 11.2 shows that only the lowest of them are accurate.

**Example 11.2** (The 3×3 box Hamiltonian). For `n = 3` we have `h = 1/4` and `1/h² = 16`, so `H = 16·tridiag(−½, 1, −½) = 8·tridiag(−1, 2, −1)`. Chapter 2 found the eigenvalues of `tridiag(−1, 2, −1)` for `n = 3` to be `2 − √2`, `2` and `2 + √2`. The box levels are therefore `8(2 − √2) = 4.686`, `16` and `8(2 + √2) = 27.314`. Jacobi confirms this, and so does the lattice formula `16(1 − cos(kπ/4))` derived in Section 11.2.1:

```text
--- Example 11.2: The 3x3 box Hamiltonian
h = 1/4, H = 16 tridiag(-1/2, 1, -1/2)
  E_1: Jacobi 4.686292   lattice 4.686292   continuum 4.934802
  E_2: Jacobi 16.000000   lattice 16.000000   continuum 19.739209
  E_3: Jacobi 27.313708   lattice 27.313708   continuum 44.413220
```

Three points already give the ground state to 5%, while the top level is off by almost 40%. This is a first hint that a grid resolves its lowest states best. The reason is the number of samples per wiggle. The ground state is a single arch, and three points trace an arch reasonably well. The third state has two nodes inside the box, and three points can only hint at its shape: the grid registers a wave, but not its curvature. Section 11.2.2 turns this observation into a rule.

#### Exercises

**Exercise 11.1.** Using Example 11.1, compute the photon energy and wavelength for the transition `k = 2 → 1`.

<details><summary>Answer</summary>

`E_2 − E_1 = 3E_1 = 1.128 eV`, so `λ = hc/ΔE ≈ 1099 nm`, which is in the near infrared. The size `L` tunes this colour, which is the principle behind quantum dots.

</details>

**Exercise 11.2.** The trace of a matrix equals the sum of its eigenvalues. Use this to check Example 11.2 without diagonalizing.

<details><summary>Answer</summary>

The trace is `n/h² = 48`, and `8(2 − √2) + 16 + 8(2 + √2) = 48`. With a potential the trace becomes `n/h² + Σ V_j`.

</details>

**Exercise 11.3.** Why are the off-diagonal entries negative? What would go wrong if they were positive?

<details><summary>Answer</summary>

The minus sign makes `−½d²/dx²` a positive operator whose slowly varying eigenvectors have the smallest eigenvalues. With positive off-diagonals the lowest eigenvector would alternate in sign from point to point. The "ground state" would then be the most oscillatory grid function, which has no continuum limit.

</details>

### 11.1.2 Solving It with Jacobi

The matrix eigenvalue problem is the one solved in [Chapter 2](02-linear-algebra.md). The course uses cyclic Jacobi rotations. They cost `O(n³)`, but they are simple, robust and very accurate for symmetric matrices. [§2.4.1](02-linear-algebra.md#241-the-jacobi-method) showed why: each plane rotation moves exactly `2a_pq²` of off-diagonal weight onto the diagonal, and once the off-diagonal entries are small the sweeps converge quadratically. Jacobi knows nothing about quantum mechanics. It sees a symmetric array of numbers, and the physics enters only through the entries we put in.

#### The Box in Code

The course builds the box on 100 interior points:

```c
int n = 100;
double h = 1.0 / (n + 1);
double *H = calloc((size_t)n * n, sizeof(double));
for (int i = 0; i < n; i++) {
    H[i * n + i] = 1.0 / (h * h);
    if (i + 1 < n) {
        H[i * n + i + 1] = -0.5 / (h * h);
        H[(i + 1) * n + i] = -0.5 / (h * h);
    }
}
double *eig = malloc((size_t)n * sizeof(double));
jacobi_eigenvalues(H, n, eig);
```

The matrix is stored dense although only three diagonals are nonzero. This wastes memory and time, but it lets one routine serve every symmetric problem in the course. A problem with many thousands of grid points would store only the two diagonals and use the Sturm bisection of Section 11.4.2.

**Example 11.3** (The course's box levels).

```text
--- Example 11.3: The course's box levels
n = 100 interior points, h = 1/101
  E_1 = 4.9344   exact = 4.9348   relative error -8.06e-05
  E_2 = 19.7328   exact = 19.7392   relative error -3.22e-04
  E_3 = 44.3810   exact = 44.4132   relative error -7.25e-04
```

The course checks agreement to 1%, and the levels pass easily. Two patterns deserve attention. First, the relative error grows like `k²`: the second error is four times the first and the third is nine times. Second, every error is negative, so the FD levels lie *below* the exact ones. Sub chapter 11.2 explains both patterns exactly.

Both have a short explanation in advance. The `k²` growth is a matter of resolution. Level `k` fits `k` half-wavelengths into the box, so it has fewer grid points per wiggle, and the relative error of the three-point formula grows like the square of (wavenumber × `h`), as [§1.3.2](01-floating-point.md#132-richardson-extrapolation-and-the-spectral-view) found for a single Fourier mode. The sign comes from the shape of a sine. For `sin(kx)` the fourth derivative `k⁴ sin(kx)` has the opposite sign to the second derivative `−k² sin(kx)`, so the correction `(h²/12)ψ⁗` hidden in the three-point formula always *reduces* the apparent curvature. A grid that sees too little curvature reports too little kinetic energy.

#### The Oscillator Ladder

The harmonic oscillator `V = x²/2` has the levels `E_n = n + ½`, `n = 0, 1, …`. Its eigenfunctions decay like `e^{−x²/2}`, so for the low states a box `[−8, 8]` is indistinguishable from the infinite line. Only the diagonal changes, to `H_jj = 1/h² + x_j²/2`. The course takes `n = 160`.

The two potentials make an instructive pair. In the box the walls stay put, so a higher state must squeeze more half-wavelengths into the same width, and the energy grows like `k²`. In the oscillator the walls are soft. A state of higher energy climbs further up the parabola before it turns back, so its classically allowed region widens as `E` grows. The wider room partly offsets the extra wiggles, and the levels grow only linearly. The box and the oscillator are two members of one family. A potential that rises more steeply than a parabola, such as `x⁴`, has levels that spread faster than linearly; one that rises more gently packs them closer together.

**Example 11.4** (The oscillator ladder from a matrix). The output shows the levels, the exact `n + ½`, and the prediction `n + ½ − h²(2n² + 2n + 1)/32` that Exercise 11.19 derives:

```text
--- Example 11.4: The oscillator ladder from a matrix
V = x^2/2 on [-8, 8], n = 160, h = 0.09938
  E_0 = 0.4997   exact 0.5   O(h^2) formula 0.4997
  E_1 = 1.4985   exact 1.5   O(h^2) formula 1.4985   spacing 0.9988
  E_2 = 2.4960   exact 2.5   O(h^2) formula 2.4960   spacing 0.9975
  E_3 = 3.4923   exact 3.5   O(h^2) formula 3.4923   spacing 0.9963
```

The ladder 0.4997, 1.4985, 2.4960, 3.4923 is the one in the course text, and its spacing is constant to better than half a percent. Even spacing is the physics of the oscillator: a field mode of frequency ω gains or loses energy only in equal steps ħω, which is why light of one frequency comes in identical photons. The slow decrease of the spacing is a lattice artefact, and the formula column shows that it is understood.

The classical counterpart of even spacing is the oscillator's isochronism: its period does not depend on its amplitude. The link is general. For highly excited states the spacing of neighbouring levels is `ħ` times the classical angular frequency `2π/T(E)` at that energy. The pendulum of [§5.2.1](05-pendulum.md#521-from-energy-to-kk) is a useful contrast. Its period grows with amplitude, slowly at first and without bound near the separatrix (Example 5.6), so a quantum pendulum has levels that crowd together as they approach the energy of the inverted position. The matrix method would show this with no new ideas: only the diagonal `V_j` and the boundary rows would change.

#### Eigenvectors, Orthogonality and Nodes

An eigenvector `v_k` of `H` is a grid sample of the wavefunction, `(v_k)_j ≈ c ψ_k(x_j)`, normalized so that `Σ_j (v_k)_j² = 1`. The course routine returns eigenvalues only, so `ch11.c` adds `jacobi_vectors`, which accumulates the rotations into a matrix `Q` whose columns are the eigenvectors. A *node* is an interior point where the wavefunction changes sign. On a grid it shows up as a sign change between neighbouring samples.

**Example 11.5** (Eigenvectors: sin(k pi x), orthonormal, k − 1 nodes). For the box with `n = 100`, the program compares each eigenvector with the normalized discrete sine `sin(kπx_j)/√((n+1)/2)`, counts its sign changes, and tests the orthonormality of all 100 eigenvectors:

```text
--- Example 11.5: Eigenvectors: sin(k pi x), orthonormal, k - 1 nodes
  k = 1: |<v_k, sin(k pi x)>| = 1.000000000000013   nodes = 0
  k = 2: |<v_k, sin(k pi x)>| = 1.000000000000014   nodes = 1
  k = 3: |<v_k, sin(k pi x)>| = 1.000000000000014   nodes = 2
  k = 4: |<v_k, sin(k pi x)>| = 1.000000000000012   nodes = 3
  max |Q^T Q - I| over all 100 eigenvectors: 2.9e-14
```

The overlaps equal 1 to rounding, so the grid eigenvectors are the sampled continuum eigenfunctions *exactly*. The `k`-th state has `k − 1` nodes, the pattern that Sturm's theorem makes precise in Section 11.4.2.

Two earlier results meet here. [§4.2.2](04-normal-modes.md#422-mode-shapes-the-dst-i-basis) found that Jacobi's eigenvectors of the five-mass chain are the DST-I sine vectors to rounding (Example 4.8), and the same holds at `n = 100` because the matrix is the same up to a factor. [§2.4.2](02-linear-algebra.md#242-sturm-sequences-and-bisection) showed that the number of nodes of the solution at energy `E` counts the eigenvalues below `E` (Example 2.23). Each additional node packs one more half-wavelength into the box, the same rule by which each overtone of a guitar string adds one more point that stays still. Orthogonality has a physical meaning too. A measurement of energy finds the particle in one level or another, and states that can be told apart with certainty by some measurement are exactly the orthogonal ones.

#### Exercises

**Exercise 11.4.** Repeat Example 11.3 with `n = 50`. Predict the error of `E_1` from the leading term `−π⁴h²/24` of Section 11.2.1 before running it.

<details><summary>Answer</summary>

With `h = 1/51`, the prediction is `−π⁴h²/24 = −0.001560`, and the exact lattice error is `−0.001560`. Halving `n` roughly quadruples the error.

</details>

**Exercise 11.5.** Why is dense Jacobi wasteful for a tridiagonal matrix? Which method from [Chapter 2](02-linear-algebra.md) exploits the structure?

<details><summary>Answer</summary>

Rotations fill in the zeros, so Jacobi needs `O(n²)` storage and `O(n³)` work per sweep. Sturm-sequence bisection uses only the two diagonals, costs `O(n)` per count, and finds any single level. Section 11.4 uses it.

</details>

**Exercise 11.6.** Justify the walls at `±8` for the oscillator.

<details><summary>Answer</summary>

`V(8) = 32` is about nine times `E_3`, and the ground state has fallen to `e^{−32} ≈ 1.3×10⁻¹⁴` of its central value. Forcing it to zero there changes nothing at double precision.

</details>

## 11.2 Exactness on the Lattice: Dispersion of the Discrete Kinetic Energy

The FD box spectrum is not an approximation to an unknown matrix spectrum. It is the exact spectrum of a lattice, and every digit of its discrepancy with `k²π²/2` comes from the lattice dispersion.

Two different errors could separate a computed level from `k²π²/2`. The *algebraic* error is the failure of the eigensolver to find the eigenvalues of the matrix it was given. The *discretization* error is the difference between that matrix and the operator `−½d²/dx²` it stands for. A map and the territory it shows are a fair picture: Jacobi reads the map perfectly, and every discrepancy is in the map. Separating the two errors is the first step in trusting any computed spectrum, and for the box both can be measured exactly.

### 11.2.1 The Lattice Spectrum in Closed Form

For `V = 0` the eigenproblem can be solved by hand, exactly as for the coupled chain of [Chapter 4](04-normal-modes.md) in [§4.2.1](04-normal-modes.md#421-eigenvalues-of-tridiag1-2-1).

#### Discrete Sine Eigenvectors

Try `ψ_j = sin(qjh)`. The identity `sin(α + β) + sin(α − β) = 2 sin α cos β` gives `ψ_{j+1} + ψ_{j−1} = 2 cos(qh) ψ_j`. Then each row of `Hψ` is

    (Hψ)_j = (1/h²) ψ_j − (1/2h²)(ψ_{j+1} + ψ_{j−1}) = (1/h²)(1 − cos qh) ψ_j.

The boundary rows must work too. At the left wall `ψ_0 = sin 0 = 0` holds automatically. At the right wall we need `ψ_{n+1} = sin q = 0`, so `q = kπ`. The eigenvectors are therefore `sin(kπjh)`, the DST-I basis of Chapter 4, and the eigenvalues are

    E_k(h) = (1/h²)(1 − cos kπh) = (2/h²) sin²(kπh/2),    k = 1, …, n.

For `k = n + 1` the vector vanishes, and larger `k` repeat earlier ones, so there are exactly `n` modes. For `n = 3` the formula gives `16(1 − cos(kπ/4))`, as used in Example 11.2.

The same calculation has now appeared three times in the book, with three names for one number. [§2.3.1](02-linear-algebra.md#231-the-model-problem-tridiag1-2-1) found the eigenvalues of `tridiag(−1, 2, −1)` as a test spectrum for iterative methods, [§4.2.1](04-normal-modes.md#421-eigenvalues-of-tridiag1-2-1) read them as the squared frequencies of a chain, and here, divided by `2h²`, they are energies:

| Chapter | Matrix | Eigenvalue at `θ = kπ/(n + 1)` | Meaning |
|---|---|---|---|
| 2 | `tridiag(−1, 2, −1)` | `4 sin²(θ/2)` | test spectrum |
| 4 | stiffness matrix, unit masses and springs | `ω² = 4 sin²(θ/2)` | squared mode frequency |
| 11 | `H = (1/2h²)·tridiag(−1, 2, −1)` | `E = (2/h²) sin²(θ/2)` | energy level |

Why does a sine work at all? In the interior every row of `H` looks the same, so `H` commutes with a shift by one site, and shift-invariant problems are solved by waves `e^{iqjh}`. The walls break the shift symmetry, but only at the ends, and in the gentlest possible way. The left wall selects the combination of `e^{iqjh}` and `e^{−iqjh}` that vanishes at `j = 0`, which is the sine, and the right wall quantizes `q` so that the sine vanishes again at `j = n + 1`. There are only `n` modes because wavenumbers that differ by `2π/h` give the same samples. That is the aliasing of the Brillouin zone in [§4.3.2](04-normal-modes.md#432-reading-the-dispersion-curve).

**Example 11.6** (Jacobi, lattice formula and continuum). For `n = 100`, to ten digits:

```text
--- Example 11.6: Jacobi, lattice formula and continuum
box E_1: Jacobi 4.9344043394  lattice formula 4.9344043394  continuum 4.9348022005
box E_2: Jacobi 19.7328436402  lattice formula 19.7328436402  continuum 19.7392088022
box E_3: Jacobi 44.3810013680  lattice formula 44.3810013680  continuum 44.4132198049
```

Jacobi and the lattice formula agree to all ten digits. The course's "better than 1%" is therefore not a loose statement: the algorithm finds the matrix eigenvalues essentially exactly, and the *whole* difference from `k²π²/2` belongs to the discretization.

#### The Modified Wavenumber

A continuum plane wave `e^{iqx}` has `E = q²/2`. On the lattice the same wave has `E = q̃²/2`, with the *modified wavenumber* `q̃ = (2/h) sin(qh/2)` introduced in [§1.3.2](01-floating-point.md#132-richardson-extrapolation-and-the-spectral-view). This is also the chain dispersion `ω = 2 sin(q/2)` of [Chapter 4](04-normal-modes.md), because the FD Laplacian and the mass–spring chain are the same matrix. Expanding `sin y = y − y³/6 + y⁵/120` with `y = kπh/2` gives

    E_k(h) = (k²π²/2)(1 − k²π²h²/12 + k⁴π⁴h⁴/360 − …),

so the leading error is

    E_k(h) − k²π²/2 ≈ −π⁴h²k⁴/24.

It is second order in `h` and grows like `k⁴`. The relative error `k²π²h²/12` depends only on `kh`, which measures how much the phase of the wave changes between neighbouring points.

A geometric picture makes the sign and the size of this error easy to remember. Draw a regular polygon with `P` sides inside a circle. Its perimeter falls short of the circumference, because each side is a chord that cuts across an arc, and the ratio is `sin(π/P)/(π/P)`. The lattice energy obeys the same law. With `θ = kπh` as in the table above, a wave sampled at `P = 2π/θ` points per wavelength has

    E_k(h) / (k²π²/2) = ( sin(π/P) / (π/P) )²,

the square of the polygon ratio, since `π/P = θ/2`. The grid follows each wavelength of the sine with `P` samples joined, in effect, by chords, and like the polygon it always comes up short. Doubling the number of sides cuts the shortfall by four, which is the `h²` law.

**Example 11.7** (The leading error −pi^4 h^2 k^4/24). For `h = 1/101`:

```text
--- Example 11.7: The leading error -pi^4 h^2 k^4/24
  k = 1: leading error -0.000398   actual -0.000398   ratio 1.0000
  k = 2: leading error -0.006366   actual -0.006365   ratio 0.9999
  k = 3: leading error -0.032228   actual -0.032218   ratio 0.9997
```

For `k = 1` the leading term `−0.000398` is the whole error. For larger `k` the next term `+k⁶π⁶h⁴/720` begins to show, and the program checks that the two terms together match the error to `10⁻⁹`.

This is the kind of expansion that Richardson extrapolation ([§1.3.2](01-floating-point.md#132-richardson-extrapolation-and-the-spectral-view)) exploits. The error contains only even powers of `h`, so two grids can be combined to cancel the leading term. Exercise 11.21 applies the same idea to Numerov's levels.

#### Exercises

**Exercise 11.7.** Show that each vector `sin(kπjh)`, `j = 1, …, n`, has squared norm `(n + 1)/2`.

<details><summary>Answer</summary>

Write `sin² = (1 − cos 2kπjh)/2`. The cosines summed over `j = 0, …, n` form a complete geometric series of roots of unity and sum to 0, so the sum over `j = 1, …, n` is `−1`. The norm is `(n + 1)/2`, which is `50.5` for `n = 100`. Orthogonality follows from the symmetry of `H` and the distinct eigenvalues.

</details>

**Exercise 11.8.** Evaluate the second correction `+k⁶π⁶h⁴/720` for `k = 1`, `n = 100`.

<details><summary>Answer</summary>

`π⁶/(720 × 101⁴) ≈ 1.28×10⁻⁸`. This equals the residual of the Jacobi `E_1` once the leading term is removed.

</details>

**Exercise 11.9.** Relate the normal-mode frequencies of a fixed-end chain with stiffness matrix `tridiag(−1, 2, −1)` to the box levels.

<details><summary>Answer</summary>

`H = (1/2h²)·tridiag(−1, 2, −1)`, so `ω_k² = 4 sin²(kπh/2) = 2h²E_k(h)`. A quantum particle on a lattice and a phonon share the same dispersion and the same Brillouin-zone cutoff.

</details>

### 11.2.2 Error Structure and the Sign of the Error

The closed form also tells us which levels can be trusted and on which side of the truth the error lies.

#### How Much of the Spectrum Is Trustworthy

The relative error of level `k` is `1 − (sin(θ/2)/(θ/2))² ≈ θ²/12`, with `θ = kπh`. The wavelength of `sin(kπx)` is `2/k`, so `2π/θ` is the number of grid points per wavelength. A fixed accuracy therefore requires a fixed number of points per wavelength, and higher states need finer grids. At `k = n`, `θ ≈ π`: neighbouring samples alternate in sign, which is the Nyquist limit of two points per wavelength. There the lattice energy saturates at `2/h²`, and its ratio to the continuum tends to `4/π²`.

Audio engineers know this limit as the Nyquist rate: a recording sampled at a rate `f_s` cannot represent any frequency above `f_s/2`, and frequencies close to that edge are represented poorly. The lattice is a sampled recording of the wavefunction, and [§4.3.2](04-normal-modes.md#432-reading-the-dispersion-curve) showed that its Brillouin zone is exactly this Nyquist band. The saturation of the energy at `2/h²` is the flattening of the dispersion curve at the zone edge, where the chain's group velocity vanishes.

**Example 11.8** (How much of the spectrum is trustworthy). Setting `θ²/12 = 0.01` predicts the 1% cutoff `k = √0.12/(πh)`:

```text
--- Example 11.8: How much of the spectrum is trustworthy
levels within 1% of k^2 pi^2/2: k = 1..11 of 100  (estimate sqrt(0.12)/(pi h) = 11.1)
top level: lattice 20397.1   continuum 49348.0   ratio 0.4133   (4/pi^2 = 0.4053)
```

Only 11 of the 100 levels are good to 1%. As a rule of thumb, an `n`-point grid reliably describes roughly its lowest tenth. The top levels are lattice artefacts: genuine eigenvalues of the matrix that describe no physical state. They still matter in [Chapter 12](12-quantum-dynamics.md), because the largest eigenvalue `≈ 2/h²` is the fastest phase rotation `e^{−iEt}` that a time stepper on this grid must handle.

The chain of Chapter 4 had the same feature (Example 4.7). A practical rule follows. When choosing a grid, the right question is not "how many points?" but "how many points per wavelength of the highest state I need?", and the `θ²/12` law answers it.

#### Below, Not Above: FD Is Not Variational

The *variational principle* says that the Rayleigh quotient `⟨φ|H|φ⟩/⟨φ|φ⟩` of any admissible trial function is at least `E_1`. Its generalization, the Courant–Fischer min–max theorem, says that restricting `H` to a subspace (the *Rayleigh–Ritz* method) gives eigenvalues that are *upper* bounds to the exact `E_k`. Discretizations of this kind are called *variational*. FD levels lie *below* the truth, because FD does not restrict `H` to a subspace. It replaces `H` by a different operator whose kinetic symbol `q̃²/2` is smaller than `q²/2` for every `q`.

The variational principle has a one-line proof. Expand a trial function in the exact eigenfunctions, `φ = Σ c_k ψ_k`. Orthonormality turns the Rayleigh quotient into

    ⟨φ|H|φ⟩/⟨φ|φ⟩ = Σ |c_k|² E_k / Σ |c_k|²,

a weighted average of the levels with non-negative weights. An average can never fall below its smallest member, so the quotient is at least `E_1`, with equality only when `φ` is the ground state. This is the Rayleigh quotient of [§2.3.2](02-linear-algebra.md#232-power-and-inverse-iteration), applied to an operator instead of a matrix, and its stationarity (Example 2.14) is why a mediocre trial function already gives a good energy. The Rayleigh–Ritz bound for the higher levels rests on the same idea. Restricting `H` to a subspace adds constraints to a minimization, and a constrained minimum can never lie below the free one: a ball rolling on a track laid across a valley cannot get lower than the valley floor.

FD escapes the bound by changing the valley instead of laying a track in it. Its matrix is not `H` seen through a subspace, but a different operator, whose kinetic energy is too small for every wave by the polygon factor of Section 11.2.1. Lowering the floor everywhere lowers every level.

The finite element method (FEM) with piecewise-linear "hat" functions is variational. Inserting `ψ = Σ c_j φ_j` into the Rayleigh quotient gives the generalized eigenproblem `½Kc = EMc`, with stiffness matrix `K = (1/h)·tridiag(−1, 2, −1)` and mass matrix `M = (h/6)·tridiag(1, 4, 1)`. Both matrices have the sine eigenvectors, with eigenvalues `(2/h)(1 − cos θ)` and `(h/3)(2 + cos θ)`, so

    E_k^FEM = (3/h²)(1 − cos θ)/(2 + cos θ) = (k²π²/2)(1 + k²π²h²/12 + …).

The FEM error is `+π⁴h²k⁴/24`, the mirror image of the FD error. In fact FD is FEM with the mass matrix *lumped* onto its diagonal, `M → hI`, and that shortcut destroys the upper bound.

*Lumping* is a term from structural engineering, where the mass matrix describes how the inertia of a continuous beam is shared among its nodes. The consistent matrix `(h/6)·tridiag(1, 4, 1)` lets each node feel part of its neighbours' inertia, because each hat function overlaps the next. The lumped matrix moves each node's share onto the node itself. That is simpler and makes the mass matrix diagonal, but the quotient it minimizes is no longer the exact Rayleigh quotient of the hat-function trial function, and the bound goes with it. The two methods side by side:

| | Finite differences | Linear finite elements |
|---|---|---|
| Unknowns | samples `ψ_j` | coefficients `c_j` of hat functions |
| Eigenproblem | `Hψ = Eψ` | `½Kc = EMc` |
| Mass matrix | `hI` (lumped) | `(h/6)·tridiag(1, 4, 1)` (consistent) |
| Level `E_k` | `(1/h²)(1 − cos θ)`, too low | `(3/h²)(1 − cos θ)/(2 + cos θ)`, too high |
| Leading error | `−π⁴h²k⁴/24` | `+π⁴h²k⁴/24` |
| Variational bound | none | upper bound |

**Example 11.9** (Finite differences below, finite elements above). The program finds the FEM levels independently, by bisection on the inertia of the tridiagonal matrix `K − 2EM` (the Sturm count of Section 11.4.2):

```text
--- Example 11.9: Finite differences below, finite elements above
  E_1: FD 4.9344043  FEM 4.9352001  continuum 4.9348022  (FD+FEM)/2 error +1.3e-08
  E_2: FD 19.7328436  FEM 19.7455756  continuum 19.7392088  (FD+FEM)/2 error +8.2e-07
  E_3: FD 44.3810014  FEM 44.4454569  continuum 44.4132198  (FD+FEM)/2 error +9.3e-06
```

FD and FEM bracket every level, and their average is accurate to `O(h⁴)`. The averaged mass matrix `(h/12)·tridiag(1, 10, 1)` is exactly the weighting of Numerov's method in Section 11.3, so its fourth order is no accident.

The averaging is a cousin of Richardson extrapolation ([§1.3.2](01-floating-point.md#132-richardson-extrapolation-and-the-spectral-view)). Richardson combines one method at two step sizes, weighting them so that the `h²` terms cancel. Here two methods at one step size have `h²` terms of equal size and opposite sign, so a plain average cancels them. Both tricks need the same knowledge: the form of the leading error, not merely its order.

#### Exercises

**Exercise 11.10.** How many points per wavelength does FD need for 1% accuracy in the energy?

<details><summary>Answer</summary>

`θ²/12 = 0.01` gives `θ ≈ 0.346`, so the grid needs `2π/θ ≈ 18.1` points per wavelength. That is nine times the Nyquist minimum.

</details>

**Exercise 11.11.** Expand `E_k^FEM` in `θ` and show that `(E^FD + E^FEM)/2 − k²π²/2 = O(h⁴)`.

<details><summary>Answer</summary>

With `1 − cos θ = θ²/2 − θ⁴/24` and `2 + cos θ = 3(1 − θ²/6 + …)`, the FEM level is `(θ²/2h²)(1 − θ²/12)(1 + θ²/6) = (θ²/2h²)(1 + θ²/12)`. The FD level is `(θ²/2h²)(1 − θ²/12)`. In the average the `θ²` corrections cancel.

</details>

**Exercise 11.12.** A student says: "my FD ground-state energy is an upper bound by the variational principle." What is wrong?

<details><summary>Answer</summary>

The principle bounds Rayleigh quotients of the *true* `H`. FD changes the operator itself, so no bound applies, and here its levels are too low. Only Galerkin-type methods, such as FEM with a consistent mass matrix or a basis-set expansion, give upper bounds.

</details>

## 11.3 Numerov's Method

The FD error is `O(h²)`. Higher order usually needs a wider stencil, but for the special form `ψ″ = −k(x)ψ`, which has no first-derivative term, Numerov (1924) found a three-term recursion with fourth-order accuracy at the cost of plain FD. Numerov devised it for orbit computations in celestial mechanics. It is now the standard tool for radial Schrödinger equations.

The usual way to raise the order of a difference formula is to use more points, as the five-point stencil of Exercise 1.11 does for the first derivative. Wider stencils fit badly at walls, where their outer points fall outside the box, and they turn a tridiagonal matrix into a wider band. Numerov's idea is different. The equation itself says what `ψ″` is at every grid point, namely `−kψ`, so the higher derivatives that spoil the three-point formula can be obtained from the equation instead of from more neighbours. A surveyor who knows that a road follows a circular arc needs fewer stakes to map it than one who knows nothing about the road.

### 11.3.1 Deriving a Fourth-Order Three-Term Recursion

The derivation finds the leading error of the second difference and then eliminates it using the differential equation itself.

#### Taylor Expansion of the Second Difference

Expanding `ψ(x ± h)` about `x` gives

    ψ(x ± h) = ψ ± hψ′ + (h²/2)ψ″ ± (h³/6)ψ‴ + (h⁴/24)ψ⁗ ± (h⁵/120)ψ⁽⁵⁾ + (h⁶/720)ψ⁽⁶⁾ ± …

Adding the two series doubles the even terms and cancels every odd one, and subtracting `2ψ_n` removes the constant:

    ψ_{n+1} − 2ψ_n + ψ_{n−1} = h²ψ″_n + (h⁴/12)ψ⁗_n + (h⁶/360)ψ⁽⁶⁾_n + O(h⁸).

So the three-point formula equals `ψ″ + (h²/12)ψ⁗ + …`. Its `h²/12` is the source of the `k²π²h²/12` in Section 11.2.1.

The cancellation of the odd terms is a symmetry argument. The stencil `(1, −2, 1)` is unchanged when `x` is reflected about `x_n`, while odd derivatives change sign under that reflection, so they cannot appear. Every symmetric scheme in this book shares the property, and it is why their error expansions advance in steps of `h²`.

**Example 11.10** (The h^4/12 term of the second difference). For `ψ = eˣ` at `x = 0` every derivative is 1, and the second difference is `2(cosh h − 1)/h² = 1 + h²/12 + h⁴/360 + …`:

```text
--- Example 11.10: The h^4/12 term of the second difference
  h = 0.10: error 8.3361e-04   h^2/12 8.3333e-04   h^2/12 + h^4/360 8.3361e-04
  h = 0.05: error 2.0835e-04   h^2/12 2.0833e-04   h^2/12 + h^4/360 2.0835e-04
```

#### Eliminating the Fourth Derivative

To cancel the `h⁴` term we need `ψ⁗` to `O(h²)`, and the equation supplies it. Write `f = ψ″ = −kψ`. Then `ψ⁗ = f″ = (f_{n+1} − 2f_n + f_{n−1})/h² + O(h²)`. Multiplied by `h⁴/12`, the `O(h²)` error becomes `O(h⁶)`. A crude estimate of `ψ⁗` is good enough precisely because it enters with that small prefactor: a correction need only be as accurate as the term it corrects is small. The result is

    ψ_{n+1} − 2ψ_n + ψ_{n−1} = (h²/12)(f_{n+1} + 10f_n + f_{n−1}) + O(h⁶).

Setting `f_j = −k_jψ_j` and collecting terms gives Numerov's method:

    (1 + h²k_{n+1}/12) ψ_{n+1} = 2(1 − 5h²k_n/12) ψ_n − (1 + h²k_{n−1}/12) ψ_{n−1}.

For the Schrödinger equation `k(x) = 2(E − V(x))`. Each step costs a few multiplications and one division, the same as FD.

The unknown `ψ_{n+1}` enters the derivation twice, directly and inside `f_{n+1}`. For a general nonlinear right side `f(x, ψ)`, Numerov would therefore be *implicit*, and each step would require solving an equation for `ψ_{n+1}`. Because the Schrödinger equation is linear in `ψ`, both appearances can be collected on the left, and the division by `1 + h²k_{n+1}/12` makes the step explicit.

Keeping the next Taylor terms (Exercise 11.13) shows that the exact solution misses the recursion by `−h⁶ψ⁽⁶⁾/240`. A single step from exact data therefore produces `ψ_{n+1}` too large by `h⁶ψ⁽⁶⁾/240`. This is the *local* error. Over a fixed interval the errors accumulate into a *global* error of `O(h⁴)` (Exercise 11.15).

[§3.1.2](03-ode-integrators.md#312-from-local-to-global-error) found that a one-step method loses one power of `h` between local and global error, because about `1/h` local errors add up. Numerov loses two. It is a two-step recursion for a second-order equation, so an error in one value also tilts the slope implied by two successive values, and a slope error grows with distance, like the miss of a rifle whose sights are off by a fixed angle. Summing the errors costs one power of `h`, as before; the growth of each error with distance costs the second.

**Example 11.11** (Numerov's local and global error on psi'' = −psi). For `k = 1` the solution is `sin x`, and `ψ⁽⁶⁾ = −sin x`. The program takes one step from exact values at `x = π/2`, where the predicted local error is `−h⁶/240`. It then integrates from `x = 0` to `x = 10`:

```text
--- Example 11.11: Numerov's local and global error on psi'' = -psi
  h = 0.10: local error -4.161e-09 (-h^6/240 = -4.167e-09)   global error at x = 10: -1.636e-06
  h = 0.05: local error -6.508e-11 (-h^6/240 = -6.510e-11)   global error at x = 10: -1.022e-07
  local ratio 63.9 (2^6 = 64)   global ratio 16.0 (2^4 = 16)
```

Halving `h` cuts the local error by `2⁶` and the global error by `2⁴`. This is the same bookkeeping as for the integrators of [Chapter 3](03-ode-integrators.md).

#### Exercises

**Exercise 11.13.** Show that Numerov's local truncation error is `−h⁶ψ⁽⁶⁾/240`.

<details><summary>Answer</summary>

The exact second difference is `h²ψ″ + h⁴ψ⁗/12 + h⁶ψ⁽⁶⁾/360`. Numerov's right side is `h²ψ″ + (h²/12)δ²ψ″ = h²ψ″ + h⁴ψ⁗/12 + h⁶ψ⁽⁶⁾/144`. Their difference is `h⁶ψ⁽⁶⁾(1/360 − 1/144) = −h⁶ψ⁽⁶⁾/240`.

</details>

**Exercise 11.14.** Extend Numerov to `ψ″ = −k(x)ψ + s(x)`.

<details><summary>Answer</summary>

Use `f = −kψ + s`. The recursion gains the source term `(h²/12)(s_{n+1} + 10s_n + s_{n−1})` on the right. This form solves Poisson's equation for the potential of a radial charge density.

</details>

**Exercise 11.15.** Why does an `O(h⁶)` local error give an `O(h⁴)`, not `O(h⁵)`, global error?

<details><summary>Answer</summary>

A recursion for a second-order equation has a homogeneous solution that grows linearly in the step count (for `k = 0`, `ψ_n = n`). An error `τ` made at step `m` therefore grows to about `(N − m)τ`. Summed over `N ∼ 1/h` steps, this gives `N²τ ∼ h⁴`.

</details>

### 11.3.2 Implementation and Stability

A recursion that is accurate on paper can still overflow or blow up. This section deals with both.

#### Starting Values and Overflow

At a Dirichlet wall `ψ_0 = 0`, and `ψ_1` may be any nonzero number: the equation is linear and homogeneous, so `ψ_1` only sets the scale. The book's version of the course's `numerov_end` (in `theory_examples.c`) takes the potential through a function pointer, so every example below shares it:

```c
double h = (b - a) / N, h2 = h * h / 12.0;
double x0 = a, x1 = a + h;
double k0 = 2 * (E - V(x0, par)), k1 = 2 * (E - V(x1, par));
double p0 = 0.0, p1 = 1e-10;
int cnt = 0;
for (int i = 1; i < N; i++) {
    double x2 = a + (i + 1) * h, k2 = 2 * (E - V(x2, par));
    double p2 = (2 * (1 - 5 * h2 * k1) * p1 - (1 + h2 * k0) * p0) / (1 + h2 * k2);
    if ((p2 < 0) != (p1 < 0)) cnt++;                          /* a node */
    p0 = p1; p1 = p2; k0 = k1; k1 = k2;
    if (fabs(p1) > 1e200) { p0 *= 1e-200; p1 *= 1e-200; }   /* rescaling guard */
}
```

Where `E < V` (the classically forbidden region) we have `k < 0`, and the solutions are growing and decaying exponentials. Past the right turning point, any admixture of the growing one takes over. For the oscillator it grows like `e^{x²/2}`. The guard rescales both stored values together, which changes no sign and no ratio.

The pendulum of [§5.4.2](05-pendulum.md#542-near-the-separatrix) gives a picture of the forbidden region. Read `ψ″ = −kψ` as an equation of motion, with `x` playing the role of time. Where `k > 0` it is an oscillator, and the solution swings back and forth. Where `k < 0` it reads `ψ″ = |k|ψ`, the same equation as the inverted pendulum near the top, `ε̈ = ε`. Its solutions are rising and falling exponentials, and as Example 5.18 showed, any small admixture of the rising one runs away. Integrating outward through a forbidden region is like balancing a pendulum upside down: the decaying solution is the one we want, and it is the one that rounding cannot hold. Overflow is the practical consequence. Doubles have a largest finite value ([§1.1.1](01-floating-point.md#111-representing-real-numbers)), and a solution that grows like `e^{x²/2}` reaches it on a long enough interval.

**Example 11.12** (The end value psi(7) changes sign at E_0). Shoot across `[−7, 7]` with `h = 0.1` at four energies near `E_0 = ½`:

```text
--- Example 11.12: The end value psi(7) changes sign at E_0
  E = 0.400: psi(7) = +5.440e+09
  E = 0.499: psi(7) = +3.299e+07
  E = 0.501: psi(7) = -3.267e+07
  E = 0.600: psi(7) = -1.949e+09
  e^{x^2/2} growth from 0 to 7: e^24.5 = 4.37e+10
```

Below `E_0` the solution blows up positive, and above it the solution crosses zero and blows up negative. Near `E_0`, `ψ(7)` passes linearly through zero. The billions, from a start of `10⁻¹⁰`, reflect two growth factors of about `e^{24.5}`: one going inward from the left wall and one going out past the right turning point. Only the sign is needed.

The course has met this idea before. In [§5.2.2](05-pendulum.md#522-checking-the-elliptic-formula-by-simulation) the pendulum's period was measured by integrating the motion until `θ` changed sign and then locating the crossing. Here too a sign change locates the answer, but the roles are exchanged:

| | Pendulum period (Chapter 5) | Shooting (this chapter) |
|---|---|---|
| Integrate in | time `t` | position `x` |
| Watch | `θ(t)` along one trajectory | `ψ(x_max; E)` at the end of each trajectory |
| Root sought in | the independent variable `t` | the parameter `E` |
| One root costs | one integration | one integration per trial `E` |

The pendulum needed one run and an interpolation inside it. Shooting needs a whole run for every trial energy, which is why the search over `E` in Section 11.4 must be efficient.

#### Stability and Phase Error

Freeze `k` at a constant, write `a = h²k/12`, and look for solutions `ψ_n = rⁿ`. The recursion becomes

    r² − 2c r + 1 = 0,    c = (1 − 5a)/(1 + a).

To see this, substitute `ψ_n = rⁿ`, divide by `r^{n−1}`, and divide by `1 + a`. The quadratic's constant term is 1 and its middle coefficient is `−2c`.
The two roots multiply to 1. If `|c| ≤ 1`, they are `e^{±iθ}` with `cos θ = c`, giving bounded oscillations. If `c < −1`, one root is real with `|r| > 1`, a sawtooth instability with no physical counterpart. Setting `c = −1` gives `a = ½`:

    Numerov is stable for  h²k < 6,  i.e.  h√k < √6 ≈ 2.45.

In forbidden regions `c > 1`, and the real roots `r` and `1/r` are the physical exponentials, not an instability. In the stable range the only error is in the phase. With `φ = h√k`, `c = 1 − φ²/2 + φ⁴/24 − φ⁶/288 + …`, while `cos φ` has `−φ⁶/720` in place of `−φ⁶/288`. Since `cos θ − cos φ ≈ −φ(θ − φ)`, this gives

    θ − φ ≈ φ⁵/480  per step,

which accumulates to a fourth-order phase error over a fixed length.

**Example 11.13** (Numerov's stability limit and phase error).

```text
--- Example 11.13: Numerov's stability limit and phase error
  h^2 k = 5.9: (1 - 5a)/(1 + a) = -0.97765   max |r| = 1.0000
  h^2 k = 6.1: (1 - 5a)/(1 + a) = -1.02210   max |r| = 1.2335
  h sqrt(k) = 0.50: phase per step 0.5000657862   error 6.579e-05   phi^5/480 = 6.510e-05
  h sqrt(k) = 0.25: phase per step 0.2500020396   error 2.040e-06   phi^5/480 = 2.035e-06
```

Just past the limit the solution grows by 23% per step. The phase error matches `φ⁵/480` to about 1%. Numerov waves therefore oscillate slightly too fast but never grow or decay: they are bounded and slightly detuned, like the symplectic integrators of [Chapter 3](03-ode-integrators.md).

The comparison with Verlet can be made exact. Verlet's position form, `q_{n+1} − 2q_n + q_{n−1} = −h²ω²q_n`, is the plain three-point recursion, the FD counterpart of Numerov with `t` in place of `x`. [§3.2.2](03-ode-integrators.md#322-predicting-the-courses-energy-errors) and [§4.1.2](04-normal-modes.md#412-decoupling-modal-coordinates-and-energy) analysed it through the same characteristic equation:

| | Verlet (three-point FD) | Numerov |
|---|---|---|
| `c` in `r² − 2cr + 1 = 0` | `1 − φ²/2` | `(1 − 5φ²/12)/(1 + φ²/12)` |
| Stable for | `φ < 2` | `φ < √6` |
| Phase error per step | `φ³/24` | `φ⁵/480` |
| Phase error over a fixed length | `O(h²)` | `O(h⁴)` |

Here `φ = hω` for Verlet and `φ = h√k` for Numerov. For a few extra multiplications per step, Numerov gains two orders of phase accuracy and a slightly wider stability range.

#### Exercises

**Exercise 11.16.** What is the largest stable `h` for the oscillator level `E_20 = 20.5`?

<details><summary>Answer</summary>

`k` is largest at `x = 0`, where `k_max = 41`, so the limit is `h < √(6/41) ≈ 0.3825`. Accuracy needs a much smaller `h`.

</details>

**Exercise 11.17.** Beyond the turning points the oscillator's solutions behave like `e^{±x²/2}`. By what factor does their ratio change from `x = 0` to `x = 7`? What follows for integrating a decaying tail outward?

<details><summary>Answer</summary>

The ratio changes by `e^{49} ≈ 1.9×10²¹`. A rounding-level admixture of `10⁻¹⁶` therefore dominates by about `10⁵` at `x = 7`. Outward integration cannot follow a decaying tail, but the eigenvalue is still found, because only the sign of the growing part is used.

</details>

**Exercise 11.18.** Would starting with `ψ_1 = −10⁻¹⁰` change any computed level?

<details><summary>Answer</summary>

No. The solution flips sign everywhere, which moves neither its sign changes nor the energy at which `ψ(x_max)` crosses zero.

</details>

## 11.4 Shooting, Nodes, and Choosing a Method

Diagonalization finds all levels at once. *Shooting* finds one level at a time, by turning the boundary-value problem into an initial-value problem plus root-finding. Sturm's node theorem makes the method reliable. Diagonalization is like a spectrum analyser that displays every radio station at once; shooting is a tuning knob that finds one station precisely and ignores the rest. When only a few levels are needed, or the grid is too fine for a dense matrix, the knob wins.

### 11.4.1 Shooting with Bisection

The name comes from artillery: adjust the aim, here the energy, until the trajectory hits the target, here the far wall.

#### The Shooting Function

Fix `E`, start at the left wall with `ψ = 0`, integrate with Numerov to the right wall, and record `F(E) = ψ(x_max; E)`. At an eigenvalue both boundary conditions hold, so `F = 0`, and Example 11.12 showed that `F` changes sign there. Given a bracket containing exactly one level, *bisection* halves the bracket while keeping the sign change inside. It needs no derivatives and cannot fail. For the oscillator the course uses the bracket `[n + 0.1, n + 0.9]`.

Why can bisection not fail? The recursion's coefficients depend continuously on `E`, so `F(E)` does too, and a continuous function that is positive at one end of an interval and negative at the other must vanish in between. Each halving keeps a sign change inside, so the bracket shrinks onto a root by a factor of two per step, the rate of the Sturm bisection in [§2.4.2](02-linear-algebra.md#242-sturm-sequences-and-bisection) (Example 2.22). The weakness is the bracket itself. If it holds two levels, `F` has the same sign at both ends and bisection sees nothing; if it holds three, it finds one of them without saying which. Section 11.4.2 removes this weakness.

**Example 11.14** (Numerov shooting for the oscillator). Levels on `[−7, 7]` with `h = 0.1` and `h = 0.05`:

```text
--- Example 11.14: Numerov shooting for the oscillator
harmonic oscillator E_0..E_3, Numerov shooting on [-7,7]:
  E_0: h=0.1 0.499999608832   h=0.05 0.499999975577   errors 3.91e-07 2.44e-08
  E_1: h=0.1 1.499997260729   h=0.05 1.499999829025   errors 2.74e-06 1.71e-07
  E_2: h=0.1 2.499990212035   h=0.05 2.499999389300   errors 9.79e-06 6.11e-07
  E_3: h=0.1 3.499975320217   h=0.05 3.499998460819   errors 2.47e-05 1.54e-06
```

Every error drops by a factor of 16 when `h` halves, and at `h = 0.05` the ground state is good to `2.4×10⁻⁸`. Errors grow with `n` because higher states oscillate faster: the local wavenumber `√(2(E − V))` grows with `E`, and with it `h√k`.

#### Order from Two Grids

If `e(h) ≈ Chᵖ`, the observed order is `p = log₂(e(h)/e(h/2))`. To compare, the FD level is found on the same spacing by the Sturm bisection of [Chapter 2](02-linear-algebra.md), using 159 and 319 interior points on `[−8, 8]`.

This is the measurement of [§1.3.1](01-floating-point.md#131-truncation-error-and-order) and [§3.1.2](03-ode-integrators.md#312-from-local-to-global-error), applied to an eigenvalue instead of a derivative or a trajectory. It is meaningful only in the asymptotic regime: if `h` is too large, higher terms pollute the ratio, and if the error approaches rounding, noise does. Comparing FD and Numerov at the *same* spacing keeps the contest fair, since both then cost the same per grid point.

**Example 11.15** (Fourth order against second order).

```text
--- Example 11.15: Fourth order against second order
  FD (Sturm bisection) E_3: h=0.1 3.49216962  h=0.05 3.49804576   order 2.00
  Numerov E_3 order 4.00
  at h = 0.1: FD error 7.83e-03, Numerov error 2.47e-05, ratio 317
```

The observed orders are 2.00 and 4.00. At the same `h = 0.1`, Numerov's `E_3` is about 300 times more accurate than FD's (`2.5×10⁻⁵` against `7.8×10⁻³`), at the same cost per point. The FD error also matches the prediction `25h²/32 = 7.81×10⁻³` of Exercise 11.19.

#### Exercises

**Exercise 11.19.** Show that the FD oscillator ladder is not evenly spaced, and estimate the `O(h²)` curvature of the ladder.

<details><summary>Answer</summary>

On smooth functions the FD kinetic operator is `−½(ψ″ + h²ψ⁗/12) = p²/2 − (h²/24)p⁴`. First-order perturbation theory gives `ΔE_n = −(h²/24)⟨p⁴⟩_n`, and for the oscillator `⟨p⁴⟩_n = 3(2n² + 2n + 1)/4`. Hence `E_n(h) ≈ n + ½ − h²(2n² + 2n + 1)/32`. The spacing is `1 − h²(n + 1)/8`, and its second difference is `−h²/8 = −0.00125` at `h = 0.1`, against a measured `−0.001254`.

</details>

**Exercise 11.20.** Find the four lowest levels of `V = x²/2 + λx⁴` for `λ = 0.1` by Numerov shooting, and compare them with first-order perturbation theory, `ΔE_n = 3λ(2n² + 2n + 1)/4`.

<details><summary>Answer</summary>

On `[−6, 6]` with `h = 0.025`: 0.559146, 1.769503, 3.138624 and 4.628883, in agreement with Hioe and Montroll (1975). Perturbation theory gives 0.5750, 1.8750, 3.4750 and 5.3750. It always overestimates, and the error grows like `n²`, because `λ⟨x⁴⟩` outgrows the unit spacing. Use node-count bisection (Section 11.4.2), since the levels leave `[n + 0.1, n + 0.9]`.

</details>

**Exercise 11.21.** Apply Richardson extrapolation ([Chapter 1](01-floating-point.md)) to Numerov's `E_3`.

<details><summary>Answer</summary>

`(16E(h/2) − E(h))/15 = 3.500000003526`, an error of `3.5×10⁻⁹`, about 440 times smaller than at `h = 0.05`. This works because a symmetric scheme's error contains only even powers of `h`.

</details>

### 11.4.2 The Node Theorem and Sturm Counting

Sign bisection needs a bracket containing exactly one level, which we usually do not have. Sturm's oscillation theorem removes that need.

#### Sturm Oscillation: n Nodes for the n-th State

For `−½ψ″ + Vψ = Eψ` with Dirichlet walls, Sturm–Liouville theory states three facts.

1. The eigenvalues are real and simple: `E_0 < E_1 < E_2 < …`.
2. The eigenfunction `ψ_n` has exactly `n` interior nodes.
3. As `E` increases, the nodes of the shooting solution move toward the starting wall, and a new node enters at the far wall each time `E` passes an eigenvalue.

Fact 3 follows from Sturm's comparison theorem: a larger `k = 2(E − V)` makes the solution oscillate faster, so its zeros arrive earlier. Read `ψ″ = −kψ` once more as an oscillator in the "time" `x`, now with a spring constant `k(x)` that varies along the way. A stiffer spring makes a mass swing faster and reach zero sooner. Raising `E` stiffens the spring everywhere, so every zero slides toward the starting wall and new zeros are drawn in from the far end. The simplicity claimed in Fact 1 has an equally short argument: two solutions with the same `E` that both vanish at the left wall differ only in their initial slope, so by linearity one is a multiple of the other, and a level in one dimension cannot be degenerate. Together the three facts give the rule

    #(nodes of the shooting solution at E) = #(eigenvalues below E).

The oscillator picture also gives a quick estimate of the levels, and it ties this chapter to the pendulum's period integral. In [§5.2.1](05-pendulum.md#521-from-energy-to-kk) the period came from adding up `dθ/|θ̇|` between the turning points. Here the quantity to add up is the phase `√k dx` that the oscillating solution gains between its turning points `x_1` and `x_2`. Successive nodes are a phase `π` apart, and each soft turning point adds an extra `π/4`, which gives the semiclassical Bohr–Sommerfeld condition

    ∫_{x_1}^{x_2} √(2(E − V(x))) dx ≈ (n + ½)π.

For the oscillator the turning points are `∓√(2E)` and the integral `∫ √(2E − x²) dx` is the area of a half disc, `πE`. The condition gives `E = n + ½`, exactly the ladder of Example 11.4. Two hard walls replace `n + ½` by `n + 1`, and with `k = n + 1` the condition `√(2E) = kπ` gives the box levels `k²π²/2`, again exactly. For other potentials the rule is approximate and best for large `n`.

The node rule is the continuum form of the Sturm count of [Chapter 2](02-linear-algebra.md), in which the negative pivots of the `LDLᵀ` factorization of `H − EI` count the levels below `E`. The two counts are in fact the *same* calculation. Write the FD row as `eψ_{i−1} + (d_i − E)ψ_i + eψ_{i+1} = 0`, with `e = −1/2h²`, and define `q_i = −eψ_{i+1}/ψ_i`. Dividing the row by `ψ_i` gives `q_i = d_i − E − e²/q_{i−1}`, which is exactly the pivot recursion of `sturm_count`:

```c
double q = d[0] - E;
if (q < 0) cnt++;
for (int i = 1; i < n; i++) {
    if (q == 0) q = 1e-300;
    q = d[i] - E - e[i - 1] * e[i - 1] / q;
    if (q < 0) cnt++;
}
```

Since `e < 0`, a negative pivot means `ψ_{i+1}/ψ_i < 0`, which is a node. The two programs of the next example therefore do the same thing in two dialects: one watches the wavefunction change sign, the other watches a pivot turn negative. [§2.4.2](02-linear-algebra.md#242-sturm-sequences-and-bisection) reached the identity from the matrix side (Example 2.23); here it comes from the differential equation.

**Example 11.16** (Nodes of the shooting solution count the levels below E). The program counts Numerov sign changes on `[−7, 7]` and FD negative pivots on `[−8, 8]`, both with `h = 0.05`, and compares them with the exact number of levels below `E`:

```text
--- Example 11.16: Nodes of the shooting solution count the levels below E
  E = 0.3: Numerov nodes 0   FD Sturm count 0   exact 0
  E = 1.0: Numerov nodes 1   FD Sturm count 1   exact 1
  E = 2.0: Numerov nodes 2   FD Sturm count 2   exact 2
  E = 3.0: Numerov nodes 3   FD Sturm count 3   exact 3
  E = 4.2: Numerov nodes 4   FD Sturm count 4   exact 4
```

The count is an integer and is insensitive to rescaling and rounding, so it never mislabels a level.

#### Bisection on the Node Count

To find level `n`, take any interval known to contain it, evaluate the count at the midpoint, and move the upper end down if the count exceeds `n`, otherwise the lower end up. The interval always contains the step of the count from `n` to `n + 1`, which is `E_n`. The search cannot converge to a neighbouring level or skip one.

| | Sign bisection | Node-count bisection |
|---|---|---|
| Information used | sign of `ψ(x_max; E)` | number of sign changes of `ψ(x; E)` |
| Starting bracket | must hold exactly one level | any interval holding the wanted level |
| Says which level it found | no | yes |
| Cost per trial energy | one integration | one integration |

The count works like the floor display in a lift. Sign bisection only says "up" or "down"; the count says which floor you are on, so the search can be aimed at any floor from anywhere in the building.

**Example 11.17** (Bisection on the node count finds level n). Find `E_0`, `E_5` and `E_9` from the single interval `[0, 20]`:

```text
--- Example 11.17: Bisection on the node count finds level n
  n = 0: node bisection on [0, 20] E = 0.4999999756   sign bisection 0.4999999756   error 2.4e-08
  n = 5: node bisection on [0, 20] E = 5.4999943546   sign bisection 5.4999943546   error 5.6e-06
  n = 9: node bisection on [0, 20] E = 9.4999716594   sign bisection 9.4999716594   error 2.8e-05
```

Both searches reach the same root of the same discrete problem. The node count simply needs no hint about where to look.

One-sided shooting works here because the interval is short and the guard prevents overflow. Production codes integrate *inward* from both walls to a matching point near a turning point and match the logarithmic derivatives `ψ′/ψ` of the two pieces. This never integrates into the growing direction (Exercise 11.17), and it also yields usable tails for the eigenfunction. Two crews boring a railway tunnel from opposite sides of a mountain work the same way: each digs from its own side, and the join is checked where they meet. Matching `ψ′/ψ` instead of `ψ` makes the join independent of the arbitrary scale of each piece.

#### Exercises

**Exercise 11.22.** Replace the walls at `±7` by the asymptotic condition `ψ ∝ e^{−x²/2}`. How much does `E_0` change at `h = 0.05`?

<details><summary>Answer</summary>

Not visibly. The ground state at the wall is `e^{−24.5} ≈ 2.3×10⁻¹¹` of its central value, and the energy shift goes as the square of such a factor. Moving the walls from `±7` to `±8` leaves `E_0 = 0.499999975577` unchanged to 12 digits, far below the `10⁻⁸` discretization error.

</details>

**Exercise 11.23.** Without diagonalizing, how many levels of the `n = 100` FD box lie below `E = 100`?

<details><summary>Answer</summary>

In the continuum, `k²π²/2 < 100` gives `k ≤ √200/π = 4.50`, so 4 levels. The lattice levels `E_4 ≈ 78.9` and `E_5 ≈ 123.1` give the same answer, and so does `sturm_count`.

</details>

**Exercise 11.24.** Prove that the pivots satisfy `q_i = −eψ_{i+1}/ψ_i` for the FD solution with `ψ_0 = 0`, `ψ_1 = 1`. What happens if some `ψ_i = 0`?

<details><summary>Answer</summary>

Divide row `i` by `ψ_i` and use `eψ_{i−1}/ψ_i = −e²/q_{i−1}`. The base case `q_1 = d_1 − E` follows from `ψ_0 = 0`. If `ψ_i = 0`, then `q_{i−1} = 0` and the next pivot is infinite. The code's `10⁻³⁰⁰` amounts to nudging `E` by a rounding-sized amount, which leaves the count correct.

</details>

### 11.4.3 Which Tool When

The chapter's methods differ in cost, accuracy and what they deliver.

#### Cost and Accuracy

| Method | Work | Accuracy | Delivers |
|---|---|---|---|
| Dense Jacobi on the FD matrix | `O(n³)` | `O(h²)` | all levels and eigenvectors |
| Sturm bisection on the tridiagonal | `O(n)` per bisection step | `O(h²)` | any chosen level |
| Numerov shooting | `O(n)` per energy | `O(h⁴)` | one level at a time |
| Spectral (FFT) or DVR basis | `O(n³)` dense, small `n` | exponential for smooth `V` | all levels |

**Example 11.18** (Grid points for E_3 to 1e−6). How fine a grid gives the oscillator's `E_3` to `10⁻⁶`? FD has `e ≈ C₂h²` with `C₂ = 25/32` (Exercise 11.19). Numerov has `e ≈ C₄h⁴`, with `C₄` read from Example 11.14. Solve each for `h`, then run both methods:

```text
--- Example 11.18: Grid points for E_3 to 1e-6
  FD: C2 = 25/32, h = 1.13e-03, 14143 points, error 1.00e-06
  Numerov: C4 = 0.247, h = 0.0449, 313 points, error 9.86e-07
  FD needs 45 times as many points
```

Both predictions hit the target, so the error models are quantitative. The point count scales as `ε^{−1/2}` for FD and as `ε^{−1/4}` for Numerov, so the gap widens for tighter targets. In words: for each further decimal digit, FD must multiply its grid by `√10`, Numerov only by the fourth root of 10.

#### Spectral and DVR Bases

For smooth problems one can beat any fixed order. In the sinc *discrete variable representation* (DVR) of Colbert and Miller (1992), the basis functions are sinc functions centred on the grid `x_i = ih`. Each equals 1 at its own point and 0 at the others. The potential matrix is diagonal, `V_ii = V(x_i)`, and the kinetic matrix is

    T_ii = π²/(6h²),    T_ij = (−1)^{i−j} / (h²(i − j)²)  (i ≠ j).

`T` is dense, but it represents every wavenumber `|q| < π/h` exactly, with no modified wavenumber. The sinc is the natural basis for a grid because it is the interpolant of sampling theory: it builds, from the samples, the function that contains no wavenumber beyond the Nyquist limit `π/h` of [§4.3.2](04-normal-modes.md#432-reading-the-dispersion-curve). FD judges the curvature at a point from its two neighbours, like judging the bend of a road from three posts. DVR uses every post on the road, with weights proportional to `(−1)^{i−j}/(i − j)²`, and so sees the true curvature of every wave the grid can hold. The diagonal entry is the kinetic energy averaged over that band,

    (h/2π) ∫_{−π/h}^{π/h} (q²/2) dq = (h/2π)·(1/3)(π/h)³ = π²/(6h²).

For the oscillator the only error is the momentum-space weight beyond `π/h`, which falls like `e^{−(π/h)²}`. The same mechanism gives the exponential accuracy of the Fourier methods in [Chapter 12](12-quantum-dynamics.md), and of the rectangle rule for smooth periodic integrands in [§5.3.2](05-pendulum.md#532-spectral-accuracy-of-the-rectangle-rule): when a function is smooth, the only error is the part of its spectrum that the grid cannot hold, and that part is exponentially small.

**Example 11.19** (Sinc DVR: exponential convergence). The program builds the DVR matrix on `|x_i| ≤ 7` and diagonalizes it with `jacobi_eigenvalues`:

```text
--- Example 11.19: Sinc DVR: exponential convergence
  h = 1.00 (15 points): E_0..E_3 = 0.4998047213 1.5029890675 2.4713823376 3.6005120303   max error 1.0e-01
  h = 0.75 (19 points): E_0..E_3 = 0.4999998830 1.5000036129 2.4999389094 3.5005254122   max error 5.3e-04
  h = 0.50 (29 points): E_0..E_3 = 0.5000000000 1.5000000000 2.5000000000 3.5000000000   max error 3.5e-12
```

Going from `h = 0.75` to `h = 0.5` gains eight orders of magnitude. Twenty-nine points beat Numerov's 280 (Example 11.14) by more than five orders. The price is a dense matrix and a need for smoothness: a kink or a hard wall inside the domain brings back algebraic convergence, and there Numerov and FD remain the robust choice.

Looking back, the chapter has read one matrix four ways: as a matrix for Jacobi, as a lattice whose dispersion explains every digit of its error, as a recursion that became Numerov's shooting method, and as a Sturm sequence that counts nodes. [Chapter 12](12-quantum-dynamics.md) reads it a fifth way, as the generator of the time evolution `e^{−iHt}`. There the top levels dismissed here as artefacts return, because they set the fastest phase a time stepper must follow.

#### Exercises

**Exercise 11.25.** For the double well `V = (x² − a²)²/(2a²)`, which has minima at `±a`, ω = 2 in each well and barrier height `a²/2`, show that the splitting `E_1 − E_0` is exponentially small. Can FD at `h = 0.1` resolve it for `a = 3`?

<details><summary>Answer</summary>

Semiclassically `ΔE ∝ e^{−S}`, where the barrier action is `S ≈ ∫_{−a}^{a} √(2V) dx = 4a²/3`. Numerov gives `ΔE = 4.785×10⁻²` for `a = 2` and `1.074×10⁻⁴` for `a = 3`, a ratio of 446. The bare exponential `e^{20/3} ≈ 786` sets the scale, and the prefactors account for the rest. FD at `h = 0.1` misplaces each level by about `10⁻³`, ten times the `a = 3` splitting. Independent level calculations therefore need `εE_0 ≪ ΔE`. On a common grid the errors of the two levels nearly cancel, and the FD splitting `1.089×10⁻⁴` is only 1.4% off. Deeper barriers should not rely on that luck.

</details>

**Exercise 11.26.** Test the claim that the DVR error in Example 11.19 behaves like `e^{−π²/h²}` times a slowly varying factor.

<details><summary>Answer</summary>

Plot `−ln(error)` against `1/h²`. The successive slopes are 6.8 and 8.5, which rise toward `π² ≈ 9.87` as the polynomial prefactor matters less.

</details>

**Exercise 11.27.** You need the lowest 5 levels of a smooth potential to `10⁻¹⁰`, and all 200 levels of a potential with a step to a relative accuracy of `10⁻³`. Choose a method for each.

<details><summary>Answer</summary>

For the smooth case, use a DVR or Fourier basis with a few dozen points, or Numerov plus Richardson extrapolation. For the step, spectral convergence is lost. Build an FD or FEM grid with about 60 points per wavelength at level 200 (`θ²/12 = 10⁻³` gives `θ ≈ 0.11`, 57 points; compare the 18 points for 1% of Exercise 11.10), roughly 6000 grid points, and use Sturm bisection for `O(n)` work per level.

</details>

## Further reading

- B. V. Numerov, *A method of extrapolation of perturbations*, Monthly Notices of the Royal Astronomical Society, 1924.
- D. T. Colbert and W. H. Miller, *A novel discrete variable representation for quantum mechanical reactive scattering via the S-matrix Kohn method*, Journal of Chemical Physics, 1992.
- F. T. Hioe and E. W. Montroll, *Quantum theory of anharmonic oscillators. I. Energy levels of oscillators with positive quartic anharmonicity*, Journal of Mathematical Physics, 1975.
- D. J. Griffiths, *Introduction to Quantum Mechanics*, 2nd ed., Pearson Prentice Hall, 2005.
- J. M. Thijssen, *Computational Physics*, 2nd ed., Cambridge University Press, 2007.
- S. E. Koonin and D. C. Meredith, *Computational Physics: Fortran Version*, Addison-Wesley, 1990.
- B. N. Parlett, *The Symmetric Eigenvalue Problem*, SIAM, 1998.
- G. Strang and G. J. Fix, *An Analysis of the Finite Element Method*, Prentice-Hall, 1973.
- L. N. Trefethen, *Spectral Methods in MATLAB*, SIAM, 2000.
- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press, 2013.
