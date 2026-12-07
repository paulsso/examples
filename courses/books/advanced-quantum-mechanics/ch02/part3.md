
## 2.3 Time Reversal

Film a billiard shot and play it backwards: the balls retrace their paths with reversed velocities, a perfectly lawful collision. Newton's equations contain the second time derivative, which does not change sign under `t → −t`. This sub chapter shows why the quantum operator for this symmetry must be antiunitary, and builds it for particles with spin.

### 2.3.1 Why Time Reversal Is Antiunitary

Classically, positions stay and momenta flip. The canonical commutator decides what kind of quantum operator can do the same.

#### Playing the Film Backwards

Demand of `Θ` what the reversed film shows:

    Θ x Θ⁻¹ = x,    Θ p Θ⁻¹ = −p.

Apply both to the commutator `[x, p] = i`. The left side becomes `Θ[x, p]Θ⁻¹ = [x, −p] = −i`. The right side is `ΘiΘ⁻¹`. If `Θ` were linear this would be `i`, and the equation would read `−i = i`. The only way out is that `Θ` conjugates numbers:

    Θ i Θ⁻¹ = −i.

So `Θ` is antilinear, and by Wigner's theorem antiunitary: `Θ = UK` for some unitary `U` and complex conjugation `K` in a chosen basis. For a spinless particle in the position basis, the simplest choice works:

    Θ = K,    (Θψ)(x) = ψ*(x).

`x` is real, so `KxK = x`; `−i d/dx` contains an `i`, so `KpK = −p`.

There is a second, dynamical reason for antilinearity. If `H` is real, conjugating the Schrödinger equation `i∂_tψ = Hψ` gives `−i∂_tψ* = Hψ*`, which is the Schrödinger equation with `t → −t`. So `ψ*(x, −t)` is a solution whenever `ψ(x, t)` is. Time evolution backwards is "conjugate, evolve forwards, conjugate":

    Θ e^{−iHt} Θ⁻¹ = e^{+iHt}    when [H, Θ] = 0.

Without the conjugation, reversing the clock would need `H → −H`, and the spectrum would be unbounded below (Exercise 2.13).

**Example 2.11** (Running the film backwards). A packet starts at `x₀ = −1` with momentum `k₀ = 1.5` in the anharmonic well `V = x²/2 + 0.1x⁴`, on 800 grid points in a box of length 30. The program evolves it for `t = 3` with `aqm.evolve`, conjugates it, evolves for another `t = 3`, and conjugates again. For comparison it also evolves forward for `2t` without the conjugations:

@@OUT 2.11@@

Conjugation keeps `⟨x⟩` and reverses `⟨p⟩`, as the reversed film requires, and evolving the reversed state forward for the same time brings the packet home: `K U(t) K U(t)` is the identity to rounding. Evolving forward twice instead leaves an overlap of only 0.36 with the start. (The starting `⟨p⟩` is not exactly 1.5 because the grid momentum is a central difference; see Example 2.12.)

#### The Commutator Forces Antilinearity

On a grid, `X` is real and diagonal, and the central-difference momentum `P = −iD` is `−i` times a real antisymmetric matrix, hence imaginary. Conjugation leaves `X` and flips `P`, and `[X, P]`, which is `i` times a real matrix, becomes `[X, −P]` consistently only because `K` flips the `i` too. A way to remember it: a unitary operator changes coordinates in Hilbert space but cannot change the sign of `i`, which is a number, not a vector. Reversing time must, because `i` sits next to `∂_t` in the Schrödinger equation.

**Example 2.12** (Complex conjugation reverses momentum, not position). On 400 points in a box of length 20, the program checks that `P* = −P` and `X* = X`, then takes a Gaussian packet with `k₀ = 2` and compares `⟨p⟩` and `⟨[X, P]⟩` in `ψ` and in `Kψ`:

@@OUT 2.12@@

`⟨p⟩` reverses exactly, while `⟨[X, P]⟩` is the same in both states: the flips of `P` and of `i` cancel. The grid values are the closed forms `sin(k₀h)e^{−h²/4}/h` and `cos(k₀h)e^{−h²/4}` instead of `2` and `1` (the factor `e^{−h²/4}` is the overlap of the Gaussian with itself shifted by one step), lattice artefacts (the quantum mechanics book, §3.4.2) that time reversal respects exactly.

#### Exercises

**Exercise 2.13.** Suppose time reversal were unitary, `Θ_U`, and that it reversed time evolution: `Θ_U e^{−iHt} Θ_U⁻¹ = e^{+iHt}` for all `t`. Show that `Θ_U H Θ_U⁻¹ = −H`, and explain why this is unacceptable for a free particle.

<details><summary>Answer</summary>

Differentiate at `t = 0`: `Θ_U(−iH)Θ_U⁻¹ = iH`. A unitary operator passes `i` through unchanged, so `Θ_U H Θ_U⁻¹ = −H`. Then if `|E⟩` has energy `E`, `Θ_U|E⟩` has energy `−E`. For a free particle the spectrum is `E = p²/2m ≥ 0`, so this would require negative kinetic energies, which do not exist; a spectrum bounded below cannot be symmetric about zero. With an antiunitary `Θ`, `Θ(−iH)Θ⁻¹ = iΘHΘ⁻¹`, and the condition becomes `ΘHΘ⁻¹ = H`: energy is preserved, as in a film played backwards.

</details>

**Exercise 2.14.** Let `H` be a real spinless Hamiltonian and `ψ` a nondegenerate bound state. Show that `ψ` is real up to a constant phase. What goes wrong for a degenerate level, such as the free-particle states `e^{±ikx}`?

<details><summary>Answer</summary>

`[H, K] = 0` because `H` is real, so `Kψ = ψ*` is an eigenstate with the same energy. Nondegeneracy forces `ψ* = cψ`, and normalization gives `|c| = 1`, say `c = e^{−2iα}`. Then `e^{iα}ψ` equals its own conjugate, so it is real. For a degenerate level, `ψ*` can be a different state of the same energy: `K e^{ikx} = e^{−ikx}`, the time-reversed plane wave moving the other way. A real basis (`cos kx`, `sin kx`) still exists, but individual states need not be real.

</details>

**Exercise 2.15.** Show that `Θ = K` in the position basis acts in momentum space as `φ(p) → φ*(−p)`. Is `K` in the momentum basis the same operator?

<details><summary>Answer</summary>

`φ(p) = (2π)^{−1/2} ∫ e^{−ipx} ψ(x) dx`. Replacing `ψ` by `ψ*` gives `(2π)^{−1/2} ∫ e^{−ipx} ψ*(x) dx = [(2π)^{−1/2} ∫ e^{+ipx} ψ(x) dx]* = φ*(−p)`. The program checks it with the FFT of the packet of Example 2.3 to `10⁻¹⁴` relative. Conjugation in the momentum basis would give `φ*(p)`, a different operator: it keeps `p` and flips `x`. `K` depends on the basis, and time reversal is conjugation in the basis in which position is real.

</details>

### 2.3.2 Time Reversal with Spin

Orbital angular momentum `r × p` has one even and one odd factor, so it flips, `ΘLΘ⁻¹ = −L`, like a spinning top filmed backwards. Spin must flip too, or `J = L + S` would have no definite behaviour. Which `U` in `Θ = UK` flips all three components?

#### Angular Momentum Must Flip

In the `|j m⟩` basis with the Condon–Shortley convention, `J_x` and `J_z` are real matrices and `J_y` is imaginary (Section 2.1.2). Complex conjugation therefore flips `J_y` only:

    K (J_x, J_y, J_z) K = (J_x, −J_y, J_z).

Two of the three components still have the wrong sign. A rotation by `π` about the `y` axis repairs them: it reverses `J_x` and `J_z` and leaves `J_y` alone, as rotating a coordinate frame by half a turn about `y` does to the `x` and `z` axes. Combine the two:

    Θ = exp(−iπJ_y) K.

Then `ΘJΘ⁻¹ = −J`. This is Wigner's (1932) time-reversal operator, unique up to a phase; on wave functions its `K` is still conjugation in the position basis.

**Example 2.13** (Which components complex conjugation flips). For `j = 1` and `j = 3/2`, the program checks the three steps: `K` flips only `J_y`, the `π` rotation about `y` flips `J_x` and `J_z`, and `time_reverse_operator`, which computes `ΘAΘ⁻¹ = UA*U†`, flips all three:

@@OUT 2.13@@

The module's `time_reversal_unitary(j)` returns the matrix `U = exp(−iπJ_y)`, and for several spins the tensor product `⊗ exp(−iπJ_y)`:

```python
def time_reversal_unitary(*spins):
    return kron(*[rotation_operator(j, (0, 1, 0), np.pi) for j in spins])

def apply_antiunitary(u, psi):
    return np.asarray(u) @ np.conj(psi)
```

`apply_antiunitary` conjugates first, then multiplies by `U`; the other order gives `U*ψ*`, which differs unless `U` is real.

#### Θ for Spin One-Half

For spin ½, `J_y = σ_y/2`, and `exp(−iπσ_y/2) = cos(π/2) − iσ_y sin(π/2) = −iσ_y`. So

    Θ = −iσ_y K,    U = −iσ_y = [[0, −1], [1, 0]].

On the basis states, `Θ|↑⟩ = |↓⟩` and `Θ|↓⟩ = −|↑⟩`: a spin along `n` becomes a spin along `−n`.

**Example 2.14** (Θ for spin one-half). The program prints `U` and the matrix `UU*`, which is `Θ²` by Example 2.2, and applies `Θ` to a spin along `(θ, φ) = (0.7, 1.1)`:

@@OUT 2.14@@

The Bloch vector is reversed exactly, and the program checks that `Θ|n⟩` is `|−n⟩` up to a phase. The second printed matrix is the surprise: `Θ² = UU* = −1`. Time reversal applied twice to a spin ½ does not give back the state; it gives the state times `−1`.

#### Two Rewinds Are Not Enough

The sign generalizes. Because `J_y` is imaginary in the `|j m⟩` basis, `−iπJ_y` is a real matrix and so is `U = exp(−iπJ_y)`. Then

    Θ² = UKUK = UU* = U² = exp(−2πiJ_y) = (−1)^{2j},

the last step by Exercise 2.4: a rotation by `2π` about `y`. For integer `j`, `Θ² = +1`; for half-integer `j`, `Θ² = −1`. For several particles `Θ` is the tensor product of the single-particle operators, and `Θ²` is the product of the signs. The orbital factor contributes `K² = +1`. So for `N` electrons

    Θ² = (−1)^N.

The film analogy needs an amendment. For a spin ½, two rewinds give the original film times `−1`, invisible alone but not in a superposition with something that was not rewound. `Θ²` *is* a `2π` rotation, so four rewinds are needed, as the plate trick needs two full turns.

**Example 2.15** (Two rewinds are not enough). The program computes `UU*` for single spins `j = ½ … 2` and for products, and checks that `U` is real in each case:

@@OUT 2.15@@

What matters is the parity of the number of half-integer spins, not the dimension: two spins ½ live in four dimensions, like one spin 3/2, yet have the opposite `Θ²`.

#### Exercises

**Exercise 2.16.** Show that `Θ² = (−1)^{2j}` for `Θ = exp(−iπJ_y)K`.

<details><summary>Answer</summary>

With `U = exp(−iπJ_y)`, `Θ²ψ = U(Uψ*)* = UU*ψ`, so `Θ² = UU*`. `J_y = (J_+ − J_−)/2i` with real `J_±`, so `J_y` is purely imaginary in the `|j m⟩` basis, `−iπJ_y` is real, and `U* = U`. Then `Θ² = U² = exp(−2πiJ_y) = R_y(2π) = (−1)^{2j}` by Exercise 2.4. The program finds `Θ² = −1, +1, −1, +1` for `j = ½, 1, 3/2, 2`, and checks that `U` is real and that `UU* = R_y(2π)`.

</details>

**Exercise 2.17.** Show that `Θ σ Θ⁻¹ = −σ` for spin ½. What is the most general time-reversal-invariant Hamiltonian of a single spin ½?

<details><summary>Answer</summary>

`Θσ_kΘ⁻¹ = (−iσ_y) σ_k* (iσ_y) = σ_y σ_k* σ_y`. Now `σ_x* = σ_x`, `σ_y* = −σ_y`, `σ_z* = σ_z`. For `k = y`: `σ_y(−σ_y)σ_y = −σ_y`. For `k = x, z`: `σ_y` anticommutes with `σ_k`, so `σ_yσ_kσ_y = −σ_k`. Every component flips. A general Hamiltonian `H = a·1 + b·σ` is then invariant only if `b = −b`, so `H = a·1`. The program symmetrizes a random 2 × 2 Hermitian matrix with `random_time_reversal_invariant_hamiltonian` and finds off-diagonal elements and a diagonal difference below `10⁻¹⁵`: a multiple of the identity. A lone spin ½ has nothing T-invariant to split its two levels: only a magnetic field `b·σ`, which is T-odd, can do it.

</details>

**Exercise 2.18.** An electron has orbital and spin degrees of freedom, and its time reversal is `Θ = (1 ⊗ (−iσ_y))K`, with `K` conjugating in the basis of position and `S_z`. Show that `Θ² = −1`, and that for `N` electrons `Θ² = (−1)^N`, whatever their orbital states.

<details><summary>Answer</summary>

`Θ² = (1 ⊗ −iσ_y)(1 ⊗ −iσ_y)* = 1 ⊗ (−iσ_y)(−iσ_y) = 1 ⊗ (−1) = −1`, since `−iσ_y` is real. The orbital factor of `U` is the identity, which is real and squares to 1. For `N` electrons `U` is the tensor product of `N` copies, and `UU* = (−1)^N`. Example 2.15 checks the spin factors for `N = 1 … 4`.

</details>
