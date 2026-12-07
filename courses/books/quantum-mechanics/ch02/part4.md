## 2.4 Probability Current and the Grid

Conservation of the total probability would still allow probability to vanish in one place and reappear far away. Quantum mechanics obeys a local law: probability flows like a fluid, with a *probability current*. Section 2.4.1 derives it; Section 2.4.2 asks what the grid does to the physics.

### 2.4.1 The Continuity Equation

Charge obeys the continuity equation `∂ρ_q/∂t + ∇·J = 0`: the charge in a region changes only by what flows through its boundary. The Schrödinger equation implies the same for probability.

#### Deriving the Current

Differentiate `ρ = ψ*ψ`: `∂ρ/∂t = ψ*∂ψ/∂t + ψ∂ψ*/∂t`. Take `∂ψ/∂t = (iħ/2m)ψ″ − (i/ħ)Vψ` from the Schrödinger equation and its conjugate `∂ψ*/∂t = −(iħ/2m)ψ*″ + (i/ħ)Vψ*`, valid for real `V`. Substituting,

    ∂ρ/∂t = (iħ/2m)(ψ*ψ″ − ψψ*″) − (i/ħ)V|ψ|² + (i/ħ)V|ψ|².

The potential terms cancel. The bracket is a total derivative, `∂_x(ψ*ψ′ − ψψ*′)`, since the cross terms `ψ*′ψ′` cancel, and `ψ*ψ′ − ψψ*′ = 2i Im(ψ*ψ′)`. Hence

    ∂ρ/∂t + ∂j/∂x = 0,     j = (ħ/m) Im(ψ* ∂ψ/∂x).

In one dimension `j` is a probability per unit time, the net rate of crossing `x` from left to right. The module computes it with `probability_current`:

```python
def probability_current(psi, dx, mass=1.0, hbar=1.0, spectral=True):
    psi = np.asarray(psi, dtype=complex)
    if spectral:
        k = 2 * np.pi * np.fft.fftfreq(len(psi), dx)
        dpsi = np.fft.ifft(1j * k * np.fft.fft(psi))
    else:
        dpsi = np.gradient(psi, dx)
    return hbar / mass * np.imag(np.conj(psi) * dpsi)
```

For a plane wave `A e^{ikx}`, `ψ*ψ′ = ik|A|²` and `j = (ħk/m)|A|²`: density times velocity, like cars per kilometre times speed on a road. For `ψ = A e^{ikx} + B e^{−ikx}` the cross terms drop out of `Im` (Exercise 2.23), leaving `j = (ħk/m)(|A|² − |B|²)`: right-moving flux minus left-moving flux, constant in `x` although the density has fringes. Chapter 6 defines reflection and transmission coefficients with this formula.

**Example 2.21** (Currents of plane waves). On the periodic grid, with a wave number that fits the box exactly, the program computes the current of four (unnormalized) states:

@@2.21@@

The current of `e^{ikx}` is `k` everywhere; halving the amplitude quarters it. The standing wave `cos(kx)`, equal parts left and right movers, carries nothing although its density swings between 0 and 1. The mixture with `B = ½` carries `(1 − ¼)k` uniformly: a steady flux through a pattern of fringes, like a river through standing ripples.

#### Local Conservation

Integrate the continuity equation over `[a, b]`:

    d/dt ∫_a^b ρ dx = j(a) − j(b).

Over the whole line `j` vanishes at `±∞` for a normalizable state, so `d/dt ∫ρ dx = 0`: a normalized state stays normalized, guaranteed by the equation as long as `V` is real. (A complex potential `V − iΓ/2` makes probability leak away at the rate `Γ/ħ`; it is used on purpose to model decay or absorption.) In the language of Chapter 7, `e^{−iHt/ħ}` is *unitary* because `H` is Hermitian, and continuity is the point-by-point form of that unitarity.

**Example 2.22** (Probability is conserved locally). For the standard packet at `t = 3`, the program computes `∂j/∂x` spectrally and `∂ρ/∂t` from the FFT solution at `t ± dt` by a central difference:

@@2.22@@

The residual is `6.4 × 10⁻⁹` of the size of `∂ρ/∂t` with `dt = 10⁻⁴`, and four times larger with twice the step. The factor four identifies it as the `O(dt²)` error of the time difference; the continuity equation itself holds exactly, and the integral of `∂ρ/∂t` vanishes to round-off.

#### Current as Density Times Velocity

Integrating over all `x`,

    ∫ j dx = ⟨p⟩/m,

by one integration by parts (Exercise 2.22): the total flow of probability is the mean velocity. And with `ψ = √ρ e^{iS/ħ}`, `ψ*ψ′ = √ρ(√ρ)′ + iρS′/ħ`, so

    j = ρ (1/m) ∂S/∂x = ρ v.

The current is the density times the velocity field read off the phase. This hydrodynamic picture is due to Madelung (1927): probability behaves like a compressible fluid whose velocity is the phase gradient. It is exact for the continuity equation, though the force driving the quantum fluid has an extra "quantum pressure" with no classical counterpart. For the spreading Gaussian, the velocity field of Section 2.3.2 predicts `j` everywhere.

**Example 2.23** (Current equals density times velocity). At `t = 3` the program compares the spectral current with `ρv`, `v = k₀ + (x − k₀t)t/(4σ₀⁴ + t²)`, and its integral with `⟨p⟩/m` from the derivative formula of Section 2.1.2:

@@2.23@@

The integral of `j` is `ħk₀/m = 2` to ten digits, and `j = ρv` holds at every grid point to round-off. The real packet carries no current at `t = 0`, because `ψ*ψ′` is then real. Example 2.20 showed what follows: a chirp develops, and with it a current odd in `x`, outward on both sides, with zero total. A real wave function means no flow *now*, not no flow ever.

#### Exercises

**Exercise 2.22.** Show that `∫ j dx = ⟨p⟩/m` for any normalizable `ψ`, and that `j ≡ 0` for any real `ψ`.

<details><summary>Answer</summary>

`⟨p⟩ = −iħ∫ψ*ψ′ dx`. The real part of `ψ*ψ′` is `½∂_x|ψ|²`, which integrates to zero for a normalizable state, so `⟨p⟩ = −iħ · i∫Im(ψ*ψ′) dx = ħ∫Im(ψ*ψ′) dx = m∫j dx`. For real `ψ`, `ψ*ψ′` is real and `j = 0` at every point.

</details>

**Exercise 2.23.** Derive `j = (ħk/m)(|A|² − |B|²)` for `ψ = A e^{ikx} + B e^{−ikx}`, and check the last row of Example 2.21.

<details><summary>Answer</summary>

`ψ*ψ′ = ik(|A|² − |B|²) + ik(B*A e^{2ikx} − A*B e^{−2ikx})`. The second bracket is `z* − z` with `z = A*Be^{−2ikx}`, pure imaginary, so times `ik` it is real and drops out of `Im`. Hence `j = (ħk/m)(|A|² − |B|²)`; with `A = 1`, `B = ½`, `k = 2.0106193`, `j = 0.75k = 1.5079645`.

</details>

**Exercise 2.24.** In three dimensions `j = (ħ/m) Im(ψ*∇ψ)`. What are its SI units? Interpret `∮ j · dA` over a closed surface.

<details><summary>Answer</summary>

`ψ` has units `m^{−3/2}`, so `j` has `(m²/s) m⁻⁴ = m⁻² s⁻¹`: probability per unit area per unit time. The surface integral is the probability per unit time that the particle leaves the enclosed volume, equal by continuity to the rate of decrease of the probability inside.

</details>

### 2.4.2 Exact and Naive Propagation

Every calculation in this chapter ran on a grid. The FFT method of Sub chapter 2.3 is exact for the problem it actually solves, a particle on a ring. The finite-difference Hamiltonian of the module's core, which later chapters use for bound states, solves the problem of a particle on a lattice, and its waves run slow.

#### The FFT Diagonalizes the Free Hamiltonian

On a periodic grid of `N` points the discrete plane waves `e^{ik_m x_j}`, `k_m = 2πm/L`, form an orthogonal basis, and the fast Fourier transform of Cooley and Tukey (1965) computes the coefficients in `O(N log N)` operations. Each discrete plane wave is an exact eigenvector of the spectral kinetic energy, so the FFT diagonalizes the free Hamiltonian, and the phase factor `e^{−iħk_m²t/(2m)}` is the exact evolution of the grid problem, for any `t`, with no time step. It is the kinetic half of the split-operator scheme of the computational-physics book, §12.3.1, which adds a potential by alternating this step with a multiplication in position space.

Exact for the grid is not exact for the continuum. The grid is periodic: what leaves at `x = 100` re-enters at `x = −100`. And it is band-limited: wave numbers beyond the Nyquist limit `π/dx` cannot be represented. While the packet stays well inside the box and its momenta well below `π/dx`, both differences are invisible, which is the regime of every example so far.

**Example 2.24** (Exact on a ring: the FFT and wrap-around). The program checks that a plane wave is an eigenvector of the FFT kinetic energy, then propagates the standard packet to `t = 40`, when its front has passed the box edge:

@@2.24@@

The FFT says `⟨x⟩ = 48` and `Δx = 62`, badly wrong for a particle on a line: 16% of the packet has wrapped round to the far left. Yet there is no numerical error. Summing the closed form over copies shifted by multiples of `L`, the wave function on a ring of circumference 200, reproduces the FFT result to `10⁻¹²`. The method answered its question exactly; we asked the wrong question. The remedy is a box chosen from `σ(t)` before the run.

#### Central Differences Undercount the Flux

The central difference `(ψ_{j+1} − ψ_{j−1})/(2dx)`, which `np.gradient` uses, acts on `e^{ikx}` as multiplication by `i sin(k dx)/dx` instead of `ik`, a relative error `(k dx)²/6` for small `k dx`. A current built with it weights each Fourier component with `sin(k dx)/dx` instead of `k`. For the Gaussian momentum distribution, centred at `k₀` with spread `Δk = 1/(2σ₀)`,

    ⟨sin(k dx)⟩ = Im ⟨e^{ik dx}⟩ = sin(k₀dx) e^{−dx²Δk²/2} = sin(k₀dx) e^{−dx²/(8σ₀²)},

since the average of `e^{ik dx}` over a normal distribution is its characteristic function.

**Example 2.25** (Central differences undercount the flux). At `t = 3` the program integrates the current computed both ways:

@@2.25@@

The spectral current gives exactly `⟨p⟩/m = 2`. The central-difference flux is 0.19% low, and `⟨sin(k dx)⟩/dx` accounts for the shortfall to all ten digits. Nothing here is noise: the finite-difference derivative is a different operator, with a known effect on every wave number.

#### The Lattice Dispersion of the Finite-Difference Hamiltonian

The module's `fd_hamiltonian` replaces `−(ħ²/2m)∂²/∂x²` by the three-point second difference, with Dirichlet walls:

```python
def fd_hamiltonian(potential, h, mass=1.0, hbar=1.0):
    v = np.asarray(potential, dtype=float)
    n = v.size
    t = hbar**2 / (2 * mass * h**2)
    return np.diag(v + 2 * t) - t * np.eye(n, k=1) - t * np.eye(n, k=-1)
```

On a lattice plane wave `e^{ikjh}` with `V = 0`, row `j` gives `t(2 − e^{ikh} − e^{−ikh})`, so the lattice energy is

    E(k) = ħ²(1 − cos kh)/(mh²),

which matches `ħ²k²/(2m)` for `kh ≪ 1` and falls below it as `kh` grows. A packet moves at the group velocity `dE/(ħ dk)`, on the lattice

    v(k) = ħ sin(kh)/(mh),

too slow by `sin(kh)/(kh) ≈ 1 − (kh)²/6`. Averaging over the packet brings in the factor `e^{−h²/(8σ₀²)}` of Example 2.25, so the centre should move as `⟨x⟩(t) = t sin(k₀h)/h · e^{−h²/(8σ₀²)}`. It is the lattice error that also puts the box level of Example 2.12 below `π²/2` (the computational-physics book, §11.2.1).

**Example 2.26** (The naive grid runs slow). The standard packet is evolved to `t = 5` with `evolve` on the finite-difference Hamiltonian of the box `[−30, 30]`, for three grid spacings:

@@2.26@@

At `h = 0.1` the packet arrives at 9.921057 instead of 10: 0.8% slow, exactly as the lattice group velocity predicts, `(k₀h)²/6 = 0.67%` from the plane-wave factor plus `h²/8 = 0.125%` from the width. Halving `h` cuts the lag by four, the mark of a second-order method. The evolution is still exactly unitary, because the matrix is Hermitian. The scheme is correct; its dispersion relation is that of a lattice. The error grows like `(kh)²`, so fast packets need fine grids; that is why free propagation uses the FFT, and why later chapters check every `fd_hamiltonian` level against a closed form.

#### Exercises

**Exercise 2.25.** Derive the lattice group velocity `ħ sin(kh)/(mh)` from `fd_hamiltonian`'s plane-wave eigenvalues. What grid spacing keeps the speed of a `k₀ = 2`, `σ₀ = 1` packet within 0.1% of `ħk₀/m`?

<details><summary>Answer</summary>

`E(k) = ħ²(1 − cos kh)/(mh²)` gives `dE/(ħ dk) = ħ sin(kh)/(mh)`. For a plane wave `(kh)²/6 < 10⁻³` needs `h < √(6 × 10⁻³)/k₀ = 0.0387`. The packet also loses `e^{−h²/(8σ₀²)}`, so `(k₀²/6 + 1/(8σ₀²))h² < 10⁻³`, and `h < 0.0355`; solving `sin(k₀h)/(k₀h) · e^{−h²/8} = 0.999` exactly gives the same 0.0355.

</details>

**Exercise 2.26.** The standard grid has `dx = 200/4096`. What is the largest wave number it represents? What happens to a `gaussian_packet` built on it with `k₀ = 70`?

<details><summary>Answer</summary>

The Nyquist limit is `π/dx = 64.3398`. On the grid, `k = 70` is indistinguishable from `70 − 2π/dx = −58.68`, so the sampled packet has mean momentum `−58.68` and moves *left*. This is aliasing, the effect that makes wagon wheels turn backward in films. The remedy is a grid with `π/dx` many `Δk` above `k₀`.

</details>

**Exercise 2.27.** The finite-difference evolution of Example 2.26 conserves the norm to `10⁻¹²` but puts the packet in the wrong place. Why is there no conflict? Name another quantity it conserves exactly.

<details><summary>Answer</summary>

Unitarity follows from the Hermiticity of the matrix, whatever its entries; accuracy depends on how well the matrix approximates the continuum operator. The finite-difference `H` is Hermitian with the lattice dispersion: an exact, unitary evolution of the wrong system. It also conserves its own energy `⟨ψ|H|ψ⟩` and the probability of each of its eigenstates, as in Exercise 2.14.

</details>

## Further reading

- M. Born, *Zur Quantenmechanik der Stoßvorgänge*, Zeitschrift für Physik, 1926.
- E. Schrödinger, *Quantisierung als Eigenwertproblem (Erste Mitteilung)*, Annalen der Physik, 1926.
- E. Schrödinger, *Der stetige Übergang von der Mikro- zur Makromechanik*, Die Naturwissenschaften, 1926.
- E. H. Kennard, *Zur Quantenmechanik einfacher Bewegungstypen*, Zeitschrift für Physik, 1927.
- E. Madelung, *Quantentheorie in hydrodynamischer Form*, Zeitschrift für Physik, 1927.
- M. Arndt, O. Nairz, J. Vos-Andreae, C. Keller, G. van der Zouw and A. Zeilinger, *Wave–particle duality of C60 molecules*, Nature, 1999.
- J. W. Cooley and J. W. Tukey, *An algorithm for the machine calculation of complex Fourier series*, Mathematics of Computation, 1965.
- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press, 2018.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Vol. 1, Wiley, 1977.
- R. Shankar, *Principles of Quantum Mechanics*, 2nd ed., Springer, 1994.
