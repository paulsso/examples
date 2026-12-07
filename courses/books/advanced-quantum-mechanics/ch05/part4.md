
## 5.4 Cyclic Phases, Fluxes and Bands

The geometric phase needs no adiabaticity, only a closed path of states; it explains the Aharonov–Bohm effect; and over a closed surface, such as a crystal's Brillouin zone, its total is a topological integer.

### 5.4.1 Cyclic Evolution Without Adiabaticity

Berry's derivation assumed slow motion. Aharonov and Anandan (1987) observed that the geometric phase belongs to any **cyclic** evolution, one that returns the state to itself up to a phase, `ψ(T) = e^{iϕ}ψ(0)`, at any speed.

#### The Aharonov–Anandan Phase

Subtract from the total phase `ϕ` the dynamical phase computed from the actual expectation value of the energy:

    β = ϕ + (1/ħ) ∫₀ᵀ ⟨ψ|H|ψ⟩ dt.

The remainder `β` depends only on the closed curve the state traces in the space of rays. For spin ½ that is the Bloch sphere, and `β` is `−½` the solid angle traced by the state's own Bloch vector; in the adiabatic limit it becomes Berry's `γ`.

A spin in a rotating field is an exactly solvable example. Let the field `ω₀n̂(t)` turn about `z` at the rate `ω` on the cone of polar angle `θ`, `H = (ω₀/2)n̂(t)·σ` (`ħ = 1`). In the frame rotating with the field, `ψ = e^{−iωtσ_z/2}ψ′`, the Hamiltonian is static,

    H′ = (ω₀n̂(0) − ωẑ)·σ/2,

as in Example 5.4, now about `z`. Its upper eigenvector, of energy `E′ = |ω₀n̂ − ωẑ|/2`, only gains the phase `e^{−iE′t}`, so `ψ(t)` is exactly cyclic: after `T = 2π/ω`, `e^{−iπσ_z} = −1` and `ψ(T) = −e^{−iE′T}ψ(0)`. Its Bloch vector lies along `ω₀n̂ − ωẑ`, at the polar angle `θ′` with

    cos θ′ = (ω₀ cos θ − ω)/|ω₀n̂ − ωẑ|,

and turns about `z` with the field, so `β = −π(1 − cos θ′)` exactly, for every `ω`. To first order in `ω/ω₀`, `cos θ′ ≈ cos θ − (ω/ω₀) sin²θ` and

    β ≈ −Ω/2 − π(ω/ω₀) sin²θ,

Berry's phase plus a correction linear in the rotation rate (Exercise 5.17).

**Example 5.18** (A field rotating on a cone). `aqm.rotating_field_phases(1, ω, π/3)` starts in the exactly cyclic state, integrates one period with exact midpoint steps, and returns the total phase `arg⟨ψ(0)|ψ(T)⟩`, the dynamical phase `−∫⟨H⟩dt` by the trapezoid rule, their difference and `cos θ′`:

```text
--- Example 5.18: A field rotating on a cone
omega0 = 1, cone theta = pi/3, one period T = 2 pi/omega of the exactly cyclic state
  omega   total arg<psi0|psi_T>  dynamical    geometric    -pi(1-cos theta')  geometric + pi/2
   0.10      -1.694550          -31.28620   -1.824279     -1.824279         -0.25348
   0.03      +0.487724         -104.68335   -1.643079     -1.643080         -0.07228
   0.01      -1.582635         -314.14737   -1.594532     -1.594535         -0.02374
  first-order prediction -pi omega sin^2 theta at omega = 0.01: -0.02356
```

The geometric phase agrees with `−π(1 − cos θ′)` to `3 × 10⁻⁶` at every rate, even at `ω = 0.1`, far from adiabatic, and its distance from Berry's `−π/2` shrinks in proportion to `ω`.

#### The Dynamical Phase Dominates

At `ω = 0.01` the dynamical phase is `−314` rad against a geometric `−1.59` rad, and the total, `−1.58` modulo `2π`, says nothing by itself. Since `⟨H⟩ ≈ ω₀/2` for a time `2π/ω`, the dynamical phase is about `−πω₀/ω`, larger than the geometric one by `2ω₀/ω` on this cone. Exactly, the Bloch vector makes the fixed angle `θ′ − θ` with the field, so the dynamical phase is `−(ω₀T/2)cos(θ′ − θ)`. One can subtract `−∫⟨H⟩dt`, which demands a very precise energy (Exercise 5.19), or compute the phase from the *states* alone by the Bargmann product along the trajectory, which the dynamical phase, a rephasing of each state, cannot enter.

**Example 5.19** (The dynamical phase dwarfs the geometric one). The program compares the integrated dynamical phase with its closed form, and for `ω = 0.01` applies `aqm.berry_phase_bargmann` to 2000 states sampled along the computed trajectory:

```text
--- Example 5.19: The dynamical phase dwarfs the geometric one
  omega   dynamical (integrated)   -(omega0 T/2) cos(theta'-theta)   |dynamical/geometric|
   0.10          -31.28620               -31.28620                    17.1
   0.03         -104.68335              -104.68335                    63.7
   0.01         -314.14737              -314.14737                   197.0
  omega = 0.01: Bargmann product of 2000 states along the trajectory: -1.594532 (-pi(1 - cos theta') = -1.594535)
```

The ratio approaches `2ω₀/ω`, and the trajectory's Bargmann product gives the Aharonov–Anandan phase without any energy. The exact result follows in two lines: the Bloch vector `s` is aligned with `b′ = ω₀n̂ − ωẑ`, so `ω₀n̂·s = |b′| + ω cos θ′` and `⟨H⟩ = E′ + (ω/2)cos θ′`. Over one period the dynamical phase is `−E′T − π cos θ′`, and subtracting it from the total `π − E′T` leaves `π(1 + cos θ′) ≡ −π(1 − cos θ′)`.

#### Gauge Noise

A third trap: the naive finite difference `A_k Δφ ≈ −Im⟨ψ_k|ψ_{k+1} − ψ_k⟩`, summed around the loop, converges to `γ` in a smooth gauge, but with eigensolver output, each vector carrying its own arbitrary phase, the differences `ψ_{k+1} − ψ_k` are not small and the sum is noise.

**Example 5.20** (Gauge noise from a naive connection). For 64 states on the spin-½ cone `θ = π/3`, once in the smooth gauge of `aqm.spin_half_along` and once as `numpy.linalg.eigh` eigenvectors multiplied by random phases (seeded):

```text
--- Example 5.20: Gauge noise from a naive connection
spin 1/2, cone theta = pi/3, N = 64 states; exact -pi/2 = -1.570796
  linearized sum, smooth gauge:            -1.568274
  linearized sum, eigensolver phases:      -2.271826
  Bargmann product, smooth gauge:          -1.569850
  Bargmann product, eigensolver phases:    -1.569850
```

With eigensolver phases the linearized sum is wrong by 0.7 rad; the Bargmann product is identical for both lists (Exercise 5.15). As in the quantum mechanics book, §7.4.3: never let an answer depend on a phase the solver chose.

#### Exercises

**Exercise 5.17.** Expand `cos θ′ = (ω₀ cos θ − ω)/|ω₀n̂ − ωẑ|` to first order in `ω/ω₀`, derive `β ≈ −Ω/2 − π(ω/ω₀) sin²θ`, and compare with the exact `β` at `ω = 0.1` and `0.01` (`ω₀ = 1`, `θ = π/3`).

<details><summary>Answer</summary>

`|ω₀n̂ − ωẑ| ≈ ω₀(1 − (ω/ω₀) cos θ)`, so `cos θ′ ≈ (cos θ − ω/ω₀)(1 + (ω/ω₀) cos θ) ≈ cos θ − (ω/ω₀) sin²θ`, and `β = −π(1 − cos θ′) ≈ −Ω/2 − π(ω/ω₀) sin²θ`. At `ω = 0.1` this gives `−1.806416` against the exact `−1.824279`; at `ω = 0.01`, `−1.594358` against `−1.594535`. The differences, `−1.79 × 10⁻²` and `−1.77 × 10⁻⁴`, fall a hundredfold for a tenfold `ω`: second order.

</details>

**Exercise 5.18.** What happens when the field rotates at `ω = ω₀ cos θ`? Find `θ′` and `β`, and say why the adiabatic picture is useless here.

<details><summary>Answer</summary>

The rotating-frame field `ω₀n̂ − ωẑ` then lies along `x`, so `θ′ = π/2` and `β = −π`: the cyclic state circles the equator. The program finds `cos θ′ = 2.2 × 10⁻¹⁶` and `β = −3.141593` for `ω₀ = 1`, `θ = π/3`, `ω = 0.5`. Berry's `−Ω/2 = −π/2` is useless here: the rotation is far from slow, the state does not follow the field, and only the phase of the state's own path means anything.

</details>

**Exercise 5.19.** Estimate `|dynamical/geometric|` for small `ω` on the cone `θ = π/3`. To extract `γ` to `0.01` rad by subtracting the dynamical phase, how precisely must `ω₀` be known at `ω = 0.01ω₀`?

<details><summary>Answer</summary>

The ratio is `(πω₀/ω)/(π/2) = 2ω₀/ω = 200` (the program finds 197.0). An error `δω₀` shifts the dynamical phase by `πδω₀/ω`; keeping that below `0.01` needs `δω₀/ω₀ < 0.01ω/(πω₀) = 3.2 × 10⁻⁵`. The slower the loop, the harder the subtraction, which is why experiments cancel the dynamical phase by spin echoes or symmetric interferometers.

</details>

### 5.4.2 The Aharonov–Bohm Effect

A charged particle moving where the magnetic field vanishes feels no force. Aharonov and Bohm (1959) showed that it can still feel the field, through its phase, if its path encloses a region of flux.

#### Potentials Where There Is No Field

Thread a long, thin solenoid through a region from which the charge is excluded. Outside the solenoid `B = 0`, but the vector potential cannot vanish everywhere outside, because `∮A·dl` around any loop enclosing the solenoid equals the flux `Φ` inside. In the Schrödinger equation the charge `q` enters through `p − qA`, and a solution in a field-free region is the field-free solution multiplied by `exp((iq/ħ)∫A·dl)`. Two paths passing on opposite sides of the solenoid therefore differ in phase by

    Δφ = (q/ħ)∮A·dl = qΦ/ħ.

Electron fringes shift with period `Φ₀ = h/e`, the **flux quantum**, in the enclosed flux, though the electrons never enter the field; Tonomura and co-workers confirmed it conclusively with a toroidal magnet sealed in a superconductor. Berry gave a second derivation: carry a small box containing the charge slowly around the flux line. Its eigenstates are `exp((iq/ħ)∫_{R}^{r}A·dl)χ_n(r − R)`, so the Berry connection is `(q/ħ)A(R)` and the Berry phase `qΦ/ħ`, for every level, box and path. The vector potential is a Berry connection.

**Example 5.21** (An Aharonov–Bohm phase in the laboratory). An electron encircles a ring of area 1 µm² threaded by `B = 1 mT`. The program evaluates `aqm.aharonov_bohm_phase(Φ)`, which returns `qΦ/ħ` in SI units with `q = e`, and the field period `h/(eA)`:

```text
--- Example 5.21: An Aharonov-Bohm phase in the laboratory
ring area 1 um^2, B = 1 mT: flux = 1.0e-15 Wb
  phase e Phi/hbar = 1.5193 rad = 2 pi x 0.24180
  flux quantum h/e = 4.135667697e-15 Wb; field period h/(eA) = 4.1357 mT
```

A millitesla through a square micrometre is a quarter of a flux quantum; one full fringe needs `4.1357 mT` (`h` and `e`, hence `h/e`, are exact in SI). Such fields are routine, and Aharonov–Bohm oscillations are seen in micrometre metal and semiconductor rings at low temperature.

#### Berry's Boxed Particle

Berry's argument runs on a computer. On a ring of `N` sites with hopping amplitude 1, a flux `Φ` gives each hop the **Peierls phase** `e^{2πif/N}`, `f = Φ/Φ₀`. A particle confined to a box of consecutive sites is in a field-free region: on an open segment the phases can be gauged away (Exercise 5.21). The box is moved one site at a time around the ring.

**Example 5.22** (Berry's boxed particle). A ring of 24 sites, a box of 6 sites, ground state of the box from `numpy.linalg.eigh` with a random phase attached to each eigenvector, and the Bargmann phase of the 24 positions:

```text
--- Example 5.22: Berry's boxed particle
ring of 24 sites; the particle is confined to a box of 6 sites, which is moved
one site at a time around the ring; gamma = -arg prod <u_s|u_s+1> (Bargmann)
     f     box ground energy   gamma          2 pi f (mod 2 pi)
   0.00     -1.80193774      -0.000000      +0.000000
   0.10     -1.80193774      +0.628319      +0.628319
   0.25     -1.80193774      +1.570796      +1.570796
   0.40     -1.80193774      +2.513274      +2.513274
```

The box energy is `−2cos(π/7)` whatever the flux: the particle feels nothing. Yet the round trip's Berry phase is `2πf = qΦ/ħ` to round-off.

#### Exercises

**Exercise 5.20.** In a superconducting ring the charge carriers are Cooper pairs of charge `2e`. What is the flux quantum, and what field period would a ring of area 1 µm² show?

<details><summary>Answer</summary>

The phase `2eΦ/ħ` has period `h/(2e) = 2.067833848 × 10⁻¹⁵ Wb` in `Φ`, half of `h/e`; for 1 µm² the field period is `2.0678 mT`. Observing `h/2e` in superconducting rings was early evidence that the carriers are pairs.

</details>

**Exercise 5.21.** Show that on an open chain of sites with hopping phases `e^{iφ_j}` on bond `j`, the phases can be removed by redefining the basis states `|j⟩ → e^{iχ_j}|j⟩`, but on a closed ring their sum is fixed up to a multiple of `2π`. Why does this explain both columns of Example 5.22?

<details><summary>Answer</summary>

The hop `j → j + 1`, `−e^{iφ_j}`, becomes `−e^{i(φ_j + χ_j − χ_{j+1})}`. On an open chain, choosing `χ_{j+1} = χ_j + φ_j` bond by bond removes every phase, so a box's spectrum is independent of them: the constant energy column. On a ring the choice must close on site 1, so the sum `Σφ_j` can change only by a multiple of `2π`: the sum, `2πf`, is the gauge-invariant enclosed flux, and the box's round trip measures it: the `γ` column.

</details>

### 5.4.3 Chern Numbers of Bands

The Berry flux through a closed surface is `2π` times an integer ([§5.3.1](05-geometric-phases.md#531-connection-curvature-and-gauge)). In a crystal the surface is the Brillouin zone, and the integer, a **Chern number**, is the Hall conductance of a filled band in units of `e²/h` (Thouless, Kohmoto, Nightingale and den Nijs 1982).

#### Berry Flux of a Band

In a two-dimensional crystal the states of a band are labelled by `k = (k_x, k_y)` in the Brillouin zone `[−π, π)²`, whose opposite edges are identified: a torus, a closed surface. The cell-periodic Bloch functions `|u(k)⟩` play the role of `|n(R)⟩`. The simplest model with a nonzero integer has two bands, `H(k) = d(k)·σ`, here with (Qi, Wu and Zhang 2006)

    d(k) = (sin k_x, sin k_y, m + cos k_x + cos k_y).

`aqm.chern_number_lattice` computes the integer by the method of Fukui, Hatsugai and Suzuki (2005): diagonalize on an `n × n` grid, and around each grid square (plaquette) form the product of normalized overlaps, the Bargmann product of four states:

```python
flux = np.angle(link(u, u_x) * link(u_x, u_xy) * link(u_xy, u_y) * link(u_y, u))
return float(flux.sum() / (2 * np.pi))
```

Every link appears in two neighbouring plaquettes, once in each direction, so the sum is a multiple of `2π` *exactly*, on any grid, and gauge invariant. The function uses the Fukui–Hatsugai–Suzuki sign, `C = (1/2π)Σ arg∏⟨u|u′⟩`, *minus* the Berry flux over `2π` in this chapter's convention `γ = −arg∏`. Conventions differ between texts; fix yours against a known case.

**Example 5.23** (Chern numbers of the two-band lattice model). For the lower band, on a `40 × 40` and a `10 × 10` grid:

```text
--- Example 5.23: Chern numbers of the two-band lattice model
d(k) = (sin kx, sin ky, m + cos kx + cos ky), lower band, plaquette products on n x n grids
     m      C (n = 40)    C (n = 10)
   -3.0    -0.000000000   +0.000000000
   -1.0    -1.000000000   -1.000000000
   +1.0    +1.000000000   +1.000000000
   +3.0    +0.000000000   -0.000000000
  upper band, m = +1: C = -1.000000000
```

The results are integers to nine digits on both grids: `+1` at `m = 1`, `−1` at `m = −1`, `0` at `|m| = 3`. The upper band carries the opposite integer, so the two bands together are trivial.

#### The Degree of a Map

Why these integers? The lower band is the state anti-aligned with `d̂(k) = d/|d|`, whose Berry curvature is `+½` the solid angle swept by `d̂` (Exercise 5.22). As `k` covers the torus, `d̂(k)` covers the sphere a whole number of times, counted with orientation: the **degree** of the map,

    deg = (1/4π) ∫ d̂·(∂_x d̂ × ∂_y d̂) d²k.

The lower band's flux is `½ · 4π · deg`, so `C = −deg`. A stretchy sheet wrapped around an orange can cover it once, twice, or on balance not at all, but never 1.3 times.

**Example 5.24** (The degree of the map k → d̂). The program evaluates the degree integral by a `400 × 400` midpoint rule, independently of any eigenvector:

```text
--- Example 5.24: The degree of the map k -> d-hat
deg = (1/4 pi) int d-hat.(d_x d-hat x d_y d-hat) d^2k, 400 x 400 midpoint rule
     m      degree       -degree    C (plaquettes)
   -3.0   +0.000000   +0.000000    +0
   -1.0   +1.000000   -1.000000    -1
   +1.0   -1.000000   +1.000000    +1
   +3.0   -0.000000   +0.000000    +0
```

`C = −deg` in every case. For `|m| > 2`, `d_z` never changes sign, so `d̂` stays in one hemisphere: degree 0.

#### The Gap Must Close

An integer cannot change continuously. As `m` varies, `C` can change only where the construction breaks down, where the two bands touch, `d(k) = 0`. That requires `sin k_x = sin k_y = 0`, so `k` is one of the four points `(0, 0)`, `(π, 0)`, `(0, π)`, `(π, π)`, and `m = −(cos k_x + cos k_y)` is `−2`, `0` or `2`.

**Example 5.25** (The gap must close). The minimum gap `2 min|d(k)|` on a `200 × 200` grid that contains those four points, and the Chern number, between the critical values:

```text
--- Example 5.25: The gap must close
     m      min gap 2|d|      C (n = 40)
   -2.5     1.000000       +0
   -1.5     1.000000       -1
   -0.5     1.000000       -1
   +0.5     1.000000       +1
   +1.5     1.000000       +1
   +2.5     1.000000       +0
```

Between the critical masses the gap is finite and the integer constant; the program also checks that the gap closes at `m = 0` and `±2`. This defines a **topological** invariant: no deformation that keeps the gap open, the adiabatic condition this chapter began with, can change it. At a sample edge where `C` changes, the gap must close in space, which produces conducting edge states.

#### Exercises

**Exercise 5.22.** Explain, using the curvature of the aligned and anti-aligned spin-½ states, why `C = −deg` for the lower band in the course's sign convention, and what the upper band's Chern number must be.

<details><summary>Answer</summary>

The aligned state has curvature `−½` the solid-angle form of `d̂` ([§5.3.1](05-geometric-phases.md#531-connection-curvature-and-gauge)); the anti-aligned lower band is the `m = −½` state, `γ = −mΩ`, with `+½`. Its flux over the zone is `2π deg`, and the course's `C`, minus the flux over `2π`, is `−deg`. The upper band has `C = +deg`, as Example 5.23 shows for `m = 1`.

</details>

**Exercise 5.23.** By how much does `C` jump at `m = 0`, and at `m = 2`? Relate the jumps to the number of points where the gap closes.

<details><summary>Answer</summary>

At `m = 0`, `d = 0` at `(π, 0)` and `(0, π)`; at `m = 2` at `(π, π)`; at `m = −2` at `(0, 0)`. Each closing point transfers one unit of flux between the bands, so `C` jumps by 2 at `m = 0` and by 1 at `m = ±2`. The program finds `C = −1, +1, +1, 0` at `m = −0.01, 0.01, 1.99, 2.01`.

</details>

**Exercise 5.24.** How coarse can the grid of `aqm.chern_number_lattice` be for `m = 1`? Try `n = 2, 3, 4, 6`, and explain the failure.

<details><summary>Answer</summary>

The program finds `C = 0` at `n = 2` and `+1` at `n = 3`, 4 and 6. The method gives an integer on any grid, but the right one only if no plaquette's flux is misread by `2π`. At `n = 2` the grid points are `k = −π` and `0`, and a step of `π` in either direction leads to the same neighbour. The plaquette at `(0, −π)` is then the plaquette at `(−π, −π)` traversed backwards, and so on, so the plaquette phases cancel in pairs and the total is zero whatever the band.

</details>

## Further reading

- M. V. Berry, *Quantal phase factors accompanying adiabatic changes*, Proceedings of the Royal Society of London A, 1984.
- M. Born and V. Fock, *Beweis des Adiabatensatzes*, Zeitschrift für Physik, 1928.
- C. Zener, *Non-adiabatic crossing of energy levels*, Proceedings of the Royal Society of London A, 1932.
- Y. Aharonov and D. Bohm, *Significance of electromagnetic potentials in the quantum theory*, Physical Review, 1959.
- Y. Aharonov and J. Anandan, *Phase change during a cyclic quantum evolution*, Physical Review Letters, 1987.
- D. J. Thouless, M. Kohmoto, M. P. Nightingale and M. den Nijs, *Quantized Hall conductance in a two-dimensional periodic potential*, Physical Review Letters, 1982.
- T. Fukui, Y. Hatsugai and H. Suzuki, *Chern numbers in discretized Brillouin zone: efficient method of computing (spin) Hall conductances*, Journal of the Physical Society of Japan, 2005.
- X.-L. Qi, Y.-S. Wu and S.-C. Zhang, *Topological quantization of the spin Hall effect in two-dimensional paramagnetic semiconductors*, Physical Review B, 2006.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- A. Shapere and F. Wilczek (eds.), *Geometric Phases in Physics*, World Scientific, 1989.
