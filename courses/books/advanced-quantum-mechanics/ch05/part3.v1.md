
## 5.3 Berry's Phase

The phase `γ_n` of §5.1.1 looked like a bookkeeping detail. Carried around a closed loop, it becomes an observable that depends only on the loop's geometry. This sub chapter defines it, shows why it cannot be removed by a choice of phases, computes it in a way that is immune to that choice, and meets its classical twin, the rotation of a vector carried around a curved surface.

### 5.3.1 Connection, Curvature and Gauge

The language of this section is borrowed from electromagnetism, and the borrowing is exact: the Berry connection behaves like a vector potential, the Berry curvature like a magnetic field, and the Berry phase like a magnetic flux.

#### Closed Loops and Gauge Freedom

Carry the parameters around a closed loop `C`, `R(T) = R(0)`, slowly enough for the adiabatic theorem. Choose the instantaneous eigenstates **single-valued** along the loop, so that `|n(R(T))⟩` is the same vector as `|n(R(0))⟩`. Then the final state is the initial one times two phases (Berry 1984):

    ψ(T) = e^{iθ_n(T)} e^{iγ_n(C)} ψ(0),   γ_n(C) = ∮_C A_n·dR,   A_n(R) = i⟨n(R)|∇_R n(R)⟩.

The real vector field `A_n` is the **Berry connection**. It depends on the gauge. Replace `|n(R)⟩` by `e^{iχ(R)}|n(R)⟩` with any smooth real `χ`. Then `∇_R` produces an extra `i∇χ`, and

    A_n → A_n − ∇χ,   γ_n → γ_n − ∮_C ∇χ·dR = γ_n − [χ(R(T)) − χ(R(0))].

On an open path the last bracket is arbitrary, so the phase accumulated between two different points means nothing. On a closed loop, the new states must also be single-valued, so `e^{iχ}` returns to its starting value and `χ` can change only by `2πk` with an integer `k`. The Berry phase is therefore defined modulo `2π`, and `e^{iγ_n}` is gauge invariant: an observable. This is the same logic by which the vector potential of electromagnetism is unobservable while its loop integral, the enclosed flux, is not.

**Example 5.12** (Two gauges, one phase). For spin ½ on the cone `θ = π/3`, the program integrates `A_φ` around the loop in the gauge of Example 5.3 and in the gauge of Exercise 5.3, which differs by `χ = −φ`, using 2000 points and finite differences:

```text
--- Example 5.12: Two gauges, one phase
spin 1/2 around the cone theta = pi/3, closed loop integral of A_phi:
  north gauge (cos, e^(i phi) sin):    -1.57079633   (-pi(1 - cos theta) = -1.57079633)
  south gauge (e^(-i phi) cos, sin):   +4.71238898   (+pi(1 + cos theta) = +4.71238898)
  difference 6.28318531 = 2 pi; e^(i gamma) equal: True
```

The two answers, `−π/2` and `3π/2`, differ by exactly `2π`, and `e^{iγ}` is the same. The function `χ = −φ` winds once around the loop, which is why it can shift `γ` at all.

#### Curvature and the Monopole

By Stokes' theorem the loop integral equals a surface integral over any surface `S` bounded by `C`:

    γ_n(C) = ∫_S F_n·dS,   F_n = ∇_R × A_n.

The **Berry curvature** `F_n` is gauge invariant, since the curl of a gradient vanishes. For spin ½ in the field `R` (with `H ∝ R·σ`) and the gauge of Example 5.3, the only component is `F_θφ = ∂_θA_φ = −½ sin θ`, and `sin θ dθ dφ` is the element of solid angle. So the Berry flux through any patch of directions is `−½` times its solid angle; as a vector field in `R`-space,

    F = −R̂/(2|R|²)   for the aligned state,

the field of a magnetic **monopole** of strength `½` sitting at `R = 0`, the one point where the two levels are degenerate. For the cone, `γ = −Ω/2`. A spin-`j` state with projection `m` along the field sees `m` times the flux, `γ = −mΩ` (Exercise 5.14).

The total flux through a closed surface around the degeneracy is `−½ × 4π = −2π`. That cannot be produced by a single smooth single-valued connection, since Stokes' theorem would make the flux through a closed surface zero. This is why every gauge of Exercise 5.3 has a singular point, the "Dirac string" of the monopole. Degeneracies are the sources of Berry curvature, just as charges are the sources of the electric field.

**Example 5.13** (Berry flux through a cap and through the sphere). The program covers the sphere of field directions with a `90 × 180` grid in `(θ, φ)` and computes the Berry phase of every small four-state loop (plaquette) with the gauge-invariant product of §5.3.2:

```text
--- Example 5.13: Berry flux through a cap and through the sphere
spin 1/2 aligned state, 90 x 180 plaquettes, each a 4-state Bargmann loop:
  flux through the cap theta < pi/3:  -1.57067669   (-Omega/2 = -pi/2 = -1.57079633)
  flux through the whole sphere:      -6.28318531   (-2 pi = -6.28318531)
  largest single plaquette phase:     6.09e-04
  Bargmann phase of the boundary loop: -1.57067669   (N = 180 points on theta = pi/3)
```

The whole sphere carries `−2π` to ten digits, though every plaquette phase is below `10⁻³` and no wrapping by `2π` occurs: the monopole's flux is real. The cap carries `−π/2` up to `1.2 × 10⁻⁴`, and that small difference is not an error of the plaquettes. Their sum equals the phase of the boundary loop of 180 points exactly, because every interior link appears once in each direction and cancels: Stokes' theorem holds exactly on the lattice. The difference from `−π/2` is the polygon's shortfall from the circle, measured in §5.3.2.

#### Parallel Transport and Foucault's Pendulum

The classical twin of the Berry phase is **parallel transport**. Carry a tangent arrow over the surface of a sphere, never rotating it about the local vertical. Around a closed loop it comes back rotated by the solid angle the loop encloses: on the unit sphere the curvature is 1, and the holonomy angle equals the enclosed area (the Gauss–Bonnet theorem). A loop around the equator from a pole, down a meridian, a quarter of the way along the equator and back up encloses an octant, `Ω = π/2`, and an arrow carried around it turns by 90°.

The Foucault pendulum is this experiment done by the Earth. A long pendulum swings in a plane that is not twisted about the vertical by its suspension, and the Earth's rotation carries it around a circle of latitude `λ` once per sidereal day, slowly compared with the swing: an adiabatic transport. Its swing plane is parallel-transported around a circle of colatitude `θ = 90° − λ`.

**Example 5.14** (Parallel transport and the Foucault pendulum). The program carries a tangent vector around circles of colatitude `θ` by the minimal rotation from each point to the next (exact parallel transport along each geodesic segment), and compares the rotation with `Ω = 2π(1 − cos θ)`:

```text
--- Example 5.14: Parallel transport and the Foucault pendulum
tangent vector carried around a circle of colatitude theta by minimal rotations:
   latitude    N      rotation (deg)   Omega = 2 pi (1 - cos theta) (deg)   360 - rotation
    48.85   1000      88.923416          88.923803                   271.076584
    48.85   4000      88.923778          88.923803                   271.076222
    30.00   2000     179.999889         180.000000                   180.000111
  Foucault, Paris: plane turns 360 sin(lat) = 271.08 deg per sidereal day = 11.33 deg/hour
```

The arrow turns counterclockwise (seen from above) by `Ω`, converging as `1/N²` to `88.92°` at the latitude of Paris. A counterclockwise turn by `Ω` is the same orientation as a clockwise turn by `360° − Ω = 360° sin λ`, which is how Foucault's pendulum is described: in Paris its plane turns clockwise by `271°` per sidereal day, `11.3°` per hour. Spin ½ has the same geometry with a factor `−½`: a spinor carried around the cone returns with phase `−Ω/2`, as if it saw half the sphere's curvature. Berry's phase is the holonomy of parallel transport in the space of quantum states.

#### Exercises

**Exercise 5.12.** Show that a gauge transformation by a single-valued `e^{iχ(R)}` changes `γ_n(C)` by `2πk` with an integer `k`, the number of times `χ` winds around the loop. What is `k` for the transformation of Example 5.12?

<details><summary>Answer</summary>

`γ_n` changes by `−∮∇χ·dR = −Δχ`, the total change of `χ` around the loop. Single-valuedness of `e^{iχ}` requires `e^{iΔχ} = 1`, so `Δχ = 2πk`. In Example 5.12, `χ = −φ` changes by `−2π` around the loop, so `k = −1` and `γ` changes by `+2π`: from `−π/2` to `3π/2`. The integer counts the winding of `χ`, and is a property of the transformation, not of the physics.

</details>

**Exercise 5.13.** How fast does a Foucault pendulum turn at the North Pole, and at the equator? At what latitude does it turn by exactly half a circle per sidereal day (23.9345 h)?

<details><summary>Answer</summary>

At the pole (`θ = 0`, `Ω = 0`) the plane turns by `360°` per sidereal day relative to the ground, `15.041°` per hour: the plane stays fixed while the Earth turns beneath it. At the equator (`θ = 90°`, `Ω = 2π`) it does not turn at all. Half a circle needs `360° sin λ = 180°`, so `λ = 30°`, the last row of the table of Example 5.14.

</details>

### 5.3.2 The Discrete Berry Phase

A computer does not hold a smooth family of eigenstates; it holds a list of vectors, each with whatever phase the eigensolver happened to give it. This section shows how to compute a Berry phase from such a list without ever fixing a gauge.

#### The Bargmann Product

For states `ψ₁, …, ψ_N` around a loop, define

    γ_N = −arg ∏_{k=1}^{N} ⟨ψ_k|ψ_{k+1}⟩,   ψ_{N+1} ≡ ψ₁.

Each state appears exactly once as a ket and once as a bra, so multiplying `ψ_k` by any phase `e^{iχ_k}` multiplies the product by `e^{iχ_k}e^{−iχ_k} = 1`: the product, named after Bargmann, is exactly gauge invariant (Exercise 5.15). For closely spaced states, `⟨ψ_k|ψ_{k+1}⟩ ≈ 1 + ⟨ψ|∇ψ⟩·ΔR ≈ e^{−iA·ΔR}`, so `γ_N → ∮A·dR = γ` as the points fill in. The course implements it in three lines:

```python
s = np.asarray(states)
overlaps = np.einsum("ki,ki->k", s.conj(), np.roll(s, -1, axis=0))
return float(-np.angle(np.prod(overlaps / np.abs(overlaps))))
```

`np.roll` closes the loop, and dividing each overlap by its modulus keeps only the phases. `aqm.berry_phase_cone` applies it to `aqm.spin_coherent_state(j, θ, φ)` at `N` equally spaced azimuths. For spin ½ that state is `e^{−iφJ_z}e^{−iθJ_y}|↑⟩`, which is not even single-valued (it changes sign at `φ = 2π`), and it does not matter: the loop closes onto `ψ₁` itself, and the product never sees any phase convention.

**Example 5.15** (The Bargmann product around a cone). For spin ½ around the cone `θ = π/3`, where `γ = −Ω/2 = −π/2`:

```text
--- Example 5.15: The Bargmann product around a cone
spin 1/2 around the cone theta = pi/3 (solid angle Omega = pi):
     N    gamma_N        gamma_N + pi/2   error ratio
     8   -1.50783609    +6.296e-02
    16   -1.55550959    +1.529e-02       4.119
    32   -1.56700224    +3.794e-03       4.029
    64   -1.56984952    +9.468e-04       4.007
   128   -1.57055973    +2.366e-04       4.002
```

Each doubling of `N` divides the error by 4: the convergence is `O(1/N²)`, like the trapezoid rule. Eight states already give the phase to 4%.

#### The Geodesic Polygon

The `O(1/N²)` has a geometric meaning. For three spin-½ states the product `⟨ψ₁|ψ₂⟩⟨ψ₂|ψ₃⟩⟨ψ₃|ψ₁⟩` has phase `Ω₁₂₃/2`, where `Ω₁₂₃` is the solid angle of the geodesic triangle through the three Bloch vectors, a result found by Pancharatnam for light polarization decades before Berry. Gluing triangles, `γ_N` is exactly `−½` the solid angle of the **geodesic polygon** through the `N` points, for every `N`. The polygon cuts the corners of the circle, and the slivers it loses have a total area of order `1/N²`.

**Example 5.16** (The geodesic polygon). The program computes the polygon's solid angle as a fan of triangles from the north pole, each by the Van Oosterom–Strackee formula `tan(Ω/2) = a·(b × c)/(1 + a·b + b·c + c·a)`, and compares, together with one triangle of arbitrary directions:

```text
--- Example 5.16: The geodesic polygon
gamma_N against -1/2 the solid angle of the geodesic polygon through the N field directions:
     N    gamma_N         -Omega_polygon/2    difference
     3   -1.0004195168   -1.0004195168     +0.0e+00
     8   -1.5078360862   -1.5078360862     +4.4e-16
   128   -1.5705597320   -1.5705597320     -1.6e-15
  three arbitrary directions: gamma_3 = +1.6321944817, -Omega_triangle/2 = +1.6321944817
```

The agreement is to round-off at every `N`, including `N = 3`. The discrete Berry phase is not an approximation to a geometric quantity; it *is* one, for the polygon. The same geodesic polygon governed the parallel transport of Example 5.14.

#### Spin j and What Can Be Seen

A spin-`j` coherent state `|j, m = j⟩` along the field carries `j` times the spin-½ phase, `γ = −jΩ`. Whether a phase is observable depends on its value modulo `2π`, and on having a reference to compare with.

**Example 5.17** (Spin j: which phases can be seen). `aqm.berry_phase_cone(θ, 400, j)` for several spins and cones:

```text
--- Example 5.17: Spin j: which phases can be seen
Bargmann phase of |j, m = j> carried around a cone, N = 400; -j Omega reduced to (-pi, pi]
   j     theta     gamma_N       -j Omega      -j Omega (mod 2 pi)
  0.5    pi/3   -1.570772     -1.570796      -1.570796
  1.0    pi/3   -3.141544     -3.141593      -3.141593
  0.5    pi/2   -3.141593     -3.141593      -3.141593
  1.0    pi/2   +0.000000     -6.283185      +0.000000
  1.5    pi/3   +1.570869     -4.712389      +1.570796
```

Spin 1 on the cone `θ = π/3` gets `−π`, a sign flip. On the equator (`Ω = 2π`), spin ½ also gets `−π`, but spin 1 gets `−2π ≡ 0`, which no interference experiment can detect. The equator results are exact even at finite `N`: the polygon through points on a great circle is the great circle itself. The spin-½ sign on the equator is the spinor sign of the quantum mechanics book, §8.4.3, met geometrically; like that sign, it is seen only against a beam that was not carried around the loop, as in the neutron interferometer experiments described there.

#### Exercises

**Exercise 5.14.** Show that the spin-`j` coherent state carried around the cone of polar angle `θ` acquires `γ = −jΩ`. (Hint: make the state single-valued by a phase, and write `∂_φ` in terms of `J_z`.)

<details><summary>Answer</summary>

The state `e^{−iφJ_z}e^{−iθJ_y}|j, j⟩` is not single-valued for half-integer `j`, since `e^{−2πiJ_z} = (−1)^{2j}`. Multiply it by `e^{ijφ}`. Its component `m` then carries `e^{i(j−m)φ}`, an integer power, so the state is single-valued and smooth at the north pole (where only `m = j` survives, with phase `e^{0}`). Acting on this state, `∂_φ` gives `i(j − J_z)`, so `A_φ = i⟨∂_φ⟩ = i · i⟨j − J_z⟩ = ⟨J_z⟩ − j`. The rotated state has `⟨J_z⟩ = j cos θ`, hence `A_φ = −j(1 − cos θ)` and `γ = 2πA_φ = −2πj(1 − cos θ) = −jΩ`. The same calculation for `|j, m⟩` along the field gives `⟨J_z⟩ = m cos θ` and, after multiplying by `e^{imφ}`, `γ = −mΩ`.

</details>

**Exercise 5.15.** Prove that the Bargmann product is unchanged when every `ψ_k` is multiplied by its own phase `e^{iχ_k}`, check it numerically on the 64-point spin-½ loop at `θ = π/3`, and explain why the Berry connection itself cannot be computed this way.

<details><summary>Answer</summary>

`⟨e^{iχ_k}ψ_k|e^{iχ_{k+1}}ψ_{k+1}⟩ = e^{i(χ_{k+1} − χ_k)}⟨ψ_k|ψ_{k+1}⟩`. Around the closed product the exponents telescope to `χ_{N+1} − χ₁ = 0`, since `ψ_{N+1} ≡ ψ₁`. With 64 random phases (seed 5) the program finds `−1.56984952` before and after, the same to `10⁻¹²`. A single factor `⟨ψ_k|ψ_{k+1}⟩` is the connection between *neighbouring* states, and its phase changes by `χ_{k+1} − χ_k` under the transformation: it is gauge dependent. Only closed loops, or plaquettes, give observables.

</details>

**Exercise 5.16.** From the table of Example 5.15, predict the error of `γ_N` at `N = 256`, and estimate the constant `c` in `error ≈ c/N²`.

<details><summary>Answer</summary>

The ratio is 4.002 per doubling, so the error at 256 is about `2.366 × 10⁻⁴/4 = 5.92 × 10⁻⁵`. The program computes `5.914 × 10⁻⁵`. Then `c ≈ 256² × 5.914 × 10⁻⁵ = 3.876`. Knowing `c`, one Richardson step, `γ_{2N} + (γ_{2N} − γ_N)/3`, removes the leading error, exactly as for the trapezoid rule.

</details>
