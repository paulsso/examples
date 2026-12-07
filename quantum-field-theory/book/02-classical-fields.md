# Chapter 2 — Classical Field Theory and Noether's Theorem

[Chapter 1](01-why-fields.md) argued that a relativistic quantum theory with a fixed number of
particles cannot be made causal, and that the way out is to promote the
wave function's argument, the position `x`, from an operator to a label. The
basic object is then a *field*, `φ(x)`, one dynamical variable at every
point of space, and particles appear later as its quanta. Before any of that
can be quantized we need the classical theory: how a field moves, what its
energy and momentum are, and which quantities it conserves. That is the
subject of this chapter, and it is entirely classical. No `ħ` appears in it.

The chapter has one concrete model and one general theorem. The model is the
chain of masses and springs that the course module diagonalizes. As the
spacing `a` shrinks, the chain becomes the Klein–Gordon
field, and its lattice dispersion relation `ω² = m² + (2/a)² sin²(ka/2)`
approaches `ω² = k² + m²` with an error proportional to `a²`. The theorem
is Noether's: every continuous symmetry of the action gives a conserved
current. Translations in space and time give energy and momentum, collected
into the energy–momentum tensor `T^{μν}`. Phase rotations of a complex field
give a conserved charge, and that charge turns out to be the "probability
density" of the one-particle Klein–Gordon equation, which was never a
probability. The theorem then meets the computer. A leapfrog integrator that
respects the phase symmetry exactly conserves the charge to the last digit,
while the energy, whose symmetry the time step breaks, only wobbles. Finally
the theorem meets its limit. For the Maxwell field the energy–momentum
tensor that Noether's recipe produces is not symmetric, not gauge
invariant, and gives the wrong energy density. It has to be repaired by
Belinfante's improvement.

After this chapter you can derive the field equation of a scalar
field from its Lagrangian density, read the dispersion relation and cutoff
off the lattice, derive the Noether current of any continuous symmetry,
compute `T^{μν}` and the U(1) charge of a given field, explain why a
symplectic integrator conserves one Noether charge exactly and the other
only approximately, and say when the canonical energy–momentum tensor must
be improved. [Chapter 3](03-canonical-quantization.md) quantizes exactly the oscillators built here, and the
two signs of charge become particles and antiparticles there. Natural units `ħ = c = 1`
and the metric `(+, −, −, −)` are used throughout. The
chapter's notebook, `notebooks/ch02-classical-fields.ipynb`, draws the
figures described in words below, and the program `book/examples/ch02.py`
prints and checks every number quoted.

## 2.1 Lagrangian Densities and the Field Equations

A mechanical system with coordinates `q_i(t)` is specified by a Lagrangian
`L(q, q̇)`, and its equations of motion follow from requiring the action
`∫L dt` to be stationary. A field theory is the same construction with
infinitely many coordinates, one per point of space. This sub chapter makes
the step from `q_i(t)` to `φ(t, x)`, derives the field equation, and finds
the energy of the simplest field, the Klein–Gordon field.

### 2.1.1 From Particles to Fields

The index `i` of `q_i` becomes the continuous label `x` of `φ(t, x)`. Every
other step follows from requiring that the action be a relativistic
invariant built from local quantities.

#### Degrees of Freedom at Every Point

Return to the mattress of springs of
[§1.4.3](01-why-fields.md#143-localization-and-the-way-out): a grid of
small masses, each joined to its neighbours by springs and free to move up
and down. The height of the mass at grid point `j` is a coordinate `q_j(t)`.
On a fine grid we stop numbering the masses and describe the surface by a
smooth height `φ(t, x)`, where `x` says *which* mass, not *where* it is. In
`φ(t, x)` the position `x` is a label, as `j` was, and the dynamical
variable is the value `φ`. In single-particle quantum mechanics
`x` is the particle's coordinate and an operator. In field theory it is a
parameter, on the same footing as `t`, which is exactly what relativity
asks for.

The Lagrangian of the grid is a sum over masses, of kinetic energy minus
potential energy. In the continuum the sum becomes an integral,

    L(t) = ∫ d³x ℒ(φ, ∂_μφ),     S = ∫ dt L = ∫ d⁴x ℒ,

where `ℒ` is the *Lagrangian density*, a Lagrangian per unit volume. We
make two demands on it.

- **Locality.** `ℒ` at the point `x` depends only on `φ` and its first
  derivatives at the same point. A spring joins neighbours, never distant
  masses, and in the continuum "neighbours" means "derivatives". Locality is
  what lets the information in the field travel at a finite speed.
- **Lorentz invariance.** `ℒ` is a scalar: it has the same value at the
  same event in every inertial frame. The volume element `d⁴x` is invariant
  (a Lorentz transformation has unit determinant), so the action is then
  the same number in every frame, and so are the equations it produces.

With one real scalar field and at most two derivatives, these demands leave
little choice. The derivatives must combine into the invariant
`∂_μφ∂^μφ = φ̇² − (∇φ)²`, and the rest is a potential `V(φ)`:

    ℒ = ½ ∂_μφ ∂^μφ − V(φ),     V = ½m²φ²  (free field).

The factor ½ makes the kinetic term `½φ̇²`, like `½mv²` for a unit mass,
and the metric makes `(∇φ)²` enter as potential energy, the energy of
stretched springs.

**Example 2.1** (The Lagrangian density is a Lorentz scalar). Take the plane
wave `φ = A cos(k·x)` with `A = 0.5` and `k^μ = (√5, 2, 0, 0)`, so that
`k·k = 5 − 4 = 1 = m²`. Then `∂_μφ = −A sin(k·x) k_μ` and

    ℒ = ½A² sin²(k·x) k·k − ½m²A² cos²(k·x) = ½A²m² (sin²(k·x) − cos²(k·x)).

The program evaluates `ℒ` from the components at the event
`x = (0.3, 1.1, −0.4, 0.2)`, then boosts both the wave vector and the event
with `qft.boost_matrix(0.5)` (rapidity `0.5` along `x`, as in
[§1.2.2](01-why-fields.md#122-boosts-and-rapidity)), and evaluates it
again from the new components:

```text
--- Example 2.1: The Lagrangian density is a Lorentz scalar
frame S : k = (2.236068, 2.000000),  k.x = -1.529180,  L = +0.12456726
frame S': k = (3.563639, 3.420456),  k.x = -1.529180,  L = +0.12456726
k.k in both frames: 1.000000000000, 1.000000000000
```

In the boosted frame the wave has a higher frequency and a shorter
wavelength, a Doppler shift. Its phase `k·x` and its mass `k·k` are
unchanged, and so is `ℒ`, to all printed digits. A Lagrangian built from
`φ̇²` alone, or from `(∇φ)²` alone, would fail this test.

#### The Action Principle and the Euler–Lagrange Equation

The field equation follows from Hamilton's principle, exactly as in
particle mechanics. Vary the field, `φ → φ + δφ`, with a variation that
vanishes on the boundary of the space-time region (at the initial and
final times, and at spatial infinity). To first order,

    δS = ∫ d⁴x [ (∂ℒ/∂φ) δφ + (∂ℒ/∂(∂_μφ)) ∂_μ(δφ) ].

The second term has a derivative acting on `δφ`. Integrate it by parts,

    (∂ℒ/∂(∂_μφ)) ∂_μ(δφ) = ∂_μ[ (∂ℒ/∂(∂_μφ)) δφ ] − ∂_μ(∂ℒ/∂(∂_μφ)) δφ.

The total divergence integrates to a surface term, and the surface term
vanishes because `δφ` does. What is left is

    δS = ∫ d⁴x [ ∂ℒ/∂φ − ∂_μ( ∂ℒ/∂(∂_μφ) ) ] δφ.

`δS` must vanish for *every* `δφ`, and that is only possible if the bracket
vanishes at every point. This is the Euler–Lagrange equation of the field,

    ∂_μ ( ∂ℒ/∂(∂_μφ) ) − ∂ℒ/∂φ = 0.

Compare it with the particle version `d/dt(∂L/∂q̇) − ∂L/∂q = 0`. The time
derivative has become the four-divergence `∂_μ`, because the field depends
on all four coordinates and none of them is special. In the mattress
picture, the Euler–Lagrange equation is Newton's law for each mass, with
the force from the neighbours written as a derivative.

For the free field `ℒ = ½∂_νφ∂^νφ − ½m²φ²`, the derivative with respect to
`∂_μφ` is a little subtle, because `∂_νφ` appears twice: write
`∂_νφ∂^νφ = g^{νρ}∂_νφ∂_ρφ`. Then

    ∂ℒ/∂(∂_μφ) = ½ g^{νρ}(δ^μ_ν ∂_ρφ + ∂_νφ δ^μ_ρ) = ∂^μφ,     ∂ℒ/∂φ = −m²φ,

and the Euler–Lagrange equation is

    ∂_μ∂^μφ + m²φ = 0,   i.e.   (∂_t² − ∇² + m²) φ = 0,

the Klein–Gordon equation. The advanced quantum mechanics book, §12.1.1,
reached the same equation by quantizing `E² = p² + m²` for one particle.
Here it is the equation of motion of a classical field, and the question
"what is the probability density?" does not even arise.

**Example 2.2** (The first variation vanishes on solutions). "The action is
stationary" can be tested directly. Work in one space dimension on the
square `0 ≤ t ≤ 2`, `0 ≤ x ≤ 2`, take the bump

    η(t, x) = sin²(πt/2) sin²(πx/2),

which vanishes, with its first derivatives, on the boundary, and compute
the first-order change of `S = ∫dt dx [½φ_t² − ½φ_x² − ½m²φ²]` under
`φ → φ + εη`:

    δS/ε = ∫ dt dx [ φ_t η_t − φ_x η_x − m² φ η ].

For `φ = cos(ωt − kx)` with `ω² = k² + M²`, integration by parts turns this
into `−∫η(□ + m²)φ = (M² − m²)∫ηφ`, since `□φ = −M²φ`. The program uses
`m = 1`, `k = 1.5`, and evaluates both forms by an 80 × 80 Gauss–Legendre
rule:

```text
--- Example 2.2: The first variation vanishes on solutions
phi = cos(omega t - k x), k = 1.5, omega = sqrt(k^2 + M^2); Lagrangian mass m = 1
    M     dS (gradient form)     (M^2 - m^2) * int eta phi
  1.0     -0.0000000000          +0.0000000000
  1.2     +0.2701543819          +0.2701543819
```

When the wave's mass `M` matches the Lagrangian's `m`, the wave solves the
field equation and the first variation is zero to quadrature accuracy: the
action sits at a stationary point. When `M = 1.2`, the wave is a perfectly
good function but not a solution, and pushing it in the direction `η`
changes the action at first order. The two columns agree, which is the
integration by parts at work.

#### Exercises

**Exercise 2.1.** Derive the field equation for
`ℒ = ½∂_μφ∂^μφ − ½m²φ² − (g/3!)φ³`. What is the equation for small
oscillations about `φ = 0`?

<details><summary>Answer</summary>

`∂ℒ/∂(∂_μφ) = ∂^μφ` and `∂ℒ/∂φ = −m²φ − (g/2)φ²`, so
`(□ + m²)φ + (g/2)φ² = 0`. For small `φ` the quadratic term is negligible
and the free Klein–Gordon equation returns. The interaction only matters
when the amplitude is large enough that `gφ/2` competes with `m²`.

</details>

**Exercise 2.2.** Show that adding a total divergence `∂_μK^μ(φ)` to `ℒ`
leaves the Euler–Lagrange equation unchanged. Why is this the field
version of the familiar statement that `L` and `L + dF/dt` give the same
mechanics?

<details><summary>Answer</summary>

`∫d⁴x ∂_μK^μ` is a surface integral by Gauss's theorem, and for a variation
that vanishes on the surface it does not change: `δ∫∂_μK^μ = ∮δK^μ dΣ_μ = 0`.
So `δS` and the field equation are unchanged. In mechanics `∫dt dF/dt`
is `F(t₂) − F(t₁)`, fixed by the endpoints; in field theory the time
derivative becomes a four-divergence and the endpoints become the boundary
of space-time. This freedom returns in Noether's theorem as the term
`K^μ`.

</details>

**Exercise 2.3.** In natural units the action is dimensionless (it is
measured in units of `ħ`), and every quantity has a dimension that is a
power of mass. Find the mass dimension of `φ` and of the coupling `λ` in
`ℒ ⊃ −(λ/4!)φ⁴` in four space-time dimensions, and in two (one space
dimension).

<details><summary>Answer</summary>

`[d^dx] = −d` and `[∂] = 1`, so `[ℒ] = d`. The kinetic term `(∂φ)²` then
gives `2 + 2[φ] = d`, `[φ] = (d − 2)/2`, and `[λ] = d − 4[φ] = 4 − d`. In four dimensions `[φ] = 1` and `[λ] = 0`; in
two, `[φ] = 0` and `[λ] = 2`.

In four dimensions `λ` is a pure number, which is why φ⁴ theory is
renormalizable (a second course in quantum field theory makes this
precise). In two dimensions the field itself is dimensionless.

</details>

### 2.1.2 The Klein–Gordon Field and Its Hamiltonian

The Klein–Gordon equation has plane-wave solutions, and a field has an
energy. This section finds both, and in doing so meets the canonical
momentum that [Chapter 3](03-canonical-quantization.md) will turn into an operator.

#### Plane Waves, Phase and Group Velocity

Insert `φ = e^{−i(ωt − k·x)}` into `(∂_t² − ∇² + m²)φ = 0`. Each derivative
brings down a factor: `∂_t² → −ω²`, `∇² → −k²`. The equation becomes

    ω² = k² + m²,

the dispersion relation, which in particle language is `E² = p² + m²`.
Real fields are superpositions of `e^{−i(ωt − k·x)}` and its conjugate, for
example `A cos(k·x − ωt)`. Two velocities describe such waves. The phase
velocity `ω/k` is the speed of the crests, and since `ω > k` it always
exceeds 1, the speed of light. The group velocity `dω/dk = k/ω` is the
speed of a packet's envelope, and of the energy it carries
([§2.3.2](#232-energy-and-momentum-the-canonical-tensor) shows this), and it is always less than 1. Their product is exactly 1.

The superluminal phase velocity is no paradox. A crest of an infinite
plane wave carries no information, any more than the spot where a
searchlight sweeps across distant clouds. Signals need fronts, and fronts
travel at most at 1, as [Chapter 4](04-propagators.md#421-a-c-number-commutator) proves for the quantum field.

The mass sets the field's natural unit of length, `1/m`, which in ordinary
units is the reduced Compton wavelength `ħc/(mc²)`. Waves with `k ≪ m` are
nonrelativistic (`ω ≈ m + k²/2m`), waves with `k ≫ m` nearly massless. The
lattice computations set `m = 1`, which measures lengths in units of `1/m`.

**Example 2.3** (Phase and group velocity). For `k = 2`, `m = 1`, and for
the pion's rest energy, the program computes the velocities and the length
unit with `qft.compton_wavelength_fm`:

```text
--- Example 2.3: Phase and group velocity
k = 2, m = 1: omega = 2.236068, v_phase = omega/k = 1.118034, v_group = k/omega = 0.894427
d omega/dk by central difference: 0.894427;  v_phase * v_group = 1.000000
pion, m = 139.57039 MeV: 1/m = hbar c/(m c^2) = 1.41382 fm; k = 2m is 279.14 MeV = 1.41461 fm^-1
```

The packet of [§2.4](#24-noether-on-the-computer-and-the-maxwell-field) is built around this mode and moves at
`0.894`. For a pion, one unit of length is `1.41382 fm`, about the size of
a proton. Converting is always the same move: multiply or divide by
`ħc = 197.327 MeV·fm` until the units come out right.

#### Conjugate Momentum and the Hamiltonian Density

[Chapter 3](03-canonical-quantization.md) quantizes by imposing commutators between coordinates and their
conjugate momenta, so we need the Hamiltonian form. For a particle,
`p = ∂L/∂q̇` and `H = pq̇ − L`. For a field, each point has its own
coordinate `φ(x)` and its own momentum, the *conjugate momentum density*

    π(x) = ∂ℒ/∂φ̇,

and the Hamiltonian is `H = ∫d³x ℋ` with the Hamiltonian density
`ℋ = πφ̇ − ℒ`. For the Klein–Gordon Lagrangian, `ℒ = ½φ̇² − ½(∇φ)² − ½m²φ²`,
so `π = φ̇` and

    ℋ = ½π² + ½(∇φ)² + ½m²φ².

Read the three terms in the mattress picture. `½π²` is the kinetic energy
of the moving masses, `½(∇φ)²` the energy of the neighbour springs,
stretched when the surface tilts, and `½m²φ²` the energy of the springs
that tie each mass to its rest height and give the field its mass. Each term is a square, so `ℋ ≥ 0`, with `ℋ = 0`
only for `φ = 0`. The field has a stable ground state, and every
excitation costs energy. A potential with `m² < 0` would break that, which
is the starting point of [Chapter 12](12-symmetry-breaking.md).

**Example 2.4** (The energy of a travelling wave). Put
`φ = A cos(kx − ωt)` on a ring of length `L = 10`, with `A = 0.5` and
`k = 6π/L`, the third mode around the ring. Then `π = Aω sin(kx − ωt)`,
`∂_xφ = −Ak sin(kx − ωt)`, and

    ℋ = ½A²(ω² + k²) sin²(kx − ωt) + ½A²m² cos²(kx − ωt).

Over a whole number of wavelengths `sin²` and `cos²` both average to ½, so

    H = ¼A²L(ω² + k² + m²) = ½A²ω²L.

The program integrates `ℋ` on a 400-point grid at three times:

```text
--- Example 2.4: The energy of a travelling wave
phi = A cos(k x - omega t) on a ring L = 10, A = 0.5, k = 6 pi/L = 1.884956, omega = 2.133789
  t = 0.0: H = int dx [pi^2/2 + (phi')^2/2 + m^2 phi^2/2] = 5.69132198
  t = 0.7: H = int dx [pi^2/2 + (phi')^2/2 + m^2 phi^2/2] = 5.69132198
  t = 2.3: H = int dx [pi^2/2 + (phi')^2/2 + m^2 phi^2/2] = 5.69132198
  closed form A^2 omega^2 L/2 = 5.69132198
```

The energy is constant and equal to the closed form. The energy density
moves (the crests of `ℋ` travel with the wave), but
its integral does not change: a first example of a conserved quantity,
which [§2.3](#23-noethers-theorem) derives from the symmetry of the action under time
translations.

#### Exercises

**Exercise 2.4.** Show that the energy of Example 2.4 does not depend on
the direction of travel. Then compute the energy of the standing wave
`φ = A cos(kx) cos(ωt)` on the same ring, and explain why it is half that
of the travelling wave.

<details><summary>Answer</summary>

`ℋ` depends on `∂_xφ` only through `(∂_xφ)²`, so `k → −k` changes nothing.
For the standing wave, `π = −Aω cos(kx) sin(ωt)` and
`∂_xφ = −Ak sin(kx) cos(ωt)`. Averaging over `x` gives
`H = ¼A²L[ω² sin²(ωt) + (k² + m²) cos²(ωt)] = ¼A²ω²L` at every `t`. The
program finds `H = 2.84566099` at `t = 0` and `t = 0.9`, half of
`5.69132198`.

A standing wave is the sum of two travelling waves of amplitude `A/2`, each
with energy `½(A/2)²ω²L`. Their sum is `¼A²ω²L`; the cross terms average
to zero.

</details>

**Exercise 2.5.** Suppose `m² < 0` in the Klein–Gordon Lagrangian. Which
modes have imaginary `ω`, and what happens to them? Is `ℋ` still bounded
below?

<details><summary>Answer</summary>

`ω² = k² + m² < 0` for `|k| < √(−m²)`: those long-wavelength modes grow as
`e^{|ω|t}` instead of oscillating. `ℋ` contains `½m²φ² < 0`, so a uniform
field lowers the energy without limit. The theory is unstable about
`φ = 0`, and only a quartic term `λφ⁴` can stabilize it. The field then
rolls to a new minimum, which is the symmetry breaking of [Chapter 12](12-symmetry-breaking.md).

</details>

**Exercise 2.6.** Derive Hamilton's equations for the Klein–Gordon field
from `H = ∫d³x [½π² + ½(∇φ)² + ½m²φ²]` by computing the first-order change of
`H` under `φ → φ + δφ` and `π → π + δπ`.

<details><summary>Answer</summary>

`δH = ∫d³x [πδπ + ∇φ·∇δφ + m²φδφ] = ∫d³x [πδπ + (−∇²φ + m²φ)δφ]` after
integrating by parts. So `δH/δπ = π` and `δH/δφ = −∇²φ + m²φ`, and
`φ̇ = π`, `π̇ = ∇²φ − m²φ`. Eliminating `π` gives `φ̈ − ∇²φ + m²φ = 0`.

</details>

## 2.2 Klein–Gordon from Masses and Springs

The mattress of [§2.1](#21-lagrangian-densities-and-the-field-equations) was a picture. This sub chapter makes it a model the
computer solves exactly, a chain whose continuum limit is the Klein–Gordon
field. Its normal modes are the field's plane waves, its spacing is an
ultraviolet cutoff, and [Chapter 3](03-canonical-quantization.md) quantizes it oscillator by oscillator.

### 2.2.1 The Chain as a Discretized Field

Discretizing space, and keeping time continuous, gives an ordinary
mechanical system with `N` coordinates.

#### Masses, Springs and the Lattice Lagrangian

Place sites at `x_j = ja`, `j = 0, 1, …, N − 1`, on a ring of length
`L = Na` (site `N` is site `0` again). At each site sits a mass equal to
`a`, the mass of a length `a` of a field with unit mass per length, and its
displacement is `φ_j(t)`. Each mass is joined to its two neighbours by
springs of stiffness `1/a`, and tied to its rest position by a spring of
stiffness `am²`. The Lagrangian is kinetic minus potential energy,

    L = a Σ_j [ ½φ̇_j² − (φ_{j+1} − φ_j)²/(2a²) − ½m²φ_j² ].

The middle term is `½(1/a)(φ_{j+1} − φ_j)²`, the energy of a stretched
neighbour spring, written with the overall factor `a` pulled out. Why
stiffness `1/a`? Halving the spacing puts two springs in series where one
was, and two springs in series are half as stiff, so a fixed physical
length of chain keeps the same stiffness only if each spring is twice as
stiff: stiffness `∝ 1/a`. This is what a string under unit tension does.

Now let `a → 0` at fixed `L`. Three replacements turn the chain into the
field:

    a Σ_j  →  ∫ dx,     (φ_{j+1} − φ_j)/a  →  ∂_xφ,     φ_j(t)  →  φ(t, x_j),

and `L` becomes `∫dx [½φ̇² − ½(∂_xφ)² − ½m²φ²]`, the Klein–Gordon Lagrangian
in one space dimension. Lagrange's equation for site `j`, with
`∂L/∂φ̇_j = aφ̇_j`, gives

    φ̈_j = (φ_{j+1} − 2φ_j + φ_{j−1})/a² − m²φ_j.

The second difference on the right is the lattice version of `∂_x²φ`, and
the equation is the Klein–Gordon equation with the derivative replaced by a
difference. Writing all `N` equations at once, `φ̈ = −Kφ`, defines the
stiffness matrix `K`, with `2/a² + m²` on the diagonal and `−1/a²` for each
neighbour. The module builds it:

```python
def lattice_kg_stiffness(n, a, m, periodic=True):
    eye = np.eye(n)
    if periodic:
        hops = np.roll(eye, 1, axis=0) + np.roll(eye, -1, axis=0)
    else:
        hops = np.eye(n, k=1) + np.eye(n, k=-1)
    return (2.0 / a**2 + m**2) * eye - hops / a**2
```

The two `np.roll` terms put the `−1/a²` entries beside the diagonal and in
the corners that join site `N − 1` to site `0`, correctly even for rings of
one or two sites.

**Example 2.5** (The stiffness matrix of a small ring). For `N = 4`,
`a = 0.5`, `m = 1` the diagonal is `2/a² + m² = 9` and the neighbour entries
are `−1/a² = −4`. The program prints `K`, its eigenvalues, and those of the
rings with `N = 2` and `N = 1`:

```text
--- Example 2.5: The stiffness matrix of a small ring
K for N = 4, a = 0.5, m = 1 (phi'' = -K phi):
    +9.0   -4.0   +0.0   -4.0
    -4.0   +9.0   -4.0   +0.0
    +0.0   -4.0   +9.0   -4.0
    -4.0   +0.0   -4.0   +9.0
eigenvalues omega^2: 1.000000  9.000000  9.000000  17.000000  ; 1 + 16 sin^2(ka/2): 1.000000  9.000000  9.000000  17.000000
N = 2: eigenvalues 1.000000, 17.000000  (m^2 and m^2 + 4/a^2);  N = 1: 1.000000  (m^2)
```

The eigenvalues are `ω²`. The lowest, `1 = m²`, is the uniform motion, in
which only the mass springs act. The highest, `17 = m² + 4/a²`, is the
alternating motion `+, −, +, −`, which stretches every neighbour spring as far
as it can. The middle pair is degenerate: two waves of the same `|k|`
running in opposite directions. On a ring of two sites, each site has the
*same* neighbour on both sides, so the bond counts twice (`−8` off the
diagonal); on a ring of one site there are no bonds, and `K = m²`.

#### The Lattice Laplacian

The second difference `(φ_{j+1} − 2φ_j + φ_{j−1})/a²` is the lattice
Laplacian, `qft.lattice_laplacian(phi, a)`, again built with `np.roll`.
Its key property is that lattice plane waves are its exact eigenvectors.
Insert `φ_j = e^{ikx_j}`:

    (e^{ika} − 2 + e^{−ika})/a² · e^{ikx_j} = −(2/a)² sin²(ka/2) · e^{ikx_j},

using `e^{ika} + e^{−ika} − 2 = 2cos(ka) − 2 = −4 sin²(ka/2)`. In the
continuum, `∂_x² e^{ikx} = −k² e^{ikx}`. The lattice replaces `k²` by

    (2/a)² sin²(ka/2) = k² (sin(ka/2)/(ka/2))² = k² [1 − (ka)²/12 + (ka)⁴/360 − …].

For `ka ≪ 1` the two agree, and the relative discrepancy starts at
`−(ka)²/12`. The computational-physics book calls `(2/a) sin(ka/2)` the *modified
wavenumber* of the second difference (its §1.3.2); the field theory
inherits it unchanged.

**Example 2.6** (The lattice Laplacian of a plane wave). The program applies
`qft.lattice_laplacian` to `e^{ikx_j}` on a ring of 20 sites with
`a = 0.5` and `k = 6π/L`, and divides by the wave:

```text
--- Example 2.6: The lattice Laplacian of a plane wave
N = 20, a = 0.5, k = 6 pi/L = 1.884956
  (lattice Laplacian of e^(ikx))/e^(ikx) = -3.29771798  at every site (spread < 1e-12)
  -(2/a)^2 sin^2(ka/2)                  = -3.29771798
  continuum -k^2                        = -3.55305758
  relative difference -0.071865;  -(ka)^2/12 = -0.074022,  -(ka)^2/12 + (ka)^4/360 = -0.071830
```

The ratio is the same at every site, to rounding: the plane wave is an
eigenvector. Its eigenvalue is `7.2%` smaller in magnitude than `−k²`,
because `ka = 0.94` is not small. The first term of the series accounts for
almost all of it, and the second brings it within `3.5 × 10⁻⁵`, the size of
the next term, `(ka)⁶/20160`. The lattice systematically underestimates the
curvature of short waves: a difference across a distance `a` cannot see
wiggles finer than `a`.

#### Exercises

**Exercise 2.7.** Derive the lattice equation of motion from `L` by
computing `∂L/∂φ_j`. Which two terms of the sum over neighbours contain
`φ_j`?

<details><summary>Answer</summary>

`φ_j` appears in `(φ_{j+1} − φ_j)²` and `(φ_j − φ_{j−1})²`. So
`∂L/∂φ_j = a[(φ_{j+1} − φ_j)/a² − (φ_j − φ_{j−1})/a² − m²φ_j]`, and with
`d/dt(∂L/∂φ̇_j) = aφ̈_j` the factor `a` cancels:
`φ̈_j = (φ_{j+1} − 2φ_j + φ_{j−1})/a² − m²φ_j`.

</details>

**Exercise 2.8.** With fixed (Dirichlet) ends, `φ_0 = φ_{N+1} = 0`, the
`N` interior sites have modes `sin(jπn/(N + 1))`. Show that
`ω_n² = m² + (2/a)² sin²(nπ/(2(N + 1)))`, `n = 1, …, N`, and check it with
`qft.lattice_kg_stiffness(9, 1.0, 1.0, periodic=False)`.

<details><summary>Answer</summary>

The sine is a superposition of `e^{±ikx_j}` with `k = nπ/((N + 1)a)`, and
both are eigenvectors of the second difference with the same eigenvalue
`−(2/a)² sin²(ka/2)`; the sine vanishes at both ends. For `N = 9`, `a = 1`
the frequencies run from `1.047801` (`n = 1`) to `2.214072` (`n = 9`), and
the program confirms all nine against the formula. The comparison of fixed
and periodic chains is the computational-physics book's §4.2.1.

</details>

### 2.2.2 Normal Modes and the Lattice Dispersion Relation

`K` is a real symmetric matrix, so it has `N` real eigenvalues `ω²` and
orthogonal eigenvectors, the normal modes. Each mode oscillates on its own,
and every motion of the chain is a superposition of them: a field is a
collection of independent oscillators.

#### Plane Waves on a Ring

On a ring every site looks the same; the system is invariant under the
shift `j → j + 1`. `K` commutes with the shift, and the eigenvectors of the
shift are the lattice plane waves `e^{ikx_j}`, with `e^{ikL} = 1` so that
going around the ring returns the same value. The allowed wavenumbers are

    k = 2πn/L,     n = −N/2 + 1, …, N/2   (N even),

`N` of them, one per degree of freedom. By the previous topic each is an
eigenvector of `K`, and inserting `φ_j ∝ e^{i(kx_j − ωt)}` into
`φ̈ = −Kφ` gives the lattice dispersion relation

    ω² = m² + (2/a)² sin²(ka/2).

`qft.lattice_kg_dispersion(k, a, m)` evaluates it. The waves `+k` and `−k`
have the same frequency, so the modes come in degenerate pairs, except
`k = 0` and the zone-edge mode `k = π/a`, which are their own partners.
Matrices that commute with a cyclic shift are *circulant*, and the discrete
Fourier transform diagonalizes all of them at once (the
computational-physics book, §4.3.1). Diagonalizing `K` numerically is
therefore a check, not a necessity, but it is a good one: it does not know
about Fourier.

**Example 2.7** (All the modes of a ring). The program diagonalizes `K` for
`N = 20`, `a = 0.5`, `L = 10`, `m = 1` with `np.linalg.eigvalsh`, sorts the
frequencies, and compares them with the formula. A few modes (the column
`j` is the mode number `n`):

```text
--- Example 2.7: All the modes of a ring
N = 20, a = 0.5, m = 1: sqrt(eigenvalues of K) against the dispersion formula
   j   k = 2 pi j/L   omega (eigen)   omega (formula)   sqrt(k^2 + m^2)
   0     0.000000     1.00000000       1.00000000       1.00000000
   2     1.256637     1.58992580       1.58992580       1.60596909
   4     2.513274     2.55496850       2.55496850       2.70491161
   6     3.769911     3.38705417       3.38705417       3.90028593
   8     5.026548     3.93346361       3.93346361       5.12505486
  10     6.283185     4.12310563       4.12310563       6.36226513
max |eigen - formula| over all 20 modes < 1e-13
```

The eigenvalues and the formula agree for all 20 modes. The last column
shows the lattice and the continuum parting company: 1% apart for the
longest waves, `4.12` against `6.36` at the zone edge. Plotted against `k`
(the notebook's first figure), the lattice curve starts on the continuum
hyperbola and bends below it, flattening at `k = π/a`.

#### The Continuum Limit and Its a² Error

Fix a physical wavenumber `k` and shrink `a`. Expanding the sine,

    ω² = m² + k² − k⁴a²/12 + O(a⁴),

so with `ω_c = √(k² + m²)` the continuum frequency,

    ω/ω_c − 1 ≈ −k⁴a²/(24ω_c²).

The error is second order in `a`, falls by 4 each time `a` is halved, and is
always negative: the lattice is "soft" for short waves. The mode must be
followed at fixed `k`, not fixed index. On a ring of fixed length `L`, the
mode `k = 6π/L` is always the third pair, `n = ±3`, however many sites the
ring has.

**Example 2.8** (The a² convergence of one mode). The program follows the
mode `k = 6π/L` on rings of `N = 20, 40, 80` sites, `L = 10`, taking the
sixth-lowest eigenvalue (after `n = 0` and the pairs `±1`, `±2`):

```text
--- Example 2.8: The a^2 convergence of one mode
mode k = 6 pi/L = 1.884956; continuum omega = sqrt(k^2 + m^2) = 2.133789
    N      a     omega_3 (eigen)   omega_3/omega - 1   -k^4 a^2/(24 omega^2)
    20  0.500     2.07309382       -2.84450e-02          -2.88822e-02
    40  0.250     2.11844075       -7.19318e-03          -7.22055e-03
    80  0.125     2.12994136       -1.80343e-03          -1.80514e-03
error ratios N = 20/40: 3.9544,  N = 40/80: 3.9886
N = 80: error / leading term = 0.9991
```

The ratio of successive errors approaches 4, the signature of an `a²`
error, and at `N = 80` the leading term accounts for the error to 0.1%. The
ratio at the coarser pair, 3.954, is further from 4 because the
`O(a⁴)` term still matters when `ka = 0.94`. This is the same halving test
that the computational-physics book uses to measure the order of a
difference formula, now applied to a frequency.

#### The Brillouin Zone and the Ultraviolet Cutoff

A lattice cannot carry arbitrarily short waves. The wavenumbers `k` and
`k + 2π/a` give the same values at every site, `e^{i(k + 2π/a)ja} = e^{ikja}`,
so only the band `−π/a < k ≤ π/a` is distinct. This band is the *Brillouin
zone*, and `π/a` is the largest wavenumber the lattice can represent, the
same idea as the Nyquist frequency of a sampled signal. At the zone edge
the frequency reaches its maximum,

    ω_max = √(m² + 4/a²),

and the group velocity `dω/dk = sin(ka)/(aω)` vanishes: the alternating
pattern `+, −, +, −` is a standing wave that carries no energy anywhere.

In field-theory language the lattice is an *ultraviolet cutoff*, or
*regulator*. A continuum field has modes of every `k`, up to infinity, and
sums over all of them can diverge, like the zero-point energy `Σ ½ω_k` of
[§3.4.1](03-canonical-quantization.md#341-the-infinite-zero-point-energy-and-normal-ordering). On the lattice there are only `N` modes, every sum is finite, and
the question becomes how the answer behaves as `a → 0`. Physics at
wavelengths much longer than `a` should not care about the cutoff; a second
course in quantum field theory makes this the basis of renormalization.

**Example 2.9** (The Brillouin zone is an ultraviolet cutoff). The program
compares the largest eigenvalue of `K` with `√(m² + 4/a²)` and with the
continuum frequency at the same `k = π/a`, and differentiates the
dispersion relation at the zone edge:

```text
--- Example 2.9: The Brillouin zone is an ultraviolet cutoff
    N      a     k_max = pi/a   omega_max (eigen)   sqrt(m^2 + 4/a^2)   sqrt(k_max^2 + m^2)
    20  0.500      6.28319        4.123106           4.123106            6.362265
    40  0.250     12.56637        8.062258           8.062258           12.606097
    80  0.125     25.13274       16.031220          16.031220           25.152628
group velocity |d omega/dk| at the zone edge (a = 0.125) < 1e-6
pion with a = 0.1/m: a = 0.14138 fm, cutoff pi/a = 4384.7 MeV
```

The maximum frequency grows like `2/a`, the continuum value at the same `k`
like `π/a`. Their ratio, `2/π = 0.64` for `ma ≪ 1`, says that near the
cutoff the lattice is badly wrong however fine it is; refining only pushes
the wrong region to shorter wavelengths. For a pion field with
`a = 0.1/m = 0.14 fm`, the cutoff `π/a` is `4.4 GeV`, far above the pion
mass.

#### Exercises

**Exercise 2.9.** Predict `ω_3/ω − 1` for `N = 160` from Example 2.8,
then check it.

<details><summary>Answer</summary>

The error is `∝ a²`, so a quarter of the `N = 80` value:
`−1.80343 × 10⁻³/4 = −4.5086 × 10⁻⁴`. The eigenvalue gives `−4.5118 × 10⁻⁴`;
the small difference is the `O(a⁴)` term, which falls by 16, not 4.

</details>

**Exercise 2.10.** Show that the lattice group velocity is
`dω/dk = sin(ka)/(aω)`, and evaluate it for `k = 6π/L` at `a = 0.5`.
Compare with the continuum `k/ω`.

<details><summary>Answer</summary>

Differentiate `ω² = m² + (4/a²) sin²(ka/2)`:
`2ω dω/dk = (4/a²) · 2 sin(ka/2) cos(ka/2) · (a/2) = (2/a) sin(ka)`. At
`a = 0.5` this gives `0.780492`, against the continuum `0.883384`: lattice
waves travel too slowly, and the error grows towards the zone edge, where
the velocity is zero.

</details>

**Exercise 2.11.** A ring of `N` sites has `N` modes. Explain, without
computing, why `ω_max` depends on `a` but not on `N` or `L`, while the
spacing between neighbouring `k` values depends on `L` but not on `a`.

<details><summary>Answer</summary>

The zone edge `π/a` is set by the shortest distance the lattice resolves,
so `ω_max` knows only `a`. The allowed `k = 2πn/L` come from fitting whole
waves around the ring, so their spacing knows only `L`. The continuum limit
`a → 0` and the infinite-volume limit `L → ∞` are separate, and a field
theory needs both.

</details>

## 2.3 Noether's Theorem

Why did the energy of Example 2.4 stay constant? Noether (1918) explained
it: every continuous symmetry of the action comes with a conserved current,
written down from the Lagrangian by a fixed recipe. This sub chapter
derives the recipe and applies it to translations, which give energy and
momentum, and to phase rotations, which give a charge.

### 2.3.1 Symmetries and Conserved Currents

A symmetry is a change of the field that leaves the physics unchanged.
"Unchanged" has a precise meaning: the action, and therefore the field
equation, is the same before and after.

#### Continuous Symmetries of the Action

Consider a family of transformations labelled by a continuous parameter
`α`, which to first order change the field by

    φ → φ + α Δφ,

where `Δφ` may depend on `φ`, its derivatives and `x`. The transformation
is a *symmetry* if the Lagrangian density changes at most by a total
divergence,

    ℒ → ℒ + α ∂_μK^μ,

for every field configuration, not just for solutions. A total divergence
integrates to a surface term and does not change the field equation
(Exercise 2.2), so this is the most general way the physics can stay the
same. Two examples cover most of this book.

- **Phase rotations of a complex field.** Let `φ` be complex, with
  Lagrangian `ℒ = ∂_μφ*∂^μφ − m²|φ|² − (λ/4)|φ|⁴`. Every term contains `φ`
  and `φ*` in pairs, so `φ → e^{−iα}φ` changes nothing: `Δφ = −iφ`,
  `Δφ* = +iφ*`, and `K^μ = 0`. (A complex field is two real fields,
  `φ = (φ₁ + iφ₂)/√2`, and the phase rotation turns `(φ₁, φ₂)` like a
  rotation of the plane. The variation is done treating `φ` and `φ*` as
  independent, which is equivalent to varying `φ₁` and `φ₂`.)
- **Translations.** Shift the field pattern by a constant four-vector,
  `φ'(x) = φ(x + b)`. To first order `Δφ = b^ν∂_νφ`. The Lagrangian density
  is not invariant: it is shifted too, `ℒ → ℒ + b^μ∂_μℒ = ℒ + ∂_μ(b^μℒ)`. That
  is a total divergence, with `K^μ = b^μℒ`, because `ℒ` has no explicit
  dependence on `x`. A Lagrangian with a position-dependent coupling, a
  background potential `V(x)`, would fail here, and would not conserve
  momentum.

The first is an *internal* symmetry, acting on the field's value; the
second a *space-time* symmetry, moving the points. Gauge invariance, the
freedom to choose the reference phase separately at each point, is the
internal kind made local ([Chapter 8](08-photons.md)).

**Example 2.10** (A symmetry and a total derivative). The program builds a
complex Klein–Gordon solution from three plane waves with random on-shell
wave vectors and random complex amplitudes (seed 10). At a random event it
evaluates `ℒ` before and after a phase rotation by `α = 0.73` (the program turns by `e^{+iα}`; either
sense of rotation leaves `ℒ` unchanged), and compares
the derivative of `ℒ` along a translation `b = (0.2, −0.1, 0.3, 0.05)` with
`b^μ∂_μℒ`, each by central differences:

```text
--- Example 2.10: A symmetry and a total derivative
complex field, three on-shell waves: L(x) = +4.1770924147
after phi -> e^(i 0.73) phi:            L(x) = +4.1770924147
translation by b: dL/d(eps) = -1.36667573;  b^mu d_mu L = -1.36667573
```

The phase rotation leaves `ℒ` unchanged to all ten digits: a strict
invariance, `K^μ = 0`. The translation changes `ℒ` by `−1.37` per unit `ε`,
exactly the derivative of `ℒ` along `b`: a total divergence, which the
action does not notice.

#### Deriving the Current

Compute the change of `ℒ` under `φ → φ + αΔφ` a second time, now using the
field equation. By the chain rule,

    δℒ = α [ (∂ℒ/∂φ) Δφ + (∂ℒ/∂(∂_μφ)) ∂_μΔφ ].

On a solution the Euler–Lagrange equation lets us replace `∂ℒ/∂φ` by
`∂_μ(∂ℒ/∂(∂_μφ))`. The bracket is then the derivative of a product:

    δℒ = α ∂_μ [ (∂ℒ/∂(∂_μφ)) Δφ ]    (on solutions).

The symmetry says that the same change equals `α∂_μK^μ`. Subtracting the
two expressions gives

    j^μ = (∂ℒ/∂(∂_μφ)) Δφ − K^μ,     ∂_μ j^μ = 0  on solutions.

This is Noether's theorem. For several fields, sum the first term over the
fields (for a complex field, over `φ` and `φ*`). The equation `∂_μj^μ = 0`
reads `∂_t j⁰ + ∇·j = 0`, a continuity equation, and it says that the
*charge*

    Q = ∫ d³x j⁰

is constant: `dQ/dt = −∫d³x ∇·j = 0`, provided the current vanishes at
infinity (or the space is a ring, where there is no boundary). The charge
in any region changes only by what flows through its surface.

Think of a bank: `j⁰` is the money density and `j` the flow of transfers.
Money moves between accounts but is never created or destroyed, and
Noether's theorem says that the books balance because of a symmetry.

For the complex scalar under `φ → e^{−iα}φ`, the two derivatives are
`∂ℒ/∂(∂_μφ) = ∂^μφ*` and `∂ℒ/∂(∂_μφ*) = ∂^μφ`, and

    j^μ = ∂^μφ* (−iφ) + ∂^μφ (iφ*) = i(φ* ∂^μφ − φ ∂^μφ*).

The overall sign and normalization of a Noether current are conventions
(rescaling `α` rescales `j`). The direction of rotation is chosen here so
that waves of positive frequency, `e^{−iωt}`, carry positive charge, as
[§2.3.3](#233-the-u1-charge-of-the-complex-field) shows. Rotating the other way, `φ → e^{+iα}φ`, gives `−j^μ`, which is
equally conserved.

**Example 2.11** (The divergence of the U(1) current). The program
evaluates `j^μ` for the field of Example 2.10 at the same random event and
computes `∂_μj^μ` by central differences with `h = 10⁻⁴`:

```text
--- Example 2.11: The divergence of the U(1) current
at a random event: j^mu = (+27.747844, -8.786086, -11.883210, -7.477973)
  d_t j^0 = +1.22468041,  |d_mu j^mu| < 1e-6  (central differences, h = 1e-4)
```

The charge density here changes at a rate `1.22`, but the four-divergence
vanishes to the accuracy of the differences: charge flows through the
spatial current, it does not appear or disappear. The cancellation happens for any mass, because
`∂_μj^μ = i(φ*□φ − φ□φ*)`, and any field with `□φ = −m²φ` and real `m²`
makes the two terms equal.

#### Exercises

**Exercise 2.12.** A particle has `L = ½q̇² − V(q)`. Apply Noether's
recipe in one dimension (time only) to the time translation
`q(t) → q(t + ε)`. What is the conserved quantity?

<details><summary>Answer</summary>

`Δq = q̇` and `L → L + ε dL/dt`, so `K = L`. The Noether charge is
`(∂L/∂q̇)Δq − K = q̇² − L = ½q̇² + V`, the energy. Energy conservation is
the Noether charge of time translations; [§2.3.2](#232-energy-and-momentum-the-canonical-tensor) does the same for fields.

</details>

**Exercise 2.13.** Let `A^{νμ} = −A^{μν}` be any antisymmetric tensor built
from the fields. Show that `j'^μ = j^μ + ∂_νA^{νμ}` is also conserved, and
that it gives the same charge if `A` vanishes at spatial infinity.

<details><summary>Answer</summary>

`∂_μ∂_νA^{νμ} = 0` because `∂_μ∂_ν` is symmetric and `A^{νμ}` antisymmetric:
the extra term is conserved identically, without any field equation. Its
contribution to the charge is `∫d³x ∂_νA^{ν0} = ∫d³x ∂_iA^{i0}` (the
`ν = 0` term is `A^{00} = 0`), a surface integral that vanishes. Noether's
theorem therefore fixes a current only up to such terms. [§2.4.2](#242-the-maxwell-field-and-the-belinfante-tensor) uses this
freedom to repair the energy–momentum tensor of the Maxwell field.

</details>

### 2.3.2 Energy and Momentum: The Canonical Tensor

Translations are four symmetries at once, one for each direction of `b`.
They give four conserved currents, and the four currents form a tensor.

#### Translations Give T^{μν}

Insert `Δφ = b^ν∂_νφ` and `K^μ = b^μℒ` into the Noether current:

    j^μ = (∂ℒ/∂(∂_μφ)) b^ν∂_νφ − b^μℒ = b_ν [ (∂ℒ/∂(∂_μφ)) ∂^νφ − g^{μν}ℒ ].

`b` is arbitrary, so the bracket is conserved for each `ν` separately. It
is the *canonical energy–momentum tensor*,

    T^{μν} = (∂ℒ/∂(∂_μφ)) ∂^νφ − g^{μν}ℒ,     ∂_μT^{μν} = 0.

The index `ν` says which quantity (`ν = 0` energy, `ν = i` momentum
component `i`); the index `μ` says density (`μ = 0`) or flux (`μ = i`). The
conserved charges are

    P^ν = ∫ d³x T^{0ν}.

For the time component, `T^{00} = (∂ℒ/∂φ̇)φ̇ − ℒ = πφ̇ − ℒ = ℋ`, the
Hamiltonian density of [§2.1.2](#212-the-kleingordon-field-and-its-hamiltonian), so `P⁰ = H` is the energy. For the
Klein–Gordon field, `∂ℒ/∂(∂_μφ) = ∂^μφ`, so

    T^{μν} = ∂^μφ ∂^νφ − g^{μν}ℒ,     T^{0i} = φ̇ ∂^iφ = −π ∂_iφ,

and the field momentum is `P = −∫d³x π∇φ`. Time-translation symmetry gives
energy conservation, space-translation symmetry momentum conservation, and
the energy and momentum together form a four-vector `P^ν`, as they must for
a relativistic system.

**Example 2.12** (Energy and momentum of a travelling wave). For the wave
of Example 2.4, `φ = A cos(kx − ωt)`, the program evaluates the 4 × 4
matrix `T^{μν}` at each of 400 grid points at `t = 0.4` and integrates. With
`φ̇ = Aω sin(kx − ωt)` and `∂_xφ = −Ak sin(kx − ωt)`, the momentum density is
`T^{01} = −φ̇∂_xφ = A²ωk sin²(kx − ωt)`, so `P = ½A²ωkL`:

```text
--- Example 2.12: Energy and momentum of a travelling wave
phi = A cos(k x - omega t), A = 0.5, k = 1.884956, omega = 2.133789, ring L = 10, t = 0.4
  E = int T^00 dx = 5.69132198   (A^2 omega^2 L/2 = 5.69132198)
  P = int T^01 dx = 5.02762304   (A^2 omega k L/2 = 5.02762304)
  P/E = 0.883384 = k/omega = 0.883384;  int T^10 dx = 5.02762304
```

`T^{00}` agrees with `ℋ` at every point, and the totals agree with the
closed forms. The ratio `P/E = k/ω` is the group velocity of
[§2.1.2](#212-the-kleingordon-field-and-its-hamiltonian), which is the velocity of a particle with `E = ω`, `p = k`: the
field's energy moves at the group velocity. The last number, the energy
flux `T^{10}`, equals the momentum density, as it must with `c = 1`. The
scalar tensor passes that test because it is symmetric, a property the Maxwell tensor of [§2.4.2](#242-the-maxwell-field-and-the-belinfante-tensor) will lack.

#### Symmetry and Trace

For the scalar field the canonical tensor `∂^μφ∂^νφ − g^{μν}ℒ` is manifestly
symmetric, `T^{μν} = T^{νμ}`. Its trace, `T^μ_μ = g_{μν}T^{μν}`, uses
`g_{μν}g^{μν} = 4`:

    T^μ_μ = ∂_μφ∂^μφ − 4ℒ = ∂_μφ∂^μφ − 2∂_μφ∂^μφ + 2m²φ² = −∂_μφ∂^μφ + 2m²φ².

The trace measures how the theory responds to a change of scale. A theory
with no length scale is classically scale invariant, and one expects a
traceless tensor. For `m = 0` the scalar trace is `−(∂φ)²`, which vanishes
only on average (a further improvement term, not needed here, removes it).
The Maxwell field gives a traceless tensor after its own repair
([§2.4.2](#242-the-maxwell-field-and-the-belinfante-tensor)).

**Example 2.13** (Symmetry and trace of the scalar tensor). The program
superposes four real on-shell waves with random wave vectors and
amplitudes (seed 13), evaluates `T^{μν}` at a random event, and compares the
trace with the formula:

```text
--- Example 2.13: Symmetry and trace of the scalar tensor
real field, four on-shell waves, at a random event: phi = -0.267402, d phi.d phi = +18.770747
  max |T - T^T| < 1e-14
  trace g_mu nu T^mu nu = -18.62773932;  -d phi.d phi + 2 m^2 phi^2 = -18.62773932
```

The tensor is symmetric and the trace matches; the mass term contributes
only `2m²φ² = 0.143`.

#### Exercises

**Exercise 2.14.** Show that the canonical tensor of a real scalar field
with any potential `V(φ)` is symmetric, and that its trace is
`T^μ_μ = −∂_μφ∂^μφ + 4V`; for `V = ½m²φ²` this is `−∂_μφ∂^μφ + 2m²φ²`.

<details><summary>Answer</summary>

`∂ℒ/∂(∂_μφ) = ∂^μφ`, so `T^{μν} = ∂^μφ∂^νφ − g^{μν}ℒ`, symmetric in `μν`.
With `g^μ_μ = 4`, the trace is `(∂φ)² − 4[½(∂φ)² − V] = −(∂φ)² + 4V`.

</details>

**Exercise 2.15.** A massless wave, `m = 0`, has `ω = k`. What is `P/E`
for it, and what does that say about the speed of its energy? Why can no
superposition of massive waves have `|P| > E`?

<details><summary>Answer</summary>

`P/E = k/ω = 1`: the energy moves at the speed of light. For any field,
`T^{00} − |T^{0i}|` is `½φ̇² + ½(∇φ)² + ½m²φ² − |φ̇||∇φ| ≥ ½(|φ̇| − |∇φ|)² ≥ 0`
pointwise, so `E ≥ |P|`. Equality needs `m = 0` and a wave that moves in
a single direction. The four-momentum
of a field configuration is never spacelike: energy cannot outrun light.

</details>

### 2.3.3 The U(1) Charge of the Complex Field

The phase symmetry of the complex field gives the simplest and most
important internal charge. Its sign tells positive frequencies from
negative ones, and in [Chapter 3](03-canonical-quantization.md#332-many-particles-and-bose-statistics) it will tell particles from antiparticles.

#### The Charge of a Positive-Frequency Wave

The time component of the current of [§2.3.1](#231-symmetries-and-conserved-currents) is
`j⁰ = i(φ*φ̇ − φφ̇*)`, and the charge is

    Q = ∫ d³x i(φ* φ̇ − φ φ̇*).

For a field with a single positive frequency, `φ = f(x) e^{−iωt}`, the time
derivative is `φ̇ = −iωφ`, so

    i(φ*φ̇ − φφ̇*) = i(−iω|φ|² − iω|φ|²) = 2ω|f|²,     Q = 2ω ∫d³x |f|².

A positive frequency gives positive charge, in proportion to `ω`. The name
"U(1)" refers to the symmetry group: multiplication by `e^{−iα}`, the
unitary 1 × 1 matrices. On the lattice the charge is
`Q = aΣ_j i(φ_j*φ̇_j − φ_jφ̇_j*) = −2aΣ_j Im(φ_j*φ̇_j)`, which is what
`qft.lattice_field_charge(phi, v, a)` returns, with `v = φ̇`.

**Example 2.14** (The charge of a Gaussian packet). Take the packet
`φ = e^{−x²/2 + 2ix}` with velocity `φ̇ = −iω₀φ`, `ω₀ = √(k₀² + m²) = √5`, on
a ring of 256 sites with `a = 0.1`. In the continuum `∫|f|²dx = ∫e^{−x²}dx = √π`,
so `Q = 2ω₀√π`:

```text
--- Example 2.14: The charge of a Gaussian packet
phi = exp(-x^2/2 + 2ix), phi' = -i omega0 phi, omega0 = sqrt 5; N = 256, a = 0.1
  Q = a sum i(phi* phi' - phi phi'*) = 7.926655
  2 omega0 sqrt(pi)                  = 7.926655
  a sum |phi|^2 = 1.7724538509,  sqrt(pi) = 1.7724538509
```

The lattice charge equals the continuum value to all printed digits,
because the sum `aΣe^{−x_j²}` approximates `∫e^{−x²}dx` with an error of order
`e^{−π²/a²}` (the Poisson summation formula), astronomically small for
`a = 0.1`. This packet is the initial
condition of the leapfrog runs in [§2.4.1](#241-exact-charge-shadowed-energy), and `Q = 7.926655` is the number
those runs must conserve.

#### Charge, Not Probability

The advanced quantum mechanics book, §12.1.2, found that the conserved
density of the one-particle Klein–Gordon equation,
`ρ = (i/2m)(φ*∂_tφ − φ∂_tφ*)`, is negative for negative-energy solutions,
and so cannot be a probability. Up to the factor `1/2m`, that density is
`j⁰`. The one-particle theory had found the U(1) charge density and
misread it. Read as a charge, nothing is wrong:

- a wave with `e^{−iωt}`, `ω > 0`, has `Q > 0`;
- a wave with `e^{+iωt}` has `Q < 0`;
- a real field has `φ* = φ`, so `j^μ = i(φ∂^μφ − φ∂^μφ) = 0` identically.

Charge can have either sign, and a field configuration can mix both.
[Chapter 3](03-canonical-quantization.md#332-many-particles-and-bose-statistics) quantizes the complex field and finds two kinds of quanta, with
charge `+1` and `−1`: particles and antiparticles. A real field has
neutral quanta that are their own antiparticles, like the `π⁰` or the
photon.

**Example 2.15** (Charges of both signs). The program evaluates
`qft.lattice_field_charge` for the packet of Example 2.14 with both signs
of the frequency, for its real part, and for two well-separated packets,
one with `e^{−i√5t}` and `k = 2` at `x = −5`, one with `e^{+i√2t}` and `k = 1` at
`x = +5`:

```text
--- Example 2.15: Charges of both signs
  phi ~ e^(-i omega t), omega = +sqrt 5 : Q = +7.926655
  phi ~ e^(+i omega t)                  : Q = -7.926655
  real part of the packet (real field)  : Q = +0.000000
  e^(-i sqrt5 t) at x = -5 plus e^(+i sqrt2 t) at x = +5: Q = +2.913398  (2 sqrt(pi)(sqrt5 - sqrt2) = 2.913398)
```

Reversing the frequency reverses the charge exactly. The real field has
exactly zero charge, not a small one, because its current vanishes term by
term. The two packets contribute `+2√5√π` and `−2√2√π`; their overlap is of
order `e^{−25}` and the total is the difference, `2.913398`.

#### Exercises

**Exercise 2.16.** Show that `Q = 2ω∫|f|²` for `φ = f e^{−iωt}`, and that
`Q < 0` for `φ = f e^{+iωt}`. What is `Q` for a real field?

<details><summary>Answer</summary>

`φ̇ = −iωφ` gives `i(φ*φ̇ − φφ̇*) = 2ω|f|²`. Flipping the sign of `ω`
flips `Q`. For real `φ` the current vanishes identically: a real field has
no charge, and its particles are their own antiparticles.

</details>

**Exercise 2.17.** Predict `Q` for the packet `φ = e^{−x²/2}` (no `e^{2ix}`)
with `φ̇ = −imφ`, `m = 1`. Then explain why the charge of the φ⁴ field
does not depend on `λ`, while its energy does.

<details><summary>Answer</summary>

`ω = m` for `k₀ = 0`, so `Q = 2m√π = 3.544908`, which the program
confirms. The current comes from the derivative terms of `ℒ` only, through
`∂ℒ/∂(∂_μφ)`. The potential `(λ/4)|φ|⁴` contains no derivatives and so
never enters `j^μ`; it enters `T^{μν}` through the term `−g^{μν}ℒ`, and
hence the energy.

</details>

## 2.4 Noether on the Computer, and the Maxwell Field

A computer replaces continuous time by steps, and a step can respect some
symmetries and break others. This sub chapter runs the complex φ⁴ field
with the leapfrog integrator and watches the two charges of [§2.3](#23-noethers-theorem) behave
differently. It then turns to a place where the theorem's output itself is
at fault: the energy–momentum tensor of the Maxwell field.

### 2.4.1 Exact Charge, Shadowed Energy

The lattice field of [§2.2](#22-kleingordon-from-masses-and-springs), made complex and given a quartic
self-interaction, conserves its energy and its U(1) charge. The integrator
conserves only one of them exactly, and the reason is a discrete Noether
theorem.

#### The Lattice φ⁴ Field and Its Energy

On the ring, the complex field `φ_j` with velocity `v_j = φ̇_j` has the
energy `T^{00}` summed over sites,

    H = a Σ_j [ |φ̇_j|² + |φ_{j+1} − φ_j|²/a² + m²|φ_j|² + (λ/4)|φ_j|⁴ ],

which `qft.lattice_field_energy` evaluates. (There is no ½ because a
complex field is two real fields, each with its own ½, and
`|φ|² = ½(φ₁² + φ₂²)`.) The equation of motion is
`φ̈_j = −(1/a)∂H/∂φ_j*`, which `qft.lattice_field_force` computes:

```python
def lattice_field_force(phi, a, m, lam):
    force = lattice_laplacian(phi, a) - m**2 * phi
    return force - 0.5 * lam * np.abs(phi) ** 2 * phi if lam else force
```

The factor `λ/2` comes from `∂(|φ|⁴)/∂φ* = 2|φ|²φ`. With `λ > 0`, regions of
large amplitude feel an extra restoring force. The equation is nonlinear
and has no closed-form solution, which makes conservation laws valuable as
checks.

**Example 2.16** (The energy of the lattice packet). For the packet of
Example 2.14 with `λ = 1`, each term of `H` can be computed in closed form.
The kinetic term is `ω₀²√π`, the mass term `m²√π`, and the quartic term
`(λ/4)∫e^{−2x²}dx = (λ/4)√(π/2)`. The gradient term is the interesting one.
In the continuum, `|∂_xφ|² = (x² + k₀²)e^{−x²}` integrates to
`√π(k₀² + ½)`. On the lattice, the forward difference replaces `k²` by
`(2/a)² sin²(ka/2)`, averaged over the packet's spectrum, a Gaussian about
`k₀` with variance ½, and that average is
`(2/a²)(1 − cos(k₀a) e^{−a²/4})`:

```text
--- Example 2.16: The energy of the lattice packet
H = a sum [ |phi'|^2 + |phi_{j+1} - phi_j|^2/a^2 + m^2|phi|^2 + (lambda/4)|phi|^4 ], lambda = 1
  lattice_field_energy                     = 18.881742
  closed form with lattice gradient term   = 18.881742
  continuum: gradient term sqrt(pi)(k0^2 + 1/2) = 7.976042, H = 18.924094
  lattice gradient term sqrt(pi)(2/a^2)(1 - cos(k0 a) e^(-a^2/4)) = 7.933691
```

The lattice energy is `0.2%` below the continuum value, all of it in the
gradient term: the softening of short waves of Example 2.6, averaged over a
packet. As `a → 0` the lattice term tends to `k₀² + ½`.

#### Why the Charge Is Exact

`qft.leapfrog_field` advances the field by kick–drift–kick (velocity
Verlet): a half kick `v ← v + (dt/2)F(φ)`, a drift `φ ← φ + dt v`, and a
second half kick. Check each substep against the charge
`Q = −2aΣ Im(φ*v)`.

- **Drift.** `Im((φ + dt v)* v) = Im(φ*v) + dt Im(|v|²) = Im(φ*v)`, since
  `|v|²` is real.
- **Kick.** `Im(φ*(v + dt F)) = Im(φ*v) + dt Im(φ*F)`, and summed over
  sites `Σφ*F` is real: `Σφ_j*(∇²φ)_j = −Σ|φ_{j+1} − φ_j|²/a²` after summing
  by parts on the ring, and `φ*m²φ` and `|φ|²|φ|²` are real.

So each substep conserves `Q` exactly, up to rounding. Behind the algebra
is the symmetry: a phase rotation `φ → e^{−iα}φ`, `v → e^{−iα}v` commutes with
the drift (it is linear) and with the kick (because `F(e^{−iα}φ) = e^{−iα}F(φ)`).
The discrete map has the U(1) symmetry exactly. Better still, each substep
is the exact flow of one part of `H` (the kick of the potential part, the
drift of the kinetic part), and each part is invariant under the rotation,
so Noether's theorem applies to each substep on its own: a discrete Noether
theorem.
The computational-physics book, §3.4.2, makes the same argument for the
angular momentum of an orbit under Verlet.

Time translation is different. The map advances time by `dt` and by no
smaller amount; translation by a fraction of a step is not a symmetry of
the map. The energy is therefore not exactly conserved.

**Example 2.17** (Kick and drift each conserve the charge). One substep of
each kind, at a large step `dt = 0.05`, from a random complex state of 32
sites (seed 17):

```text
--- Example 2.17: Kick and drift each conserve the charge
random complex state, 32 sites, dt = 0.05: Q = +0.822889, E = 1609.980563
  kick  v -> v + dt F(phi):  |dQ|/Q < 1e-13
  drift phi -> phi + dt v:   |dQ|/Q < 1e-13
  one full leapfrog step:    |dQ|/Q < 1e-13,  dE/E = -1.22e-01
```

A random state is as rough as a lattice field can be, and `dt = 0.05` is
half the stability limit found below. The step changes the energy by 12%,
yet the charge does not move.

**Example 2.18** (Exact charge, wobbling energy). The packet of Example 2.14
with `λ = 1` runs to `t = 20` at two step sizes, recording `E` and `Q` at
every step:

```text
--- Example 2.18: Exact charge, wobbling energy
complex phi^4: N = 256, a = 0.1, m = 1, lambda = 1.0, packet k0 = 2, t = 0..20
  dt = 0.02: max |Q(t) - Q(0)|/Q(0) < 1e-13,  max |E(t) - E(0)|/E(0) = 1.5303e-04
  dt = 0.01: max |Q(t) - Q(0)|/Q(0) < 1e-13,  max |E(t) - E(0)|/E(0) = 3.8338e-05
  energy-error ratio dt = 0.02 vs 0.01: 3.992
```

The charge stays at `7.926655` to thirteen digits at every step. The
energy wobbles by `1.5 × 10⁻⁴`, a quarter of that at half the step: a
second-order error. The program also checks that the wobble in the second
half of the run is no larger than in the first: no drift. The notebook
plots both histories, a flat line for `Q` and a bounded band for `E`.

#### The Shadow Energy and the Modified Dispersion

For `λ = 0` the field is a set of independent modes, and the leapfrog map
can be solved exactly, mode by mode. For one mode, `ẍ = −ω²x`, one
kick–drift–kick step is a 2 × 2 matrix with determinant 1 and trace
`2 − dt²ω²`. Its eigenvalues are `e^{±iθ}` with

    cos θ = 1 − dt²ω²/2,

so each step rotates the mode by `θ` instead of `ω dt`. Expanding,
`θ/dt = ω(1 + dt²ω²/24 + …)`: time discretization *raises* the frequency,
while space discretization ([§2.2.2](#222-normal-modes-and-the-lattice-dispersion-relation)) *lowers* it. The map also conserves a
quantity exactly, not the energy but the *shadow energy*

    H̃ = Σ_k [ |v_k|² + ω_k² (1 − ω_k²dt²/4) |φ_k|² ]

(with the normalization of `H`), which differs from `H` by a term of
order `dt²` (the computational-physics book, §3.4.1, constructs such shadow
Hamiltonians in general). As the field moves, energy passes between
`|v_k|²` and `|φ_k|²`, which `H̃` weights slightly differently from `H`.
That is the wobble: `H` oscillates because `H̃` is constant.

**Example 2.19** (Leapfrog solves a modified dispersion relation). The
program runs the packet with `λ = 0` and compares the result with two
closed forms built by FFT: every mode rotated by `θ` per step (the leapfrog
prediction), and every mode rotated by the exact lattice `ω t` (the exact
solution of the lattice equation). It also tracks `H̃`:

```text
--- Example 2.19: Leapfrog solves a modified dispersion relation
lambda = 0, dt = 0.02, t = 20; the packet's central mode k0 = 2:
  continuum   omega = sqrt(k0^2 + m^2)                 = 2.236068
  lattice     omega = sqrt(m^2 + (2/a)^2 sin^2(k0 a/2)) = 2.233089
  leapfrog    theta/dt, cos theta = 1 - dt^2 omega^2/2  = 2.233274
  max |phi - leapfrog closed form| < 1e-10
  max |phi - exact lattice solution| = 4.62e-03 (phase error)
  energy        E: max |E(t) - E(0)|/E(0)      = 1.15e-04
  shadow energy  : max |H~(t) - H~(0)|/H~(0)   < 1e-13
```

The leapfrog field is the leapfrog closed form to rounding: the integrator
makes no error *within its own dispersion relation*. Relative to the exact
lattice solution, the error is a phase error of `4.6 × 10⁻³` after 1000
steps, growing linearly in time, like a clock that runs slightly fast but
never loses its swing. The lattice lowers `ω` from `2.236068` to
`2.233089`; the time step raises it back to `2.233274`. The shadow energy
is constant to rounding, while `E` wobbles by `1.15 × 10⁻⁴`.

#### The CFL Bound

`cos θ = 1 − dt²ω²/2` defines a real angle only if `dt ω ≤ 2`. For a larger
step, the eigenvalues of the step matrix are real, with product 1, and one
of them has magnitude `|c| + √(c² − 1) > 1`, where `c = 1 − dt²ω²/2 < −1`: the
mode grows exponentially, flipping sign every step. The fastest mode
decides. On the lattice it is the zone-edge mode with
`ω_max = √(m² + 4/a²)`, so leapfrog is stable only for

    dt < 2/ω_max ≈ a.

This is the Courant–Friedrichs–Lewy (CFL) condition: in one step, a signal
may not travel further than one lattice spacing. The cutoff of [§2.2.2](#222-normal-modes-and-the-lattice-dispersion-relation)
returns as a constraint on the time step. Refine the lattice and the time
step must shrink with it.

**Example 2.20** (The CFL bound). For `a = 0.1`, `m = 1`, the program kicks
a single site of a 64-site ring (which excites every mode, the zone edge
included) and runs 400 steps just below and just above the bound:

```text
--- Example 2.20: The CFL bound
a = 0.1, m = 1: omega_max = sqrt(m^2 + 4/a^2) = 20.0250, stable for dt < 2/omega_max = 0.09988
  single-site kick, 400 steps: dt = 0.0995 -> max|phi| = 0.2448;  dt = 0.1005 -> 5.421e+36
  growth per step at dt = 0.1005: measured 1.25055, predicted |c| + sqrt(c^2 - 1) = 1.25056 (c = -1.025100)
```

A step 0.4% below the bound gives bounded motion; a step 0.6% above it
gives an amplitude of `10³⁶` after 400 steps, growing per step by the
eigenvalue of the step matrix. The instability belongs to the integrator,
not to the physics.

#### Exercises

**Exercise 2.18.** Find the highest frequency of the lattice field with
`a = 0.1` and `m = 1`. Use the leapfrog map's eigenvalues to show that the
integrator is stable only for `dt < 2/ω_max`, and give that bound. What is
the bound for `a = 0.05`?

<details><summary>Answer</summary>

`ω_max = √(m² + 4/a²) = √401 = 20.025` at the zone edge `k = π/a`. A mode
rotates by `θ` per step with `cos θ = 1 − dt²ω²/2`, which is real only if
`dt ω ≤ 2`. So `dt < 0.09988`. The program finds bounded motion at
`dt = 0.0995` and exponential growth at `dt = 0.1005`. For `a = 0.05`,
`ω_max = √1601` and `dt < 0.049984`: halving `a` halves the allowed step.

</details>

**Exercise 2.19.** Predict the energy wobble of Example 2.18 at
`dt = 0.005`, then run it.

<details><summary>Answer</summary>

Second order: a quarter of the `dt = 0.01` value,
`3.8338 × 10⁻⁵/4 = 9.584 × 10⁻⁶`. The run gives `9.587 × 10⁻⁶`.

</details>

**Exercise 2.20.** The phase error of Example 2.19 comes from
`θ/dt − ω ≈ ω³dt²/24`. Estimate the phase drift of the central mode at
`t = 20`, and predict the error at `dt = 0.01`.

<details><summary>Answer</summary>

`ω³dt² t/24 = 2.233³ × 4 × 10⁻⁴ × 20/24 = 3.7 × 10⁻³` radians, the same order
as the measured `4.6 × 10⁻³` on a packet whose peak height is of order 1
(the small change of group velocity, which shifts the envelope, adds to
it). Every part of the error scales as `dt²`, so halving `dt` quarters
it: the program finds `1.156 × 10⁻³` at `dt = 0.01`, a ratio of 4.001.

</details>

### 2.4.2 The Maxwell Field and the Belinfante Tensor

For scalars, Noether's recipe gave a symmetric `T^{μν}` whose `T^{00}` is
the energy density. For the electromagnetic field it does neither, and the
reason teaches what the theorem does and does not determine.

#### The Canonical Tensor of the Maxwell Field

The Maxwell field is the four-potential `A_μ = (A⁰, −A)`, with field
strength `F_{μν} = ∂_μA_ν − ∂_νA_μ` and Lagrangian `ℒ = −¼F_{μν}F^{μν}`
(Heaviside–Lorentz units;
[§8.1.1](08-photons.md#811-maxwells-equations-from-a-lagrangian) derives
Maxwell's equations from it). With `F^{i0} = E^i` and `F^{ij} = −ε^{ijk}B^k`,
`ℒ = ½(E² − B²)`. The field equation `∂_μF^{μν} = 0` contains Gauss's and
Ampère's laws in vacuum. Each component `A_λ` is a field, and
`∂ℒ/∂(∂_μA_λ) = −F^{μλ}`, so the recipe of [§2.3.2](#232-energy-and-momentum-the-canonical-tensor), summed over `λ`, gives

    T_c^{μν} = −F^{μλ} ∂^νA_λ + ¼ g^{μν} F_{αβ}F^{αβ}.

`qft.em_canonical_stress_tensor(dA)` evaluates it from the gradient matrix
`dA[μ, ν] = ∂_μA_ν`. Three things are wrong with it. It contains `∂A`, not
only `F`, so it changes under a gauge transformation `A → A + ∂Λ`, which
leaves `E` and `B` and all physics unchanged. It is not symmetric. And its
energy density is not `½(E² + B²)`: working it out gives
`T_c^{00} = ½(E² + B²) + E·∇A⁰`.

**Example 2.21** (The canonical Maxwell tensor). Uniform crossed fields
`E = x̂`, `B = ŷ` come from the potential `A⁰ = −E·x`, `A = ½B × x`, which
`qft.em_gradient_for_fields` turns into `dA`. The program evaluates `T_c`,
then repeats with the gauge function `Λ = 0.7tx`:

```text
--- Example 2.21: The canonical Maxwell tensor
uniform E = x^, B = y^; gauge A0 = -E.x, A = B x x/2
  canonical: T00 = +0.000, T03 = +0.500, T30 = +0.000, max|T - T^T| = 0.500
  after A -> A + d(0.7 t x): T00 = +0.700, T03 = +0.500, T30 = +0.700
  fields from F: E = (1, 0, 0), B = (0, 1, 0);  (E^2 + B^2)/2 = 1.000
```

A field with energy density 1 is assigned zero energy density, because
`E·∇A⁰ = −1` here. The momentum density `T_c^{03} = 0.5` differs from the
energy flux `T_c^{30} = 0`, though with `c = 1` they must be equal. The gauge
change moves `A⁰` to `−0.3x` and the energy density to `0.7`, with no change
in any field. The totals `∫T_c^{0ν}d³x` are still right for fields that
fall off at infinity, since the extra pieces are total divergences, but the
local densities are meaningless.

#### Belinfante's Improvement

Exercise 2.13 showed that a current can be changed by a term that is
conserved identically. For a tensor, add `∂_λK^{λμν}` with `K`
antisymmetric in `λμ`: then `∂_μ∂_λK^{λμν} = 0` and the charges
`∫d³x ∂_λK^{λ0ν} = ∫d³x ∂_iK^{i0ν}` are surface terms. Noether's theorem fixes
`T^{μν}` only up to such terms. Belinfante (1940) chose `K^{λμν} = F^{μλ}A^ν`.
Then, using `∂_λF^{μλ} = 0` on shell,

    ∂_λ(F^{μλ}A^ν) = F^{μλ}∂_λA^ν,
    T^{μν} = T_c^{μν} + F^{μλ}∂_λA^ν = F^{μλ}(∂_λA^ν − ∂^νA_λ) + ¼g^{μν}F² = F^{μλ}F_λ^{ ν} + ¼g^{μν}F_{αβ}F^{αβ}.

The potential has disappeared: only `F` is left, so the tensor is gauge
invariant. It is symmetric, and its trace is
`F^{μλ}F_{λμ} + F² = −F² + F² = 0`. Its components are the familiar ones,

    T^{00} = ½(E² + B²),     T^{0i} = (E × B)^i,

the energy density and the Poynting vector. `qft.em_belinfante_stress_tensor`
evaluates it. Think of the canonical tensor as a correct bank total with
the money assigned to the wrong branches; the improvement moves the money
between branches without changing the total.

**Example 2.22** (The Belinfante tensor). The same fields, both gauges,
and a check that the improvement accounts for the difference,
`T^{00} − T_c^{00} = −∇·(A⁰E)`. Finally a random gradient `dA` (seed 2) tests
all four properties at once:

```text
--- Example 2.22: The Belinfante tensor
  Belinfante: T00 = +1.000, T03 = +1.000, T30 = +1.000, max|T - T^T| = 0.000, trace = +0.000
  after the gauge change: max |T_B change| < 1e-14
  T00(Belinfante) - T00(canonical) = 1.000;  -div(A0 E) = 1.000
  random gradient (seed 2): T00 = (E^2 + B^2)/2, T0i = (E x B)_i, traceless, symmetric: True
```

The energy density, momentum density and energy flux are all 1, in any
gauge, and the difference from the canonical value is the divergence
term.

#### Why Symmetry Matters: Angular Momentum and Gravity

Is the improvement cosmetic, since the totals were right anyway? No.
Lorentz invariance supplies six more conserved currents, those of rotations
and boosts,

    M^{μνρ} = x^ν T^{μρ} − x^ρ T^{μν},

whose charges are the angular momentum (`ν, ρ` spatial) and the boost
charge, which says that the centre of energy moves at constant velocity
(`ν = 0`). Differentiating, with `∂_μx^ν = δ^ν_μ` and `∂_μT^{μν} = 0`,

    ∂_μ M^{μνρ} = T^{νρ} − T^{ρν}.

Angular momentum is conserved with this `M` only if `T` is symmetric.
Gravity gives a second reason: in general relativity its source is a
symmetric tensor, and the energy density it sees must be local and gauge
invariant. For the Dirac field of [Chapter 7](07-dirac-field.md) the canonical tensor is again
not symmetric, and the same construction combines orbital and spin angular
momentum into one conserved total.

**Example 2.23** (Angular momentum needs a symmetric tensor). For the
uniform crossed fields `T` is constant, and the program computes
`∂_μM^{μνρ}` by differences:

```text
--- Example 2.23: Angular momentum needs a symmetric tensor
d_mu M^{mu nu rho} for the uniform crossed fields (nonzero entries):
  canonical : (nu,rho) = (0,3): +0.500; (nu,rho) = (3,0): -0.500
  Belinfante: all zero
```

With the canonical tensor, the boost current `M^{μ03}` has a source of
strength 0.5 everywhere: the centre of energy would not move uniformly.
With the Belinfante tensor every component of `M` is conserved.

#### Exercises

**Exercise 2.21.** Show that the Belinfante term changes the energy density
by `T^{00} − T_c^{00} = −∇·(A⁰E)` on shell, and check this against
Example 2.22.

<details><summary>Answer</summary>

For `μ = ν = 0`, `∂_λ(F^{0λ}A⁰) = ∂_i(F^{0i}A⁰) = −∇·(A⁰E)`. In the example,
`A⁰E = −x x̂` and `−∇·(A⁰E) = 1`, which is `1 − 0`, the Belinfante minus the
canonical `T^{00}`.

</details>

**Exercise 2.22.** Derive `T_c^{00} = ½(E² + B²) + E·∇A⁰`, and use it to
explain the value `0.7` after the gauge change of Example 2.21.

<details><summary>Answer</summary>

`T_c^{00} = −F^{0i}∂^0A_i + ½(B² − E²)`, since `¼F_{αβ}F^{αβ} = ½(B² − E²)`.
With `F^{0i} = −E^i` and `A_i = −A^i`, the first term is `−E·∂_tA`, and
`∂_tA = −E − ∇A⁰` gives `E² + E·∇A⁰`. Adding, `½(E² + B²) + E·∇A⁰`. After the
gauge change, `A⁰ → A⁰ + ∂_tΛ = −0.3x`, so `E·∇A⁰ = −0.3` and
`T_c^{00} = 1 − 0.3 = 0.7`.

</details>

**Exercise 2.23.** Show that a traceless `T^{μν}` gives `T^{00} = Σ_i T^{ii}`,
and interpret this for radiation: what is the pressure of an isotropic gas
of photons with energy density `u`?

<details><summary>Answer</summary>

`g_{μν}T^{μν} = T^{00} − Σ_iT^{ii} = 0`. For an isotropic gas `T^{ii} = p`
for each `i`, so `u = 3p` and `p = u/3`, the pressure of black-body radiation. A
traceless tensor is the mark of a theory without a mass scale.

</details>

## Further reading

- E. Noether, *Invariante Variationsprobleme*, Nachrichten von der
  Gesellschaft der Wissenschaften zu Göttingen, 1918.
- F. J. Belinfante, *On the current and the density of the electric
  charge, the energy, the linear momentum and the angular momentum of
  arbitrary fields*, Physica, 1940.
- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field
  Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge
  University Press, 2014.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University
  Press, 1995.
- H. Goldstein, C. Poole and J. Safko, *Classical Mechanics*, 3rd ed.,
  Addison-Wesley, 2002.
- E. Hairer, C. Lubich and G. Wanner, *Geometric Numerical Integration*,
  2nd ed., Springer, 2006.
