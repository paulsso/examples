# Chapter 8 — Spin One-Half

In 1922 Walther Gerlach and Otto Stern sent a beam of silver atoms through the gap of a specially shaped magnet and looked at where the atoms landed. Classical physics predicted a smeared band. They found two separate spots. The experiment shows that a property of an atom can take only two values, even though its classical counterpart would be continuous. That property is the electron's *spin*, and its state space has just two dimensions. Every state is a pair of complex numbers, and every observable is a 2×2 matrix. Yet this small system contains the whole structure of quantum mechanics: superposition, incompatible observables, measurement that disturbs, unitary evolution, and one feature with no classical counterpart at all, a state vector that changes sign when the system is turned through a full circle.

Spin one-half is also the most useful quantum system in technology. It is the magnetic resonance of every MRI scanner and of electron spin resonance spectroscopy. It is the qubit of quantum computing in its plainest form. It decides how electrons fill atomic shells, which is the subject of the last chapter of this book. Its mathematics is the one that Chapter 7 developed for an abstract two-level system, now attached to a physical arrow in space.

After this chapter you will be able to:

- explain the Stern–Gerlach result and why it forces a two-dimensional state space;
- build the spin operators `S = (ħ/2)σ` from the Pauli matrices and use their algebra: products, commutators, anticommutators and the identity `(a·σ)(b·σ) = (a·b) + iσ·(a × b)`;
- place any spin state on the Bloch sphere, and compute the probability of each outcome along any axis, for pure states and for mixtures;
- analyse chains of Stern–Gerlach magnets, where one measurement erases what an earlier one established;
- follow Larmor precession in a magnetic field, write any rotation of a spinor as `e^{−iϑ n̂·σ/2}`, and see why a rotation by `2π` multiplies the state by `−1`;
- compute the precession frequencies that set the scale of electron spin resonance, NMR and MRI.

Chapter 7 introduced kets, the spectral theorem and the driven two-level system. This chapter gives that two-level system its most important physical form. Chapter 9 shows that spin is one member of a family: any three operators with the commutators found here are an angular momentum, and spin one-half is the smallest member with a nonzero value. Chapter 12 joins two spins into entangled states. Spin operators are in units of `ħ` here, as in the course module (`qm.spin_operators()` with its default `hbar = 1`). Laboratory quantities (fields in tesla, frequencies in hertz) are in SI. The module functions are `spin_operators`, `spin_state`, `bloch_vector`, `spin_projector`, `spin_rotation`, `gyromagnetic_ratio` and `larmor_frequency` in `qm.py`. The program `book/examples/ch08.py` prints and checks every number below, and the notebook `notebooks/ch08-spin.ipynb` draws the Bloch sphere, the precession and the measurement statistics.

## 8.1 Stern–Gerlach and the Two-State Space

This sub chapter starts from the experiment. Section 8.1.1 computes what a magnet does to a magnetic atom and compares the classical prediction with what Gerlach and Stern saw. Section 8.1.2 turns the two spots into a two-dimensional complex vector space and builds the three spin operators from nothing more than the results of Stern–Gerlach experiments along different axes.

### 8.1.1 The Stern–Gerlach Experiment

A magnet can push on an atom only if the atom carries a magnetic moment and the field is not uniform. This section sets up the force, estimates its size for a silver atom, and then compares the classical prediction with the result.

#### Magnetic Moments in a Field Gradient

A small current loop, or any object that behaves like one, has a *magnetic moment* `μ`, a vector that points along the loop's axis. In a magnetic field `B` it has the energy

    U = −μ·B.

The energy is lowest when the moment points along the field, which is why a compass needle swings to the north. In a *uniform* field the energy does not depend on position, so there is no net force, only a torque `μ × B` that turns the moment. A net force needs a field whose strength changes from place to place: `F = −∇U = ∇(μ·B)`. Suppose the field points mainly along `z` and grows along `z`. Then only the `z` components matter, and the force is

    F_z = μ_z ∂B_z/∂z.

A moment that points up the gradient (`μ_z > 0`) is pulled toward the strong field, and one that points down is pushed toward the weak field. A compass needle behaves the same way near the pole of a bar magnet: aligned with the field, it is drawn in; turned around, it is repelled. The force measures `μ_z`. A magnet with a strong gradient is therefore an instrument that sorts atoms by the `z` component of their moment.

Stern and Gerlach used neutral silver atoms. Neutrality matters, because a charged particle in a magnetic field feels the Lorentz force `qv × B`, which would swamp the tiny force on the moment. Silver is a good choice for a second reason. It has 47 electrons. Forty-six of them sit in closed shells whose angular momenta and moments cancel in pairs, and the last one occupies an `s` orbital, which has no orbital angular momentum. Whatever moment the atom has therefore belongs to that single outer electron. Today we know that this moment has the size `μ_z = (|g_e|/2) μ_B ≈ 1.00116 μ_B`, where `μ_B = eħ/(2m_e) = 9.274 × 10⁻²⁴ J/T` is the *Bohr magneton* and `g_e = −2.0023` is the electron's *g-factor* (Sub chapter 8.4 explains both).

**Example 8.1** (Deflection of a silver atom). Take illustrative values on the scale of the original apparatus: a gradient `∂B_z/∂z = 1000 T/m` (10 T/cm), a magnet `L = 3.5 cm` long, and atoms from an oven moving at `v = 500 m/s`. The force is constant, so the atom falls sideways like a ball in a uniform gravitational field: the time in the magnet is `t = L/v`, and the deflection at the exit is `z = ½(F/m)t²`. The program uses the CODATA value of `μ_B` and the mean atomic mass of silver, 107.8682 u, and checks the closed form against a step-by-step (velocity Verlet) integration of `m z̈ = F`:

```text
--- Example 8.1: Deflection of a silver atom
mu_z = 9.2848e-24 J/T   force = 9.2848e-21 N   acceleration = 5.1836e+04 m/s^2
time in magnet = 70.0 us   deflection = +/-0.1270 mm   splitting = 0.2540 mm
```

The force is about `10⁻²⁰ N`, yet it accelerates the atom at more than five thousand times `g`, because the atom is so light. In the 70 μs it spends in the magnet the atom moves sideways by an eighth of a millimetre. The two possible signs of `μ_z` give two traces a quarter of a millimetre apart, small but easy to see on a collector plate. A real apparatus adds a drift region after the magnet, in which the atoms keep their sideways velocity and the separation grows further.

#### Two Spots, Not a Band

What should the pattern on the plate look like? The atoms leave a hot oven with their moments pointing in random directions, all directions equally likely. Classically `μ_z = |μ| cos θ`, where `θ` is the angle between the moment and the `z` axis, and every value between `−|μ|` and `+|μ|` should occur.

The distribution of `cos θ` for random directions is *uniform*. This is Archimedes' hat-box theorem: a band of a sphere between two horizontal planes has the same area as the matching band of the circumscribed cylinder, so equal slices of height `z = cos θ` hold equal areas, and equal numbers of randomly pointing arrows. The magnet maps `μ_z` linearly to a deflection, so the classical prediction is a band of uniform density, from `−0.127 mm` to `+0.127 mm` in Example 8.1.

One might worry that the torque `μ × B` turns the moments as they fly through the magnet. It does: each moment precesses around the field direction (Section 8.4.1 works this out). Precession about `z` changes the `x` and `y` components but leaves `μ_z` unchanged. So the classical sorting argument stands, and the band stays a band.

**Example 8.2** (A classical band against two quantum spots). The program draws 100,000 random directions for classical moments and sorts them into five equal bins of `μ_z/|μ|`. It then simulates a spin-½ beam, in which each atom gives `+1` or `−1` with probability ½ each:

```text
--- Example 8.2: A classical band against two quantum spots
100000 atoms; fraction landing in five equal bins of mu_z/|mu| from -1 to +1:
  classical (isotropic):  0.1991  0.2020  0.2000  0.1989  0.2000
  quantum (spin 1/2):     0.5007  0.0000  0.0000  0.0000  0.4993
  fraction with |mu_z| < |mu|/2: classical 0.5000, quantum 0.0000
```

The classical histogram is flat to within its statistical noise, about `0.0013` per bin. Half the classical atoms land in the inner half of the band. The quantum beam leaves the middle completely empty and piles every atom into the two outer bins. Gerlach and Stern saw the second pattern. They read it at the time as confirming the "space quantization" of the old quantum theory, as the title of their paper says. The real origin of the moment of a silver atom, the electron's spin, was proposed three years later.

#### Spin as Intrinsic Angular Momentum

In 1925 Uhlenbeck and Goudsmit proposed that the electron carries an intrinsic angular momentum, its *spin* `S`, and a magnetic moment proportional to it. Its component along any axis takes only two values,

    S_z = +ħ/2   or   S_z = −ħ/2.

"Intrinsic" means that it belongs to the particle itself, like its charge and mass, and is not the motion of anything around anything. The word *spin* suggests a tiny rotating ball, and the picture is useful for remembering that a spin has a direction and a magnetic moment. It cannot be taken literally. A classical sphere small enough to be an electron would need its surface to move faster than light to carry `ħ/2`, and no experiment has found any size for the electron at all.

Why two spots and not three? Chapter 9 shows that any angular momentum with quantum number `j` has `2j + 1` possible components along an axis, `m = −j, …, j` in steps of one. Orbital angular momentum has integer `j = ℓ`, so it gives an odd number of spots: 1, 3, 5, …. Two spots require `2j + 1 = 2`, so `j = ½`. The electron is a spin-½ particle, and so are the proton, the neutron and the quarks. The length of the spin vector is not `ħ/2` but `√(s(s + 1)) ħ`, a formula that Section 8.2.1 derives for `s = ½`. Since the component along `z` is only `ħ/2`, the vector can never point exactly along the axis. In the semiclassical *vector model* it lies on a cone around `z` with half-angle `arccos(m/√(j(j + 1)))`. The module computes this angle as `vector_model_angle(l, m)`, a Chapter 9 function that works equally well for half-integer `j`.

**Example 8.3** (The length of a spin-1/2 vector). The program builds the angular-momentum matrices of Chapter 9 for `j = ½, 1, 3/2`, finds the eigenvalue of `J²` numerically, and compares the cone angle from `vector_model_angle` with the angle computed from the largest eigenvalue of `J_z` and the eigenvalue of `J²`:

```text
--- Example 8.3: The length of a spin-1/2 vector
 j    spots 2j+1   |J|/hbar    cone angle for m = j (deg)
 0.5      2        0.866025    54.7356
 1.0      3        1.414214    45.0000
 1.5      4        1.936492    39.2315
```

A spin-½ vector has length `√3/2 ħ = 0.866 ħ` and leans at `54.7356°` from the axis, the angle whose cosine is `1/√3`. Larger `j` lets the vector lean closer to the axis, and as `j → ∞` the angle goes to zero, the classical limit in which an angular momentum can point anywhere. Spin one-half is the opposite extreme, as far from classical as an angular momentum can be. Take the cone with a grain of salt: Section 8.2.1 shows that `S_x`, `S_y` and `S_z` cannot all have definite values at once, so the "vector on a cone" is a picture of the uncertainty, not of a hidden definite direction.

#### Exercises

**Exercise 8.1.** In the apparatus of Example 8.1, what gradient separates the two spots by 1 mm at the magnet exit? With the original gradient of 1000 T/m, what is the splitting for slower atoms, at 250 m/s?

<details><summary>Answer</summary>

The deflection `z = μ_z G L²/(2mv²)` is linear in the gradient `G` and goes as `1/v²`. A 1 mm splitting needs `G = 1000 T/m × (1/0.2540) = 3937 T/m`. Halving the speed quadruples the deflection, giving a splitting of `4 × 0.2540 = 1.016 mm`. Because the oven emits a spread of speeds, real spots are smeared along `z` by this `1/v²` dependence, but they never merge into a single band.

</details>

**Exercise 8.2.** For classical moments pointing in random directions, what fraction of atoms has `|μ_z| > 0.9 |μ|`? Why does the precession of each moment about the field not change the classical prediction?

<details><summary>Answer</summary>

`cos θ` is uniform on `[−1, 1]`, so the fraction is the length of `[−1, −0.9] ∪ [0.9, 1]` divided by 2, which is `0.1`. The sample of Example 8.2 gives `0.1010`, within its statistical error. Precession about `z` rotates the transverse components of `μ` but keeps `μ_z` fixed, so each atom feels a constant force and the uniform band survives. Quantum mechanically every atom has `|μ_z| = |μ_z|_max`, so the answer is 1.

</details>

**Exercise 8.3.** A beam of hydrogen atoms in their ground state also splits into two. The ground state of hydrogen has orbital angular momentum `ℓ = 0` (Chapter 10). Why does this experiment, more cleanly than the silver one, show that the moment cannot come from orbital motion?

<details><summary>Answer</summary>

An orbital angular momentum `ℓ` gives `2ℓ + 1` spots, always an odd number, and `ℓ = 0` gives a single undeflected spot. Two spots from an atom with no orbital angular momentum at all must come from an intrinsic angular momentum with `2s + 1 = 2`. (The hydrogen version was done by Phipps and Taylor in 1927.)

</details>

### 8.1.2 Spinors and the Pauli Matrices

The two spots tell us how many independent states there are. This section builds the vector space, then uses further Stern–Gerlach experiments, along `x` and along `y`, to work out the matrices of `S_x`, `S_y` and `S_z`. The construction shows that complex numbers are not a mathematical convenience in quantum mechanics: the experiments demand them.

#### The State Space ℂ²

A Stern–Gerlach magnet along `z` has two outputs, and an atom taken from the upper output and sent through a second `z` magnet always comes out of the upper output again. So there are two states that the `z` measurement can tell apart with certainty. Such states are orthogonal: they are eigenvectors of a Hermitian operator with distinct eigenvalues (Chapter 3). A measurement with two distinct outcomes, and no further structure, needs a two-dimensional space. Call the two states

    |↑⟩ = |+z⟩ = (1, 0)ᵀ,      |↓⟩ = |−z⟩ = (0, 1)ᵀ,

with `S_z|↑⟩ = +(ħ/2)|↑⟩` and `S_z|↓⟩ = −(ħ/2)|↓⟩`. By the superposition principle every combination

    |ψ⟩ = a|↑⟩ + b|↓⟩ = (a, b)ᵀ,      |a|² + |b|² = 1,

is also a state. A column of two complex numbers that represents a spin state is called a *spinor*. The Born rule of Chapter 3 gives the outcome probabilities of a `z` measurement as `P(↑) = |a|²` and `P(↓) = |b|²`, and the mean value is

    ⟨S_z⟩ = (ħ/2)(|a|² − |b|²).

It may seem odd to describe an arrow in three-dimensional space with a two-dimensional vector. The reason is that the spinor does not list the components of the spin; it lists the *amplitudes* for the two outcomes of one particular measurement. The directions in space come back in a subtler way, through the phases of `a` and `b`, as Section 8.3.1 shows.

**Example 8.4** (Probabilities from a spinor). Take `|ψ⟩ = (3, 4i)/5`. Its norm is `9/25 + 16/25 = 1`, so it is a valid state. The probabilities are `9/25 = 0.36` for up and `16/25 = 0.64` for down, the mean is `(ħ/2)(0.36 − 0.64) = −0.14ħ`, and since `S_z² = ħ²/4` for every state, the spread is `ΔS_z = √(1/4 − 0.14²) ħ = 0.48ħ`. The program computes the mean and spread with the module's `expectation` and `operator_spread` from Chapter 3:

```text
--- Example 8.4: Probabilities from a spinor
psi = (3, 4i)/5: norm 1.000000
P(up) = 0.360000   P(down) = 0.640000   <S_z> = -0.140000 hbar   Delta S_z = 0.480000 hbar
```

The factor `i` on the second component changes none of these numbers: a `z` measurement sees only the magnitudes `|a|` and `|b|`. The phase is not idle, though. Example 8.14 shows that it decides where in the horizontal plane the spin points.

#### Building S_x and S_y from Experiment

Now turn the magnet so that its gradient points along `x`. Again there are two spots, so `S_x` also has eigenvalues `±ħ/2`. Send the `|+z⟩` output of a first magnet into an `x` magnet: half of the atoms go each way. By symmetry the `|−z⟩` beam also splits half and half. So the state `|+x⟩` must have equal-magnitude overlaps with `|↑⟩` and `|↓⟩`:

    |+x⟩ = (|↑⟩ + e^{iα}|↓⟩)/√2.

Only the relative phase `α` is undetermined. Choosing `α = 0` amounts to choosing which horizontal direction we call `x`, so it is a convention. The state `|−x⟩` must be orthogonal to `|+x⟩`, which fixes it as `(|↑⟩ − |↓⟩)/√2`. The spectral theorem of Chapter 7 then builds the operator from its eigenvalues and eigenvectors:

    S_x = (ħ/2)(|+x⟩⟨+x| − |−x⟩⟨−x|) = (ħ/2) [[0, 1], [1, 0]].

Next the `y` axis. A `|+y⟩` state must split half and half in a `z` magnet *and* half and half in an `x` magnet. The first condition gives `|+y⟩ = (|↑⟩ + e^{iβ}|↓⟩)/√2`. The second requires

    |⟨+x|+y⟩|² = |1 + e^{iβ}|²/4 = (1 + cos β)/2 = 1/2,

so `cos β = 0` and `β = ±π/2`. No real choice of `β` works: with real amplitudes there is room for only two mutually unbiased directions, `z` and `x`. The third direction of space needs the imaginary unit. Taking `β = +π/2` makes `x`, `y`, `z` a right-handed set (Exercise 8.5 shows what the other choice does), and gives

    |±y⟩ = (|↑⟩ ± i|↓⟩)/√2,      S_y = (ħ/2) [[0, −i], [i, 0]].

Together with `S_z = (ħ/2) [[1, 0], [0, −1]]` these are `S = (ħ/2)σ`, with the three **Pauli matrices** (Pauli 1927)

    σ_x = [[0, 1], [1, 0]],   σ_y = [[0, −i], [i, 0]],   σ_z = [[1, 0], [0, −1]].

The module stores them as `qm.SIGMA_X`, `qm.SIGMA_Y`, `qm.SIGMA_Z`, collected in the tuple `qm.PAULI`, with the identity `qm.SIGMA_0`, and `spin_operators` returns `(ħ/2)σ`:

```python
def spin_operators(hbar=1.0):
    """(S_x, S_y, S_z) = (ħ/2)(σ_x, σ_y, σ_z) as 2×2 complex matrices."""
    return tuple(0.5 * hbar * s for s in PAULI)
```

The six states `|±x⟩`, `|±y⟩`, `|±z⟩` form three bases with a special property: a state from one basis gives completely random results in either of the other two. Think of three questions about a person, chosen so that knowing the answer to any one of them tells you nothing at all about the other two. Bases with this property are called *mutually unbiased*. They are why the BB84 quantum key distribution scheme of Bennett and Brassard can detect an eavesdropper who guesses the wrong basis.

**Example 8.5** (Six states on three axes). The program tabulates all overlaps `|⟨a|b⟩|²` between the six states, then rebuilds `S_x` and `S_y` from their eigenvectors by the spectral theorem and compares them with `spin_operators`:

```text
--- Example 8.5: Six states on three axes
|<a|b>|^2      +z     -z     +x     -x     +y     -y
      +z    1.00   0.00   0.50   0.50   0.50   0.50
      -z    0.00   1.00   0.50   0.50   0.50   0.50
      +x    0.50   0.50   1.00   0.00   0.50   0.50
      -x    0.50   0.50   0.00   1.00   0.50   0.50
      +y    0.50   0.50   0.50   0.50   1.00   0.00
      -y    0.50   0.50   0.50   0.50   0.00   1.00
S_x built from |+-x>: [[0.00 0.50] [0.50 0.00]]
S_y built from |+-y>: [[0, -0.5i], [+0.5i, 0]]
```

The table has three 2×2 identity blocks on the diagonal, one for each axis, and ½ everywhere else. The program checks that both rebuilt operators equal `spin_operators()` to `10⁻¹⁵`. Every entry of the table was fixed by experiment, and the matrices followed with no further assumption.

#### Eigenvalues ±ħ/2 Along Every Axis

Space has no preferred direction, so a magnet along any unit vector `n̂ = (sin θ cos φ, sin θ sin φ, cos θ)` should also give two spots, at `±ħ/2`. The operator for the spin component along `n̂` is `S·n̂ = (ħ/2) n̂·σ`, with

    n̂·σ = n_x σ_x + n_y σ_y + n_z σ_z = [[cos θ, e^{−iφ} sin θ], [e^{iφ} sin θ, −cos θ]].

Its trace is 0 and its determinant is `−cos²θ − sin²θ = −1`. The characteristic polynomial of a 2×2 matrix is `λ² − (trace)λ + det`, here `λ² − 1`, so the eigenvalues are `±1` for every axis. The theory passes the symmetry test. The eigenvector for `+1` is

    |n̂+⟩ = (cos(θ/2), e^{iφ} sin(θ/2))ᵀ.

To check the first row, `cos θ cos(θ/2) + sin θ sin(θ/2) = cos(θ − θ/2) = cos(θ/2)`, by the cosine difference formula. The second row works the same way. The module's `spin_state` returns exactly this vector:

```python
def spin_state(theta, phi):
    return np.array([np.cos(theta / 2), np.exp(1j * phi) * np.sin(theta / 2)])
```

Notice the half angles. At `θ = 0` the state is `|↑⟩`. At `θ = π`, the south pole, it is `(0, e^{iφ})`, which is `|↓⟩` up to a phase. Sweeping the direction through 180° sweeps the spinor through only 90° in its own space, from one basis vector to the orthogonal one. Section 8.3.1 returns to this halving, which is the root of the sign change under a full rotation.

**Example 8.6** (Eigenvalues ±ħ/2 along any axis). For three axes the program diagonalizes `S·n̂` numerically with `numpy.linalg.eigh` and compares the `+ħ/2` eigenvector with `spin_state(θ, φ)`. Eigenvectors are defined only up to a phase (the gauge freedom of Chapter 7), so the comparison uses the phase-independent `|⟨v₊|n̂+⟩|`:

```text
--- Example 8.6: Eigenvalues +-hbar/2 along any axis
axis n                          eigenvalues of S.n     |<v+|spin_state>|
  z                       (0.0000, 0.0000, 1.0000)   -0.500000 +0.500000   1.000000
  (1,1,1)/sqrt3           (0.5774, 0.5774, 0.5774)   -0.500000 +0.500000   1.000000
  theta=1.1, phi=0.7      (0.6816, 0.5741, 0.4536)   -0.500000 +0.500000   1.000000
```

Every axis gives `±ħ/2`, and the overlap 1 confirms that `spin_state` is the eigenvector, whatever phase the solver happened to attach to it. There is nothing special about `z` except that we chose it for the basis.

#### Exercises

**Exercise 8.4.** Normalize `(1 + i, 2)` and find `P(↑)`, `P(↓)` and `⟨S_z⟩`.

<details><summary>Answer</summary>

`|1 + i|² + |2|² = 2 + 4 = 6`, so the state is `(1 + i, 2)/√6`. Then `P(↑) = 2/6 = 1/3`, `P(↓) = 2/3`, and `⟨S_z⟩ = (ħ/2)(1/3 − 2/3) = −ħ/6`.

</details>

**Exercise 8.5.** Suppose we had chosen `β = −π/2`, so `|+y⟩ = (|↑⟩ − i|↓⟩)/√2`. Build `S_y` from its eigenvectors and compute `[S_x, S_y]`. What has changed physically?

<details><summary>Answer</summary>

The new `S_y` is the negative of the old one, and `[S_x, S_y] = −iħS_z` instead of `+iħS_z`. Nothing measurable has changed; we have relabelled `y` as `−y`, which turns the right-handed frame `(x, y, z)` into a left-handed one. The convention `β = +π/2` is chosen so that the commutators take the right-handed form `[S_x, S_y] = iħS_z` shared by orbital angular momentum `L = r × p`. The program checks the sign.

</details>

**Exercise 8.6.** Find the eigenvector of `n̂·σ` with eigenvalue `−1`, and show that it equals `spin_state(π − θ, φ + π)`, the `+` state of the opposite direction `−n̂`.

<details><summary>Answer</summary>

It must be orthogonal to `|n̂+⟩ = (cos(θ/2), e^{iφ} sin(θ/2))`, so up to a phase it is `(sin(θ/2), −e^{iφ} cos(θ/2))`. With `θ' = π − θ` and `φ' = φ + π`, `spin_state` gives `(cos(θ'/2), e^{iφ'} sin(θ'/2)) = (sin(θ/2), −e^{iφ} cos(θ/2))`, the same vector, and `(θ', φ')` is the direction `−n̂`. Spin down along `n̂` is spin up along `−n̂`.

</details>

## 8.2 The Pauli Algebra

The three Pauli matrices multiply in a remarkably tidy way. This sub chapter works out their products, commutators and anticommutators, shows that spin obeys the commutation rules of an angular momentum, and derives the identity that turns any function of `n̂·σ`, in particular the rotation operator, into a two-term formula.

### 8.2.1 Products, Commutators and Anticommutators

All the algebra of spin follows from one multiplication table. This section writes it down, reads off the commutators and anticommutators, and shows that the Pauli matrices with the identity form a basis for every 2×2 matrix.

#### The Product Rule

Multiply the matrices directly. Each squares to the identity, `σ_x² = σ_y² = σ_z² = 1`, and two different ones give the third times `±i`:

    σ_x σ_y = iσ_z,   σ_y σ_z = iσ_x,   σ_z σ_x = iσ_y,
    σ_y σ_x = −iσ_z,  σ_z σ_y = −iσ_x,  σ_x σ_z = −iσ_y.

The *Levi-Civita symbol* `ε_ijk` packs the six lines into one. It is `+1` when `(i, j, k)` is a cyclic order of `(x, y, z)`, `−1` for the anticyclic orders, and `0` when two indices are equal. With it, and the Kronecker delta `δ_ij` (1 if `i = j`, else 0),

    σ_i σ_j = δ_ij 1 + i ε_ijk σ_k,

with a sum over `k` understood. The rule has a famous ancestor. In 1843 Hamilton invented the *quaternions*, numbers built from three units `i`, `j`, `k` with `i² = j² = k² = ijk = −1`. The matrices `−iσ_x`, `−iσ_y`, `−iσ_z` obey exactly these rules, so the Pauli algebra is the quaternion algebra in matrix form. Quaternions are still used to represent rotations in computer graphics and spacecraft attitude control, and Sub chapter 8.4 shows why: the same algebra describes rotations of spinors.

**Example 8.7** (Nine products, exactly). The program checks all nine products against the rule, using the Levi-Civita symbol built from permutation signs:

```text
--- Example 8.7: Nine products, exactly
max |sigma_i sigma_j - delta_ij - i eps_ijk sigma_k| over the 9 products: 0.0e+00
sigma_x sigma_y = [[+1i, 0], [0, -1i]] = i sigma_z
```

The deviation is exactly zero, not merely small. Every entry of a Pauli matrix is `0`, `±1` or `±i`, and products and sums of such numbers are computed in floating point without any rounding. This makes the Pauli algebra one of the few places in numerical physics where an equality test with `==` is the right test.

#### Commutators: Spin Is an Angular Momentum

Subtract the two orders of a product. The `δ` term is symmetric in `i` and `j` and cancels, while `ε_ijk` changes sign and doubles:

    [σ_i, σ_j] = 2i ε_ijk σ_k,   so   [S_i, S_j] = iħ ε_ijk S_k.

This is the same set of commutators that orbital angular momentum `L = r × p` inherits from `[x, p] = iħ`, as Chapter 9 shows. Chapter 9 also turns the logic around: any three Hermitian operators with these commutators are called an angular momentum, and everything about their spectrum follows from the commutators alone. Spin is the case `j = ½`. The total spin squared is

    S² = S_x² + S_y² + S_z² = (ħ²/4)(1 + 1 + 1) = (3/4)ħ² · 1,

which is `s(s + 1)ħ²` with `s = ½`. Every spinor is an eigenvector of `S²` with the same eigenvalue: all electrons have the same amount of spin.

| | orbital `L` | spin `S` |
|---|---|---|
| origin | motion of a particle about a point | intrinsic to the particle |
| commutators | `[L_i, L_j] = iħ ε_ijk L_k` | `[S_i, S_j] = iħ ε_ijk S_k` |
| quantum number | `ℓ = 0, 1, 2, …` | `s = ½` for the electron |
| components along an axis | `2ℓ + 1` values | 2 values, `±ħ/2` |
| state space | functions on the sphere | `ℂ²` |
| magnitude | `√(ℓ(ℓ + 1)) ħ` | `√3/2 ħ` |

The commutator also says something about measurement. By Chapter 3, operators that do not commute have no complete set of common eigenvectors. No spinor is an eigenvector of both `S_x` and `S_z`, so no spin can have a sharp value along `x` and along `z` at the same time. Sub chapter 8.3 watches this incompatibility at work in chains of magnets.

**Example 8.8** (Spin commutators and S^2). With `S = spin_operators()` (`ħ = 1`), the program forms the three cyclic commutators with the module's `commutator` and the sum of squares, and checks that Chapter 9's `angular_momentum_matrices(0.5)` gives the same three matrices:

```text
--- Example 8.8: Spin commutators and S^2
[S_x,S_y] - iS_z, [S_y,S_z] - iS_x, [S_z,S_x] - iS_y: max entries 0.0e+00, 0.0e+00, 0.0e+00
S^2 = 0.75 * 1 (off-diagonal 0.0e+00);  s(s+1) for s = 1/2: 0.75
```

Again the results are exact: the entries of `S` are `0`, `±½` and `±i/2`, and halves are exact in binary. The agreement with `angular_momentum_matrices(0.5)` is not a coincidence of notation. That function builds the matrices from the ladder operators of Chapter 9 with no reference to Pauli, and lands on `σ/2`.

#### Anticommutators, Traces and a Basis

Adding the two orders instead of subtracting keeps the `δ` term and cancels the `ε` term:

    {σ_i, σ_j} = σ_iσ_j + σ_jσ_i = 2δ_ij 1.

Distinct Pauli matrices *anticommute*. Two further facts follow at once. Each Pauli matrix is traceless, and the product rule gives `Tr(σ_iσ_j) = 2δ_ij`, because the identity has trace 2 and the `σ_k` term has trace 0. So the four matrices `1, σ_x, σ_y, σ_z` are orthogonal under the inner product `⟨A, B⟩ = Tr(A†B)/2`. Four orthogonal matrices in the four-dimensional space of 2×2 matrices form a basis, and every 2×2 matrix can be written as

    M = a₀ 1 + a·σ,      a₀ = Tr(M)/2,   a_i = Tr(σ_i M)/2.

`M` is Hermitian exactly when all four coefficients are real. Then `M − a₀` is `|a|` times `â·σ`, whose eigenvalues are `±1`, so the eigenvalues of `M` are `a₀ ± |a|` and its eigenvectors are `|â±⟩`. This is a strong statement: **every two-level Hamiltonian is a spin in a magnetic field**. The constant `a₀` shifts both levels, and the vector `a` plays the role of the field. Chapter 7's driven two-level system is exactly this, with `H = (ħ/2)(Ωσ_x + Δσ_z)`, so `a = (ħ/2)(Ω, 0, Δ)`. Section 8.4.1 uses the picture to read Rabi's formula off a sphere.

**Example 8.9** (Expanding a Hermitian 2x2 matrix in Pauli matrices). The program takes `M = random_hermitian(2, seed=3)` from Chapter 7, extracts the four coefficients by traces, rebuilds `M`, and compares `a₀ ± |a|` with a numerical eigensolver and with Chapter 7's `two_level_energies`:

```text
--- Example 8.9: Expanding a Hermitian 2x2 matrix in Pauli matrices
M = random_hermitian(2, seed=3):  a0 = +0.736575, a = (-1.068783, -0.902194, 1.304344)
max |M - (a0 + a.sigma)| = below 1e-15
a0 -/+ |a| = -1.175902, +2.649051;  eigvalsh: -1.175902, +2.649051
```

The expansion is exact to rounding, and the eigenvalues need only a square root. The splitting `2|a| = 3.824953` depends only on the length of the "field", not on its direction, which is the rotational symmetry of Section 8.1.2 again.

#### Exercises

**Exercise 8.7.** Show that `σ_xσ_yσ_z = i·1`, and that `−iσ_x`, `−iσ_y`, `−iσ_z` satisfy Hamilton's rules `i² = j² = k² = ijk = −1`.

<details><summary>Answer</summary>

`σ_xσ_y = iσ_z`, so `σ_xσ_yσ_z = iσ_z² = i`. With `I = −iσ_x` and so on, `I² = −σ_x² = −1`, and `IJK = (−i)³σ_xσ_yσ_z = i · i = −1`. The program checks `σ_xσ_yσ_z = i` exactly.

</details>

**Exercise 8.8.** Derive `Tr(σ_iσ_j) = 2δ_ij` from the product rule, and use it to prove the coefficient formula `a_i = Tr(σ_iM)/2`.

<details><summary>Answer</summary>

`Tr(σ_iσ_j) = δ_ij Tr 1 + iε_ijk Tr σ_k = 2δ_ij`, since each `σ_k` is traceless. Multiply `M = a₀ + Σ_j a_jσ_j` by `σ_i` and take the trace: `Tr(σ_iM) = a₀ Tr σ_i + Σ_j a_j Tr(σ_iσ_j) = 2a_i`. Taking the trace of `M` itself gives `a₀ = Tr M/2` the same way.

</details>

**Exercise 8.9.** Write `M = [[2, 1 − i], [1 + i, 0]]` as `a₀ + a·σ` and find its eigenvalues without solving a quadratic.

<details><summary>Answer</summary>

In general `M = [[a₀ + a_z, a_x − ia_y], [a_x + ia_y, a₀ − a_z]]`. Matching entries gives `a₀ = 1`, `a_z = 1`, `a_x = 1`, `a_y = 1`. So `|a| = √3` and the eigenvalues are `1 ± √3`, that is `2.732051` and `−0.732051`.

</details>

### 8.2.2 Vectors Dotted into σ

Physics rarely asks about `σ_x` alone. It asks about the spin along some axis, `n̂·σ`, or about a field in some direction, `B·σ`. This section derives the identity for the product of two such combinations and uses it to compute the exponential of `n̂·σ`, which is the operator that rotates a spinor.

#### The Identity (a·σ)(b·σ) = (a·b) + iσ·(a × b)

Let `a` and `b` be ordinary real vectors. Expand the product with the product rule:

    (a·σ)(b·σ) = Σ_ij a_i b_j σ_iσ_j = Σ_ij a_i b_j (δ_ij + i ε_ijk σ_k)
               = (a·b) 1 + i σ·(a × b),

since `Σ_ij ε_ijk a_i b_j` is the `k` component of the cross product. The dot product of ordinary vectors survives as the symmetric part, and the cross product as the antisymmetric part. The identity holds only when the components of `a` and `b` commute with `σ` and with each other; for operator-valued vectors such as `L` there are extra terms.

Two cases matter most. With `a = b = n̂`, a unit vector, the cross product vanishes and

    (n̂·σ)² = 1.

This is the shortest proof that `n̂·σ` has eigenvalues `±1`: if `n̂·σ v = λv`, then `v = λ²v`. With `a ⟂ b` the dot product vanishes and the product is `i` times the spin along `a × b`. So `σ_x` and `σ_y` anticommute because the `x` and `y` axes are perpendicular.

**Example 8.10** (The vector identity with random vectors). For `a = (1, 2, 0)` and `b = (0, 1, 3)` the identity predicts `a·b = 2`, `a × b = (6, −3, 1)`, and so `(a·σ)(b·σ) = 2 + i(6σ_x − 3σ_y + σ_z)`. The program checks this exactly, and then for five pairs of random Gaussian vectors:

```text
--- Example 8.10: The vector identity with random vectors
a = (1, 2, 0), b = (0, 1, 3): a.b = 2, a x b = (6, -3, 1)
(a.sigma)(b.sigma) = [[2+1i, -3+6i], [+3+6i, 2-1i]]
five random pairs: identity holds to 1e-14: True
```

Read the matrix through the identity. The diagonal is `2 ± i`, the dot product plus `i` times the `z` component of the cross product. Above the diagonal stands `i(6 + 3i) = −3 + 6i`, below it `i(6 − 3i) = 3 + 6i`. A product of two Hermitian matrices is not Hermitian in general, and the imaginary part on the diagonal shows it: `(a·σ)(b·σ)` is Hermitian only when the cross product vanishes, that is, when the two vectors are parallel.

#### Functions of n̂·σ and the Rotation Operator

Because `(n̂·σ)² = 1`, the matrix `n̂·σ` behaves like a number whose square is 1. Any power series in it collapses. For the exponential,

    e^{−iϑ n̂·σ/2} = Σ_k (−iϑ/2)^k (n̂·σ)^k / k!
                  = [Σ_even (−iϑ/2)^k / k!] 1 + [Σ_odd (−iϑ/2)^k / k!] n̂·σ
                  = cos(ϑ/2) 1 − i sin(ϑ/2) n̂·σ.

This is Euler's formula `e^{iα} = cos α + i sin α` in disguise. There the imaginary unit squares to `−1`; here `−i n̂·σ` does, and the series splits into cosine and sine in the same way. The spectral theorem of Chapter 7 gives the same result by a second route. `n̂·σ` has eigenvalues `±1` with projectors `P_± = (1 ± n̂·σ)/2`, so any function is `f(n̂·σ) = f(1)P₊ + f(−1)P₋`. With `f(λ) = e^{−iϑλ/2}`, the cosine and sine appear again.

Section 8.4.2 shows that this operator rotates a spin by the angle `ϑ` about the axis `n̂`, and calls it `R(ϑ, n̂)`. The module's `spin_rotation` implements the closed form:

```python
def spin_rotation(angle, axis):
    n = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    return np.cos(angle / 2) * SIGMA_0 - 1j * np.sin(angle / 2) * _n_sigma(n)
```

Note the normalization of `axis`: the identity `(n̂·σ)² = 1` holds only for unit vectors, and an unnormalized axis would silently give a matrix that is not unitary.

**Example 8.11** (The rotation operator against expm). The program compares `spin_rotation` about `(1, 1, 0)/√2` with `scipy.linalg.expm`, which computes the matrix exponential by an entirely different method (Padé approximation with scaling and squaring), at three angles:

```text
--- Example 8.11: The rotation operator against expm
rotation about (1,1,0)/sqrt2:  angle   R_00 = cos(angle/2)   max |R - expm|
                              0.5pi    +0.707107             < 1e-14
                              2.0pi    -1.000000             < 1e-14
                              4.0pi    +1.000000             < 1e-14
```

Both routes agree to `10⁻¹⁴`. The middle line deserves a second look. At `ϑ = 2π`, a full turn, the operator is `cos π · 1 = −1`, not `+1`. Only at `4π` does it return to the identity. Sub chapter 8.4 shows that this is not an artefact of a formula but a physical fact.

#### Uncertainty Relations for Spin

Robertson's inequality from Chapter 3 bounds the spreads of any two observables by their commutator, `ΔA ΔB ≥ ½|⟨[A, B]⟩|`. For two spin components it reads

    ΔS_x ΔS_y ≥ (ħ/2) |⟨S_z⟩|.

Unlike the bound `Δx Δp ≥ ħ/2`, the right-hand side depends on the state. For a spin pointing along `x` it is zero, and indeed `ΔS_x = 0` there. The spreads themselves are simple. Since `S_x² = ħ²/4` for every state, `(ΔS_x)² = ħ²/4 − ⟨S_x⟩²`, and for a state pointing along `n̂` the mean spin is `⟨S⟩ = (ħ/2)n̂` (proved in Section 8.3.1). So

    ΔS_x = (ħ/2)√(1 − n_x²),   ΔS_y = (ħ/2)√(1 − n_y²),   bound = (ħ/4)|n_z|.

**Example 8.12** (Robertson's bound for spin). The program evaluates both sides with the module's `operator_spread` and `robertson_bound` for three states, with `ħ = 1`, and checks them against the closed forms above:

```text
--- Example 8.12: Robertson's bound for spin
state                      Delta S_x  Delta S_y  product   bound |<S_z>|/2
  |+z>                     0.500000   0.500000   0.250000  0.250000
  |+x>                     0.000000   0.500000   0.000000  0.000000
  theta=60 deg, phi=0.4    0.301552   0.470708   0.141943  0.125000
```

For `|+z⟩` the bound is saturated: neither `S_x` nor `S_y` is known at all, and their spreads are as large as possible. For `|+x⟩` the spin along `x` is sharp and the bound is trivially zero. The tilted state lies in between and satisfies the inequality with room to spare. Compare the free Gaussian packet of Chapter 3, which saturates `Δx Δp ≥ ħ/2`: here the minimum-uncertainty states are the ones whose Bloch vector lies in a coordinate plane containing `z` (Exercise 8.12).

#### Exercises

**Exercise 8.10.** Prove `(a·σ)(b·σ) = (a·b) + iσ·(a × b)` from the product rule, and use it to show that `R(ϑ₁, n̂)R(ϑ₂, n̂) = R(ϑ₁ + ϑ₂, n̂)`.

<details><summary>Answer</summary>

The first part is the expansion at the start of this section. For the second, write `c_k = cos(ϑ_k/2)`, `s_k = sin(ϑ_k/2)`. Then `(c₁ − is₁ n̂·σ)(c₂ − is₂ n̂·σ) = c₁c₂ − s₁s₂(n̂·σ)² − i(s₁c₂ + c₁s₂) n̂·σ`. With `(n̂·σ)² = 1` the angle-addition formulas turn this into `cos((ϑ₁ + ϑ₂)/2) − i sin((ϑ₁ + ϑ₂)/2) n̂·σ`. The program checks `R(0.7)R(1.9) = R(2.6)` about `(1, 2, 3)`.

</details>

**Exercise 8.11.** Compute `R(π, x̂)|↑⟩`. Which result of Chapter 7 is this?

<details><summary>Answer</summary>

`R(π, x̂) = cos(π/2) − i sin(π/2)σ_x = −iσ_x`, and `−iσ_x|↑⟩ = −i|↓⟩`. The spin is flipped completely, up to a phase. In Chapter 7's language this is a π pulse: a resonant drive `H = (ħΩ/2)σ_x` applied for `Ωt = π` produces exactly `e^{−iπσ_x/2}` and inverts the population.

</details>

**Exercise 8.12.** For which directions `n̂` does the state `|n̂+⟩` saturate `ΔS_x ΔS_y ≥ (ħ/2)|⟨S_z⟩|`? Check with `θ = 60°`, `φ = 0`.

<details><summary>Answer</summary>

Equality requires `(1 − n_x²)(1 − n_y²) = n_z² = 1 − n_x² − n_y²`, which simplifies to `n_x² n_y² = 0`. So the Bloch vector must lie in the `xz` plane or the `yz` plane. For `θ = 60°`, `φ = 0`: `n_x = √3/2`, `n_y = 0`, and both sides equal `ħ²/8 = 0.125` (with `ħ = 1`).

</details>

## 8.3 The Bloch Sphere and Measurement

A spinor is two complex numbers, but a spin is an arrow. This sub chapter makes the connection exact: every spin state is a point on a sphere, the Bloch sphere, and the probability of every measurement outcome is a statement about angles on that sphere. It then follows beams through chains of magnets, where the geometry explains results that sound paradoxical in words.

### 8.3.1 Every Spinor Points Somewhere

Section 8.1.2 found that the `+` eigenvector of `n̂·σ` is `(cos(θ/2), e^{iφ} sin(θ/2))`. This section shows the converse: every spinor has this form, so every spin state is "spin up" along some direction.

#### Two Real Parameters

A spinor `(a, b)` has four real numbers in it. Normalization removes one. A second is the overall phase: `e^{iγ}(a, b)` gives the same probabilities for every measurement, because every probability has the form `|⟨χ|ψ⟩|²`, so Chapter 7 treats a state as a *ray*, a vector up to a phase. Use the phase to make `a` real and non-negative. Two real parameters remain, and they can be written as

    |ψ⟩ = cos(θ/2) |↑⟩ + e^{iφ} sin(θ/2) |↓⟩,     0 ≤ θ ≤ π,  0 ≤ φ < 2π.

The magnitudes are fixed by `θ` and the *relative* phase between the two components is `φ`. Two real parameters with these ranges are the polar and azimuthal angles of a point on a sphere. The half angles are what make the ranges work: as `θ` runs from 0 to π, `cos(θ/2)` runs from 1 to 0, covering every possible split of probability between up and down exactly once.

Read the sphere as a globe. The north pole is `|↑⟩` and the south pole `|↓⟩`. The angle `θ` is the colatitude, so the latitude says how much of the state is up and how much down: `P(↑) = cos²(θ/2)`. The equator holds the equal superpositions `(|↑⟩ + e^{iφ}|↓⟩)/√2`, and the longitude `φ` is their relative phase. The meridian of Greenwich, `φ = 0`, crosses the equator at `|+x⟩`; 90° east is `|+y⟩`, 180° is `|−x⟩`, and 270° is `|−y⟩`. The relative phase that a `z` measurement cannot see is the longitude, and an `x` or `y` measurement reads it.

**Example 8.13** (A state at theta = 60 degrees). The program takes `θ = 60°`, `φ = 0.4 rad`, and checks that `P(↑) = cos²(30°) = 3/4`, that the state is the `+1` eigenvector of `n̂·σ`, and that its Bloch vector, defined next, is `n̂`:

```text
--- Example 8.13: A state at theta = 60 degrees
|n+> = (0.866025, 0.460530+0.194709i)
P(S_z = +hbar/2) = 0.750000;  Bloch vector (0.797662, 0.337246, 0.500000)
n = (sin th cos ph, sin th sin ph, cos th) = (0.797662, 0.337246, 0.500000)
```

The state sits at 30° north latitude. A `z` measurement gives up three times in four, even though the arrow is tilted by 60° from the axis, not by 45° or less. Probability is not proportional to the angle; it is `cos²` of half the angle.

#### The Bloch Vector ⟨σ⟩

The direction of a state can be read off from the expectation values of the three Pauli matrices. For `|ψ⟩ = (a, b)`,

    ⟨σ_x⟩ = a*b + b*a = 2 Re(a*b),
    ⟨σ_y⟩ = −i a*b + i b*a = 2 Im(a*b),
    ⟨σ_z⟩ = |a|² − |b|².

The vector `r = ⟨σ⟩` is the *Bloch vector* of the state, named after Felix Bloch, who used it to describe nuclear magnetization. Substituting `a = cos(θ/2)`, `b = e^{iφ} sin(θ/2)` and using `2 sin(θ/2)cos(θ/2) = sin θ` and `cos²(θ/2) − sin²(θ/2) = cos θ` gives

    ⟨σ⟩ = (sin θ cos φ, sin θ sin φ, cos θ) = n̂.

The mean spin is `⟨S⟩ = (ħ/2)n̂`: a spin prepared "up along `n̂`" has its average pointing along `n̂`, as it should. The vector has unit length for every pure state. The module's `bloch_vector` computes the three expectation values directly, and it accepts a density matrix as well as a spinor, which Section 8.3.2 needs:

```python
def bloch_vector(state):
    return np.array([expectation(s, state).real for s in PAULI])
```

**Example 8.14** (Reading a spinor's direction). Return to `(3, 4i)/5` from Example 8.4. With `a = 3/5` and `b = 4i/5`, `a*b = 12i/25`, so `⟨σ_x⟩ = 0`, `⟨σ_y⟩ = 24/25 = 0.96`, and `⟨σ_z⟩ = 9/25 − 16/25 = −0.28`. The program compares `bloch_vector` with these hand formulas, extracts `θ` and `φ`, and checks that `spin_state(θ, φ)` is the same ray:

```text
--- Example 8.14: Reading a spinor's direction
psi = (3, 4i)/5: Bloch vector (0.000000, 0.960000, -0.280000), length 1.000000
theta = 106.260205 deg, phi = 90.000000 deg;  |<spin_state(theta, phi)|psi>| = 1.000000
```

The state points almost along `+y`, tipped 16° below the equator. The factor `i` in the second component, invisible to a `z` measurement, is what put it at longitude 90° rather than 0°. Change it to `4/5` and the same state would point along `+x` instead, tipped by the same angle.

#### Antipodes Are Orthogonal

How similar are two spin states? The overlap of states along `n̂` and `m̂` follows from the Bloch vector. Write the projector onto `|m̂+⟩` as `(1 + m̂·σ)/2` (Section 8.3.2 derives this). Then

    |⟨m̂+|n̂+⟩|² = ⟨n̂+| (1 + m̂·σ)/2 |n̂+⟩ = (1 + m̂·n̂)/2 = cos²(Θ/2),

where `Θ` is the angle between the two directions on the sphere. Two consequences need to be said plainly, because they contradict a natural first guess.

- Orthogonal states are **antipodal**, not perpendicular. `|⟨m̂+|n̂+⟩|² = 0` needs `Θ = 180°`. Spin up and spin down along `z` are orthogonal vectors in `ℂ²` but opposite points on the sphere.
- Perpendicular axes give overlap ½, not 0. The states `|+z⟩` and `|+x⟩` are 90° apart on the sphere and 45° apart in Hilbert space.

The map from Hilbert space to the sphere doubles every angle. This is the half angle of `spin_state` seen from the other side, and it is the reason `Θ/2` appears in every probability.

**Example 8.15** (Antipodes are orthogonal). The program draws four pairs of random directions (seeded), computes the overlaps of the spinors with `spin_state`, and compares with `cos²(Θ/2)`. It then takes one direction and its antipode:

```text
--- Example 8.15: Antipodes are orthogonal
angle between n and m (deg)   |<n+|m+>|^2   cos^2(angle/2)
         62.8845               0.727893      0.727893
         94.5117               0.460669      0.460669
        157.2935               0.038753      0.038753
         80.0080               0.586755      0.586755
        180.0000               0.000000      0.000000   (antipodal pair)
```

The overlap falls smoothly from 1 at `Θ = 0` to 0 at `Θ = 180°`. Near 90° it is close to ½, and the two states are as different as two states can be while still sharing half their probability.

#### Exercises

**Exercise 8.13.** Which spinor has Bloch vector `(0, −1, 0)`? Check your answer against the table of Example 8.5.

<details><summary>Answer</summary>

`θ = 90°`, `φ = 270°`, so `(1, e^{i3π/2})/√2 = (1, −i)/√2 = |−y⟩`. It is orthogonal to `|+y⟩` (antipodal) and has overlap ½ with all four `x` and `z` states, as the table shows.

</details>

**Exercise 8.14.** Show that multiplying a spinor by `e^{iγ}` leaves its Bloch vector unchanged, but multiplying only its second component by `e^{iγ}` rotates the Bloch vector by `γ` about `z`.

<details><summary>Answer</summary>

`⟨σ_i⟩ = ψ†σ_iψ` is unchanged when `ψ → e^{iγ}ψ`, because the phase and its conjugate cancel. Multiplying `b` alone by `e^{iγ}` sends `a*b → e^{iγ}a*b`, which rotates the complex number `⟨σ_x⟩ + i⟨σ_y⟩ = 2a*b` by the angle `γ` and leaves `⟨σ_z⟩ = |a|² − |b|²` alone: a rotation about `z`. Section 8.4.1 shows that a field along `z` does exactly this, continuously in time.

</details>

**Exercise 8.15.** Derive `|⟨m̂+|n̂+⟩|² = (1 + m̂·n̂)/2` without the projector, using `⟨n̂+|σ|n̂+⟩ = n̂`. Two spin states have `|⟨m̂+|n̂+⟩|² = 0.9`. What is the angle between their Bloch vectors?

<details><summary>Answer</summary>

`|⟨m̂+|n̂+⟩|² = ⟨n̂+|m̂+⟩⟨m̂+|n̂+⟩`, and `|m̂+⟩⟨m̂+|` is the matrix with eigenvalue 1 on `|m̂+⟩` and 0 on `|m̂−⟩`, which is `(1 + m̂·σ)/2`; its expectation in `|n̂+⟩` is `(1 + m̂·n̂)/2` by the Bloch-vector result. (Without naming the projector: expand `|n̂+⟩` in the basis `|m̂±⟩`, and note that `⟨m̂·σ⟩ = P₊ − P₋ = 2P₊ − 1`.) For 0.9: `cos²(Θ/2) = 0.9` gives `Θ = 2 arccos(√0.9) = 36.8699°`.

</details>

### 8.3.2 Measuring Along an Arbitrary Axis

A Stern–Gerlach magnet along `n̂` asks one question: is the spin up or down along `n̂`? This section writes that question as a pair of projectors, follows the statistics of repeated measurements, and extends the Bloch picture to beams that are not in any single spin state.

#### Projectors (1 ± n̂·σ)/2

By the spectral theorem, `n̂·σ = P₊ − P₋`, where `P_±` project onto the eigenvectors with eigenvalues `±1`. Completeness gives `P₊ + P₋ = 1`. Adding and subtracting the two equations:

    P_± = (1 ± n̂·σ)/2.

The Born rule then gives the probability of each outcome for a state with Bloch vector `r`,

    P(±n̂) = ⟨ψ|P_±|ψ⟩ = (1 ± n̂·r)/2,

and after a `+` outcome the state is `P₊|ψ⟩/‖P₊|ψ⟩‖ = |n̂+⟩`. A magnet is a filter if we block one output: the beam that passes is `P₊|ψ⟩`, its intensity is reduced by `‖P₊|ψ⟩‖²`, and its spin now points along `n̂` whatever it did before. The module's `spin_projector` returns `P₊`:

```python
def spin_projector(theta, phi):
    return 0.5 * (SIGMA_0 + _n_sigma(_polar_unit(theta, phi)))
```

**Example 8.16** (The projector onto '+' along n). For `θ = 1.1`, `φ = 0.7` the program checks that `P₊` equals `|n̂+⟩⟨n̂+|` built from `spin_state`, that it has the algebra of a projector, and that it gives the right probability for `|+z⟩`:

```text
--- Example 8.16: The projector onto '+' along n
n at theta = 1.1, phi = 0.7:  Tr P = 1.000000, eigenvalues 0.000000, 1.000000
P^2 = P, P = P^dagger, P_+ + P_- = 1, P_+ P_- = 0: all to 1e-15: True
P(+n) for |+z> = <+z|P|+z> = 0.726798;  cos^2(theta/2) = 0.726798
```

The eigenvalues 0 and 1 are the two answers a filter can give: blocked or passed. Trace 1 means it passes exactly one dimension of the two.

#### The cos²(Θ/2) Law and Its Statistics

Quantum mechanics predicts the probability, not the individual outcome. A `|+z⟩` atom sent into a magnet at `Θ = 90°` is a fair coin; at `Θ = 45°` it is a coin biased to land `+` 85% of the time. If `N` identically prepared atoms pass through, the number `k` of `+` outcomes follows the binomial distribution, with mean `Np` and standard deviation `√(Np(1 − p))`. Only the long-run fraction `k/N` tends to `p = cos²(Θ/2)`.

**Example 8.17** (Counting particles at five analyzer angles). The program simulates 1000 atoms at each of five angles, drawing each outcome with a seeded random number generator (`np.random.default_rng(0)`), and compares the counts with `N cos²(Θ/2)`:

```text
--- Example 8.17: Counting particles at five analyzer angles
1000 particles prepared |+z> per angle
  angle (deg)   P(+) = cos^2(angle/2)   count '+'   expected +- std
         0       1.000000                 1000       1000.0 +-  0.0
        45       0.853553                  858        853.6 +- 11.2
        90       0.500000                  519        500.0 +- 15.8
       120       0.250000                  260        250.0 +- 13.7
       180       0.000000                    0          0.0 +-  0.0
```

At 0° and 180° the outcome is certain and there is no noise at all. In between, every count lies within 1.2 standard deviations of its expectation, which is what honest data look like. The notebook repeats this at thirteen angles and draws the counts over the curve `cos²(Θ/2)`. Note the asymmetry with classical intuition: classically, a moment along `z` has a definite projection `cos Θ` on the analyzer axis, while here each atom gives a full `+ħ/2` or a full `−ħ/2`, and only the *average*, `(ħ/2)(2cos²(Θ/2) − 1) = (ħ/2) cos Θ`, matches the classical projection.

#### Mixed States Inside the Ball

The atoms leaving the oven of Section 8.1.1 are not in any spinor state. Every spinor points somewhere and would give `+` with certainty along its own axis, while the oven beam gives ½ along every axis. Such a beam is a *mixture*: each atom is in some pure state, but we only know the probabilities `p_k` of the states `|ψ_k⟩`. It is described by the *density matrix*

    ρ = Σ_k p_k |ψ_k⟩⟨ψ_k|,      P(outcome) = Tr(ρ P).

Any 2×2 Hermitian matrix with trace 1 can be written, by Section 8.2.1, as

    ρ = (1 + r·σ)/2,

with Bloch vector `r = Tr(ρσ)`. Positivity of the probabilities requires `|r| ≤ 1`. Pure states lie on the surface of the sphere, mixtures fill the inside of the ball, and the completely unpolarized beam, `ρ = 1/2`, sits at the centre. The probability of `+` along `n̂` is still `(1 + n̂·r)/2`, so a shorter Bloch vector means less predictable outcomes along every axis. The *purity* `Tr ρ² = (1 + |r|²)/2` is 1 for a pure state and ½ at the centre.

A mixture and a superposition are different things, and the difference is a standard source of confusion:

| | 50/50 mixture of `|+z⟩` and `|−z⟩` | superposition `(|+z⟩ + |−z⟩)/√2` |
|---|---|---|
| each atom is | up or down, we don't know which | in one definite state, `|+x⟩` |
| Bloch vector | `0` (centre of the ball) | `(1, 0, 0)` (surface) |
| `P(+z)` | ½ | ½ |
| `P(+x)` | ½ | 1 |
| purity `Tr ρ²` | ½ | 1 |

Along `z` the two cannot be told apart; along `x` they differ completely. Density matrices are developed fully in a second course; here they settle what the oven beam is.

**Example 8.18** (Unpolarized and partially polarized beams). The program builds the 50/50 mixture of `|±z⟩` and the 50/50 mixture of `|±x⟩`, an 80/20 mixture of `|±z⟩`, and the pure state `|+x⟩`, and computes Bloch vectors with `bloch_vector` and purities:

```text
--- Example 8.18: Unpolarized and partially polarized beams
50/50 mix of |+-z> vs 50/50 mix of |+-x>: same rho = 1/2 to 1e-15: True
beam                           Bloch vector r               |r|        Tr rho^2
  50/50 mix of |+z>, |-z>      (0.000000, 0.000000, 0.000000) 0.000000   0.500000
  80/20 mix of |+z>, |-z>      (0.000000, 0.000000, 0.600000) 0.600000   0.680000
  superposition |+x>           (1.000000, 0.000000, 0.000000) 1.000000   1.000000
unpolarized beam along a random axis: P(+) = 0.500000
```

The two 50/50 mixtures, prepared in physically different ways, have the same density matrix, so no experiment can distinguish them. The 80/20 beam has `r = 0.8 − 0.2 = 0.6` along `z` and purity `(1 + 0.36)/2 = 0.68`.

#### Exercises

**Exercise 8.16.** A spin prepared along `+z` is analyzed along an axis at 120° to `z`. What is the probability of `+`?

<details><summary>Answer</summary>

`cos²(120°/2) = cos²(60°) = 0.25`. The program confirms `0.250000`.

</details>

**Exercise 8.17.** In Example 8.17, 519 of 1000 atoms gave `+` at 90°. How many standard deviations is that from the expectation? Should it worry you?

<details><summary>Answer</summary>

The standard deviation is `√(1000 · ½ · ½) = 15.8`, so 519 is `19/15.8 = 1.2` standard deviations high. About 23% of runs deviate by at least that much in either direction, so it is entirely ordinary. A deviation of four or five standard deviations would suggest a misaligned magnet.

</details>

**Exercise 8.18.** A beam is a mixture of 70% `|+z⟩` and 30% `|+x⟩`. Find its Bloch vector, `|r|` and `P(+z)`. Is it pure?

<details><summary>Answer</summary>

`r = 0.7(0, 0, 1) + 0.3(1, 0, 0) = (0.3, 0, 0.7)`, because the Bloch vector is linear in `ρ`. Then `|r| = √0.58 = 0.761577 < 1`, so the beam is mixed, and `P(+z) = (1 + 0.7)/2 = 0.85`.

</details>

### 8.3.3 Sequential Stern–Gerlach Experiments

Put magnets in series and the rules of the last two sections produce results that sound impossible in words but are obvious on the sphere. This section follows three classic arrangements.

#### Three Magnets: z, x, z

Prepare a `+z` beam by blocking the lower output of a first `z` magnet. Pass it through an `x` magnet and keep only the `+x` output. Finally measure `z` again. Before the middle magnet the beam contains no `−z` atoms at all, and a second `z` magnet placed directly after the first would find none. With the `x` magnet in between, the chain of projectors gives

    ‖P_{−z} P_{+x} |+z⟩‖² = |⟨+x|+z⟩|² · |⟨−z|+x⟩|² = ½ · ½ = ¼.

A quarter of the original beam leaves the last magnet as `−z`.

**Example 8.19** (Three magnets: z, x, z). The program applies `spin_projector` along `+x`, then along `±z`, and compares with the direct `z → z` arrangement:

```text
--- Example 8.19: Three magnets: z, x, z
z+ -> x filter passes 0.5000; then z: +z 0.2500, -z 0.2500 of the original beam
z+ -> z analyzer directly: -z 0.0000
```

Adding a filter, which can only remove atoms, has *increased* the number of `−z` atoms from zero to a quarter of the beam.

#### Measurement Erases: Incompatible Observables

The explanation is that the `x` filter does not just select atoms; it prepares them. Whatever passes it is in the state `|+x⟩`, a point on the equator, and that state has forgotten that it came from the north pole. It is equally far from both poles and splits ½ : ½ in the final magnet. In the language of Section 8.2.1, `S_x` and `S_z` do not commute, so no state can carry sharp values of both, and gaining sharp information about `S_x` costs all the information about `S_z`. The probabilities along the chain multiply because each magnet acts on the state that the previous one left behind.

Classical optics has an exact analogue that can be done with three sheets of polarizing film. Polarized light passes a polarizer at angle `α` to its polarization with intensity `cos²α` (Malus's law). Crossed polarizers (0° and 90°) pass nothing, yet inserting a third one at 45° between them lets through `cos²45° · cos²45° = ¼`. Photon polarization is a two-state system too, and the dictionary between the two is simple: a polarizer at angle `α` corresponds to a spin axis at `2α`. Polarizations 90° apart are orthogonal, like spins 180° apart, and the sphere of polarization states (the Poincaré sphere) doubles angles just as the Bloch sphere does.

**Example 8.20** (Polarizers and spins compared). The program evaluates Malus's law for a photon polarized along 0° and the spin overlap `|⟨n̂(2α)+|+z⟩|²` at the doubled angle:

```text
--- Example 8.20: Polarizers and spins compared
analyzer angle    photon: cos^2(alpha)    spin axis 2*alpha: cos^2(alpha)
     0 deg            1.000000                   1.000000
    30 deg            0.750000                   0.750000
    45 deg            0.500000                   0.500000
    60 deg            0.250000                   0.250000
    90 deg            0.000000                   0.000000
polarizers 0 -> 45 -> 90 deg pass 0.2500 of the polarized light (0 without the middle one)
```

The columns agree at every angle, and the three-polarizer chain gives the same ¼ as the `z, x, −z` spin chain. The analogy is exact at the level of single photons, which is why polarized photons are a standard system for experiments on quantum measurement.

#### Turning a Beam Around with N Filters

Push the idea further. Place `N` filters whose axes step in equal angles `π/N` from `z` to `−z` in the `xz` plane, and keep the `+` output of each. Each step is a small turn of `π/N` on the sphere, so each filter passes `cos²(π/(2N))`, and the fraction that leaves the last one, now pointing along `−z`, is

    cos^{2N}(π/(2N)) ≈ 1 − π²/(4N)   →   1   as N → ∞.

The approximation comes from `ln cos x ≈ −x²/2`: the logarithm of the fraction is `2N · (−π²/(8N²)) = −π²/(4N)`. Many gentle measurements drag the spin around with almost no loss, while a single filter at `−z` blocks the whole beam. A sheepdog that nudges a flock a few degrees at a time can turn it right round; one that charges straight at it scatters it. The same mechanism, frequent measurement that pins a state to the measurement axis, is known as the quantum Zeno effect.

**Example 8.21** (Turning a beam around with N filters). The program multiplies `N` projectors from `spin_projector` and compares with the closed form and the large-`N` approximation:

```text
--- Example 8.21: Turning a beam around with N filters
   N   projector chain   cos^(2N)(pi/2N)   1 - pi^2/(4N)
   1      0.000000          0.000000          -1.467401
   2      0.250000          0.250000          -0.233701
   3      0.421875          0.421875          +0.177533
   9      0.759148          0.759148          +0.725844
  30      0.921010          0.921010          +0.917753
 100      0.975627          0.975627          +0.975326
```

Two filters reproduce the `z, x, −z` chain of Example 8.19. Three give `(3/4)³ = 27/64`. Nine already turn three quarters of the beam around, and a hundred lose less than 2.5%. The approximation is useless for small `N` but tracks the exact value to three decimal places by `N = 100`.

#### Exercises

**Exercise 8.19.** Take a `+z` beam through `N` filters whose axes step in equal angles from `z` to `−z` in the `xz` plane, keeping the `+` output each time. What fraction comes out of the last one? Evaluate it for `N = 9` and in the limit `N → ∞`. What does the beam give with no intermediate filters?

<details><summary>Answer</summary>

Each step passes `cos²(π/(2N))`, so the total is `cos^{2N}(π/(2N))`: `0.759148` for `N = 9`, and it tends to 1 because `cos^{2N}(π/(2N)) ≈ 1 − π²/(4N)` (for `N = 1000` it is `0.997536`). With no intermediate filters the `−z` output of a `+z` beam is exactly zero.

</details>

**Exercise 8.20.** A `+z` beam passes a filter along an axis at angle `Θ` in the `xz` plane and then a `z` magnet. Show that the `−z` output is `sin²Θ/4` of the original beam. Which `Θ` maximizes it?

<details><summary>Answer</summary>

The filter passes `cos²(Θ/2)`, and the filtered state gives `−z` with probability `cos²((π − Θ)/2) = sin²(Θ/2)`. The product is `(sin(Θ/2)cos(Θ/2))² = sin²Θ/4`, largest at `Θ = 90°` where it is ¼, the arrangement of Example 8.19.

</details>

**Exercise 8.21.** Suppose the `x` magnet of Example 8.19 is followed by a second, reversed magnet that recombines its two output beams into one, without any detector or block in either path. What fraction of the original beam then leaves the final `z` magnet as `−z`?

<details><summary>Answer</summary>

None. No measurement of `S_x` was made: nothing recorded which path an atom took, so the two amplitudes recombine coherently, `|+z⟩ = (|+x⟩ + |−x⟩)/√2`, and the state leaving the device is `|+z⟩` again. The `−z` output stays empty. What erases the `S_z` information is not the magnetic field but the selection or recording of one path. (Feynman's lectures discuss this "modified Stern–Gerlach apparatus" at length; a perfectly reversible one is very hard to build.)

</details>

## 8.4 Spin in a Magnetic Field

A spin with a magnetic moment does not just sit in a field. It turns about it, like a gyroscope. This sub chapter derives Larmor precession, identifies precession with rotation, and follows the rotation operator to the strangest fact of the chapter: a turn by 360° changes the sign of the state. It ends with the frequencies that every ESR spectrometer and MRI scanner is built around.

### 8.4.1 Larmor Precession

The energy of a moment in a field is `−μ·B`. For a spin, `μ` is proportional to `S`, and the Hamiltonian is a 2×2 matrix of the kind Section 8.2.1 diagonalized at a glance.

#### The Hamiltonian −μ·B

The magnetic moment of a spin is proportional to the spin itself,

    μ = γS,

with a constant `γ` called the *gyromagnetic ratio*. For a classical charge `q` of mass `m` in orbit, `γ = q/(2m)`. For a spin it is written `γ = gμ/ħ`, with a magneton `μ` (the Bohr magneton `μ_B = eħ/(2m_e)` for the electron, the nuclear magneton `μ_N = eħ/(2m_p)` for nucleons) and a dimensionless *g-factor*. The electron's `g` is `−2.0023`: negative because the electron's charge is negative, so its moment points opposite to its spin, and close to 2 rather than the classical 1. The proton's is `+5.5857` against `μ_N`.

In a field `B ẑ` the Hamiltonian is

    H = −μ·B = −γB S_z = ω₀ S_z,     ω₀ = −γB.

Its eigenstates are `|↑⟩` and `|↓⟩` with energies `±ħω₀/2`, and the splitting `ħ|ω₀| = |g|μB` is the Zeeman splitting of a spin. For the electron `γ < 0`, so `ω₀ > 0` and spin *down* has the lower energy: the moment, not the spin, lines up with the field.

**Example 8.22** (The Zeeman splitting of an electron spin). In 1 T the program converts the splitting to frequency, energy and temperature, and computes the thermal state `ρ = e^{−H/kT}/Z` at 300 K as a matrix exponential, reading the polarization from its Bloch vector:

```text
--- Example 8.22: The Zeeman splitting of an electron spin
electron in B = 1 T: f = 28.024951 GHz, Delta E = h f = 115.9019 ueV = 1.3450 K x k_B
at 300 K: <sigma_z> = -0.002242 (spin down favoured; tanh(DeltaE/2kT) = 0.002242)
```

A splitting of 116 μeV is tiny next to the thermal energy at room temperature, about 26 meV, so the two levels are almost equally occupied: the net polarization `tanh(ΔE/2kT)` is only 0.22%. Magnetic resonance works with this small excess, which is why its signals are weak and why sensitive spectrometers cool the sample or raise the field.

#### The Bloch Vector Precesses

The time evolution of Chapter 7 is `U(t) = e^{−iHt/ħ} = e^{−iω₀t σ_z/2}`. By Section 8.2.2 this is the rotation operator `R(ω₀t, ẑ)`. Acting on a state at `(θ, φ)` it multiplies the components by `e^{∓iω₀t/2}`:

    |ψ(t)⟩ = e^{−iω₀t/2} cos(θ/2)|↑⟩ + e^{iφ} e^{iω₀t/2} sin(θ/2)|↓⟩.

Up to an overall phase, the latitude `θ` is unchanged and the longitude advances as `φ + ω₀t`. The Bloch vector circles the field axis at the *Larmor frequency* `|ω₀| = |γ|B`, at constant tilt. The same follows for the mean spin from Ehrenfest's theorem, `d⟨S⟩/dt = (i/ħ)⟨[H, S]⟩`, which the commutators of Section 8.2.1 turn into

    d⟨S⟩/dt = γ ⟨S⟩ × B.

This is the classical equation of a gyroscope: the torque `μ × B` changes the angular momentum `S` at right angles to itself, so the spin swings sideways around the field rather than falling into line with it. A spinning top in gravity does the same: gravity tries to tip it over, and instead its axis traces a cone. The precession rate does not depend on the tilt, just as the top's precession rate does not depend on its lean.

**Example 8.23** (Precession of |+x>). With `H = ωS_z` and `ω = 2π` (one period per time unit), the program evolves `|+x⟩` with the module's `evolve` and compares the Bloch vector with `(cos ωt, sin ωt, 0)`:

```text
--- Example 8.23: Precession of |+x>
H = omega S_z, omega = 2 pi (period T = 1), start |+x>
   t/T     <sigma> from evolve          (cos wt, sin wt, 0)
  0.000   (1.0000, 0.0000, 0.0000)     (1.0000, 0.0000, 0.0000)
  0.125   (0.7071, 0.7071, 0.0000)     (0.7071, 0.7071, 0.0000)
  0.250   (0.0000, 1.0000, 0.0000)     (0.0000, 1.0000, 0.0000)
  0.500   (-1.0000, 0.0000, 0.0000)    (-1.0000, 0.0000, 0.0000)
  0.750   (0.0000, -1.0000, 0.0000)    (0.0000, -1.0000, 0.0000)
```

The spin goes `+x → +y → −x → −y` round the equator, counterclockwise seen from `+z` because `ω > 0`. A spin with `γ > 0`, such as the proton's, goes the other way in the same field.

#### Precession About a Tilted Field

For a field in any direction `b̂` the Hamiltonian is `(ħ|ω|/2) b̂·σ` up to sign, and the same argument says that the Bloch vector precesses about `b̂` at `|ω|`. Its component along `b̂` is conserved, so it moves on a cone around the field axis. A spin that starts at `+z`, at angle `α` from the field axis, sweeps down to latitude `z = cos 2α` and back.

This picture explains Rabi's formula of Chapter 7 in one line. The rotating-frame Hamiltonian `H = (ħ/2)(Ωσ_x + Δσ_z)` is a spin in an effective field along `(Ω, 0, Δ)`, tilted from `z` by `α` with `tan α = Ω/Δ`. Starting from `|↑⟩`, the lowest point of the cone has `z = cos 2α`, so the largest probability of `|↓⟩` is `(1 − cos 2α)/2 = sin²α = Ω²/(Ω² + Δ²)`. On resonance, `Δ = 0`, the effective field lies in the equatorial plane, the cone becomes a great circle through both poles, and the spin flips completely: the π pulse. This is magnetic resonance as Rabi (1937) described it: a weak oscillating field, static in the frame rotating with it, turns a spin whose own precession matches its frequency.

**Example 8.24** (Precession about a tilted field). For `H = ω(S_z + 0.5S_x)`, the field axis is `(0.5, 0, 1)/√1.25` and the rate is `√1.25 ω`. The program evolves `|+z⟩` over one period and compares `P(↓)` at every step with Chapter 7's `rabi_probability` with `Ω = ω/2`, `Δ = ω`:

```text
--- Example 8.24: Precession about a tilted field
H = omega (S_z + 0.5 S_x): axis (0.447214, 0.000000, 0.894427), rate 1.118034 omega, period 0.894427 T
from |+z>: n.<sigma> stays 0.894427..0.894427; lowest z = 0.600000 at t = 0.447214
max P(down) = 0.200000;  Rabi: Omega^2/(Omega^2 + Delta^2) with Omega = omega/2, Delta = omega: 0.200000
```

The component along the axis stays at `cos α = 0.894427`, the lowest latitude is `cos 2α = 0.6` at half a period, and the largest flip probability is `(1 − 0.6)/2 = 0.2`, Rabi's `0.25/1.25`. The notebook draws this cone on the Bloch sphere next to the equatorial Larmor circle.

#### Exercises

**Exercise 8.22.** Find the thermal polarization of proton spins at 3 T and 300 K, the conditions of a clinical MRI scanner, from the proton's Larmor frequency of 127.732 MHz.

<details><summary>Answer</summary>

`ΔE/(2kT) = hf/(2kT) = 1.0217 × 10⁻⁵`, and `tanh` of that is the same to the digits shown. About ten protons per million contribute net magnetization. MRI works because water holds about `6.7 × 10²²` protons per cubic centimetre, so even ten per million is a large number.

</details>

**Exercise 8.23.** Derive `d⟨S⟩/dt = γ⟨S⟩ × B` for `H = −γB·S` from `d⟨A⟩/dt = (i/ħ)⟨[H, A]⟩` and the spin commutators.

<details><summary>Answer</summary>

`[H, S_j] = −γ Σ_i B_i [S_i, S_j] = −iħγ Σ_ik B_i ε_ijk S_k`. Then `d⟨S_j⟩/dt = (i/ħ)(−iħγ) Σ ε_ijk B_i ⟨S_k⟩ = γ Σ ε_jki ⟨S_k⟩ B_i = γ (⟨S⟩ × B)_j`, using the cyclic symmetry `ε_ijk = ε_jki`.

</details>

**Exercise 8.24.** A spin starts at `+z` in a field along `(1, 0, 1)/√2`. Predict the largest probability of finding it at `−z`, and check it with `evolve`.

<details><summary>Answer</summary>

The field is at `α = 45°` from `z`, so the cone reaches `z = cos 90° = 0` and `P_max = sin²45° = ½`. Equivalently, Rabi's formula with `Ω = Δ` gives `Ω²/(2Ω²) = ½`. The program finds `0.500000` with `H = ω(S_z + S_x)`.

</details>

### 8.4.2 Rotations of Spinors

Larmor precession is a rotation that a magnetic field performs. This section shows that every rotation of space acts on spinors through `R(ϑ, n̂)`, and that these operators compose the way rotations do, including the fact that rotations about different axes do not commute.

#### R(ϑ, n̂) Rotates the Bloch Vector

If `|ψ⟩` has Bloch vector `r`, then `R(ϑ, n̂)|ψ⟩` has Bloch vector `ℛr`, where `ℛ` is the ordinary 3×3 rotation by `ϑ` about `n̂`. Section 8.4.1 proved this for `n̂ = ẑ`; a field along any axis gives the same result about that axis. In particular every spin state can be reached from `|↑⟩` by two rotations, `R(φ, ẑ)R(θ, ŷ)|↑⟩ = e^{−iφ/2}|n̂(θ, φ)+⟩`: tip the arrow down by `θ`, then swing it round by `φ`. The 2×2 unitary matrices with determinant 1 form the group SU(2), and each is an `R(ϑ, n̂)`. The rotations of space form SO(3). The map from the first to the second is the one this example checks.

**Example 8.25** (Spinor rotation against vector rotation). The program rotates `|n̂+⟩` (`θ = 1.1`, `φ = 0.7`) by 1 rad about `(1, 2, 2)/3` with `spin_rotation`, and compares the new Bloch vector with Rodrigues' formula for a 3×3 rotation, `ℛ = 1 + sin ϑ K + (1 − cos ϑ)K²`, where `K` is the cross-product matrix of `n̂`:

```text
--- Example 8.25: Spinor rotation against vector rotation
Bloch vector of |n+> (theta = 1.1, phi = 0.7): (0.681633, 0.574132, 0.453596)
rotate by 1 rad about (1,2,2)/3:
  Bloch vector of R|n+>:            (0.440474, 0.844966, 0.303342)
  Rodrigues 3x3 rotation of n:      (0.440474, 0.844966, 0.303342)
R_y(1.1)|+z> = (0.852525, 0.522687);  spin_state(1.1, 0) = (0.852525, 0.522687)
```

The 2×2 complex matrix does to the spinor what the 3×3 real matrix does to the arrow. The program also checks that `−R` produces the same Bloch vector: `R` and `−R` describe one and the same rotation of space. The map SU(2) → SO(3) is two-to-one.

#### Rotations That Do Not Commute

Hold a book flat in front of you. Turn it 90° about the `x` axis, then 90° about `y`; return it and do the same turns in the other order. It ends up in two different orientations. Spinor rotations reproduce this. By the product rule,

    R_x(90°) R_y(90°) = ½ − (i/2)(σ_x + σ_y + σ_z),
    R_y(90°) R_x(90°) = ½ − (i/2)(σ_x + σ_y − σ_z).

Each is a single rotation: `cos(ϑ/2) = ½` gives `ϑ = 120°`, and the axes are `(1, 1, ±1)/√3`.

**Example 8.26** (Rotations that do not commute). The program forms both products, applies them to `|+z⟩`, and extracts the angle and axis of each from `cos(ϑ/2) = Tr R/2` and `sin(ϑ/2) n_k = i Tr(σ_k R)/2`:

```text
--- Example 8.26: Rotations that do not commute
R_x(90) R_y(90): takes +z to (1.0000, 0.0000, 0.0000)
    = one rotation by 120.0000 deg about (1.0000, 1.0000, 1.0000)/sqrt3
R_y(90) R_x(90): takes +z to (0.0000, -1.0000, 0.0000)
    = one rotation by 120.0000 deg about (1.0000, 1.0000, -1.0000)/sqrt3
```

The first order carries `+z` to `+x`, the second to `−y`, just as the book does. The rotation by 120° about `(1, 1, 1)/√3` permutes the axes cyclically, `x → y → z → x`, which is why it sends `z` to `x`. The quaternion multiplication of Section 8.2.1 is doing the work.

#### Exercises

**Exercise 8.25.** Show that `R(π, x̂)R(π, ŷ) = R(π, ẑ)`, and describe the result as rotations of a book.

<details><summary>Answer</summary>

`R(π, x̂)R(π, ŷ) = (−iσ_x)(−iσ_y) = −σ_xσ_y = −iσ_z = R(π, ẑ)`. Two half-turns about perpendicular axes make a half-turn about the third axis. With the axes in the other order the product is `+iσ_z = R(−π, ẑ)`, the same rotation of space but the opposite sign of spinor.

</details>

**Exercise 8.26.** Show that `R(ϑ + 2π, n̂) = −R(ϑ, n̂)` for every axis, and explain why this makes the map from SU(2) to SO(3) two-to-one.

<details><summary>Answer</summary>

Adding `2π` to `ϑ` adds `π` to `ϑ/2`, which changes the sign of both `cos(ϑ/2)` and `sin(ϑ/2)`. The angles `ϑ` and `ϑ + 2π` are the same rotation of space, but they give opposite spinor matrices; so each rotation of space corresponds to exactly two matrices, `±R`.

</details>

### 8.4.3 The 4π Story and Laboratory Frequencies

The minus sign at `2π` has appeared three times now, in Examples 8.11 and 8.26 and in Exercise 8.26. This section shows it in time evolution, explains how it was measured, and ends with the numbers that make spin precession a technology.

#### A Spinor Is Not a Vector

At `ϑ = 2π` the rotation operator is `R = cos π · 1 = −1`. Every observable, including the Bloch vector, returns to itself after one turn, because expectation values contain the state twice and the two signs cancel. The state vector itself has changed sign, and only a `4π` rotation restores it. Larmor precession makes this concrete: after one full precession period every component of the spinor is the negative of what it was.

Dirac liked to demonstrate a classical object with the same property, the *belt trick*. Fix one end of a belt and twist the other end through 360°: the twist cannot be undone without turning the end back. Twist it through 720° and the belt can be untangled by looping it round the free end, with the end's orientation held fixed. The orientation of the end is the Bloch vector; the state of the belt also remembers how the end got there, as the spinor does.

**Example 8.27** (One full turn flips the sign). The program rotates `|+x⟩` about `z` in steps of `π` with `spin_rotation`, and then runs one Larmor period with `evolve`:

```text
--- Example 8.27: One full turn flips the sign
rotate |+x> about z:  angle    sqrt2 psi_up          sqrt2 psi_down        <sigma_x>
                     0pi     +1.000000+0.000000i   +1.000000+0.000000i   +1.000000
                     1pi     +0.000000-1.000000i   +0.000000+1.000000i   -1.000000
                     2pi     -1.000000+0.000000i   -1.000000+0.000000i   +1.000000
                     3pi     +0.000000+1.000000i   +0.000000-1.000000i   -1.000000
                     4pi     +1.000000+0.000000i   +1.000000+0.000000i   +1.000000
Larmor, H = 2 pi S_z, after one period T: psi(T)/psi(0) = (-1.000000, -1.000000), Bloch vector (1.0000, 0.0000, 0.0000)
```

`⟨σ_x⟩` has period `2π`; the spinor has period `4π`.

#### Seeing the Sign: Neutron Interferometry

For an isolated spin a global sign is invisible. It becomes visible against a reference that was not rotated. Split a beam of neutrons in two, let one path cross a magnetic field that precesses its spin by an angle `α`, and recombine the paths. The output intensity is proportional to

    |ψ + R(α)ψ|²/4 = (1 + Re⟨ψ|R(α)|ψ⟩)/2 = (1 + cos(α/2))/2,

for every spin state `ψ`, because `⟨ψ|R|ψ⟩ = cos(α/2) − i sin(α/2)⟨n̂·σ⟩` has real part `cos(α/2)`. The intensity has period `4π` in `α`. At `α = 2π` the two paths interfere destructively. Two groups did this experiment with neutrons in 1975 (Rauch et al. 1975; Werner et al. 1975) and saw the `4π` period.

**Example 8.28** (A neutron interferometer). The program evaluates the intensity for a random spinor (seeded) with `spin_rotation`, and finds the field-times-path `BL` that turns a neutron of wavelength 1.8 Å (speed `v = h/(m_nλ)`) through `4π`, from `α = |γ_n|BL/v` with the neutron's CODATA `g = −3.826` against `μ_N`:

```text
--- Example 8.28: A neutron interferometer
precession angle   I = |psi + R psi|^2/4   (1 + cos(angle/2))/2
      0pi              1.000000               1.000000
      1pi              0.500000               0.500000
      2pi              0.000000               0.000000
      3pi              0.500000               0.500000
      4pi              1.000000               1.000000
neutron |gamma|/2pi = 29.1647 MHz/T; lambda = 1.8 A gives v = 2197.8 m/s
field x path for a 4 pi turn: B L = 15.072 mT cm (2 pi: 7.536 mT cm)
```

A field of 15 mT over 1 cm is enough, well within reach of a small electromagnet.

#### Electron and Proton: ESR and MRI

The module computes `|γ| = |g|μ/ħ` and the Larmor frequency `f = |γ|B/(2π)`:

```python
def gyromagnetic_ratio(g_factor, magneton):
    return abs(g_factor) * magneton / HBAR

def larmor_frequency(gamma, field):
    return gamma * np.asarray(field) / (2 * np.pi)
```

The ratio of the electron and proton values is `(|g_e|/g_p)(μ_B/μ_N) = (|g_e|/g_p)(m_p/m_e)`, since the magnetons differ only in the mass.

**Example 8.29** (ESR and MRI frequencies). With the CODATA 2022 `g`-factors and magnetons (`qm.G_ELECTRON`, `qm.G_PROTON`, `qm.MU_B`, `qm.MU_N`), checked against CODATA's own listed gyromagnetic ratios:

```text
--- Example 8.29: ESR and MRI frequencies
electron: g = -2.00231930, gamma/2pi = 28.024951 GHz/T; at 0.35 T: 9.8087 GHz
proton:   g = 5.58569469, gamma/2pi = 42.57748 MHz/T; at 3 T: 127.732 MHz
gamma_e/gamma_p = 658.211;  (|g_e|/g_p)(m_p/m_e) = 658.211
```

An electron spin resonance spectrometer at 0.35 T works near 9.8 GHz, microwaves in the X band. A 3 T MRI scanner works near 127.7 MHz, in the radio band. The factor 658 is mostly the mass ratio 1836, reduced by the proton's larger `g`. That the electron's `g` is 2 rather than 1 is explained by the relativistic Dirac equation, treated in a second course, and its small excess over 2 by quantum electrodynamics. The proton's `g` of 5.586 is far from 2 because the proton is not elementary; its moment reflects its quark structure.

#### Exercises

**Exercise 8.27.** In a 10 mT field, how long does a neutron's spin take to precess by `2π`, and by `4π`?

<details><summary>Answer</summary>

`|γ_n|/2π = 29.1647 MHz/T`, so the precession frequency is `291.647 kHz`. A `2π` turn takes `3.4288 μs` and a `4π` turn `6.8576 μs`.

</details>

**Exercise 8.28.** Find the electron and proton Larmor frequencies in the Earth's magnetic field, taken as 50 μT.

<details><summary>Answer</summary>

Electron: `28.024951 GHz/T × 50 μT = 1.4012 MHz`. Proton: `42.57748 MHz/T × 50 μT = 2128.9 Hz`, an audio frequency. Earth-field NMR instruments work at these few kilohertz.

</details>

**Exercise 8.29.** Why can the sign change under `2π` not be detected by any measurement on a single spin alone? What plays the role of the reference in the neutron interferometer?

<details><summary>Answer</summary>

Every probability is `|⟨χ|ψ⟩|²` and every mean value is `⟨ψ|A|ψ⟩`; both contain `ψ` twice, so a global factor `−1` cancels. The sign is a relative phase only when there is something to be relative to. In the interferometer the reference is the neutron's own amplitude on the other path, which was not rotated: the overall state is a superposition of "rotated, path 1" and "unrotated, path 2", and the sign of the first term changes the interference.

</details>

## Further reading

- W. Gerlach and O. Stern, *Der experimentelle Nachweis der Richtungsquantelung im Magnetfeld*, Zeitschrift für Physik, 1922.
- G. E. Uhlenbeck and S. Goudsmit, *Ersetzung der Hypothese vom unmechanischen Zwang durch eine Forderung bezüglich des inneren Verhaltens jedes einzelnen Elektrons*, Die Naturwissenschaften, 1925.
- W. Pauli, *Zur Quantenmechanik des magnetischen Elektrons*, Zeitschrift für Physik, 1927.
- I. I. Rabi, *Space Quantization in a Gyrating Magnetic Field*, Physical Review, 1937.
- H. Rauch, A. Zeilinger, G. Badurek, A. Wilfing, W. Bauspiess and U. Bonse, *Verification of coherent spinor rotation of fermions*, Physics Letters A, 1975.
- S. A. Werner, R. Colella, A. W. Overhauser and C. F. Eagen, *Observation of the Phase Shift of a Neutron Due to Precession in a Magnetic Field*, Physical Review Letters, 1975.
- R. P. Feynman, R. B. Leighton and M. Sands, *The Feynman Lectures on Physics*, Vol. III, Addison-Wesley, 1965.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press, 2018.
