# Quantum Field Dynamics: Path Integrals, Renormalization and the Renormalization Group — Theory Companion

[DOCUMENTATION.md](DOCUMENTATION.md) explains what each chapter's notebook
explores and what every function of [`qfd.py`](qfd.py) computes. This
companion explains **why**: the derivations behind each result in natural
units (ħ = c = 1), first on a lattice or in zero dimensions where everything
can be checked exactly, then the continuum statement, and the places where a
naive calculation fails. Each chapter keeps the course's numbering and has
four parts: *Theory*, *Worked example*, *Exercises* (with answers) and *Test
sketch*.

The reader: a graduate student who has completed a first course in quantum
field theory (the quantum-field-theory course in this repository): canonical
quantization, Feynman rules, tree-level QED. Familiarity with statistical
mechanics (partition functions, the Ising model) helps.

Every number below is printed and checked by
[`theory_examples.py`](theory_examples.py), which uses the same module the
notebooks in [`notebooks/`](notebooks/) import:

```bash
make theory     # runs theory_examples.py: NumPy and SciPy only, no Jupyter
```

```text
=============================================
 theory scorecard: 257 / 257 checks passed
=============================================
```

Platform for every number: x86-64 Linux, Python 3.11, NumPy 2.4, SciPy 1.17,
with CODATA 2022 constants from `scipy.constants`. The computations are
deterministic (seeded where random); results are printed to at most about
eight significant digits so they do not depend on the linear-algebra
library.

The test sketches run as written in this directory after `import math`,
`from fractions import Fraction`, `import numpy as np`,
`from scipy import special` and `import qfd`.

The same object — a generating functional — read three ways: as a quantum
amplitude, as a statistical partition function, and as a flow of couplings
with scale. The module computes each on a lattice or in zero dimensions,
where everything can be checked exactly, before the continuum statement.

## Table of Contents

1. [Path Integrals for Fields](#chapter-1--path-integrals-for-fields)
2. [Euclidean Field Theory and Statistical Mechanics](#chapter-2--euclidean-field-theory-and-statistical-mechanics)
3. [Perturbation Theory from the Generating Functional](#chapter-3--perturbation-theory-from-the-generating-functional)
4. [Loops, Divergences and Regularization](#chapter-4--loops-divergences-and-regularization)
5. [Renormalization of φ⁴ Theory](#chapter-5--renormalization-of-φ⁴-theory)
6. [The Renormalization Group](#chapter-6--the-renormalization-group)
7. [Critical Phenomena and Universality](#chapter-7--critical-phenomena-and-universality)
8. [The Effective Potential and Symmetry Breaking](#chapter-8--the-effective-potential-and-symmetry-breaking)
9. [Gauge Theories, Ghosts and BRST](#chapter-9--gauge-theories-ghosts-and-brst)
10. [Asymptotic Freedom and Running in QCD](#chapter-10--asymptotic-freedom-and-running-in-qcd)
11. [Anomalies, Instantons and Topology](#chapter-11--anomalies-instantons-and-topology)
12. [Lattice Field Theory](#chapter-12--lattice-field-theory)
13. [Further reading](#further-reading)

---

## Chapter 1 — Path Integrals for Fields

### Theory

**From particles to fields.** For one degree of freedom the transition
amplitude is a sum over histories,

    ⟨q_f| e^{−iHT} |q_i⟩ = ∫ Dq e^{iS[q]},     S[q] = ∫ dt [½q̇² − V(q)],

derived by slicing T into N steps and inserting complete sets of states
([advanced-quantum-mechanics, Chapter 8](../advanced-quantum-mechanics/THEORY.md#chapter-8--path-integrals-in-quantum-mechanics)).
A field is the same construction with the label i of q_i(t) promoted to a
point of space: q_i(t) → φ(x, t), Dq → Dφ = Π_{x,t} dφ(x, t). The object
that generates everything is the vacuum-to-vacuum amplitude in the
presence of a source J(x),

    Z[J] = ∫ Dφ exp(i ∫ d⁴x [ℒ(φ, ∂φ) + J φ]),

whose functional derivatives are the time-ordered correlators that the
quantum-field-theory course built by Wick's theorem
([Chapter 5 there](../quantum-field-theory/THEORY.md#chapter-5--interacting-fields-wicks-theorem-and-feynman-diagrams)):

    ⟨0|T φ(x₁)…φ(x_n)|0⟩ = (−i δ/δJ(x₁)) … (−i δ/δJ(x_n)) Z[J]/Z[0] |_{J=0}.

The time ordering is automatic: the slicing puts the fields in the order
of their time arguments. That is the whole advantage. Operator ordering,
the source of much of the labour of canonical quantization, becomes the
order of integration variables, which commute.

**Gaussian integrals in N dimensions.** Every exact result below is the
one integral (A symmetric, positive definite)

    ∫ dᴺx exp(−½ xᵀAx + Jᵀx) = (2π)^{N/2} (det A)^{−1/2} exp(½ JᵀA⁻¹J).

Proof: shift x = A⁻¹J + y to complete the square, rotate to the
eigenbasis of A, and multiply N one-dimensional integrals √(2π/λ_i).
Differentiating with respect to J gives ⟨x_i x_j⟩ = (A⁻¹)_ij and,
because ln Z is quadratic in J, every higher moment is a sum over
pairings: ⟨x_i x_j x_k x_l⟩ = G_ij G_kl + G_ik G_jl + G_il G_jk with
G = A⁻¹. A 2n-point moment has (2n − 1)!! pairings. This is Wick's
theorem with no operators in sight.

**The free field.** For ℒ = ½∂_μφ∂^μφ − ½m²φ², integration by parts
makes the exponent iS a quadratic form, −½ φ A φ with A = i(∂² + m² − iε), and
the source term is iJφ. The N-dimensional formula, read with x → φ(x)
and sums → integrals, gives

    Z₀[J] = Z₀[0] exp(−½ ∫d⁴x d⁴y J(x) D_F(x − y) J(y)),
    D_F(x − y) = ∫ d⁴p/(2π)⁴ i e^{−ip·(x−y)} / (p² − m² + iε) = A⁻¹.

**The propagator is the inverse of the kinetic operator.** The Feynman iε
of [quantum-field-theory, Chapter 4](../quantum-field-theory/THEORY.md#chapter-4--causality-propagators-and-the-feynman-iε)
is the ε that makes Re A positive, so the Gaussian converges. W[J] = ln Z₀
is bilinear in J. For two point sources the cross term J₁J₂D_F(x₁ − x₂)
is the exchange of one quantum between them, the Yukawa interaction.

**Grassmann integration for fermions.** Anticommuting fields need
anticommuting numbers: θ_iθ_j = −θ_jθ_i, so θ_i² = 0 and every function of
one θ is a + bθ. Berezin (1966) defined integration by translation
invariance, ∫dθ 1 = 0 and ∫dθ θ = 1, so integration acts like
differentiation. For N pairs (θ_i, θ̄_i),

    ∫ Π_i dθ̄_i dθ_i exp(−θ̄ᵀAθ) = det A,     ⟨θ_i θ̄_j⟩ = (A⁻¹)_ij.

The proof is one line: the exponential series stops at order N. The only
term that survives integration has each θ_i and θ̄_i once. Collecting the
signs gives the Leibniz expansion of det A. Two things change relative to
bosons. The determinant appears to the power +1, not −½ (one real boson
per mode) or −1 (one complex boson per mode, the like-for-like comparison
with a pair θ, θ̄). So a closed fermion loop carries a factor −1 relative
to the same loop of a complex boson: ln Z gains +Tr ln A against −Tr ln A.
And N real generators give the Pfaffian, ∫dθ_N…dθ_1 exp(½θᵀAθ) = Pf A,
with (Pf A)² = det A for antisymmetric A. The module's `Grassmann` class
implements the algebra explicitly: monomials as sorted index tuples, with
signs from counting inversions.

**Where it fails: the Minkowski integral oscillates.** Each mode of the
free field contributes ∫dx e^{iax²/2}. Its integrand has modulus 1, so the
integral is not absolutely convergent. Truncated at ±L, it approaches
√(2π/a) e^{iπ/4} only as an oscillating tail of size 2/(aL), while
∫|integrand| = 2L diverges. Infinitely many such factors define nothing.
The iε rescues each mode, e^{(ia − ε)x²/2}, and so does rotating the
contour x = e^{iπ/4}y, which turns the oscillating Gaussian into a
decaying one. Done to the time coordinate, that rotation is the Wick
rotation of [Chapter 2](#chapter-2--euclidean-field-theory-and-statistical-mechanics).
After it, every integral in this course is a real, damped one, like the
lattice example below.

### Worked example

The module checks the Gaussian formula by brute force. It sums
exp(−½xᵀAx + Jᵀx) over a 61³-point grid with equal weights (the
trapezoid rule, up to negligible endpoint terms), which converges
exponentially for such integrands. It reads off the moments from the
same grid:

```text
N = 3 Gaussian, A = [[2, 0.5, 0], [0.5, 1.5, 0.3], [0, 0.3, 1]], J = (0.3, -0.2, 0.5):
  det A = 2.570000, J.A^-1.J = 0.43556420
  closed form (2 pi)^(3/2) det(A)^(-1/2) exp(J.A^-1.J/2) = 12.21475627
  trapezoid rule, 61^3 points on [-10, 10]^3            = 12.21475627
  [PASS] Z closed form vs eigenvalue product: got 12.21475627, expected 12.21475627 (tol 1e-10)
  [PASS] Z grid vs closed form: got 12.21475627, expected 12.21475627 (tol 1e-09)
  [PASS] grid: <x> = A^-1 J and <x_i x_j> - <x_i><x_j> = (A^-1)_ij to 1e-10
  Wick: <x1^2 x2^2> = 0.50265712, G11 G22 + 2 G12^2 = 0.50265712
  [PASS] four-point moment = sum over 3 pairings: got 0.5026571182, expected 0.5026571182 (tol 1e-10)
  [PASS] wick_pairings(4) has 3 terms
```

The free field on an 8×8 periodic Euclidean lattice is the same integral
with N = 64. Its kernel is A = −Δ_lat + m². Inverting the 64×64 matrix
gives the same propagator as the momentum sum (1/V)Σ_p e^{ip·x}/(m² + p̂²),
where p̂² = Σ_μ 4 sin²(p_μ/2) is the lattice's version of p²:

```text
free scalar field, 8x8 periodic lattice, m = 0.5 (lattice units, a = 1):
  G(0,0): A^-1 0.38550119   momentum sum 0.38550119
  G(1,0): A^-1 0.15959501   momentum sum 0.15959501
  G(1,1): A^-1 0.10617628   momentum sum 0.10617628
  G(4,4): A^-1 0.02737348   momentum sum 0.02737348
  [PASS] lattice propagator: A^-1 = momentum sum 1/(m^2 + phat^2) to 1e-12
  two unit sources at (0,0) and (3,0): W = ln Z[J]/Z[0] = 0.43565355 = G(0) + G(3,0)
  [PASS] W[J] for two sources: got 0.4356535514, expected 0.4356535514 (tol 1e-12)
```

Explicit Grassmann algebra, with up to 6 generators for the 3×3
determinant, gives det A, the propagator A⁻¹ and the Pfaffian:

```text
Grassmann (Berezin) integrals, explicit algebra:
  one pair, a = 1.7: int dtheta-bar dtheta exp(-theta-bar a theta) = 1.700000
  two pairs, A = [[2, 1], [0.5, 3]]: 5.500000   det A = 5.500000
  <theta_1 theta-bar_2> = -0.18181818   (A^-1)_12 = -0.18181818
  three pairs: 9.860000   det A = 9.860000
  four real generators: 8.000000   Pf = a12 a34 - a13 a24 + a14 a23 = 8.000000
  [PASS] one Grassmann pair gives a: got 1.7, expected 1.7 (tol 1e-14)
  [PASS] two pairs give det A: got 5.5, expected 5.5 (tol 1e-12)
  [PASS] Grassmann propagator = (A^-1)_12: got -0.1818181818, expected -0.1818181818 (tol 1e-12)
  [PASS] three pairs give det A: got 9.86, expected 9.86 (tol 1e-10)
  [PASS] real generators give the Pfaffian: got 8, expected 8 (tol 1e-12)
  [PASS] Pf^2 = det A: got 64, expected 64 (tol 1e-09)
```

The 2×2 matrix is not symmetric. A bosonic xᵀAx sees only the symmetric
part of A, but the Grassmann bilinear θ̄ᵀAθ sees all of it, and the
integral is the full det A.

The failure point, one oscillating mode:

```text
one mode of the Minkowski path integral, I(L) = int_{-L}^{L} exp(i x^2/2) dx:
  I(inf) = sqrt(2 pi) e^(i pi/4) = 1.772454 + 1.772454i
  L =    5: I = 1.730432 + 1.376194i, |I - I(inf)| = 0.39848 (2/L = 0.40000), int |integrand| = 10
  [PASS] I(5) = 2 sqrt(pi) (C + iS) with scipy's Fresnel integrals, to 1e-12
  L =   10: I = 1.718068 + 1.580042i, |I - I(inf)| = 0.19995 (2/L = 0.20000), int |integrand| = 20
  [PASS] I(10) = 2 sqrt(pi) (C + iS) with scipy's Fresnel integrals, to 1e-12
  L =   20: I = 1.685004 + 1.723954i, |I - I(inf)| = 0.10000 (2/L = 0.10000), int |integrand| = 40
  [PASS] I(20) = 2 sqrt(pi) (C + iS) with scipy's Fresnel integrals, to 1e-12
  with epsilon = 0.01: I(1000) = 1.781249 + 1.763526i = sqrt(2 pi/(epsilon - i)) = 1.781249 + 1.763526i
  [PASS] damped integral reaches sqrt(2 pi/(epsilon - i)) to 1e-12
```

The truncation error falls only as 2/L. The integral exists only as a
limit of cancellations. Any finite ε makes it absolutely convergent, at the
price of a value that depends on ε. The ε → 0 limit is taken at the end,
as in every Feynman integral.

### Exercises

1. Evaluate Z = ∫d²x exp(−½xᵀAx + Jᵀx) for A = [[2, 1], [1, 2]] and
   J = (1, 0) in closed form.
2. Prove that a 2n-point Gaussian moment has (2n − 1)!! Wick pairings, and
   count them for 8 fields.
3. Show that one complex boson, ∫ d²z/π e^{−a z̄z}, and one complex
   fermion pair with the same a together give Z = 1, for any a. (This is
   the simplest supersymmetric cancellation.)
4. Integrate the tail ∫_L^∞ e^{ix²/2}dx by parts to show that
   |I(L) − I(∞)| ≈ 2/L, and compare with the program at L = 20.

<details><summary>Answers</summary>

1. A⁻¹ = (1/3)[[2, −1], [−1, 2]], JᵀA⁻¹J = 2/3 and det A = 3, so
   Z = (2π/√3) e^{1/3} = 5.062722. The grid gives the same value.
2. Field 1 pairs with one of the 2n − 1 others, and the remaining 2n − 2
   fields pair recursively: (2n − 1)(2n − 3)⋯1. For 8 fields this is 105,
   the number of terms `wick_pairings(8)` returns.
3. The boson gives 1/a (0.588235 for a = 1.7) and the fermion gives a.
   Their product is 1: bosonic and fermionic loops cancel exactly.
4. ∫_L^∞ e^{ix²/2}dx = [e^{ix²/2}/(ix)]_L^∞ + O(L⁻³) = i e^{iL²/2}/L + …,
   and there are two tails. The program gives (L/2)|I(L) − I(∞)| = 0.99998
   at L = 20.
</details>

### Test sketch

```python
A, J = [[2, .5, 0], [.5, 1.5, .3], [0, .3, 1]], [.3, -.2, .5]
assert abs(qfd.gaussian_integral_grid(A, J)[0] - qfd.gaussian_integral_closed(A, J)) < 1e-9
G = np.linalg.inv(qfd.free_field_kernel((8, 8), 0.5))[0].reshape(8, 8)
assert np.allclose(G, qfd.lattice_propagator_fourier((8, 8), 0.5), atol=1e-12)
B = np.array([[2., 1.], [.5, 3.]])
assert abs(qfd.grassmann_gaussian(B) - np.linalg.det(B)) < 1e-12
assert len(qfd.wick_pairings(8)) == 105
assert abs(abs(qfd.fresnel_truncated(20) - np.sqrt(2*np.pi)*np.exp(1j*np.pi/4)) - 0.1) < 1e-4
```

---

## Chapter 2 — Euclidean Field Theory and Statistical Mechanics

### Theory

**Wick rotation.** Rotate the time contour by 90°, t = −iτ, before doing
any integral. This is the time-coordinate version of the rotation that
[Chapter 1](#chapter-1--path-integrals-for-fields) did for a single mode.
The Feynman iε guarantees it crosses no pole (Wick 1954). The weight then
becomes real and damped:

    i S_M = i ∫dt d³x [½φ̇² − ½(∇φ)² − ½m²φ² − V(φ)]  →  −S_E,
    S_E = ∫ dᵈx [½ ∂_μφ ∂_μφ + ½m²φ² + V(φ)],      Z[J] = ∫ Dφ e^{−S_E + ∫Jφ}.

Euclidean conventions, used from here on unless stated otherwise:
x = (τ, 𝐱) with metric δ_μν, p² = p₄² + |𝐩|² ≥ 0, so the propagator is
1/(p² + m²), with no poles on the integration contour. The Euclidean
correlators, called Schwinger functions, are the Minkowski ones continued
to imaginary time. Osterwalder and Schrader (1973) gave conditions under
which the continuation can be run backwards. The key one is reflection
positivity, below.

**The quantum–statistical dictionary.** With τ ∈ [0, β] and periodic
boundary conditions, the slicing argument of Chapter 1 run with e^{−εH} in
place of e^{−iεH} gives

    Tr e^{−βH} = ∫_{φ(β) = φ(0)} Dφ e^{−S_E[φ]}.

Fermions need antiperiodic boundary conditions, because the trace over
Grassmann coherent states carries a sign. So a quantum field theory in d
dimensions at temperature T is classical statistical mechanics in d
dimensions, one of them of length β = 1/T. Zero temperature is an
infinitely long imaginary-time direction.

| Euclidean field theory | Statistical mechanics |
|---|---|
| weight e^{−S_E/ħ} | Boltzmann weight e^{−H/k_BT} (ħ ↔ k_BT) |
| Z[J], W = ln Z | partition function in a field, −F/k_BT |
| mass gap m | inverse correlation length 1/ξ |
| extent of imaginary time | 1/T |

Diffusion is imaginary-time Schrödinger evolution, the same continuation
seen from the other side
([python-fluids, Chapter 11](../python-fluids/THEORY.md#chapter-11--timestep-budgets-diffusion-as-imaginary-time-schrödinger)).

**The lattice free field.** Put the field on a hypercubic lattice of
spacing a. In 1D, which is quantum mechanics in imaginary time with φ as
the coordinate, the action is

    S = Σ_n a [½((φ_{n+1} − φ_n)/a)² + ½m²φ_n²] = ½ φᵀAφ,   A = (1/a)(−Δ_lat + m²a²).

Inverting A in momentum space gives the two-point function as a contour
integral over the Brillouin zone, done by residues:

    G(n) = a ∫_{−π}^{π} dk/2π e^{ikn} / (m²a² + 2 − 2cos k) = a e^{−m̂|n|} / (2 sinh m̂),
    cosh m̂ = 1 + m²a²/2.

On a periodic lattice of N sites the images add up to
a cosh(m̂(N/2 − n))/(2 sinh m̂ sinh(Nm̂/2)). As a → 0 the correlator goes
over to e^{−m|x|}/(2m), the imaginary-time correlator ⟨x(τ)x(0)⟩ of an
oscillator of frequency m. In any dimension G(x) ∝ e^{−|x|/ξ} at large
|x|, and the **correlation length** is ξ = 1/m: the mass gap.

**Transfer matrices.** A nearest-neighbour action factorizes,
e^{−S} = Π_n T(φ_n, φ_{n+1}), with

    T(φ, φ') = exp(−¼M²φ² − ½(φ − φ')² − ¼M²φ'²),   M = ma,

in lattice-field units φ → φ/√a. Then Z = Tr T^N, and inserting the
eigenvectors of T into G(n) = Tr(T^{N−n}φT^nφ)/Tr T^N gives
G(n) ∝ Σ_k |⟨0|φ|k⟩|² (λ_k/λ₀)^n. The decay rate of correlations is the
gap of −ln T: m̂ = ln(λ₀/λ₁). For this Gaussian kernel Mehler's formula
gives the spectrum exactly, λ_k = √(2π) e^{−m̂(k+½)}. So T/√(2π) = e^{−aH}
with H an oscillator of frequency ω = m̂/a, and Tr T^N is
its thermal partition function at β = Na. The Ising chain of Exercise 1
below and the 16×16 transfer matrix of the 4×4 Ising model in
[Chapter 12](#chapter-12--lattice-field-theory) are the same construction
with a discrete spin.

**Reflection positivity (stated).** For the reflection Θ: τ → −τ and any
observable F supported at τ > 0, ⟨Θ(F)* F⟩ ≥ 0. On a lattice the
reflection plane can pass midway between two time slices (link
reflection) or through a slice (site reflection). For nearest-neighbour
actions, link reflection positivity is equivalent to T being a positive
operator; site reflection positivity holds for any real symmetric T, so it
is the weaker statement. With T positive,
H = −(1/a) ln T exists, is Hermitian and is bounded below, which is what a
Euclidean theory needs to be the continuation of a unitary one. Some
"improved" lattice actions with next-nearest-neighbour terms violate it
at the cutoff scale.

**Where it fails: the lattice mass is not the bare mass.** The parameter
m in the action is not what a correlator measures. The decay rate is

    m̂/a = (2/a) arcsinh(ma/2) = m − m³a²/24 + 3m⁵a⁴/640 − …,

so at finite spacing ξ = a/m̂ ≠ 1/m. To keep the physics fixed as a → 0,
the bare mass must be tuned with a: m(a) = (2/a) sinh(m_phys a/2). Here
the tuning is a finite O(a²) correction. In an interacting theory the
same tuning diverges as a → 0, and that is renormalization
([Chapter 5](#chapter-5--renormalization-of-φ⁴-theory)).

### Worked example

The module inverts the 64×64 kernel and compares with the closed form, the
continuum, and the "effective mass" ln(G(n)/G(n+1))/a, which is how lattice
practitioners read masses off correlators:

```text
1D Euclidean free lattice field, m = 1, a = 0.5, N = 64 periodic sites (beta = N a = 32):
  cosh(mhat) = 1 + m^2 a^2/2 = 1.125000 -> mhat = 0.49493292, mhat/a = 0.98986585
  [PASS] mhat = arccosh(1 + m^2 a^2/2): got 0.4949329231, expected 0.4949329231 (tol 1e-14)
    x = n a   G: A^-1       closed form    continuum e^(-m x)/(2m)
      0.0    0.48507125   0.48507125     0.50000000
      0.5    0.29570516   0.29570516     0.30326533
      1.0    0.18026535   0.18026535     0.18393972
      2.0    0.06699139   0.06699139     0.06766764
      4.0    0.00925193   0.00925193     0.00915782
  [PASS] A^-1 = periodic closed form, all 64 separations, to 1e-12
  [PASS] periodic = infinite-lattice form for n <= 8 (wrap-around e^(-N mhat) ~ 1e-14)
  effective mass ln(G(n)/G(n+1))/a, n = 0..4: 0.98986585 at every n
  [PASS] effective mass = mhat/a for n = 0..4
  correlation length xi = a/mhat = 1.010238 (continuum 1/m = 1.000000)
lattice mass vs bare mass as a -> 0 (m = 1):
  a = 0.500: mhat/a - m = -0.01013415   series -m^3 a^2/24 + 3 m^5 a^4/640 = -0.01012370
  [PASS] lattice-mass shift at a = 0.5: got -0.01013415381, expected -0.01012369792 (tol 1.6e-05)
  a = 0.250: mhat/a - m = -0.00258602   series -m^3 a^2/24 + 3 m^5 a^4/640 = -0.00258586
  [PASS] lattice-mass shift at a = 0.25: got -0.002586024628, expected -0.00258585612 (tol 2.4e-07)
  a = 0.125: mhat/a - m = -0.00064990   series -m^3 a^2/24 + 3 m^5 a^4/640 = -0.00064990
  [PASS] lattice-mass shift at a = 0.125: got -0.0006498999114, expected -0.0006498972575 (tol 3.8e-09)
```

At a = 0.5 the lattice correlator lies below the continuum at short
distance (0.48507 against 0.5) and above it by x = 4, because it decays
with the smaller mass 0.98987. The effective mass is exactly
constant: a free field has a single state in the φ channel. The
O(a²) shift is checked to the next order of the series.

Discretizing T(φ, φ') on 201 field values and diagonalizing it confirms
T = √(2π) e^{−aH}. The determinant, the trace of T^N, and the thermal
oscillator formula then give one partition function:

```text
transfer matrix T(phi, phi') on 201 field values in [-10, 10] (lattice-field units):
  lambda_k/sqrt(2 pi), k = 0..3: 0.78077641  0.47597051  0.29015724  0.17688327
  e^(-mhat (k + 1/2)):           0.78077641  0.47597051  0.29015724  0.17688327
  [PASS] transfer eigenvalues = sqrt(2 pi) e^(-mhat(k+1/2)), k = 0..3, to 1e-10
  ln(lambda0/lambda1) = 0.49493292 = mhat: T = sqrt(2 pi) e^(-aH), H = omega(k + 1/2), omega = mhat/a
  [PASS] transfer-matrix gap = mhat: got 0.4949329231, expected 0.4949329231 (tol 1e-10)
  [PASS] T is a positive operator (leading 30 eigenvalues > 0)
partition function, N = 16 sites, beta = N a = 8:
  ln Z: determinant -3.95909953   Tr T^N -3.95909953   oscillator -ln(2 sinh(beta omega/2)) -3.95909953
  [PASS] ln Z: determinant vs thermal oscillator: got -3.959099526, expected -3.959099526 (tol 1e-10)
  [PASS] ln Z: transfer-matrix trace vs thermal oscillator: got -3.959099526, expected -3.959099526 (tol 1e-09)
  free energy -ln(Z)/beta = 0.49488744; ground-state energy omega/2 = 0.49493292
  [PASS] F = omega/2 + ln(1 - e^(-beta omega))/beta: got 0.4948874408, expected 0.4948874408 (tol 1e-12)
```

The three agree exactly, not just as a → 0. With the measure
Π_n dφ_n/√(2π), the lattice path integral is
det(−Δ + M²)^{−1/2} = 1/(2 sinh(Nm̂/2)). The free energy approaches the
zero-point energy ω/2 as β grows: a long imaginary time projects onto the
ground state.

### Exercises

1. The 1D Ising chain has T = [[e^K, e^{−K}], [e^{−K}, e^K]]. Show that
   ξ = 1/ln coth K, and evaluate it at K = 0.5.
2. What bare mass makes the measured mass m̂/a equal to 1 at a = 1?
3. Show that on the periodic lattice ⟨φ²⟩ = a coth(Nm̂/2)/(2 sinh m̂),
   the lattice version of the thermal ⟨x²⟩ = coth(βω/2)/(2ω). Evaluate
   it for m = 1, a = 0.5, N = 16.
4. In two dimensions, show that G(0) = ∫d²k/(2π)² 1/(k̂² + m²) grows like
   (1/4π) ln(1/m²) as m → 0, and test this on a 1024² lattice by
   comparing m = 0.1 with m = 0.05. What does this imply for a massless
   scalar in 2D?

<details><summary>Answers</summary>

1. The eigenvalues are 2cosh K and 2sinh K, so ξ = 1/ln(coth K) =
   1.2954428 sites at K = 0.5. Diagonalizing T numerically gives the
   same value. ξ is finite at every T > 0, so there is no phase
   transition in 1D.
2. m = (2/a) sinh(1/2) = 1.0421906.
3. Set n = 0 in the periodic propagator. The value is 0.48542431, against
   the continuum coth(4)/2 = 0.50033558.
4. Near k = 0 the integrand is 1/(k² + m²), so
   ∫d²k/(2π)² ≈ (1/4π) ln(Λ²/m²). The difference between m = 0.05 and
   m = 0.1 is 0.11081 on the lattice, against ln 4/(4π) = 0.11032.
   Fluctuations ⟨φ²⟩ diverge in the infrared: a massless scalar cannot
   have a sharp vacuum value in 2D, which is why there are no Goldstone
   bosons there (Coleman 1973).
</details>

### Test sketch

```python
G = np.linalg.inv(qfd.free_field_kernel((64,), 1.0, 0.5))[0]
assert np.allclose(G, qfd.lattice_propagator_1d(np.arange(64), 1.0, 0.5, sites=64), atol=1e-12)
assert np.allclose(qfd.effective_mass(G[:6], 0.5), 2 / 0.5 * np.arcsinh(0.25), atol=1e-10)
T, _ = qfd.gaussian_transfer_matrix(1.0, 0.5)
lam = np.sort(np.linalg.eigvalsh(T))[::-1]
assert abs(np.log(lam[0] / lam[1]) - qfd.lattice_mass(1.0, 0.5)) < 1e-10
assert abs(qfd.lattice_log_partition_1d(16, 1.0, 0.5) + np.log(2 * np.sinh(8 * qfd.lattice_mass(1.0, 0.5)))) < 1e-10
```

---

## Chapter 3 — Perturbation Theory from the Generating Functional

### Theory

**Feynman rules by differentiation.** Split the Euclidean action into a
Gaussian part and an interaction, S = ½φAφ + V(φ). Inside the integral
every φ can be traded for δ/δJ acting on e^{∫Jφ}, so

    Z[J] = exp(−∫ V(δ/δJ)) Z₀[J],     Z₀[J] = Z₀[0] exp(½ ∫∫ J G J),   G = A⁻¹.

Expanding both exponentials and letting each δ/δJ strike a J generates
every Feynman diagram. A vertex gives −λ, a line gives G, and a diagram
carries 1/S, where S is the order of its automorphism group: the
permutations of lines and vertices that leave it unchanged. These are the
rules [quantum-field-theory, Chapter 5](../quantum-field-theory/THEORY.md#chapter-5--interacting-fields-wicks-theorem-and-feynman-diagrams)
derived from Wick's theorem on operators. Here they come from
[Chapter 1](#chapter-1--path-integrals-for-fields)'s Gaussian integral
alone.

**Zero dimensions.** On a single point, field theory is an ordinary
integral:

    Z(λ, J) = ∫ dx/√(2π) exp(−x²/2 − λx⁴/4! + Jx).

The propagator is 1 and the vertex is −λ, so each coefficient of the
expansion is a sum of symmetry factors. All of the combinatorics
survives, with none of the momentum integrals. It is also
known in closed form, Z(λ, 0) = √(3/(2πλ)) e^{3/(4λ)} K_{1/4}(3/(4λ)),
so every claim can be checked exactly.

**Connected diagrams: W = ln Z.** A disconnected diagram is a product
of connected pieces. Summing over the ways to distribute k copies of a
piece gives (piece)^k/k!, so Z = exp(sum of connected diagrams). The
connected n-point functions are the derivatives G_c^{(n)} = ∂ⁿW/∂Jⁿ.
Vacuum bubbles cancel between numerator and denominator of every
normalized correlator. In statistical language W is −F/T, and the G_c are
cumulants.

**The 1PI effective action.** The Legendre transform

    Γ(φ) = J φ − W(J),     φ = W'(J),     J = Γ'(φ),

trades the source for the mean field φ = ⟨x⟩_J (Jona-Lasinio 1964).
Differentiating gives Γ''(φ) = 1/W''(J): the second derivative of Γ is
the full inverse propagator, 1 minus the self-energy Σ. Differentiating
twice more gives Γ⁗ = −W⁗/W''⁴ + 3W'''²/W''⁵, so at φ = 0, where W'''
vanishes by symmetry, Γ⁽⁴⁾ = −W⁽⁴⁾/(W⁽²⁾)⁴: the four-point function with
its external propagators amputated. Diagrammatically, Γ⁽²⁾ = 1 − Σ and,
for n ≥ 3, Γ⁽ⁿ⁾ is *minus* the sum of amputated
**one-particle-irreducible** (1PI) diagrams, those that stay connected
when any single line is cut (the weight is e^{−S} and Γ enters like S, so
with vertices −λ the coefficient Γ⁽⁴⁾ starts at +λ). W is recovered as the sum of **tree**
diagrams built from Γ's vertices and propagators. So Γ is the "quantum
action": the full theory is its classical, tree-level limit. That is why
[Chapter 8](#chapter-8--the-effective-potential-and-symmetry-breaking)
finds vacua by minimizing Γ.

| quantity | λ¹ | λ² |
|---|---|---|
| W(0) | figure-eight −1/8 | dumbbell 1/16 + basketball 1/48 = 1/12 |
| G_c^{(2)} | tadpole −1/2 | cactus 1/4 + double scoop 1/4 + sunset 1/6 = 2/3 |
| G_c^{(4)} | vertex −1 | s, t, u bubbles 3·½ + leg tadpoles 4·½ = 7/2 |
| Γ⁽²⁾ = 1 − Σ | +1/2 | −(double scoop 1/4 + sunset 1/6) = −5/12 |
| Γ⁽⁴⁾ | 1 | −3/2 (bubbles only) |

The cactus and the leg tadpoles are one-particle reducible, so they drop
out of Γ.

**The loop expansion is an ħ expansion.** Restore ħ:
Z = ∫dx/√(2πħ) e^{−(S(x) − Jx)/ħ} and W = ħ ln Z. Each line carries ħ
and each vertex 1/ħ, so a connected diagram with I lines and V vertices
is weighted by ħ^{I−V} = ħ^{L−1}, where L is its number of loops. Expanding
about the saddle point gives

    Γ(φ) = S(φ) + (ħ/2) ln S''(φ) + ħ² [S⁗/(8S''²) − S'''²/(12S''³)] + O(ħ³).

The one-loop term is ½ Tr ln S''. In field theory it becomes
½ Tr ln(−∂² + V''(φ)), the Coleman–Weinberg potential of Chapter 8. The
two-loop terms are the figure-eight and the sunset in the background φ,
with propagator 1/S''(φ) and vertices S'''(φ) and S⁗(φ). The third
two-loop graph with these vertices, two tadpoles joined by a single line,
is one-particle reducible and absent. (The dumbbell of the table, two
self-loops joined by two lines, is 1PI; it enters W at λ², not Γ.)

**Where it fails: the series is asymptotic.** The coefficients of Z(λ)
are (−1/24)ⁿ(4n − 1)!!/n!, with ratio |c_{n+1}/c_n| → 2n/3. They grow
like n!(2/3)ⁿ, and the radius of convergence is zero. Dyson (1952) gave
the physical reason: at λ < 0 the integral does not exist, so Z cannot be
analytic at λ = 0. The best one can do is truncate at the smallest term,
N* ≈ 3/(2λ). There the error is of order e^{−3/(2λ)}, up to a power of λ.
The exponent 3/(2λ) is |S| at the nontrivial saddle x² = −6/λ of the
continued theory: large orders of perturbation theory are controlled by
instantons (Bender and Wu 1969; Zinn-Justin 2002; [Chapter 11](#chapter-11--anomalies-instantons-and-topology)).
At λ = 1 no partial sum is good to better than 4%. Γ is then
not "S plus small corrections", and it has to be computed some other way:
by an exact Legendre transform, which keeps it convex
([Chapter 8](#chapter-8--the-effective-potential-and-symmetry-breaking))
or on a lattice ([Chapter 12](#chapter-12--lattice-field-theory)).

### Worked example

Three independent routes give the same coefficients. The first is diagram
counting, with the symmetry factors of the table written into the
program. The second is the exact series: the module expands
e^{−λx⁴/24} under the Gaussian with ⟨x^{2k}⟩₀ = (2k − 1)!! and takes the
logarithm and the Legendre transform in exact rational arithmetic. The
third is numerical: quadrature of the integral at 8 small couplings,
followed by a polynomial fit.

```text
zero-dimensional phi^4: Z(lambda, J) = int dx/sqrt(2 pi) exp(-x^2/2 - lambda x^4/4! + J x)
  Z(1): quadrature 0.9189189059, sqrt(3/(2 pi lambda)) e^(3/(4 lambda)) K_1/4(3/(4 lambda)) = 0.9189189059
  [PASS] Z(1) quadrature vs Bessel closed form: got 0.9189189059, expected 0.9189189059 (tol 1e-12)
coefficients of lambda^0, lambda^1, lambda^2: diagrams | exact series | quadrature fit (8 lambdas in [0.002, 0.016])
  W       0, -1/8, 1/12    | 0, -1/8, 1/12    | 0, -0.125000, +0.083333
  [PASS] W: diagram counting = exact series to lambda^2
  [PASS] W: quadrature fit = diagrams to 1e-4
  G2      1, -1/2, 2/3     | 1, -1/2, 2/3     | 1, -0.500000, +0.666666
  [PASS] G2: diagram counting = exact series to lambda^2
  [PASS] G2: quadrature fit = diagrams to 1e-4
  G4      0, -1, 7/2       | 0, -1, 7/2       | 0, -1.000000, +3.499977
  [PASS] G4: diagram counting = exact series to lambda^2
  [PASS] G4: quadrature fit = diagrams to 1e-4
  Gamma2  1, 1/2, -5/12    | 1, 1/2, -5/12    | 1, +0.500000, -0.416666
  [PASS] Gamma2: diagram counting = exact series to lambda^2
  [PASS] Gamma2: quadrature fit = diagrams to 1e-4
  Gamma4  0, 1, -3/2       | 0, 1, -3/2       | 0, +1.000000, -1.499988
  [PASS] Gamma4: diagram counting = exact series to lambda^2
  [PASS] Gamma4: quadrature fit = diagrams to 1e-4
```

The module's `zero_dim_effective_action` performs the Legendre transform
numerically. It solves ⟨x⟩_J = φ for J by root-finding and evaluates
Jφ − W(J). Running it at shrinking ħ peels off the loop orders one at a
time:

```text
loop expansion of Gamma(phi) = S + hbar/2 ln S'' + hbar^2 [S''''/(8 S''^2) - S'''^2/(12 S''^3)] + ..., phi = 1, lambda = 1:
  S(phi) = 0.54166667, one-loop (1/2) ln S'' = 0.20273255, two-loop coefficient = 5/162 = 0.03086420
  hbar = 0.1000: Gamma = 0.56225511, (Gamma - S)/hbar = 0.205884, (Gamma - S - hbar/2 ln S'')/hbar^2 = 0.03152
  hbar = 0.0500: Gamma = 0.55188132, (Gamma - S)/hbar = 0.204293, (Gamma - S - hbar/2 ln S'')/hbar^2 = 0.03121
  hbar = 0.0250: Gamma = 0.54675438, (Gamma - S)/hbar = 0.203509, (Gamma - S - hbar/2 ln S'')/hbar^2 = 0.03104
  hbar = 0.0125: Gamma = 0.54420566, (Gamma - S)/hbar = 0.203119, (Gamma - S - hbar/2 ln S'')/hbar^2 = 0.03095
  Richardson 2 c(0.0125) - c(0.025) = 0.030867
  [PASS] two-loop coefficient from the numerical Legendre transform = 5/162 to 2e-5
  [PASS] two-loop formula = 5/162 at phi = lambda = 1: got 0.03086419753, expected 0.03086419753 (tol 1e-15)
```

The failure point:

```text
the series Z(lambda) = sum (-lambda/24)^n (4n-1)!!/n! is asymptotic:
  lambda = 1: partial sums N = 0..6: 1.0000 0.8750 0.9661 0.8408 1.0954 0.4102 2.7085  (exact 0.9189)
  lambda = 1: best partial sum N = 1, 0.8750, relative error 4.8%
  [PASS] lambda = 1: no partial sum is better than 4%
  lambda = 0.2: best truncation N = 7 (3/(2 lambda) = 7.5), error 5.52e-05 < next term 1.11e-04; e^(-3/(2 lambda)) = 5.53e-04; N = 60 error 8.7e+26
  [PASS] lambda = 0.2: optimal N within 1 of 3/(2 lambda), error below the first omitted term
  [PASS] lambda = 0.2: the series diverges (N = 60 error > 1)
  lambda = 0.1: best truncation N = 15 (3/(2 lambda) = 15.0), error 2.18e-08 < next term 4.43e-08; e^(-3/(2 lambda)) = 3.06e-07; N = 60 error 6.8e+08
  [PASS] lambda = 0.1: optimal N within 1 of 3/(2 lambda), error below the first omitted term
  [PASS] lambda = 0.1: the series diverges (N = 60 error > 1)
```

At λ = 0.1 perturbation theory is excellent: optimal truncation leaves an
error of 2×10⁻⁸, yet the 60th partial sum is off by 7×10⁸. At λ = 1 the
best partial sum is the first-order one, 0.8750, 4.8% low. The error at
optimal truncation sits below the first omitted term. That is not true of
every alternating asymptotic series. It holds here because Z is the
Laplace transform of a positive density: with t = x⁴/24,
Z(λ) = ∫₀^∞ dt ρ(t) e^{−λt} with ρ ≥ 0, so Z is completely monotone, and
each Taylor remainder of e^{−λt} has the sign of, and is smaller than, its
first omitted term; integrating against ρ ≥ 0 preserves both properties.
(ρ is itself completely monotone, so Z is even a Stieltjes function, but
the bound needs only ρ ≥ 0.)

### Exercises

1. Extend the table to λ³ for W(0) and check the result against the
   quadrature fit.
2. At λ = 0.2, which partial sum of Z is closest to the exact value?
3. Continue to λ < 0. Show that S(x) = x²/2 − |λ|x⁴/24 has saddles at
   x² = 6/|λ| with S = 3/(2|λ|), and explain why this fixes the large-order
   growth of the coefficients.
4. Show that |c_{n+1}/c_n| = (4n + 3)(4n + 1)/(24(n + 1)) for the
   coefficients of Z, and compare with 2n/3 at n = 100.

<details><summary>Answers</summary>

1. The exact series gives −11/96 = −0.114583. The quadrature fit gives
   −0.1146. In diagrams, the connected λ³ vacuum graphs have symmetry
   factors summing to 11/96, with the sign (−1)³ of three vertices.
2. N = 7, giving 0.97786016 against Z(0.2) = 0.97791537. This is
   consistent with N* ≈ 3/(2λ) = 7.5.
3. The tunneling rate out of the false vacuum at x = 0 is ∝ e^{−3/(2|λ|)},
   so Z(λ) has a branch cut along λ < 0 with a discontinuity
   ∝ e^{−3/(2|λ|)}. A dispersion relation turns that discontinuity into
   coefficients c_n ∝ (2/3)ⁿ n! at large n: the growth is fixed by the
   instanton action.
4. The ratio follows from (4n + 3)!!/(4n − 1)!! = (4n + 3)(4n + 1). At
   n = 100 it is 66.6679, against 2n/3 = 66.6667.
</details>

### Test sketch

```python
s = qfd.zero_dim_series(2)
assert s["W"][1:] == [Fraction(-1, 8), Fraction(1, 12)]
assert s["Gamma4"][1:] == [Fraction(1), Fraction(-3, 2)]
z1 = np.exp(qfd.zero_dim_w(1.0))
assert abs(z1 - np.sqrt(3 / (2 * np.pi)) * special.kve(0.25, 0.75)) < 1e-12
g, _ = qfd.zero_dim_effective_action(1.0, 1.0, hbar=0.0125)
assert abs((g - 13 / 24) / 0.0125 - 0.5 * np.log(1.5)) < 1e-3
assert np.argmin(abs(qfd.zero_dim_partial_sums(0.1, 40) - np.exp(qfd.zero_dim_w(0.1)))) == 15
```

---

## Chapter 4 — Loops, Divergences and Regularization

### Theory

**Power counting.** In momentum space a Feynman diagram with L loops and I
internal lines in d Euclidean dimensions behaves, when all loop momenta
are scaled up together, like ∫d^{dL}k / k^{2I}. Its **superficial degree of
divergence** is D = dL − 2I. For a φⁿ theory, the topology relates the
counts: L = I − V + 1, and every vertex has n legs, so nV = E + 2I. Then

    D = d − ((d − 2)/2) E − [g] V,      [g] = d − n(d − 2)/2,

where [g] is the mass dimension of the coupling, with [φ] = (d − 2)/2 in
natural units ħ = c = 1. For φ⁴ this is D = d − (d − 2)E/2 + (d − 4)V,
and in d = 4 it is simply **D = 4 − E**, independent of the order. Only the
two-point function (D = 2, quadratic) and the four-point function
(D = 0, logarithmic) diverge, at every order. That means a finite set of
counterterms, δm², δZ and δλ. D ≥ 0 is the superficial criterion. Weinberg's
theorem (1960) makes it exact: a diagram converges if D < 0 for it and
for every one of its subdiagrams.

**Classification by mass dimension.** If [g] > 0 the theory is
super-renormalizable: D falls with V, so only finitely many diagrams
diverge. If [g] = 0 it is renormalizable: D does not depend on V. If
[g] < 0 it is non-renormalizable: D grows with V and every order needs new
counterterms. Such a theory is still a fine effective theory below the
scale |g|^{1/[g]}. The classic case is Fermi's four-fermion
interaction, whose coupling G_F has dimension −2. Its amplitudes grow like
G_F E² and stop making sense near G_F^{−1/2}. The W boson and the
electroweak scale v = (√2 G_F)^{−1/2} sit just below. Gravity is the same
story, with G_N in place of G_F.

**The one-loop bubble.** The s-channel correction to the φ⁴ vertex
contains ∫d⁴k/(2π)⁴ [(k² + m²)((k + p)² + m²)]⁻¹ with D = 0. At p = 0,
using ∫d⁴k = 2π²∫k³dk and a hard Euclidean cutoff |k| < Λ,

    I_Λ = ∫^Λ d⁴k/(2π)⁴ 1/(k² + m²)² = [ln(1 + Λ²/m²) − Λ²/(Λ² + m²)] / 16π²
        → (ln(Λ²/m²) − 1) / 16π².

**Dimensional regularization** ('t Hooft and Veltman 1972; Bollini and
Giambiagi 1972) treats d as a complex parameter. Radial integration with
the sphere area S_d = 2π^{d/2}/Γ(d/2) and the Beta function gives the
master integral

    ∫ d^dk/(2π)^d 1/(k² + Δ)ⁿ = Γ(n − d/2) / ((4π)^{d/2} Γ(n)) · Δ^{d/2 − n}.

The integral converges for 0 < d < 2n, and the right side continues it
to every d except the poles of Γ. The divergence of I_Λ reappears as the
pole of Γ(2 − d/2) at d = 4. With d = 4 − 2ε and the coupling rescaled
λ → λμ^{2ε} to stay dimensionless,

    μ^{2ε} ∫ d^dk/(2π)^d 1/(k² + Δ)² = (1/16π²) [1/ε − γ_E + ln 4π + ln(μ²/Δ)] + O(ε).

Minimal subtraction (MS) removes 1/ε. **MS-bar** removes 1/ε − γ_E + ln 4π,
leaving (1/16π²) ln(μ²/Δ). (Peskin and Schroeder 1995 set d = 4 − ε, so
their pole reads 2/ε.) Comparing with I_Λ: ln Λ² − 1 plays the role of
ln μ². The two schemes differ by a constant, which a counterterm absorbs,
so predictions for physical differences agree
([Chapter 5](#chapter-5--renormalization-of-φ⁴-theory)).

**Feynman parameters.** Two denominators combine as
1/(AB) = ∫₀¹dx [xA + (1 − x)B]⁻². The general form is
1/(A₁⋯A_n) = (n − 1)! ∫ dⁿx δ(1 − Σx_i) / (Σx_iA_i)ⁿ (Feynman 1949).
For the bubble, A = k² + m² and B = (k + p)² + m². Shifting
k → k − (1 − x)p leaves a single denominator (k² + Δ)² with
Δ = m² + x(1 − x)p², so

    B(p²) = (1/16π²) ∫₀¹ dx ln(μ² / (m² + x(1 − x)p²))      (MS-bar),

which at Euclidean p² > 0 is (1/16π²)[ln(μ²/m²) + 2 − β ln((β + 1)/(β − 1))]
with β = √(1 + 4m²/p²). The same Feynman-parameter integral, weighted by
x(1 − x), is the QED vacuum polarization behind the running α of
[quantum-field-theory, Chapter 11](../quantum-field-theory/THEORY.md#chapter-11--radiative-corrections-loops-regularization-and-running-α).

**Where it fails: a cutoff breaks gauge invariance.** The Ward identity
forces the photon self-energy into the form Π_μν(q) = (q²δ_μν − q_μq_ν)Π(q²),
so Π_μν(0) = 0 and the photon stays massless. At q = 0 the electron loop,
after the symmetric replacement k_μk_ν → δ_μνk²/d, is proportional to
e²δ_μν P, with

    P = ∫ d^dk/(2π)^d [ (2/d) k²/(k² + m²)² − 1/(k² + m²) ].

In dimensional regularization P = 0 identically in d. Write
k²/(k² + m²)² = 1/(k² + m²) − m²/(k² + m²)² and use
Γ(2 − d/2) = (1 − d/2)Γ(1 − d/2). For d < 2, where both terms converge with
no regulator at all, it is zero as an ordinary integral. A 4D cutoff
gives instead

    P_Λ = −Λ⁴ / (32π²(Λ² + m²)) ≈ −Λ²/(32π²),

a photon mass² of order e²Λ². The cutoff fails because it is not invariant
under shifts of the loop momentum, which gauge invariance relies on. Dim
reg is. It is the default for gauge theories (the MS-bar running of α_s in
[Chapter 10](#chapter-10--asymptotic-freedom-and-running-in-qcd)); lattice gauge
theory keeps gauge invariance exactly in a different way
([Chapter 12](#chapter-12--lattice-field-theory)).

### Worked example

Power counting, checked against D = dL − 2I computed from the topology,
and the master integral, checked against direct radial quadrature at
integer and non-integer d:

```text
power counting for phi^4: D = d - (d-2)E/2 + (d-4)V, against D = dL - 2I from the topology:
  d = 4, E = 2: D(V = 1, 2, 3) = 2, 2, 2
  [PASS] d = 4, E = 2: formula = dL - 2I
  d = 4, E = 4: D(V = 1, 2, 3) = 0, 0, 0
  [PASS] d = 4, E = 4: formula = dL - 2I
  d = 4, E = 6: D(V = 1, 2, 3) = -2, -2, -2
  [PASS] d = 4, E = 6: formula = dL - 2I
  d = 3, E = 2: D(V = 1, 2, 3) = 1, 0, -1
  [PASS] d = 3, E = 2: formula = dL - 2I
  d = 3, E = 4: D(V = 1, 2, 3) = 0, -1, -2
  [PASS] d = 3, E = 4: formula = dL - 2I
  d = 6, E = 4: D(V = 1, 2, 3) = 0, 2, 4
  [PASS] d = 6, E = 4: formula = dL - 2I
  coupling dimensions [g] = d - n(d-2)/2: phi^3 in d = 4: 1, phi^4 in d = 4: 0, phi^6 in d = 4: -2, phi^6 in d = 3: 0, phi^3 in d = 6: 0, phi^8 in d = 2: 2
  [PASS] [g] for phi^3, phi^4, phi^6 (d = 4), phi^6 (d = 3), phi^3 (d = 6), phi^8 (d = 2) = 1, 0, -2, 0, 0, 2
  Fermi theory: G_F = 1.1663787e-05 GeV^-2 has [G_F] = -2: G_F^(-1/2) = 292.81 GeV, v = (sqrt(2) G_F)^(-1/2) = 246.22 GeV
  [PASS] electroweak scale v from G_F (PDG 246.22 GeV): got 246.2196508, expected 246.22 (tol 0.01)
master integral I(d, n) = int d^dk/(2 pi)^d (k^2 + Delta)^-n, Delta = 1.3: Gamma-function formula vs radial quadrature
  d =   2, n = 2: formula 0.06121344   radial 0.06121344
  [PASS] I(d = 2, n = 2) formula vs radial: got 0.06121343965, expected 0.06121343965 (tol 1e-11)
  d =   3, n = 2: formula 0.03489703   radial 0.03489703
  [PASS] I(d = 3, n = 2) formula vs radial: got 0.03489702979, expected 0.03489702979 (tol 1e-11)
  d =   3, n = 3: formula 0.0067109673   radial 0.0067109673
  [PASS] I(d = 3, n = 3) formula vs radial: got 0.006710967267, expected 0.006710967267 (tol 1e-11)
  d = 3.5, n = 2: formula 0.040483493   radial 0.040483493
  [PASS] I(d = 3.5, n = 2) formula vs radial: got 0.04048349278, expected 0.04048349278 (tol 1e-11)
  d = 1.5, n = 1: formula 0.50873057   radial 0.50873057
  [PASS] I(d = 1.5, n = 1) formula vs radial: got 0.508730574, expected 0.508730574 (tol 1e-11)
  [PASS] d = 3, n = 2 closed form 1/(8 pi sqrt(Delta)): got 0.03489702979, expected 0.03489702979 (tol 1e-12)
```

The pole and its MS-bar finite part, then the bubble in both schemes:

```text
  the pole at d = 4: (4 - d) I(d, 2), Delta = 1 -> 1/(8 pi^2) = 0.01266515
    d = 3.9: 0.01399293
    d = 3.99: 0.01278974
    d = 3.999: 0.01267753
  [PASS] residue at d = 3.999: got 0.01267752924, expected 0.01266514796 (tol 2e-05)
  d = 4 - 2 eps, eps = 1e-5, mu^2 = 4, Delta = 1: mu^(2 eps) I - (1/eps - gamma + ln 4 pi)/(16 pi^2) = 0.008779; ln(mu^2/Delta)/(16 pi^2) = 0.008779
  [PASS] MS-bar finite part of the d-dimensional bubble: got 0.008779212777, expected 0.008778811597 (tol 1e-05)
one-loop bubble at p = 0, m = 1: hard cutoff vs MS-bar at mu = Lambda
  Lambda =     10: cutoff 0.02295572 (radial 0.02295572), MS-bar 0.02916258, difference -0.00620686
  [PASS] cutoff bubble closed form vs radial quadrature, Lambda = 10: got 0.02295571686, expected 0.02295571686 (tol 1e-12)
  Lambda =    100: cutoff 0.05199385 (radial 0.05199385), MS-bar 0.05832516, difference -0.00633131
  [PASS] cutoff bubble closed form vs radial quadrature, Lambda = 100: got 0.05199385421, expected 0.05199385421 (tol 1e-12)
  Lambda =   1000: cutoff 0.08115518 (radial 0.08115518), MS-bar 0.08748774, difference -0.00633256
  [PASS] cutoff bubble closed form vs radial quadrature, Lambda = 1000: got 0.08115518133, expected 0.08115518133 (tol 1e-12)
  difference -> -1/(16 pi^2) = -0.00633257: a constant, absorbed by the counterterm
  [PASS] cutoff - MS-bar at Lambda = 1000 = (-1 + ln(1 + m^2/L^2) + m^2/(L^2 + m^2))/(16 pi^2): got -0.006332561313, expected -0.006332561313 (tol 1e-12)
  Feynman parameters: int_0^1 dx [2x + 5(1 - x)]^-2 = 0.100000000000 = 1/(2*5)
  [PASS] Feynman parameter identity: got 0.1, expected 0.1 (tol 1e-13)
  MS-bar bubble at p^2 = m^2 = mu^2: 16 pi^2 B = -0.15204470; closed form 2 - sqrt(5) ln((sqrt(5) + 1)/(sqrt(5) - 1)) = -0.15204470
  [PASS] MS-bar bubble at p^2 = m^2: got -0.1520447048, expected -0.1520447048 (tol 1e-12)
```

(4 − d)I(d, 2) approaches its residue 1/(8π²) linearly in 4 − d. The
ε-expansion leaves exactly ln(μ²/Δ)/16π², up to O(ε). The cutoff bubble
grows like ln Λ² without bound. Its difference from the MS-bar bubble at
μ = Λ settles to the constant −1/(16π²), up to m²/Λ² corrections.

The failure point, with the same radial integrator:

```text
where a cutoff fails: the photon-mass integral P = int [(2/d) k^2/(k^2+m^2)^2 - 1/(k^2+m^2)], m = 1
  d = 0.8, 1.2, 1.5 (convergent, no regulator): P = 0 to 1e-12 (each term is 0.54, 0.49, 0.54)
  [PASS] P vanishes for d = 0.8, 1.2, 1.5
  d = 4, cutoff Lambda =   10: P = -0.31349376; -Lambda^4/(32 pi^2 (Lambda^2 + m^2)) = -0.31349376
  [PASS] cutoff P at Lambda = 10: got -0.3134937613, expected -0.3134937613 (tol 3.1e-10)
  d = 4, cutoff Lambda =  100: P = -31.65970392; -Lambda^4/(32 pi^2 (Lambda^2 + m^2)) = -31.65970392
  [PASS] cutoff P at Lambda = 100: got -31.65970392, expected -31.65970392 (tol 3.2e-08)
  [PASS] dim reg, d = 3.7: P = ((2-d)/d) I(d,1) - (2/d) m^2 I(d,2) = 0 (terms ~0.0311)
  [PASS] dim reg, d = 3.99: P = ((2-d)/d) I(d,1) - (2/d) m^2 I(d,2) = 0 (terms ~0.641)
```

At d < 2 the two terms are each about 0.5 (0.54, 0.49 and 0.54 at
d = 0.8, 1.2 and 1.5) and cancel to 12 digits with no regulator.
Continued to d = 3.7 or d = 3.99, the cancellation still holds exactly,
although each term (0.031 and 0.64) grows like 1/(4 − d) near d = 4. With
a cutoff, P grows like Λ².

### Exercises

1. Show that φ³ theory in d = 6 has D = 6 − 2E at every order, and list
   its divergent n-point functions.
2. Evaluate the cutoff bubble I_Λ at Λ = 10m.
3. Evaluate 16π² B(p²) in MS-bar at p² = 4m² and μ = m.
4. Expand P_Λ for Λ ≫ m to show P_Λ = −Λ²/(32π²) + m²/(32π²) + O(m⁴/Λ²),
   and check the constant at Λ = 100m.

<details><summary>Answers</summary>

1. [g] = 6 − 3·2 = 0, so D = 6 − 2E for every V. The program gives
   D = 2, 2, 0, −2 for (E, V) = (2, 2), (2, 4), (3, 3), (4, 2); the first
   three are loop diagrams (L = 1, 2, 1), while (4, 2) has I = 1 and
   L = 0, a tree whose "D = −2" only records that it falls like 1/p².
   The 1-, 2- and 3-point functions diverge, so the theory is
   renormalizable: the textbook model for asymptotic freedom without
   gauge fields.
2. I_Λ = (ln 101 − 100/101)/16π² = 0.02295572.
3. β = √2, so 16π²B = 2 − √2 ln((√2 + 1)/(√2 − 1)) = −0.49290096. The
   module's Feynman-parameter quadrature gives the same value.
4. −Λ⁴/(Λ² + m²) = −Λ² + m² − m⁴/(Λ² + m²). At Λ = 100 the program gives
   P + Λ²/32π² = 0.00316597, against m²/32π² = 0.00316629.
</details>

### Test sketch

```python
assert qfd.superficial_degree(4, 4, 7) == 0 and qfd.superficial_degree(6, 4, 3) == 4
for d, n in [(2, 2), (3, 2), (3.5, 2)]:
    assert abs(qfd.loop_integral_dimreg(d, n, 1.3) - qfd.loop_integral_radial(d, n, 1.3)) < 1e-11
assert abs(qfd.bubble_cutoff(10, 1) - qfd.loop_integral_radial(4, 2, 1.0, cutoff=10)) < 1e-12
assert abs(qfd.feynman_parameter_integral(2, 5) - 0.1) < 1e-13
assert abs(qfd.vacuum_polarization_zero(1.5, 1.0)) < 1e-12
assert abs(qfd.vacuum_polarization_zero(4, 1.0, cutoff=10) + 1e4 / (32 * np.pi**2 * 101)) < 1e-9
```

---

## Chapter 5 — Renormalization of φ⁴ Theory

### Theory

**Bare and renormalized.** [Chapter 4](#chapter-4--loops-divergences-and-regularization)
showed that the one-loop four-point function of `φ⁴` theory diverges
logarithmically. Renormalization reorganizes the theory so that the
divergence never reaches a prediction. Write the Euclidean action
(conventions of [Chapter 2](#chapter-2--euclidean-field-theory-and-statistical-mechanics))
in terms of bare quantities,

    S_E = ∫ dᵈx [ ½(∂φ_B)² + ½m_B²φ_B² + (λ_B/4!)φ_B⁴ ],

and rescale `φ_B = Z^{1/2}φ`, `Z m_B² = m² + δ_m`, `Z²λ_B = μ^ε(λ + δ_λ)`,
with `Z = 1 + δ_Z` and `d = 4 − ε`. From here on this course follows
Peskin and Schroeder in writing `d = 4 − ε` rather than Chapter 4's
`d = 4 − 2ε`, so Chapter 4's pole `1/ε` reads `2/ε` below. The factor
`μ^ε` keeps `λ` dimensionless away from four dimensions. The action
becomes the renormalized action, with the Feynman rules of
[Chapter 3](#chapter-3--perturbation-theory-from-the-generating-functional),
plus counterterm vertices `−(δ_Z p² + δ_m)` and `−δ_λ`. At one loop
`δ_Z = 0`, because the only self-energy diagram, the tadpole, does not
depend on momentum. `δ_m` cancels the tadpole and `δ_λ` cancels the
bubble.

**The one-loop vertex.** The 1PI four-point function, which is the
effective quartic coupling in `Γ`, has one bubble in each channel. Each
carries the symmetry factor ½:

    Γ⁽⁴⁾(s, t, u) = λ − (λ²/2)[B(s) + B(t) + B(u)] + δ_λ,
    B(p²) = ∫ dᵈk/(2π)ᵈ 1/[(k² + m²)((k + p)² + m²)].

Here `s`, `t` and `u` are the Euclidean squared momenta flowing through
the three channels. Feynman parameters and the `d`-dimensional integral
of Chapter 4 (dimensional regularization, 't Hooft and Veltman 1972)
give

    μ^ε B(p²) = (1/16π²)[2/ε − γ_E + ln 4π − ∫₀¹ dx ln((m² + x(1−x)p²)/μ²)] + O(ε).

The `x`-integral has a closed form. With `r = √(1 + 4m²/p²)`,

    J(p²) ≡ ∫₀¹ dx ln(1 + x(1−x)p²/m²) = −2 + r ln[(r + 1)/(r − 1)].

**Renormalization conditions** fix `δ_λ`, and each choice defines a
*scheme*. In MS-bar (Bardeen et al. 1978),
`δ_λ = (3λ²/32π²)(2/ε − γ_E + ln 4π)` removes the pole together with
its standard companions. What remains is the finite remainder

    Γ⁽⁴⁾ = λ − (λ²/2)[B̄(s) + B̄(t) + B̄(u)],
    B̄(p²) = −(1/16π²) ∫₀¹ dx ln[(m² + x(1−x)p²)/μ²].

In a momentum-subtraction (MOM) scheme, the condition is
`Γ⁽⁴⁾(μ², μ², μ²) = λ_MOM(μ)` at the Euclidean symmetric point. That
point can be reached with four external momenta of `p_i² = 3μ²/4`,
because `s + t + u = Σp_i²` for Euclidean kinematics.

**The β function.** The bare coupling does not know about `μ`. At one
loop in MS (the pole alone) `λ_B = μ^ε(λ + 3λ²/(16π²ε))`. Then

    0 = μ dλ_B/dμ  ⇒  β(λ) ≡ μ dλ/dμ = −ελ + 3λ²/(16π²) + O(λ³),

so at `d = 4`, `β = 3λ²/(16π²)` for the `λφ⁴/4!` coupling, and the
coupling grows with the scale. The same coefficient is visible without
any reference to poles. The *finite* dependence of the renormalized
vertex on its external momentum is

    q dΓ⁽⁴⁾/dq = (3λ²/16π²) ∫₀¹ dx x(1−x)q²/(m² + x(1−x)q²),

at the symmetric point `s = t = u = q²`. Since `λ_MOM(q) = Γ⁽⁴⁾(q)`, this
is the MOM `β` function at one loop (compare Peskin and Schroeder 1995,
ch. 12); beyond one loop the two differ. It tends to `3λ²/(16π²)`
for `q ≫ m` and vanishes like `(3λ²/16π²)·q²/(6m²)` for `q ≪ m`,
because heavy particles decouple. MS-bar is mass-independent and does
not see decoupling, so in it one integrates out heavy fields by hand.

**Scheme independence.** Two schemes give two couplings for the same
physics, related by `λ' = λ + cλ² + O(λ³)`. A prediction, here `Γ⁽⁴⁾`
at a second momentum computed from `Γ⁽⁴⁾` measured at a first one, is
the same in both to the order computed. The difference is `O(λ³)`, the
size of the terms neither calculation kept. The first coefficient of
`β` is universal. For a single coupling the second is too (Exercise 4).

**Where it fails: the bare coupling is not the measured coupling.** It
is tempting to read `λ` in the Lagrangian as "the" coupling. With a
cutoff `Λ` in place of dimensional regularization, holding `Γ⁽⁴⁾` at `μ`
fixed requires

    λ_B(Λ) = λ + (3λ²/32π²) ln(Λ²/μ²) + finite,

so the bare coupling depends on the regulator and grows without bound
as `Λ → ∞`. Summing the leading logarithms gives
`1/λ_B = 1/λ − (3/16π²) ln(Λ/μ)`, and a finite, positive `λ_B` at
infinite `Λ` then forces `λ → 0`. That is the triviality of
[Chapter 6](#chapter-6--the-renormalization-group). Even the finite
renormalized couplings are conventions. Below, `λ_MOM(10) = 0.5` and
`λ_MS-bar(10) = 0.5045` describe the same theory. Only `Γ⁽⁴⁾` at
specified momenta is measured. The QED analogue, the running of `α`, is
in [quantum-field-theory, Chapter 11](../quantum-field-theory/THEORY.md#chapter-11--radiative-corrections-loops-regularization-and-running-α).

### Worked example

`phi4_bubble_msbar` integrates the Feynman parameter by quadrature, and
the result is checked against the closed form `J`. `phi4_mom_beta` gives
the slope of the renormalized vertex. Comparing `Γ⁽⁴⁾` at two scales,
`q = 1000` and `2000` with `m = 1`, recovers `3/(16π²)` to `3 × 10⁻⁷`.
That is the `β` function measured from an amplitude:

```text
  Euclidean bubble, MS-bar finite part (m = 1, mu = 1):
    p^2 =       100: 16 pi^2 Bbar = -2.71646729
  [PASS] Feynman-parameter quadrature vs closed form at p^2 = 100: got -0.01720223, expected -0.01720223 (tol 1e-12)
    p^2 =   1000000: 16 pi^2 Bbar = -11.81554019
  [PASS] Feynman-parameter quadrature vs closed form at p^2 = 1e+06: got -0.07482278, expected -0.07482278 (tol 1e-12)
  running of the MOM coupling, lambda = 0.5, m = 1, mu = 1:
    3/(16 pi^2) = 0.01899772
    q =     0.1: q dGamma4/dq / lambda^2 = 0.00003160
    q =     1.0: q dGamma4/dq / lambda^2 = 0.00264414
    q =    10.0: q dGamma4/dq / lambda^2 = 0.01727460
    q =  1000.0: q dGamma4/dq / lambda^2 = 0.01899720
    Gamma4(q=1000) = 0.52805854, Gamma4(q=2000) = 0.53135055
    [Gamma4(2000) - Gamma4(1000)] / (lambda^2 ln 2) = 0.01899743
  [PASS] two-scale difference of Gamma4 vs 3/(16 pi^2): got 0.01899743, expected 0.01899772 (tol 1e-06)
  [PASS] q dGamma4/dq / lambda^2 at q = 1 vs closed form: got 0.002644143, expected 0.002644143 (tol 1e-12)
  [PASS] q dGamma4/dq / lambda^2 at q = 1000 vs closed form: got 0.0189972, expected 0.0189972 (tol 1e-12)
  [PASS] q dGamma4/dq at q = 0.1 vs (3/16pi^2) q^2/(6 m^2) (decoupling): got 3.159968e-05, expected 3.166287e-05 (tol 2e-07)
  [PASS] q dGamma4/dq at q = 10: integral vs finite difference: got 0.004318651, expected 0.004318651 (tol 1e-08)
```

The slope at `q = m` is 14% of its asymptotic value, and at `q = 0.1m`
it is 0.17%. Below the mass the coupling stops running.

Scheme independence comes next. Take `λ_MOM = 0.5` at `q_ref = 10`.
Convert it to MS-bar at `μ = 10` with `phi4_msbar_from_mom`. Predict
`Γ⁽⁴⁾` at `Q = 1000` in both schemes:

```text
  scheme independence: lambda_MOM given at q_ref = 10, predict Gamma4 at Q = 1000 (m = 1):
    lambda_MOM = 0.5: lambda_MSbar(10) = 0.50448513, MOM 0.52160771, MS-bar 0.52191627, difference 3.086e-04
    lambda_MOM = 0.25: lambda_MSbar(10) = 0.25112128, MOM 0.25540193, MS-bar 0.25544041, difference 3.848e-05
    difference ratio when lambda halves: 8.0179
    Gamma4(q_ref) from lambda_MSbar(10) = 0.49991917 (input 0.5; residual is O(lambda^3))
  [PASS] Gamma4(q_ref) - 0.5 vs -2a^2 lam^3 - a^3 lam^4, a = (3/2)Bbar(q_ref^2): got -8.082652e-05, expected -8.082652e-05 (tol 1e-14)
  [PASS] scheme difference scales as lambda^3: ratio vs 8: got 8.0179, expected 8 (tol 0.05)
```

The two couplings differ at `O(λ²)`, by 0.9%. The two predictions differ
by 0.06%, and halving `λ` divides that difference by 8.02. The scheme
dependence is pushed to the order that was not computed, as it must be.

### Exercises

1. From `λ_B = μ^ε(λ + aλ²/ε)`, derive `β = −ελ + aλ²`. Show that the
   `1/ε` pole cancels in `Γ⁽⁴⁾` at one loop when `a = 3/(16π²)`.
2. Derive the closed form of `J(p²)`. Evaluate `16π²B̄` at the Euclidean
   point `p² = 4m²` with `μ = m`.
3. For `N` real fields with `(λ/4!)(φ·φ)²`, show that the three bubbles
   together carry the group factor `(N + 8)/9` relative to `N = 1`, so
   that `β = (N + 8)λ²/(3·16π²)`. Evaluate the coefficient for `N = 4`,
   the Higgs doublet.
4. Let `λ' = λ + cλ² + dλ³`. Show that `β'(λ')` has the same first two
   coefficients as `β(λ)`.

<details><summary>Answers</summary>

1. Apply `μ d/dμ` to `λ_B`, using `μ dλ/dμ = β`. The `O(λ)` terms give
   `−ελ`, and the finite `O(λ²)` terms, `ελ·2aλ/ε` from the counterterm,
   fix `β = −ελ + aλ²`. Solving the truncated relation exactly instead
   leaves a spurious `−2a²λ³/ε`, which the two-loop double pole
   `a²λ³/ε²` in `λ_B` removes. The
   counterterm `δ_λ = 3λ²/(16π²ε)` cancels `−(λ²/2)·3·(2/ε)/(16π²)`.
2. Write `m² + x(1−x)p²` as `m²(1 − x/x₊)(1 − x/x₋)` and integrate the
   logarithms. `16π²B̄(4m²) = −J(4m²) = −0.49290`.
3. The vertex is `(λ/3)T_abcd` with
   `T_abcd = δ_abδ_cd + δ_acδ_bd + δ_adδ_bc`. The `s`-channel loop gives
   `Σ_ef T_abef T_efcd = (N + 4)δ_abδ_cd + 2δ_acδ_bd + 2δ_adδ_bc`. Adding
   the `t` and `u` channels gives `(N + 8)T_abcd`, against `9T` for
   `N = 1`. For `N = 4` the coefficient is `12/(3·16π²) = 1/(4π²)` =
   0.025330.
4. `β'(λ') = β(λ) dλ'/dλ = (aλ² + bλ³)(1 + 2cλ)`. Re-express in
   `λ' = λ + cλ² + …`: the `λ'³` coefficient is `b + 2ac − 2ac = b`. The
   third coefficient is scheme dependent.
</details>

### Test sketch

```python
def J(p2):                       # closed form, m = 1
    r = math.sqrt(1 + 4 / p2)
    return -2 + r * math.log((r + 1) / (r - 1))
assert abs(qfd.phi4_bubble_msbar(100.0) + J(100.0) / (16 * math.pi**2)) < 1e-12
g1, g2 = qfd.phi4_symmetric_vertex(1000.0, 0.5), qfd.phi4_symmetric_vertex(2000.0, 0.5)
assert abs((g2 - g1) / (0.25 * math.log(2)) - 3 / (16 * math.pi**2)) < 1e-6
assert abs(qfd.phi4_mom_beta(0.5, 0.1) / 0.25 - 3 / (16 * math.pi**2) * 0.01 / 6) < 2e-7
```

---

## Chapter 6 — The Renormalization Group

### Theory

**The Callan–Symanzik equation.** The bare `n`-point vertex `Γ_B⁽ⁿ⁾`
depends on `λ_B`, `m_B` and the regulator, but not on the
renormalization scale `μ`. The renormalized vertex
`Γ⁽ⁿ⁾ = Z^{n/2}Γ_B⁽ⁿ⁾` does depend on `μ`, through `λ(μ)`, `m(μ)` and
`Z(μ)`. Applying `μ d/dμ` at fixed bare quantities gives

    [μ ∂/∂μ + β(λ) ∂/∂λ + γ_m m² ∂/∂m² − nγ(λ)] Γ⁽ⁿ⁾(p_i; λ, m, μ) = 0,

with `γ = ½μ d ln Z/dμ` (Callan 1970, Symanzik 1970). For `λφ⁴/4!` in
MS-bar, `β = 3λ²/(16π²) + O(λ³)`
([Chapter 5](#chapter-5--renormalization-of-φ⁴-theory)) and
`γ_m = λ/(16π²)`. The field anomalous dimension `γ` starts at two loops,
`λ²/(12(16π²)²)`. For the massless four-point vertex, `γ = 0` at this
order, and dimensional analysis together with the equation gives

    Γ⁽⁴⁾(q; λ(μ), μ) = Γ⁽⁴⁾(q; λ(q), q) = λ(q) + O(λ(q)²) with no large log.

A large logarithm `ln(q/μ)` in a fixed-order result is traded for a
coupling evaluated at the physical scale. That trade is *RG improvement*.

**Running and the Landau pole.** Integrating `dλ/dt = bλ²`, with
`b = 3/(16π²)` and `t = ln(μ/μ₀)`, gives

    λ(μ) = λ₀ / (1 − (3λ₀/16π²) ln(μ/μ₀)).

Expanded in `λ₀`, this is the geometric series of leading logarithms
`λ₀Σ(bλ₀t)ᵏ`. Fixed-order perturbation theory keeps only its first two
terms. The sum diverges at the Landau pole, `t_L = 16π²/(3λ₀)`: for
`λ₀ = 1`, `ln(μ_L/μ₀) = 52.64`, or `μ_L ≈ 7 × 10²² μ₀`.

**Wilson's picture.** Wilson (Wilson and Kogut 1974) reads the same
equations as a statement about a theory with a physical cutoff `Λ`.
Split `φ = φ_< + φ_>`, with `φ_>` supported on the shell
`Λ/s < |k| < Λ` (`s > 1` is the rescaling factor; `b` above is the
one-loop coefficient). Integrate `φ_>` out of the Euclidean path integral to
get a new action for `φ_<`. Rescale `k → sk` and `φ → s^Δ φ` to restore
the cutoff. The couplings move, `g → R_s(g)`, and they generate every
operator the symmetry allows. Near the Gaussian fixed point, an operator
`∂ᵏφⁿ` in `d` dimensions has a coupling of mass dimension

    [g] = d − n(d − 2)/2 − k,

and under the rescaling `g → s^{[g]}g`. A coupling is *relevant* if
`[g] > 0`, since it grows toward the infrared, *irrelevant* if
`[g] < 0`, since it dies off, and *marginal* if `[g] = 0`, when loops
decide. In four dimensions `φ²` is relevant, `φ⁴` is marginal, and `φ⁶`
and `(∂φ)²φ²` are irrelevant. That is the power counting of
[Chapter 4](#chapter-4--loops-divergences-and-regularization), read from
the other end. Renormalizable theories are what is left at long
distances of *any* short-distance theory, because the irrelevant
couplings fade as powers of `E/Λ`. This is the basis of effective field
theory.

**Fixed points and their linearization.** Where `β(g*) = 0` the theory
is scale invariant. Linearize, `μ dδg_i/dμ = M_ij δg_j` with
`M_ij = ∂β_i/∂g_j`. An eigenvalue `−y` of `M` is a direction with RG
eigenvalue `y`. It is relevant for `y > 0`. In `d = 4 − ε`, with
dimensionless couplings `r = m²/μ²` and `u = λμ^{−ε}`,

    μ dr/dμ = (−2 + u/16π²) r,     μ du/dμ = −εu + 3u²/(16π²).

The Gaussian point `(0, 0)` has two relevant directions for `ε > 0`. The
Wilson–Fisher point `u* = 16π²ε/3` has eigenvalues `−(2 − ε/3)` and
`+ε`. Only the "temperature" `r` is relevant there, with
`y_t = 2 − ε/3`, so `ν = 1/y_t`.
[Chapter 7](#chapter-7--critical-phenomena-and-universality) turns this
into critical exponents.

**Where it fails: one-loop running cannot be trusted near the pole.**
The Landau pole is where the one-loop approximation has already broken
down. By `t = 50`, `λ ≈ 20`, and the "small" two-loop term
`−(17/3)λ³/(16π²)²` is already 24% of the one-loop term. The two-loop
`β` has its own zero at `λ = 9·16π²/17 ≈ 83.6` instead of a pole.
Starting from `λ₀ = 1`, it reaches only `λ = 23.9` at the one-loop
pole's `t_L`. Two truncations that disagree qualitatively tell you only
that neither applies. Non-perturbatively, `φ⁴` theory in four dimensions
is *trivial*: removing the cutoff at fixed renormalized coupling gives a
free theory (Aizenman 1981 for `d > 4`; Aizenman and Duminil-Copin 2021
for `d = 4`). `φ⁴₄` is an effective theory valid below some `Λ ≲ μ_L`.
The Higgs sector inherits this as an upper bound on its quartic
coupling.

### Worked example

`phi4_running_coupling` gives the closed form, and `phi4_flow_numeric`
integrates the same ODE with DOP853. `phi4_beta_two_loop` and
`rg_stability_matrix` (central differences) handle the rest:

```text
  Landau pole for lambda0 = 1: ln(mu_L/mu0) = 52.637890, mu_L/mu0 = 7.2501e+22
  [PASS] ln(mu_L/mu0) vs ∫_1^∞ dλ/β(λ) by quadrature: got 52.63789, expected 52.63789 (tol 1e-08)
  [PASS] ln(mu_L/mu0) vs 16 pi^2/3: got 52.63789, expected 52.63789 (tol 1e-12)
  one-loop flow from lambda0 = 1: RK (DOP853) vs closed form
    t =   10: lambda = 1.234533 (closed form 1.234533)
    t =   30: lambda = 2.325212 (closed form 2.325212)
    t =   50: lambda = 19.95454 (closed form 19.95454)
    t =   52: lambda = 82.51874 (closed form 82.51874)
  [PASS] RK flow matches the closed form to 1e-8 relative at all four times
  Callan-Symanzik at mu = e^5 mu0, q = e^20 mu0: beta = 5.234876e-03, d Gamma4/d ln mu = 1.566144e-03
  [PASS] d Gamma4/d ln mu vs the O(lambda^3) remainder 2 b^2 lambda^3 ln(q/mu): got 0.001566144, expected 0.001566144 (tol 1e-09)
  q/mu = e^40, lambda(mu) = 1: fixed order Gamma4 = 1.759909, RG-improved lambda(q) = 4.165085
  [PASS] RG-improved closed form vs the RK flow to t = 40: got 4.165085, expected 4.165085 (tol 1e-09)
  two-loop beta: nontrivial zero at lambda = 83.6014; two-loop lambda(t = 52.64) = 23.8971
  [PASS] two-loop zero vs 9 (16 pi^2)/17: got 83.60135, expected 83.60135 (tol 1e-08)
  at t = 50 (lambda = 19.95): |two-loop term| / one-loop term = 0.2387
  [PASS] two-loop/one-loop ratio vs lambda/(9 (16 pi^2)/17): got 0.2386868, expected 0.2386868 (tol 1e-12)
  [PASS] two-loop lambda(t_L): ∫_1^lambda dλ/β2 by quadrature returns t_L: got 52.63789, expected 52.63789 (tol 1e-07)
  Wilson-Fisher point, eps = 1: u*/(16 pi^2) = 0.333333, stability eigenvalues -1.666667, 1.000000
  [PASS] beta_r and beta_u vanish at (r*, u*) (|beta| < 1e-10)
  [PASS] relevant eigenvalue vs -(2 - eps/3): got -1.666667, expected -1.666667 (tol 1e-07)
  [PASS] irrelevant eigenvalue vs +eps: got 1, expected 1 (tol 1e-07)
```

Three lessons. First, the Callan–Symanzik line, with `λ(μ₀) = 0.5`
run at one loop to `μ = e⁵μ₀`: the fixed-order vertex at a fixed `q`
varies with the arbitrary `μ` by `1.57 × 10⁻³`, which is
not zero. But it is `O(λ³)`, the exact remainder `2b²λ³ ln(q/μ)`, and
not the `O(λ²)` size `5.2 × 10⁻³` of `β` itself. Second, at
`q/μ = e⁴⁰` the fixed-order vertex (1.76) and the RG-improved one (4.17)
differ by a factor 2.4. The leading logs are not small corrections
there. Third, the stability matrix at `ε = 1` has one relevant and one
irrelevant direction. That is the structure behind universality.

The power-counting table:

```text
  coupling mass dimensions [g] = d - n(d-2)/2 - k:
    d = 4, n = 2, k = 0: [g] = 2 (relevant)
  [PASS] [g] for n = 2, k = 0, d = 4 vs power counting: got 2, expected 2 (tol 0)
    d = 4, n = 4, k = 0: [g] = 0 (marginal)
  [PASS] [g] for n = 4, k = 0, d = 4 vs power counting: got 0, expected 0 (tol 0)
    d = 4, n = 6, k = 0: [g] = -2 (irrelevant)
  [PASS] [g] for n = 6, k = 0, d = 4 vs power counting: got -2, expected -2 (tol 0)
    d = 4, n = 4, k = 2: [g] = -2 (irrelevant)
  [PASS] [g] for n = 4, k = 2, d = 4 vs power counting: got -2, expected -2 (tol 0)
    d = 3, n = 4, k = 0: [g] = 1 (relevant)
  [PASS] [g] for n = 4, k = 0, d = 3 vs power counting: got 1, expected 1 (tol 0)
    d = 3, n = 6, k = 0: [g] = 0 (marginal)
  [PASS] [g] for n = 6, k = 0, d = 3 vs power counting: got 0, expected 0 (tol 0)
    d = 6, n = 3, k = 0: [g] = 0 (marginal)
  [PASS] [g] for n = 3, k = 0, d = 6 vs power counting: got 0, expected 0 (tol 0)
```

### Exercises

1. Where is the one-loop Landau pole for `λ₀ = 0.1`? Express it as
   `log₁₀(μ_L/μ₀)`.
2. Show that `φⁿ` is marginal at `d_c = 2n/(n − 2)`. Find `d_c` for
   `n = 3`, 4 and 6.
3. In `d = 3` (`ε = 1`), solve `μ du/dμ = −εu + bu²` in closed form.
   Starting from `u = 1` at `μ₀`, find `u` at `μ = μ₀e⁻⁵` and compare
   with `u*`.
4. Show that for the massless vertex the `μ`-dependence of
   `λ(μ) + bλ(μ)² ln(q/μ)` is exactly `2b²λ³ ln(q/μ)` when `λ` runs at
   one loop.

<details><summary>Answers</summary>

1. `t_L = 16π²/(3 × 0.1) = 526.379`, so `μ_L/μ₀ = 10^{228.6}`. That is
   far beyond any physical cutoff, so for weak coupling triviality is no
   practical obstacle.
2. Set `d − n(d − 2)/2 = 0`. This gives `d_c = 6` for `φ³`, 4 for `φ⁴`
   and 3 for `φ⁶`.
3. With `x = 1/u`, `dx/dt = εx − b`, so
   `u(t) = 1/(b/ε + (1/u₀ − b/ε)e^{εt})`. At `t = −5`, `u = 39.051`,
   approaching `u* = 52.638` from below. The IR flow is attracted to the
   Wilson–Fisher point.
4. The derivative is `β(1 + 2bλL) − bλ²` with `L = ln(q/μ)`. With
   `β = bλ²` this is `2b²λ³L`.
</details>

### Test sketch

```python
t = np.array([10.0, 30.0, 50.0])
assert np.allclose(qfd.phi4_flow_numeric(t, 1.0), qfd.phi4_running_coupling(t, 1.0), rtol=1e-8)
assert abs(qfd.phi4_landau_pole(1.0) - 16 * math.pi**2 / 3) < 1e-12
_, ev = qfd.rg_stability_matrix(lambda g: qfd.phi4_beta_epsilon(g, 1.0), qfd.phi4_wilson_fisher_point(1.0))
assert np.allclose(ev, [-5 / 3, 1.0], atol=1e-7)
assert qfd.operator_coupling_dimension(6, 0, 3) == 0 and qfd.operator_relevance(6, 0, 4) == "irrelevant"
```

---

## Chapter 7 — Critical Phenomena and Universality

### Theory

**Exponents.** The Ising model `H = −J Σ_⟨ij⟩ sᵢsⱼ − h Σ sᵢ` is the
lattice version of the Euclidean `φ⁴` theory of
[Chapter 2](#chapter-2--euclidean-field-theory-and-statistical-mechanics).
Its order parameter is `m = ⟨s⟩`. Near `T_c`, with
`t = (T − T_c)/T_c`,

    m ∝ (−t)^β,  χ ∝ |t|^{−γ},  ξ ∝ |t|^{−ν},  C ∝ |t|^{−α},  G(r) ∝ r^{−(d−2+η)} at T_c.

Only two of these exponents are independent. The scaling relations
`α + 2β + γ = 2` (Rushbrooke), `γ = ν(2 − η)` (Fisher) and `2 − α = dν`
(hyperscaling) fix the other three.
[computational-physics, Chapter 10](../computational-physics/THEORY.md#chapter-10--the-2d-ising-model)
samples the 2D model by Metropolis and Wolff and compares it with
Onsager. This chapter asks *why* the exponents take the values they do.

**Mean field.** Replace each neighbour by its average to get the
Curie–Weiss equation, `m = tanh((zJm + h)/T)`, with `T_c = zJ` (`z = 4`
on the square lattice). Expanding `tanh` gives `m² ≈ 3(T_c − T)/T`, so
`β = ½`. Linearizing in `h` above `T_c` gives `χ = 1/(T − T_c)`, so
`γ = 1`. Gaussian fluctuations about the mean field have the
Ornstein–Zernike propagator `1/(k² + ξ⁻²)` with `ξ⁻² ∝ t`, so `ν = ½`
and `η = 0`. In field-theory language, mean field is the saddle point of
the loop expansion
([Chapter 3](#chapter-3--perturbation-theory-from-the-generating-functional)),
or the Gaussian fixed point of
[Chapter 6](#chapter-6--the-renormalization-group).

**Onsager.** The exact square-lattice solution has
`T_c = 2J/(k_B ln(1 + √2)) = 2.269 J/k_B` (Onsager 1944). That is the
self-dual point `sinh(2J/k_BT_c) = 1` of Kramers–Wannier duality,
`tanh K̃ = e^{−2K}`. The exponents are `β = 1/8`, `γ = 7/4`, `ν = 1`,
`η = 1/4` and `α = 0` (a logarithm), all far from mean field. Yang
(1952) derived the spontaneous magnetization,
`M = (1 − sinh⁻⁴(2J/k_BT))^{1/8}`.

**Real-space RG: decimation in 1D.** Summing over every second spin of an
Ising chain is exact:

    Σ_{s=±1} e^{Ks(s₁+s₂)} = A e^{K's₁s₂},  tanh K' = tanh² K,  A = 2√(cosh 2K).

So `Z_N(K) = A^{N/2} Z_{N/2}(K')`, and `ξ = −1/ln tanh K` halves at each
step. The only fixed points are `K = 0` (`T = ∞`) and `K = ∞` (`T = 0`).
Every finite `K` flows to 0, so there is no transition at finite
temperature.

**Migdal–Kadanoff in 2D.** Decimation on a square lattice generates
longer-range and multi-spin couplings. The Migdal–Kadanoff
approximation (Kadanoff 1976; Kardar 2007) first moves bonds to make
one-dimensional chains, doubling the coupling, and then decimates. This
gives `K' = ½ ln cosh 4K`. The approximation has a nontrivial fixed
point `K*`, with `ν = ln 2/ln R'(K*)`. Doing the two steps in the
opposite order gives `K' = ln cosh 2K`; the two orderings are not two
schemes but the two lattice directions of one `b = 2` step, one map being
the other conjugated by `K → 2K`, so `K₂* = 2K₁*` and both give the same
`ν`. The Kramers–Wannier duality `D`, `tanh D(K) = e^{−2K}`, also
conjugates the two maps, so the fixed points are exact duals,
`D(K₁*) = 2K₁*`, i.e. `K₁*` solves `tanh 2K = e^{−2K}`; Onsager's `K_c`,
the self-dual point, lies between them. The bond-moving step is
uncontrolled. It is exact only on hierarchical lattices.

**Wilson–Fisher.** In `d = 4 − ε`, Chapter 6 found one relevant
direction at `u* = 16π²ε/3`, with `y_t = 2 − ε/3`. So
`ν = 1/y_t = ½ + ε/12 + O(ε²)`. The two-loop anomalous dimension
`γ_φ = λ²/(12(16π²)²)` at `u*` gives `η = 2γ_φ = ε²/54`. To `O(ε²)`,
for `N`-component fields (Wilson and Fisher 1972; Wilson and Kogut
1974),

    ν = ½ + (N+2)ε/(4(N+8)) + (N+2)(N²+23N+60)ε²/(8(N+8)³),   η = (N+2)ε²/(2(N+8)²),

which for `N = 1` is `ν = ½ + ε/12 + 7ε²/162`. The exponents depend only
on `d`, `N` and the symmetry, not on the lattice or on `J`. That is
*universality*: every Hamiltonian that flows to the same fixed point
shares its relevant eigenvalues.

**Where it fails: mean field is wrong below d = 4.** Mean field ignores
fluctuations. The Ginzburg criterion compares the fluctuation of `m`
over a volume `ξᵈ` with `m²` itself. The ratio grows like
`|t|^{(d−4)/2}` as `t → 0`, so for `d < 4` fluctuations always win close
enough to `T_c`. Hyperscaling `2 − α = dν` with mean-field values holds
only at `d = 4`. In `d = 2` the mean-field `T_c` is 76% too high, and
`β` is wrong by a factor of 4. Above four dimensions the Wilson–Fisher
point moves to `u* < 0` and the Gaussian point takes over: it keeps one
relevant direction, `r` (the temperature), and is stable within the
critical surface, so mean-field exponents are exact (an RG argument,
proved rigorously for the Ising model by Aizenman 1981).

### Worked example

Mean field against Onsager, with exponents fitted from the module's
solutions by `log_log_slope`:

```text
  square lattice: mean-field T_c = zJ = 4, Onsager T_c = 2/ln(1+sqrt2) = 2.2691853, ratio 1.7627
  [PASS] Onsager T_c is self-dual: sinh(2/T_c) = 1: got 1, expected 1 (tol 1e-14)
  [PASS] Curie-Weiss m > 0 just below zJ and m = 0 just above
  mean field: beta from m(t), t = 1e-6..1e-4: 0.49999; m/sqrt(3t) at t = 1e-6: 1.00000
  mean field: gamma from chi(T - T_c), 1e-3..1e-1: 1.00000; chi(T = 4.1) = 10.00000
  [PASS] mean-field beta vs 1/2: got 0.4999921, expected 0.5 (tol 0.0001)
  [PASS] Landau amplitude m/sqrt(3t) vs 1: got 0.9999996, expected 1 (tol 1e-05)
  [PASS] mean-field gamma vs 1: got 1, expected 1 (tol 1e-05)
  [PASS] chi(T = 4.1) vs Curie-Weiss 1/(T - zJ): got 10, expected 10 (tol 1e-05)
  2D Ising: beta from Yang's M(t), t = 1e-8..1e-6: 0.12500
  [PASS] 2D Ising beta vs 1/8: got 0.125, expected 0.125 (tol 1e-05)
```

The exact decimation is checked against a 256-state sum, followed by
the two Migdal–Kadanoff orderings:

```text
  1D decimation at K = 1: K' = 0.66250137, Z_8(K) = 9160.438723, A^4 Z_4(K') = 9160.438723
  [PASS] Z_8(K): transfer matrix vs 256-state sum (relative): got 1, expected 1 (tol 1e-13)
  [PASS] Z_8(K) = A^4 Z_4(K') exactly (relative): got 1, expected 1 (tol 1e-13)
  [PASS] tanh K' vs tanh^2 K: got 0.5800257, expected 0.5800257 (tol 1e-15)
  [PASS] xi(K')/xi(K) vs 1/2: got 0.5, expected 0.5 (tol 1e-13)
  1D flow K -> K': 1.0000 -> 0.6625 -> 0.3501 -> 0.1137 -> 0.0128 -> 0.0002
  [PASS] 1D flow decreases monotonically toward K = 0 (no finite-T fixed point)
  Migdal-Kadanoff b = 2: K* = 0.304689 (T_c = 3.2820), nu = 1.3383; decimate-first K* = 0.609378 (T_c = 1.6410)
  exact: K_c = 0.440687 (T_c = 2.2692), nu = 1
  [PASS] MK K* by fixed-point iteration of the inverse map agrees: got 0.3046889, expected 0.3046889 (tol 1e-12)
  [PASS] the two MK variants are Kramers-Wannier dual: tanh K2* = exp(-2 K1*): got 0.543689, expected 0.543689 (tol 1e-12)
  [PASS] Onsager K_c is self-dual: tanh K_c = exp(-2 K_c): got 0.4142136, expected 0.4142136 (tol 1e-14)
```

Migdal–Kadanoff brackets the truth, with `T_c = 3.28` and 1.64 against
2.269, and gives `ν = 1.34` against 1. It finds a transition, which 1D
decimation correctly does not, but it is not quantitative.

The `ε`-expansion at `ε = 1` is compared with the 3D Ising values of
Pelissetto and Vicari (2002). It is also checked against Chapter 6's
flow by two independent routes:

```text
  epsilon = 1, N = 1: nu = 0.583333 (O(eps)), 0.626543 (O(eps^2)); eta = 0.018519
  3D Ising (Pelissetto-Vicari 2002): nu = 0.6301, eta = 0.0364
  [PASS] nu to O(eps) vs 1/2 + eps/12: got 0.5833333, expected 0.5833333 (tol 1e-15)
  [PASS] nu to O(eps^2) vs 1/2 + eps/12 + 7 eps^2/162: got 0.6265432, expected 0.6265432 (tol 1e-15)
  [PASS] eta vs eps^2/54: got 0.01851852, expected 0.01851852 (tol 1e-15)
  [PASS] eta = 2 gamma_phi(u*) at the one-loop fixed point: got 0.01851852, expected 0.01851852 (tol 1e-15)
  [PASS] d nu/d eps at eps -> 0 from the stability matrix vs 1/12: got 0.08334722, expected 0.08333333 (tol 0.0001)
```

At first order `ν` is 7% low. The `ε²` term brings it within 0.6% of
0.630. `η` is half its true value at the order shown. The series is
asymptotic, and quantitative 3D values need resummation or the
conformal bootstrap.

### Exercises

1. A chain at `K = 2` has what correlation length? How many exact
   decimations bring `ξ` below one lattice spacing?
2. Mean field on the simple cubic lattice gives `T_c = 6J`. Compare with
   the Monte Carlo value `4.5115 J/k_B` (Pelissetto and Vicari 2002).
   Why is mean field better in 3D than in 2D?
3. Evaluate the `O(ε²)` exponents for `N = 2` (the XY model, superfluid
   helium) at `ε = 1`. The 3D values are `ν ≈ 0.672` and `η ≈ 0.038`.
4. Check `α + 2β + γ = 2` and `2 − α = dν` for mean field at `d = 4`
   and for the 2D Ising model.

<details><summary>Answers</summary>

1. `ξ = −1/ln tanh 2 = 27.296`. Each step halves `ξ`, so it takes
   `⌈log₂ 27.3⌉ = 5` decimations.
2. The ratio is `6/4.5115 = 1.330`, against 1.763 in 2D. More neighbours
   average out fluctuations, and the Ginzburg region shrinks as `d`
   grows.
3. `ν = ½ + 1/10 + 11/200 = 0.6550` and `η = 4/200 = 0.0200`. `ν` is
   2.5% low.
4. Mean field gives `0 + 1 + 1 = 2` and `2 = 4 × ½`. 2D Ising gives
   `0 + ¼ + 7/4 = 2` and `2 = 2 × 1`.
</details>

### Test sketch

```python
assert abs(math.sinh(2 / qfd.onsager_tc()) - 1) < 1e-14
kp, A = qfd.decimate_chain(1.0)
assert abs(A**4 * qfd.ising_ring_partition(4, kp) / qfd.ising_ring_partition_brute(8, 1.0) - 1) < 1e-13
k1, _ = qfd.rg_fixed_point_1d(lambda k: qfd.migdal_kadanoff_2d(k, True), (0.1, 1.0))
k2, _ = qfd.rg_fixed_point_1d(lambda k: qfd.migdal_kadanoff_2d(k, False), (0.1, 2.0))
assert abs(math.tanh(k2) - math.exp(-2 * k1)) < 1e-12
assert np.allclose(qfd.epsilon_expansion_exponents(1.0, 1), (0.5 + 1 / 12 + 7 / 162, 1 / 54), atol=1e-15)
```

---

## Chapter 8 — The Effective Potential and Symmetry Breaking

### Theory

**The effective potential.** For a constant field, the effective action
of [Chapter 3](#chapter-3--perturbation-theory-from-the-generating-functional)
is extensive, `Γ[φ] = (Euclidean volume) × V_eff(φ)`. Expanding,

    V_eff(φ) = Σₙ (1/n!) Γ⁽ⁿ⁾(0, …, 0) φⁿ,

so `V_eff` is the generating function of 1PI vertices at zero momentum.
Since `∂Γ/∂φ = J`, the vacua are the minima of `V_eff`. The curvature
`V_eff''(φ)` at a minimum is the inverse propagator at zero momentum,
the mass². `V_eff` is the quantity that decides whether a symmetry is
broken once fluctuations are included.

**One loop.** The Gaussian integral of
[Chapter 1](#chapter-1--path-integrals-for-fields) gives
`Γ₁ = ½ Tr ln S''[φ]`. For constant `φ`, each real bosonic degree of
freedom with field-dependent mass `m²(φ)` contributes

    V₁ = ½ ∫ d⁴k_E/(2π)⁴ ln(k² + m²(φ)) → (1/64π²) m⁴(φ) [ln(m²(φ)/μ²) − c]   (MS-bar).

Here `c = 3/2` for scalars and fermions, and `c = 5/6` for gauge bosons
in dimensional regularization. The sum over species carries a weight
`(−1)^F n_dof`, so fermion loops count negatively (Coleman and Weinberg
1973). A cutoff gives `Λ⁴`, `m²Λ²` and `m⁴ ln Λ²` terms instead. These
are a polynomial of degree two in `m²`, hence of degree four in `φ`, and
the vacuum-energy, mass and `λ` counterterms absorb them. Their third
`m²`-derivative is regulator independent,
`d³V₁/d(m²)³ = 1/(32π²m²)`.

**Radiative symmetry breaking.** Take massless scalar QED, with
`Φ = φ/√2` and `m_V² = e²φ²`. If `λ` is of order `e⁴`, the photon loop
(three polarizations) competes with the tree term, and the scalar loop
(`O(λ²)`) is negligible:

    V = λφ⁴/4! + (3e⁴φ⁴/64π²)[ln(e²φ²/μ²) − 5/6].

`V'(v) = 0` gives `ln(e²v²/μ²) = 1/3 − 8π²λ/(9e⁴)`. This is a minimum
away from zero although the classical potential has none. The
dimensionless `λ` has been traded for the scale `v`, which is
*dimensional transmutation*. Writing `V = φ⁴(a + B ln φ²)` with
`B = 3e⁴/64π²`, the minimum condition is `a + B ln v² = −B/2`, and then
`V''(v) = 8Bv²`. So

    m_S²/m_V² = 3e⁴v²/(8π²) / (e²v²) = 3e²/(8π²) = 3α/(2π),

independent of `λ` and `μ`. The scalar is light, `m_S ≈ 0.059 m_V` at
`α = 1/137`.

**Convexity.** `W(J) = ln Z(J)` is convex, because `W''` is the
connected two-point function, a variance, and so is `≥ 0`. Its Legendre
transform `Γ` is therefore convex too, with `Γ''(φ_c) = 1/W''(J) > 0`.
A double-well classical potential is not convex between its inflection
points. The loop expansion, `Γ ≈ S + ½ ln S'' + …`, inherits the
non-convexity and becomes complex where `S'' < 0`. The exact `Γ` in
infinite volume is flat between the minima. This is the Maxwell
construction: there `φ_c` is reached by a mixture of the two vacua, not
by a homogeneous state. Zero dimensions make this exact:
`Z(J) = ∫dφ e^{−N s(φ) + Jφ}`, with `N` playing the volume.

**Goldstone's theorem from Γ.** If `Γ` is invariant under
`δφ_a = θT_abφ_b`, then `(∂V/∂φ_a)T_abφ_b = 0` for every `φ`.
Differentiate with respect to `φ_c` and evaluate at a minimum `v`:

    (∂²V/∂φ_c∂φ_a)(T v)_a = 0.

Every broken generator (`Tv ≠ 0`) is a zero eigenvector of the mass
matrix (Goldstone, Salam and Weinberg 1962). This holds to all orders,
because only the symmetry of `Γ` was used. `O(N) → O(N − 1)` leaves
`N − 1` massless modes. In scalar QED the photon eats the Goldstone mode
([quantum-field-theory, Chapter 12](../quantum-field-theory/THEORY.md#chapter-12--symmetry-breaking-goldstone-bosons-and-the-higgs-mechanism)),
but the flat direction of `V_eff` remains.

**Where it fails: complex, non-convex one-loop potentials.** Where
`m²(φ) < 0` the logarithm in `V₁` has an imaginary part,
`|Im V₁| = m⁴(φ)/(64π)`. Weinberg and Wu (1987) showed that it is half
the decay rate per unit volume of the homogeneous state at `φ`, which is
unstable. It is not a correction to an energy. The one-loop `V_eff` is
reliable only where every `m²(φ) > 0` and the logarithms are small. Near
the origin of a double well it is neither.

### Worked example

`cw_one_loop` (MS-bar) is checked against the cutoff integral, then
`scalar_qed_masses` minimizes the scalar-QED potential numerically at
the CODATA value of `α`. `potential_hessian` then finds the Goldstone
direction:

```text
  d^3 V1/d(m^2)^3 at m^2 = 1: MS-bar formula 0.00316629, cutoff integral 0.00316629, 1/(32 pi^2) = 0.00316629
  [PASS] MS-bar V1 vs cutoff V1: third derivative in m^2 (finite differences vs quadrature): got 0.00316629, expected 0.003166287 (tol 1e-08)
  m^2(phi) = -1: Im V1 = 0.00497359
  [PASS] Im V1 vs m^4/(64 pi): got 0.004973592, expected 0.004973592 (tol 1e-15)
  scalar QED, e = sqrt(4 pi alpha) = 0.302822, lambda = 3e^4/(8 pi^2) = 3.1951e-04, mu = 1:
    v = 3.302269, m_V^2 = 1.000000, m_S^2 = 3.484232e-03
    m_S^2/m_V^2 = 3.484232e-03, 3e^2/(8 pi^2) = 3 alpha/(2 pi) = 3.484229e-03, m_S/m_V = 0.05903
  [PASS] v vs (mu/e) exp(1/6 - 4 pi^2 lambda/(9 e^4)) = 1/e: got 3.302269, expected 3.302269 (tol 1e-09)
  [PASS] m_S^2/m_V^2 vs 3e^2/(8 pi^2) (relative): got 1.000001, expected 1 (tol 1e-05)
  [PASS] the ratio does not depend on lambda (lambda -> 0.3 lambda moves v, not the ratio): got 0.003484232, expected 0.003484232 (tol 3.5e-08)
  Hessian of V_eff(phi1, phi2) at (v, 0): eigenvalues 0 m_S^2 (to 1e-5) and 1.00000 m_S^2
  [PASS] one flat (Goldstone) direction: |lambda_min| < 1e-5 m_S^2
  [PASS] radial eigenvalue vs m_S^2 (relative): got 0.9999991, expected 1 (tol 1e-05)
```

`λ = 3e⁴/(8π²)` was chosen so that the minimum sits at `m_V = μ` and the
logarithm vanishes there. Changing `λ` moves `v` but not the mass ratio,
which is fixed by the gauge coupling alone.

Convexity in zero dimensions comes next, with `s(φ) = −φ²/2 + φ⁴/4`.
`double_well_effective_action_0d` performs the Legendre transform exactly by
quadrature and root finding. `Γ` is fixed up to an additive constant set
by the measure `dφ`:

```text
  zero dimensions, s(phi) = -phi^2/2 + phi^4/4: Gamma/N at phi_c = 0 and 0.5 (classical s: 0, -0.109375)
    N =   1: Gamma(0)/N = -1.362293, Gamma(0.5)/N = -1.239499, Gamma''(0)/N = 0.959880
    N =  10: Gamma(0)/N = -0.271933, Gamma(0.5)/N = -0.256934, Gamma''(0)/N = 0.114763
    N = 100: Gamma(0)/N = -0.239708, Gamma(0.5)/N = -0.238386, Gamma''(0)/N = 0.010104
    Laplace (two saddles) at N = 100: -0.239629
  [PASS] Gamma(0)/N at N = 100 vs two-saddle Laplace estimate: got -0.2397076, expected -0.2396293 (tol 0.0003)
    N = 10: min Gamma''/N over phi_c in [-0.9, 0.9] = 0.114763 (s'' at 0 = -1)
  [PASS] exact Gamma is convex: Gamma'' > 0 on the whole grid
  [PASS] Gamma''/N at phi_c = 0.3: second difference vs 1/(N W''(J)): got 0.1259017, expected 0.1259017 (tol 0.0001)
    one-loop Gamma/N at phi = 0, N = 10: 0.023235 + 0.157080i
  [PASS] one-loop Im Gamma/N at phi = 0 vs pi/(2N): got 0.1570796, expected 0.1570796 (tol 1e-15)
```

The classical curvature at the origin is −1. The exact `Γ''/N` there is
+0.96, +0.11 and +0.010 for `N = 1`, 10 and 100. It is positive, and it
flattens toward zero like `1/N`. The gap `Γ(0.5) − Γ(0)` shrinks from
`0.015N` to `0.0013N`, and `Γ(0)/N` approaches the depth of the wells,
`−¼`, as the two-saddle Laplace estimate `−¼ − (ln 2 + ½ ln(π/N))/N`
predicts. The one-loop `Γ` at the origin is complex, with
`Im Γ/N = π/(2N)`. The loop expansion is answering a question about an
unstable state.

### Exercises

1. Show that the cutoff `V₁` minus the MS-bar `V₁` is `a + b m² + c m⁴`
   up to `O(m⁶/Λ²)`, and find `c`.
2. Compute `m_S²/m_V²` for scalar QED at `e = 1`.
3. Use the Laplace estimate for `Γ(0)/N` at `N = 1000` and compare with
   the exact Legendre transform.
4. Repeat the Hessian test for an `O(4)`-symmetric potential with the
   same radial profile. How many zero eigenvalues appear at
   `(v, 0, 0, 0)`?

<details><summary>Answers</summary>

1. Expand `(1/64π²)[(Λ⁴ − m⁴) ln(Λ² + m²) + m⁴ ln m² − Λ⁴/2 + m²Λ²]` in
   `m²/Λ²`. The `m⁴ ln m²` terms cancel, and
   `c = (ln(μ²/Λ²) + 1)/(64π²)`.
2. `3/(8π²) = 0.037995`. The numerical minimum agrees to `1 × 10⁻⁶`
   relative.
3. `−¼ − (ln 2 + ½ ln(π/1000))/1000 = −0.2478116`. The exact value is
   −0.2478124, and the difference, `−7.53 × 10⁻⁷`, is the next Laplace
   term, `−3/(4N²) = −7.5 × 10⁻⁷`.
4. Three, one for each broken generator of `O(4) → O(3)`. In the
   Standard Model these are the three modes eaten by `W±` and `Z`.
</details>

### Test sketch

```python
e = math.sqrt(4 * math.pi * qfd.ALPHA)
v, ms2, mv2 = qfd.scalar_qed_masses(e, 3 * e**4 / (8 * math.pi**2))
assert abs(ms2 / mv2 / (3 * e**2 / (8 * math.pi**2)) - 1) < 1e-5
_, ev = qfd.potential_hessian(lambda x: qfd.scalar_qed_potential(np.linalg.norm(x), e, 3 * e**4 / (8 * math.pi**2)), [v, 0])
assert abs(ev[0]) < 1e-5 * ms2 and abs(ev[1] / ms2 - 1) < 1e-5
assert all(qfd.double_well_effective_action_0d(p, 10)[1] > 0 for p in np.linspace(-0.9, 0.9, 19))
assert abs(np.imag(qfd.cw_one_loop(-1.0)) - 1 / (64 * math.pi)) < 1e-15
```

---

## Chapter 9 — Gauge Theories, Ghosts and BRST

### Theory

Chapters 9 to 11 return to Minkowski conventions, as in the
quantum-field-theory course (`e^{iS}`, metric `(+, −, −, −)`), except
where a formula is marked as Euclidean.

**Non-Abelian gauge invariance.** Let ψ be a multiplet in the fundamental
representation of SU(N), with Hermitian generators `Tᵃ` (a = 1 … N² − 1)
normalized to `Tr(TᵃTᵇ) = ½δᵃᵇ` and closing on `[Tᵃ, Tᵇ] = i f^{abc} Tᶜ`.
Demanding invariance under a local transformation `ψ → U(x)ψ`,
`U = exp(iαᵃ(x)Tᵃ)`, forces a covariant derivative `D_μ = ∂_μ − ig Aᵃ_μ Tᵃ`
with `A_μ → U A_μ U⁻¹ − (i/g)(∂_μU)U⁻¹`; infinitesimally
`δAᵃ_μ = (1/g)∂_μαᵃ + f^{abc} Aᵇ_μ αᶜ = (1/g)(D_μα)ᵃ`. The field strength
`[D_μ, D_ν] = −ig Fᵃ_μν Tᵃ` is

    Fᵃ_μν = ∂_μAᵃ_ν − ∂_νAᵃ_μ + g f^{abc} Aᵇ_μ Aᶜ_ν,     L_YM = −¼ Fᵃ_μν F^{aμν},

and, unlike in QED, it transforms (covariantly) rather than staying
invariant, and the Lagrangian contains cubic and quartic gluon
self-couplings (Yang & Mills 1954). The structure constants are totally
antisymmetric, `f^{abc} = −2i Tr([Tᵃ, Tᵇ]Tᶜ)`, and satisfy the Jacobi
identity, which is what makes `(T_A^a)_{bc} = −i f^{abc}` a representation,
the adjoint, in which the gluons live.

**Casimirs.** Colour factors of diagrams reduce to three numbers.
`Σ_a TᵃTᵃ = C_F·1` in the fundamental; `Σ_a T_AᵃT_Aᵃ = C_A·1` in the
adjoint; `Tr(TᵃTᵇ) = T_F δᵃᵇ`. The completeness relation
`Σ_a Tᵃ_ij Tᵃ_kl = ½(δ_il δ_kj − δ_ij δ_kl/N)` gives

    C_F = (N² − 1)/(2N) = 4/3,    C_A = N = 3,    T_F = ½      (SU(3)).

A quark loop in a gluon line carries `T_F`, a gluon loop `C_A`, and a gluon
emitted and reabsorbed by a quark `C_F`; [Chapter 10](#chapter-10--asymptotic-freedom-and-running-in-qcd)
builds the β function from exactly these.

**Faddeev–Popov.** The path integral `∫DA e^{iS}` over gauge fields
integrates over every gauge orbit's infinite volume; the quadratic operator
of `S` has zero modes (pure gauges), so there is no propagator. QED solves
this by hand ([the photon chapter of the first course](../quantum-field-theory/THEORY.md#chapter-8--the-electromagnetic-field-and-photons)).
Faddeev and Popov (1967) insert

    1 = Δ_FP[A] ∫Dα δ(G(A^α)),     Δ_FP[A] = det(δG(A^α)/δα)|_{G = 0},

factor out the orbit volume `∫Dα` and keep one representative per orbit.
For the Lorenz gauge `G = ∂^μAᵃ_μ − ωᵃ`, averaged over `ω` with weight
`exp(−i∫ω²/2ξ)`, `δG/δα = (1/g)∂^μD_μ` depends on `A` when the group is
non-Abelian. Writing the determinant as a Grassmann integral — `det M`, not
`det M^{−1/2}`, as [Chapter 1](#chapter-1--path-integrals-for-fields) showed —
introduces anticommuting scalar ghosts `c`, `c̄`:

    L = −¼F² − (1/2ξ)(∂^μAᵃ_μ)² + c̄ᵃ(−∂^μD_μ^{ab})cᵇ.

Ghosts have scalar kinetic terms but Fermi statistics: each closed ghost
loop carries a minus sign, which removes the two unphysical gluon
polarizations from loops. In QED `∂^μD_μ = ∂²` and the ghosts decouple.

**BRST.** The gauge-fixed Lagrangian has lost gauge invariance but keeps a
global fermionic symmetry (Becchi, Rouet & Stora 1976). With an
auxiliary field `Bᵃ` replacing `−∂·Aᵃ/ξ`,

    sAᵃ_μ = (D_μc)ᵃ,  sψ = igcᵃTᵃψ,  scᵃ = −(g/2) f^{abc} cᵇcᶜ,  sc̄ᵃ = Bᵃ,  sBᵃ = 0,

and `s² = 0` on every field; on `c` that is precisely the Jacobi
identity. The gauge-fixing and ghost terms are BRST-exact,
`s[c̄ᵃ(∂·Aᵃ + ξBᵃ/2)]`, so changing `ξ` or the gauge condition changes the
action by `s(…)` and leaves physical amplitudes alone. The nilpotent
charge `Q_B` defines physical states as its cohomology,
`Q_B|phys⟩ = 0` modulo `Q_B|χ⟩`. Kugo and Ojima (1979) showed that timelike
and longitudinal gluons pair with `c` and `c̄` into zero-norm quartets that
cancel in every unitarity sum: the S-matrix is unitary on the 2 transverse
polarizations even though the state space has negative-norm states.

**Where it fails: Gribov copies.** All of this assumes `G(A^α) = 0` has one
solution per orbit. Gribov (1978) showed that for large fields the Coulomb
and Landau gauges have several (copies), where `∂·D` has zero modes, and
Singer (1978) that no continuous gauge condition picks one representative
on every orbit of a non-Abelian theory on S⁴. Perturbation theory, near
`A = 0`, never notices; at strong coupling the Faddeev–Popov recipe is
ill-defined. Worse, the ghost integral computes the *signed* determinant, so
copies of opposite sign cancel: on the lattice the BRST-fixed partition
function is `0/0` (Neuberger 1987).

### Worked example

The module builds the Gell-Mann matrices and the generalized Gell-Mann
basis of SU(N), and extracts `f^{abc}`, the adjoint generators and the
Casimirs from traces alone:

```text
SU(3) structure constants f^abc (a < b < c, nonzero), from -2i Tr([T^a, T^b] T^c):
  f123 = +1.000000, f147 = +0.500000, f156 = -0.500000, f246 = +0.500000, f257 = +0.500000, f345 = +0.500000, f367 = -0.500000, f458 = +0.866025, f678 = +0.866025
  [PASS] nonzero independent f^abc: 9, at the textbook index triples
  [PASS] each equals the textbook value (1, ±1/2, √3/2) to 1e-14
  [PASS] f^abc totally antisymmetric (to 1e-14)
  [PASS] Jacobi identity for SU(3): max violation < 1e-14
  [PASS] SU(2) from σ/2: f^abc = ε^abc (to 1e-15)
Casimirs from the matrices (fundamental: Σ TᵃTᵃ; adjoint: (T_A^a)_bc = -i f^abc):
   N   dim   C_F       C_A       T_F       T_A
   2     3   0.750000  2.000000  0.500000  2.000000
   3     8   1.333333  3.000000  0.500000  3.000000
   4    15   1.875000  4.000000  0.500000  4.000000
   5    24   2.400000  5.000000  0.500000  5.000000
  [PASS] SU(2): N²-1 generators, C_F = (N²-1)/2N, C_A = N, T_F = 1/2, T_A = N, Jacobi
  [PASS] SU(3): N²-1 generators, C_F = (N²-1)/2N, C_A = N, T_F = 1/2, T_A = N, Jacobi
  [PASS] SU(4): N²-1 generators, C_F = (N²-1)/2N, C_A = N, T_F = 1/2, T_A = N, Jacobi
  [PASS] SU(5): N²-1 generators, C_F = (N²-1)/2N, C_A = N, T_F = 1/2, T_A = N, Jacobi
  [PASS] generalized Gell-Mann SU(3) generators = λ/2 up to order (same Casimir, same f norm)
  [PASS] SU(3) C_F: got 1.333333333, expected 1.333333333 (tol 1e-14)
  [PASS] SU(3) C_A: got 3, expected 3 (tol 1e-13)
  [PASS] Σ_abc (f^abc)² = N(N²-1) for SU(3): got 24, expected 24 (tol 1e-12)
```

The nine independent nonzero `f^{abc}` of SU(3) come out at the textbook
values, the Jacobi identity holds to rounding, and `C_F = 4/3`, `C_A = 3`,
`T_F = ½` emerge from the matrices for every N tried.

The Gribov problem can be seen in two variables. Take `x ∈ ℝ²`, an action
`S = (|x|² − 1)²` invariant under the "gauge group" SO(2) of rotations,
and the gauge condition `G(x) = x₂ = 0`. Each orbit (a circle of radius
`r`) crosses the gauge slice twice, at `x₁ = ±r`, with
`|∂G/∂θ| = r` at both. The exact integral is
`Z = π∫₀^∞ e^{−(u−1)²} du = (π^{3/2}/2)(1 + erf 1)`:

```text
gauge model S = (|x|² - 1)², x in R², gauge group SO(2), gauge G(x) = x2 = 0:
  Z without gauge fixing (2D quadrature)      = 5.13038121
  Z with Δ = |x1| (both Gribov copies)         = 10.26076242  (ratio 2.000000)
  Z with Δ = |x1|/2 (copies counted)           = 5.13038121
  Z with signed Δ = x1 (ghost determinant)     = 0.0
  [PASS] Z = (π^{3/2}/2)(1 + erf 1), closed form: got 5.1303812, expected 5.1303812 (tol 1e-07)
  [PASS] Z with the copy-corrected FP determinant: got 5.1303812, expected 5.1303812 (tol 1e-07)
  [PASS] naive FP determinant overcounts by the 2 Gribov copies: got 2, expected 2 (tol 1e-07)
  [PASS] signed (ghost) determinant: the copies cancel, Z = 0
```

The naive Faddeev–Popov determinant counts each orbit twice; the true
`Δ`, defined by `1/Δ = Σ_copies 1/|∂G/∂θ|`, is `Δ = r/2` and restores `Z`; and the signed determinant a
ghost integral would produce cancels the copies exactly — the
lattice `0/0` in miniature. The field dependence of `Δ = r` is the
non-Abelian feature: for a translation "gauge group" `x₁ → x₁ + a` with
`G = x₁`, `Δ = 1` and the ghosts would decouple.

### Exercises

1. Prove the SU(N) completeness relation
   `Σ_a Tᵃ_ij Tᵃ_kl = ½(δ_il δ_kj − δ_ij δ_kl/N)` and contract it to get
   `C_F = (N² − 1)/(2N)`.
2. One-gluon exchange between a quark and an antiquark has colour factor
   `Σ_a Tᵃ ⊗ (−Tᵃ*)`. Find its eigenvalues on the colour singlet and the
   octet, and say which channel attracts.
3. In the two-variable model, restrict the gauge slice to `x₁ > 0` (one
   copy per orbit, a "fundamental modular region") and show that
   `Δ = |x₁|` then gives `Z`.
4. Show that `s²Aᵃ_μ = 0` follows from `scᵃ = −(g/2)f^{abc}cᵇcᶜ` and the
   Jacobi identity, and that `s²cᵃ = 0` *is* the Jacobi identity.

<details><summary>Answers</summary>

1. The `Tᵃ` together with `1/√(2N)` form an orthonormal basis of N×N
   matrices under `⟨A, B⟩ = 2 Tr(A†B)`; expanding `E_{il}` in it gives the
   relation, and setting `j = k` and summing gives `C_F δ_il = ½(N − 1/N)δ_il`.
   The run confirms the relation for N = 2, 3, 4.
2. `T_q·T_q̄ = ½(C_R − 2C_F)` with `C_R = 0` (singlet) or `N` (octet):
   `−C_F = −4/3` (once) and `1/(2N) = +1/6` (eight times). The singlet
   attracts — the colour-singlet meson channel.
3. `2π∫₀^∞ x₁ e^{−S} dx₁ = Z = 5.13038121`, as printed by the run.
4. Expanding `s(∂_μcᵃ + g f^{abc}Aᵇ_μcᶜ)` gives terms with one `f`, which
   cancel pairwise, and terms with two, which form a Jacobi sum. For the
   ghost, `s²cᵃ ∝ f^{abe}f^{ecd} cᵇcᶜcᵈ`; the three ghosts anticommute, so
   only the totally antisymmetrized part survives, and that is the
   Jacobi combination.
</details>

### Test sketch

```python
f = qfd.structure_constants(qfd.gell_mann_matrices() / 2)
assert abs(f[0, 1, 2] - 1) < 1e-14 and abs(f[3, 4, 7] - 3**0.5 / 2) < 1e-14
assert qfd.jacobi_violation(f) < 1e-14
for n in (2, 3, 4, 5):
    t = qfd.sun_generators(n)
    assert abs(qfd.quadratic_casimir(t) - (n*n - 1) / (2*n)) < 1e-12
    assert abs(qfd.quadratic_casimir(qfd.adjoint_generators(qfd.structure_constants(t))) - n) < 1e-12
z = qfd.gauge_orbit_partition_function()
assert abs(qfd.gauge_fixed_partition_function("naive") / z - 2) < 1e-9
assert abs(qfd.gauge_fixed_partition_function("signed")) < 1e-12
```

---

## Chapter 10 — Asymptotic Freedom and Running in QCD

### Theory

**The β function.** QCD is SU(3) Yang–Mills theory
([Chapter 9](#chapter-9--gauge-theories-ghosts-and-brst)) coupled to `n_f`
Dirac quarks in the fundamental representation. Renormalized in MS-bar
at scale μ, the coupling `α_s = g²/4π` runs according to

    μ² dα_s/dμ² = −β₀ α_s²/(4π) − β₁ α_s³/(4π)² − …,
    β₀ = (11 C_A − 4 T_F n_f)/3 = 11 − 2n_f/3,     β₁ = 102 − 38n_f/3,

the one-loop coefficient being Gross & Wilczek (1973) and Politzer (1973),
the two-loop one Caswell (1974) and Jones (1974). The coefficients
`β₂`, `β₃` are known (Tarasov, Vladimirov & Zharkov 1980; van Ritbergen,
Vermaseren & Larin 1997) and the module uses all four. The sign of `β₀` is
the whole story. A quark loop in the gluon self-energy screens charge,
exactly as an electron loop does in QED, and contributes `−(4/3)T_F` per
flavour. The gluon loop (with its ghosts) contributes `+(11/3)C_A`. In
background-field gauge that number splits as `11/3 = 4 − 1/3`: an
antiscreening paramagnetic term from the gluon's spin, and the
diamagnetic screening any charged field produces (Nielsen 1981). Asymptotic
freedom needs `β₀ > 0`, i.e. `n_f < 33/2 = 16.5`; nature has 6.

At one loop with fixed `n_f` the flow integrates in closed form:

    1/α_s(Q) = 1/α_s(μ) + (β₀/2π) ln(Q/μ)      ⇔     α_s(Q) = 4π / (β₀ ln(Q²/Λ²)).

This is the λφ⁴ result of [Chapter 6](#chapter-6--the-renormalization-group)
with the sign reversed: there `β > 0` put a Landau pole in the
ultraviolet; here the coupling vanishes logarithmically as Q → ∞ and the
pole moves to the infrared.

**Flavour thresholds.** A quark of mass `m` decouples below `Q ≈ m`
(Appelquist & Carazzone 1975), so the running is piecewise: `n_f = 5` between
`M_Z` and `m_b`, `n_f = 4` down to `m_c`, `n_f = 3` below. In MS-bar,
decoupling is imposed by hand, matching `α_s^{(n_f)}` and `α_s^{(n_f−1)}`
at `μ = m_q`. At one loop α_s is continuous there; from three loops the
matching has a step of relative size `(11/72)(α_s/π)²` at
`μ = m_q(m_q)`, 0.08 % at `m_b` and 0.2 % at `m_c`, which the module
neglects.

**Dimensional transmutation.** With massless quarks the classical QCD
Lagrangian has no scale, yet the quantum theory has one:

    Λ = μ exp(−2π/(β₀ α_s(μ))) = μ exp(−8π²/(β₀ g²(μ))),

independent of μ by the one-loop flow. It replaces the dimensionless `g`
and is non-analytic at `g = 0`, so no order of perturbation theory sees
it. Hadron masses are multiples of Λ. The proton's mass is almost
entirely this, not the quark masses. Λ is a parameter, not an observable:
its value depends on the scheme, on `n_f`, and on the loop order of the
relation that defines it.

**QED runs the other way.** Photons carry no charge, so only the fermion
loops act, and they screen:
`μ dα/dμ = (2α²/3π) Σ_f N_c Q_f²` (the
[radiative-corrections chapter of the first course](../quantum-field-theory/THEORY.md#chapter-11--radiative-corrections-loops-regularization-and-running-α)).
α grows at short distances and has a Landau pole at an absurdly high
scale. QCD's α_s shrinks at short distances and grows at long ones.

### Worked example

The module integrates the β function numerically (`alpha_s_run`,
`loops` = 1…4, thresholds at `m_c(m_c) = 1.27` GeV and
`m_b(m_b) = 4.18` GeV) from `α_s(M_Z) = 0.118` down to the τ mass. The
one-loop result is checked against the closed form segment by segment. The
two-loop result is checked against the exact implicit solution of the
two-loop equation,
`ln(μ²/μ₀²) = [1/(β₀a) + (β₁/β₀²) ln(a/(β₀ + β₁a))]` evaluated between
`a₀` and `a`, where `a = α_s/4π`.

```text
beta0 = (11 C_A - 4 T_F n_f)/3 with C_A, T_F from the SU(3) matrices:
  n_f=3: 9.0000, n_f=4: 8.3333, n_f=5: 7.6667, n_f=6: 7.0000
  [PASS] qcd_beta0 = (11 C_A - 4 T_F n_f)/3 from the matrices, n_f = 0..6
  beta0 = 0 at n_f = 16.500000
  [PASS] asymptotic freedom lost at n_f = 33/2: got 16.5, expected 16.5 (tol 1e-09)
alpha_s(Q) from alpha_s(M_Z) = 0.118, MS-bar, thresholds m_c = 1.27, m_b = 4.18 GeV:
  Q         Q/GeV     1-loop   2-loop   3-loop   4-loop
  M_Z        91.1876  0.1180   0.1180   0.1180   0.1180
  m_b         4.1800  0.2122   0.2236   0.2243   0.2246
  m_tau       1.7768  0.2794   0.3133   0.3174   0.3191
  m_c         1.2700  0.3192   0.3743   0.3828   0.3868
  1 GeV       1.0000  0.3583   0.4444   0.4627   0.4730
  [PASS] 1-loop ODE = closed form 1/α + (β₀/2π) ln(Q/Q') at every scale (1e-10)
  [PASS] 2-loop ODE = exact implicit 2-loop solution at every scale (1e-9)
  at m_tau: 2-loop adds +0.0339, loops 3+4 add +0.0058
  [PASS] 4-loop α_s(m_τ) inside the range of τ-decay determinations, 0.31-0.33
  [PASS] 1-loop α_s(m_τ) is more than 10 % below the 4-loop value
  [PASS] the 1-vs-4-loop gap grows toward low Q (perturbation theory degrades)
Lambda^(5): one loop 87.8 MeV, two loop 211.9 MeV
  [PASS] one-loop Λ⁽⁵⁾ is the same from α_s(Q) at Q = 10, 30, 91, 150 GeV (RG invariant)
  [PASS] one-loop Λ⁽⁵⁾ = M_Z exp(-6π/(23·0.118)) (GeV): got 0.08782708, expected 0.08782708 (tol 1e-09)
  [PASS] two-loop Λ⁽⁵⁾ is RG invariant under two-loop running (1e-9 GeV)
one-loop Lambda^(3) = 142.5 MeV: the one-loop Landau pole of 3-flavour QCD
  [PASS] α_s(Q) = 4π/(β₀ ln(Q²/Λ²)) reproduces α_s(m_c) from Λ⁽³⁾: got 0.31916124, expected 0.31916124 (tol 1e-09)
d(1/alpha)/d ln Q at M_Z: QED (3 leptons) -0.636620, QCD (5 flavours) +1.220188
1/alpha(M_Z), leptons only, one-loop leading log = 132.200  (1/alpha(0) = 137.035999)
  [PASS] QED slope = -(2/3π)·3 = -2/π: got -0.63661977, expected -0.63661977 (tol 1e-06)
  [PASS] QCD slope = +β₀/2π = 23/(6π): got 1.2201879, expected 1.2201879 (tol 1e-06)
  [PASS] 1/α(M_Z) leptonic, against PDG lepton masses: got 132.19968, expected 132.19968 (tol 0.001)
```

`β₀` built from the Casimirs of Chapter 9 matches `11 − 2n_f/3`, and
vanishes at `n_f = 16.5`. At `m_τ` one loop gives `α_s = 0.279`. Two loops add
`+0.034`, the third and fourth loops another `+0.006`, landing at
`0.319`. The τ hadronic width gives α_s(m_τ) ≈ 0.31–0.33 (Davier et al.
2014, and the analyses reviewed by the Particle Data Group, Navas et al. 2024), the spread coming from how its
perturbative series is resummed. One-loop running is not enough at this
level: the two-loop term of the β function is suppressed only by
`β₁α_s/(4πβ₀)`, which is not small once α_s ≈ 0.3.
`Λ⁽⁵⁾` is 87.8 MeV at one loop and 211.9 MeV at two. The two values
are the same physics written with differently defined Λ. Each is exactly
RG-invariant under its own running. The slopes of `1/α` have opposite
signs: QED's leptons screen, and QCD's gluons antiscreen. With leptons
only, `1/α` runs from 137.036 to 132.200 at `M_Z` at leading-logarithmic
order; the full one-loop lepton loops, with the non-logarithmic terms the
leading log omits, give 132.73. Hadronic vacuum polarization, taken from
data, supplies the remaining ≈ 3.8 down to the measured 128.9.

**Where it fails.** The one-loop coupling hits its pole at
`Λ⁽³⁾ = 142.5` MeV. Already at 1 GeV the loop orders disagree badly
(0.358 at one loop, 0.473 at four), and the series no longer converges
usefully. Below
about 1 GeV quarks and gluons are confined into hadrons, and α_s itself
stops being a useful variable. The pole is an artifact of truncating
perturbation theory, not a physical singularity, and the
non-perturbative regime belongs to the lattice
([Chapter 12](#chapter-12--lattice-field-theory)).

### Exercises

1. For SU(N) with `n_f` fundamental Dirac flavours, find the `n_f` at
   which asymptotic freedom is lost. Evaluate it for SU(2) and SU(4).
2. Show that `β₁` changes sign at `n_f = 153/19`. For `n_f` just below 16.5
   the two-loop β function then has an infrared fixed point
   `α* = −4πβ₀/β₁` (Banks & Zaks 1982). Evaluate it for `n_f = 16`.
3. At what Q does the one-loop three-flavour α_s, run from α_s(m_c),
   reach 1?
4. Locate the one-loop Landau pole of QED with the three charged leptons
   only.

<details><summary>Answers</summary>

1. `11N − 2n_f = 0`: `n_f = 11N/2`, i.e. 11 for SU(2) and 22 for SU(4).
2. `102 − 38n_f/3 = 0` at `n_f = 8.0526`. At `n_f = 16`, `β₀ = 1/3` and
   `β₁ = −302/3`, so `α* = 4π/302 = 0.04161`: a weakly coupled conformal
   theory in the infrared.
3. `Q = Λ⁽³⁾ e^{2π/9} = 0.2864` GeV. That is far inside the region where
   one loop cannot be trusted.
4. `1/α(μ) = 1/α − (2/3π) Σ_ℓ ln(μ/m_ℓ) = 0` gives
   `ln μ = [3π/(2α) + ln(m_e m_μ m_τ)]/3`, μ ≈ 10^92.14 GeV, far beyond
   the Planck scale. QED's pole is a matter of principle, not of practice.
</details>

### Test sketch

```python
assert abs(qfd.qcd_beta0(16.5)) < 1e-12 and qfd.qcd_beta0(6) > 0
q = qfd.M_TAU_GEV
assert abs(qfd.alpha_s_run(q, loops=1) - 1 / (1/0.118 - 23/(6*math.pi) * math.log(91.1876/4.18)
                                              - 25/(6*math.pi) * math.log(4.18/q))) < 1e-10
assert 0.31 < qfd.alpha_s_run(q, loops=4) < 0.33
lam = [qfd.lambda_qcd_one_loop(qfd.alpha_s_run(Q), Q, 5) for Q in (10, 30, 150)]
assert max(lam) - min(lam) < 1e-12
assert qfd.qed_inverse_alpha_leptonic(91.1876) < 1 / qfd.ALPHA
```

---

## Chapter 11 — Anomalies, Instantons and Topology

### Theory

**Classical versus quantum symmetries.** A massless Dirac fermion coupled
to a photon has two classically conserved currents, `j^μ = ψ̄γ^μψ` and
`j⁵^μ = ψ̄γ^μγ⁵ψ`. Every regulator of the triangle diagram `⟨j⁵ j j⟩`
must give up one of them. The diagram is linearly divergent, so its value
depends on how the loop momentum is routed. Keeping the vector current
conserved, as gauge invariance demands, fixes the axial divergence
(Adler 1969; Bell & Jackiw 1969):

    ∂_μ j⁵^μ = 2im ψ̄γ⁵ψ − (e²/8π²) F_μν F̃^{μν},     F̃^{μν} = ½ ε^{μνρσ} F_ρσ,

for one fermion of charge `e`, with `ε^{0123} = +1`, `γ⁵ = iγ⁰γ¹γ²γ³` and
`Eⁱ = F^{i0}`; then `F_μνF̃^{μν} = −4 E·B` and the convention-free form is
`∂_μ j⁵^μ = 2im ψ̄γ⁵ψ + (e²/2π²) E·B`. The opposite sign of `ε^{0123}`
flips the sign in front of `FF̃` (not of `E·B`). Fujikawa (1979) located the anomaly in the path
integral itself. The classical action is invariant under
`ψ → e^{iαγ⁵}ψ`, but the fermion measure `DψDψ̄` is not. Its Jacobian,
regulated gauge-invariantly with `e^{−D̸²/M²}`, survives the limit
M → ∞ and reproduces the `FF̃` term exactly. In Euclidean space the integrated anomaly
counts zero modes of the Dirac operator, `n₊ − n₋`: the Atiyah–Singer
index. That is why its coefficient is an integer-valued, topological
quantity. It receives no corrections beyond one loop (Adler & Bardeen
1969).

**π⁰ → γγ.** The isovector axial current of the u and d quarks,
`ūγ^μγ⁵u − d̄γ^μγ⁵d`, has the anomaly above multiplied by
`N_c Σ_q (±)Q_q² = N_c(Q_u² − Q_d²) = N_c/3` (for the current with
`τ³/2`, the normalization in which `f_π = 92` MeV, the factor is
`N_c Tr[(τ³/2)Q²] = N_c/6`; the two conventions give the same rate).
Without it, current algebra forces the decay amplitude to vanish in the
chiral limit. With PCAC, `⟨0|j⁵^μ|π⁰⟩ = i f_π p^μ`, the anomaly
fixes the amplitude completely:

    Γ(π⁰ → γγ) = (α² m_π³ / 64π³ f_π²) · (N_c/3)²,     f_π ≈ 92 MeV.

With the measured quark charges held fixed, the rate is quadratic in the
number of colours. What it measures is `N_c(Q_u² − Q_d²)`; with
hypercharges chosen anomaly-free for a general `N_c` that combination is
1 for every `N_c`, so the width counts colours only together with the
charges 2/3 and −1/3 that other experiments determine.

**Gauge anomalies must cancel.** If a current coupled to a gauge field is
anomalous, gauge invariance fails, and BRST invariance and unitarity
([Chapter 9](#chapter-9--gauge-theories-ghosts-and-brst)) go with it
(Gross & Jackiw 1972). For left-handed Weyl fermions the condition is
`Tr(Tᵃ{Tᵇ, Tᶜ}) = 0` summed over all of them, for every triple of gauge
generators. In one Standard-Model generation, with hypercharge
`Q = T₃ + Y`, the conditions are:

- `ΣY³ = 0`;
- `ΣY = 0` (the mixed gauge–gravitational anomaly);
- `SU(3)²U(1)` and `SU(2)²U(1)`, each a sum of Y over coloured fields
  or over doublets;
- `SU(3)³`, which vanishes because QCD is vectorlike.

There is one more condition, Witten's (1982) global SU(2) anomaly: the
number of doublets must be even. With the measured hypercharges, quarks
and leptons cancel each other only when `N_c = 3`; with hypercharges
re-chosen for each `N_c`, every perturbative anomaly can be cancelled for
any `N_c`, and only Witten's condition, `N_c` odd, survives.

**Instantons.** In Euclidean time
([Chapter 2](#chapter-2--euclidean-field-theory-and-statistical-mechanics))
the double well `V = λ(x² − a²)²` (ħ = m = 1) has a finite-action
solution of `ẍ = +V'(x)`, motion in the inverted potential, running from
one minimum to the other:

    x(τ) = a tanh(ωτ/2),   ω = √(8λ) a,   S₀ = ∫ẋ²dτ = ∫_{−a}^{a} √(2V) dx = (4√2/3)√λ a³.

Summing over dilute chains of instantons and anti-instantons
exponentiates. The one-loop determinant, with its zero mode traded for
the instanton's position, gives the splitting

    E₁ − E₀ = 2ω √(6S₀/π) e^{−S₀} (1 − 71/(72S₀) + …)

(Coleman 1985; Zinn-Justin 2002). The exponent agrees with WKB
([the WKB chapter of the advanced course](../advanced-quantum-mechanics/THEORY.md#chapter-7--the-wkb-approximation-and-semiclassical-physics)).
The instanton is the path integral's version of that exponent
([its path-integral chapter](../advanced-quantum-mechanics/THEORY.md#chapter-8--path-integrals-in-quantum-mechanics)).

**Winding and θ vacua.** In Yang–Mills theory in the gauge `A₀ = 0`, the
classical vacua are pure gauges `U(x)`, maps from space (S³) to SU(2).
They are labelled by a winding number `n ∈ π₃(SU(2)) = ℤ`. The
BPST instanton (Belavin et al. 1975) tunnels from `n` to `n + 1`. It has
action `8π²/g²` and topological charge
`Q = (g²/32π²)∫F^aF̃^a d⁴x = 1`. The energy eigenstates are
`|θ⟩ = Σ_n e^{inθ}|n⟩`. Equivalently, a term `θ(g²/32π²)FF̃` is added to
the Lagrangian. Through the anomaly, θ mixes with the phases of the quark
masses, and instantons make the η′ heavy ('t Hooft 1976). On a lattice,
the analogous charge of a 2D U(1) field is `Q = (1/2π)Σ_p arg U_p`. On a
torus it is exactly an integer, because the unwrapped plaquette angles
sum to zero (Lüscher 1982).

### Worked example

The anomaly with `f_π = 92.1` MeV, `m_π⁰ = 134.9768` MeV, and α from
CODATA 2022; then the anomaly sums in exact rational arithmetic:

```text
pi0 -> gamma gamma, m_pi = 134.9768 MeV, f_pi = 92.1 MeV, 1/alpha = 137.035999:
  N_c = 3: Gamma = 7.7796 eV    N_c = 1: Gamma = 0.8644 eV    measured (PrimEx-II): 7.80 +- 0.12 eV
  [PASS] Γ(N_c = 3) = α² m³/(64π³ f²) (eV): got 7.7796344, expected 7.7796344 (tol 1e-09)
  [PASS] Γ(N_c = 1)/Γ(N_c = 3) = 1/9: got 0.11111111, expected 0.11111111 (tol 1e-12)
  [PASS] N_c = 3 agrees with experiment within its 0.12 eV error
  [PASS] N_c = 1 is excluded by a factor of 9
one SM generation (left-handed Weyl fields, Q = T3 + Y), exact sums:
  U1^3: 0, grav^2 U1: 0, SU3^2 U1: 0, SU2^2 U1: 0, SU3^3: 0, SU2 Witten: 4
  [PASS] Σ Y³ = 6(1/6)³ + 3(-2/3)³ + 3(1/3)³ + 2(-1/2)³ + 1³ = 0 by hand and by the function
  [PASS] every gauge and mixed gauge-gravity anomaly vanishes
  [PASS] Witten SU(2) anomaly: 4 doublets per generation (even)
  Sum Y^3: quarks -3/4, leptons 3/4
  [PASS] quarks and leptons cancel each other: ΣY³ = -3/4 and +3/4
  [PASS] N_c = 1: ΣY³ = (3 - N_c)/4 = 1/2, SU(2)²U(1) = (N_c - 3)/6 = -1/3
  [PASS] N_c = 2: ΣY³ = (3 - N_c)/4 = 1/4, SU(2)²U(1) = (N_c - 3)/6 = -1/6
  [PASS] N_c = 4: ΣY³ = (3 - N_c)/4 = -1/4, SU(2)²U(1) = (N_c - 3)/6 = 1/6
  [PASS] N_c = 5: ΣY³ = (3 - N_c)/4 = -1/2, SU(2)²U(1) = (N_c - 3)/6 = 1/3
```

`N_c = 3` gives 7.78 eV, within the PrimEx-II measurement of
7.80 ± 0.12 eV (Larin et al. 2020). `N_c = 1` would give 0.86 eV. The
quarks contribute `ΣY³ = −3/4` and the leptons `+3/4`. With any other
`N_c`, `ΣY³ = (3 − N_c)/4` and the theory is inconsistent.

The double well, exact against semiclassical. The exact splitting comes
from diagonalizing the finite-difference Hamiltonian `fd_hamiltonian` of
the shared core, on two grids with one Richardson step:

```text
double well V = lam (x^2 - 1)^2, hbar = m = 1; instanton x(tau) = tanh(omega tau / 2):
  S0 = 4: lam = 4.5000, omega = 6.0000, int xdot^2 dtau = 4.00000000
  [PASS] instanton action ∫ẋ² dτ = (4√2/3)√λ: got 4, expected 4 (tol 1e-06)
  [PASS] x(τ) solves the Euclidean equation ẍ = +V'(x) (to 1e-5)
  S0    omega    E1-E0 (exact)   dilute gas      ratio   (ratio-1) S0   with 1-71/(72 S0)
     4   6.000   4.145071e-01    6.074828e-01   0.6823   -1.2707        0.9056
     6   9.000   1.219138e-01    1.510365e-01   0.8072   -1.1569        0.9659
     8  12.000   2.717059e-02    3.147031e-02   0.8634   -1.0930        0.9848
    10  15.000   5.318836e-03    5.952195e-03   0.8936   -1.0641        0.9914
    12  18.000   9.664523e-04    1.058912e-03   0.9127   -1.0478        0.9944
  [PASS] exact splitting converged in the grid: n = 1600 vs 2400, wider box (rel. 1e-6)
  [PASS] dilute-gas ratio rises monotonically toward 1 as S0 grows
  [PASS] (ratio - 1)·S0 at S0 = 12 approaches -71/72: got -1.0477935, expected -0.98611111 (tol 0.07)
  [PASS] with the two-loop factor, within 1 % for S0 >= 10
```

The instanton satisfies its equation of motion, and its action integrates
to `S₀`. The dilute-gas splitting overestimates the exact one by an
amount that falls like `1/S₀`: `(ratio − 1)·S₀` creeps toward `−71/72`.
With the two-loop factor included, the error is below 1 % from `S₀ = 10`
on.

Winding numbers survive gauge transformations and deformations:

```text
winding numbers of e^(i k phi), k = -2, 0, 1, 3: [-2, 0, 1, 3]
  [PASS] winding number of e^{ikφ} = k
8x8 U(1) lattice, flux-q field gauge-transformed and deformed: Q = [-2, 0, 1, 3]
  a random (rough) field: Q = -1
  [PASS] Q = q exactly, despite gauge transformation and deformation
  [PASS] even a random field has integer Q (the torus forces it)
```

**Where it fails.** One might expect the anomaly to be a small radiative
correction to a symmetry. It is not. The π⁰ width is *all* anomaly,
exact at one loop (Adler–Bardeen), and its `N_c²` dependence is a factor
of 9. Instanton effects, conversely, are invisible at every order of
perturbation theory: at fixed `ω`, `S₀ = ω³/(12λ)`, and `e^{−S₀}` has a
vanishing Taylor series in `λ`.

### Exercises

1. Recompute Γ(π⁰ → γγ) with `f_π = 130.2/√2` MeV and show `Γ ∝ 1/f_π²`.
2. Add a right-handed neutrino (a gauge singlet, `Y = 0`) to a generation.
   Do any anomaly sums change?
3. For what `S₀` is the dilute-gas splitting `10⁻⁶ ω`?
4. Show that on an L×L torus, `Σ_p θ_p = 0` for the unwrapped plaquette
   angles, so `Q = (1/2π)Σ_p arg e^{iθ_p}` is an integer.

<details><summary>Answers</summary>

1. 7.7855 eV, larger by `(92.1/92.065)²`.
2. No: a singlet with `Y = 0` contributes to no sum. It does matter if
   `B − L` is gauged: `Σ(B − L)³ = −1` per generation without it, and 0
   with it.
3. `2√(6S₀/π) e^{−S₀} = 10⁻⁶` at `S₀ = 16.2255`.
4. Each link appears in exactly two plaquettes, with opposite orientation,
   so the angles cancel in the sum. Then `Σ arg e^{iθ_p}` differs from
   `Σ θ_p = 0` by a multiple of 2π.
</details>

### Test sketch

```python
assert abs(qfd.pi0_two_photon_width(3) - 7.78) < 0.01
assert abs(qfd.pi0_two_photon_width(1) * 9 - qfd.pi0_two_photon_width(3)) < 1e-12
assert all(v == 0 for k, v in qfd.sm_anomaly_sums().items() if k != "SU2 Witten")
assert qfd.sm_anomaly_sums(n_c=5)["U1^3"] == Fraction(-1, 2)
lam = qfd.double_well_parameters(10.0)[0]
ratio = qfd.double_well_splitting_exact(lam) / qfd.double_well_splitting_instanton(lam, correction=True)
assert abs(ratio - 1) < 0.01
assert round(qfd.u1_topological_charge(qfd.u1_charge_q_field(8, 3))) == 3
```

---

## Chapter 12 — Lattice Field Theory

### Theory

**Lattice regularization.** Put Euclidean spacetime
([Chapter 2](#chapter-2--euclidean-field-theory-and-statistical-mechanics))
on a hypercubic lattice of spacing `a`. Momenta then live in the Brillouin
zone `|p_μ| ≤ π/a`, so `π/a` is an ultraviolet cutoff. Unlike the
regulators of [Chapter 4](#chapter-4--loops-divergences-and-regularization),
it needs no perturbative expansion, and it keeps gauge invariance exact.
A real scalar with `λφ⁴/4!` becomes (a = 1)

    S = Σ_x [ ½ Σ_μ (φ(x+μ̂) − φ(x))² + ½ m² φ(x)² + (λ/24) φ(x)⁴ ],

whose free propagator is `1/(p̂² + m²)`, with lattice momentum
`p̂_μ = 2 sin(p_μ/2)`. Gauge fields live on links, as parallel
transporters `U_μ(x) = e^{iagA_μ(x)}`, transforming as
`U_μ(x) → Ω(x) U_μ(x) Ω†(x+μ̂)`. The smallest gauge-invariant loop is the
plaquette `U_p = U_μ(x)U_ν(x+μ̂)U_μ†(x+ν̂)U_ν†(x)`. Wilson's (1974)
action is

    S_W = β Σ_p (1 − (1/N) Re Tr U_p),     β = 2N/g²  (SU(N), d = 4);
    S_W = β Σ_p (1 − cos θ_p),             β = 1/(g²a^{4−d})  (U(1)),

and `1 − cos θ_p ≈ ½a⁴g²F_μν²` reproduces `¼∫F²` as a → 0.

**Monte Carlo.** `⟨O⟩ = ∫DU O e^{−S}/Z` is estimated from a Markov chain
whose stationary distribution is `e^{−S}/Z`. The Metropolis rule
satisfies detailed balance (Metropolis et al. 1953). The
[Ising chapter of computational-physics](../computational-physics/THEORY.md#chapter-10--the-2d-ising-model)
proves this, checks it on exact transition matrices, and measures
critical slowing down for Ising spins. Here we build on it. Variables
that share no plaquette (or no bond) can be updated simultaneously, so
links are swept in four interleaved sublattices and Ising spins in a
checkerboard. Successive measurements are correlated over the integrated
autocorrelation time `τ_int = ½ + Σ_{t≥1} ρ(t)`, which we sum up to the
smallest window `W ≥ 6τ_int(W)` (the automatic windowing of Madras and
Sokal 1988). The true error of a mean of N samples is
`σ√(2τ_int/N)`, not `σ/√N`. Binning estimates it without computing ρ.
Average blocks of `2^k` successive samples; once blocks outlast
`τ_int`, the block means are independent, and the naive error of the
blocks plateaus at the true one (Flyvbjerg & Petersen 1989).

**An exactly solvable gauge theory.** In two dimensions, with open
boundaries, axial gauge sets all links of one direction (and one column
of the other) to 1. The remaining links are then in one-to-one
correspondence with the plaquettes, whose angles become independent
variables. So
`⟨cos θ_p⟩ = I₁(β)/I₀(β)`, and a Wilson loop of area A has
`⟨W⟩ = (I₁/I₀)^A`, an area law at every β, with string tension
`σa² = −ln(I₁(β)/I₀(β))`. On an L×L torus the character expansion gives
`Z = Σ_n I_n(β)^V`, with V = L² plaquettes; its `n ≠ 0` terms are
finite-volume corrections.

**Continuum limit and scaling.** A lattice result means something only
as `a → 0` at fixed physics. In 2D U(1), `β = 1/(g²a²)`, and the
dimensionless `σ/g² = β·σa²` must approach its continuum value, the
Coulomb energy `g²/2` per unit length between opposite charges, with
`O(a²)` scaling violations. In asymptotically free 4D theories the same
logic, through [Chapter 10](#chapter-10--asymptotic-freedom-and-running-in-qcd)'s
`Λ = μ e^{−8π²/(β₀g²)}`, gives `aΛ = exp(−4π²β/(Nβ₀))`: β → ∞ is the
continuum limit.

### Worked example

Compact U(1) on an 8×8 torus. The Bessel-function value is first checked
against direct θ integrals. Then three couplings are run side by side
(3000 sweeps after 200 of thermalization), with binned errors:

```text
2D compact U(1), Wilson action, 8x8 torus, Metropolis, 3000 sweeps per beta (seed 7):
  [PASS] β = 1.0: I1/I0 from Bessel functions = ratio of θ integrals (1e-13)
  [PASS] β = 2.0: I1/I0 from Bessel functions = ratio of θ integrals (1e-13)
  [PASS] β = 4.0: I1/I0 from Bessel functions = ratio of θ integrals (1e-13)
  beta  <cos theta_p> MC        exact (V = 64)  I1/I0 (V = inf)  tau_int  naive err  binned err  accept
    1   0.44615 +- 0.00200   0.446390        0.446390          1.14    0.00136    0.00200     0.733
    2   0.69759 +- 0.00156   0.697775        0.697775          1.66    0.00094    0.00156     0.558
    4   0.86453 +- 0.00079   0.863530        0.863523          1.66    0.00045    0.00079     0.393
  [PASS] β = 1.0: MC within 3 binned standard errors of the exact value
  [PASS] β = 2.0: MC within 3 binned standard errors of the exact value
  [PASS] β = 4.0: MC within 3 binned standard errors of the exact value
  [PASS] finite-volume (character expansion n != 0) correction below 1e-5 at V = 64 for β <= 4
  tau_int of Q^2 (sweeps): beta=1: 0.8, beta=2: 2.6, beta=4: 33.3;  Q visited at beta=4: -2..1
  [PASS] topological charge decorrelates ever more slowly as β grows (τ_Q rises 10x from β=1 to 4)
  [PASS] at β = 4 the charge is 10x slower than the plaquette
continuum limit: sigma/g^2 = beta * sigma a^2 -> 1/2, with O(a^2) = O(1/beta) corrections
  beta =     1: sigma a^2 = 8.065623e-01, sigma/g^2 = 0.806562, beta (sigma/g^2 - 1/2) = 0.30656
  beta =     4: sigma a^2 = 1.467352e-01, sigma/g^2 = 0.586941, beta (sigma/g^2 - 1/2) = 0.34776
  beta =    16: sigma a^2 = 3.228793e-02, sigma/g^2 = 0.516607, beta (sigma/g^2 - 1/2) = 0.26571
  beta =    64: sigma a^2 = 7.874429e-03, sigma/g^2 = 0.503963, beta (sigma/g^2 - 1/2) = 0.25366
  beta =   256: sigma a^2 = 1.956953e-03, sigma/g^2 = 0.500980, beta (sigma/g^2 - 1/2) = 0.25090
  [PASS] σ/g² at β = 256 → 1/2 (2D Coulomb: linear potential g²/2): got 0.50098008, expected 0.5 (tol 0.001)
  [PASS] β(σ/g² − 1/2) → 1/4 (asymptotics of I1/I0): got 0.25089999, expected 0.25 (tol 0.002)
```

All three Monte Carlo plaquettes agree with the exact torus value within
1.3 binned standard errors (β = 1 and 2 within 0.2). Those errors exceed the naive ones by about
`√(2τ_int)`. Topology is the slow mode. The integrated autocorrelation
time of `Q²` (with `Q` the integer charge of
[Chapter 11](#chapter-11--anomalies-instantons-and-topology)) grows
from 0.8 to 33.3 sweeps between β = 1 and β = 4. Meanwhile the
plaquette's stays below 2. The 3000-sweep run under-samples topology at
β = 4: `Q` changes only 53 times, and its ⟨Q²⟩ = 0.221 is less than half
the exact 0.482, while the plaquette of the same run passes its test. A
15,000-sweep run (same seed) gives ⟨Q²⟩ = 0.476 ± 0.042 and
τ_int(Q²) = 34.9; the short run's 33.3 is close, but with 53 changes of
`Q` it carries a statistical error of about half its size. The string
tension approaches its continuum
value `σ/g² → ½`, and `β(σ/g² − ½) → ¼` exhibits the O(a²) correction
`g²a²/4`.

The 2D Ising model at `T_c` on a 4×4 torus, which can be enumerated
exactly (65,536 states, cross-checked by a 16×16 transfer matrix). We
use 16 checkerboard chains:

```text
2D Ising, 4x4 torus at T_c = 2.269185: exact <E>/N = -1.565624, <|M|>/N = 0.843860, C/N = 0.783267
  [PASS] enumeration <E>/N = T² d ln Z/dT / N from the 16x16 transfer matrix: got -1.5656238, expected -1.5656238 (tol 1e-07)
  Metropolis (checkerboard, 16 chains x 2000 sweeps, seed 3): <E>/N = -1.56546
  binning: error vs block length 2^k: 0.00280, 0.00342, 0.00387, 0.00414, 0.00424
  tau_int = 1.201 sweeps; binned/naive = 1.512, sqrt(2 tau_int) = 1.550
  [PASS] Metropolis <E>/N within 3 binned errors of the exact value
  [PASS] binned error / naive error ≈ √(2τ_int) (within 5 %)
```

The Monte Carlo energy agrees within the binned error. The binned error
exceeds the naive one by 1.51, against `√(2τ_int)` = 1.55.

Lattice actions and fermions:

```text
  [PASS] φ⁴ action of a constant field = V(m²φ²/2 + λφ⁴/24): got 23.938133, expected 23.938133 (tol 1e-09)
  [PASS] plane wave: kinetic term = (L/4)·p̂², lattice momentum p̂ = 2 sin(k/2): got 4.9385325, expected 4.9385325 (tol 1e-09)
naive lattice fermion: zero modes in d = 1..4: [2, 4, 8, 16]
Wilson fermions (r = 1, m = 0), d = 4: mass (1/a) -> multiplicity: 0: 1, 2: 4, 4: 6, 6: 4, 8: 1
  [PASS] naive fermions: 2^d species (16 in 4D)
  [PASS] Wilson: one massless species; doublers at 2k/a with multiplicity C(4, k)
```

**Where it fails.**

- *Critical slowing down.* The continuum limit is a critical point:
  `ξ/a → ∞`. Local updates need ~`(ξ/a)^z` sweeps, with `z ≈ 2` for Metropolis, to
  decorrelate. Topological sectors are worse still. Changing `Q` requires
  passing through rough configurations whose action cost grows with β,
  and the charge freezes, as the growth of `τ` for `Q²` above begins to
  show.
- *Fermion doubling.* The naive lattice Dirac operator
  `γ_μ sin(p_μa)/a` vanishes at every corner of the Brillouin zone, not
  just at `p = 0`, so one lattice fermion describes 2^d = 16 species in
  4D. Their chiralities alternate, so the axial anomaly of Chapter 11
  cancels among them. Nielsen and Ninomiya (1981) proved that this is
  unavoidable: a local, Hermitian, translation-invariant lattice action
  with exact chiral symmetry has doublers. Wilson's term
  `(r/2)a ψ̄(−□)ψ` gives the doublers masses `2r n_π/a`, where `n_π` is
  the number of momentum components equal to π. That removes them in the
  continuum, at the price of breaking chiral symmetry explicitly. The
  Ginsparg–Wilson (1982) relation is the modern way around the theorem.

### Exercises

1. Expand `I₁(β)/I₀(β)` at small β (strong coupling) to order β³.
2. Expand `1 − ⟨cos θ_p⟩` at large β (weak coupling) to order 1/β², and
   relate the leading term to the free-field (Gaussian) value.
3. Compute the 2×2 Wilson loop at β = 2 and read off `σa²`.
4. Count the Wilson-fermion species of each mass in d dimensions and
   check that they sum to 2^d.

<details><summary>Answers</summary>

1. `I₁/I₀ = (β/2)(1 + β²/8)/(1 + β²/4) + … = β/2 − β³/16 + …`. At β = 0.01
   this is 0.0049999375.
2. `1 − ⟨cos θ_p⟩ = 1/(2β) + 1/(8β²) + O(β⁻³)`. The leading term is
   `⟨θ_p²⟩/2` for a Gaussian of variance 1/β, the equipartition value
   of one plaquette mode.
3. `⟨W(2×2)⟩ = (I₁/I₀)⁴ = 0.237061`, and `σa² = −ln⟨W⟩/4 = 0.359859`.
4. A species with `k` momentum components at π has mass `2rk/a`. There
   are `C(d, k)` of them, and `Σ_k C(d, k) = 2^d`. For d = 4 that is
   1, 4, 6, 4, 1.
</details>

### Test sketch

```python
plaq, q, acc = qfd.u1_metropolis(8, (2.0,), 3000, seed=7)
err = qfd.binning_errors(plaq[0])[-1]
assert abs(plaq[0].mean() - qfd.u1_plaquette_exact(2.0, volume=64)) < 3 * err
assert abs(64 * (64 * qfd.u1_string_tension(64.0) - 0.5) - 0.25) < 0.01
e_exact = qfd.ising_exact_enumeration(4, 2 / math.log(1 + math.sqrt(2)))[0]
e = qfd.ising_metropolis(4, 2 / math.log(1 + math.sqrt(2)), 2000, seed=3)
assert abs(e.mean() - e_exact) < 3 * qfd.binning_errors(e)[-1]
assert qfd.naive_fermion_zero_modes(4) == 16
assert qfd.wilson_doubler_masses(4) == {0.0: 1, 2.0: 4, 4.0: 6, 6.0: 4, 8.0: 1}
```

---

## Further reading

- G. 't Hooft, "Symmetry breaking through Bell–Jackiw anomalies", *Phys. Rev. Lett.* 37, 8 (1976).
- G. 't Hooft and M. Veltman, "Regularization and renormalization of gauge fields", *Nucl. Phys. B* 44, 189–213 (1972).
- S. L. Adler, "Axial-vector vertex in spinor electrodynamics", *Phys. Rev.* 177, 2426 (1969).
- S. L. Adler and W. A. Bardeen, "Absence of higher-order corrections in the anomalous axial-vector divergence equation", *Phys. Rev.* 182, 1517 (1969).
- M. Aizenman, "Proof of the triviality of φ⁴_d field theory and some mean-field features of Ising models for d > 4", *Phys. Rev. Lett.* 47, 1–4 (1981).
- M. Aizenman and H. Duminil-Copin, "Marginal triviality of the scaling limits of critical 4D Ising and φ⁴₄ models", *Ann. Math.* 194, 163–235 (2021).
- T. Appelquist and J. Carazzone, "Infrared singularities and massive fields", *Phys. Rev. D* 11, 2856 (1975).
- T. Banks and A. Zaks, "On the phase structure of vector-like gauge theories with massless fermions", *Nucl. Phys. B* 196, 189 (1982).
- W. A. Bardeen, A. J. Buras, D. W. Duke and T. Muta, "Deep-inelastic scattering beyond the leading order in asymptotically free gauge theories", *Phys. Rev. D* 18, 3998–4017 (1978).
- C. Becchi, A. Rouet and R. Stora, "Renormalization of gauge theories", *Ann. Phys.* 98, 287 (1976).
- A. A. Belavin, A. M. Polyakov, A. S. Schwartz and Yu. S. Tyupkin, "Pseudoparticle solutions of the Yang–Mills equations", *Phys. Lett. B* 59, 85 (1975).
- J. S. Bell and R. Jackiw, "A PCAC puzzle: π⁰ → γγ in the σ-model", *Nuovo Cim. A* 60, 47 (1969).
- C. M. Bender and T. T. Wu, "Anharmonic oscillator", *Phys. Rev.* 184, 1231–1260 (1969).
- F. A. Berezin, *The Method of Second Quantization*, Academic Press, 1966.
- C. G. Bollini and J. J. Giambiagi, "Dimensional renormalization: the number of dimensions as a regularizing parameter", *Nuovo Cim. B* 12, 20–26 (1972).
- C. G. Callan, "Broken scale invariance in scalar field theory", *Phys. Rev. D* 2, 1541–1547 (1970).
- W. E. Caswell, "Asymptotic behavior of non-Abelian gauge theories to two-loop order", *Phys. Rev. Lett.* 33, 244 (1974).
- S. Coleman, "There are no Goldstone bosons in two dimensions", *Commun. Math. Phys.* 31, 259–264 (1973).
- S. Coleman, *Aspects of Symmetry*, Cambridge University Press, 1985.
- S. Coleman and E. Weinberg, "Radiative corrections as the origin of spontaneous symmetry breaking", *Phys. Rev. D* 7, 1888–1910 (1973).
- M. Davier, A. Höcker, B. Malaescu, C.-Z. Yuan and Z. Zhang, "Update of the ALEPH non-strange spectral functions from hadronic τ decays", *Eur. Phys. J. C* 74, 2803 (2014).
- F. J. Dyson, "Divergence of perturbation theory in quantum electrodynamics", *Phys. Rev.* 85, 631–632 (1952).
- L. D. Faddeev and V. N. Popov, "Feynman diagrams for the Yang–Mills field", *Phys. Lett. B* 25, 29 (1967).
- R. P. Feynman, "Space-time approach to quantum electrodynamics", *Phys. Rev.* 76, 769–789 (1949).
- H. Flyvbjerg and H. G. Petersen, "Error estimates on averages of correlated data", *J. Chem. Phys.* 91, 461 (1989).
- K. Fujikawa, "Path-integral measure for gauge-invariant fermion theories", *Phys. Rev. Lett.* 42, 1195 (1979).
- P. H. Ginsparg and K. G. Wilson, "A remnant of chiral symmetry on the lattice", *Phys. Rev. D* 25, 2649 (1982).
- J. Goldstone, A. Salam and S. Weinberg, "Broken symmetries", *Phys. Rev.* 127, 965–970 (1962).
- V. N. Gribov, "Quantization of non-Abelian gauge theories", *Nucl. Phys. B* 139, 1 (1978).
- D. J. Gross and F. Wilczek, "Ultraviolet behavior of non-Abelian gauge theories", *Phys. Rev. Lett.* 30, 1343 (1973).
- D. J. Gross and R. Jackiw, "Effect of anomalies on quasi-renormalizable theories", *Phys. Rev. D* 6, 477 (1972).
- G. Jona-Lasinio, "Relativistic field theories with symmetry-breaking solutions", *Nuovo Cim.* 34, 1790–1795 (1964).
- D. R. T. Jones, "Two-loop diagrams in Yang–Mills theory", *Nucl. Phys. B* 75, 531 (1974).
- L. P. Kadanoff, "Notes on Migdal's recursion formulas", *Ann. Phys.* 100, 359–394 (1976).
- M. Kardar, *Statistical Physics of Fields*, Cambridge University Press, 2007.
- T. Kugo and I. Ojima, "Local covariant operator formalism of non-Abelian gauge theories and quark confinement problem", *Prog. Theor. Phys. Suppl.* 66, 1 (1979).
- I. Larin et al. (PrimEx-II Collaboration), "Precision measurement of the neutral pion lifetime", *Science* 368, 506 (2020).
- M. Lüscher, "Topology of lattice gauge fields", *Commun. Math. Phys.* 85, 39 (1982).
- N. Madras and A. D. Sokal, "The pivot algorithm: a highly efficient Monte Carlo method for the self-avoiding walk", *J. Stat. Phys.* 50, 109 (1988).
- N. Metropolis, A. W. Rosenbluth, M. N. Rosenbluth, A. H. Teller and E. Teller, "Equation of state calculations by fast computing machines", *J. Chem. Phys.* 21, 1087 (1953).
- S. Navas et al. (Particle Data Group), "Review of Particle Physics", *Phys. Rev. D* 110, 030001 (2024).
- H. Neuberger, "Nonperturbative BRS invariance and the Gribov problem", *Phys. Lett. B* 183, 337 (1987).
- N. K. Nielsen, "Asymptotic freedom as a spin effect", *Am. J. Phys.* 49, 1171 (1981).
- H. B. Nielsen and M. Ninomiya, "Absence of neutrinos on a lattice (I). Proof by homotopy theory", *Nucl. Phys. B* 185, 20 (1981).
- L. Onsager, "Crystal statistics. I. A two-dimensional model with an order-disorder transition", *Phys. Rev.* 65, 117–149 (1944).
- K. Osterwalder and R. Schrader, "Axioms for Euclidean Green's functions", *Commun. Math. Phys.* 31, 83–112 (1973).
- A. Pelissetto and E. Vicari, "Critical phenomena and renormalization-group theory", *Phys. Rep.* 368, 549–727 (2002).
- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- H. D. Politzer, "Reliable perturbative results for strong interactions?", *Phys. Rev. Lett.* 30, 1346 (1973).
- I. M. Singer, "Some remarks on the Gribov ambiguity", *Commun. Math. Phys.* 60, 7 (1978).
- K. Symanzik, "Small distance behaviour in field theory and power counting", *Commun. Math. Phys.* 18, 227–246 (1970).
- O. V. Tarasov, A. A. Vladimirov and A. Yu. Zharkov, "The Gell-Mann–Low function of QCD in the three-loop approximation", *Phys. Lett. B* 93, 429 (1980).
- T. van Ritbergen, J. A. M. Vermaseren and S. A. Larin, "The four-loop β-function in quantum chromodynamics", *Phys. Lett. B* 400, 379 (1997).
- S. Weinberg, "High-energy behavior in quantum field theory", *Phys. Rev.* 118, 838–849 (1960).
- E. J. Weinberg and A. Wu, "Understanding complex perturbative effective potentials", *Phys. Rev. D* 36, 2474 (1987).
- G. C. Wick, "Properties of Bethe–Salpeter wave functions", *Phys. Rev.* 96, 1124–1134 (1954).
- K. G. Wilson, "Confinement of quarks", *Phys. Rev. D* 10, 2445 (1974).
- K. G. Wilson and J. Kogut, "The renormalization group and the ε expansion", *Phys. Rep.* 12, 75–199 (1974).
- K. G. Wilson and M. E. Fisher, "Critical exponents in 3.99 dimensions", *Phys. Rev. Lett.* 28, 240–243 (1972).
- E. Witten, "An SU(2) anomaly", *Phys. Lett. B* 117, 324 (1982).
- C. N. Yang, "The spontaneous magnetization of a two-dimensional Ising model", *Phys. Rev.* 85, 808–816 (1952).
- C. N. Yang and R. L. Mills, "Conservation of isotopic spin and isotopic gauge invariance", *Phys. Rev.* 96, 191 (1954).
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed., Oxford University Press, 2002.
