## Why every number is checked

A wrong calculation rarely announces itself: a symmetry factor of 2, a
pole written `1/ε` in one convention and `2/ε` in another, a β function
per `ln μ` or per `ln μ²`, or a fermion loop's sign each print a number
that looks reasonable. The book practises three habits against this.

**Check against something independent.** The Gaussian integral is
checked by summing the integrand on a grid; the lattice propagator is
computed as a matrix inverse and as a momentum sum, which share no code;
the zero-dimensional coefficients come from diagrams, exact series and
fitted quadratures, three routes that would fail differently; the
two-loop `α_s` is checked against the exact implicit solution of the
two-loop equation. Where no closed form exists, the check is a law the
algorithm does not enforce: the numerical Hessian of a symmetric potential knows nothing of
Goldstone's theorem, yet it has a zero eigenvalue in the broken
direction, and a Metropolis chain knows nothing of Bessel functions, yet
its plaquette lands on the exact value built from them.

**Check the scaling, not only the value.** One number can agree by luck;
a rate of convergence cannot.

- `(4 − d)` times the master integral approaches the residue `1/(8π²)`
  linearly as `d → 4`, and the cutoff and MS-bar bubbles at
  `Λ = 10`, 100 and 1000 differ by an amount that settles to
  `−1/(16π²)` ([Chapter 4](04-loops-regularization.md)).
- When the coupling is halved, the difference between two schemes'
  predictions falls by 8.02, the factor an `O(λ³)` remainder should give
  ([Chapter 5](05-phi4-renormalization.md)).
- As the instanton action `S₀` grows from 4 to 12, the relative
  deviation of the exact splitting from the dilute-gas formula, times
  `S₀`, creeps from −1.27 towards `−71/72`, the coefficient of the next
  correction ([Chapter 11](11-anomalies-instantons.md)).
- As `β` grows from 1 to 256, `β(σ/g² − ½)` approaches ¼, the predicted
  `O(a²)` correction to the lattice string tension
  ([Chapter 12](12-lattice-field-theory.md)).

**Explain every discrepancy.** Each gap between a computed and an
exact or measured value is traced to its cause.

- The second-order `ε`-expansion gives `ν = 0.6265` for the
  three-dimensional Ising model, 0.6% below 0.6301, and
  `η = 0.0185`, half the true 0.0364 ([Chapter 7](07-critical-phenomena.md)).
  The series is asymptotic, and quantitative values need resummation.
- One-loop running gives `α_s(m_τ) = 0.279`, below the 0.31 to 0.33 that
  τ decays measure. The two-loop term of the β function is suppressed
  only by `β₁α_s/(4πβ₀)`, which is not small at `α_s ≈ 0.3`; with four
  loops the value is 0.319 ([Chapter 10](10-asymptotic-freedom.md)).
- The Monte Carlo plaquettes of compact U(1) differ from the exact ones
  by up to 1.3 standard errors, when the error is binned. The naive
  error, which ignores the correlation between successive sweeps, is
  smaller by about `√(2τ_int)`, and measured with it the `β = 4` point
  would sit more than two standard errors off
  ([Chapter 12](12-lattice-field-theory.md)).

The checks make sure that each explanation is tested by a number rather
than accepted because it sounds right.

## Notation and conventions

### Units

The book works in **natural units**, `ħ = c = 1`, which leave one unit,
an energy or its inverse, a length. Particle-physics numbers are in GeV,
MeV or eV as the text says: scales in GeV, `Λ_QCD` in MeV, the pion
width in eV. Model calculations are in units set by one scale, which the
chapter states: **lattice units**, `a = 1`, unless a spacing is shown; **units of the
mass**, `m = 1`, for the loops of Chapters 4 and 5, with `μ` and momenta
in the same unit; **Ising units**, `J = k_B = 1`, with the reduced
coupling `K = J/(k_BT)`; and `ħ = m = 1` for the double well of
Chapter 11.

Constants are CODATA 2022, through `scipy.constants`; `α = 1/137.035999`
is the one this book uses most. The QCD inputs of
[Chapter 10](10-asymptotic-freedom.md) are `α_s(M_Z) = 0.118` with
`M_Z = 91.1876` GeV, and the flavour thresholds `m_c(m_c) = 1.27` GeV and
`m_b(m_b) = 4.18` GeV in the MS-bar scheme.

### Minkowski and Euclidean

The signature changes twice, and every chapter says which it uses.

| Chapters | Signature | Weight | Free propagator |
|---|---|---|---|
| 1 | Minkowski, `g = diag(+1, −1, −1, −1)` | `e^{iS}` | `i/(p² − m² + iε)` |
| 2–8, 12 | Euclidean, metric `δ_μν`, `x = (τ, 𝐱)` | `e^{−S_E}` | `1/(p² + m²)` |
| 9–11 | Minkowski again, except formulas marked Euclidean | `e^{iS}` | as in Chapter 1 |

- **The Wick rotation** is `t = −iτ`. Under it `iS_M → −S_E`, with
  `S_E = ∫dᵈx [½∂_μφ∂_μφ + ½m²φ² + V(φ)]`, and Euclidean momenta have
  `p² = p₄² + |𝐩|² ≥ 0`, so the propagator has no poles on the
  integration contour.
- **Euclidean formulas in Chapters 9–11** include the instanton, the
  topological charge, and Fujikawa's derivation of the anomaly.
- **Minkowski conventions** are those of the quantum field theory book:
  metric `(+, −, −, −)`, a positive frequency `e^{−ip·x}`, and every
  momentum integral carrying its `2π`s, as `∫d⁴k/(2π)⁴`.

### Regularization and renormalization

- **Dimensional regularization** continues the number of dimensions
  `d`. [Chapter 4](04-loops-regularization.md) writes `d = 4 − 2ε`, so
  that a logarithmic divergence becomes a pole `1/ε`, and rescales the
  coupling as `λ → λμ^{2ε}`. From [Chapter 5](05-phi4-renormalization.md)
  on, the book follows Peskin and Schroeder (1995) in writing `d = 4 − ε`,
  so the same pole reads `2/ε` and the coupling carries `μ^ε`. The
  quantum field theory book, §11.2.2, uses `d = 4 − ε` too. The `ε` of
  the Wilson–Fisher expansion in Chapters 6 and 7 is the same
  `ε = 4 − d`.
- **Schemes.** MS removes the pole alone; **MS-bar** removes
  `pole − γ_E + ln 4π` in the combination that appears, where
  `γ_E = 0.5772…` is Euler's constant; a **momentum-subtraction** (MOM)
  scheme fixes a vertex at a stated Euclidean momentum. MS-bar is the
  default.
- **The φ⁴ coupling** is `λφ⁴/4!` unless stated, so the tree-level
  four-point vertex is `−λ` and the one-loop β function is
  `β(λ) = μ dλ/dμ = 3λ²/(16π²)`. For `N` fields with `(λ/4!)(φ·φ)²` the
  coefficient becomes `(N + 8)/(3·16π²)`.
- **RG time** is `t = ln(μ/μ₀)`. For φ⁴ theory the β function is per
  `ln μ`; for QCD it is per `ln μ²`, as
  `μ² dα_s/dμ² = −β₀α_s²/(4π) − β₁α_s³/(4π)² − …`, with
  `β₀ = 11 − 2n_f/3`; the module writes it for `a = α_s/(4π)` as
  `da/d ln μ² = −β₀a² − β₁a³ − β₂a⁴ − β₃a⁵`. A factor of 2 separates the two conventions, and the
  book states which it uses wherever a β coefficient appears.

### Gauge theories

- **Generators** of SU(N) in the fundamental representation are
  Hermitian, normalized as `Tr(TᵃTᵇ) = ½δᵃᵇ`, with
  `[Tᵃ, Tᵇ] = i f^{abc}Tᶜ`; for SU(3), `Tᵃ = λᵃ/2` with the Gell-Mann
  matrices `λᵃ`. Adjoint generators are `(T_Aᵃ)_bc = −i f^{abc}`.
- **The covariant derivative** is `D_μ = ∂_μ − igAᵃ_μTᵃ`, and the field
  strength `Fᵃ_μν = ∂_μAᵃ_ν − ∂_νAᵃ_μ + g f^{abc}Aᵇ_μAᶜ_ν`. The quantum
  field theory book writes QED's derivative as `∂_μ + ieA_μ` with the
  electron's charge `e < 0`, which is `∂_μ − i|e|A_μ`: this book's form
  with `g = |e|` and the generator 1.
- **Casimirs** are `C_F = (N² − 1)/(2N)`, `C_A = N` and `T_F = ½`, and
  `α_s = g²/(4π)`.
- **Gauge fixing** is the Lorenz gauge with parameter `ξ`, `ξ = 1` being
  Feynman gauge; ghosts are `c` and `c̄`.
- **Anomalies** use `ε^{0123} = +1` and `F̃^{μν} = ½ε^{μνρσ}F_ρσ`, the
  convention of the quantum field theory book; the opposite convention
  flips the sign of the anomaly. Hypercharge is defined by `Q = T₃ + Y`.
- **The lattice gauge coupling** is `β = 2N/g²` for SU(N) in four
  dimensions and `β = 1/(g²a²)` for U(1) in two.

### Overloaded letters

Field theory and statistical mechanics together have more quantities
than letters, and the book reuses several, always saying which is
meant.

- `β` is the β function, the inverse temperature `1/T`, the critical
  exponent of the magnetization, the lattice gauge coupling, or the
  ratio `√(1 + 4m²/p²)` in the bubble integral of Chapter 4.
- `ε` is the small number of the `iε` prescription, the dimensional
  regulator, the expansion parameter `4 − d` of Wilson and Fisher, or the
  Levi-Civita symbol `ε^{μνρσ}`.
- `λ` is the φ⁴ coupling, an eigenvalue of a transfer matrix or a
  Hessian, the coupling of the double well, or a Gell-Mann matrix `λᵃ`.
- `γ` is an anomalous dimension `γ(λ)` or `γ_m`, the susceptibility
  exponent, Euler's constant `γ_E`, or a Dirac matrix `γ^μ`, `γ⁵`.
- `α` is the fine-structure constant, the strong coupling `α_s`, the heat
  capacity exponent, or a gauge parameter `αᵃ(x)`.
- `t` is time, RG time, or the reduced temperature; `m` is a mass or the
  magnetization; `a` is the lattice spacing, the double well's minimum,
  or `α_s/(4π)`.
- `N` is the number of components in O(N), the N of SU(N), a number of
  sites or samples, or the "volume" of a zero-dimensional model.

### Code conventions

The excerpts in the book are short, real extracts of `qfd.py` or of a
chapter program, never pseudocode. Lattice fields are NumPy arrays with
one axis per dimension and periodic boundaries unless stated. Arrays are
indexed from 0, while the mathematics often counts from 1, so `f[0, 1, 2]`
is `f^{123}`. Eigenvalues come out ascending, with eigenvectors as
columns. Exact rational results, the zero-dimensional series
coefficients and the anomaly sums of a Standard Model generation, are
returned as Python `Fraction`s, so that `−5/12` is checked exactly rather
than to a tolerance. Every Monte Carlo routine takes a seed for
`np.random.default_rng`.

### References

References inside this book are links, to a chapter or to a numbered
section (written with the sign §), and they become page references in the
PDF. Worked examples and exercises are referred to by number in plain
text, as in Example 6.3 or Exercise 10.2. The literature is cited by
author and year and collected in the Bibliography. Four sister books in
the same series are cited in plain text, as in "the quantum field theory
book, §5.4": the quantum field theory book, the advanced quantum
mechanics book, the quantum mechanics book and the computational-physics
book.

The quantum field theory book derived its Feynman rules from operators,
computed its first loops in QED, and left the path integral, the systematic
theory of renormalization, the renormalization group and non-Abelian
gauge theories for a second course. This book begins there, with the
integral that holds all of them: the sum over every history of a field.

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field
  Theory*, Addison-Wesley, 1995.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed.,
  Oxford University Press, 2002.
- K. G. Wilson and J. Kogut, *The renormalization group and the ε
  expansion*, Physics Reports, 1974.
- S. Coleman, *Aspects of Symmetry*, Cambridge University Press, 1985.
- J. Cardy, *Scaling and Renormalization in Statistical Physics*,
  Cambridge University Press, 1996.
- M. Kardar, *Statistical Physics of Fields*, Cambridge University Press,
  2007.
- I. Montvay and G. Münster, *Quantum Fields on a Lattice*, Cambridge
  University Press, 1994.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton
  University Press, 2010.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. II, Cambridge
  University Press, 1996.
