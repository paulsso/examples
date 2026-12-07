
## How the book is organised

Each chapter has the same four levels.

- A **chapter** opens with a few paragraphs: the problem, why it matters,
  what you will be able to do at the end, and where it sits in the book.
- It has three or four **sub chapters**, numbered `N.k`, each covering one
  major idea, such as Fock space or the Ward identity.
- Each sub chapter has two or three **sections**, numbered `N.k.m`, and
  each section ends with its own **exercises**.
- Each section is made of a few unnumbered **topics**, one idea each, and
  every topic contains at least one **worked example**.

Worked examples are numbered through the chapter as **Example N.j**. An
example works a concrete question and shows the output of the chapter's
program in a shaded block that starts with a header line such as
`--- Example 9.3: title`, a verbatim copy of what the program prints,
checked whenever the book is built.

Exercises are numbered as **Exercise N.j.** They mix derivations (show
that the Feynman propagator is a Green's function of the Klein–Gordon
operator), computations with the module (find the Casimir energy of a
periodic ring of 160 sites), estimates in laboratory units (what force do
the Casimir plates of area 1 cm² feel at a micrometre?) and conceptual
questions (why does a real field carry no charge?). Every exercise has an
answer or, for an open question, a hint, collapsible on the web and
printed in full in the PDF, and its numbers are checked by the chapter's
program.

Each chapter ends with **Further reading**: textbooks and original papers.
Works are cited in the text by author and year, such as Casimir (1948) or
Schwinger (1948), and the reading lists are merged into one numbered
**Bibliography** at the end of the book. Two appendices precede it:
**Appendix A, Running the course**, on installing and running the
notebooks and checks, and **Appendix B, Code reference**, with every
function of `qft.py`, its arguments, its units and the numbers to expect.

## How to use the code

The book teaches through the course's own code. Three kinds of program
accompany it, all in Python with NumPy and SciPy, and all deterministic:
random numbers come from seeded generators, so every run reproduces the
same digits.

### The module `qft.py`

All of the course's code is one module, `qft.py`. Its first block is a
**shared core** that the quantum courses of this series have in common:
physical constants (CODATA 2022, through `scipy.constants`), a
finite-difference toolkit for one-dimensional Hamiltonians, the Pauli
matrices, and helpers such as `dagger`, `commutator`, `anticommutator` and
`kron`. One block per chapter follows, from `boost_matrix` and
`sqrt_hamiltonian_amplitude` in Chapter 1 to `mexican_hat_spectrum` and
`gauge_boson_mass_matrix` in Chapter 12.

Two functions of Chapter 3 show the style, and the idea they carry runs
through the book. The first sums the zero-point energies `½ω_n` of the
modes between two Dirichlet points, damped by `e^{−εω_n}`; the second
subtracts the divergent bulk term and leaves the finite part:

```python
def casimir_cutoff_energy(length, eps):
    """E(L, ε) = ½ Σ_n ω_n e^{−εω_n}, ω_n = nπ/L: the regulated zero-point energy of a
    massless field between Dirichlet points a distance L apart (natural units),
    summed term by term up to n = 60L/(πε), where the damping e^{−εω_n} has
    fallen below e^{−60} ≈ 10⁻²⁶."""
    t = eps * np.pi / length
    n = np.arange(1, int(60.0 / t) + 2, dtype=float)
    return float(0.5 * np.pi / length * np.sum(n * np.exp(-n * t)))


def casimir_cutoff_finite_part(length, eps):
    """E(L, ε) minus its divergent bulk term L/(2πε²); tends to −π/(24L) as ε → 0."""
    return casimir_cutoff_energy(length, eps) - length / (2.0 * np.pi * eps**2)
```

The first function is the physics: modes, their zero-point energies, and
a regulator that makes the sum finite. The second is the bookkeeping that
renormalization later makes systematic: a divergent term, identified as
the energy of empty space and the same with or without the boundary, is
set aside, and what remains depends on `L` and exerts a force. Chapter 3
evaluates the pair at three values of `ε` and watches the finite part
approach `−π/24` for `L = 1`; Chapter 8 repeats the construction for
photons between plates. Each function's docstring states its units.

### The notebooks

Each chapter has a Jupyter notebook in `notebooks/`, from
`ch01-why-fields.ipynb` to `ch12-symmetry-breaking.ipynb`. The notebooks
draw the figures this book can only describe in words: events sliding
along their hyperbolas under boosts, the regulated correlator and the
commutator mapped over the `(r, t)` plane, the error of a divergent
series falling and then climbing, the angular distribution of
`e⁺e⁻ → μ⁺μ⁻` turning from flat at threshold to `1 + cos²θ`, the
Klein–Nishina distribution in a polar plot, `1/α` running with the energy,
and the Mexican hat with its numerical vacua. Where it fits, a notebook
works through one of the chapter's exercises numerically. The book points
to the notebook wherever a plot would help. From the course directory:

```bash
make deps    # python3 -m pip install -r requirements.txt
make run     # execute all twelve notebooks into out/
```

or `jupyter lab notebooks/` to work interactively. The notebooks are kept
without outputs; `make run` writes executed copies to `out/`.

### The theory checks

The theory companion quotes a few hundred numbers, including the answers
to its exercises, and one program, `theory_examples.py`, computes and
checks them through `qft.py`, with NumPy and SciPy only:

```bash
make theory
```

It ends with its scorecard:

```text
=============================================
 theory scorecard: 239 / 239 checks passed
=============================================
```

### The chapter programs

Each chapter has its own program, `book/examples/chNN.py`, which computes
every worked example and checks every number the chapter states,
including the numerical answers to its exercises. The programs start the
same way:

```python
import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qft
```

Each worked example begins with a call such as `example("9.3", "…")`,
which prints the `--- Example 9.3: …` header, then prints the numbers the
example quotes and asserts each one. `CHECK(condition, message)` asserts a
fact, such as the number of zero eigenvalues of a Hessian.
`CHECK_CLOSE(got, want, tol, message)` compares two numbers, with an
absolute tolerance when the expected value is at most one in size and a
relative one above. A failure is reported on standard error, so it never
disturbs the quoted output, and makes the program exit with a nonzero
status.

The value a program checks against is always **independent** of the
computation: a closed form derived in the text, a second method, a CODATA
constant or a measured value. A function is never checked against itself.
From the course directory:

```bash
make book-check          # every chapter
make book-check CH=9     # one chapter
```

This runs each program, confirms that every output block in the chapter
appears verbatim in its output, and checks the chapter's structure. A
chapter passes only with zero failed checks.

**The principle.** *Every number in this book comes from a program that
asserts it.* If the module changes and a number moves, the build fails
before the text can go out of date. The numbers were produced on x86-64
Linux with Python 3.11, NumPy 2.4 and SciPy 1.17, and are printed to at
most about eight significant digits, so that they do not depend on the
linear-algebra library underneath.

## Why every number is checked

A wrong calculation rarely announces itself. Quantum field theory is
notorious for this: a factor of 2 from identical particles, a sign from
Fermi statistics, a convention for `ε^{0123}` or a missing `(2π)³` all
still print plausible numbers. The book practises three habits against
this.

**Check against something independent.** The spin-averaged `|M|²` of
`e⁺e⁻ → μ⁺μ⁻` is computed three ways: from sixteen complex amplitudes
built from explicit spinors, from numerical traces of 4 × 4 matrices, and
from the dot-product formula. The Compton amplitudes are summed over
explicit transverse polarizations, not with the `−g_{μν}` rule, so their
agreement with Klein–Nishina also confirms the Ward identity that justifies
the rule. Where no closed form exists, the check is a law the algorithm
does not enforce: the numerical Hessian of a Mexican-hat potential knows
nothing of Goldstone's theorem, yet it has exactly `N − 1` zero
eigenvalues; the electroweak mass matrix, built from the inputs, must
return `M_Z` as an eigenvalue, and does.

**Check the scaling, not only the value.** One number can agree by luck; a
convergence order cannot. When the lattice spacing halves and the error
of a lattice frequency falls by 3.989, the dispersion relation is right to
order `a²`. When the leapfrog step halves and the energy error falls by
3.992 while the charge stays fixed to 13 digits, the integrator is second
order and exactly symmetric under phase rotations. When the Casimir
regulator `δ` halves and the error falls by a factor close to 4,
matching the predicted `π⁴δ²/(5040a⁵)` to 0.2% at `δ = 0.05`, the
Euler–Maclaurin analysis behind the result is confirmed term by term.

**Explain every discrepancy.** A tolerance is only as good as its reason,
so each gap between a computed and an exact value is traced to its cause.

- The equal-time correlator at ten Compton wavelengths is 3.6% above its
  leading asymptotic form (Chapter 4). The asymptotic series of `K₁`,
  `1 + 3/(8x) − 15/(128x²) + …`, accounts for the ratio 1.036418 to
  `10⁻⁶`; most of the gap is its first correction, `3/(8x)`.
- The lepton loops run `1/α` only to 132.730 at the Z, against the
  measured 128.9 (Chapter 11). The difference is hadronic vacuum
  polarization, 0.028, which a dispersion integral over measured cross
  sections supplies.
- The tree-level W mass is 0.52% below the measured 80.377 GeV
  (Chapter 12). The largest single correction is the running of `α` from
  Chapter 11, and the rest is mostly loops of the top quark.
- After four loops and the muon and tau insertions, theory and
  measurement of the electron's anomaly differ by `2.1 × 10⁻¹²`, 1.8 parts
  per billion (Chapter 11). That is the size of the hadronic and five-loop
  terms, which the chapter does not compute.

The checks make sure that each such explanation is tested by a number
rather than accepted because it sounds right.

## Notation and conventions

### Units

The book works in **natural units**, `ħ = c = 1`, which leave one unit,
energy, usually GeV. Masses, energies and momenta are in GeV (or MeV or
keV where the text says so), and lengths and times in GeV⁻¹. Two
conversions carry every number back to the laboratory:

    ħc = 197.327 MeV fm,        1 GeV⁻² = 0.3894 mb,

the second being `(ħc)²` in GeV² mb, and both are exact, since the SI
fixes `h`, `c` and `e`. Cross sections are
quoted in barns: `1 b = 10⁻²⁸ m²`, and `1 mb = 10⁶ nb`. A decay width in
GeV becomes a lifetime through `τ = ħ/Γ`. Electromagnetism uses
Heaviside–Lorentz units, in which `α = e²/(4π) ≈ 1/137.036`.

Model calculations use units set by one scale and say so: lengths in
`1/m` in Chapters 1 and 4; a lattice spacing `a = 1` or a box length
`L = 1` in Chapters 2 and 3; plate separation `a = 1` in Chapter 8 before
the Casimir pressure is converted to pascals; and the parameters `μ` and
`λ` of the Mexican hat in Chapter 12. The **SI units** appear where a
result is meant for the laboratory, as in Casimir pressures and the
Compton wavelength in picometres. Constants are CODATA 2022.

### Relativity and Fourier transforms

- **Metric** `g_{μν} = g^{μν} = diag(+1, −1, −1, −1)`, so
  `x·y = x⁰y⁰ − x·y` and a massive particle has `p² = m² > 0`. Intervals
  with `x² > 0` are timelike, those with `x² < 0` spacelike.
- **Indices.** Greek indices run over 0, 1, 2, 3 and are raised and lowered
  with `g`; Latin indices run over 1, 2, 3. Repeated indices are summed.
  A three-vector is written with the same letter as its four-vector, as in
  `p^μ = (E, p)`, and context, or `|p|` for the magnitude, decides which is
  meant. The slash is `p̸ = γ^μp_μ`.
- **Boosts** have rapidity `η`, with `v = tanh η` and `γ = cosh η`;
  `Λ^μ_ν` acts on contravariant components.
- **Fourier conventions.** Every momentum integral carries its `2π`s with
  it, as `∫d³p/(2π)³` or `∫d⁴k/(2π)⁴`, and every momentum delta function
  carries the inverse, `(2π)³δ³(p − q)` or `(2π)⁴δ⁴(P − Σp_f)`. A positive
  frequency is `e^{−ip·x} = e^{−iEt + ip·x}`.
- **Mandelstam variables** `s = (p₁ + p₂)²`, `t = (p₁ − p₃)²`,
  `u = (p₁ − p₄)²`, for `p₁ + p₂ → p₃ + p₄`.

### Fields, states and normalizations

- **Ladder operators** obey `[a_p, a_q†] = (2π)³δ³(p − q)` for bosons and
  `{b_p, b_q†} = (2π)³δ³(p − q)` for fermions.
- **One-particle states** are `|p⟩ = √(2E_p) a_p†|0⟩`, normalized
  relativistically, `⟨p|q⟩ = 2E_p(2π)³δ³(p − q)`, so that the phase-space
  measure `d³p/((2π)³2E_p)` is Lorentz invariant.
- **The vacuum.** `|0⟩` is the free vacuum, annihilated by every `a_p`;
  `|Ω⟩` is the vacuum of the interacting theory.
- **Propagators.** The Feynman propagator of a scalar is
  `i/(p² − m² + iε)`; `D(x − y)` is the vacuum correlator `⟨0|φ(x)φ(y)|0⟩`
  and `D_F` its time-ordered version.
- **Amplitudes.** `S = 1 + iT`, and `iM` is defined by
  `⟨f|iT|i⟩ = (2π)⁴δ⁴(P_i − P_f) · iM`.

### Spinors and gamma matrices

- **Representation.** The Dirac representation unless the Weyl (chiral)
  representation is named: `γ⁰ = diag(1, 1, −1, −1)` and
  `γ^i = [[0, σ^i], [−σ^i, 0]]` in 2 × 2 blocks; in the Weyl representation
  `γ⁰ = [[0, 1], [1, 0]]` with the same `γ^i`. Both obey
  `{γ^μ, γ^ν} = 2g^{μν}`.
- **γ⁵ and ε.** `γ⁵ = iγ⁰γ¹γ²γ³`, Hermitian, with `(γ⁵)² = 1`. The
  Levi-Civita symbol has `ε^{0123} = +1`, hence `ε_{0123} = −1`, and with
  these choices
  `Tr γ^μγ^νγ^ργ^σγ⁵ = −4iε^{μνρσ}`. Books differ on the sign of
  `ε^{0123}`, so compare a `γ⁵` trace with another book's only after
  translating its convention; the course checks this one numerically.
- **Spinors** `u(p, s) = (√(E + m) χ_s, (σ·p)χ_s/√(E + m))`, normalized to
  `ūu = 2m` and `v̄v = −2m`, with `v(p, s) = iγ²u(p, s)*` and spins
  quantized along `z`. The spin sums are `Σ_s uū = p̸ + m` and
  `Σ_s vv̄ = p̸ − m`, and `ψ̄ = ψ†γ⁰`.
- **Chirality projectors** `P_{L,R} = (1 ∓ γ⁵)/2`, and charge conjugation
  `C = iγ²γ⁰`.

### Photons and QED

- **Field strength** `F_{μν} = ∂_μA_ν − ∂_νA_μ`, and `ℒ = −¼F_{μν}F^{μν}`.
- **Covariant derivative** `D_μ = ∂_μ + ieA_μ`, where `e` is the electron's
  charge (negative); at tree level only `e² = 4πα` appears. The QED vertex
  is `−ieγ^μ`.
- **Gauge.** Coulomb gauge `∇·A = 0` for canonical quantization, and
  Feynman gauge `ξ = 1` for diagrams, with photon propagator
  `−ig_{μν}/(q² + iε)`.
- **Polarizations** `ε_λ(k)`, `λ = 1, 2`, transverse, with
  `Σ_λ ε_λ^i ε_λ^{j*} = δ^{ij} − k^ik^j/|k|²`; incoming photons carry
  `ε_μ` and outgoing ones `ε_μ*`.

### Overloaded letters

Field theory has more quantities than the alphabet has letters, and the
book reuses several, always saying which is meant.

- `λ` is the φ⁴ coupling, the Källén function `λ(a, b, c)`, a wavelength,
  a polarization label or the quartic coupling of the Mexican hat.
- `ε` is the small positive number of the `iε` prescription or of a
  regulator, a polarization vector `ε^μ`, or the Levi-Civita symbol
  `ε^{μνρσ}`; in dimensional regularization `d = 4 − ε`.
- `μ` is a Lorentz index, the mass parameter of a potential, the
  renormalization scale `μ`, or a muon in a process such as
  `e⁺e⁻ → μ⁺μ⁻`.
- `β` is a velocity `v/c`, the threshold factor `√(1 − 4m²/s)` or the
  radiator of soft photons in Chapter 11.
- `γ` is the Lorentz factor, a gamma matrix `γ^μ`, a photon, or Euler's
  constant `γ_E`.
- `m` is the mass of a field; `M` is the invariant amplitude, a
  decaying particle's mass, or the mass matrix `M²` of Chapter 12, and
  capital masses such as `M_Z` and `M_W` name particles.

### Code conventions

The excerpts in the book are short, real extracts of `qft.py` or of a
chapter program, never pseudocode. Four-vectors are NumPy arrays whose
last axis is `(x⁰, x¹, x², x³)`, and `minkowski_dot` contracts them with
the metric. Gamma matrices come as one array of shape `(4, 4, 4)`, indexed
`γ[μ]`. Arrays are indexed from 0, while the mathematics often counts
from 1. Eigenvalues come out ascending, with eigenvectors as columns.
Exact rational results, such as symmetry factors, series coefficients and
the R-ratio, are returned as Python `Fraction`s, so that `35/384` is
checked exactly rather than to a tolerance.

### References

References inside this book are links, to a chapter or to a numbered
section (written with the sign §), and they become page references in the
PDF. Worked examples and exercises are referred to by number in plain
text, as in Example 9.3 or Exercise 11.2. The literature is cited by
author and year and collected in the Bibliography. Three sister books in
the same series are cited in plain text: the quantum mechanics book, the
advanced quantum mechanics book, as in "the advanced quantum mechanics
book, §12.2", and the computational-physics book. The topics this book
leaves for later, the path integral for fields, the systematic theory of
renormalization and the renormalization group, and non-Abelian gauge
theories with their ghosts, belong to a second course in quantum field
theory.

The advanced quantum mechanics book ended its account of the Dirac
equation (§12.4.3) at the point where a wave equation must become a field.
This book begins there, with the question every later chapter depends
on: why can a relativistic quantum theory not be a theory of a fixed
number of particles?

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field
  Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge
  University Press, 2014.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton
  University Press, 2010.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge
  University Press, 1995.
- F. Mandl and G. Shaw, *Quantum Field Theory*, 2nd ed., Wiley, 2010.
- J. D. Bjorken and S. D. Drell, *Relativistic Quantum Fields*,
  McGraw-Hill, 1965.
- F. Halzen and A. D. Martin, *Quarks and Leptons: An Introductory Course
  in Modern Particle Physics*, Wiley, 1984.
