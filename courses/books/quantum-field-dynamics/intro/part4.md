## Dependencies between chapters

The chapters are written to be read in order, but they do not all depend
on one another. The table lists what each chapter uses and which later
chapters use it; parentheses mark a light dependence, one section or one
comparison.

| Chapter | Uses | Used by |
|---|---|---|
| 1 Path integrals | (none) | 2, 3, 8, 9, (11) |
| 2 Euclidean and lattice | 1 | 3, 5, 7, 11, 12 |
| 3 Generating functional | 1, 2 | 4, 5, 7, 8, (11) |
| 4 Loops and regularization | 3 | 5, 6, (10), (12) |
| 5 Renormalization of φ⁴ | 2, 3, 4 | 6, (8) |
| 6 Renormalization group | 4, 5 | 7, 10 |
| 7 Critical phenomena | 2, 3, 6 | 12 |
| 8 Effective potential | 1, 3, (5) | (none) |
| 9 Gauge theories | 1 | 10, 11, (12) |
| 10 Asymptotic freedom | 6, 9, (4) | (12) |
| 11 Anomalies and instantons | 2, 9, (1), (3) | (12) |
| 12 Lattice field theory | 2, 7, (4), (9), (10), (11) | (none) |

Chapters 1–3 are a chain, and Chapters 4–6 another, which the first
feeds. After Chapter 6 two strands run side by side: the statistical
one, through critical phenomena in Chapter 7 to the Monte Carlo of
Chapter 12, and the gauge one, through ghosts in Chapter 9 to the
running of `α_s` in Chapter 10 and the anomalies of Chapter 11. Chapter 8
stands almost apart: it needs only the Gaussian integral and the
effective action, and can follow Chapter 3 directly. Chapter 9 needs
from this book only Grassmann integration, so a reader who wants gauge
theories early can take it after Chapter 1.

Some reading paths follow.

- **The core**: Chapters 1–6, on which every later chapter builds.
- **For particle physicists**: 1, 3, 4, 5, 6, 9, 10, 11, taking from
  Chapter 2 only the Wick rotation and the Euclidean conventions.
- **For statistical physicists**: 1, 2, 3, 6, 7, 12, taking from
  Chapters 4 and 5 only power counting and the β function; this route
  pairs well with the computational-physics book's Ising chapter.
- **Vacua and symmetry breaking**: 1, 3, 8, 11: the effective potential,
  convexity, Goldstone's theorem and tunnelling between vacua.
- **Towards lattice simulation**: 1, 2, 4, 9, 12, with Chapter 7 for the
  statistical background and Chapter 10 for the continuum limit of a
  gauge theory.

A fourteen-week semester can take one chapter a week and leave two
weeks for a project; Chapter 12's simulations make good ones. A shorter
course can take Chapters 1–7, which end with critical exponents computed
from a fixed point, and leave the rest for reading or a second term.

## What you need to know beforehand

The book assumes the quantum field theory book of this series, or an
equivalent first course. Each item below is recalled where it is used.

- **Quantum field theory**: the Feynman propagator and its `iε` (the
  quantum field theory book, §4.3); Wick's theorem, Feynman diagrams and
  symmetry factors (§5.2–5.3); φ⁴ theory on a single point (§5.4), which
  Chapter 3 extends; covariant photon quantization (§8.3), which
  Chapter 9 replaces by ghosts and BRST; colour and the R-ratio (§9.4);
  power counting and dimensional regularization (§11.1–11.2); the running
  of `α` (§11.3.3); and Goldstone's theorem and the Higgs mechanism
  (§12.2–12.3).
- **Quantum mechanics**: the harmonic oscillator, its ladder operators
  and its zero-point energy (the quantum mechanics book, §5.1.2 and
  §5.1.3); the path integral of quantum mechanics, by slicing time (the
  advanced quantum mechanics book, §8.1), the imaginary-time path
  integral and its transfer matrix (§8.3.1 and §8.3.2), and ground states
  from long imaginary times (§8.3.3); and WKB tunnelling in a double well
  (§7.4.3), whose exponent the instanton of Chapter 11 reproduces.
- **Statistical mechanics**: the Boltzmann weight, the partition function
  and the free energy; the Ising model, its exact enumeration on small
  lattices (the computational-physics book, §10.1), Kramers–Wannier
  duality and Onsager's solution (§10.3.1 and §10.3.2), and Metropolis
  sampling with its autocorrelations (§10.2 and §10.4), which Chapters 7
  and 12 build on rather than repeat.
- **Group theory**: Lie algebras and their generators at the level of
  angular momentum, with SU(2) and the Pauli matrices; Chapter 9 builds
  SU(N) and its representations from there.
- **Mathematics**: Gaussian integrals in many dimensions; Fourier
  analysis on a lattice; contour integration; the Gamma and Beta
  functions; and the Bessel functions `I_n` and `K_ν`, defined where they
  first appear.
- **Python**: enough NumPy to build arrays, multiply matrices with `@`
  and find eigenvalues.

## How the book is organised

Each chapter has the same four levels.

- A **chapter** opens with a few paragraphs: the problem, why it matters,
  what you will be able to do at the end, and where it sits in the book.
- It has three or four **sub chapters**, numbered `N.k`, each one major
  idea, such as the effective action or the β function.
- Each sub chapter has two or three **sections**, numbered `N.k.m`, each
  ending with its own **exercises**.
- Each section has a few unnumbered **topics**, one idea each, each with
  at least one **worked example**.

Worked examples are numbered through the chapter as **Example N.j**.
Each shows the output of the chapter's program in a shaded block that
starts with a header line such as `--- Example 6.3: title`, a verbatim
copy of what the program prints, checked whenever the book is built.

Exercises are numbered as **Exercise N.j.** They mix derivations,
computations with the module (find the one-loop Landau pole for
`λ₀ = 0.1`), predictions and conceptual questions. Every exercise has an
answer or a hint, collapsible on the web and printed in full in the PDF,
and its numbers are checked by the chapter's program.

Each chapter ends with **Further reading**. Works are cited in the text
by author and year, such as Wilson and Kogut (1974), and the lists are
merged into one numbered **Bibliography** at the end of the book. Two
appendices precede it: **Appendix A, Running the course**, on installing
and running the notebooks and checks, and **Appendix B, Code reference**,
with every function of `qfd.py`, its arguments, its units and the numbers
to expect.

## How to use the code

The book teaches through the course's own code, in Python with NumPy
and SciPy. All of it is deterministic: random numbers come from seeded
generators, so every run reproduces the same digits.

### The module `qfd.py`

All of the course's code is one module, `qfd.py`. Its first block is a
**shared core** that the quantum courses of this series have in common:
physical constants (CODATA 2022, through `scipy.constants`), a
finite-difference toolkit for one-dimensional Hamiltonians, the Pauli
matrices, and helpers such as `dagger`, `commutator` and `kron`. One block
per chapter follows, from `gaussian_integral_closed` and the `Grassmann`
class in [Chapter 1](01-path-integrals.md) to `u1_metropolis`,
`binning_errors` and `wilson_doubler_masses` in
[Chapter 12](12-lattice-field-theory.md).

Two functions of [Chapter 2](02-euclidean-lattice.md) show the style,
and carry an idea that runs through the book:

```python
def lattice_mass(mass, spacing):
    """Dimensionless lattice mass m̂ of the 1D (or zero-momentum) free lattice
    field: cosh m̂ = 1 + m²a²/2, i.e. m̂ = 2 arcsinh(ma/2). The correlator decays
    as e^{−m̂|n|} per site, so the measured (physical) mass is m̂/a ≠ m.
    Natural units: mass in inverse length, spacing in length. Vectorized."""
    return 2.0 * np.arcsinh(np.asarray(mass) * np.asarray(spacing) / 2.0)


def effective_mass(correlator, spacing=1.0):
    """m_eff(n) = ln(G(n)/G(n+1))/a: the mass read off a correlator, as lattice
    practitioners do. Returns an array one shorter than `correlator`."""
    g = np.asarray(correlator, dtype=float)
    return np.log(g[:-1] / g[1:]) / spacing
```

The first function is the physics: the `m` written in the action is not
the mass that comes out. The second is the measurement, which knows
nothing of the action, only the numbers a simulation produces. Chapter 2
finds that the two agree, 0.98986585 at `m = 1` and `a = 0.5`, and that
the gap between `m̂/a` and `m` closes as `a²`. That gap, a bare parameter
tuned to keep a measured one fixed, is the seed of renormalization in
Chapter 5 and of the continuum limit in Chapter 12. Each docstring states
its units.

### The notebooks

Each chapter has a Jupyter notebook in `notebooks/`, from
`ch01-path-integrals.ipynb` to `ch12-lattice-field-theory.ipynb`. The
notebooks draw the figures this book describes in words: one mode of the
Minkowski integral spiralling towards its value, the error of a divergent
series falling and then climbing, the coupling running to its Landau
pole, cobweb diagrams of the Migdal–Kadanoff map, the convex effective
action beside the classical double well, `α_s` falling with energy while
QED's `α` rises, and the topological charge freezing in a Monte Carlo
history. From the course directory:

```bash
make deps    # python3 -m pip install -r requirements.txt
make run     # execute all twelve notebooks into out/
```

or `jupyter lab notebooks/` to work interactively. The notebooks are kept
without outputs; `make run` writes executed copies to `out/`.

### The theory checks

The theory companion quotes a few hundred numbers, including the answers
to its exercises, and one program, `theory_examples.py`, computes and
checks them through `qfd.py`, with NumPy and SciPy only:

```bash
make theory
```

It ends with its scorecard:

```text
=============================================
 theory scorecard: 257 / 257 checks passed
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
import qfd
```

Each worked example begins with a call such as `example("6.3", "…")`,
which prints the `--- Example 6.3: …` header; the program then prints
the numbers the example quotes and asserts each one, with
`CHECK(condition, message)` for a fact, such as the number of zero
eigenvalues of a Hessian, and `CHECK_CLOSE(got, want, tol, message)` for
a number, with an absolute tolerance when the expected value is at most
one in size and a relative one above. A failure goes to standard error
and makes the program exit with a nonzero status. The value checked
against is always **independent**: a closed form, a second method, an
exact enumeration or a measured value, never the function itself. From
the course directory:

```bash
make book-check          # every chapter
make book-check CH=6     # one chapter
```

This runs each program, confirms that every output block in the chapter
appears verbatim in its output, and checks the chapter's structure.

**The principle.** *Every number in this book comes from a program that
asserts it.* If the module changes and a number moves, the build fails
before the text can go out of date. The numbers were produced on x86-64
Linux with Python 3.11, NumPy 2.4 and SciPy 1.17, and are printed to at
most about eight significant digits, so that they do not depend on the
linear-algebra library underneath. Monte Carlo results are reproducible
digit for digit because each run is seeded, and are quoted with error
bars because a different seed would move them within those bars.

