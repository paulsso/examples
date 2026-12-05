# An Introduction to Quantum Mechanics

A first course in quantum mechanics, from Planck's radiation law to Bell's theorem: the wave function and the Schrödinger equation, wells, the oscillator, tunneling, spin, angular momentum, hydrogen, approximation methods and entanglement, each chapter with an illustrative Python notebook and every quoted number checked by a program.

Each chapter turns one physical question into a linear-algebra problem on a
grid or a small matrix, solves it numerically, and checks the number against
the closed form. The same finite-difference Hamiltonian serves the box, the
oscillator and the radial equation; the same three-point stencil on a
logarithmic grid serves hydrogen and helium; scattering uses transfer
matrices. The reader
needs calculus, linear algebra and basic Python, and no prior quantum
mechanics.

## Chapters

1. **Why Quantum: Planck, Photons and de Broglie Waves** — the ultraviolet catastrophe, Wien's peak, the photoelectric line, matter waves and two slits
2. **The Wave Function and the Schrödinger Equation** — a free Gaussian packet moving and spreading, probability current, lattice dispersion
3. **Observables, Operators and Uncertainty** — momentum space, Robertson's inequality, `Δx·Δp` in the box, `[x, p]` on a grid
4. **Square Wells and Bound States** — the finite well by root finding and by finite differences, bound-state counts, the delta well
5. **The Harmonic Oscillator** — ladder operators and their truncation, Hermite functions, coherent and squeezed states
6. **Scattering in One Dimension: Steps, Barriers and Tunneling** — flux factors, transfer matrices, WKB, resonant tunneling, the STM
7. **Dirac Notation and Two-Level Systems** — the spectral theorem, `U(t)`, Rabi oscillations, avoided crossings, eigenvector phases
8. **Spin One-Half** — the Pauli algebra, the Bloch sphere, Stern–Gerlach chains, Larmor precession, the 4π spinor
9. **Angular Momentum in Three Dimensions** — matrices for any `j`, spherical harmonics, the radial equation, the vector model
10. **The Hydrogen Atom** — the spectrum, vacuum and air wavelengths, a log-grid radial solver, the cusp on a uniform grid
11. **Approximation Methods: Perturbation Theory and the Variational Principle** — an asymptotic series, the Stark effect, Gaussian trials, helium's 27/16
12. **Identical Particles, Entanglement and Bell's Theorem** — the exchange "force", Slater determinants, Schmidt decomposition, CHSH, no signaling

[DOCUMENTATION.md](DOCUMENTATION.md) describes what each chapter's notebook
shows and documents every function of `qm.py`, with the numbers to expect.
[THEORY.md](THEORY.md) is the companion: the derivations, the closed forms
the numerics are checked against, exercises with answers, and self-checking
worked examples. The notebooks are in [`notebooks/`](notebooks/), one per
chapter.

## Running

Requires Python 3.10+ with NumPy, SciPy and matplotlib; the notebooks also
need Jupyter.

```bash
make deps    # python3 -m pip install -r requirements.txt
make run     # execute all 12 notebooks into out/ (about 5 s each)
make theory  # THEORY.md's worked examples, self-checking (NumPy and SciPy only)
make clean   # remove out/ and caches
```

To explore interactively, open a notebook with `jupyter lab notebooks/`. The
notebooks are committed without outputs; `make run` writes the executed
copies to `out/`, which git ignores.

## Layout

| File | Purpose |
|---|---|
| `qm.py` | The shared module: constants, grids, Hamiltonians, time evolution, and one block of functions per chapter |
| `notebooks/chNN-*.ipynb` | One notebook per chapter: plots, parameter sweeps, things to try |
| `DOCUMENTATION.md` | What each notebook shows, and every function of `qm.py` |
| `THEORY.md` | Companion: derivations, exercises with answers, worked examples, test sketches |
| `theory_examples.py` | THEORY.md's worked examples through `qm.py`, self-checking (`make theory`) |
| `Makefile` | `run`, `theory`, `deps`, `clean` |
| `requirements.txt` | numpy, scipy, matplotlib, jupyter, nbconvert, ipykernel |

## Sibling courses

The quantum track continues in
[`advanced-quantum-mechanics/`](../advanced-quantum-mechanics/) (density
operators, angular-momentum addition, time-dependent perturbation theory,
WKB, path integrals, fine structure, open systems, relativistic equations),
then [`quantum-field-theory/`](../quantum-field-theory/) and
[`quantum-field-dynamics/`](../quantum-field-dynamics/).

Related courses:
[`computational-physics/`](../computational-physics/) solves the
time-dependent Schrödinger equation by split-operator and Crank–Nicolson
methods (wave-packet tunneling) and treats the eigenvalue algorithms and
Numerov's method; [`python-audio/`](../python-audio/) derives Gabor's limit
`Δt·Δf ≥ 1/(4π)`, the same inequality as `Δx·Δp ≥ ħ/2`.
