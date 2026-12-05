# Advanced Quantum Mechanics: Concepts and Exercises

A second course in quantum mechanics built around worked problems: density operators, symmetries and time reversal, addition of angular momenta, time-dependent perturbation theory, Berry phases, 3D scattering, WKB, path integrals, atomic structure, open systems, quantum information and the Dirac equation, with Python notebooks and every quoted number checked.

Every chapter is a concept plus a set of exercises worked in full. One
module, `aqm.py`, computes the objects (operators, propagators, phases,
cross sections), and the theory program checks each exercise answer with
it, so the exercises are part of the tested text. The chapter notebooks
import the same module and turn it into plots, sweeps and numerical
explorations of the exercises.

## Chapters

1. **Density Operators and the Structure of Quantum Theory** — mixed states, partial trace, Schmidt, purification, POVMs and Naimark
2. **Symmetries, Conservation Laws and Time Reversal** — Wigner, Noether, parity, antiunitary Θ and Kramers pairs
3. **Adding Angular Momenta: Clebsch–Gordan and Wigner–Eckart** — CG tables by diagonalization, 3j symbols, reduced elements, Landé g
4. **Time-Dependent Perturbation Theory and Fermi's Golden Rule** — Dyson series, the sinc² line, decay into a continuum, sudden limit
5. **Adiabatic Evolution and Geometric Phases** — Landau–Zener, Berry and Aharonov–Anandan phases, Chern numbers
6. **Scattering Theory in Three Dimensions** — Born, partial waves, the optical theorem, scattering lengths, the hard sphere
7. **The WKB Approximation and Semiclassical Physics** — Bohr–Sommerfeld, tunneling, Gamow's alpha decay, double-well splitting
8. **Path Integrals in Quantum Mechanics** — exact time slicing, Mehler's kernel, Maslov phases, Euclidean transfer matrices
9. **Atomic Structure: Fine Structure, Zeeman and Hyperfine Effects** — α² corrections, Paschen–Back, Stark, the 21 cm line, Lamb
10. **Open Quantum Systems and Decoherence** — Kraus maps, Lindblad, T₁ and T₂, optical Bloch, cat decoherence, Zeno
11. **Quantum Information: Qubits, Gates and Algorithms** — no-cloning, teleportation, Deutsch–Jozsa, Grover, the QFT
12. **Relativistic Quantum Mechanics: Klein–Gordon and Dirac** — Clifford algebra, g = 2, Dirac hydrogen, Klein paradox, Zitterbewegung

[DOCUMENTATION.md](DOCUMENTATION.md) describes what each notebook shows and
documents every function of `aqm.py`, with its units and the numbers to
expect. [THEORY.md](THEORY.md) is the companion text: the concepts, worked
examples, 6–8 exercises per chapter with full solutions, and test
sketches. The notebooks are in [`notebooks/`](notebooks/).

## Running

Requires Python 3.10+ with NumPy, SciPy, matplotlib and Jupyter
(`make deps` installs them from `requirements.txt`).

```bash
make deps     # python3 -m pip install -r requirements.txt
make run      # execute all twelve notebooks into out/ (nbconvert)
make theory   # THEORY.md's worked examples and exercise answers, self-checking (no Jupyter)
make clean    # remove out/ and caches
```

To work interactively, start `jupyter lab` (or `jupyter notebook`) in
`notebooks/`; each notebook finds `aqm.py` in its parent directory.

## Layout

| File | Purpose |
|---|---|
| `aqm.py` | The shared module: constants, grids and helpers, then one block of functions per chapter |
| `notebooks/chNN-*.ipynb` | One notebook per chapter: plots, parameter sweeps, exercises explored numerically (committed without outputs) |
| `THEORY.md` | Companion: theory, worked examples, exercises with answers, test sketches |
| `theory_examples.py` | Checks every number THEORY.md quotes through `aqm.py` (`make theory`) |
| `DOCUMENTATION.md` | What each notebook shows; every function of `aqm.py` |
| `Makefile` | `run`, `theory`, `deps`, `clean` |
| `requirements.txt` | numpy, scipy, matplotlib, jupyter, nbconvert, ipykernel |

## Sibling courses

- [`quantum-mechanics/`](../quantum-mechanics/) is the prerequisite: wave
  mechanics, Dirac notation, spin, angular momentum, hydrogen and
  perturbation theory, all used here.
- [`quantum-field-theory/`](../quantum-field-theory/) is the sequel.
  Chapter 12 here ends where its Dirac-field chapter begins, and the Lamb
  shift of Chapter 9 and the electron's `g − 2` lead into its radiative
  corrections.
- [`quantum-field-dynamics/`](../quantum-field-dynamics/) takes the
  Euclidean path integral of Chapter 8 to fields, lattices and instantons.
- [`computational-physics/`](../computational-physics/) covers the
  integrators and the information theory behind Chapters 1 and 10.
