# An Introduction to Quantum Field Theory

A first course in quantum field theory: why relativity and quantum mechanics need fields, canonical quantization of scalar, Dirac and electromagnetic fields, propagators and causality, Feynman diagrams, cross sections, tree-level QED, radiative corrections and spontaneous symmetry breaking, with Python notebooks and every quoted number checked.

The thread is **fields as infinitely many oscillators**. The course starts
from a lattice of coupled oscillators that the module can diagonalize, takes
the continuum limit, and then computes real observables (Casimir energies,
cross sections, the running of α, the electron's g − 2), checking each
against its closed form.

## Chapters

1. **Why Fields: Relativity, Causality and Natural Units** — natural units, the Lorentz group, and a particle that leaks out of its light cone
2. **Classical Field Theory and Noether's Theorem** — Klein–Gordon from masses and springs, Noether charges under leapfrog, the Belinfante tensor
3. **Canonical Quantization of the Free Scalar Field** — modes as oscillators, Fock space, and the Casimir energy `−π/(24L)` from two regulators
4. **Causality, Propagators and the Feynman iε** — correlators that leak, commutators that do not, and the pole prescriptions
5. **Interacting Fields, Wick's Theorem and Feynman Diagrams** — counting contractions, symmetry factors, and an asymptotic series
6. **Scattering: The S-Matrix, LSZ and Cross Sections** — Mandelstam variables, two-body phase space, φ⁴ cross sections in nanobarns
7. **The Dirac Field** — gamma matrices, spinors and spin sums, and why fermions need anticommutators
8. **The Electromagnetic Field and Photons** — two polarizations, the Ward identity, Gupta–Bleuler, and the Casimir force between plates
9. **Quantum Electrodynamics at Tree Level** — e⁺e⁻ → μ⁺μ⁻ from spinors and traces, `1 + cos²θ`, and the R-ratio
10. **More QED Processes: Compton, Mott and Bhabha** — Klein–Nishina, the electron's spin in Mott scattering, crossing and the Fermi sign
11. **Radiative Corrections: Loops, Regularization and Running α** — regulators, vacuum polarization, running α to the Z, and g − 2 through four loops
12. **Symmetry Breaking: Goldstone Bosons and the Higgs Mechanism** — the Mexican hat, counting Goldstones, the Abelian Higgs model, W and Z masses

Each chapter has a notebook in [`notebooks/`](notebooks/) with plots,
parameter sweeps and a "try this" section. [DOCUMENTATION.md](DOCUMENTATION.md)
describes every notebook and every function of the shared module
[`qft.py`](qft.py), with the numbers to expect. [THEORY.md](THEORY.md) is the
companion: the derivations, worked examples with real output, exercises with
answers and test sketches, every number reproduced by `make theory`, which
checks the results against independent values.

## Running

Requires Python 3.10+ with NumPy, SciPy, matplotlib and Jupyter
(`requirements.txt`).

```bash
make deps     # python3 -m pip install -r requirements.txt
make run      # execute all 12 notebooks into out/
make theory   # THEORY.md's worked examples, self-checking (no Jupyter needed)
make clean    # remove out/ and caches
```

The notebooks are committed without outputs. Open them with Jupyter from
the `notebooks/` directory, or read the executed copies in `out/` after
`make run`. Natural units `ħ = c = 1` and the metric `(+, −, −, −)` are used
throughout, with `ħc = 197.327 MeV fm` and `1 GeV⁻² = 0.3894 mb` to get back to
the laboratory.

## Layout

| File | Purpose |
|---|---|
| `qft.py` | The shared module: every function the notebooks and the theory program use |
| `notebooks/chNN-*.ipynb` | One notebook per chapter: explanation, plots, explorations (committed without outputs) |
| `THEORY.md` | Companion: derivations, worked examples, exercises with answers, test sketches |
| `theory_examples.py` | THEORY.md's worked examples, self-checking through `qft.py` (`make theory`) |
| `DOCUMENTATION.md` | What each notebook shows and what every function computes |
| `Makefile` | `run`, `theory`, `deps`, `clean` |
| `requirements.txt` | numpy, scipy, matplotlib, jupyter, nbconvert, ipykernel |

## Sibling courses

- [`quantum-mechanics/`](../quantum-mechanics/): the introductory course;
  the harmonic oscillator this course quantizes field by field, and Bell
  correlations.
- [`advanced-quantum-mechanics/`](../advanced-quantum-mechanics/): the
  prerequisite; its Dirac-equation and scattering chapters lead into
  Chapters 6–10 here.
- [`quantum-field-dynamics/`](../quantum-field-dynamics/): the sequel;
  path integrals, renormalization and the renormalization group.
- [`computational-physics/`](../computational-physics/): coupled oscillators,
  normal modes and symplectic integrators, the classical side of Chapters 2
  and 3.
