# Quantum Field Dynamics: Path Integrals, Renormalization and the Renormalization Group

A second course in quantum field theory on how fields behave across scales: path integrals and the Euclidean link to statistical mechanics, the effective action, loops and regularization, renormalization of φ⁴, the renormalization group and critical phenomena, gauge theories and asymptotic freedom, anomalies and lattice field theory, with Python notebooks and every quoted number checked.

The thread is one object, the generating functional, read three ways: as
a quantum amplitude, as a statistical partition function, and as a flow of
couplings with scale. Each reading is computed first on a lattice or in
zero dimensions, where everything can be checked exactly (Gaussian and
Grassmann integrals, a 64-site lattice propagator, zero-dimensional φ⁴, a
4×4 Ising model, compact U(1) in two dimensions), and only then stated in
the continuum.

## Chapters

1. **Path Integrals for Fields** — Gaussian integrals, Wick's theorem, Grassmann integration, and why the Minkowski integral oscillates
2. **Euclidean Field Theory and Statistical Mechanics** — Wick rotation, the lattice free field, transfer matrices, lattice mass vs bare mass
3. **Perturbation Theory from the Generating Functional** — W = ln Z, the 1PI effective action, the loop expansion, an asymptotic series
4. **Loops, Divergences and Regularization** — power counting, cutoff vs dimensional regularization, MS-bar, the photon mass a cutoff creates
5. **Renormalization of φ⁴ Theory** — counterterms, β = 3λ²/16π² measured from an amplitude, scheme independence
6. **The Renormalization Group** — running couplings, the Landau pole, RG improvement, Wilson–Fisher fixed point
7. **Critical Phenomena and Universality** — mean field vs Onsager, decimation and Migdal–Kadanoff, the ε-expansion
8. **The Effective Potential and Symmetry Breaking** — Coleman–Weinberg, radiative symmetry breaking, convexity, Goldstone modes
9. **Gauge Theories, Ghosts and BRST** — SU(N) structure constants and Casimirs, Faddeev–Popov, Gribov copies
10. **Asymptotic Freedom and Running in QCD** — β₀ = 11 − 2n_f/3, α_s from M_Z to m_τ at four loops, Λ_QCD
11. **Anomalies, Instantons and Topology** — π⁰ → γγ and N_c = 3, anomaly cancellation, instanton tunnelling, winding numbers
12. **Lattice Field Theory** — Metropolis for compact U(1) and Ising, binning and autocorrelation, continuum limit, fermion doubling

Each chapter has a notebook in [`notebooks/`](notebooks/) with plots and
parameter sweeps to explore. All the computation lives in one module,
[`qfd.py`](qfd.py), which the notebooks import.
[DOCUMENTATION.md](DOCUMENTATION.md) describes what each notebook shows
and every function of `qfd.py`, with the numbers to expect.
[THEORY.md](THEORY.md) is the companion: the derivations, worked examples,
exercises with answers and test sketches. Every number it quotes is
printed and checked by [`theory_examples.py`](theory_examples.py).

## Running

Requires Python 3.10+ with NumPy, SciPy and matplotlib, plus Jupyter for
the notebooks.

```bash
make deps     # python3 -m pip install -r requirements.txt
make run      # execute all 12 notebooks into out/
make theory   # THEORY.md's worked examples, self-checking: 258 / 258 checks (no Jupyter needed)
make clean    # remove out/ and caches
```

To explore interactively, open `jupyter lab notebooks/`. The notebooks are
committed without outputs. `make run` saves executed copies, figures
included, in `out/`. Monte Carlo runs are seeded, so every run gives the
same numbers.

## Layout

| File | Purpose |
|---|---|
| `notebooks/chNN-*.ipynb` | One notebook per chapter: explanation, plots, a "try this" |
| `qfd.py` | The shared module: every function the notebooks and the checks use |
| `DOCUMENTATION.md` | What each notebook shows, and every function of `qfd.py` |
| `THEORY.md` | Companion: derivations, worked examples, exercises, test sketches |
| `theory_examples.py` | THEORY.md's worked examples, self-checking (`make theory`) |
| `Makefile` | `run`, `theory`, `deps`, `clean` |
| `requirements.txt` | numpy, scipy, matplotlib, jupyter, nbconvert, ipykernel |

## Sibling courses

- [`quantum-field-theory/`](../quantum-field-theory/) is the prerequisite:
  canonical quantization, Feynman rules and tree-level QED. This course
  picks up where its radiative corrections and Higgs chapters stop.
- [`advanced-quantum-mechanics/`](../advanced-quantum-mechanics/) derives
  the path integral of quantum mechanics and the WKB tunnelling exponent
  that Chapters 1 and 11 build on.
- [`quantum-mechanics/`](../quantum-mechanics/) is the first course of the
  quantum track.
- [`computational-physics/`](../computational-physics/) samples the 2D
  Ising model by Metropolis Monte Carlo. Chapters 7 and 12 link to it and
  build on it rather than repeat it.
- [`python-fluids/`](../python-fluids/) shows diffusion as imaginary-time
  Schrödinger evolution, the continuation of Chapter 2 seen from the
  other side.
