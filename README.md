# examples

Self-contained courses, one per directory. Each course has three layers:

| File | Role |
|---|---|
| `README.md` | What the course is, how to run it |
| `DOCUMENTATION.md` | The course text: every chapter and function |
| `THEORY.md` | The companion: derivations, worked examples with real output, exercises with answers, and unit-test sketches per chapter |

Every course also has a self-checking examples program behind `make theory`.
It reproduces each number quoted in its `THEORY.md` and exits nonzero on any
failure, so the theory is tested as well as the code.

## Courses

| Course | Language | Chapters | Theory highlights |
|---|---|---|---|
| [algorithms](algorithms/) | C, C++, Rust, Python | 12 | loop invariants, quicksort's 2n ln n, HyperLogLog's 1.04/√m, FFT string matching, Grover vs binary search |
| [analog-synthesis](analog-synthesis/) | Python, SPICE | 10 | Ebers–Moll expo converter and V_T tempco, relaxation-oscillator period, SVF as a damped oscillator, OTA tanh, noise budgets |
| [c-programming](c-programming/) | C | 12 | abstract machine, promotions, IEEE 754, strict aliasing, amortized doubling, cache effects |
| [c-cpp-patterns](c-cpp-patterns/) | C, C++ | 12 | exception-safety guarantees, error-handling cost, UB checked in the emitted assembly, Liskov |
| [computational-physics](computational-physics/) | C | 12 | backward error analysis of Verlet, Feigenbaum and Lyapunov, Ising detailed balance, unitary Crank–Nicolson and split-operator tunneling |
| [cpp-game-engine](cpp-game-engine/) | C++ | 15 | quaternions as SU(2), vtables and devirtualization, the fixed-timestep loop as a phase accumulator, GJK |
| [kubernetes-web](kubernetes-web/) | YAML, Python | 12 | the HPA as a sampled controller, Erlang C, availability math, power-of-two-choices |
| [kubernetes-devsecops](kubernetes-devsecops/) | YAML, Python | 12 | attack trees, Merkle digests, NetworkPolicy reachability, RBAC lattices, base-rate effects in detection |
| [python-audio](python-audio/) | Python | 13 | aliasing and PolyBLEP, Z-transform, FFT and leakage, STFT/COLA, Gabor uncertainty, FM as Bessel J_n(β) |
| [python-fluids](python-fluids/) | Python | 12 | von Neumann stability, modified equations, multigrid, Helmholtz–Hodge projection, Ghia cavity benchmark |
| [radar-engineering](radar-engineering/) | Python, Jupyter | 12 | the R⁴ radar equation, Mie-series sphere RCS, Marcum Q and Albersheim, the matched filter's 2E/N₀, LFM and Barker sidelobes, CA-CFAR's α, MVDR nulls, Kalman tracking, SAR's D/2 |
| [quantum-mechanics](quantum-mechanics/) | Python, Jupyter | 12 | Planck and Wien's 4.965, Δx·Δp in the box, tunneling by transfer matrices, Rabi oscillations, hydrogen, helium's 27/16, CHSH 2√2 |
| [advanced-quantum-mechanics](advanced-quantum-mechanics/) | Python, Jupyter | 12 | Kramers degeneracy, Clebsch–Gordan, the golden rule, Berry phase −Ω/2, partial waves, WKB, path integrals, Lindblad decoherence, Grover, Dirac hydrogen |
| [quantum-field-theory](quantum-field-theory/) | Python, Jupyter | 12 | the 1D Casimir −π/24L, asymptotic perturbation series, e⁺e⁻ → μ⁺μ⁻ at 86.8 nb/s, Klein–Nishina, running α, Schwinger's α/2π, the Higgs mechanism |
| [quantum-field-dynamics](quantum-field-dynamics/) | Python, Jupyter | 12 | Gaussian and Grassmann integrals, lattice propagators, β = 3λ²/16π², Wilson–Fisher ε-expansion, Coleman–Weinberg, asymptotic freedom, π⁰ → γγ, lattice Monte Carlo |
| [statistical-inference](statistical-inference/) | Python, Jupyter | 12 | Born's rule as a distribution, Swerling targets as χ², Berry–Esseen and the P_fa = 10⁻⁶ tail, importance sampling, qubit tomography by MLE, Cramér–Rao and the Heisenberg limit, Neyman–Pearson and CHSH significance, Wilson vs Wald, the Kalman filter's NIS test, SPRT |
| [rust-embedded](rust-embedded/) | Rust | 15 | type-state, SPSC Acquire/Release, CRC over GF(2), fixed-point biquad and CORDIC |

Related courses cross-reference each other. Examples: analog-synthesis ↔
python-audio ↔ radar-engineering (the same oscillators, filters and spectra in analog,
digital and radar form),
computational-physics ↔ python-fluids (integrators, spectral methods),
c-programming → c-cpp-patterns → cpp-game-engine, and the quantum sequence
quantum-mechanics → advanced-quantum-mechanics → quantum-field-theory →
quantum-field-dynamics; statistical-inference draws its examples from
quantum-mechanics and radar-engineering.

## Running

```bash
make theory              # every course's theory examples (~45 s) — the CI gate
make theory-python-audio # one course
make list                # course directories
```

Each course's own `make run` runs its chapters; see the course README for
its prerequisites. Toolchains used across the repo: gcc/g++ (C11, C++17–23),
Rust (std only), Python 3.10+ with NumPy (the quantum courses also use SciPy,
and Jupyter for their notebooks).

## Website

All of this is also a typeset website (built for `edu.paulsson.dev`):
course text, theory and highlighted source, with search, dark mode and
print styles. It is generated by [`site/`](site/README.md):

```bash
make site-deps   # once: markdown-it-py + Pygments
make site        # build into _site/ (fails on any broken link or anchor)
make site-serve  # build and serve on http://localhost:8000
make site-test   # generator tests, including a crawl of the built site
```

Each course is also a typeset PDF textbook: the theory as the main text,
the code reference as an appendix, and a numbered bibliography (A4, 36–80
pages):

```bash
make pdf-deps    # once: WeasyPrint
make pdf         # -> _pdf/<course>.pdf
```
