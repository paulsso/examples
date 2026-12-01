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
| [rust-embedded](rust-embedded/) | Rust | 15 | type-state, SPSC Acquire/Release, CRC over GF(2), fixed-point biquad and CORDIC |

Related courses cross-reference each other. Examples: analog-synthesis ↔
python-audio (the same oscillators and filters in analog and digital form),
computational-physics ↔ python-fluids (integrators, spectral methods), and
c-programming → c-cpp-patterns → cpp-game-engine.

## Running

```bash
make theory              # every course's theory examples (~45 s) — the CI gate
make theory-python-audio # one course
make list                # course directories
```

Each course's own `make run` runs its chapters; see the course README for
its prerequisites. Toolchains used across the repo: gcc/g++ (C11, C++17–23),
Rust (std only), Python 3.10+ with NumPy.
