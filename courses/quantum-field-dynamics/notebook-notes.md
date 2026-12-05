# quantum-field-dynamics — notes from the notebook author (module issues, worked around)
N-1 qfd.py has no function for the one-loop MOM-scheme prediction λ + (3/2)λ²[B̄(q_ref²) − B̄(Q²)]; theory_examples.py and the ch05 notebook compute it inline. (Optional: add a module function and use it in both.)
N-2 curie_weiss_magnetization docstring says "largest root" but for h < 0 returns the negative (stable) root. Fix docstring.
N-3 bubble_msbar (Ch 4) and phi4_bubble_msbar (Ch 5) compute essentially the same integral, opposite sign, different arguments (m², μ² vs m, μ). Redundant.
N-4 phi4_flow_numeric integrates only forward in t; ch06 notebook flows to the IR by passing −β.
N-5 qfd.py imports scipy submodules several times under per-chapter aliases (cosmetic).
N-6 't Hooft–Veltman 1972 twice in Further reading (= A-12).
