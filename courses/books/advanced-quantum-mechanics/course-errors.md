# advanced-quantum-mechanics: errors book writers found in the course files (not fixed; for the user)
- (Ch 2) THEORY.md Ex 7 answer: invariant vectors (|1⟩+|−1⟩)/√2, i|0⟩, i(|1⟩−|−1⟩)/√2 are "up to phases |x⟩, |y⟩, |z⟩" — in the order listed they are |y⟩, |z⟩, |x⟩ (Condon–Shortley).
- (Ch 2) THEORY.md applies Stone's theorem without the strong-continuity condition (minor).
- (Ch 10) THEORY.md Ex 3 answer: positivity from |+⟩ gives T₂ ≤ 2T₁ only at late times and for relaxation to a pure ground state; 'every Lindblad term adds a nonnegative amount to the coherence decay rate' holds only for phase-covariant generators (a σ_x jump leaves r_x undamped). aqm.driven_two_level_ops(gamma=0) still returns a zero-rate σ₋ jump (harmless).
- (Ch 8) aqm.transfer_matrix_spectrum gives no warning when √Δτ falls below the grid spacing: Δτ = 0.001 on the default 301-point grid returns E₀ = −1.27 instead of 0.5 (book: Exercise 8.19).
- (Ch 11) THEORY.md Ex 7: θ = arcsin(1/16) = 0.06254076… → 0.0625408 (not 0.0625407); k = 12 unaffected. Grover k_opt = ⌊π/(4θ)⌋ stated without why (it is the nearest integer to π/(4θ) − ½: exact).
