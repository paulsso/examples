# quantum-field-dynamics — reviewer A findings (THEORY.md)

Scripts: ~/scratch/qc/quantum-field-dynamics/review-A/verify1–4.py (own code, not qfd.py).
258/258 pass, quoted blocks match; all numbers recomputed match; 13 internal + 9 sibling links resolve.

A-1 [1 error high] Ch 7 "Exponents" (~1279): "Only two of these exponents are independent. The scaling relations α + 2β + γ = 2 and 2 − α = dν fix the rest." Five exponents, two relations → three independent; Fisher γ = ν(2 − η) missing. Fix: list Rushbrooke, Fisher, hyperscaling (then two independent).
A-2 [1 imprecise high] Ch 4 uses d = 4 − 2ε (~719, pole 1/ε); Ch 5 (~904) switches to d = 4 − ε silently; Ch 6–7 continue. Fix: one sentence in Ch 5 adopting Peskin–Schroeder's d = 4 − ε (and that the Ch 4 pole 1/ε becomes 2/ε).
A-3 [1 imprecise medium] Ch 3 (~626): "as it does for any alternating asymptotic series" — false in general; holds because Z(λ) is a Stieltjes function (completely monotone). Say that.
A-4 [1 imprecise high] Ch 4 (~733): "Shifting k → k − xp" — with 1/(AB) = ∫[xA + (1 − x)B]⁻² and B = (k + p)² + m², the shift is k → k − (1 − x)p (Δ unchanged).
A-5 [1 imprecise high] Ch 1 (~103): "makes the action a quadratic form, −½φAφ with A = i(…)" → "makes the exponent iS a quadratic form".
A-6 [1 imprecise high] Ch 2 (274–275): Minkowski action has only V(φ) but S_E adds ½m²φ² + V(φ). Make consistent.
A-7 [1 imprecise high] Ch 2 (277) "Euclidean conventions, used from here on" but Ch 9–11 are Minkowski. Fix: "unless stated" in Ch 2 and a note at the start of Ch 9.
A-8 [4 error high] Ch 2 (~336): "The Ising transfer matrices of [computational-physics, Chapter 10] are the same construction with a discrete spin." That chapter has no transfer matrices. Fix: point to this chapter's Exercise 1 (1D chain) or this course's Ch 12 (16×16 transfer matrix).
A-9 [4 error high] Ch 4 (~762): "It is the default for gauge theories ([Chapter 9])" — Ch 9 never mentions dim reg. Fix: link Ch 10 (MS-bar running of α_s).
A-10 [4 imprecise medium] Ch 2 (~270): "This is the rotation that Chapter 1 did for a single mode." Ch 1 rotated a field variable by 45°, not time by 90°. Say "the time-coordinate version of".
A-11 [5 error high] Further reading (2396): Ginsparg–Wilson title should be "A remnant of chiral symmetry on the lattice", Phys. Rev. D 25, 2649 (1982).
A-12 [6 typo] 2370–2371: 't Hooft–Veltman 1972 twice. Delete one.
A-13 [6 typo] Further reading mixes "Phys. Rev." and "Physical Review" etc. Use abbreviated throughout.
A-14 [6 typo] 130: "Pf A² = det A" → "(Pf A)² = det A".
A-15 [6 typo] 277–278: "x = (τ, x)" and "p² = p₄² + p²" read as tautologies. Use 𝐱 and |𝐩|².
A-16 [6 imprecise] ~556: Γ "computed … by convexity (Chapter 8)" — Ch 8 computes by exact Legendre transform; convexity is a property.
A-17 [6 imprecise] Ch 6 (1182, 1197–1200): Callan–Symanzik check uses λ(μ₀) = 0.5 (theory_examples.py ~538), never stated; surrounding text uses λ₀ = 1. State λ(μ₀) = 0.5.
A-18 [6 imprecise] Ch 9 (~1758): "the true Δ (1/Δ summed over copies)" garbled → "1/Δ = Σ_copies 1/|∂G/∂θ|, so Δ = r/2" (matches "|x1|/2" output).
A-19 [6 typo] 1887, output line printed by theory_examples.py: "course.qcd_beta0" — internal alias; fix the label in the script (e.g. "qcd_beta0") and the quoted block.
A-20 [6 imprecise] ~2097: "the Hamiltonian of the shared core" → name `fd_hamiltonian`.
