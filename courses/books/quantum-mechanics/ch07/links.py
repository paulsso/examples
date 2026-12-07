p='/home/oskar/Projects/examples-wt/books/quantum-mechanics/book/07-two-level-systems.md'; s=open(p).read()
C2='02-schrodinger-equation.md'; C3='03-uncertainty.md'
R=[
("what Chapters 2 and 3 used informally", f"what [Chapter 2]({C2}) and [Chapter 3]({C3}) used informally"),
("on which Chapters 8, 11 and 12 build", "on which [Chapter 8](08-spin.md), [Chapter 11](11-approximation-methods.md) and [Chapter 12](12-entanglement-and-bell.md) build"),
("The wave function of Chapter 2 reappears", f"The wave function of [Chapter 2]({C2}#21-the-wave-function-and-the-born-rule) reappears"),
("**superposition principle** of Chapter 2:", f"**superposition principle** of [§2.2.2]({C2}#222-linearity-and-superposition):"),
("the integral of Chapter 2, `", f"the integral of [Chapter 2]({C2}), `"),
("a small identity that Chapter 12 uses often", "a small identity that [§12.3.3](12-entanglement-and-bell.md#1233-density-matrices-and-the-partial-trace) uses often"),
("Chapter 2 stated the Born rule for position", f"[§2.1.1]({C2}#211-probability-from-the-wave-function) stated the Born rule for position"),
("Chapter 3 met this rule as the measurement postulate", f"[§3.1.2]({C3}#312-the-measurement-postulate) met this rule as the measurement postulate"),
("like the double slit of Chapter 1)", "like the double slit of [§1.4.1](01-planck-and-photons.md#141-the-two-slit-pattern))"),
("The wave function of Chapter 2 is the list", f"The wave function of [Chapter 2]({C2}) is the list"),
("the plane waves of Chapter 3, and", f"the plane waves of [§3.2.1]({C3}#321-the-momentum-operator), and"),
("This is the Fourier transform of Chapter 3, now", f"This is the Fourier transform of [§3.2.2]({C3}#322-momentum-space), now"),
("`gaussian_packet(x, 1, 2)` of Chapter 2 (", f"`gaussian_packet(x, 1, 2)` of [§2.3.1]({C2}#231-solving-the-free-particle-in-fourier-space) ("),
("= 0.5`, as Chapter 3 found.", f"= 0.5`, as [Chapter 3]({C3}) found."),
("which is why Chapter 5 could write", "which is why [§5.2.2](05-harmonic-oscillator.md#522-position-and-momentum-as-matrices) could write"),
("Chapter 8 explains this picture.", "[§8.4.2](08-spin.md#842-rotations-of-spinors) explains this picture."),
("Chapter 3 postulated that observables", f"[§3.1](03-uncertainty.md#31-observables-are-hermitian-operators) postulated that observables"),
("Chapter 3 used the integral form", f"[§3.1.1]({C3}#311-operators-and-expectation-values) used the integral form"),
("The measurement postulate of Chapter 3 now reads", f"The measurement postulate of [Chapter 3]({C3}) now reads"),
("Where did this fact matter in Chapter 3?", f"Where did this fact matter in [Chapter 3]({C3})?"),
("In Chapter 3, Robertson's inequality", f"In [§3.3.2]({C3}#332-robertsons-inequality), Robertson's inequality"),
("and the spin rotations of Chapter 8.", "and the spin rotations of [§8.4.2](08-spin.md#842-rotations-of-spinors)."),
("The Schrödinger equation of Chapter 2, written", f"The Schrödinger equation of [§2.2.1]({C2}#221-from-plane-waves-to-a-wave-equation), written"),
("Chapter 2 called such states **stationary**", f"[§2.2.3]({C2}#223-stationary-states) called such states **stationary**"),
("Chapter 8 meets the same sign when", "[§8.4.3](08-spin.md#843-the-4π-story-and-laboratory-frequencies) meets the same sign when"),
("degenerate perturbation theory of Chapter 11.", "degenerate perturbation theory of [§11.3](11-approximation-methods.md#113-degenerate-perturbation-theory)."),
("second-order perturbation shift of Chapter 11.", "second-order perturbation shift of [§11.1.2](11-approximation-methods.md#1112-second-order-and-the-recursion)."),
]
for a,b in R:
    assert s.count(a)==1, a
    s=s.replace(a,b)
open(p,'w').write(s)
