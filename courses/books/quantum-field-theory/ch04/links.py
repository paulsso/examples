s=open('chapter.md').read()
R=[("Chapter 3 turned the Klein–Gordon field","[Chapter 3](03-canonical-quantization.md) turned the Klein–Gordon field"),
("it is the line of every Feynman diagram from Chapter 5 on.","it is the line of every Feynman diagram from [Chapter 5](05-feynman-diagrams.md) on."),
("Chapter 1 ended with a worry:","[Chapter 1](01-why-fields.md#142-a-particle-outside-its-light-cone) ended with a worry:"),
("and the states `|p⟩ = √(2E_p) a_p†|0⟩` of Chapter 3,","and the states `|p⟩ = √(2E_p) a_p†|0⟩` of [Chapter 3](03-canonical-quantization.md#331-the-vacuum-and-one-particle-states),"),
("The Heisenberg-picture field of Chapter 3 is","The Heisenberg-picture field of [§3.2.2](03-canonical-quantization.md#322-hamiltonian-momentum-and-time-evolution) is"),
("why the states of Chapter 3 carry the factor","why the states of [§3.3.1](03-canonical-quantization.md#331-the-vacuum-and-one-particle-states) carry the factor"),
("returns with the divergences of Chapter 11.","returns with the divergences of [Chapter 11](11-running-alpha.md#111-where-loops-diverge)."),
("connects it to the leaking amplitude of Chapter 1,","connects it to the leaking amplitude of [Chapter 1](01-why-fields.md#142-a-particle-outside-its-light-cone),"),
("Chapter 1 studied the one-particle Hamiltonian","[Chapter 1](01-why-fields.md#142-a-particle-outside-its-light-cone) studied the one-particle Hamiltonian"),
("this gives the closed form of Chapter 1,","this gives the closed form of [§1.4.2](01-why-fields.md#142-a-particle-outside-its-light-cone),"),
("against the Chapter 1 function:","against the function of [§1.4.2](01-why-fields.md#142-a-particle-outside-its-light-cone):"),
("with spacing `a`, as in Chapter 2:","with spacing `a`, as in [§2.2.1](02-classical-fields.md#221-the-chain-as-a-discretized-field):"),
("just the canonical commutator of Chapter 3.","just the canonical commutator of [Chapter 3](03-canonical-quantization.md#321-the-mode-expansion-of-the-field)."),
("A complex scalar field (Chapter 2) has","A complex scalar field ([§2.3.3](02-classical-fields.md#233-the-u1-charge-of-the-complex-field)) has"),
("the leak of Chapter 1 would have nothing","the leak of [Chapter 1](01-why-fields.md#142-a-particle-outside-its-light-cone) would have nothing"),
("with the Chapter 1 amplitude as its slope","with the amplitude of [§1.4.2](01-why-fields.md#142-a-particle-outside-its-light-cone) as its slope"),
("every Feynman diagram (Chapter 5), because","every Feynman diagram ([§5.2.1](05-feynman-diagrams.md#521-normal-ordering-and-contractions)), because"),
("and Chapter 11 uses it to do loop integrals.","and [§11.2.1](11-running-alpha.md#1121-wick-rotation-and-a-hard-cutoff) uses it to do loop integrals."),
("(Exercise 4.8). These are correlations without signalling","(Exercise 4.8, and [§1.3.2](01-why-fields.md#132-causality-in-quantum-theory)). These are correlations without signalling"),
]
for a,b in R:
    assert s.count(a)==1, a
    s=s.replace(a,b)
open('chapter.md','w').write(s)
