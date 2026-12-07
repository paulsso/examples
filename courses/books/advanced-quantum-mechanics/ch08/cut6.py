import re,glob
def wc(s): return len(re.findall(r"\w+", re.sub(r"</?[A-Za-z][A-Za-z0-9]*(?:\s[^<>]*)?>", " ", s)))
R=[
("""The classical path is a stationary point of the action: there is no linear term. The last term is the action of `η` alone, and it does not know about `x_a` or `x_b`. Therefore""",
"""There is no linear term, and the last term does not know about `x_a` or `x_b`. Therefore"""),
("""The classical path is always stationary but not always a minimum: "least action" should be "stationary action".""",""""""),
("""The quadratic term then depends on the classical path, hence on the end points, and the cubic and quartic terms make the fluctuation integral non-Gaussian. The semiclassical approximation of Section 8.4.1 keeps only the quadratic term: exact for the oscillator, approximate otherwise.""",
"""The quadratic term then depends on the end points, and the higher terms make the integral non-Gaussian. The semiclassical approximation of Section 8.4.1 keeps only the quadratic term."""),
("""This is what `mehler_kernel` implements. The same factor appeared in the WKB connection formulas of Chapter 7: each smooth turning point of a bound orbit contributes `−π/2`, and the two turning points of a period give the `½` in the Bohr–Sommerfeld rule `(n + ½)h`. A turning point is a focal point in phase space, and the Maslov index counts both.""",
"""This is what `mehler_kernel` implements. In the WKB analysis of Chapter 7 each smooth turning point contributes the same `−π/2`, and the two of a period give the `½` in the Bohr–Sommerfeld rule `(n + ½)h`."""),
("""Exercise 8.16 shows that the number of such sign changes equals the number of negative directions of the action's second variation.""","""Exercise 8.16 counts these sign changes."""),
("""A naive `√(1/sin ωt)` would get the phase wrong, and no single-state calculation would notice; an interference experiment between paths of different `ν` would.""",""""""),
("""The program counts 0, 1 and 2 negative eigenvalues at `t = 1, 4, 7`, equal to `ν`. Each negative direction makes its Fresnel integral contribute `e^{−iπ/4}` instead of `e^{+iπ/4}`, a net `−π/2`: the Maslov index is the Morse index, the number of independent ways in which the classical path fails to be a minimum.""",
"""The program counts 0, 1 and 2 at `t = 1, 4, 7`, equal to `ν`. Each negative direction gives its Fresnel integral `e^{−iπ/4}` instead of `e^{+iπ/4}`: the Maslov index is the Morse index, the number of ways in which the classical path fails to be a minimum."""),
("""The sliced form is now an honest integral of positive functions. The free Euclidean slice""","""The free Euclidean slice"""),
("""The grid adds no visible error because the kernel is a smooth Gaussian, for which the rectangle rule is spectrally accurate. In real time the grid would have to resolve oscillations of wavelength `2πħε/(m|Δx|)`.""",
"""The grid adds no visible error, since the rectangle rule is spectrally accurate for the smooth Gaussian kernel; in real time it would have to resolve oscillations of wavelength `2πħε/(m|Δx|)`."""),
("""The `O(Δτ²)` law holds for any smooth potential, so Richardson works here too.""",""""""),
("""Sums of phases are hard: they cancel, and a computer must resolve every oscillation. Replace""","""Sums of phases cancel, and a computer must resolve every oscillation. Replace"""),
]
for p in sorted(glob.glob('part[1-4].md')):
    s=open(p).read(); b0=wc(s)
    for a,b in R:
        if a in s: s=s.replace(a,b)
    s=s.replace(' \n','\n').replace('  \n','\n')
    open(p,'w').write(s); print(p,b0,wc(s))
