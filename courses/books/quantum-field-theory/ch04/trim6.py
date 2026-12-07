s=open('chapter.md').read()
R=[]
def r(a,b): R.append((a,b))
r("""The contour arguments of [Sub chapter 4.3](#43-greens-functions-and-the-iε) take `ε → 0` at the end. This sub chapter keeps `ε` finite, where everything is exact, and then checks the contour results by the bluntest method available: integrating along the real `k₀` axis, where there is no contour at all and only the position of the `iε` in the integrand can make a difference.""",
"""The contour arguments of [Sub chapter 4.3](#43-greens-functions-and-the-iε) take `ε → 0` at the end. Here `ε` stays finite, where everything is exact, and the results are checked by integrating along the real `k₀` axis, with no contour at all.""")
r("""At finite `ε` the poles are off the axis and the integrals are ordinary. Each prescription has a closed form, which `qft.mode_propagator(t, omega, eps, kind)` evaluates.""",
"""At finite `ε` the poles are off the axis, and `qft.mode_propagator(t, omega, eps, kind)` evaluates each prescription's closed form.""")
r("""Note the units. In the Feynman prescription `ε` is added to `k₀² − ω²` and has units of frequency squared; the decay rate it produces is `ε/(2ω)`. In the retarded and advanced prescriptions it is added to `k₀` and has units of frequency; the decay rate is `ε` itself. Equal numbers for `ε` are therefore not equal amounts of friction.""",
"""Note the units. In the Feynman prescription `ε` is added to `k₀² − ω²`, has units of frequency squared, and gives the decay rate `ε/(2ω)`. In the retarded and advanced ones it is added to `k₀`, has units of frequency, and is itself the decay rate. Equal values of `ε` are not equal amounts of friction.""")
r("""The pole at `+ω′` sits just below the axis and the one at `−ω′` just above, by `0.0499`. The first-order shift is purely imaginary; the real part moves only at second order.""",
"""The poles sit `0.0499` below and above the axis; the real part moves only at second order.""")
r("""**Example 4.26** (Residues by a contour integral). As an independent check of the residues, the program computes each one by integrating numerically round a small circle about the pole, and assembles `G(2)`:""",
"""**Example 4.26** (Residues by a contour integral). Each residue by a numerical integral round a small circle about the pole:""")
r("""The circle integrals reproduce the closed forms: `G_F(2) = −0.1681953 − 0.4188412i` and `G_R(2) = −0.7444698i`. With the same `ε = 0.1`, the Feynman function decays half as fast as the retarded one, as the units argument predicts.""",
"""The circle integrals reproduce the closed forms. With the same `ε = 0.1`, the Feynman function decays half as fast as the retarded one.""")
r("""The limit is `e^{−2i}/2`, with real part `cos(2)/2 = −0.2080734183`. The slope term grows with `|t|`: the `iε` damps long times most, so at fixed `ε` the Feynman function is accurate only for `|t| ≪ 2ω/ε`. That is the price of a regulator, and the reason `ε → 0` must be taken at the end of a calculation, not the beginning.""",
"""The limit is `e^{−2i}/2`, with real part `cos(2)/2 = −0.2080734183`. The slope grows with `|t|`: at fixed `ε` the Feynman function is accurate only for `|t| ≪ 2ω/ε`, which is why `ε → 0` is taken at the end of a calculation.""")
r("""The contour arguments are elegant but they hide what the numbers are. The bluntest test is to integrate `∫ dk₀/(2π) e^{−ik₀t} G̃(k₀)` along the real axis, at finite `ε`, with no contour deformation at all.""",
"""The bluntest test of the contour arguments is to integrate `∫ dk₀/(2π) e^{−ik₀t} G̃(k₀)` along the real axis at finite `ε`.""")
r("""The integrand is split into its real and imaginary parts and its cosine and sine transforms, so that every call to QUADPACK sees a real function.""",
"""Real and imaginary parts, cosine and sine transforms are done separately, so QUADPACK always sees a real function.""")
r("""Every entry agrees to `10⁻⁹`. On the real axis there is no contour: where the `iε` sits decides. Added to `k₀² − ω²`, it gives the time-symmetric `e^{−iω′|t|}/(2ω′)`; added to `k₀` itself, its sign picks a response only after `t = 0` (retarded) or only before it (advanced). The zeros are not small numbers that happen to round to zero: the retarded integrand is analytic in the upper half-plane, and for `t < 0` its integral cancels exactly.""",
"""Every entry agrees to `10⁻⁹`. On the real axis there is no contour: where the `iε` sits decides. Added to `k₀² − ω²`, it gives the time-symmetric `e^{−iω′|t|}/(2ω′)`; added to `k₀` itself, its sign picks a response only after `t = 0` (retarded) or only before it (advanced).""")
for a,b in R:
    assert a in s, a[:80]
    s=s.replace(a,b)
open('chapter.md','w').write(s)
