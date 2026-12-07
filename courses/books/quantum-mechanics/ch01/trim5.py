import sys, re
p = sys.argv[1]
s = open(p).read()
R = []
def r(old, new): R.append((old, new))
def para(prefix):
    m = re.search(r"^" + re.escape(prefix) + r".*$", s, re.M)
    if not m: print("MISSING para:", prefix); sys.exit(1)
    return m.group(0)
r(para("A gas of `N` atoms has a finite number"),
  "A gas of `N` atoms has a finite number, `3N`, of quadratic terms, so equipartition gives a finite `(3/2)Nk_B T`. A cavity has infinitely many modes, and the sum diverges. Equipartition fails only for modes with `hν ≳ k_B T`, which a gas does not have.")
r(para("Diffraction shows that electrons have a wavelength."),
  "Diffraction shows that electrons have a wavelength, but not what is waving. The two-slit experiment, which Feynman called the only mystery of quantum mechanics, forces the question. Section 1.4.1 computes the pattern; Section 1.4.2 runs the experiment one particle at a time.")
r(para("Young's two-slit experiment of 1801"),
  "Young's two-slit experiment of 1801 established that light is a wave. The same formulas apply to photons, electrons and molecules.")
r(para("Water waves passing through two gaps"),
  "Water waves through two gaps in a harbour wall make the same pattern of calm and rough lines. The formula assumes the *Fraunhofer* (far-field) regime, `L ≫ d²/λ`, in which the rays from the two slits to a point are nearly parallel.")
r(para("The fringes are 2.5 mm apart"),
  "The fringes are 2.5 mm apart, and the screen is ten times the Fraunhofer distance.")
r(para("The maxima sit at `L tan θ_m`"),
  "The maxima sit at `L tan θ_m` to within the 0.1 μm grid step. The window holds `m = −4 … 4`, so their mean spacing is exactly `y₄/4`, which exceeds `λL/d` by 0.13 μm per fringe: the difference between `tan θ` and `sin θ` at the outer fringes, where `θ ≈ 10 mrad`.")
r(para("The fringe heights follow"),
  "The heights follow `sinc²(πm/5)`, and the fifth fringe vanishes because the envelope's first zero falls on it.")
r(para("With waves the pattern is no surprise."),
  "With waves the pattern is no surprise. The surprise comes when the source is so weak that particles pass through one at a time, as Example 1.14 showed is possible.")
r(para("A detector at the screen registers each particle"),
  "A detector at the screen registers each particle as a single dot, never as a faint spread-out wave. Tonomura and colleagues (1989) did the experiment with electrons. At first the dots look random; as thousands accumulate, the fringes appear. Each particle lands at a random spot, but the *probability* of landing near `y` follows the interference pattern.")
r(para("Now close one slit."),
  "Now close one slit. The dots spread under the single-slit envelope, with no fringes. If each particle went through one slit or the other, the two-slit distribution would be the sum of the two single-slit ones. It is not: at a dark fringe, opening the second slit *reduces* the count to zero.")
r(para("The rule that works is this"),
  "The rule that works is this: each route contributes a complex number, an *amplitude*; the amplitudes of indistinguishable routes add; and the probability is the squared magnitude of the sum. Two marching bands illustrate it: their loudnesses add only if their beats are unrelated; in lockstep the sound doubles in amplitude, and exactly out of step it cancels.")
r(para("`Δy = λL/d = 0.1669 nm"),
  "`Δy = λL/d = 0.1669 nm × 1 m/1 μm = 166.9 μm`. Even with micrometre slits the fringes are a sixth of a millimetre apart. Real electron experiments use an electron biprism (a charged wire that deflects the two halves of the beam toward each other) and magnify the pattern with electron lenses.")
r(para("`dE/dp = pc²/E"),
  "`dE/dp = pc²/E = γmvc²/(γmc²) = v`, and `v_p = ω/k = E/p`, so `v_p v_g = c²`. For 100 keV, `v_g = 0.5482c` and `v_p = 1.8241c`. No energy or information travels with the crests; signals travel at the group velocity, below `c`.")
for old, new in R:
    if old not in s:
        print("MISSING:", old[:80]); sys.exit(1)
    s = s.replace(old, new, 1)
open(p, 'w').write(s)
