import sys, re
p = sys.argv[1]
s = open(p).read()
R = []
def r(old, new): R.append((old, new))
def para(prefix):
    m = re.search(r"^" + re.escape(prefix) + r".*$", s, re.M)
    if not m: print("MISSING para:", prefix); sys.exit(1)
    return m.group(0)
r(para("The argument was one of symmetry"),
  "The argument was one of unity, not of data: if nature uses the same `h` for the graininess of light and for the steps of atomic energies, both descriptions should apply to both. De Broglie also noticed that Bohr's rule for hydrogen's orbits, angular momentum `nħ`, becomes \"a whole number of wavelengths around the orbit\", the condition for a standing wave on a closed loop. The idea that bound states are standing waves runs through Chapters 4, 5 and 10.")
r(para("Why do we not see the wave nature"),
  "Why do baseballs not diffract? Waves reveal themselves only at obstacles comparable to their wavelength: sound bends around doorways because its wavelength is a metre, while light, at half a micrometre, casts sharp shadows. Because `h` is tiny, the wavelength of anything we can hold is far smaller than any structure that could diffract it.")
r(para("The baseball's wavelength is"),
  "The baseball's wavelength is 10⁻¹⁹ times the size of a proton, and even the dust grain's is smaller than a nucleus. The electron's 0.12 nm, however, is the spacing between atoms in a solid: a crystal is a diffraction grating of the right size.")
r(para("A hundredfold increase"),
  "A hundredfold increase in energy shortens the wavelength tenfold. From 10 eV to 1000 eV the wavelength spans the interatomic spacings of solids, which is why low-energy electron diffraction works in that range.")
r(para("At 100 eV the correction is"),
  "At 100 eV the correction is 5 × 10⁻⁵, and the first-order estimate matches it to 0.01%. At 100 keV it is 5%, and at 1 MeV the non-relativistic formula is wrong by 40%. Electron microscopes resolve far below the wavelength of light because their electrons have picometre wavelengths, and their designers must use the relativistic formula.")
r(para("A crystal surface is such a grating"),
  "A crystal surface is such a grating, with rows of atoms as scatterers. Davisson and Germer (1927) fired electrons at a nickel crystal and found, at 54 eV, a strong peak of scattered electrons at 50°, which no picture of bouncing particles explains. The atomic rows of their nickel surface are `d = 0.215 nm` apart.")
r(para("The predicted 50.9°"),
  "The predicted 50.9° agrees with the measured 50° within the resolution of the 1927 apparatus. Below 32.5 eV the wavelength exceeds the row spacing and the first-order beam cannot exist; Davisson and Germer saw the peak grow and fade as they varied the energy around 54 eV, as a grating should.")
r(para("The helium wavelength is again"),
  "The helium wavelength is again on the scale of crystal spacings. The C₆₀ wavelength is 400 times smaller than the molecule: what diffracts is the wave of the centre-of-mass motion, whose wavelength is set by the total momentum, not by the size or internal structure.")
r(para("The group velocity equals the particle"),
  "The group velocity equals the particle's velocity, as it must if the wave is to describe the particle's motion. The last line is a preview: the equation follows from `E = ħω`, `p = ħk` and `E = p²/2m` alone, since each `∂/∂t` brings down `−iω` and each `∂/∂x` brings down `ik`. Adding a potential energy `V(x)` gives the Schrödinger equation of Chapter 2. The complex exponential is not a convenience, as in circuit theory: a real wave `cos(kx − ωt)` does not satisfy an equation of first order in time.")
r(para("Successive electrons are on average"),
  "Successive electrons are over a hundred kilometres apart, in an instrument a metre or two long. Each crosses alone, yet the fringes build up: each electron's amplitude passes through both slits and interferes with itself. If a detector at the slits records which one each electron used, the fringes disappear (Exercise 1.25).")
r(para("The electron waves in a metal overlap"),
  "The electron waves in a metal overlap nineteen spacings deep: electrons in metals are thoroughly quantum, as the Pauli principle of Chapter 12 makes concrete. The nitrogen waves are 180 times smaller than the spacing, and air is a classical gas. Planck's constant is small, but not for light particles, short distances, high frequencies or low temperatures. The remaining chapters build the theory for that regime, starting with the equation for the wave.")
for old, new in R:
    if old not in s:
        print("MISSING:", old[:80]); sys.exit(1)
    s = s.replace(old, new, 1)
open(p, 'w').write(s)
