import sys, re
p = sys.argv[1]
s = open(p).read()
R = []
def r(old, new): R.append((old, new))
def para(prefix):
    m = re.search(r"^" + re.escape(prefix) + r".*$", s, re.M)
    if not m: print("MISSING para:", prefix); sys.exit(1)
    return m.group(0)
r(para("If light comes in photons, three numbers describe a beam"),
  "Three numbers describe a beam of photons: the energy of each, how many arrive per second, and the momentum each carries.")
r(para("The electromagnetic spectrum spans more than ten decades"),
  "Whether a photon can free an electron, break a chemical bond or ionize an atom depends on comparing `hν` with the energy the process needs: a few eV for a bond, 5–25 eV to ionize an atom, against 0.026 eV for `k_B T` at room temperature.")
r(para("The table explains several everyday facts."),
  "Radio and microwave photons carry a millionth of an electronvolt or less, far below any bond energy and below `k_B T`, so for radio engineers light is a classical wave. Microwave ovens heat food by making water molecules rotate, which needs no threshold; they cannot break bonds. Visible photons, at 2–3 eV, just drive the chemistry of vision and photosynthesis, while 5 eV ultraviolet photons break bonds in DNA, which is why ultraviolet light causes sunburn and visible light does not, however bright. The last column is the `x` of Section 1.1.2: a room-temperature oven emits essentially no visible light, since its visible modes, at `x ≈ 100`, are frozen out by `e^{−100}`.")
r(para("A beam of power `P` made of photons"),
  "A beam of power `P` carries `Ṅ = P/(hν)` photons per second. Ordinary beams contain so many that the graininess of light is invisible, as the graininess of water is in a river. Reduce the power enough, though, and the photons arrive one at a time.")
r(para("**Example 1.14** (Counting photons in a beam)."),
  "**Example 1.14** (Counting photons in a beam). For a helium–neon (HeNe) laser at 632.8 nm the program computes the photon rate at 1 mW and at 1 fW (`10⁻¹⁵ W`, after heavy attenuation), and the mean distance `c/Ṅ` between photons along the beam:")
r(para("At 1 mW there are three million billion photons"),
  "At 1 mW photons are 94 nm apart, closer than a wavelength. At 1 fW there are about 3200 per second, 94 km apart, and a metre-long apparatus almost never holds two at once. Light this faint still makes interference fringes once enough photons are recorded, so the fringes cannot come from photons interfering with each other (Section 1.4.2).")
r(para("Maxwell's theory already gives light momentum"),
  "Maxwell's theory already gives a pulse of light of energy `E` a momentum `E/c`. Relativity agrees: `E² = (pc)² + (mc²)²`, and a photon has no rest mass, so `E = pc`. With `E = hc/λ`,")
r(para("This formula is the hinge of Sub chapter 1.3."),
  "This formula, linking a particle property to a wave property through `h`, is the hinge of Sub chapter 1.3.")
r(para("Photon momentum was confirmed for single photons by Compton (1923)."),
  "Compton (1923) confirmed it for single photons: X-rays scattered by nearly free electrons come out with a longer wavelength,")
r(para("where `θ` is the scattering angle. This is exactly what"),
  "at scattering angle `θ`, exactly as energy and momentum conservation predict for a billiard-ball collision between a photon of momentum `h/λ` and an electron at rest. `λ_C = h/(m_e c)` is the electron's *Compton wavelength*. A classical wave would scatter at its own wavelength.")
r(para("**Example 1.15** (Photon momentum, radiation pressure"),
  "**Example 1.15** (Photon momentum, radiation pressure and the Compton wavelength). The program compares `h/λ` with `E/c`, computes the force of a 1 W beam on an absorber (`P/c`) and on a mirror (`2P/c`), and the Compton shift of a copper X-ray line at 90°:")
r(para("A watt of light pushes with a few nanonewtons"),
  "A watt of light pushes with a few nanonewtons, which is why radiation pressure is noticed only where nothing else pushes, as on a solar sail. The Compton shift is a fixed length, 2.4 pm at 90°: five parts in a million of visible light and unobservable, but 1.6% of an X-ray wavelength. Short wavelengths reveal the photon's particle nature, and long ones hide it.")
for old, new in R:
    if old not in s:
        print("MISSING:", old[:80]); sys.exit(1)
    s = s.replace(old, new, 1)
open(p, 'w').write(s)
