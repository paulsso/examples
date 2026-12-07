import sys, re
p = sys.argv[1]
s = open(p).read()
R = []
def r(old, new): R.append((old, new))
def para(prefix):
    """the whole paragraph (line) starting with prefix"""
    m = re.search(r"^" + re.escape(prefix) + r".*$", s, re.M)
    if not m: print("MISSING para:", prefix); sys.exit(1)
    return m.group(0)

r(para("Max Planck found the correct radiation law"),
  "Planck found the correct radiation law in 1900 by fitting the measurements, then looked for a derivation. The one he found (Planck 1901) keeps the mode count and changes only the energy per mode.")
r(para("with `h` a new constant of nature. Think of a vending machine"),
  "with `h` a new constant of nature. Think of a vending machine that only accepts coins of value `hν`: you can pay nothing, one coin or two, but never half a coin. The Boltzmann factor still weights each allowed energy, but the average is now a sum. Write `β = 1/(k_B T)` and `x = βhν = hν/(k_B T)`, the ratio of the coin to the thermal allowance. The denominator is a geometric series,")
r(para("Why does this help? If the coin"),
  "If the coin `hν` is small compared with `k_B T`, the steps are too fine to notice and the oscillator behaves classically. If it is much larger, the factor `e^{−x}` makes even one step unlikely, and the oscillator stays in its ground state with zero energy. High-frequency modes are *frozen out*: they exist, but the surroundings cannot afford to excite them.")
r(para("At `x = 0.01` the mode holds about a hundred quanta"),
  "At `x = 0.01` the mode holds about a hundred quanta and its energy is within half a percent of `k_B T`. At `x = 1` it holds 0.58 quanta. At `x = 10` it is excited one time in 22,000, and its energy is 2000 times below the classical value. The classical result is the limit of many small quanta.")
r(para("- *Low frequency*, `x ≪ 1`"),
  "- *Low frequency*, `x ≪ 1`: `eˣ − 1 ≈ x + x²/2`, so `⟨E⟩ ≈ k_B T(1 − x/2)` and Rayleigh–Jeans is recovered. A quantum theory must reproduce the classical one where that was tested: the *correspondence principle*.")
r(para("- *High frequency*, `x ≫ 1`"),
  "- *High frequency*, `x ≫ 1`: `⟨E⟩ ≈ hν e^{−x}` and `B_ν ≈ (2hν³/c²) e^{−hν/k_B T}`. The exponential beats the `ν³`. This tail is Wien's 1896 law, fitted to short-wavelength data before Planck.")
r(para("The module evaluates Planck's law with `np.expm1`"),
  "The module uses `np.expm1`, which computes `eˣ − 1` without the cancellation that ruins `np.exp(x) − 1` at small `x`:")
r(para("**Example 1.5** (Planck against Rayleigh–Jeans"),
  "**Example 1.5** (Planck against Rayleigh–Jeans at the Sun's temperature). The program evaluates both module functions at `T = 5772 K` where `x = 0.01, 1, 10`, checks their ratio against `(eˣ − 1)/x`, and tests Wien's tail at `x = 10`:")
r(para("The classical law is right to 0.5% at `x = 0.01`"),
  "The classical law is right to 0.5% at `x = 0.01`, too high by `e − 1 = 1.72` at `x = 1`, and by 2202 at `x = 10` (249 nm at this temperature). There Wien's exponential is accurate to `e^{−10} = 4.5 × 10⁻⁵`. The classical and Wien laws cover the two ends of the spectrum, and Planck's law joins them.")
r(para("It is tempting to read the comparison above"),
  "It is tempting to conclude that the classical law is fine near the peak and wrong only in the far tail. It is not. The total Planck energy is proportional to")
r(para("**Example 1.6** (Where the classical energy overshoots)."),
  "**Example 1.6** (Where the classical energy overshoots). The program finds the crossing by root-finding, compares it with the peak of `B_ν` at `x = 2.821439` (Exercise 1.7), and computes the share of Planck's energy below the crossing, checked against an independent series:")
r(para("The classical law has stored the *entire* true energy"),
  "The classical law has stored the *entire* true energy before reaching the peak of the true spectrum, where the true spectrum has accumulated only a third of its energy; by `x = 10` it holds 51 times the true total. Quantization does not correct the classical law at the margins; it removes almost all of its energy.")
r(para("A budget is a good picture."),
  "A budget is a good picture. Equipartition shares the heat of the walls equally among infinitely many shareholders, and so cannot pay anyone. Quantization sets a minimum share `hν` that rises with frequency, and only the modes up to a few times `k_B T/h` get anything. Their number grows like `T³` and each holds about `k_B T`, which is the origin of the `T⁴` law of Section 1.1.3. The same freezing out explains why the heat capacities of solids fall at low temperature.")
r(para("Solve `(eˣ − 1)/x = 1.1`"),
  "Solve `(eˣ − 1)/x = 1.1`: `x = 0.1877` and `ν = xk_B T/h = 10.66 GHz`. Below about 10 GHz radio astronomers may use the Rayleigh–Jeans law; above it, Planck's.")
r(para("Planck's law contains two classical laws"),
  "Planck's law contains two earlier laws, each with a constant that classical physics could not compute, and computes both from `h`, `c` and `k_B`.")
r(para("Spectrometers often measure intensity per unit *wavelength*"),
  "Spectrometers often measure per unit *wavelength*. `B_ν dν` is the power in a frequency band, and the same power per wavelength band is `B_λ |dλ|`. With `ν = c/λ`, `|dν/dλ| = c/λ²`, so")
r(para("The two curves describe the same light but have different shapes"),
  "The two curves describe the same light but have different shapes, because a fixed interval of wavelength is a wide frequency band at short wavelengths and a narrow one at long wavelengths. Likewise, people per kilometre of road and people per minute of driving differ wherever the speed limit changes, though they count the same people.")
r(para("**Example 1.7** (Two densities, one spectrum)."),
  "**Example 1.7** (Two densities, one spectrum). At `T = 5772 K` and `λ = 500 nm` the program compares `planck_radiance_lambda` with `planck_radiance_nu` times `c/λ²`, then integrates both over 400–700 nm and computes the visible share of the total:")
r(para("The densities differ by 21 orders of magnitude"),
  "The densities differ by 21 orders of magnitude in their units, yet the band power is identical. Only 37% of a 5772 K blackbody's output is visible.")
r(para("This transcendental equation has one positive root"),
  "This transcendental equation has one positive root, which the module brackets with Brent's method:")
r(para("This is Wien's displacement law: double the temperature"),
  "This is Wien's displacement law: double the temperature and the peak moves to half the wavelength, which is why a heated poker glows first red, then yellow-white.")
r(para("**Example 1.8** (Wien's root and the displacement law)."),
  "**Example 1.8** (Wien's root and the displacement law). The program checks the root against the Lambert W form and `b` against CODATA, then finds the maximum of `B_λ` numerically at four temperatures:")
r(para("The cosmic background peaks at about a millimetre"),
  "The cosmic background peaks near a millimetre; skin at 9.5 μm, which is why thermal cameras work at 8–14 μm; a filament lamp near 1 μm, so most of its power is heat; and the Sun at 502 nm. This is the coincidence noted in Example 1.2: at the Sun's surface `k_B T = 0.50 eV`, and the peak photon energy `4.965 k_B T = 2.47 eV` is visible. Our eyes evolved to use the light the Sun emits most.")
r(para("The total power radiated per unit area of a black surface"),
  "The power radiated per unit area of a black surface is `M = π∫₀^∞ B_ν dν`; the `π` comes from integrating the radiance over the outward hemisphere with the `cos θ` projection factor. Substitute `ν = x k_B T/h`:")
r(para("All the temperature dependence has come out as `T⁴`"),
  "All the temperature dependence has come out as `T⁴`. To evaluate the pure number, expand `1/(eˣ − 1) = Σ_{n≥1} e^{−nx}` and integrate term by term, using `∫₀^∞ x³ e^{−nx} dx = 3!/n⁴`:")
r(para("The module computes the integral by adaptive quadrature"),
  "The module computes the integral by adaptive quadrature, so that the program can check the analytic result.")
r(para("**Example 1.9** (The Stefan–Boltzmann constant and the Sun)."),
  "**Example 1.9** (The Stefan–Boltzmann constant and the Sun). The program checks `planck_integral` and `stefan_boltzmann_from_planck`, then computes the Sun's luminosity from its nominal radius `R = 6.957 × 10⁸ m`:")
r(para("The quadrature reproduces `π⁴/15`"),
  "The quadrature reproduces `π⁴/15` to twelve digits and `σ` matches CODATA to 10⁻¹¹. Before Planck, `σ` was a measured number; now it is a combination of the exact constants `h`, `c` and `k_B`, and so are `σ` and `b`. The luminosity, 3.828 × 10²⁶ W, is the International Astronomical Union's nominal value: each square metre of the Sun emits 63 MW.")
r(para("Planck himself regarded the steps"),
  "Planck regarded the steps `nhν` as a property of the oscillators in the walls; the radiation, he thought, was still Maxwell's continuous wave. Einstein (1905) proposed that light itself consists of quanta of energy `hν`, emitted and absorbed whole. Section 1.2.1 follows the evidence, the photoelectric effect. Section 1.2.2 computes the energy, number and momentum of photons in practical cases.")
r(para("Light falling on a clean metal surface"),
  "Light falling on a clean metal can knock electrons out of it. Hertz noticed this in 1887, and by 1902 Lenard had measured its main features. They contradict the wave picture on every count.")
r(para("The apparatus is a vacuum tube with two electrodes."),
  "In a vacuum tube, light falls on one electrode, the *cathode*, and freed electrons travel to the *anode*, where they register as a current. A retarding voltage pushes back against them; at the *stopping voltage* `V_s` the current falls to zero, because the fastest electrons just fail to climb the potential hill. Their kinetic energy on leaving the metal is therefore `K_max = eV_s`.")
r(para("A metal holds its conduction electrons in a potential well."),
  "The minimum energy needed to pull an electron out through the surface is the *work function* `φ`, a few eV for common metals. The wave theory predicts that a brighter light, with a stronger field, shakes the electrons harder; that any frequency works if the light is bright enough; and that dim light needs time to deliver enough energy. The measurements:")
r(para("Only the last line agrees with the wave picture"),
  "Only the last line agrees with the wave picture.")
r(para("**Example 1.10** (How long would a wave take"),
  "**Example 1.10** (How long would a wave take to free an electron?). Light of 1 mW/m² (dim room light) falls on sodium, `φ ≈ 2.28 eV`. In the wave picture an electron collects energy from a small area, generously one atom's, about `10⁻¹⁹ m²`:")
r(para("An hour. In the experiment the first electrons appear"),
  "An hour. In the experiment the first electrons appear within nanoseconds, however dim the light. A dim light produces fewer electrons, not slower ones.")
r(para("The electrons that leave with `K_max`"),
  "The electrons that leave with `K_max` are those that needed only `φ` to escape. Every observation follows: a brighter light means more photons, not bigger ones; `V_s` is linear in `ν` with slope `h/e` for every metal; there is no delay, since the energy arrives in one piece; and below the threshold frequency `ν₀ = φ/h` (above `λ_th = hc/φ`) no photon can free an electron, and no number of them helps, because each electron absorbs one at a time.")
for pre in ("- `K_max` depends on `ν` and not on intensity", "- `V_s` is linear in `ν` with slope", "- Below the threshold frequency", "- There is no delay", "- The number of electrons is proportional"):
    r(para(pre) + "\n", "")
r(para("The threshold is the heart of it."),
  "The threshold is the heart of it. A hailstone breaks a window that a shower of raindrops of the same total mass cannot, because the damage is done one impact at a time.")
r(para("turns a wavelength in nanometres into a photon energy"),
  "turns nanometres into electronvolts: a 1240 nm photon has 1 eV, a 620 nm photon 2 eV. The module's functions are direct transcriptions:")
r(para("Because the energy is measured in electronvolts, the stopping voltage"),
  "In these units the stopping voltage in volts is numerically the kinetic energy in eV.")
r(para("Violet light at 400 nm carries 3.10 eV"),
  "Violet light at 400 nm carries 3.10 eV, and a reverse voltage of 0.82 V stops its electrons. Ultraviolet at 250 nm needs 2.68 V. Light at 550 nm carries 2.25 eV, just under the work function, and frees no electrons however bright: the threshold is at 543.8 nm. Most metals have larger work functions and respond only to ultraviolet, which is why photocathodes for visible light use alkali metals.")
r(para("Einstein's equation predicts more than the shape"),
  "Einstein's equation predicts that the slope of `V_s` against `ν` is `h/e` for every metal, with the same `h` that Planck fitted to blackbody spectra. Millikan (1916) tested this for ten years, cutting fresh alkali-metal surfaces in vacuum, and found the predicted lines, with `h` within about half a percent of its modern value. He stayed sceptical of photons, but his data settled the matter.")
r(para("The analysis is a straight-line fit."),
  "Fit `V_s = aν + c`: the slope gives `h = ea` and the intercept gives `φ = −ec`.")
r(para("**Example 1.12** (Millikan's line: h from the stopping voltages)."),
  "**Example 1.12** (Millikan's line: h from the stopping voltages). The program simulates two metals at seven wavelengths from 200 to 500 nm with 5 mV of seeded noise, drops the points below threshold, and fits a line:")
r(para("Both metals give the same slope to within the noise"),
  "Both metals give the same slope within the noise, and `h` agrees with the exact value to 0.1–0.2%, consistent with the standard error. The intercepts recover the work functions to about 10 mV. The second metal has only five points because its threshold is 413 nm. Plotted (the notebook does so), the lines are parallel.")
r("The current (below saturation, at zero retarding voltage) doubles", "The photocurrent doubles")
for old, new in R:
    if old not in s:
        print("MISSING:", old[:80]); sys.exit(1)
    s = s.replace(old, new, 1)
open(p, 'w').write(s)
