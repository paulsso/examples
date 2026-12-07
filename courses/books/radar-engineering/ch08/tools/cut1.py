p='/home/oskar/scratch/qc/books/radar-engineering/ch08/ch08.tmpl.md'; s=open(p).read()
R=[]
def r(a,b=''): R.append((a,b))
# A opening
r("""carrier of ten billion cycles per second. Measuring such a small shift is
the job of this chapter, and it turns out to be the most powerful tool a
radar has for separating what moves from what stands still.""","""carrier of ten billion cycles per second. Measuring that small shift is
the radar's most powerful tool for separating what moves from what stands
still.""")
r("""Every number below is printed and checked by the chapter's program,
`book/examples/ch08.py`, which uses the course module `radar.py`. The
notebook `notebooks/ch08-doppler-processing.ipynb` draws the figures that
this text describes in words: the slow-time samples, the canceller
responses over a clutter spectrum, and the range–Doppler maps with and
without a taper.""","""Every number below is printed and checked by the chapter's program,
`book/examples/ch08.py`, which uses the course module `radar.py`; the
notebook `notebooks/ch08-doppler-processing.ipynb` draws the figures this
text describes in words.""")
# B drop exercise 8.3
import re
m=re.search(r"\*\*Exercise 8\.3\.\*\* Derive the exact two-way Doppler.*?</details>\n\n", s, re.S); assert m
r(m.group(0),'')
# C factor of two
r("""Special relativity gives the same product: each leg carries the factor
`√((1 + β)/(1 − β))`, and two legs multiply to the classical answer. The
first-order formula `2v/λ` is thus wrong only by the factor `1/(1 − β)`.
It enters because the wave keeps meeting a target that has moved closer
during the flight, which the simple phase picture, with the target frozen
for each echo, leaves out.""","""Special relativity gives the same product: each leg carries the factor
`√((1 + β)/(1 − β))`. The first-order formula `2v/λ` is thus off only by
the factor `1/(1 − β)`, which the phase picture misses because it freezes
the target while each echo is in flight.""")
r("""Even at 7.5 km/s the first-order formula is good to 2.5 parts in 10⁵, a
12.5 Hz error on half a megahertz. For every radar in this book `2v/λ` is
exact for practical purposes. The correction matters only where Doppler is
measured to a few hertz on fast targets, as in orbit determination.""","""Even at 7.5 km/s the first-order formula is good to 2.5 parts in 10⁵, a
12.5 Hz error on half a megahertz. For every radar in this book `2v/λ` is
exact for practical purposes.""")
# D drop exercise 8.6
m=re.search(r"\*\*Exercise 8\.6\.\*\* In Example 8\.4 the phase.*?</details>\n\n", s, re.S); assert m
r(m.group(0),'')
# E within one pulse
r("""Frequency resolution is the inverse of observation time. A signal observed
for `τ` seconds has a spectrum about `1/τ` wide, so two frequencies closer
than `1/τ` cannot be told apart, and a frequency offset much smaller than
`1/τ` hardly changes the signal at all. For a 1 μs pulse, `1/τ = 1 MHz`. A
Doppler shift of 2 kHz is five hundred times too small to see within one
pulse.""","""Frequency resolution is the inverse of observation time: a signal
observed for `τ` seconds cannot reveal a frequency offset much smaller than
`1/τ`. For a 1 μs pulse, `1/τ = 1 MHz`, and a Doppler shift of 2 kHz is
five hundred times too small to see within one pulse.""")
r("""Within the pulse the echo turns by 0.72°, and the matched filter does not
notice. Between pulses at 20 kHz it turns by 36°, an easily measured
angle. At 1 kHz it turns by 720.5°, two full turns and half a degree, and
the radar sees only the half degree. That last line is the subject of
§8.1.3; for now note that the phase *between* pulses is where the Doppler
information lives.""","""Within the pulse the echo turns by 0.72°, and the matched filter does not
notice. Between pulses at 20 kHz it turns by 36°, an easily measured
angle. At 1 kHz it turns by 720.5°, and the radar sees only the last half
degree, the subject of §8.1.3.""")
# slow-time sequence
r("""The first phase, 65.146°, is `−4πR₀/λ` wrapped into `(−180°, 180°]`. It
encodes the range modulo 1.5 cm and is of no use by itself. Every step is
the same 36.0249°, and the estimate returns `2v/λ` to all printed digits.
The product `x_{m+1} x_m*` removes the unknown starting phase, keeping only
the advance; summing before taking the angle averages many steps, which
matters once noise is added. This *pulse-pair* estimator is the standard
velocity measurement of weather radars.""","""The first phase, 65.146°, is `−4πR₀/λ` wrapped into `(−180°, 180°]`: the
range modulo 1.5 cm, of no use by itself. Every step is the same 36.0249°
(a range change of `v/PRF = 1.5 mm`), and the estimate returns `2v/λ` to
all printed digits. The product `x_{m+1} x_m*` removes the unknown
starting phase; summing before taking the angle averages the steps, which
matters once noise is added. This *pulse-pair* estimator is the standard
velocity measurement of weather radars.""")
# F range walk
r("""A car crosses 1.3 % of a 15 m gate, and the slow-time model is excellent.
A 600 m/s missile crosses a quarter of a gate: tolerable, with a little
loss. With 15 cm gates the same car crosses more than a whole gate, and the
simple processor of this chapter no longer applies; SAR, in Chapter 12,
has to correct the migration explicitly. The phase ruler also works: the
range shrank by 189.0 mm over 63 pulse intervals, exactly `vT` for
`T = 63/PRF`. A rule of thumb for the CPI follows: keep it below the time
the fastest target needs to cross half a gate, 25 ms for 300 m/s and
15 m gates.""","""A car crosses 1.3 % of a 15 m gate, and the slow-time model is excellent.
A 600 m/s missile crosses a quarter of a gate: tolerable. With 15 cm gates
the car crosses more than a whole gate, and SAR, in Chapter 12, has to
correct the migration explicitly. The phase ruler gives the car's 189.0 mm
over 63 pulse intervals exactly. A rule of thumb follows: keep the CPI
below the time the fastest target needs to cross half a gate, 25 ms for
300 m/s and 15 m gates.""")
# G range-velocity
r("""For a given carrier the product is fixed. A radar can buy unambiguous range
with a low PRF or unambiguous velocity with a high PRF, never both. The
usual names follow from the choice: *low-PRF* radars measure range
unambiguously and accept folded velocities (most surveillance radars),
*high-PRF* radars measure velocity unambiguously and accept folded ranges
(airborne fighters looking for fast closing targets), and *medium-PRF*
radars accept folding in both and resolve it with several PRFs.""","""For a given carrier the product is fixed: a low PRF buys unambiguous
range, a high PRF unambiguous velocity, never both. *Low-PRF* radars
(most surveillance radars) accept folded velocities, *high-PRF* radars
(airborne radars hunting fast closing targets) accept folded ranges, and
*medium-PRF* radars accept folding in both and resolve it with several
PRFs.""")
r("""At X band the product is 1.12×10⁶ m²/s: 150 km goes with ±7.5 m/s, and
±750 m/s with 1.5 km. The S-band radar, wanting 200 km of unambiguous
range, has an unambiguous velocity of only ±18.74 m/s, less than a light
aircraft's speed. Every surveillance radar therefore lives with folded
Doppler, and must design its clutter rejection around the blind speeds
rather than hope to avoid them.""","""At X band the product is 1.12×10⁶ m²/s: 150 km goes with ±7.5 m/s, and
±750 m/s with 1.5 km. The S-band radar, wanting 200 km of unambiguous
range, has an unambiguous velocity of only ±18.74 m/s. Surveillance radars
therefore live with folded Doppler and must design around the blind
speeds.""")
# H canceller analogy, drop exercise 8.11
r("""and 2 here. The audio comb colours a sound; the radar comb cuts a notch
where the clutter lives. A related picture is a pair of scales: the
canceller weighs each echo against the one before, and a stationary
object, the same weight in both pans, reads zero.""","""and 2 here. The audio comb colours a sound; the radar comb cuts a notch
where the clutter lives.""")
m=re.search(r"\*\*Exercise 8\.11\.\*\* The python-audio course's feed-forward.*?</details>\n\n", s, re.S); assert m
r(m.group(0),'')
# I drop exercise 8.17
m=re.search(r"\*\*Exercise 8\.17\.\*\* The improvement factor averages.*?</details>\n\n", s, re.S); assert m
r(m.group(0),'')
# J monte carlo
r("""The Monte Carlo agrees with the exact quadratic form to 0.01 dB, well
within its 0.041 dB tolerance. The simulation knows nothing about the
derivation; it subtracts samples and averages powers. Its agreement shows
that the quadratic form `wᵀRw` really is the clutter power after the
canceller.""","""The Monte Carlo, which knows nothing of the derivation, agrees with the
exact quadratic form to 0.01 dB, well within its 0.041 dB tolerance.""")
for a,b in R:
    assert s.count(a)==1, a[:70]
    s=s.replace(a,b)
open(p,'w').write(s)
