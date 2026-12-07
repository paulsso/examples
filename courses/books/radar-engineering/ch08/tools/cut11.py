p='/home/oskar/scratch/qc/books/radar-engineering/ch08/ch08.tmpl.md'; s=open(p).read()
R=[]
def r(a,b=''): R.append((a,b))
r("""`doppler_shift` for the radars this book returns to: an airport approach
radar at 2.8 GHz watching an aircraft at 100 m/s, a long-range S-band
surveillance radar and an aircraft at 250 m/s, an X-band radar and a car,
and a 77 GHz automotive sensor and a car at 30 m/s. Each value is checked
against the hand formula `2vf₀/c`:""","""`doppler_shift` for an airport approach radar, an S-band surveillance
radar, an X-band radar and a 77 GHz automotive sensor, each checked
against `2vf₀/c`:""")
r("""compares the two for a car, an aircraft and a satellite in low Earth orbit
seen from the ground at its full orbital speed, and checks the relative
difference against `β/(1 − β)`:""","""compares the two for a car, an aircraft and a satellite at orbital speed,
and checks the relative difference against `β/(1 − β)`:""")
r("""30 m/s car at 10 GHz has `f_D = 2001.38 Hz`. The program counts the Doppler
cycles inside a 1 μs pulse and the matched-filter loss they cause, then the
phase the echo advances between two pulses at a PRF of 20 kHz and of
1 kHz, as `slow_time_samples` produces it:""","""program counts the 30 m/s car's Doppler cycles inside a 1 μs pulse and
their matched-filter loss, then the phase advance between pulses at PRFs
of 20 and 1 kHz, from `slow_time_samples`:""")
r("""motion during a 64-pulse CPI at 10 kHz for 15 m gates (a 10 MHz bandwidth)
and for 0.15 m gates (1 GHz, a high-resolution or SAR bandwidth). It also
recovers the 30 m/s target's range change from its unwrapped slow-time
phase, as a check that the phase really is a ruler marked in half
wavelengths:""","""motion during a 64-pulse CPI at 10 kHz for 15 m gates (10 MHz of
bandwidth) and 0.15 m gates (1 GHz), and recovers the car's range change
from its unwrapped slow-time phase, a ruler marked in half wavelengths:""")
r("""10 kHz the unambiguous interval is ±74.95 m/s. The program folds six
speeds with `fold_doppler` and checks each against the pulse-to-pulse
phase step of `slow_time_samples`, an independent route to the same
apparent frequency:""","""10 kHz the program folds six speeds with `fold_doppler` and checks each
against the phase step of `slow_time_samples`:""")
r("""program checks the weights against repeated convolution of `[1, −1]`, then
applies the two- and three-pulse cancellers to the 30 m/s car of
Example 8.7, which sits next to the second blind speed of a 1 kHz radar. It
computes the response both from `mti_response` and directly from three
slow-time samples, and finally evaluates a car at half the first blind
speed, whose Doppler folds to `−PRF/2`:""","""program checks the weights against repeated convolution of `[1, −1]`,
applies both cancellers to the 30 m/s car of Example 8.7, from
`mti_response` and directly from three samples, and evaluates a car at
half the first blind speed, whose Doppler folds to `−PRF/2`:""")
r("""`σ_f = 10 Hz` and a 1 kHz PRF the program works through the steps above:
the correlations, the two quadratic forms against their leading terms, and
the improvement factor from `mti_improvement_factor`, from the hand
quadratic form and from the small-`σ_f` formula:""","""`σ_f = 10 Hz` and a 1 kHz PRF the program works through the steps above
and compares `mti_improvement_factor` with the hand quadratic form and the
small-`σ_f` formula:""")
r("""and 10 GHz the program prints the bin width and CPI, then finds each
window's half-power (3 dB) mainlobe width and first null from the closed
forms, comparing the widths with Harris's (1978) tabulated 0.89 and
1.44 bins:""","""and 10 GHz the program finds each window's 3 dB mainlobe width and first
null from the closed forms, against Harris's (1978) 0.89 and 1.44 bins:""")
for a,b in R:
    assert s.count(a)==1, a[:70]
    s=s.replace(a,b)
open(p,'w').write(s)
