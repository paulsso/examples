import re
p='/home/oskar/scratch/qc/books/radar-engineering/ch08/ch08.tmpl.md'; s=open(p).read()
R=[]
def r(a,b=''): R.append((a,b))
m=re.search(r"\*\*Exercise 8\.10\.\*\* Show that the three-pulse.*?</details>\n\n", s, re.S); assert m
r(m.group(0),'')
r("""2 for the two-pulse canceller and 6 for the three-pulse; for `n` pulses it
is the central binomial coefficient `C(2n − 2, n − 1)`. White noise, which
has every Doppler equally, passes with the same gain `Σw²`. So on average
the canceller leaves the signal-to-noise ratio unchanged: it reshapes which
Dopplers are favoured, but does not create SNR.""","""2 for the two-pulse canceller and 6 for the three-pulse (for `n` pulses,
`C(2n − 2, n − 1)`). White noise passes with the same gain, so on average
the canceller reshapes which Dopplers are favoured but creates no SNR.""")
r("""program averages `|H|²` over a fine grid of one period, finds its peak, and
measures the fraction of the Doppler band in which a target is attenuated
by more than 10 dB relative to the average gain. That fraction also has a
closed form: `(4 sin²πx)^{n−1} < 0.1 Σw²` holds for
`|x| < arcsin(√s)/π` with `s = (0.1 Σw²)^{1/(n−1)}/4`, on both sides of each
null.""","""program averages `|H|²` over one period, finds its peak, and measures the
fraction of the band where a target is attenuated more than 10 dB below
the average gain, against the closed form `2 arcsin(√s)/π` with
`s = (0.1 Σw²)^{1/(n−1)}/4`:""")
r("""The deeper canceller has a wider notch. In 14 % of the Doppler band the
two-pulse canceller attenuates a target by more than 10 dB against its
average; the three-pulse does so in 29 % and the four-pulse in 38 %. Each
stage buys clutter rejection (the next section measures how much) and pays
in the fraction of targets it treats badly.""","""The deeper canceller has a wider notch: 14 % of the band for two pulses,
29 % for three and 38 % for four. Each stage buys clutter rejection and
pays in the fraction of targets it treats badly.""")
r("""The car that sits 2 cm/s from a blind speed is suppressed by 41.2 dB by the
two-pulse canceller and by 82.4 dB by the three-pulse, exactly as if it
were clutter. The car at 7.495 m/s, at the peak of the comb, gains 6.02 dB
and 12.04 dB. Two cars, at 7.5 and 30 m/s, thus differ by 94 dB in the
three-pulse canceller's output.""","""The car 2 cm/s from a blind speed is suppressed by 41.2 dB (two pulses)
and 82.4 dB (three), exactly like clutter, while the car at 7.495 m/s, at
the peak of the comb, gains 6.02 and 12.04 dB: a 94 dB difference in the
three-pulse output.""")
r("""For a given carrier the product is fixed: a low PRF buys unambiguous
range, a high PRF unambiguous velocity, never both. *Low-PRF* radars
(most surveillance radars) accept folded velocities, *high-PRF* radars
(airborne radars hunting fast closing targets) accept folded ranges, and
*medium-PRF* radars accept folding in both and resolve it with several
PRFs.""","""A low PRF buys unambiguous range, a high PRF unambiguous velocity, never
both. *Low-PRF* radars (most surveillance radars) accept folded
velocities, *high-PRF* radars accept folded ranges, and *medium-PRF*
radars accept both and resolve them with several PRFs.""")
r("""rate would be unambiguous only to `c/(2·PRF) = 2918 m`. For a car that is
ample, which is one reason automotive radars sit happily in the
high-repetition corner of the trade. (They are FMCW radars,
[Chapter 12](12-fmcw-sar.md),
but the slow-time sampling argument is the same.)""","""rate would be unambiguous only to `c/(2·PRF) = 2918 m`, ample for a car.
(Automotive radars are FMCW, [Chapter 12](12-fmcw-sar.md), but the
slow-time argument is the same.)""")
r("""Moving target indication (MTI) is the oldest Doppler processing, and the
simplest: subtract each echo from the previous one. A stationary scatterer
returns the same phasor every pulse, so the difference is zero; a moving
target's phasor has turned, so the difference is not.""","""Moving target indication (MTI) is the oldest and simplest Doppler
processing: subtract each echo from the previous one. A stationary
scatterer returns the same phasor every pulse; a moving target's phasor
has turned.""")
for a,b in R:
    assert s.count(a)==1, a[:70]
    s=s.replace(a,b)
open(p,'w').write(s)
