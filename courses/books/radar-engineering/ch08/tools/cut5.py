p='/home/oskar/scratch/qc/books/radar-engineering/ch08/ch08.tmpl.md'; s=open(p).read()
R=[]
def r(a,b=''): R.append((a,b))
r("""target's phasor has turned, so the difference is not. This sub chapter
treats the canceller as a digital filter in slow time, finds its response,
and measures how much clutter it removes when the clutter itself moves a
little, as real clutter does.""","""target's phasor has turned, so the difference is not.""")
r("""Early MTI radars stored one pulse's video in an acoustic delay line, a
quartz or mercury column whose delay matched the pulse interval, and
subtracted it from the next. The digital version is a two-tap FIR filter
applied down each column of the data cube.""","""Early MTI radars stored one pulse in an acoustic delay line matched to the
pulse interval and subtracted it from the next. The digital version is a
short FIR filter applied down each column of the data cube.""")
r("""The notch is narrow at its very bottom but not at all sharp: at 1 % of the
PRF the response is still 24 dB down, at 10 % it is 4.2 dB down, and only
at a quarter of the PRF does it reach the 3 dB of gain that it has on
average. A target whose Doppler folds near a multiple of the PRF loses
signal along with the clutter.""","""The notch is not sharp: at 1 % of the PRF the response is 24 dB down, at
10 % still 4.2 dB down, and only at a quarter of the PRF does it reach its
average gain of 3 dB. A target folding near a multiple of the PRF loses
signal along with the clutter.""")
r("""three-pulse canceller's output. Of all the places where intuition about
radar fails, this is one of the plainest: a fast target is not guaranteed
to show up as fast, or at all.""","""three-pulse canceller's output. A fast target is not guaranteed to show
up as fast, or at all.""")
r("""A canceller cannot be judged by its notch alone; what it does to targets
matters too, and targets can have any Doppler. If the target's Doppler is
equally likely anywhere in a PRF interval, the canceller's average power
gain is the mean of `|H|²` over one period.""","""A canceller must also be judged by what it does to targets, which can have
any Doppler. If the target's Doppler is equally likely anywhere in a PRF
interval, the average power gain is the mean of `|H|²` over one period.""")
r("""in the fraction of targets it treats badly. This is the canceller's
version of a trade that runs through the whole book: a filter that rejects
more of something unwanted also rejects more of what lies near it.""","""in the fraction of targets it treats badly.""")
r("""If clutter were perfectly still, any canceller would remove it completely.
Real clutter moves a little. Trees sway in the wind, waves rise and fall,
and rain drifts. The radar's own antenna sweeps past each scatterer,
modulating its echo, and the transmitter's phase jitters from pulse to
pulse. All of these spread the clutter's spectrum around zero Doppler. The
canceller's notch catches the centre of the spread; how much of the skirts
escapes decides how good the MTI is.""","""Perfectly still clutter would be removed completely. Real clutter moves a
little: trees sway, waves rise and fall, the scanning antenna modulates
each echo, and the transmitter's phase jitters. All of these spread the
clutter spectrum around zero Doppler, and how much of its skirts escapes
the notch decides how good the MTI is.""")
r("""A spread of 10 Hz at 10 GHz is a velocity spread of 15 cm/s, a modest
figure, of the order produced by trees in a breeze. At a 1 ms pulse interval the clutter is
still correlated to 0.998; it takes 22.5 ms, more than twenty pulses, to
decorrelate to `1/e`. The canceller subtracts two samples that are almost,
but not quite, the same.""","""A spread of 10 Hz at 10 GHz is 15 cm/s, a modest figure. At a 1 ms pulse
interval the clutter is still correlated to 0.998, and it takes 22.5 ms to
decorrelate to `1/e`: the canceller subtracts two samples that are almost,
but not quite, the same.""")
r("""the signal-to-clutter ratio at the output divided by that at the input,
averaged over all target Dopplers. The averaging is what makes it a
property of the canceller rather than of one target. For weights `w`, the""","""the signal-to-clutter ratio at the output divided by that at the input,
averaged over all target Dopplers, which makes it a property of the
canceller rather than of one target. For weights `w`, the""")
r("""The two-pulse canceller improves the signal-to-clutter ratio by 27.05 dB
and the three-pulse by 51.10 dB. The small-`σ_f` formulas are within
0.02 dB, because `a ≈ 0.002` is small indeed. Notice how small the
three-pulse quadratic form is: `4.66×10⁻⁵`, the remainder of `6 − 8ρ₁ + 2ρ₂`
whose terms are each of order one. The subtraction throws away almost five
significant digits, which double precision can afford here. Exercise 8.15
shows where it cannot.""","""The two-pulse canceller improves the signal-to-clutter ratio by 27.05 dB
and the three-pulse by 51.10 dB; the small-`σ_f` formulas are within
0.02 dB. The three-pulse quadratic form, `4.66×10⁻⁵`, is the remainder of
terms of order one: the subtraction loses almost five significant digits,
which double precision can afford here. Exercise 8.15 shows where it
cannot.""")
r("""The improvement factor is an average, and it can be measured as one. Draw
many clutter vectors with the right correlation, push them through the
canceller, and compare powers. To draw complex Gaussian vectors with""","""The improvement factor can also be measured: draw clutter vectors with the
right correlation, cancel them, and compare powers. To draw complex
Gaussian vectors with""")
r("""The more familiar Cholesky factor would do the same job in exact
arithmetic. But a matrix of correlations all within 1 % of 1 is nearly
singular. Its smallest eigenvalues are tiny and can come out slightly
negative after rounding, and Cholesky then fails. The eigen-decomposition
clips them to zero and carries on. The computational-physics book, §2.2.1,
treats the condition number that measures this near-singularity.""","""A Cholesky factor would do the same in exact arithmetic, but a matrix of
correlations all close to 1 is nearly singular: for narrow clutter or many
pulses its smallest eigenvalues can round to slightly negative values, and
Cholesky fails, while the eigen-decomposition clips them to zero. The
computational-physics book, §2.2.1, treats the condition number behind
this.""")
r("""The better canceller is more sensitive to the clutter width, because its
advantage came from the very smallness of `σ_f/PRF` that a wider spectrum
erodes. Skolnik (2001) gives the same scaling and discusses the clutter
sources and equipment instabilities that set `σ_f` in practice.""","""The better canceller is more sensitive to the clutter width, because its
advantage came from the smallness of `σ_f/PRF` (Skolnik 2001).""")
for a,b in R:
    assert s.count(a)==1, a[:70]
    s=s.replace(a,b)
open(p,'w').write(s)
