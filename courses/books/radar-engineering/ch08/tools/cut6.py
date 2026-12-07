import re
p='/home/oskar/scratch/qc/books/radar-engineering/ch08/ch08.tmpl.md'; s=open(p).read()
R=[]
def r(a,b=''): R.append((a,b))
r("""A radar that measured frequency the way an audio tuner does would listen to
one long echo and count its cycles. A pulsed radar cannot: each echo lasts
a microsecond or so. This section explains why the measurement has to be
spread over many pulses, and what that does to the data the radar
collects.""","""A tuner measures frequency by listening to one long signal. A pulsed
radar cannot: each echo lasts a microsecond or so, and the measurement has
to be spread over many pulses.""")
r("""Picture the received data as a table. Each row is one pulse; along the row,
the samples follow the echo as it arrives from increasing ranges, one
sample per *range gate*. Time along a row runs at the receiver's sampling
rate, megahertz or more, and is called *fast time*. Time down a column, from
one pulse to the next, runs at the PRF and is called *slow time*. A
coherent processing interval (CPI) of `N` pulses fills an `N × M` table for
`M` range gates. Stacked over the channels of an array (Chapter 10) it
becomes a cube, and radar engineers call even the two-dimensional table a
*data cube*.""","""Picture the received data as a table. Each row is one pulse, sampled once
per *range gate*; time along a row runs at the receiver's sampling rate and
is called *fast time*. Time down a column, from pulse to pulse, runs at the
PRF and is called *slow time*. A coherent processing interval (CPI) of `N`
pulses fills an `N × M` table for `M` gates, called a *data cube* (it
becomes one when stacked over the channels of an array, Chapter 10).""")
r("""The slow-time model assumes the target stays in one range gate for the
whole CPI, so that only its phase changes from pulse to pulse, never its
gate. The target does move, by `vN/PRF` over the CPI. If that is small
against the gate size, the assumption holds. If it is not, the echo walks
from one gate into the next, a *range walk* or *range migration*, and
the energy is spread over several gates and lost to the processor that
looks at one column at a time.""","""The slow-time model assumes the target stays in one range gate for the
whole CPI. It moves by `vN/PRF`. If that is not small against the gate,
the echo walks into the next gate, a *range walk* or *range migration*,
and its energy is spread over gates that are processed separately.""")
r("""One pulse observes the echo for `τ = 1 μs`, giving a frequency resolution
of about `1/τ = 10⁶ Hz`. The Doppler shift is 2001 Hz, smaller by a factor
of 500. Within the pulse the phase turns by 0.72°, indistinguishable from
the noise in the phase. Only an observation lasting about `1/f_D`, here
half a millisecond, can see a full cycle, and that means many pulses.""","""The frequency resolution of a 1 μs look is about `1/τ = 10⁶ Hz`, 500
times the 2001 Hz shift; the phase turns by only 0.72° within the pulse,
lost in the phase noise. Seeing a full Doppler cycle takes about `1/f_D`,
half a millisecond, which means many pulses.""")
r("""The slow-time sequence is a complex sinusoid sampled at the PRF. Everything
the sampling theorem says about sampled signals therefore applies to
velocity: frequencies beyond the Nyquist range fold back into it, and some
of them fold onto zero.""","""The slow-time sequence is a complex sinusoid sampled at the PRF, so the
sampling theorem applies to velocity: frequencies beyond the Nyquist range
fold back into it, and some fold onto zero.""")
r("""Up to 74.95 m/s the apparent velocity is the true one. An 80 m/s target
appears at −69.90 m/s: not only wrong in size but receding instead of
approaching. A 120 m/s aircraft appears to recede at 29.90 m/s. At 150 m/s,
two unambiguous intervals, the target seems almost stationary, and at
300 m/s, four intervals, it nearly is again. Nothing in the samples warns
that anything has folded.""","""Up to 74.95 m/s the apparent velocity is the true one. An 80 m/s target
appears at −69.90 m/s, receding instead of approaching; a 120 m/s aircraft
appears to recede at 29.90 m/s; at 150 and 300 m/s the target seems almost
stationary. Nothing in the samples warns that anything has folded.""")
r("""folds to 1.385 Hz, which looks like a scatterer creeping along at 2 cm/s.
To the radar the car is part of the landscape. The five samples at exactly
29.9792 m/s agree to `2×10⁻¹⁵`, the rounding level of double precision.
At 2.8 GHz the blind speeds are 3.6 times farther apart, 53.53 and
107.07 m/s, but those are just the speeds of aircraft on approach; this is
why airport radars vary their PRF from pulse to pulse, a remedy §8.4 makes
precise.""","""folds to 1.385 Hz, a scatterer creeping along at 2 cm/s: to the radar the
car is part of the landscape. The five samples at exactly 29.9792 m/s
agree to `2×10⁻¹⁵`, the rounding level of double precision. At 2.8 GHz the
blind speeds, 53.53 and 107.07 m/s, are just the speeds of aircraft on
approach, which is why airport radars vary their PRF (§8.4).""")
m=re.search(r"\*\*Exercise 8\.9\.\*\* Compute `cλ/8`.*?</details>\n\n", s, re.S); assert m
r(m.group(0),'')
for a,b in R:
    assert s.count(a)==1, a[:70]
    s=s.replace(a,b)
open(p,'w').write(s)
