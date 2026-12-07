p='/home/oskar/scratch/qc/books/radar-engineering/ch08/ch08.tmpl.md'; s=open(p).read()
R=[]
def r(a,b): R.append((a,b))
C1='01-radar-equation.md'
r("""pulse train and its unambiguous range come from Chapter 1; coherent
integration, which the Doppler filter bank performs, from Chapter 4; and""","""pulse train and its unambiguous range come from
[Chapter 1](01-radar-equation.md#113-unambiguous-range-and-second-time-around-echoes);
coherent integration, which the Doppler filter bank performs, from
[Chapter 4](04-noise-detection.md#441-coherent-integration); and""")
r("""PRF. Chapter 9 picks up where this one stops""","""PRF. [Chapter 9](09-cfar-clutter.md) picks up where this one stops""")
r("""The derivation needs only the echo delay of Chapter 1 and the complex
baseband representation of Chapter 4.""","""The derivation needs only the echo delay and the complex baseband phase
of [§1.1.2](01-radar-equation.md#112-pulses-fast-time-and-slow-time).""")
r("""`e^{+i2πft}` in the positive-frequency bins.""","""`e^{+i2πft}` in the positive-frequency bins. One warning ahead: the FMCW
beat signal of [§12.2.1](12-fmcw-sar.md#1221-the-second-fft) is formed as
`tx·rx*`, the conjugate of this phasor, and its code counts range rate
positive *receding*, so there a closing target sits at negative slow-time
frequency.""")
r("""Picture the received data as a table. Each row is one pulse, sampled once
per *range gate*; time along a row runs at the receiver's sampling rate and
is called *fast time*. Time down a column, from pulse to pulse, runs at the
PRF and is called *slow time*. A coherent processing interval (CPI) of `N`
pulses fills an `N × M` table for `M` gates, called a *data cube* (it
becomes one when stacked over the channels of an array, Chapter 10).""","""[§1.1.2](01-radar-equation.md#112-pulses-fast-time-and-slow-time) stored
the echoes as a matrix: one row per pulse, sampled along *fast time* once
per range gate, and one column per gate, running down *slow time* at the
PRF. A coherent processing interval (CPI) of `N` pulses fills an `N × M`
matrix for `M` gates, called a *data cube* (stacked over the channels of
an array, [Chapter 10](10-phased-arrays.md), it becomes one).""")
r("""the car crosses more than a whole gate, and SAR, in Chapter 12, has to""","""the car crosses more than a whole gate, and SAR
([§12.4.1](12-fmcw-sar.md#1241-range-compression-and-range-migration)) has to""")
r("""Chapter 1 met the PRF as the limit on unambiguous range: an echo must""","""[§1.1.3](01-radar-equation.md#113-unambiguous-range-and-second-time-around-echoes)
met the PRF as the limit on unambiguous range: an echo must""")
r("""high-repetition corner of the trade. (They are FMCW radars, Chapter 12,""","""high-repetition corner of the trade. (They are FMCW radars,
[Chapter 12](12-fmcw-sar.md),""")
r("""time, where `ρ = 1/e`, is `1/(√2 πσ_f)`. The thermal noise of Chapter 4""","""time, where `ρ = 1/e`, is `1/(√2 πσ_f)`. The thermal noise of
[Chapter 4](04-noise-detection.md#411-thermal-noise)""")
r("""(Chapter 5); here the frequency is unknown""","""([§5.1.2](05-matched-filter.md#512-the-cauchyschwarz-bound)); here the frequency is unknown""")
r("""coherent integration of Chapter 4, which assumed the phases already""","""coherent integration of
[§4.4.1](04-noise-detection.md#441-coherent-integration), which assumed the phases already""")
r("""with `Q` the Gaussian tail probability of Chapter 4. A third PRF adds a""","""with `Q(x) = ½ erfc(x/√2)` the Gaussian tail probability. A third PRF adds a""")
r("""The arithmetic is the Chinese remainder theorem, which reconstructs an
integer from its remainders on division by several coprime numbers.""","""The arithmetic is the Chinese remainder theorem, which reconstructs an
integer from its remainders on division by several coprime numbers. It is
the Doppler version of the ladders of apparent ranges that
[§1.1.3](01-radar-equation.md#113-unambiguous-range-and-second-time-around-echoes)
matched across two PRFs.""")
for a,b in R:
    assert s.count(a)==1, a[:70]
    s=s.replace(a,b)
open(p,'w').write(s)
