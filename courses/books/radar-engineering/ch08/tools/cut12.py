p='/home/oskar/scratch/qc/books/radar-engineering/ch08/ch08.tmpl.md'; s=open(p).read()
R=[]
def r(a,b=''): R.append((a,b))
r("""1 kHz PRF, checks their power and lag-one correlation, and measures `I`
for both cancellers. Each power is the mean of 200,000 exponentially
distributed values, with a relative standard error of
`1/√200000 = 0.22 %`; the ratio of two such means has at most `√2` times
that, and the check allows three of these standard errors:""","""1 kHz PRF and measures `I` for both cancellers. Each power is a mean of
200,000 exponential values, with relative standard error 0.22 %; the
ratio of two such means has at most `√2` times that, and the check allows
three standard errors:""")
r("""When the PRFs are whole multiples of a common unit, 1 kHz here, the
residues share their fractional part in that unit. Subtracting
`f_D = 40.0277 kHz` modulo 7 kHz and modulo 8 kHz removes whole kHz only,
so 0.0277 kHz survives in both. The problem then reduces to integers: find
`x` with `x ≡ 5 (mod 7)` and `x ≡ 0 (mod 8)`.""","""When the PRFs are whole multiples of a unit, 1 kHz here, reducing modulo
a PRF removes whole units only, so the residues share their fractional
part (0.0277 kHz for `f_D = 40.0277 kHz`) and the problem reduces to
integers: `x ≡ 5 (mod 7)` and `x ≡ 0 (mod 8)`.""")
r("""*Scalloping* is the loss of a target whose Doppler falls between two bins.
The nearest filter then sees it off its peak. For the rectangular taper at
half a bin the response is `1/(N sin(π/2N))`, about `2/π`, a loss of
3.92 dB; the Hann mainlobe is flatter and loses only 1.42 dB.""","""*Scalloping* is the loss of a target falling between two bins. At half a
bin the rectangular response is `1/(N sin(π/2N)) ≈ 2/π`, a loss of
3.92 dB; the flatter Hann mainlobe loses 1.42 dB.""")
for a,b in R:
    assert s.count(a)==1, a[:70]
    s=s.replace(a,b)
open(p,'w').write(s)
