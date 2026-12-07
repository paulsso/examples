p='/home/oskar/scratch/qc/books/radar-engineering/ch08/ch08.tmpl.md'; s=open(p).read()
R=[]
def r(a,b=''): R.append((a,b))
r("""the rate at which that phase turns. This sub chapter derives the shift
from the echo phase, shows why a pulsed radar measures it from pulse to
pulse rather than within a pulse, and follows the consequence: velocity
is sampled at the PRF, and aliases like any other sampled signal.""","""the rate at which that phase turns. A pulsed radar samples that phase
once per pulse, so velocity is sampled at the PRF and aliases like any
other sampled signal.""")
r("""The derivation needs nothing beyond the delay of an echo, which Chapter 1
used to measure range, and the complex baseband representation used since
Chapter 4.""","""The derivation needs only the echo delay of Chapter 1 and the complex
baseband representation of Chapter 4.""")
r("""surveillance radar and an aircraft at 250 m/s, an X-band radar and a car,
and a 77 GHz automotive sensor watching a car close at 30 m/s and another
recede at 20 m/s. Each value is checked against the hand formula
`2vf₀/c`:""","""surveillance radar and an aircraft at 250 m/s, an X-band radar and a car,
and a 77 GHz automotive sensor and a car at 30 m/s. Each value is checked
against the hand formula `2vf₀/c`:""")
r("""The shifts are tiny next to the carrier: parts in 10⁶ to 10⁷. They grow
with frequency for the same speed, because `λ` shrinks: one metre per
second is worth 66.7 Hz at X band and 513.7 Hz at 77 GHz. That is one
reason automotive radars measure velocity so well, and it is also why the
same PRF that is ample at S band can be far too low at 77 GHz.""","""The shifts are parts in 10⁶ to 10⁷ of the carrier. For the same speed
they grow as `λ` shrinks: one metre per second is worth 66.7 Hz at X band
and 513.7 Hz at 77 GHz. A PRF that is ample at S band can be far too low
at 77 GHz.""")
r("""the path the wave travels by `2vt`, and the phase follows the path. Put
another way, the target first *receives* a Doppler-shifted wave, because it
runs into the wavefronts, and then *re-radiates* it from a moving point,
which shifts it again. A siren on a passing car makes one shift; a radar
echo makes two.""","""the path by `2vt`, and the phase follows the path. Put another way, the
target first *receives* a shifted wave, running into the wavefronts, then
*re-radiates* it from a moving point, shifting it again. A siren makes one
shift; a radar echo makes two.""")
for a,b in R:
    assert s.count(a)==1, a[:70]
    s=s.replace(a,b)
open(p,'w').write(s)
p2='/home/oskar/Projects/examples-wt/books-radar/radar-engineering/book/examples/ch08.py'
c=open(p2).read()
a='''         ("automotive, 77 GHz", 77e9, 30.0),
         ("automotive, receding", 77e9, -20.0)]'''
assert c.count(a)==1
c=c.replace(a,'''         ("automotive, 77 GHz", 77e9, 30.0)]''')
open(p2,'w').write(c)
