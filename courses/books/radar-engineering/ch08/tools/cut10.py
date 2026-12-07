p='/home/oskar/scratch/qc/books/radar-engineering/ch08/ch08.tmpl.md'; s=open(p).read()
R=[]
def r(a,b=''): R.append((a,b))
r("""`σ_f = 2σ_v/λ = 2 × 0.15/0.09993 = 3.002 Hz`, and
`I₂ = 37.50 dB`, 10.45 dB better than at X band. The same motion produces a
Doppler spread proportional to `1/λ`, so at a lower frequency the clutter
spectrum is narrower relative to the PRF, and `I₂ ∝ (PRF/σ_f)²` grows by
`(10/3)²`.""","""`σ_f = 2σ_v/λ = 2 × 0.15/0.09993 = 3.002 Hz`, and `I₂ = 37.50 dB`,
10.46 dB better than at X band. The same motion gives a Doppler spread
proportional to `1/λ`, and `I₂ ∝ (PRF/σ_f)²` grows by `(10/3)²`.""")
r("""CPI of 30 ms. A 300 m/s target moves 9 m in 30 ms. That is more than
half a 15 m gate, so even there the CPI exceeds the 25 ms rule of
Example 8.5, and it is six whole gates of 1.5 m, where 2.5 ms was the
limit. Fine velocity
resolution and fine range resolution cannot both be had for fast targets
without compensating the range walk.""","""CPI of 30 ms. A 300 m/s target moves 9 m in that time: more than half a
15 m gate (the 25 ms rule of Example 8.5) and six gates of 1.5 m. Fine
velocity and fine range resolution conflict for fast targets unless the
range walk is compensated.""")
r("""`lcm(7, 8, 9) = 504 kHz`, or 7554.8 m/s, beyond any aircraft. For 6 and
8 kHz, which share the factor 2, the least common multiple is 24 kHz, not
48: the unambiguous span and the first common blind speed are half what
the product suggests, and the congruences have solutions only for residues
that agree modulo 2. This is why the moduli must be pairwise coprime.""","""`lcm(7, 8, 9) = 504 kHz`, or 7554.8 m/s. For 6 and 8 kHz, which share
the factor 2, the least common multiple is 24 kHz, not 48: the span and
the first common blind speed are half what the product suggests, which is
why the moduli must be pairwise coprime.""")
for a,b in R:
    assert s.count(a)==1, a[:70]
    s=s.replace(a,b)
open(p,'w').write(s)
