p='/home/oskar/scratch/qc/books/radar-engineering/ch08/ch08.tmpl.md'; s=open(p).read()
R=[]
def r(a,b=''): R.append((a,b))
r("""to change the PRF. Each PRF folds a given Doppler differently, and the
pattern of apparent values across several PRFs pins down the true one,
much as two clocks with different periods can count far longer together
than either alone. The same change of PRF also moves the blind speeds,
so that a target blind at one PRF is seen at another.

### 8.4.1 Residues and the Chinese Remainder Theorem

The arithmetic is an old piece of number theory, the Chinese remainder
theorem, which reconstructs an integer from its remainders on division by
several coprime numbers.""","""to change the PRF. Each PRF folds a given Doppler differently, and the
pattern across several PRFs pins down the true value, much as two clocks
with different periods count far longer together than either alone. The
change of PRF also moves the blind speeds.

### 8.4.1 Residues and the Chinese Remainder Theorem

The arithmetic is the Chinese remainder theorem, which reconstructs an
integer from its remainders on division by several coprime numbers.""")
r("""Neither PRF alone could see beyond 120 m/s. Together they recover
40.0277 kHz, the full 600.00 m/s, from residues of 5.0277 and 0.0277 kHz.
""","""Neither PRF alone could see beyond 120 m/s; together they recover the
full 600.00 m/s.
""")
r("""value exactly once. So the pair of residues determines `x` uniquely in
that range. There are `m₁m₂` values of `x` and `m₁m₂` possible pairs, and
no two values share a pair, because their difference would be divisible
by both `m₁` and `m₂`, hence by `m₁m₂`.""","""value exactly once, so the residues determine `x` uniquely in that range:
two values sharing a pair would differ by a multiple of both `m₁` and
`m₂`, hence of `m₁m₂`.""")
r("""none below 839.4 m/s. Between the nulls at zero and 56 kHz the better of
the two cancellers never falls below −7.62 dB, or `2 sin(π/15)`. The worst
case comes at 7.466 kHz, where the target is equally close, in the
proportion of the two PRFs, to a null of each comb (`7 + 7/15` kHz). An
airport radar that alternates PRFs from pulse to pulse is filling in its
blind speeds this way, at the price of a canceller that has to cope with
an uneven pulse spacing.""","""none below 839.4 m/s. Between the nulls at zero and 56 kHz the better of
the two cancellers never falls below −7.62 dB, or `2 sin(π/15)`, reached
at `7 + 7/15` kHz, where the two combs' responses are equal. An airport
radar that alternates PRFs is filling in its blind speeds this way.""")
r("""The Chinese remainder theorem is exact arithmetic on exact residues.
Measured residues are not exact: each comes from the peak of a Doppler
filter bank, with noise and a bin width. This section shows how badly the
exact method fails on a small error and what practical radars do instead.""","""The Chinese remainder theorem is exact arithmetic on exact residues.
Measured residues come from the peak of a Doppler filter bank, with noise
and a bin width.""")
r("""33. A unit error at one PRF has not moved the answer by one unit; it has
moved it by 7 kHz, more than 100 m/s. The reason is visible in the
construction. Changing `r₂` by 1 changes `x` by `m₁ · (m₁⁻¹ mod m₂)`
modulo `m₁m₂`, here `7 × 7 = 49 ≡ −7 (mod 56)`. The theorem maps nearby
residues to distant answers, so it has no tolerance for error at all.""","""33. A unit error has moved the answer by 7 kHz, more than 100 m/s:
changing `r₂` by 1 changes `x` by `m₁ · (m₁⁻¹ mod m₂)` modulo `m₁m₂`,
here `7 × 7 = 49 ≡ −7 (mod 56)`. The theorem maps nearby residues to
distant answers and has no tolerance for error.""")
r("""Every single-unit error moves the answer by 7 or 8 kHz: 105 or 120 m/s.
The unfolded velocity is not slightly wrong but completely wrong, and
nothing in the arithmetic flags it. Robert Burns' lines about the best
laid schemes apply: the scheme that works perfectly on paper turns a
fraction of a bin of noise into a gross error.""","""Every single-unit error moves the answer by 7 or 8 kHz, 105 or 120 m/s.
The unfolded velocity is not slightly wrong but completely wrong, and
nothing in the arithmetic flags it.""")
r("""an 8 kHz PRF is close to 0, not far from it. With two PRFs, how often does
the search pick the wrong candidate? Let the residues carry independent
Gaussian errors `e₁` and `e₂` of standard deviation `σ`. The candidates
are 7 kHz apart, and 7 ≡ −1 (mod 8), so at the 8 kHz PRF their folds sit
1 kHz apart around the circle. The true candidate's fold misses the
measured residue by `e₁ − e₂`, and the others miss by `e₁ − e₂` plus a
whole number of kHz. The search goes wrong exactly when `|e₁ − e₂|`
exceeds 500 Hz. Since `e₁ − e₂` is Gaussian with standard deviation
`√2 σ`,""","""an 8 kHz PRF is close to 0. How often does a two-PRF search go wrong?
With independent Gaussian residue errors `e₁`, `e₂` of standard deviation
`σ`, the candidates' folds at 8 kHz sit 1 kHz apart (because
`7 ≡ −1 mod 8`), the true one misses by `e₁ − e₂`, and the search fails
when `|e₁ − e₂| > 500 Hz` (Exercise 8.27). Since `e₁ − e₂` has standard
deviation `√2 σ`,""")
r("""and 2 %. This is why practical radars use three or more PRFs and search
for the best-fitting unfolding rather than solving the congruences
directly. Airborne medium-PRF radars commonly cycle through several PRFs
per look and accept a target only where enough of them agree, so that a
target blind or eclipsed at one PRF is still found at the others. The
residues must also come from the same target. With several targets in
one gate, each PRF's residues must first be matched to each other, a
problem that grows quickly with the number of targets.""","""and 2 %. This is why practical radars use three or more PRFs and search
for the best-fitting unfolding rather than solving the congruences.
Airborne medium-PRF radars cycle through several PRFs per look and accept
a target where enough of them agree. With several targets in one gate,
the residues must also first be matched target by target, a problem that
grows quickly with the number of targets.""")
r("""`(e₁ − e₂) + 7(n − n*) kHz ≡ (e₁ − e₂) − (n − n*) kHz`""","""`(e₁ − e₂) + 7(n − n*) kHz ≡ (e₁ − e₂) − (n − n*) kHz`""")
for a,b in R:
    assert s.count(a)==1, a[:70]
    s=s.replace(a,b)
open(p,'w').write(s)
