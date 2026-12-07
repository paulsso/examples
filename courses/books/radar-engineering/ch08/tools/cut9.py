p='/home/oskar/scratch/qc/books/radar-engineering/ch08/ch08.tmpl.md'; s=open(p).read()
R=[]
def r(a,b=''): R.append((a,b))
r("""which has no cancellation and returns 171.08 dB. In practice the point is
academic, since equipment instability limits real cancellers far below
100 dB, but the lesson about subtracting nearly equal numbers is not.""","""which has no cancellation and returns 171.08 dB. Real cancellers are
limited far below this by equipment instability, but the lesson stands.""")
r("""`(e₁ − e₂) + 7(n − n*) kHz ≡ (e₁ − e₂) − (n − n*) kHz` modulo 8 kHz,
because `7 ≡ −1`. As `n` runs over its eight values the offsets
`−(n − n*)` cover every whole kHz modulo 8 once, so the search picks the
candidate whose offset is closest to `−(e₁ − e₂)`, and that is `n*` exactly
when `|e₁ − e₂| < 500 Hz`. The difference of two independent
`N(0, σ²)` errors is `N(0, 2σ²)`, so""","""`(e₁ − e₂) − (n − n*) kHz` modulo 8 kHz, because `7 ≡ −1`. The offsets
`n − n*` cover every whole kHz once, so the search picks `n*` exactly when
`|e₁ − e₂| < 500 Hz`. The difference of two independent `N(0, σ²)` errors
is `N(0, 2σ²)`, so""")
r("""A range–Doppler map looks like a photograph of the scene in range and
velocity. It is, with one large caveat: the velocity axis is folded. Every
echo appears at its apparent Doppler, inside `[−PRF/2, PRF/2)`, and the
map carries no mark that says which echoes were folded.""","""A range–Doppler map looks like a photograph of the scene in range and
velocity, with one caveat: the velocity axis is folded, and nothing marks
which echoes were.""")
r("""Now let the strong echo be ground clutter, present in every range gate at
nearly zero Doppler. On the map it forms a bright horizontal *ridge* along
zero velocity. Its sidelobes form a fainter skirt that spreads up and down
in Doppler, into the bins where moving targets live. How bright the skirt
is in a given bin follows from the clutter covariance, with no simulation:
the expected power in bin `k` is""","""Ground clutter, present in every gate at nearly zero Doppler, forms a
bright *ridge* along zero velocity on the map, with a skirt of sidelobes
spreading into the bins where moving targets live. The skirt's expected
power in bin `k` follows from the clutter covariance:""")
r("""program builds 128 gates of clutter at 40 dB above the noise per pulse
(power 100 against 0.01), with a Gaussian spectrum of `σ_f = 20 Hz` at
zero Doppler, adds the noise, and forms the map with and without the Hann
taper. It compares the average power in bin +13, where the +30 m/s target
of the next section appears, with the closed form, both in dB relative to
the noise in one bin:""","""program builds 128 gates of clutter 40 dB above the noise per pulse, with
`σ_f = 20 Hz`, adds noise, forms the map with and without the Hann taper,
and compares the mean power in bin +13 (where the +30 m/s car of
Example 8.20 appears) with the closed form, in dB relative to the noise in
one bin:""")
for a,b in R:
    assert s.count(a)==1, a[:70]
    s=s.replace(a,b)
open(p,'w').write(s)
