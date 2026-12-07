p='/home/oskar/scratch/qc/books/radar-engineering/ch08/ch08.tmpl.md'; s=open(p).read()
R=[]
def r(a,b=''): R.append((a,b))
r("""along slow time. The result is a *range–Doppler map*, an image whose axes
are range and radial velocity, and it is the standard display of modern
radars from airborne fire control to automotive sensors. This sub chapter
builds the map, measures its gain and resolution, shows why it needs a
taper, and learns to read it, aliases included.""","""along slow time. The result is a *range–Doppler map*, an image whose axes
are range and radial velocity, the standard display of modern radars from
airborne fire control to automotive sensors.""")
r("""rectangular taper (`w_m = 1`), is an SNR gain of exactly `N`. This is the
coherent integration of Chapter 4 done for `N` Doppler hypotheses at once;
Chapter 4 assumed the phases were already aligned, and the FFT aligns them
for every possible Doppler in `N log₂ N` operations. The analogy is a choir
of `N` voices singing the same note: if they keep in step, their sound adds
up `N²`-fold in power, while their random breaths and rustles add only
`N`-fold.""","""rectangular taper (`w_m = 1`), is an SNR gain of exactly `N`. This is the
coherent integration of Chapter 4, which assumed the phases already
aligned; the FFT aligns them for all `N` Doppler hypotheses at once. Think
of a choir of `N` voices: in step, their song adds up `N²`-fold in power,
while their random rustles add only `N`-fold.""")
r("""Without a taper the peak power is `N² = 4096`, the noise per bin is
`Nσ² = 0.64`, and the SNR rises from 20 dB to 38.06 dB: the full
`10 log₁₀ 64 = 18.06 dB`. The measured 38.07 dB differs by the Monte Carlo
error of the noise estimate. With the Hann taper the peak drops to
`(N/2)² = 1024`, the noise to `(3N/8)σ² = 0.24`, and the SNR is 36.30 dB,
1.76 dB lower.""","""Without a taper the peak power is `N² = 4096`, the noise per bin
`Nσ² = 0.64`, and the SNR rises from 20 dB to 38.06 dB, the full 18.06 dB
(the measured 38.07 dB carries the Monte Carlo error of the noise
estimate). With the Hann taper the peak is `(N/2)² = 1024`, the noise
`(3N/8)σ² = 0.24`, and the SNR 36.30 dB, 1.76 dB lower.""")
r("""§8.1.2. Converted to velocity, the bin is `λ·PRF/(2N)` wide. A finer
velocity resolution needs a longer look, and Exercise 8.5 showed that the
look is limited by range walk; target acceleration and the radar's scan
limit it too.""","""§8.1.2. Converted to velocity, the bin is `λ·PRF/(2N)` wide. A finer
velocity resolution needs a longer look, which range walk (Exercise 8.5),
target acceleration and the antenna's scan all limit.""")
r("""Each bin is 156.25 Hz, or 2.342 m/s, after a 6.4 ms look. The rectangular
filter's 3 dB width is 0.886 bins, 2.08 m/s; the Hann filter's is 1.44
bins, 3.37 m/s. A taper that lowers sidelobes always widens the mainlobe,
because it de-emphasizes the first and last pulses and so shortens the
effective look. Chapter 6 met the same trade between sidelobes and
mainlobe in range, for the compressed pulse; here it reappears in Doppler.""","""Each bin is 156.25 Hz, or 2.342 m/s, after a 6.4 ms look. The rectangular
filter's 3 dB width is 0.886 bins, 2.08 m/s; the Hann filter's is 1.44
bins, 3.37 m/s. A taper widens the mainlobe because it de-emphasizes the
first and last pulses, shortening the effective look: the trade between
sidelobes and mainlobe that Chapter 6 met in range, now in Doppler.""")
r("""A Doppler filter does not respond only at its own frequency. Every filter
of the bank has sidelobes, and through them a strong echo at one Doppler
leaks into every other bin. When the strong echo is clutter 40 or 60 dB
above the noise, that leakage can bury the targets the map was built to
reveal.""","""Every filter of the bank has sidelobes, and through them a strong echo at
one Doppler leaks into every other bin. When the strong echo is clutter
40 or 60 dB above the noise, the leakage can bury the targets.""")
r("""are at −75.8 dB by 12.5 bins. Seen the other way round, the Hann taper
buys 44 dB of protection twelve bins from a strong echo for 1.76 dB of SNR
and a mainlobe 1.6 times wider. Harris (1978) tabulates these properties
for dozens of windows.""","""are at −75.8 dB by 12.5 bins. The Hann taper buys 44 dB of protection
twelve bins from a strong echo for 1.76 dB of SNR and a mainlobe 1.6 times
wider.""")
r("""Without a taper, clutter leaks into the +30 m/s bin at 17.8 dB above the
noise. A target there would have to beat the clutter skirt, not the noise,
and would lose about 18 dB of sensitivity. With the Hann taper the leakage
is 29 dB *below* the noise, and the bin is noise-limited again: the
measured 0.1 dB above the noise level is the Monte Carlo scatter. At zero
Doppler the clutter itself stands 57.5 dB (rectangular) and 55.9 dB
(Hann) above the noise in a bin: its 40 dB per pulse plus the coherent
gain, less a little for its spread over neighbouring bins. This is what the course
notebook shows as two maps side by side. Without the taper the clutter
ridge smears across the whole map; with it, the ridge stays a narrow
line.""","""Without a taper, clutter leaks into the +30 m/s bin at 17.8 dB above the
noise: a target there must beat the clutter skirt, not the noise, and
loses about 18 dB of sensitivity. With the Hann taper the leakage is 29 dB
*below* the noise, and the measured 0.1 dB is Monte Carlo scatter. At zero
Doppler the clutter stands 57.5 dB (rectangular) and 55.9 dB (Hann) above
the noise in a bin, its 40 dB per pulse plus the coherent gain. The course
notebook shows the two maps side by side: without the taper the ridge
smears across the whole map; with it, the ridge stays a narrow line.""")
r("""Each peak is within half a 2.34 m/s bin of the folded velocity. The car
appears at +30.45 m/s, the bin centre nearest to 30.00 m/s, with an SNR of
36.0 dB: the ideal 36.30 dB less a small scalloping loss and the noise of
this particular realization. The −50 m/s target is 6 dB weaker, as its
half amplitude requires. The aircraft at 120 m/s appears at −30.45 m/s, in
the mirror bin of the genuine +30 m/s car. Its speed and its direction
are both wrong, and nothing on the map distinguishes it from a vehicle
driving away at 30 m/s.""","""Each peak is within half a 2.34 m/s bin of the folded velocity. The car
appears at +30.45 m/s, the nearest bin centre, with an SNR of 36.0 dB: the
ideal 36.30 dB less a small scalloping loss and this realization's noise.
The −50 m/s target is about 6 dB weaker, as its half amplitude requires.
The aircraft at 120 m/s appears at −30.45 m/s, the mirror bin of the
genuine +30 m/s car. Its speed and its direction are both wrong, and
nothing on the map distinguishes it from a vehicle driving away.""")
r("""exactly that matched filter bank, and the spikes in Doppler are the
folding of §8.1.3 seen from the waveform's side. A target at `f_D + n·PRF`
excites the same filter as one at `f_D`, because the pulse train itself
cannot tell them apart. The spike width `1/(N T_r) = PRF/N` is the
Doppler bin. The only thing that weights the distant spikes differently
is the single pulse's own Doppler response, `sinc(n·PRF·τ_p)` for the
`n`-th spike and pulse length `τ_p`. With pulses short against the pulse
interval it is very nearly 1.""","""exactly that matched filter bank. Its Doppler spikes are the folding of
§8.1.3 seen from the waveform's side, and the spike width
`1/(N T_r) = PRF/N` is the Doppler bin. The only thing that weights the
distant spikes differently is the single pulse's Doppler response,
`sinc(n·PRF·τ_p)` for the `n`-th spike and pulse length `τ_p`, very nearly
1 for short pulses.""")
r("""a peak of 30.9. With 1 μs pulses at 10 kHz the spikes at one and two PRFs
are weaker than the main one by only 0.0014 and 0.0057 dB. No amount of
processing within one CPI can separate them; the information is not in the
data. The volume theorem of Chapter 7 said the same in other words: the
pulse train concentrates its ambiguity volume in narrow spikes, which gives
fine Doppler resolution at the price of these exact repeats.""","""a peak of 30.9. With 1 μs pulses the spikes at one and two PRFs are weaker
by only 0.0014 and 0.0057 dB. No processing within one CPI can separate
them; the information is not in the data. In the language of Chapter 7's
volume theorem, the pulse train piles its ambiguity volume into narrow
spikes: fine Doppler resolution, paid for with exact repeats.""")
r("""Change the PRF. A genuine −30 m/s target stays at −30 m/s at any PRF
above its Doppler, while""","""Change the PRF. A genuine −30 m/s target stays at −30 m/s at any PRF
above twice its Doppler, while""")
for a,b in R:
    assert s.count(a)==1, a[:70]
    s=s.replace(a,b)
open(p,'w').write(s)
