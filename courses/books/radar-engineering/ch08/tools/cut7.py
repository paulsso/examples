p='/home/oskar/scratch/qc/books/radar-engineering/ch08/ch08.tmpl.md'; s=open(p).read()
R=[]
def r(a,b=''): R.append((a,b))
r("""Why it matters is easy to state. Hills, buildings, trees and the sea return
echoes that are often a million times stronger than the aircraft or the
car the radar is looking for. In range they overlap; in angle they fill the
beam. In *velocity* they differ: ground clutter is nearly still, and the
target is not. A radar that can sort echoes by Doppler can cancel clutter
it could never out-shout. The price is a set of surprises.""","""Hills, buildings, trees and the sea return echoes often a million times
stronger than the aircraft or car the radar is looking for. In range and
angle they overlap; in *velocity* they differ, because ground clutter is
nearly still. A radar that sorts echoes by Doppler can cancel clutter it
could never out-shout. The price is a set of surprises.""")
r("""Its magnitude `a` carries the echo strength and its phase `−4πR/λ` carries
the range, in a peculiar unit: the phase turns by a full `2π` every time
the range changes by `λ/2`. At 10 GHz that is 1.5 cm. The phase is a
vernier on range, far finer than any range gate, but it repeats every
1.5 cm, so on its own it says nothing about where the target is.""","""Its magnitude `a` carries the echo strength and its phase `−4πR/λ` the
range, in a peculiar unit: a full turn per `λ/2` of range, 1.5 cm at
10 GHz. The phase is a vernier on range, far finer than any range gate,
but it repeats every 1.5 cm and on its own says nothing about where the
target is.""")
r("""The slow-time sequence of a gate holding a target is a sampled complex
sinusoid in noise. Chapter 5 showed that the best linear filter for a known
signal in white noise is matched to that signal. Here the "signal" is a
phase progression `e^{i2πf m/PRF}` of unknown `f`, so the processor builds
one matched filter for each of `N` trial frequencies, and the FFT does
exactly that.""","""The slow-time sequence of a target's gate is a sampled complex sinusoid in
noise. The best filter for a known signal in white noise is matched to it
(Chapter 5); here the frequency is unknown, so the processor builds one
matched filter for each of `N` trial frequencies, which is what the FFT
does.""")
r("""program measures one Doppler filter's response, bin +8 of the 64-pulse
bank, by sweeping 4001 noise-free targets across ±20 bins of Doppler and
running each through `range_doppler_map`. It checks the measured response
against the closed-form window transform, then reads off the peak sidelobe,
the scalloping loss and the response 12.5 bins away:""","""program measures the response of bin +8 of the 64-pulse bank by sweeping
4001 noise-free targets across ±20 bins through `range_doppler_map`,
checks it against the closed-form window transform, and reads off the
peak sidelobe, the scalloping loss and the response 12.5 bins away:""")
r("""The canceller removes most of the clutter before the FFT ever sees it,
27 dB for the clutter and PRF of Example 8.13, so the ridge, and every sidelobe it
casts, drops by that much. The taper then has a weaker interferer to
suppress. The cost is the canceller's notch: targets in the few bins
around zero Doppler, and around every multiple of the PRF, are attenuated
along with the clutter (Example 8.11). Doing the canceller first and the
filter bank second is the classic *moving target detector* arrangement.""","""The canceller removes most of the clutter before the FFT sees it (27 dB
for the clutter and PRF of Example 8.13), so the ridge and every sidelobe
it casts drop by that much, and the taper has less to suppress. The cost
is the canceller's notch: targets in the bins around zero Doppler and its
PRF repeats are attenuated too (Example 8.11). Canceller first, filter
bank second, is the classic *moving target detector* arrangement.""")
r("""closing at 120 m/s in gate 70. The program forms the map with the Hann
taper, finds the peak in each target's gate, and checks it against the
folded velocity to within half a bin. It also prints the peak's SNR
against the expected noise per bin, `σ²·3N/8`:""","""closing at 120 m/s in gate 70. The program forms the map with the Hann
taper and checks each target's peak against its folded velocity, to half
a bin; the SNR is against the expected noise per bin, `σ²·3N/8`:""")
r("""noise level the program draws 4000 seeded targets uniformly between 2 and
54 kHz of Doppler, adds the noise to their residues at 7, 8 and 9 kHz, and
unfolds them with two and with three PRFs. A result more than 1 kHz from
the truth is counted as wrong:""","""noise level the program draws 4000 seeded targets between 2 and 54 kHz of
Doppler, adds noise to their residues at 7, 8 and 9 kHz, and unfolds them
with two and three PRFs, counting results more than 1 kHz off as wrong:""")
r("""from that centre, so it suffers a scalloping loss of 0.6 dB with the Hann
taper; most of the 6.5 dB gap between its 29.5 dB and the car's 36.0 dB is
its 6.0 dB lower power.""","""from that centre, a Hann scalloping loss of 0.6 dB; most of the 6.5 dB
gap to the car's 36.0 dB is its 6.0 dB lower power.""")
for a,b in R:
    assert s.count(a)==1, a[:70]
    s=s.replace(a,b)
open(p,'w').write(s)
