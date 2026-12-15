"""ch10.py - worked examples of Chapter 10, "Phased Arrays and Beamforming".

Every number quoted in book/10-phased-arrays.md is printed here and checked
against an independent value: a closed form, a sum written out element by
element, a root found a second way, a Monte Carlo estimate, or a known
constant.

Conventions (as in radar.py): complex baseband with the carrier e^{+i2 pi f t},
so a wave that reaches an element earlier by tau arrives with the phase
+2 pi f tau; theta is measured from broadside, positive toward the elements
with larger index; spacings are in wavelengths; dB is 10 log10 of a power
ratio (20 log10 of an amplitude ratio).
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import radar
from scipy import optimize, stats

C = radar.C_LIGHT
N, D = 16, 0.5                       # the chapter's array: 16 elements, lambda/2
UNI = np.ones(N)


def deg(x):
    return math.degrees(float(x))


def af_by_hand(theta, weights, d_over_lambda, theta0=0.0, freq_ratio=1.0):
    """Array factor written out element by element, independent of radar.py:
    sum_m w_m exp(i 2 pi (d/lambda) x_m [ (f/f0) sin(theta) - sin(theta0) ]) / sum w,
    x_m = m - (N-1)/2. freq_ratio = f/f0 models phase shifters set at f0."""
    w = np.asarray(weights, dtype=float)
    n = len(w)
    total = 0j
    for m in range(n):
        xm = m - (n - 1) / 2.0
        total += w[m] * np.exp(2j * np.pi * d_over_lambda * xm
                               * (freq_ratio * np.sin(theta) - np.sin(theta0)))
    return total / w.sum()


def dirichlet(psi, n):
    """sin(N psi/2)/(N sin(psi/2)) written out (psi != 0 mod 2 pi)."""
    return math.sin(n * psi / 2) / (n * math.sin(psi / 2))


# ============================================================================
#  10.1 The array factor
# ============================================================================

example("10.1", "Phases across an S-band array")
f_s = 3e9
lam_s = float(radar.wavelength(f_s))
d_m = D * lam_s
th = math.radians(30)
path = d_m * math.sin(th)
dphi = 2 * math.pi * path / lam_s
delay = path / C
a = radar.ula_steering_vector(N, D, th)
print(f"f = 3 GHz: lambda = {lam_s * 100:.4f} cm, d = lambda/2 = {d_m * 100:.4f} cm, "
      f"aperture N d = {N * d_m:.4f} m")
print(f"wave from 30 deg: extra path per element d sin(theta) = {path * 100:.4f} cm, "
      f"delay {delay * 1e12:.2f} ps, phase step {math.degrees(dphi):.2f} deg")
print("element m        0        1        2        3   ...       15")
ph = np.degrees(np.angle(a))
print("phase (deg) " + " ".join(f"{p:8.2f}" for p in ph[:4]) + "   ... " + f"{ph[-1]:8.2f}")
CHECK_CLOSE(lam_s, 299792458.0 / 3e9, 1e-15, "lambda = c/f, c exact")
CHECK_CLOSE(math.degrees(dphi), 90.0, 1e-12, "phase step = 360 (d/lambda) sin 30 = 90 deg")
CHECK_CLOSE(delay, lam_s / 4 / C, 1e-24, "delay = (lambda/4)/c")
CHECK_CLOSE(np.angle(a[1] / a[0]), math.pi / 2, 1e-12, "steering vector advances by pi/2 per element")
CHECK_CLOSE(ph[0], math.degrees(math.remainder(-7.5 * math.pi / 2, 2 * math.pi)), 1e-9,
            "element 0 sits 7.5 steps left of centre: phase -7.5 x 90 deg (wrapped)")

example("10.2", "Steering by phase: the coherent sum")
th0 = math.radians(30)
for src_deg in (30, 28, 20, 0):
    src = math.radians(src_deg)
    s = np.sum(np.conj(radar.ula_steering_vector(N, D, th0)) * radar.ula_steering_vector(N, D, src))
    psi = 2 * math.pi * D * (math.sin(src) - math.sin(th0))
    lvl = f"{radar.db20(abs(s) / N):7.2f} dB" if abs(s) > 1e-9 else "   a null"
    print(f"beam steered to 30 deg, plane wave from {src_deg:2d} deg: psi = {psi / math.pi:+.4f} pi, "
          f"|sum| = {abs(s):7.4f}, |AF| = {abs(s) / N:.4f} = {lvl}")
    if src_deg == 30:
        CHECK_CLOSE(abs(s), N, 1e-12, "in-phase sum = N")
    else:
        CHECK_CLOSE(abs(s) / N, abs(dirichlet(psi, N)), 1e-12, "|AF| = |sin(N psi/2)/(N sin(psi/2))|")
CHECK_CLOSE(N * 2 * math.pi * D * (0 - 0.5) / 2, -4 * math.pi, 1e-12, "0 deg: N psi/2 = -4 pi, a null")

example("10.3", "Array gain: coherent signal, incoherent noise")
rng = np.random.default_rng(1001)
K = 20000
a0 = radar.ula_steering_vector(N, D, 0.0)
sig = a0[None, :] * np.exp(2j * np.pi * rng.random(K))[:, None]      # unit amplitude, random phase
noise = radar.complex_noise((K, N), 1.0, rng)
w = a0 / N
y_sig = (sig @ w.conj())
y_noise = (noise @ w.conj())
snr_in = 1.0
snr_out = np.mean(np.abs(y_sig) ** 2) / np.mean(np.abs(y_noise) ** 2)
print(f"per element: signal power 1, noise power {np.mean(np.abs(noise) ** 2):.4f}, SNR 0 dB")
print(f"after the beamformer ({K} snapshots): signal power {np.mean(np.abs(y_sig) ** 2):.4f}, "
      f"noise power {np.mean(np.abs(y_noise) ** 2):.5f}")
print(f"output SNR {snr_out:.3f} = {radar.db10(snr_out):.2f} dB; "
      f"array gain N = {N} = {radar.db10(N):.2f} dB; output_sinr: {radar.output_sinr(w, a0, np.eye(N)):.3f}")
CHECK_CLOSE(np.mean(np.abs(y_sig) ** 2), 1.0, 1e-12, "signal adds in phase: output power 1")
CHECK_CLOSE(snr_out, N, 3 * N / math.sqrt(K), "Monte Carlo array gain = N (3 s.e.)")
CHECK_CLOSE(radar.output_sinr(w, a0, np.eye(N)), N, 1e-12, "output_sinr with R = I gives N")

def bound(x, b):
    """A machine-independent statement of a roundoff-level quantity."""
    return f"{'<' if x < b else '>='} {b:g}"


example("10.4", "The array factor by summation and in closed form")
thg = np.linspace(-np.pi / 2, np.pi / 2, 2001)
af = radar.array_factor(thg, UNI, D, th0)
psi = 2 * np.pi * D * (np.sin(thg) - math.sin(th0))
err = np.max(np.abs(af - radar.uniform_array_factor(psi, N)))
hand = np.array([af_by_hand(t, UNI, D, th0) for t in thg[::100]])
print(f"N = {N}, d = lambda/2, steered to 30 deg, 2001 angles:")
print(f"  max |array_factor - sin(N psi/2)/(N sin(psi/2))| {bound(err, 1e-12)}")
print(f"  max imaginary part of the sum {bound(np.max(np.abs(af.imag)), 1e-12)} (the phase-centred AF is real)")
CHECK(err < 1e-12, "summation = closed form to 1e-12 (max err %.2e)", err)
CHECK(np.max(np.abs(hand - af[::100])) < 1e-12, "array_factor = element-by-element sum")
CHECK(np.max(np.abs(af.imag)) < 1e-12, "phase-centred AF is real")

psi_h = optimize.brentq(lambda p: dirichlet(p, N) - 1 / math.sqrt(2), 1e-6, 2 * math.pi / N)
psi_sl = optimize.minimize_scalar(lambda p: -abs(dirichlet(p, N)), bounds=(2 * math.pi / N, 4 * math.pi / N),
                                  method="bounded", options={"xatol": 1e-10}).x

example("10.5", "The array against the continuous aperture")
print("  sin(th) - sin(th0)   array AF     sinc(N d u)   (aperture of length N d)")
rows = [psi_h / (2 * math.pi * D), 0.125, psi_sl / (2 * math.pi * D), 0.4375, 0.9375, 2.0]
for du in rows:
    p = 2 * math.pi * D * du
    afv = float(radar.uniform_array_factor(p, N))
    sincv = float(np.sinc(N * D * du))
    print(f"  {du:10.5f}        {afv:+.5f}     {sincv:+.5f}")
    if abs(math.sin(p / 2)) > 1e-12:
        CHECK_CLOSE(afv, dirichlet(p, N), 1e-12, "closed form at du = %g" % du)
CHECK_CLOSE(float(radar.uniform_array_factor(2 * math.pi * D * 0.125, N)), 0.0, 1e-12,
            "first null at du = lambda/(N d) = 1/8")
CHECK_CLOSE(float(radar.uniform_array_factor(2 * math.pi * D * 2.0, N)), (-1) ** (N - 1), 1e-12,
            "the array repeats: AF = (-1)^(N-1) = -1 at du = lambda/d = 2 (|AF| = 1)")
CHECK(abs(float(radar.uniform_array_factor(psi_h, N)) - np.sinc(N * D * psi_h / (2 * math.pi * D))) < 2e-3,
      "near the main beam the array and the aperture agree")

example("10.6", "The array factor as a DFT of the weights")
ham = np.hamming(N)
nfft = 64 * N
spec = np.fft.fft(ham, nfft)
k = np.arange(0, nfft // 2, 37)
psi_k = -2 * np.pi * k / nfft                         # FFT bin k is psi = -2 pi k/nfft
af_k = radar.array_factor(np.arcsin(psi_k / (2 * np.pi * D)), ham, D)
dev = np.max(np.abs(np.abs(spec[k]) / ham.sum() - np.abs(af_k)))
print(f"Hamming weights on {N} elements, FFT zero-padded to {nfft} points:")
print(f"  max | |FFT_k|/sum(w) - |AF(psi_k)| | over {len(k)} bins {bound(dev, 1e-12)}")
print(f"  peak sidelobe from the FFT: {radar.array_peak_sidelobe_db(ham):.2f} dB "
      f"(uniform: {radar.array_peak_sidelobe_db(UNI):.2f} dB)")
CHECK(dev < 1e-12, "|FFT of weights| = |AF| at psi = -2 pi k/nfft")
# Independent: Hamming sidelobe by a dense scan of the hand-written sum beyond the first null
psis = np.linspace(2 * np.pi * 2 / N * 0.9, np.pi, 20001)
dense = np.abs(np.array([np.sum(ham * np.exp(1j * (np.arange(N) - 7.5) * p)) for p in psis])) / ham.sum()
first_rise = np.argmax(np.diff(dense) > 0)
CHECK_CLOSE(radar.array_peak_sidelobe_db(ham), 20 * math.log10(dense[first_rise:].max()), 0.01,
            "FFT peak sidelobe vs dense direct scan")

example("10.7", "Beam squint of a phase-steered X-band array")
f0 = 10e9
print(f"16 elements, d = lambda/2 at 10 GHz ({D * float(radar.wavelength(f0)) * 100:.4f} cm), "
      f"phase-steered to 30 deg at 10 GHz")
print("   f (GHz)   beam peak    squint    linear rule -(df/f0) tan(th0)   |AF(30 deg)|")
for f in (9.5e9, 10e9, 10.5e9):
    fr = f / f0
    res = optimize.minimize_scalar(lambda t: -abs(af_by_hand(t, UNI, D, th0, fr)),
                                   bounds=(math.radians(20), math.radians(40)), method="bounded",
                                   options={"xatol": 1e-12})
    peak = res.x
    closed = math.asin(math.sin(th0) / fr)
    lin = -(f - f0) / f0 * math.tan(th0)
    g30 = abs(af_by_hand(th0, UNI, D, th0, fr))
    print(f"   {f / 1e9:6.2f}    {deg(peak):7.3f} deg  {round(deg(peak - th0), 3) + 0.0:+6.3f} deg  "
          f"{round(math.degrees(lin), 3) + 0.0:+6.3f} deg                    {g30:.4f}")
    CHECK_CLOSE(peak, closed, 1e-8, "beam peak at arcsin(sin th0 f0/f)")
    psi30 = 2 * math.pi * D * (fr - 1) * math.sin(th0)
    CHECK_CLOSE(g30, 1.0 if f == f0 else abs(dirichlet(psi30, N)), 1e-12,
                "|AF| at 30 deg = Dirichlet kernel at psi = pi (f/f0 - 1) sin th0")

example("10.8", "The bandwidth limit of phase steering")
t_fill = N * D * float(radar.wavelength(f0)) * math.sin(th0) / C
b_exact = N * psi_h / (math.pi * t_fill)       # 2 df, with psi = 2 pi df d sin(th0)/c = psi_h
df_hand = optimize.brentq(lambda df: abs(af_by_hand(th0, UNI, D, th0, 1 + df / f0)) ** 2 - 0.5, 1e6, 3e9)
print(f"16 elements at 30 deg: fill time N d sin(th0)/c = {t_fill * 1e12:.2f} ps")
print(f"  band over which |AF(30 deg)|^2 >= 1/2: {2 * df_hand / 1e9:.4f} GHz "
      f"(0.886/T_fill = {0.886 / t_fill / 1e9:.4f} GHz)")
L_big = 2.0
n_big = round(L_big / (D * float(radar.wavelength(f0))))
t_big = L_big * math.sin(math.radians(45)) / C
psi_hb = optimize.brentq(lambda p: dirichlet(p, n_big) - 1 / math.sqrt(2), 1e-9, 2 * math.pi / n_big)
b_big = 2 * psi_hb * n_big / (2 * math.pi * t_big)
print(f"a {L_big:.0f} m X-band array ({n_big} elements) at 45 deg: fill time {t_big * 1e9:.4f} ns, "
      f"3 dB band {b_big / 1e6:.1f} MHz")
print(f"  a 500 MHz waveform (range resolution c/2B = {C / 2 / 500e6:.3f} m) needs true time delay")
CHECK_CLOSE(2 * df_hand, b_exact, 1e-6, "3 dB band from the element sum = exact Dirichlet root")
CHECK_CLOSE(2 * df_hand * t_fill, 2 * psi_h * N / (2 * math.pi), 1e-6, "B T_fill = N psi_h/pi")
CHECK(abs(2 * df_hand * t_fill / 0.886 - 1) < 0.005, "B T_fill within 0.5 % of 0.886 for N = 16")
CHECK_CLOSE(b_big * t_big, 0.8859, 2e-4, "large N: B T_fill -> 0.886")
CHECK(b_big < 500e6, "500 MHz exceeds the phase-steering band")

# ============================================================================
#  10.2 Beamwidth, scan loss and grating lobes
# ============================================================================

example("10.9", "Where 0.886 comes from")
x_h = optimize.brentq(lambda x: math.sin(x) / x - 1 / math.sqrt(2), 0.1, 2.0)
du16 = 2 * psi_h / (2 * math.pi * D)
print(f"root of sin(x)/x = 1/sqrt(2): x = {x_h:.5f}; 2x/pi = {2 * x_h / math.pi:.4f}")
print(f"N = 16 Dirichlet kernel: half power at psi = {psi_h:.6f}, N psi/2 = {N * psi_h / 2:.5f}")
print(f"  half-power width in sin(theta): du = {du16:.6f}, against 0.886/(N d) = {0.886 / (N * D):.6f}")
CHECK_CLOSE(2 * x_h / math.pi, 0.8859, 1e-4, "0.886 = 2 x 1.39156/pi")
CHECK_CLOSE(math.sin(x_h) / x_h, 1 / math.sqrt(2), 1e-12, "sinc root")
CHECK_CLOSE(dirichlet(psi_h, N) ** 2, 0.5, 1e-12, "N = 16 half power")

example("10.10", "Scan broadening of the 16-element beam")
print("  scan   exact HPBW    arcsin mapping   0.886 lambda/(N d cos th0)   rule/exact")
ratios = {}
for dg in (0, 30, 45, 60):
    t0 = math.radians(dg)
    bw = radar.array_beamwidth(UNI, D, t0)
    amap = math.asin(math.sin(t0) + du16 / 2) - math.asin(math.sin(t0) - du16 / 2)
    rule = 0.886 / (N * D * math.cos(t0))
    ratios[dg] = rule / bw
    print(f"  {dg:3d}   {deg(bw):6.3f} deg    {deg(amap):6.3f} deg        {deg(rule):6.3f} deg"
          f"                  {rule / bw:.4f}")
    CHECK_CLOSE(bw, amap, 1e-9, "HPBW = arcsin(sin th0 + du/2) - arcsin(sin th0 - du/2) at %d deg" % dg)
CHECK(abs(ratios[0] - 1) < 0.003 and abs(ratios[30] - 1) < 0.003, "rule within 0.3 % at 0 and 30 deg")
CHECK(0.975 < ratios[60] < 0.978, "rule 2.3-2.4 % narrow at 60 deg")

example("10.11", "The lopsided beam at large scan")
t60 = math.radians(60)
lo = math.asin(math.sin(t60) - du16 / 2)
hi = math.asin(math.sin(t60) + du16 / 2)
print(f"steered to 60 deg: half-power edges at {deg(lo):.3f} and {deg(hi):.3f} deg")
print(f"  inner half-width {deg(t60 - lo):.3f} deg, outer half-width {deg(hi - t60):.3f} deg")
lim = math.asin(1 - du16 / 2)
print(f"the outer edge reaches endfire at a scan of {deg(lim):.2f} deg")
try:
    radar.array_beamwidth(UNI, D, math.radians(75))
    raised = False
except ValueError:
    raised = True
print(f"array_beamwidth at 75 deg raises ValueError: {raised}")
CHECK_CLOSE(abs(af_by_hand(lo, UNI, D, t60)) ** 2, 0.5, 1e-10, "|AF|^2 = 1/2 at the inner edge (hand sum)")
CHECK_CLOSE(abs(af_by_hand(hi, UNI, D, t60)) ** 2, 0.5, 1e-10, "|AF|^2 = 1/2 at the outer edge (hand sum)")
CHECK(hi - t60 > t60 - lo, "outer half wider")
CHECK_CLOSE(deg((lo + hi) / 2), 60.6475, 1e-4, "midpoint of the edges 60.65 deg")
CHECK_CLOSE((hi - t60) / (t60 - lo), 1.2214, 1e-3, "outer half 22 % wider")
CHECK(raised, "beam does not reach half power before endfire at 75 deg")
CHECK(abs(af_by_hand(math.pi / 2, UNI, D, math.radians(75))) ** 2 > 0.5, "|AF(90 deg)|^2 > 1/2 at 75 deg scan")

example("10.12", "Scan loss of the projected aperture")
print("  scan    cos(th0)   one-way loss, cos element   cos^1.5 element")
for dg in (0, 30, 45, 60, 70):
    t0 = math.radians(dg)
    l1 = float(radar.scan_loss_db(t0))
    l15 = float(radar.scan_loss_db(t0, 1.5))
    print(f"  {dg:3d}    {math.cos(t0):.4f}       {l1:6.2f} dB                 {l15:6.2f} dB")
    CHECK_CLOSE(l1, 10 * math.log10(math.cos(t0)), 1e-12, "10 log10 cos at %d" % dg)
    CHECK_CLOSE(l15, 15 * math.log10(math.cos(t0)), 1e-12, "15 log10 cos at %d" % dg)
# the beam broadens by 1/cos while the gain falls by cos: the product is constant
prod = [radar.array_beamwidth(UNI, D, math.radians(dg)) * math.cos(math.radians(dg)) for dg in (0, 30)]
print(f"  HPBW x cos(th0): {deg(prod[0]):.3f} deg at 0, {deg(prod[1]):.3f} deg at 30")
CHECK(abs(prod[1] / prod[0] - 1) < 0.003, "HPBW cos th0 nearly constant to 30 deg")

example("10.13", "Scan loss in the radar equation")
rdr = dict(peak_power=1e6, gain_db=40.0, frequency=3e9, rcs=1.0, bandwidth=1e6,
           noise_figure_db=3.0, losses_db=6.0)
req = 13.2
r0 = float(radar.max_detection_range(req, **rdr))
print(f"Chapter 1 radar (1 MW, 40 dBi, 3 GHz, 1 m^2, B = 1 MHz, F = 3 dB, L = 6 dB), SNR 13.2 dB:")
print(f"  broadside: R_max = {r0 / 1e3:.2f} km")
for dg in (30, 45, 60):
    g = 40.0 + float(radar.scan_loss_db(math.radians(dg)))
    rs = float(radar.max_detection_range(req, **dict(rdr, gain_db=g)))
    print(f"  scanned to {dg} deg: G = {g:.2f} dBi, two-way loss {2 * (40 - g):.2f} dB, "
          f"R_max = {rs / 1e3:.2f} km ({rs / r0:.4f} x)")
    CHECK_CLOSE(rs / r0, math.sqrt(math.cos(math.radians(dg))), 1e-12, "R ratio = sqrt(cos th0)")
CHECK_CLOSE(2 * (-float(radar.scan_loss_db(t60))), 20 * math.log10(2), 1e-12, "two-way 6.02 dB at 60 deg")

example("10.14", "A grating lobe at 0.7 wavelength spacing")
d2, t45 = 0.7, math.radians(45)
g = radar.grating_lobe_directions(d2, t45)
psi_g = 2 * math.pi * d2 * (math.sin(g[0]) - math.sin(t45))
print(f"d = 0.7 lambda steered to 45 deg: grating lobes at {', '.join(f'{deg(x):.2f}' for x in g)} deg")
print(f"  psi there = {psi_g / math.pi:.6f} pi, |AF| = {abs(af_by_hand(g[0], UNI, d2, t45)):.6f}")
print(f"  grating-free scan limit for 0.7 lambda: {deg(radar.max_scan_without_grating_lobes(d2)):.2f} deg")
CHECK(len(g) == 1, "one grating lobe in visible space")
CHECK_CLOSE(math.sin(g[0]), math.sqrt(0.5) - 1 / 0.7, 1e-12, "sin = sin 45 - 1/0.7")
CHECK_CLOSE(psi_g, -2 * math.pi, 1e-12, "psi = -2 pi")
CHECK_CLOSE(abs(af_by_hand(g[0], UNI, d2, t45)), 1.0, 1e-12, "|AF| = 1 at the grating lobe (hand sum)")
CHECK_CLOSE(radar.max_scan_without_grating_lobes(d2), math.asin(3 / 7), 1e-12, "limit arcsin(3/7)")

example("10.15", "Spacing against grating-free scan")
print("  d/lambda   largest grating-free scan")
for dl in (0.5, 0.55, 0.7, 0.8, 1.0, 1.2):
    s = radar.max_scan_without_grating_lobes(dl)
    txt = "none (lobes even at broadside)" if math.isnan(s) else f"{deg(s):.2f} deg"
    print(f"  {dl:5.2f}      {txt}")
    if dl <= 0.5:
        CHECK_CLOSE(s, math.pi / 2, 1e-12, "lambda/2: endfire")
    elif dl <= 1.0:
        CHECK_CLOSE(s, math.asin(1 / dl - 1), 1e-12, "arcsin(lambda/d - 1) at %g" % dl)
        # independent: just inside the limit no lobe, just outside one lobe
        CHECK(len(radar.grating_lobe_directions(dl, s - 1e-6)) == 0 or dl == 1.0, "no lobe inside the limit")
    else:
        CHECK(math.isnan(s), "NaN beyond d = lambda")
        CHECK(len(radar.grating_lobe_directions(dl, 0.0)) == 2, "two lobes at broadside for d = 1.2")

example("10.16", "Elements of a 40 dBi array")
G = 1e4
lam = float(radar.wavelength(3e9))
area = G * lam ** 2 / (4 * math.pi)
print(f"40 dBi at 3 GHz: aperture G lambda^2/(4 pi) = {area:.3f} m^2")
print("  scan req.   max spacing d/lambda   elements A/d^2")
counts = {}
for dg in (90, 60, 45, 30):
    dmax = 0.5 if dg == 90 else 1 / (1 + math.sin(math.radians(dg)))
    cnt = area / (dmax * lam) ** 2
    counts[dg] = cnt
    lbl = "endfire" if dg == 90 else f"+-{dg} deg"
    print(f"  {lbl:10s}  {dmax:.4f}                 {cnt:7.0f}")
CHECK_CLOSE(area, 7.946740518, 1e-9, "A_e of Chapter 2")
CHECK_CLOSE(counts[90], G / math.pi, 1e-9, "N = G/pi at lambda/2")
CHECK_CLOSE(counts[60], G * (1 + math.sqrt(3) / 2) ** 2 / (4 * math.pi), 1e-9, "N = G (1 + sin th0)^2/(4 pi)")
CHECK_CLOSE(counts[45], G * (1 + math.sqrt(0.5)) ** 2 / (4 * math.pi), 1e-9, "count at 45 deg")

# ============================================================================
#  10.3 Sidelobes, tapers and monopulse
# ============================================================================

example("10.17", "Sidelobes of the uniform array")
x1 = optimize.brentq(lambda x: math.tan(x) - x, 4.0, 4.6)
sl_inf = 20 * math.log10(abs(math.sin(x1) / x1))
sl16 = radar.array_peak_sidelobe_db(UNI)
sl1024 = radar.array_peak_sidelobe_db(np.ones(1024), oversample=16)
print(f"peak sidelobe: N = 16 {sl16:.2f} dB, N = 1024 {sl1024:.2f} dB, sinc limit {sl_inf:.2f} dB")
print(f"  N = 16: first sidelobe at N psi/2 = {N * psi_sl / 2:.4f} (continuous: tan x = x at {x1:.4f})")
two_way = 2 * sl16
print(f"  two-way (transmit and receive) sidelobe: {two_way:.2f} dB")
print(f"  a 1000 m^2 ship in that sidelobe echoes like {10 ** ((30 + two_way) / 10):.2f} m^2 in the main beam")
CHECK_CLOSE(sl16, 20 * math.log10(abs(dirichlet(psi_sl, N))), 0.005, "N = 16 FFT sidelobe vs direct maximum")
CHECK_CLOSE(sl1024, sl_inf, 0.005, "N = 1024 vs sinc limit")
CHECK_CLOSE(sl_inf, -13.26145888, 1e-6, "sinc first sidelobe -13.26 dB")
CHECK_CLOSE(10 ** ((30 + two_way) / 10), 1000 * dirichlet(psi_sl, N) ** 4, 1e-3, "ship x |AF|^4")

example("10.18", "A Taylor taper on 16 elements")
tay = radar.taylor_weights(N, 30.0, 5)
sl_t = radar.array_peak_sidelobe_db(tay)
bw_t = radar.array_beamwidth(tay, D)
bw_u = radar.array_beamwidth(UNI, D)
eta = radar.array_taper_efficiency(tay)
print("weights (elements 0-7; 8-15 mirror them):")
print("  " + " ".join(f"{x:.3f}" for x in tay[:8]))
print(f"  mean {tay.mean():.3f}, peak {tay.max():.3f}, edge/peak {tay[0] / tay.max():.3f}")
print(f"peak sidelobe {sl_t:.2f} dB, HPBW {deg(bw_t):.3f} deg ({bw_t / bw_u:.3f} x uniform), "
      f"efficiency {eta:.4f}, taper loss {-radar.db10(eta):.2f} dB")
CHECK_CLOSE(sl_t, -30.0, 0.5, "Taylor sidelobe at design -30 dB")
CHECK_CLOSE(tay.mean(), 1.0, 1e-12, "unit mean")
CHECK(np.allclose(tay, tay[::-1]), "symmetric")
eta_hand = tay.sum() ** 2 / (N * np.sum(tay ** 2))
CHECK_CLOSE(eta, eta_hand, 1e-12, "efficiency (sum w)^2/(N sum w^2)")
CHECK_CLOSE(abs(af_by_hand(bw_t / 2, tay, D)) ** 2, 0.5, 1e-9, "|AF|^2 = 1/2 at the Taylor beam edge")

example("10.19", "Taper efficiency is an SNR")
a_bs = radar.ula_steering_vector(N, D, 0.0)
print("  taper            peak sidelobe   HPBW        efficiency   loss     SNR of beam / N")
for name, wt in (("uniform", UNI), ("Taylor -30, 5", tay), ("Taylor -40, 5", radar.taylor_weights(N, 40.0, 5)),
                 ("Hamming", np.hamming(N))):
    e = radar.array_taper_efficiency(wt)
    snr = radar.output_sinr(wt * a_bs, a_bs, np.eye(N))
    bw = radar.array_beamwidth(wt, D)
    print(f"  {name:15s}  {radar.array_peak_sidelobe_db(wt):7.2f} dB    {deg(bw):6.3f} deg  "
          f"{e:.4f}       {-radar.db10(e) + 0.0:.2f} dB   {snr / N:.4f}")
    CHECK_CLOSE(e, snr / N, 1e-12, "efficiency = output SNR / N for %s" % name)
    CHECK_CLOSE(abs(af_by_hand(bw / 2, wt, D)) ** 2, 0.5, 1e-9, "beam edge of %s" % name)
sl40_16 = radar.array_peak_sidelobe_db(radar.taylor_weights(16, 40.0, 5))
sl40_32 = radar.array_peak_sidelobe_db(radar.taylor_weights(32, 40.0, 5))
print(f"  Taylor -40 dB, nbar = 5: peak sidelobe {sl40_16:.2f} dB on 16 elements, {sl40_32:.2f} dB on 32")
CHECK(sl40_16 > -39.0 and abs(sl40_32 + 40) < 0.2, "16 elements miss -40 dB by > 1 dB; 32 meet it")

example("10.20", "Sum and difference beams")
off = math.radians(0.5)
r = radar.monopulse_ratio(off, N, D)
pred = math.tan(N * math.pi * math.sin(off) / 4)
v = radar.ula_steering_vector(N, D, off)
scaled = 0.3 * np.exp(1.1j) * v                       # a weaker echo with another phase
left, right = scaled[: N // 2].sum(), scaled[N // 2:].sum()
r_scaled = (right - left) / (right + left)
print(f"target 0.5 deg off broadside: Delta/Sigma = {r.imag:+.6f} i, |Re| {bound(abs(r.real), 1e-12)}")
print(f"  i tan(N psi/4) = {pred:.6f} i")
print(f"  echo scaled by 0.3 e^(1.1 i): Delta/Sigma = {r_scaled.imag:+.6f} i, |Re| {bound(abs(r_scaled.real), 1e-12)}")
rm = radar.monopulse_ratio(-off, N, D)
print(f"  target at -0.5 deg: Im Delta/Sigma = {rm.imag:+.6f}")
CHECK_CLOSE(r.imag, pred, 1e-12, "Im = tan(N psi/4)")
CHECK(abs(r.real) < 1e-12, "real part 0")
CHECK(abs(r_scaled.real) < 1e-12, "real part 0 for the scaled echo")
CHECK_CLOSE(r_scaled.imag, r.imag, 1e-12, "amplitude- and phase-independent")
CHECK_CLOSE(rm.imag, -r.imag, 1e-12, "odd in the offset")

example("10.21", "Inverting the monopulse ratio")
slope = N / 4 * 2 * math.pi * D                    # d(Im)/d(sin theta) at boresight
offs = np.radians(np.linspace(-3, 3, 13))
rec = radar.monopulse_angle(radar.monopulse_ratio(offs, N, D), N, D)
print(f"slope at boresight: d(Im Delta/Sigma)/d(theta) = {slope:.4f} per rad = {slope * math.pi / 180:.4f} per deg")
print(f"max |recovered - true| over -3..3 deg {bound(np.max(np.abs(rec - offs)), 1e-12)} rad")
edge = math.asin(1 / (N * D))
print(f"the ratio is monotonic out to the sum-beam null, {deg(edge):.3f} deg ({deg(edge) / deg(bw_u):.3f} HPBW)")
print(f"linear rule at 3 deg: Im = {slope * math.radians(3):.4f}, exact {radar.monopulse_ratio(math.radians(3), N, D).imag:.4f}")
CHECK(np.max(np.abs(rec - offs)) < 1e-12, "inversion exact")
h = 1e-6
num_slope = (radar.monopulse_ratio(h, N, D).imag - radar.monopulse_ratio(-h, N, D).imag) / (2 * h)
CHECK_CLOSE(num_slope, slope, 1e-6, "slope by central difference")
CHECK_CLOSE(N * 2 * math.pi * D * math.sin(edge) / 4, math.pi / 2, 1e-12, "N psi/4 = pi/2 at the sum null")
CHECK_CLOSE(abs(radar.array_factor(edge, UNI, D)), 0.0, 1e-12, "sum beam null there")

example("10.22", "Monopulse angle noise")
rng = np.random.default_rng(1022)
trials = 20000
snr_sum_db = 20.0
snr_el = 10 ** (snr_sum_db / 10) / N                  # per-element SNR giving a 20 dB sum channel
x = math.sqrt(snr_el) * radar.ula_steering_vector(N, D, 0.0)[None, :] + radar.complex_noise((trials, N), 1.0, rng)
L_, R_ = x[:, : N // 2].sum(axis=1), x[:, N // 2:].sum(axis=1)
est = radar.monopulse_angle((R_ - L_) / (R_ + L_), N, D)
sig_pred = 4 / (N * 2 * math.pi * D * math.sqrt(2 * 10 ** (snr_sum_db / 10)))
cov_sd = np.mean((R_ + L_ - np.mean(R_ + L_)) * np.conj(R_ - L_))
print(f"target on boresight, sum-channel SNR {snr_sum_db:.0f} dB, {trials} trials:")
print(f"  rms angle error {deg(est.std()):.4f} deg, predicted 4/(N k d sqrt(2 SNR)) = {deg(sig_pred):.4f} deg")
print(f"  = {est.std() / bw_u:.4f} of the {deg(bw_u):.3f} deg beamwidth; mean {deg(est.mean()):+.4f} deg")
print(f"  correlation of the sum and difference noises: {abs(cov_sd) / N:.4f}")
CHECK_CLOSE(est.std(), sig_pred, 0.01 * sig_pred, "angle noise vs first-order formula (1 %)")
CHECK_CLOSE(sig_pred, (2 * x_h / math.pi) / (N * D) / (x_h * math.sqrt(2 * 10 ** (snr_sum_db / 10))), 1e-12,
            "sigma = theta_3dB/(1.392 sqrt(2 SNR)) with theta_3dB = 0.886 lambda/(N d)")
CHECK(abs(est.mean()) < 4 * sig_pred / math.sqrt(trials), "unbiased")
CHECK(abs(cov_sd) / N < 4 / math.sqrt(trials), "sum and difference noises uncorrelated")

# ============================================================================
#  10.4 Adaptive beamforming
# ============================================================================

tj, jnr = math.radians(20), 40.0
J = 10 ** (jnr / 10)
a0 = radar.ula_steering_vector(N, D, 0.0)
aj = radar.ula_steering_vector(N, D, tj)
cov = radar.interference_covariance(N, D, tj, jnr)

example("10.23", "The covariance of a jammer")
ev = np.linalg.eigvalsh(cov)
print(f"jammer at 20 deg, JNR 40 dB per element (J = {J:.0f}), unit noise per element:")
print(f"  eigenvalues of R: largest {ev[-1]:.1f} = 1 + J N, the other {N - 1} equal {ev[0]:.6f} .. {ev[-2]:.6f}")
print(f"  condition number {ev[-1] / ev[0]:.0f} ({radar.db10(ev[-1] / ev[0]):.2f} dB); trace {np.trace(cov).real:.0f}")
CHECK_CLOSE(ev[-1], 1 + J * N, 1e-9, "largest eigenvalue 1 + J N")
CHECK(np.allclose(ev[:-1], 1.0, atol=1e-8), "15 unit eigenvalues")
CHECK_CLOSE(np.trace(cov).real, N * (1 + J), 1e-12, "trace N(1 + J)")
CHECK_CLOSE(np.linalg.norm(cov @ aj - (1 + J * N) * aj), 0.0, 1e-8, "a(20 deg) is the top eigenvector")

example("10.24", "Uniform weights against the jammer")
q_db = 20 * math.log10(abs(np.vdot(a0, aj)) / N)
sinr_conv = radar.output_sinr(a0 / N, a0, cov)
af20 = dirichlet(math.pi * math.sin(tj), N)
print(f"response of the broadside beam at 20 deg: {q_db:.2f} dB")
print(f"output: signal 1, noise 1/N = {1 / N:.4f}, jammer J AF^2 = {J * af20 ** 2:.3f}")
print(f"SINR {radar.db10(sinr_conv):.2f} dB (without the jammer {radar.db10(N):.2f} dB)")
CHECK_CLOSE(q_db, 20 * math.log10(abs(af20)), 1e-9, "response = Dirichlet kernel")
CHECK_CLOSE(sinr_conv, 1 / (1 / N + J * af20 ** 2), 1e-9, "SINR = 1/(1/N + J AF^2)")

example("10.25", "MVDR weights null the jammer")
wm = radar.mvdr_weights(cov, a0)
sinr = radar.output_sinr(wm, a0, cov)
sm = N - J * abs(np.vdot(a0, aj)) ** 2 / (1 + J * N)
null_db = 20 * math.log10(abs(np.vdot(wm, aj)))
print(f"w^H a = {np.vdot(wm, a0).real:.12f}, |Im(w^H a)| {bound(abs(np.vdot(wm, a0).imag), 1e-12)} (distortionless)")
print(f"response at 20 deg: {null_db:.2f} dB")
print(f"SINR {radar.db10(sinr):.4f} dB (no jammer: 10 log10 N = {radar.db10(N):.4f} dB); "
      f"cost {radar.db10(N) - radar.db10(sinr):.4f} dB")
print(f"improvement over uniform weights: {radar.db10(sinr / sinr_conv):.2f} dB")
CHECK_CLOSE(np.vdot(wm, a0).real, 1.0, 1e-12, "unit gain toward a")
CHECK(abs(np.vdot(wm, a0).imag) < 1e-12, "w^H a is real")
CHECK_CLOSE(sinr, sm, 1e-9, "SINR = a^H R^-1 a (Sherman-Morrison)")
# independent: brute-force constrained minimum by projecting a random search? use explicit inverse
w_inv = np.linalg.inv(cov) @ a0
w_inv /= np.vdot(a0, w_inv)
CHECK(np.max(np.abs(w_inv - wm)) < 1e-10, "weights equal R^-1 a/(a^H R^-1 a) by explicit inverse")
# the MVDR minimum: perturb along the constraint plane, power must rise
rng = np.random.default_rng(1025)
pw = np.real(np.vdot(wm, cov @ wm))
worse = 0
for _ in range(200):
    z = radar.complex_noise(N, 1e-3, rng)
    z -= a0 * np.vdot(a0, z) / N                           # keep w^H a = 1
    worse += np.real(np.vdot(wm + z, cov @ (wm + z))) > pw
CHECK(worse == 200, "every feasible perturbation raises the output power")

example("10.26", "Sherman-Morrison and the null depth")
rinv_cf = (np.eye(N) - J * np.outer(aj, aj.conj()) / (1 + J * N))
err_inv = np.max(np.abs(rinv_cf - np.linalg.inv(cov)))
null_cf = 20 * math.log10(abs(np.vdot(a0, aj)) / ((1 + J * N) * sm))
approx = q_db - 20 * math.log10(1 + J * N)
print(f"max |(I - J v v^H/(1 + J N)) - inv(R)| {bound(err_inv, 1e-10)}")
print(f"null depth: numerical {null_db:.2f} dB, closed form {null_cf:.2f} dB")
print(f"  sidelobe / (1 + J N): {q_db:.2f} - {20 * math.log10(1 + J * N):.2f} = {approx:.2f} dB")
CHECK(err_inv < 1e-10, "Sherman-Morrison inverse")
CHECK_CLOSE(null_db, null_cf, 1e-6, "null depth closed form")
CHECK_CLOSE(approx, null_cf + 20 * math.log10(sm / N), 1e-9, "the two differ by a^H R^-1 a / N")

example("10.27", "Null depth, jammer power and a mainlobe jammer")
print("  JNR     null at 20 deg    residual jammer power   SINR")
for jdb in (20.0, 40.0, 60.0):
    jj = 10 ** (jdb / 10)
    cv = radar.interference_covariance(N, D, tj, jdb)
    ww = radar.mvdr_weights(cv, a0)
    resp = abs(np.vdot(ww, aj))
    s_cf = N - jj * abs(np.vdot(a0, aj)) ** 2 / (1 + jj * N)
    print(f"  {jdb:2.0f} dB   {20 * math.log10(resp):8.2f} dB       {10 * math.log10(jj * resp ** 2):8.2f} dB"
          f"          {radar.db10(radar.output_sinr(ww, a0, cv)):.4f} dB")
    CHECK_CLOSE(20 * math.log10(resp), 20 * math.log10(abs(np.vdot(a0, aj)) / ((1 + jj * N) * s_cf)), 1e-6,
                "null at JNR %g" % jdb)
print("  jammer angle   uniform response   MVDR SINR")
for jd in (20.0, 10.0, 5.0, 3.0, 1.0, 0.5):
    v = radar.ula_steering_vector(N, D, math.radians(jd))
    cv = radar.interference_covariance(N, D, math.radians(jd), jnr)
    ww = radar.mvdr_weights(cv, a0)
    s_num = radar.output_sinr(ww, a0, cv)
    s_cf = N - J * abs(np.vdot(a0, v)) ** 2 / (1 + J * N)
    print(f"  {jd:5.1f} deg      {20 * math.log10(abs(np.vdot(a0, v)) / N):7.2f} dB         "
          f"{radar.db10(s_num):7.2f} dB")
    CHECK_CLOSE(s_num, s_cf, 1e-6, "SINR closed form at %g deg" % jd)
s_lim = N / (1 + J * N)
print(f"  jammer exactly in the look direction: SINR N/(1 + J N) = {radar.db10(s_lim):.2f} dB")
CHECK_CLOSE(N - J * N ** 2 / (1 + J * N), s_lim, 1e-12, "mainlobe limit")

example("10.28", "Sample-matrix inversion with 32 snapshots")
rng = np.random.default_rng(10)
trials, k = 2000, 2 * N
chol = np.linalg.cholesky(cov)
xs = (rng.standard_normal((trials, k, N)) + 1j * rng.standard_normal((trials, k, N))) / math.sqrt(2)
xs = xs @ chol.T
rhat = np.einsum("tki,tkj->tij", xs, xs.conj()) / k
wh = np.linalg.solve(rhat, np.broadcast_to(a0, (trials, N))[..., None])[..., 0]
num = np.abs(np.einsum("ti,i->t", wh.conj(), a0)) ** 2
den = np.real(np.einsum("ti,ij,tj->t", wh.conj(), cov, wh))
rho = num / den / sinr
a_b, b_b = k + 2 - N, N - 1
se = math.sqrt(a_b * b_b / ((a_b + b_b) ** 2 * (a_b + b_b + 1)) / trials)
nulls = np.array([abs(np.vdot(wh[t] / np.vdot(wh[t], a0).conj(), aj)) for t in range(trials)])
print(f"K = 2N = {k} snapshots, {trials} trials:")
print(f"  mean SINR ratio {rho.mean():.4f} = {radar.db10(rho.mean()):.2f} dB "
      f"(RMB (K + 2 - N)/(K + 1) = {radar.smi_mean_sinr_loss(N, k):.4f})")
print(f"  10th and 90th percentiles of rho: {np.percentile(rho, 10):.3f}, {np.percentile(rho, 90):.3f} "
      f"(Beta: {stats.beta.ppf(0.1, a_b, b_b):.3f}, {stats.beta.ppf(0.9, a_b, b_b):.3f})")
print(f"  median response at 20 deg {20 * math.log10(np.median(nulls)):.1f} dB (exact R: {null_db:.1f} dB)")
CHECK_CLOSE(rho.mean(), radar.smi_mean_sinr_loss(N, k), 3 * se, "SMI mean vs RMB (3 s.e.)")
CHECK_CLOSE(radar.smi_mean_sinr_loss(N, k), 18 / 33, 1e-15, "18/33")
CHECK(abs(np.percentile(rho, 10) - stats.beta.ppf(0.1, a_b, b_b)) < 0.02, "10th percentile vs Beta")
CHECK(abs(np.percentile(rho, 90) - stats.beta.ppf(0.9, a_b, b_b)) < 0.02, "90th percentile vs Beta")
CHECK(np.median(nulls) > 10 ** (null_db / 20) * 100, "estimated nulls far shallower than exact")
ks_p = stats.kstest(rho, stats.beta(a_b, b_b).cdf).pvalue
CHECK(ks_p > 0.01, "rho ~ Beta(K+2-N, N-1): KS p = %.3f", ks_p)

example("10.29", "How many snapshots?")
print("  K       mean rho   mean loss   std of rho")
for kk in (16, 29, 32, 48, 64, 160):
    m = radar.smi_mean_sinr_loss(N, kk)
    aa, bb = kk + 2 - N, N - 1
    sd = math.sqrt(aa * bb / ((aa + bb) ** 2 * (aa + bb + 1)))
    print(f"  {kk:4d}    {m:.4f}     {-radar.db10(m):5.2f} dB    {sd:.4f}")
    CHECK_CLOSE(m, stats.beta(aa, bb).mean(), 1e-12, "RMB mean = Beta mean at K = %d" % kk)
    CHECK_CLOSE(sd, stats.beta(aa, bb).std(), 1e-12, "Beta std at K = %d" % kk)
CHECK_CLOSE(radar.smi_mean_sinr_loss(N, 2 * N - 3), 0.5, 1e-15, "K = 2N - 3 loses exactly 3.01 dB")
CHECK_CLOSE(radar.smi_mean_sinr_loss(N, N), 2 / (N + 1), 1e-15, "K = N: 2/(N + 1)")
k_half = optimize.brentq(lambda kk: -radar.db10(radar.smi_mean_sinr_loss(N, kk)) - 3.0103 / 2, N, 10 * N)
loss_4n = -radar.db10(radar.smi_mean_sinr_loss(N, 4 * N))
print(f"half of the 3.01 dB mean loss (1.505 dB) at K = {k_half:.1f} = {k_half / N:.2f} N; at K = 4N the loss is {loss_4n:.2f} dB")
CHECK_CLOSE(k_half, 50.2, 0.1, "halving the 3 dB loss takes K = 50.2, about 3N")
CHECK_CLOSE(loss_4n, 1.14, 0.005, "K = 4N leaves 1.14 dB")

# ============================================================================
#  Exercise answers (checked, not quoted)
# ============================================================================
print("\n--- Exercise answers")

# 10.1 phase step for 77 GHz, d = lambda/2, 10 deg
st = 180 * math.sin(math.radians(10))
print(f"10.1  phase step at 10 deg, lambda/2: {st:.2f} deg; 77 GHz lambda {float(radar.wavelength(77e9)) * 1e3:.4f} mm")
CHECK_CLOSE(st, 31.256671980047, 1e-9, "Ex 10.1")
# 10.2 at -30 deg with beam at 30: psi = -pi -> |AF| = |sin(8 pi... )|
v = abs(dirichlet(-math.pi, N))
print(f"10.2  |AF| for a wave from -30 deg, beam at 30 deg: {v:.1e}")
CHECK(v < 1e-12, "Ex 10.2 null")
# 10.4 imaginary part / other
# 10.5 nulls for N = 16, d = lambda/2 broadside: sin = k/8, number of nulls in visible space
nulls_vis = [kk for kk in range(-16, 17) if kk % 16 != 0 and abs(kk / 8) <= 1]
print(f"10.4  nulls at sin(theta) = k/8, k = +-1 .. +-8 with k != 0: {len(nulls_vis)} nulls in visible space")
CHECK(len(nulls_vis) == 16, "Ex 10.5: 16 nulls (k = +-1..+-8)")
# 10.7 squint at 45 deg, 5 %
sq = math.asin(math.sin(math.radians(45)) / 1.05)
print(f"10.5  squint at 45 deg, f = 1.05 f0: beam at {deg(sq):.3f} deg ({deg(sq) - 45:+.3f}); "
      f"linear rule {math.degrees(-0.05 * math.tan(math.radians(45))):+.3f}")
CHECK_CLOSE(math.sin(sq) * 1.05, math.sqrt(0.5), 1e-12, "Ex 10.7")
# 10.8 TTD at 30 deg 16 elements X-band: max delay
dmax_ttd = (N - 1) * D * float(radar.wavelength(10e9)) * math.sin(th0) / C
print(f"10.6  true time delay across 16 elements at 30 deg: {dmax_ttd * 1e12:.2f} ps = "
      f"{dmax_ttd * 10e9:.2f} carrier cycles")
CHECK_CLOSE(dmax_ttd * 10e9, 3.75, 1e-9, "Ex 10.8: 15 x 0.25 cycles")
# 10.9 HPBW for N = 64 broadside, d = lambda/2
bw64 = radar.array_beamwidth(np.ones(64), D)
print(f"10.7  N = 64, lambda/2: HPBW {deg(bw64):.4f} deg; 0.886 lambda/(N d) = {math.degrees(0.886 / 32):.4f} deg")
CHECK(abs(deg(bw64) / math.degrees(0.886 / 32) - 1) < 0.001, "Ex 10.9 within 0.1 %")
# 10.10 scan at which the beam is twice as wide: cos = 1/2 -> 60 deg (rule)
print("10.8  rule doubles the beam at cos th0 = 1/2: 60 deg; exact ratio there "
      f"{radar.array_beamwidth(UNI, D, t60) / bw_u:.3f}")
CHECK_CLOSE(radar.array_beamwidth(UNI, D, t60) / bw_u, 2.043, 1e-3, "Ex 10.10")
# 10.12 cos^1.5 two-way at 60
tw = -2 * float(radar.scan_loss_db(t60, 1.5))
print(f"10.9  cos^1.5 element at 60 deg: two-way scan loss {tw:.2f} dB; range factor {10 ** (-tw / 40):.4f}")
CHECK_CLOSE(tw, 30 * math.log10(2), 1e-12, "Ex 10.12")
CHECK_CLOSE(10 ** (-tw / 40), 0.5 ** 0.75, 1e-12, "Ex 10.12 range")
r60b = float(radar.max_detection_range(req, **dict(rdr, gain_db=40.0 + float(radar.scan_loss_db(t60, 1.5)))))
print(f"      Example 10.13 radar at 60 deg with cos^1.5 elements: R_max = {r60b / 1e3:.1f} km")
CHECK_CLOSE(r60b, r0 * 0.5 ** 0.75, 1e-9, "Ex 10.12: 165.89 km x 0.5946")
# 10.13 range at 45 deg for cos element: sqrt(cos 45) = 0.8409
print(f"10.10 scan at which R_max falls to 90 %: cos th0 = 0.81 -> {math.degrees(math.acos(0.81)):.2f} deg")
CHECK_CLOSE(math.degrees(math.acos(0.81)), 35.90, 1e-3, "Ex 10.13")
# 10.14 0.6 lambda limit
lim6 = radar.max_scan_without_grating_lobes(0.6)
print(f"10.11 d = 0.6 lambda: scan limit {deg(lim6):.2f} deg")
CHECK_CLOSE(lim6, math.asin(2 / 3), 1e-12, "Ex 10.14")
# 10.15 77 GHz radar +-60 deg: spacing
dl77 = 1 / (1 + math.sin(math.radians(60)))
print(f"10.12 +-60 deg scan: d <= {dl77:.4f} lambda = {dl77 * float(radar.wavelength(77e9)) * 1e3:.3f} mm at 77 GHz")
CHECK_CLOSE(dl77, 2 / (2 + math.sqrt(3)), 1e-12, "Ex 10.15")
# 10.16 d = lambda at broadside: lobes at +-90
gl = radar.grating_lobe_directions(1.0, 0.0)
print(f"10.13 d = lambda, broadside: grating lobes at {', '.join(f'{deg(x):.0f}' for x in gl)} deg")
CHECK(len(gl) == 2 and abs(abs(deg(gl[0])) - 90) < 1e-6, "Ex 10.16")
# 10.17 two-way sidelobe with Taylor -30: -60 dB; 1000 m^2 -> 0.001 m^2
print(f"10.14 Taylor two-way sidelobe {2 * sl_t:.2f} dB: the ship echoes like "
      f"{1000 * 10 ** (2 * sl_t / 10):.5f} m^2")
CHECK(1000 * 10 ** (2 * sl_t / 10) < 1.1e-3, "Ex 10.18")
uu = np.linspace(0.0, 1.0, 200001)
prod = np.abs(radar.array_factor(np.arcsin(uu), UNI, D) * radar.array_factor(np.arcsin(uu), tay, D))
i0 = np.argmax(np.diff(prod) > 0)
ipk = i0 + np.argmax(prod[i0:])
res = optimize.minimize_scalar(lambda x: -abs(af_by_hand(math.asin(x), UNI, D) * af_by_hand(math.asin(x), tay, D)),
                               bounds=(uu[ipk] - 0.001, uu[ipk] + 0.001), method="bounded", options={"xatol": 1e-12})
rx_only = 20 * math.log10(-res.fun)
print(f"10.14 uniform transmit, Taylor receive: two-way peak sidelobe {rx_only:.2f} dB at sin(theta) = {res.x:.4f}, "
      f"just past the uniform first null 0.125; ship {1000 * 10 ** (rx_only / 10):.2f} m^2")
CHECK_CLOSE(rx_only, 20 * math.log10(prod[ipk]), 1e-4, "Ex 10.18 receive-only two-way sidelobe, grid vs refined")
CHECK(rx_only > -13.15 - 30.01 + 5, "Ex 10.18: far above the naive sum of sidelobe levels")
# 10.18 Hamming efficiency closed form for large N: 0.54^2/(0.54^2 + 0.46^2/2)
eh = 0.54 ** 2 / (0.54 ** 2 + 0.46 ** 2 / 2)
print(f"10.15 Hamming large-N efficiency 0.54^2/(0.54^2 + 0.23^2 x 2) = {eh:.4f} = {-radar.db10(eh):.2f} dB; "
      f"N = 16 (np.hamming): {radar.array_taper_efficiency(np.hamming(N)):.4f}")
big = np.hamming(4001)
CHECK_CLOSE(radar.array_taper_efficiency(big), eh, 2e-3, "Ex 10.18 large N")
# 10.20 THEORY ex 2: 1 deg
r1 = radar.monopulse_ratio(math.radians(1.0), N, D)
print(f"10.16 Delta/Sigma at 1 deg: {r1.imag:.4f} i; recovered {deg(radar.monopulse_angle(r1, N, D)):.6f} deg")
CHECK_CLOSE(r1.imag, math.tan(N * math.pi * math.sin(math.radians(1)) / 4), 1e-12, "Ex 10.20")
CHECK_CLOSE(deg(radar.monopulse_angle(r1, N, D)), 1.0, 1e-9, "Ex 10.20 inversion")
# 10.21 accuracy needed SNR for 0.1 deg
need = (4 / (N * 2 * math.pi * D * math.radians(0.1))) ** 2 / 2
print(f"10.17 sum-channel SNR for 0.1 deg rms at boresight: {need:.1f} = {radar.db10(need):.2f} dB")
CHECK_CLOSE(need, (2 / (math.pi * N * D * math.radians(0.1))) ** 2 / 2, 1e-9, "Ex 10.21: (2/(pi N d sigma))^2/2")
# 10.23 eigenvalue with two jammers? skip; 10.24 uniform SINR if jammer at a null
ang_null = math.asin(2 / 16 * 2)       # second null sin = 2/8
v_null = radar.ula_steering_vector(N, D, ang_null)
cvn = radar.interference_covariance(N, D, ang_null, jnr)
print(f"10.20 jammer on the uniform beam's null at {deg(ang_null):.3f} deg: uniform SINR "
      f"{radar.db10(radar.output_sinr(a0 / N, a0, cvn)):.4f} dB")
CHECK_CLOSE(radar.output_sinr(a0 / N, a0, cvn), N, 1e-9, "Ex 10.24")
# 10.25 MVDR with no jammer reduces to uniform
wq = radar.mvdr_weights(np.eye(N, dtype=complex), a0)
print(f"10.21 MVDR with R = I: max |w - a/N| = {np.max(np.abs(wq - a0 / N)):.1e}")
CHECK(np.max(np.abs(wq - a0 / N)) < 1e-14, "Ex 10.25")
# 10.27 two jammers: SINR with jammers at 20 and -35 deg
cv2 = radar.interference_covariance(N, D, np.radians([20.0, -35.0]), [40.0, 40.0])
w2 = radar.mvdr_weights(cv2, a0)
ev2 = np.linalg.eigvalsh(cv2)
print(f"10.23 two 40 dB jammers (20, -35 deg): eigenvalues above 1: {np.sum(ev2 > 1.5)}; "
      f"MVDR SINR {radar.db10(radar.output_sinr(w2, a0, cv2)):.4f} dB; "
      f"responses {20 * math.log10(abs(np.vdot(w2, aj))):.1f}, "
      f"{20 * math.log10(abs(np.vdot(w2, radar.ula_steering_vector(N, D, math.radians(-35))))):.1f} dB")
CHECK(np.sum(ev2 > 1.5) == 2, "Ex 10.27 two large eigenvalues")
CHECK(radar.db10(radar.output_sinr(w2, a0, cv2)) > 11.9, "Ex 10.27 SINR near 12 dB")
# 10.28 K for 1 dB
kmin = next(kk for kk in range(N, 1000) if radar.smi_mean_sinr_loss(N, kk) >= 10 ** -0.1)
print(f"10.24 K for a mean SMI loss of at most 1 dB with N = 16: {kmin} = {kmin / N:.1f} N")
CHECK(kmin == math.ceil((N - 2 + 10 ** -0.1) / (1 - 10 ** -0.1)), "Ex 10.28 K = 72")
CHECK(kmin == 72, "Ex 10.28 72")
# 10.29 large-N K = 2N rule
for nn in (16, 100, 1000):
    print(f"10.25 N = {nn}: K = 2N mean ratio {radar.smi_mean_sinr_loss(nn, 2 * nn):.4f} = "
          f"{radar.db10(radar.smi_mean_sinr_loss(nn, 2 * nn)):.2f} dB")
CHECK_CLOSE(radar.smi_mean_sinr_loss(1000, 2000), 1002 / 2001, 1e-15, "Ex 10.29")

sys.exit(book_finish(10))
