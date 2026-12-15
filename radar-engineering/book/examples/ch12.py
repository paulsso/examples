"""ch12.py - the worked examples of Chapter 12, FMCW Radar and Synthetic Aperture Radar.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form, a second method or a hand computation.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import radar

C = radar.C_LIGHT



# --- The course's first versions of the velocity axis (radar.py now uses the sweep-centre wavelength)
def first_version_fmcw_max_velocity(carrier, chirp_period):
    """Maximum unambiguous range rate (m/s), ±λ/(4 T_r), of a chirp sequence
    with carrier frequency (Hz) and chirp repetition period T_r (s)."""
    return radar.wavelength(carrier) / (4.0 * chirp_period)


def first_version_fmcw_velocity_resolution(carrier, chirp_period, n_chirps):
    """Range-rate resolution (m/s) λ/(2 N T_r) of N chirps every T_r (s)."""
    return radar.wavelength(carrier) / (2.0 * n_chirps * chirp_period)


# --- The 77 GHz chirp sequence of the worked example ---------------------------------
FC, BW, TC, NS, NCH, TR = 77e9, 4e9, 51.2e-6, 512, 128, 60e-6
LAM = float(radar.wavelength(FC))
FS = NS / TC
K = BW / TC
DR = float(radar.fmcw_range_resolution(BW))
VMAX = float(first_version_fmcw_max_velocity(FC, TR))          # carrier wavelength (first version)
DV = float(first_version_fmcw_velocity_resolution(FC, TR, NCH))
VMAX_C = float(radar.fmcw_max_velocity(FC, BW, TR))            # sweep-centre wavelength (radar.py now)
DV_C = float(radar.fmcw_velocity_resolution(FC, BW, TR, NCH))

# --- The L-band strip map of the worked example ---------------------------------------
FC_S, V, PRF, BR, TAU, FS_S = 1.25e9, 100.0, 200.0, 100e6, 2e-6, 120e6
LAM_S = float(radar.wavelength(FC_S))
M_AZ, N_RG, R_NEAR = 1024, 512, 2900.0
DRG = C / (2 * FS_S)
TARGETS = np.array([[0.0, R_NEAR + 80 * DRG, 1.0],
                    [25.0, R_NEAR + 64 * DRG, 1.0],
                    [-20.0, R_NEAR + 104 * DRG, 1.0]])
ETA = (np.arange(M_AZ) - M_AZ / 2) / PRF


def CHECK_ABS(got, want, tol, msg):  # noqa: N802
    """|got - want| <= tol, an absolute tolerance whatever the size of want."""
    CHECK(math.isfinite(got) and abs(got - want) <= tol, "%s: got %.12g, want %.12g (abs tol %.3g)",
          msg, got, want, tol)


def beat_frequency_measured(line, fs):
    """Mean frequency of a tone from its average sample-to-sample phase advance."""
    return np.angle(np.sum(line[1:] * np.conj(line[:-1]))) / (2 * math.pi) * fs


def upsampled(line, up=16):
    """Band-limited (FFT zero-padding) interpolation of a 1-D complex line, |.|."""
    n = len(line)
    s = np.fft.fft(line)
    pad = np.zeros(n * up, dtype=complex)
    pad[: n // 2] = s[: n // 2]
    pad[-(n - n // 2):] = s[n // 2:]
    return np.abs(np.fft.ifft(pad))


def peak_position(line, lo, hi, up=16):
    """Sub-sample position of the largest peak of |line| between samples lo and hi."""
    y = upsampled(line, up)
    j = lo * up + int(np.argmax(y[lo * up: hi * up]))
    a, b, c = y[j - 1], y[j], y[j + 1]
    return (j + 0.5 * (a - c) / (a - 2 * b + c)) / up


def spectrum_metrics(x, pad=64):
    """Peak sidelobe (dB) and -3 dB width (in DFT bins of len(x)) of |FFT(x)|."""
    n = len(x)
    p = np.abs(np.fft.fft(x, n * pad)) ** 2
    p /= p.max()
    i = int(np.argmax(p))
    lo = i
    while p[lo - 1] < p[lo]:
        lo -= 1
    hi = i
    while p[(hi + 1) % len(p)] < p[hi]:
        hi += 1
    side = np.concatenate([p[:lo + 1], p[hi:]])
    a = i
    while p[a] > 0.5:
        a -= 1
    b = i
    while p[(b + 1) % len(p)] > 0.5:
        b += 1
    b += 1
    left = a + (0.5 - p[a]) / (p[a + 1] - p[a])
    right = b - (0.5 - p[b % len(p)]) / (p[b - 1] - p[b % len(p)])
    return 10 * math.log10(side.max()), (right - left) / pad


def count_peaks(y, frac=0.5):
    """Local maxima of y above frac of its maximum."""
    return [i for i in range(1, len(y) - 1) if y[i] > y[i - 1] and y[i] > y[i + 1] and y[i] > frac * y.max()]


def hann(n):
    """Periodic Hann taper, as radar.range_doppler_map uses."""
    return 0.5 - 0.5 * np.cos(2 * math.pi * np.arange(n) / n)


# =====================================================================================
#  12.1 FMCW: range becomes frequency
# =====================================================================================

example("12.1", "A 77 GHz automotive chirp")
print(f"carrier 77 GHz: lambda = {LAM * 1e3:.4f} mm; sweep {FC / 1e9:.0f} -> {(FC + BW) / 1e9:.0f} GHz "
      f"in T = {TC * 1e6:.1f} us")
print(f"chirp slope k = B/T = {K / 1e12:.4f} MHz/us; {NS} complex samples per chirp -> fs = {FS / 1e6:.1f} MHz")
print(f"chirp period T_r = {TR * 1e6:.0f} us (sweep occupies {TC / TR * 100:.1f} %), {NCH} chirps, "
      f"frame {NCH * TR * 1e3:.2f} ms")
CHECK_CLOSE(LAM, 299792458 / 77e9, 1e-15, "lambda = c/f at 77 GHz")
CHECK_CLOSE(K, 4e9 / 51.2e-6, 1e-12, "slope B/T")
CHECK_CLOSE(K / 1e12, 78.125, 1e-12, "slope 78.125 MHz/us")
CHECK_CLOSE(FS, 10e6, 1e-12, "fs = N_s/T = 10 MHz")
CHECK_CLOSE(NCH * TR, 7.68e-3, 1e-12, "frame time 7.68 ms")

example("12.2", "The beat of a target at 5 m")
tau5 = 2 * 5.0 / C
fb5 = float(radar.fmcw_beat_frequency(5.0, BW, TC))
one = radar.fmcw_chirp_sequence([5.0], [0.0], FC, BW, TC, NS, 1, TR)[0]
fb5_meas = beat_frequency_measured(one, FS)
print(f"delay tau = 2R/c = {tau5 * 1e9:.4f} ns; f_b = k tau = 2RB/(cT) = {fb5 / 1e6:.6f} MHz")
print(f"phase slope of the simulated beat signal: {fb5_meas / 1e6:.6f} MHz")
print(f"cycles of beat in one chirp f_b T = {fb5 * TC:.3f}  (the range FFT bin of the target)")
CHECK_CLOSE(fb5, K * tau5, 1e-9, "f_b = k tau")
CHECK_CLOSE(fb5_meas, fb5, 1e-6, "simulated beat frequency = 2RB/(cT)")
CHECK_CLOSE(fb5 * TC, 5.0 / DR, 1e-12, "f_b T = R / (c/2B)")

example("12.3", "The three phase terms at 5 m")
cyc_c = FC * tau5
cyc_b = K * tau5 * TC
cyc_r = 0.5 * K * tau5 ** 2
print(f"f_c tau      = {cyc_c:10.3f} cycles  (constant over the chirp, changes from chirp to chirp if R moves)")
print(f"k tau T      = {cyc_b:10.3f} cycles  (accumulated over the chirp: the beat tone)")
print(f"k tau^2 / 2  = {cyc_r:10.6f} cycles = {2 * math.pi * cyc_r:.4f} rad  (residual video phase)")
ph = np.unwrap(np.angle(one))
CHECK_CLOSE(ph[0] / (2 * math.pi) % 1.0, (cyc_c - cyc_r) % 1.0, 1e-9, "beat phase at t = 0 is f_c tau - k tau^2/2")
CHECK_CLOSE((ph[-1] - ph[0]) / (2 * math.pi), cyc_b * (NS - 1) / NS, 1e-6, "phase gained over the chirp = f_b T")
CHECK_CLOSE(cyc_r, 4.0 * 5.0 ** 2 * BW / (C ** 2 * TC) / 2 * 1, 1e-9, "k tau^2/2 = 2 R^2 B/(c^2 T)")

# --- 12.1.2 ---------------------------------------------------------------------------

example("12.4", "One FFT bin is one resolution cell")
bin_hz = FS / NS
bin_m = C * FS / (2 * K * NS)
print(f"FFT bin = fs/N_s = 1/T = {bin_hz / 1e3:.4f} kHz")
print(f"range per bin = c fs/(2 k N_s) = {bin_m * 100:.4f} cm;  c/(2B) = {DR * 100:.4f} cm")
print(f"fmcw_range_resolution(4e9) = {float(radar.fmcw_range_resolution(4e9)):.8f} m")
CHECK_CLOSE(bin_hz, 1 / TC, 1e-9, "bin = 1/T")
CHECK_CLOSE(bin_m, C / (2 * BW), 1e-15, "range bin from sampling = c/(2B)")
CHECK_CLOSE(DR, 0.0375, 1e-4, "c/(2B) = 3.75 cm to 0.01 cm")

example("12.5", "Two targets 7.5 cm and 2.5 cm apart")
nfft = 4096
r_axis = np.arange(nfft) * DR * NS / nfft
sel = (r_axis > 4.7) & (r_axis < 5.4)
res_pairs = {}
for sep in (0.075, 0.025):
    pair = radar.fmcw_chirp_sequence([5.0, 5.0 + sep], [0.0, 0.0], FC, BW, TC, NS, 1, TR)[0]
    sp = np.abs(np.fft.fft(pair, nfft))[sel]
    pk = count_peaks(sp)
    dip = sp[pk[0]:pk[-1] + 1].min() / sp.max() if len(pk) == 2 else float("nan")
    res_pairs[sep] = (len(pk), dip)
    txt = f"two peaks, dip between them {dip:.2f} of the peak" if len(pk) == 2 else "one peak"
    print(f"separation {sep * 100:.1f} cm = {sep / DR:.2f} bins: {txt}")
CHECK(res_pairs[0.075][0] == 2 and res_pairs[0.075][1] < 0.5, "7.5 cm (2 bins): resolved, deep dip")
CHECK(res_pairs[0.025][0] == 1, "2.5 cm (0.67 bin): one merged peak")
CHECK_CLOSE(0.075 / DR, 2.0, 0.002, "7.5 cm is 2 bins")

example("12.6", "Rectangular and Hann range profiles")
psl_r, w_r = spectrum_metrics(one)
psl_h, w_h = spectrum_metrics(one * hann(NS))
loss_h = radar.window_snr_loss_db(hann(NS))
print("window        peak sidelobe   -3 dB width        SNR loss")
print(f"rectangular   {psl_r:7.2f} dB     {w_r:.3f} bin = {w_r * DR * 100:.2f} cm   {0.0:.2f} dB")
print(f"Hann          {psl_h:7.2f} dB     {w_h:.3f} bin = {w_h * DR * 100:.2f} cm   {loss_h:.2f} dB")
CHECK_ABS(psl_r, -13.26, 0.01, "rectangular peak sidelobe -13.26 dB")
CHECK_ABS(psl_h, -31.47, 0.01, "Hann peak sidelobe -31.47 dB")
CHECK_CLOSE(w_r, 0.886, 0.002, "rectangular -3 dB width 0.886 bin")
CHECK_ABS(w_h, 1.443, 0.003, "Hann -3 dB width 1.44 bin")
CHECK_CLOSE(loss_h, 10 * math.log10(1.5), 1e-9, "Hann loss = 10 log10(ENBW 1.5)")

# --- 12.1.3 ---------------------------------------------------------------------------

example("12.7", "Sweep bandwidth against beat bandwidth")
print(f"swept bandwidth B = {BW / 1e9:.0f} GHz; ADC rate fs = {FS / 1e6:.0f} MHz; ratio B/fs = {BW / FS:.0f}")
print(f"beat frequencies for 0 ... 19.19 m: 0 ... {float(radar.fmcw_beat_frequency(19.187, BW, TC)) / 1e6:.2f} MHz")
print(f"samples per chirp: stretch {NS}; Nyquist-sampled pulse of the same B and T {BW * TC:.0f}")
CHECK_CLOSE(BW / FS, 400.0, 1e-12, "B/fs = 400")
CHECK_CLOSE(BW * TC, 204800.0, 1e-9, "B T = 204800 samples")
CHECK_CLOSE(BW * TC / NS, BW / FS, 1e-12, "sample saving = B/fs")

example("12.8", "Range span equals samples times resolution")
print("  B (GHz)   c/(2B) (cm)   R_max = fs c T/(2B) (m)   N_s c/(2B) (m)")
for b in (4e9, 2e9, 1e9):
    dr_b = float(radar.fmcw_range_resolution(b))
    rmax_b = FS * C * TC / (2 * b)
    print(f"  {b / 1e9:5.0f}     {dr_b * 100:8.3f}        {rmax_b:9.3f}                 {NS * dr_b:8.3f}")
    CHECK_CLOSE(rmax_b, NS * dr_b, 1e-12, f"R_max = N_s dR at B = {b / 1e9:.0f} GHz")
    CHECK_CLOSE(float(radar.fmcw_beat_frequency(rmax_b, b, TC)), FS, 1e-9, "beat at R_max = fs")

# =====================================================================================
#  12.2 Chirp sequences
# =====================================================================================

example("12.9", "Phase advance from chirp to chirp")
two = radar.fmcw_chirp_sequence([5.0], [2.0], FC, BW, TC, NS, 2, TR)
adv0 = float(np.angle(two[1, 0] * np.conj(two[0, 0])))
pred = 4 * math.pi * 2.0 * TR / LAM
tau_a, tau_b = 2 * 5.0 / C, 2 * (5.0 + 2.0 * TR) / C
exact0 = 2 * math.pi * (FC * (tau_b - tau_a) - 0.5 * K * (tau_b ** 2 - tau_a ** 2))
print(f"range rate +2 m/s (receding), T_r = 60 us: range change per chirp {2.0 * TR * 1e6:.0f} um")
print(f"predicted 4 pi rdot T_r/lambda = {pred:.6f} rad = {math.degrees(pred):.3f} deg")
print(f"simulated advance at fast-time sample 0: {adv0:.6f} rad (difference {adv0 - pred:+.1e} rad: "
      f"the change of k tau^2/2)")
CHECK_ABS(adv0, exact0, 1e-9, "advance = 2 pi (f_c dtau - k d(tau^2)/2)")
CHECK_ABS(adv0, pred, 2e-5, "chirp-to-chirp phase = 4 pi rdot T_r/lambda")

example("12.10", "The velocity axis of the chirp sequence")
print(f"v_max = lambda/(4 T_r) = +-{VMAX:.4f} m/s;  dv = lambda/(2 N T_r) = {DV:.4f} m/s")
print(f"slow-time sample rate 1/T_r = {1 / TR / 1e3:.4f} kHz; Doppler bin 1/(N T_r) = {1 / (NCH * TR):.4f} Hz")
print(f"phase per chirp at v_max = {4 * math.pi * VMAX * TR / LAM / math.pi:.6f} pi rad; {NCH} bins x dv = {NCH * DV:.3f} m/s = 2 v_max")
CHECK_CLOSE(4 * math.pi * VMAX * TR / LAM, math.pi, 1e-12, "phase per chirp at v_max = pi")
CHECK_CLOSE(1 / (NCH * TR), 2 * DV / LAM, 1e-9, "Doppler bin = 2 dv/lambda")
CHECK_CLOSE(NCH * DV, 2 * VMAX, 1e-12, "N dv = 2 v_max")
v_true = float(radar.wavelength(FC + BW / 2)) / (4 * TR)
print(f"with the sweep-centre wavelength ({(FC + BW / 2) / 1e9:.0f} GHz) the true span is +-{v_true:.2f} m/s = +-{v_true * 3.6:.0f} km/h")
CHECK_CLOSE(v_true, 15.81, 0.005, "true unambiguous span +-15.81 m/s")
CHECK_CLOSE(v_true * 3.6, 57, 0.5, "+-57 km/h")
print(f"radar.py now (centre wavelength): v_max = +-{VMAX_C:.3f} m/s, dv = {DV_C:.4f} m/s")
CHECK_CLOSE(VMAX_C, v_true, 1e-12, "radar.fmcw_max_velocity uses the centre wavelength")
CHECK_ABS(VMAX_C, 15.812, 0.0005, "radar.py v_max = 15.812 m/s")
CHECK_ABS(DV_C, 0.2471, 0.00005, "radar.py dv = 0.2471 m/s")
CHECK_CLOSE(NCH * DV_C, 2 * VMAX_C, 1e-12, "radar.py: N dv = 2 v_max")

example("12.11", "The range-Doppler map of two targets")
truth = ((5.0, 2.0, 1.0), (12.3, -4.5, 0.5))
beat = radar.fmcw_chirp_sequence([t[0] for t in truth], [t[1] for t in truth], FC, BW, TC, NS, NCH, TR,
                                 [t[2] for t in truth])
rdm = np.abs(radar.fmcw_range_doppler_map(beat)) ** 2
work = rdm.copy()
found = []
for _ in truth:
    iv, ir = np.unravel_index(np.argmax(work), work.shape)
    found.append((ir, iv - NCH // 2, work[iv, ir]))
    work[max(iv - 4, 0): iv + 5, max(ir - 4, 0): ir + 5] = 0
print("peak   bin (range, rate)   range (m)   rate (m/s)   truth at mid-frame")
for (ir, iv, pw), (r0, v0, a0) in zip(found, truth):
    r_mid = r0 + v0 * NCH * TR / 2
    print(f"       ({ir:3d}, {iv:+3d})          {ir * DR:7.3f}     {iv * DV:+7.3f}      {r_mid:.3f} m, {v0:+.1f} m/s")
    CHECK(abs(ir * DR - r_mid) <= DR and abs(iv * DV - v0) <= DV, "target within one range and one rate bin")
print("on radar.py's centre-wavelength axis the rates read "
      + " and ".join(f"{iv * DV_C:+.3f}" for _, iv, _ in found) + " m/s")
for (ir, iv, pw), (r0, v0, a0) in zip(found, truth):
    CHECK(abs(iv * DV_C - v0) < abs(iv * DV - v0), "the centre-wavelength axis is closer to the truth")

# --- 12.2.2 ---------------------------------------------------------------------------

example("12.12", "Range-Doppler coupling")
print("  rdot (m/s)   Doppler 2 rdot/lambda   in range bins 1/T   apparent range shift")
for vv in (2.0, 4.5, VMAX):
    fd = 2 * vv / LAM
    print(f"  {vv:8.3f}       {fd / 1e3:7.3f} kHz           {fd * TC:5.3f}            {fd * C / (2 * K) * 1e3:6.3f} mm")
    CHECK_CLOSE(fd * C / (2 * K), vv * TC * FC / BW, 1e-12, "coupling shift = rdot T f_c / B")
CHECK_CLOSE(2 * VMAX / LAM * TC, TC / (2 * TR), 1e-12, "at v_max the shift is T/(2 T_r) bin")

example("12.13", "Range walk inside one chirp")
one_v = radar.fmcw_chirp_sequence([5.0], [VMAX], FC, BW, TC, NS, 1, TR)[0]
shift = beat_frequency_measured(one_v, FS) - fb5_meas
dop = 2 * VMAX / LAM
walk = 2 * VMAX * BW / C
print(f"target at 5 m with rdot = v_max = {VMAX:.3f} m/s: beat moves by {shift:.3f} Hz")
print(f"Doppler 2 rdot/lambda = {dop:.3f} Hz, range walk in the chirp 2 rdot B/c = {walk:.3f} Hz, "
      f"sum {dop + walk:.3f} Hz")
CHECK_CLOSE(shift, dop + walk, 1e-3, "beat shift = Doppler + range walk (0.1 %)")
CHECK_CLOSE(walk / dop, BW / FC, 1e-12, "walk/Doppler = B/f_c")

example("12.14", "Range migration over the frame")


def frame_peak(vv, up=8):
    b = radar.fmcw_chirp_sequence([5.0], [vv], FC, BW, TC, NS, NCH, TR)
    return np.abs(np.fft.fft(np.fft.fft(b, NS * up, axis=1), NCH * up, axis=0)).max() / (NS * NCH)


def sinc_average_db(d):
    x = np.linspace(-d / 2, d / 2, 20001)
    return 20 * math.log10(np.trapezoid(np.sinc(x), x) / d)


print("  rdot (m/s)   walk rdot N T_r   in bins   peak loss (sim)   model: mean of sinc over the walk")
for vv in (2.0, 4.5, 10.0):
    d = vv * NCH * TR / DR
    sim = 20 * math.log10(frame_peak(vv))
    mod = sinc_average_db(d)
    print(f"  {vv:6.1f}        {vv * NCH * TR * 100:6.3f} cm       {d:5.2f}      {sim:6.2f} dB          {mod:6.2f} dB")
    CHECK_ABS(sim, mod, 0.1, f"migration loss at {vv} m/s matches the sinc-average model (0.1 dB)")
CHECK_ABS(DR / (NCH * TR), 4.879, 0.001, "walk below one cell needs rdot < dR/(N T_r) = 4.88 m/s")

example("12.15", "Which wavelength sets the velocity scale")
seq = radar.fmcw_chirp_sequence([5.0], [2.0], FC, BW, TC, NS, NCH, TR)
rp = np.fft.fft(seq, axis=1)
irp = int(np.argmax(np.abs(rp[0])))
adv_last = float(np.angle(seq[1, -1] * np.conj(seq[0, -1])))
adv_bin = float(np.angle(np.sum(rp[1:, irp] * np.conj(rp[:-1, irp]))))
f_mid = FC + BW / 2
print(f"phase per chirp for rdot = 2 m/s: first sample {adv0:.5f} rad, last sample {adv_last:.5f} rad, "
      f"range-FFT bin {adv_bin:.5f} rad")
print(f"rate read with lambda(77 GHz): {adv_bin * LAM / (4 * math.pi * TR):.4f} m/s; "
      f"ratio to truth {adv_bin * LAM / (4 * math.pi * TR) / 2.0:.5f}; (f_c + B/2)/f_c = {f_mid / FC:.5f}")
print(f"unambiguous rate with the centre wavelength lambda(79 GHz)/(4 T_r) = +-{C / f_mid / (4 * TR):.3f} m/s")
t_l = (NS - 1) / FS
ta, tb = 2 * (5.0 + 2.0 * t_l) / C, 2 * (5.0 + 2.0 * (TR + t_l)) / C
CHECK_ABS(adv_last, 2 * math.pi * ((FC + K * t_l) * (tb - ta) - 0.5 * K * (tb ** 2 - ta ** 2)), 1e-9,
          "last-sample advance uses f_c + k t")
CHECK_ABS(adv_last / adv0, (FC + K * t_l) / FC, 1e-4, "advance grows with the instantaneous frequency")
CHECK_CLOSE(adv_bin * LAM / (4 * math.pi * TR) / 2.0, f_mid / FC, 2e-4, "FFT-bin rate scaled by (f_c + B/2)/f_c")
CHECK_ABS(C / f_mid / (4 * TR), 15.812, 0.001, "v_max at the centre frequency")

# =====================================================================================
#  12.3 SAR resolution
# =====================================================================================

example("12.16", "The L-band strip map")
print(f"lambda = c/1.25 GHz = {LAM_S:.4f} m;  v = {V:.0f} m/s, PRF = {PRF:.0f} Hz -> {V / PRF:.2f} m of track per pulse")
print(f"range pulse: B = {BR / 1e6:.0f} MHz, {TAU * 1e6:.0f} us, B tau = {BR * TAU:.0f}; sampled at {FS_S / 1e6:.0f} MHz "
      f"-> {TAU * FS_S:.0f} samples per pulse")
print(f"range sample c/(2 fs) = {DRG:.4f} m; range resolution c/(2B) = {C / (2 * BR):.4f} m")
print(f"{M_AZ} pulses = {M_AZ * V / PRF:.0f} m of track; {N_RG} range samples = {N_RG * DRG:.1f} m of slant range from {R_NEAR:.0f} m")
CHECK_CLOSE(LAM_S, 0.2398, 1e-4, "L-band wavelength")
CHECK_CLOSE(DRG, 1.2491, 1e-4, "range sample")
CHECK_CLOSE(C / (2 * BR), 1.4990, 1e-4, "range resolution c/(2B)")
CHECK_CLOSE(TAU * FS_S, 240.0, 1e-9, "240 samples per pulse")

example("12.17", "The real beam's footprint")
print("  antenna     range     footprint lambda R/D")
for (lab, lam_, r_, d_) in (("L band, D = 2 m", LAM_S, 3000.0, 2.0), ("L band, D = 2 m", LAM_S, 10000.0, 2.0),
                            ("L band, D = 4 m", LAM_S, 3000.0, 4.0), ("X band, D = 4.8 m", C / 9.6e9, 600e3, 4.8)):
    fp = radar.sar_aperture_length(lam_, r_, d_)
    print(f"  {lab:18s} {r_ / 1e3:6.0f} km   {fp:9.1f} m")
    CHECK_CLOSE(fp, lam_ * r_ / d_, 1e-12, "footprint = lambda R / D")
CHECK_ABS(radar.sar_aperture_length(LAM_S, 3000.0, 2.0), 359.8, 0.05, "360 m at 3 km")

example("12.18", "The synthetic aperture and the illuminated pulses")
print("     D     L = lambda R/D   B_d = 2v/D   D/2     0.886 D/2   migration   lit pulses x v/PRF   2 R0 tan(phi)")
r0 = TARGETS[0, 1]
for dd in (2.0, 4.0):
    ll = radar.sar_aperture_length(LAM_S, 3000.0, dd)
    mig = float(radar.sar_range_migration(LAM_S, 3000.0, dd))
    lit = np.any(radar.sar_raw_data(TARGETS[:1], FC_S, V, PRF, M_AZ, dd, BR, TAU, FS_S, R_NEAR, 260) != 0, axis=1)
    sphi = LAM_S / (2 * dd)
    exact = 2 * r0 * sphi / math.sqrt(1 - sphi ** 2)
    print(f"   {dd:3.0f} m     {ll:7.1f} m       {radar.sar_doppler_bandwidth(V, dd):5.1f} Hz   "
          f"{radar.sar_azimuth_resolution(dd):.1f} m   {0.886 * dd / 2:.3f} m     {mig:.3f} m      "
          f"{lit.sum():4d} x 0.5 = {lit.sum() * V / PRF:5.1f} m      {exact:6.2f} m")
    CHECK_CLOSE(mig, ll ** 2 / (8 * 3000.0), 0.002, "migration = L^2/(8R) (0.2 %)")
    CHECK_CLOSE(V / radar.sar_doppler_bandwidth(V, dd), radar.sar_azimuth_resolution(dd), 1e-12, "v/B_d = D/2")
    CHECK(abs(lit.sum() * V / PRF - exact) <= V / PRF, "lit track within one pulse spacing of 2 R0 tan(phi)")
    CHECK_ABS(ll, lit.sum() * V / PRF, 1.0, "L vs lit pulses (1 m)")

# --- 12.3.2 ---------------------------------------------------------------------------

example("12.19", "The hyperbolic range history")
eta_e = radar.sar_aperture_length(LAM_S, 3000.0, 2.0) / (2 * V)
r_exact = math.sqrt(3000.0 ** 2 + (V * eta_e) ** 2)
r_par = 3000.0 + V ** 2 * eta_e ** 2 / (2 * 3000.0)
ka = 2 * V ** 2 / (LAM_S * 3000.0)
print(f"R0 = 3 km, aperture edge eta = L/(2v) = {eta_e:.4f} s")
print(f"R(eta) exact {r_exact:.4f} m, parabola R0 + v^2 eta^2/(2 R0) = {r_par:.4f} m")
print(f"two-way phase change 4 pi (R - R0)/lambda = {4 * math.pi * (r_exact - 3000.0) / LAM_S:.1f} rad "
      f"= {2 * (r_exact - 3000.0) / LAM_S:.2f} cycles")
print(f"azimuth FM rate K_a = 2 v^2/(lambda R0) = {ka:.4f} Hz/s")
CHECK_CLOSE(r_exact - 3000.0, float(radar.sar_range_migration(LAM_S, 3000.0, 2.0)), 1e-9, "edge range = migration")
CHECK_CLOSE(r_par - 3000.0, radar.sar_aperture_length(LAM_S, 3000.0, 2.0) ** 2 / (8 * 3000.0), 1e-9,
            "parabola = L^2/(8R)")
CHECK_ABS(ka, 27.797, 0.001, "K_a")

example("12.20", "Doppler bandwidth and the D/2 law")
raw1 = radar.sar_raw_data(TARGETS[:1], FC_S, V, PRF, M_AZ, 2.0, BR, TAU, FS_S, R_NEAR, N_RG)
lit1 = np.nonzero(np.any(raw1 != 0, axis=1))[0]
rc1 = radar.sar_range_compress(raw1, BR, TAU, FS_S)
pk_col = np.argmax(np.abs(rc1), axis=1)
col = rc1[np.arange(M_AZ), pk_col]
inst = np.angle(col[1:] * np.conj(col[:-1])) * PRF / (2 * math.pi)
i_first = lit1[0]
eta_mid = 0.5 * (ETA[i_first] + ETA[i_first + 1])


def doppler_exact(eta):
    """2 v sin(phi)/lambda with sin(phi) = -v eta / R(eta): positive while closing."""
    return -2 * V * (V * eta - TARGETS[0, 0]) / (LAM_S * math.hypot(TARGETS[0, 1], V * eta - TARGETS[0, 0]))


dwell = radar.sar_aperture_length(LAM_S, 3000.0, 2.0) / V
bd = ka * dwell
print(f"dwell L/v = {dwell:.4f} s; B_d = K_a x dwell = {bd:.3f} Hz = 2v/D = {radar.sar_doppler_bandwidth(V, 2.0):.1f} Hz")
print(f"simulated slow-time Doppler: entering the beam {inst[i_first]:+.3f} Hz, at closest approach "
      f"{inst[M_AZ // 2]:+.3f} Hz, leaving {inst[lit1[-1] - 1]:+.3f} Hz")
print(f"time-bandwidth product B_d L/v = {bd * dwell:.1f};  resolution v/B_d = {V / bd:.4f} m")
CHECK_CLOSE(bd, 2 * V / 2.0, 0.002, "K_a L/v = 2v/D")
r_a, r_b = math.hypot(TARGETS[0, 1], V * ETA[i_first]), math.hypot(TARGETS[0, 1], V * ETA[i_first + 1])
CHECK_ABS(inst[i_first], -2 * (r_b - r_a) * PRF / LAM_S, 0.01, "Doppler = -2 dR/(lambda deta) from the geometry")
CHECK_ABS(inst[i_first], doppler_exact(eta_mid), 0.01, "simulated Doppler at the beam edge = 2 v sin(phi)/lambda")
CHECK_ABS(inst[M_AZ // 2], 0.0, 0.1, "zero Doppler at closest approach")
CHECK_CLOSE(abs(inst[i_first]), V / 2.0, 0.005, "beam-edge Doppler near v/D = 50 Hz (0.5 %)")
CHECK(inst[i_first] > 0 > inst[lit1[-1] - 1], "positive Doppler while closing, negative while receding")

# --- 12.3.3 ---------------------------------------------------------------------------

example("12.21", "Resolution against range and wavelength")
print("  radar                          R        real beam lambda R/D   SAR D/2   ratio")
cases = (("L band airborne, D = 2 m", LAM_S, 3e3, 2.0), ("L band airborne, D = 2 m", LAM_S, 10e3, 2.0),
         ("X band airborne, D = 2 m", C / 9.6e9, 10e3, 2.0), ("C band satellite, D = 10 m", 0.0566, 850e3, 10.0),
         ("X band satellite, D = 4.8 m", C / 9.6e9, 600e3, 4.8))
for lab, lam_, r_, d_ in cases:
    real = radar.sar_aperture_length(lam_, r_, d_)
    syn = radar.sar_azimuth_resolution(d_)
    print(f"  {lab:28s} {r_ / 1e3:5.0f} km   {real:10.1f} m           {syn:4.1f} m   {real / syn:7.0f}")
    CHECK_CLOSE(real / syn, 2 * lam_ * r_ / d_ ** 2, 1e-9, "ratio = 2 lambda R / D^2")

example("12.22", "The PRF window")
print("  platform                      v (m/s)   D (m)   PRF_min = 2v/D   c/(2 PRF_min)")
for lab, vv, d_ in (("L band airborne", V, 2.0), ("C band satellite", 7500.0, 10.0)):
    pmin = radar.sar_doppler_bandwidth(vv, d_)
    print(f"  {lab:28s} {vv:7.0f}   {d_:5.1f}     {pmin:7.0f} Hz      {C / (2 * pmin) / 1e3:8.2f} km")
    CHECK_CLOSE(vv / pmin, d_ / 2, 1e-12, "travel per pulse at PRF_min = D/2")
print(f"our airborne PRF {PRF:.0f} Hz: {V / PRF:.2f} m of travel per pulse (<= D/2 = 1 m), "
      f"unambiguous range c/(2 PRF) = {C / (2 * PRF) / 1e3:.1f} km")
CHECK_ABS(C / (2 * 1500.0), 99930.819, 0.01, "satellite unambiguous range 99.93 km")

example("12.23", "The minimum antenna area")
v_sat, lam_sat, r_sat, th = 7500.0, 0.0566, 850e3, math.radians(23.0)
a_min = 4 * v_sat * lam_sat * r_sat * math.tan(th) / C
h_min = a_min / 10.0
el = lam_sat / 1.0
swath_g = r_sat * el / math.cos(th)
print(f"C band satellite: v = {v_sat:.0f} m/s, lambda = {lam_sat * 100:.2f} cm, R = {r_sat / 1e3:.0f} km, "
      f"incidence {math.degrees(th):.0f} deg")
print(f"A_min = 4 v lambda R tan(theta)/c = {a_min:.3f} m^2 -> with D = 10 m, height >= {h_min:.3f} m")
print(f"a 10 m x 1 m antenna: elevation beam {el:.4f} rad, ground swath {swath_g / 1e3:.1f} km, "
      f"slant extent {swath_g * math.sin(th) / 1e3:.1f} km, needs PRF <= {C / (2 * swath_g * math.sin(th)):.0f} Hz "
      f"(>= {2 * v_sat / 10.0:.0f} Hz)")
slant = r_sat * el * math.tan(th)
CHECK_CLOSE(swath_g * math.sin(th), slant, 1e-9, "slant swath = lambda R tan(theta)/H")
CHECK_CLOSE(C / (2 * slant), C / (2 * lam_sat * r_sat * math.tan(th) / 1.0), 1e-9, "PRF_max")
CHECK_CLOSE(a_min, 2.0 * 2 * v_sat * lam_sat * r_sat * math.tan(th) / C, 1e-12, "A_min from PRF_min = PRF_max")
CHECK(10.0 * 1.0 > a_min, "the 10 m^2 antenna clears the bound")

# =====================================================================================
#  12.4 The range-Doppler algorithm
# =====================================================================================

example("12.24", "Simulated strip-map echoes")
raw = radar.sar_raw_data(TARGETS, FC_S, V, PRF, M_AZ, 2.0, BR, TAU, FS_S, R_NEAR, N_RG)
print(f"raw data shape {raw.shape} (pulses, range samples)")
print("  target (x, R0) (m)        first lit pulse   last lit pulse   lit pulses   range sample of R0")
for row in TARGETS:
    r_ = radar.sar_raw_data(row[None, :], FC_S, V, PRF, M_AZ, 2.0, BR, TAU, FS_S, R_NEAR, N_RG)
    lp = np.nonzero(np.any(r_ != 0, axis=1))[0]
    print(f"  ({row[0]:+5.1f}, {row[1]:8.2f})          {lp[0]:4d}             {lp[-1]:4d}            {len(lp):4d}"
          f"         {(row[1] - R_NEAR) / DRG:6.2f}")
    sphi = LAM_S / 4.0
    CHECK_ABS(len(lp) * V / PRF, 2 * row[1] * sphi / math.sqrt(1 - sphi ** 2), V / PRF, "lit track = 2 R0 tan(phi)")
    CHECK_ABS(0.5 * (lp[0] + lp[-1]), row[0] * PRF / V + M_AZ / 2, 0.5, "lit pulses centred on the target's x")
CHECK(np.all(np.abs(raw[np.abs(raw) > 0]) <= 3.0 + 1e-12), "amplitude <= sum of three unit echoes")

example("12.25", "Range compression of one echo")
rep = radar.sar_lfm_replica(BR, TAU, FS_S)
line = M_AZ // 2
ref = radar.fft_correlate(raw1[line], rep)[len(rep) - 1:]
diff = float(np.max(np.abs(ref[:300] - rc1[line][:300])))
irw_rc = radar.impulse_response_width(rc1[line]) * DRG
print(f"replica length {len(rep)} samples; compressed peak {np.abs(rc1[line]).max():.3f} at sample "
      f"{int(np.argmax(np.abs(rc1[line])))}")
print(f"sar_range_compress vs fft_correlate (first 300 lags): max difference "
      f"{'below 1e-12' if diff < 1e-12 else diff}")
print(f"range IRW {irw_rc:.4f} m;  0.886 c/(2B) = {0.886 * C / (2 * BR):.4f} m")
CHECK_CLOSE(np.abs(rc1[line]).max(), TAU * FS_S, 1e-9, "peak = number of samples = tau fs")
CHECK(int(np.argmax(np.abs(rc1[line]))) == 80, "peak at R0's sample")
CHECK(diff < 1e-12, "circular = linear correlation away from the wrap")
CHECK_CLOSE(irw_rc, 0.886 * C / (2 * BR), 0.005, "range IRW = 0.886 c/(2B) (0.5 %)")

example("12.26", "Following the migration curve")
print("  pulse   eta (s)   along-track (m)   predicted (R - R0)/dr   measured peak shift (samples)")
for m in (int(lit1[0]), 242, 332, 422, M_AZ // 2):
    rr = math.hypot(TARGETS[0, 1], V * ETA[m])
    pr = (rr - TARGETS[0, 1]) / DRG
    ms = peak_position(rc1[m], 76, 90) - 80
    print(f"  {m:5d}   {ETA[m]:+6.3f}    {V * ETA[m]:+8.1f}            {pr:6.3f}                  {ms:6.3f}")
    CHECK_ABS(ms, pr, 0.005, "peak follows sqrt(R0^2 + v^2 eta^2) (0.005 sample)")

# --- 12.4.2 ---------------------------------------------------------------------------

example("12.27", "One curve for every target at one range")
rc3 = radar.sar_range_compress(raw, BR, TAU, FS_S)
rd = np.fft.fft(rc3, axis=0)
f_eta = np.fft.fftfreq(M_AZ, 1 / PRF)
print("  f_eta (Hz)   predicted R0(1/D - 1)/dr for x = 0, +25, -20     measured shift (samples)")
for fe in (10, 20, 30, 40):
    k = int(round(fe * M_AZ / PRF))
    dfac = math.sqrt(1 - (LAM_S * f_eta[k] / (2 * V)) ** 2)
    preds, meas = [], []
    for x0, r_0, _ in TARGETS:
        c0 = (r_0 - R_NEAR) / DRG
        preds.append(r_0 * (1 / dfac - 1) / DRG)
        meas.append(peak_position(rd[k], int(c0) - 3, int(c0) + 10) - c0)
    print(f"  {f_eta[k]:7.3f}      " + "  ".join(f"{p:6.3f}" for p in preds) + "          "
          + "  ".join(f"{q:6.3f}" for q in meas))
    for p, q in zip(preds, meas):
        CHECK_ABS(q, p, 0.05, "range-Doppler curve R0/D(f) (0.05 sample)")

example("12.28", "Bulk RCMC at the reference range")
fe = V / 2.0
dfe = math.sqrt(1 - (LAM_S * fe / (2 * V)) ** 2)
sh_ref = 3000.0 * (1 / dfe - 1)
print(f"band edge f_eta = v/D = {fe:.0f} Hz: D(f) = {dfe:.6f}, shift R_ref(1/D - 1) = {sh_ref:.4f} m = {sh_ref / DRG:.3f} samples")
img_rc = radar.sar_range_doppler_image(raw, FC_S, V, PRF, BR, TAU, FS_S, R_NEAR, True, 3000.0)
for x0, r_0, _ in TARGETS:
    err = (r_0 - 3000.0) * (1 / dfe - 1)
    print(f"  target at R0 = {r_0:7.2f} m: residual (R0 - R_ref)(1/D - 1) = {err * 100:+6.2f} cm = {err / DRG:+.4f} samples")
    CHECK(abs(err / DRG) < 0.05, "bulk RCMC residual below 0.05 sample")
CHECK_CLOSE(sh_ref, 3000.0 * (LAM_S / (2 * 2.0)) ** 2 / 2, 0.01, "shift ~ R_ref x^2/2 (1 %)")

example("12.29", "The azimuth matched filter: hyperbola and parabola")
for lab, lam_, r_, vv, d_ in (("L band airborne", LAM_S, 3000.0, V, 2.0), ("C band satellite", 0.0566, 850e3, 7500.0, 10.0)):
    fe = vv / d_
    x = lam_ * fe / (2 * vv)
    exact = 4 * math.pi * r_ * (math.sqrt(1 - x * x) - 1) / lam_
    par = -math.pi * fe ** 2 / (2 * vv ** 2 / (lam_ * r_))
    quart = -math.pi * r_ * x ** 4 / (2 * lam_)
    print(f"  {lab:17s}: at f = v/D = {fe:5.0f} Hz the exact phase {exact:10.3f} rad, parabola -pi f^2/K_a "
          f"{par:10.3f} rad, difference {exact - par:+.4f} rad")
    CHECK_CLOSE(exact - par, quart, 0.01 * abs(quart) + 1e-9, "difference = quartic term -pi R x^4/(2 lambda)")
CHECK_CLOSE(par, -math.pi * 750.0 ** 2 / (2 * 7500.0 ** 2 / (0.0566 * 850e3)), 1e-9, "satellite parabola")

# --- 12.4.3 ---------------------------------------------------------------------------

example("12.30", "Three targets at their own pixels")
print("  target (x, R0) (m)      peak pixel (x, R) (m)    azimuth IRW   range IRW")
for x0, r_0, _ in TARGETS:
    ia, ir = int(round(x0 * PRF / V + M_AZ / 2)), int(round((r_0 - R_NEAR) / DRG))
    sub = np.abs(img_rc[ia - 3: ia + 4, ir - 3: ir + 4])
    pa, pr = np.unravel_index(np.argmax(sub), sub.shape)
    az_w = radar.impulse_response_width(img_rc[:, ir]) * V / PRF
    rg_w = radar.impulse_response_width(img_rc[ia, :]) * DRG
    print(f"  ({x0:+5.1f}, {r_0:7.2f})       ({(ia + pa - 3 - M_AZ / 2) * V / PRF:+5.1f}, "
          f"{R_NEAR + (ir + pr - 3) * DRG:7.2f})          {az_w:.3f} m      {rg_w:.3f} m")
    CHECK(pa == 3 and pr == 3, "imaged at its own pixel")
    CHECK_CLOSE(az_w, 0.886, 0.018, "azimuth IRW = 0.886 D/2 (2 %)")
    CHECK_CLOSE(rg_w, 0.886 * C / (2 * BR), 0.02, "range IRW = 0.886 c/(2B) (2 %)")

example("12.31", "A 4 m antenna blurs the image")
raw4 = radar.sar_raw_data(TARGETS, FC_S, V, PRF, M_AZ, 4.0, BR, TAU, FS_S, R_NEAR, N_RG)
img4 = radar.sar_range_doppler_image(raw4, FC_S, V, PRF, BR, TAU, FS_S, R_NEAR, True, 3000.0)
az4 = [radar.impulse_response_width(img4[:, int(round((r_0 - R_NEAR) / DRG))]) * V / PRF for _, r_0, _ in TARGETS]
az2 = [radar.impulse_response_width(img_rc[:, int(round((r_0 - R_NEAR) / DRG))]) * V / PRF for _, r_0, _ in TARGETS]
print("  R0 (m)      azimuth IRW D = 2 m   D = 4 m   ratio")
for (_, r_0, _), a2, a4 in zip(TARGETS, az2, az4):
    print(f"  {r_0:7.2f}        {a2:.3f} m         {a4:.3f} m   {a4 / a2:.3f}")
    CHECK_CLOSE(a4, 1.772, 0.02, "D = 4 m azimuth IRW = 0.886 D/2 (2 %)")
    CHECK_CLOSE(a4 / a2, 2.0, 0.02, "doubling D doubles the width (1 %)")
peak2, peak4 = np.abs(img_rc[M_AZ // 2, 80]), np.abs(img4[M_AZ // 2, 80])
n2 = int(np.any(raw1 != 0, axis=1).sum())
n4 = lit4 = int(np.any(radar.sar_raw_data(TARGETS[:1], FC_S, V, PRF, M_AZ, 4.0, BR, TAU, FS_S, R_NEAR, 260) != 0,
                       axis=1).sum())
pred_db = 10 * math.log10(n4 * radar.sar_doppler_bandwidth(V, 4.0) / (n2 * radar.sar_doppler_bandwidth(V, 2.0)))
print(f"peak amplitude D = 4 m relative to D = 2 m: {20 * math.log10(peak4 / peak2):+.2f} dB; "
      f"energy {n4}/{n2} pulses and width x 2: 10 log10(N_4 B_4/(N_2 B_2)) = {pred_db:+.2f} dB")
CHECK_ABS(20 * math.log10(peak4 / peak2), pred_db, 0.1, "peak^2 x width = energy (0.1 dB)")
band_db = 10 * math.log10(radar.sar_doppler_bandwidth(V, 2.0) / radar.sar_doppler_bandwidth(V, 4.0))
print(f"Doppler band 2v/D: D = 4 m keeps half the noise of D = 2 m, {band_db:.2f} dB")
CHECK_CLOSE(band_db, 3.01, 0.005, "halving the Doppler band halves the noise: 3.01 dB")

example("12.32", "Skipping range-cell-migration correction")
img_nc = radar.sar_range_doppler_image(raw, FC_S, V, PRF, BR, TAU, FS_S, R_NEAR, False, 3000.0)
loss = 20 * math.log10(np.abs(img_nc).max() / np.abs(img_rc).max())
ia = M_AZ // 2
az_nc = radar.impulse_response_width(img_nc[:, int(np.argmax(np.abs(img_nc[ia])))]) * V / PRF
mig_bins = float(radar.sar_range_migration(LAM_S, 3000.0, 2.0)) / DRG
print(f"migration {float(radar.sar_range_migration(LAM_S, 3000.0, 2.0)):.3f} m = {mig_bins:.2f} range samples")
print(f"without RCMC: peak {loss:.2f} dB re the focused image, azimuth IRW {az_nc:.3f} m (focused 0.886 m)")
CHECK(loss < -3 and az_nc > 1.0, "skipping RCMC loses more than 3 dB and widens the azimuth response")
CHECK_ABS(loss, -8.24, 0.005, "loss -8.24 dB")
CHECK_ABS(mig_bins, 4.31, 0.01, "4.3 range samples of migration")

# =====================================================================================
#  Exercise answers
# =====================================================================================
print("\n--- Exercise answers")

# 12.2: beat at 12.3 m and 100 m
fb12 = float(radar.fmcw_beat_frequency(12.3, BW, TC))
fb100 = float(radar.fmcw_beat_frequency(100.0, BW, TC))
print(f"12.2  beat at 12.3 m {fb12 / 1e6:.4f} MHz, at 100 m {fb100 / 1e6:.3f} MHz (> fs = 10 MHz)")
CHECK_CLOSE(fb12, 2 * 12.3 * K / C, 1e-9, "beat 12.3 m")
CHECK_ABS(fb100 / 1e6, 52.119, 0.001, "beat 100 m")

# 12.5: Hann resolution
print(f"12.5  Hann -3 dB width {w_h:.3f} bin = {w_h * DR * 100:.2f} cm")
CHECK_ABS(w_h * DR * 100, 5.40, 0.005, "Hann width in cm")

# 12.6: sidelobes 20.5 bins away from a mid-bin tone
nn = np.arange(NS)
side = {}
for name, w in (("rect", np.ones(NS)), ("hann", hann(NS))):
    xw = np.exp(2j * math.pi * 100.5 * nn / NS) * w
    side[name] = 20 * math.log10(np.abs(np.fft.fft(xw))[121] / abs(w.sum()))
env_r = 20 * math.log10(1 / (math.pi * 20.5))
env_h = env_r - 20 * math.log10(20.5 ** 2 - 1)
print(f"12.6  sidelobe 20.5 bins away: rectangular {side['rect']:.2f} dB (1/(pi u): {env_r:.2f}), "
      f"Hann {side['hann']:.2f} dB (1/(pi u (u^2 - 1)): {env_h:.2f})")
CHECK_ABS(side["rect"], env_r, 0.05, "rect envelope")
CHECK_ABS(side["hann"], env_h, 0.05, "Hann envelope")

# 12.7: maximum range with complex and real sampling
rmax = FS * C * TC / (2 * BW)
print(f"12.7  R_max complex sampling {rmax:.3f} m, real sampling {rmax / 2:.3f} m")
CHECK_CLOSE(float(radar.fmcw_beat_frequency(rmax, BW, TC)), FS, 1e-6, "beat at R_max = fs")
CHECK_ABS(rmax, 19.187, 0.001, "19.19 m")

# 12.8: long-range mode
b_lr = 20e6 * C * TC / (2 * 250.0)
print(f"12.8  250 m with a 20 MHz complex ADC and T = 51.2 us: B <= {b_lr / 1e6:.1f} MHz, "
      f"resolution {float(radar.fmcw_range_resolution(b_lr)) * 100:.2f} cm")
CHECK_CLOSE(float(radar.fmcw_beat_frequency(250.0, b_lr, TC)), 20e6, 1e-6, "beat at 250 m = 20 MHz")
CHECK_CLOSE(float(radar.fmcw_range_resolution(b_lr)), 250.0 / (20e6 * TC), 1e-12, "dR = R_max/N_s")

# 12.10: folding of 25 m/s
fold = (25.0 + VMAX) % (2 * VMAX) - VMAX
phase = (4 * math.pi * 25.0 * TR / LAM + math.pi) % (2 * math.pi) - math.pi
f_mid_scale = f_mid / FC
fold_c = (25.0 * f_mid_scale + VMAX) % (2 * VMAX) - VMAX
b25 = radar.fmcw_chirp_sequence([5.0], [25.0], FC, BW, TC, NS, NCH, TR)
up = 8
F25 = np.fft.fftshift(np.fft.fft(np.fft.fft(b25, NS * up, axis=1), NCH * up, axis=0), axes=0)
iv25, _ = np.unravel_index(np.argmax(np.abs(F25)), F25.shape)
rate25 = (iv25 - NCH * up // 2) / up * DV
print(f"12.10 25 m/s with v_max = {VMAX:.3f} m/s: carrier phase folds to {fold:+.3f} m/s; with the centre "
      f"frequency the map shows {fold_c:+.3f} m/s; simulated peak {rate25:+.3f} m/s")
CHECK_CLOSE(fold, phase * LAM / (4 * math.pi * TR), 1e-9, "fold from the chirp-to-chirp phase")
CHECK_ABS(fold, -7.445, 0.001, "fold -7.445")
CHECK(abs(rate25 - fold_c) < 0.2 and abs(rate25 - fold) > 0.4, "simulated peak near the centre-frequency fold")
fold_new = (25.0 + VMAX_C) % (2 * VMAX_C) - VMAX_C
rate25_new = (iv25 - NCH * up // 2) / up * DV_C
print(f"12.10 on radar.py's centre-wavelength axis: fold {fold_new:+.3f} m/s, simulated peak {rate25_new:+.3f} m/s")
CHECK_CLOSE(fold_new, fold_c * FC / f_mid, 1e-12, "the centre-wavelength fold is the 79/77-scaled one")
CHECK(abs(rate25_new - fold_new) < DV_C, "simulated peak within a bin of the centre-wavelength fold")

# 12.11: chirp period for +-50 m/s
tr50 = LAM / (4 * 50.0)
print(f"12.11 v_max = 50 m/s needs T_r = {tr50 * 1e6:.2f} us; 512 samples in a {0.85 * tr50 * 1e6:.2f} us sweep "
      f"need fs = {NS / (0.85 * tr50) / 1e6:.1f} MHz")
CHECK_CLOSE(float(first_version_fmcw_max_velocity(FC, tr50)), 50.0, 1e-12, "T_r for 50 m/s")

# 12.12: velocity resolution with 256 chirps
dv256 = float(first_version_fmcw_velocity_resolution(FC, TR, 256))
print(f"12.12 256 chirps: dv = {dv256:.4f} m/s, frame {256 * TR * 1e3:.2f} ms")
CHECK_CLOSE(dv256, DV / 2, 1e-12, "doubling N halves dv")

# 12.13: coupling at 10 m/s
sh10 = 2 * 10.0 / LAM * C / (2 * K)
print(f"12.13 10 m/s: Doppler {2 * 10.0 / LAM / 1e3:.3f} kHz, range offset {sh10 * 1e3:.3f} mm = {sh10 / DR:.3f} bin")
CHECK_CLOSE(sh10, 10.0 * TC * FC / BW, 1e-12, "offset = rdot T f_c/B")

# 12.14: largest rate with walk < dR
print(f"12.14 walk < dR over the frame: |rdot| < dR/(N T_r) = {DR / (NCH * TR):.3f} m/s")
CHECK_CLOSE(DR / (NCH * TR) * NCH * TR, DR, 1e-15, "walk at the limit = dR")

# 12.15: v_max with the centre wavelength
print(f"12.15 centre wavelength {C / f_mid * 1e3:.4f} mm: v_max = {C / f_mid / (4 * TR):.3f} m/s, "
      f"{(1 - FC / f_mid) * 100:.2f} % below the carrier value")
CHECK_CLOSE(C / f_mid / (4 * TR) / VMAX, FC / f_mid, 1e-12, "ratio 77/79")

# 12.16: C-band satellite
lsat = radar.sar_aperture_length(0.0566, 850e3, 10.0)
msat = float(radar.sar_range_migration(0.0566, 850e3, 10.0))
print(f"12.16 C band satellite: L = {lsat / 1e3:.2f} km, resolution {radar.sar_azimuth_resolution(10.0):.0f} m, "
      f"migration {msat:.2f} m")
CHECK_CLOSE(msat, lsat ** 2 / (8 * 850e3), 1e-3, "migration = L^2/(8R)")
CHECK_ABS(lsat, 4811.0, 0.5, "L = 4.81 km")

# 12.17: real aperture for 1 m at 3 km
d_real = LAM_S * 3000.0 / 1.0
print(f"12.17 real aperture for a 1 m footprint at 3 km, L band: D = {d_real:.1f} m")
CHECK_CLOSE(radar.sar_aperture_length(LAM_S, 3000.0, d_real), 1.0, 1e-12, "footprint 1 m")

# 12.20: azimuth FM rate etc. of the satellite
ka_s = 2 * 7500.0 ** 2 / (0.0566 * 850e3)
dw_s = lsat / 7500.0
print(f"12.20 satellite: K_a = {ka_s:.1f} Hz/s, dwell {dw_s:.4f} s, B_d = {ka_s * dw_s:.1f} Hz, "
      f"time-bandwidth {ka_s * dw_s * dw_s:.0f}")
CHECK_CLOSE(ka_s * dw_s, radar.sar_doppler_bandwidth(7500.0, 10.0), 1e-9, "B_d = 2v/D")

# 12.22: X-band satellite minimum area
a_x = 4 * 7600.0 * (C / 9.6e9) * 600e3 * math.tan(math.radians(35.0)) / C
print(f"12.22 X band satellite (7.6 km/s, 600 km, 35 deg): A_min = {a_x:.3f} m^2; 4.8 m long -> height >= {a_x / 4.8:.3f} m")
CHECK_CLOSE(a_x, 4 * 7600.0 * 600e3 * math.tan(math.radians(35.0)) / 9.6e9, 1e-12, "lambda/c = 1/f")

# 12.23: a 10 cm antenna
for lab, vv in (("airborne", V), ("satellite", 7500.0)):
    p = radar.sar_doppler_bandwidth(vv, 0.1)
    print(f"12.23 D = 0.1 m, {lab}: PRF >= {p:.0f} Hz, unambiguous range c/(2 PRF) = {C / (2 * p) / 1e3:.3f} km")
CHECK_ABS(C / (2 * radar.sar_doppler_bandwidth(7500.0, 0.1)), 999.3, 0.1, "1 km for the satellite")

# 12.25: lit pulses for D = 4 m
print(f"12.25 D = 4 m: {lit4} lit pulses = {lit4 * V / PRF:.1f} m")
CHECK_CLOSE(lit4 * V / PRF, 179.5, 1e-9, "179.5 m")

# 12.27: migration of the 4 m antenna in samples
m4 = float(radar.sar_range_migration(LAM_S, 3000.0, 4.0))
print(f"12.27 D = 4 m: migration {m4:.3f} m = {m4 / DRG:.2f} range samples = {m4 / (C / (2 * BR)):.2f} resolution cells")
CHECK_CLOSE(m4 / DRG, 1.079, 0.001, "1.08 samples")

# 12.29: bulk RCMC 300 m from the reference
e300 = 300.0 * (1 / dfe - 1)
print(f"12.29 300 m from the reference at the band edge: {e300:.3f} m = {e300 / DRG:.3f} samples")
CHECK_CLOSE(e300, 300.0 * (1 / math.sqrt(1 - 0.05995 ** 2) - 1), 1e-3, "300 m residual")

# 12.30 is in Example 12.29 (quartic phase); 12.31: D = 1 m
print(f"12.31 D = 1 m: 0.886 D/2 = {0.886 * 0.5:.3f} m, B_d = {radar.sar_doppler_bandwidth(V, 1.0):.0f} Hz = PRF")
CHECK_CLOSE(radar.sar_doppler_bandwidth(V, 1.0), PRF, 1e-12, "D = 1 m needs the whole PRF")

# 12.32: resolution-cell areas
irw_az, irw_rg = 0.886, 1.338
a_sar, a_real = irw_az * irw_rg, radar.sar_aperture_length(LAM_S, 3000.0, 2.0) * irw_rg
print(f"12.32 cell area SAR {a_sar:.3f} m^2, real aperture {a_real:.1f} m^2, ratio {a_real / a_sar:.0f}")
CHECK_ABS(a_real / a_sar, radar.sar_aperture_length(LAM_S, 3000.0, 2.0) / irw_az, 1e-9, "ratio = footprint/IRW")
CHECK_ABS(a_real / a_sar, 406.0, 0.5, "ratio 406")

# 12.33: fraction of the aperture within half a resolution cell of migration
half_cell = 0.5 * C / (2 * BR)
x_half = math.sqrt(2 * 3000.0 * half_cell)
frac = 2 * x_half / radar.sar_aperture_length(LAM_S, 3000.0, 2.0)
print(f"12.33 migration < {half_cell:.3f} m for |v eta| < {x_half:.2f} m: fraction {frac:.3f} of the aperture, "
      f"20 log10 = {20 * math.log10(frac):.2f} dB (simulated {loss:.2f} dB)")
CHECK_ABS(20 * math.log10(frac), loss, 0.5, "crude estimate within 0.5 dB of the simulated loss")

sys.exit(book_finish(12))
