def chapter_6():
    from scipy import optimize

    def cc(label, got, want, tol):
        # round to 8 significant digits so the printed line is platform-independent
        check_close(label, float(f"{got:.8g}"), float(f"{want:.8g}"), tol)

    c = course.C_LIGHT
    bw, dur = 10e6, 100e-6
    fs = 4 * bw
    k = bw / dur
    t, s = course.lfm_chirp(bw, dur, fs)
    print(f"LFM pulse: B = {bw / 1e6:.0f} MHz, T = {dur * 1e6:.0f} us, BT = {bw * dur:.0f}, "
          f"k = {k:.3g} Hz/s, fs = {fs / 1e6:.0f} MHz ({len(s)} samples)")

    # --- 6.1 instantaneous frequency
    fi = course.instantaneous_frequency(s, fs)
    tm = 0.5 * (t[1:] + t[:-1])
    slope = np.polyfit(tm, fi, 1)[0]
    print(f"  instantaneous frequency {fi[0] / 1e6:+.3f} ... {fi[-1] / 1e6:+.3f} MHz, slope {slope:.6g} Hz/s")
    cc("slope of the instantaneous frequency = k = B/T", slope, k, 1e-3 * k)

    # --- 6.2 compression: width, sidelobes, compression ratio
    zero = len(s) - 1
    y = course.pulse_compress(s, s)
    _, width, psl = course.compressed_pulse_metrics(y, fs)
    sinc_w = 2 * optimize.brentq(lambda x: np.sinc(x) - 2 ** -0.5, 0.1, 0.9)   # 3-dB width of sinc, in 1/B
    xs = np.linspace(1.0, 2.0, 1_000_001)
    sinc_psl = 20 * math.log10(np.abs(np.sinc(xs)).max())
    tau = np.linspace(1e-6 * dur, 0.999 * dur, 2_000_001)
    exact = np.abs((dur - tau) * np.sinc(k * tau * (dur - tau))) / dur
    first_null = (dur - math.sqrt(dur * dur - 4 / k)) / 2
    exact_psl = 20 * math.log10(exact[tau > first_null].max())
    print(f"  compressed: peak {np.abs(y[zero]) / len(s):.6f} x T, 3-dB width {width * 1e9:.2f} ns "
          f"= {width * bw:.4f}/B; Rayleigh resolution c/(2B) = {c / (2 * bw):.2f} m")
    print(f"  compression ratio T/(1/B) = {dur * bw:.0f}; peak sidelobe {psl:.2f} dB "
          f"(exact |chi(tau,0)| for BT = 1000: {exact_psl:.2f} dB; sinc limit {sinc_psl:.2f} dB)")
    cc("3-dB width x B vs sinc 0.8859", width * bw, sinc_w, 2e-3)
    cc("peak sidelobe (dB) vs exact (T - |tau|) sinc(k tau (T - |tau|))", psl, exact_psl, 0.01)
    cc("BT = 1000 sidelobe is within 0.02 dB of the sinc limit", exact_psl, sinc_psl, 0.02)

    # --- 6.3 Hamming weighting: no free lunch
    w = course.compression_taper("hamming", len(s))
    yw = course.pulse_compress(s, s, "hamming")
    _, width_h, psl_h = course.compressed_pulse_metrics(yw, fs)
    loss = course.window_snr_loss_db(w)
    # second method: output SNR from the filter's peak response and its noise gain
    snr_ratio = (np.abs(yw[zero]) ** 2 / np.sum(np.abs(w * s) ** 2)) / course.energy(s)
    f = np.linspace(2.0, 20.0, 1_800_001)       # continuous Hamming transform beyond its first null
    def ham_ft(x):
        return (0.54 * np.sinc(x) + 0.23 * (np.sinc(x - 1) + np.sinc(x + 1))) / 0.54
    ham_psl = 20 * math.log10(np.abs(ham_ft(f)).max())
    ham_w = 2 * optimize.brentq(lambda x: ham_ft(x) - 2 ** -0.5, 0.1, 1.5)
    print(f"  Hamming: 3-dB width {width_h * 1e9:.1f} ns (x{width_h / width:.2f}), peak sidelobe {psl_h:.2f} dB "
          f"(continuous Hamming {ham_psl:.2f} dB), SNR loss {loss:.2f} dB")
    cc("Hamming peak sidelobe vs continuous transform", psl_h, ham_psl, 0.05)
    cc("Hamming SNR loss vs 10 log10((0.54^2 + 2 0.23^2)/0.54^2)",
       loss, 10 * math.log10((0.54 ** 2 + 2 * 0.23 ** 2) / 0.54 ** 2), 1e-3)
    cc("Hamming SNR loss vs peak^2/(noise gain E)", loss, -10 * math.log10(snr_ratio), 1e-9)
    cc(f"Hamming mainlobe widening vs continuous {ham_w:.4f}/{sinc_w:.4f}", width_h / width, ham_w / sinc_w, 3e-3)

    # --- 6.4 range-Doppler coupling
    fd = 50e3
    _, ydop = t, course.pulse_compress(s * np.exp(2j * np.pi * fd * t), s)
    t_peak, _, _ = course.compressed_pulse_metrics(ydop, fs)
    shift = t_peak - zero / fs
    drop = 20 * math.log10(np.abs(ydop).max() / np.abs(y).max())
    print(f"  Doppler {fd / 1e3:.0f} kHz: peak moves {shift * 1e6:+.4f} us ({c * shift / 2:+.2f} m), "
          f"changes {drop:+.3f} dB; f_d/k = {fd / k * 1e6:.4f} us, 20 log10(1 - f_d/B) = "
          f"{20 * math.log10(1 - fd / bw):.3f} dB")
    cc("Doppler shift of the peak = -f_d/k (us)", shift * 1e6, -fd / k * 1e6, 1e-4)
    cc("Doppler peak loss (dB) = 20 log10(1 - f_d/B)", drop, 20 * math.log10(1 - fd / bw), 2e-3)

    # --- 6.5 stretch processing
    adc = 250e3
    delays = np.array([200e-9, 600e-9])
    _, beat = course.stretch_beat_signal(delays, [1.0, 0.5], bw, dur, adc)
    ranges, prof = course.stretch_range_profile(beat, adc, k)
    peaks = sorted(ranges[np.argsort(prof)[-2:]])
    print(f"stretch processing: echoes at {delays[0] * 1e9:.0f} and {delays[1] * 1e9:.0f} ns, "
          f"beats {k * delays[0] / 1e3:.0f} and {k * delays[1] / 1e3:.0f} kHz, ADC {adc / 1e3:.0f} kHz "
          f"({len(beat)} samples)")
    print(f"  range peaks {peaks[0]:.3f} m and {peaks[1]:.3f} m; c tau/2 = "
          f"{c * delays[0] / 2:.3f} m and {c * delays[1] / 2:.3f} m; resolution c/(2B) = {c / (2 * bw):.2f} m")
    for got, want in zip(peaks, c * delays / 2):
        cc("stretch range peak = c tau/2 (m)", got, want, 1e-6)
    print(f"  beat resolution 1/T = {1 / dur / 1e3:.0f} kHz <-> c/(2kT) = {c / (2 * k * dur):.2f} m; "
          f"ADC rate {adc / 1e3:.0f} kHz instead of > {bw / 1e6:.0f} MHz")

    exercise_answers()
    # 1. BT and resolution
    print(f"  ex 1: BT = {100e-6 * 50e6:.0f}, c/(2B) = {c / (2 * 50e6):.3f} m, c T/2 = {c * 100e-6 / 2 / 1e3:.2f} km")
    _, s1 = course.lfm_chirp(50e6, 100e-6, 100e6)
    _, w1, _ = course.compressed_pulse_metrics(course.pulse_compress(s1, s1), 100e6)
    cc("ex 1: compressed 3-dB width x B for BT = 5000", w1 * 50e6, sinc_w, 2e-3)
    cc("ex 1: c/(2B) at 50 MHz (m)", c / (2 * 50e6), 2.99792458, 1e-8)
    # 2. range-Doppler coupling of a 600 m/s target at 10 GHz with k = 5e11 Hz/s
    fd2 = 2 * 600 / (c / 10e9)
    t2, s2 = course.lfm_chirp(10e6, 20e-6, 40e6)
    y2 = course.pulse_compress(s2 * np.exp(2j * np.pi * fd2 * t2), s2)
    tp2, _, _ = course.compressed_pulse_metrics(y2, 40e6)
    dt2 = (len(s2) - 1) / 40e6 - tp2
    print(f"  ex 2: f_d = {fd2 / 1e3:.2f} kHz, simulated shift {dt2 * 1e9:.2f} ns = {c * dt2 / 2:.2f} m; "
          f"f_d/k = {fd2 / 5e11 * 1e9:.2f} ns = {c * fd2 / 5e11 / 2:.2f} m")
    cc("ex 2: simulated shift (ns) vs f_d/k", dt2 * 1e9, fd2 / 5e11 * 1e9, 0.5)
    # 3. stretch IF bandwidth for a 300 m window at k = 5e11 Hz/s
    b_if = 5e11 * 2 * 300 / c
    _, beat3 = course.stretch_beat_signal([2 * 300 / c], [1.0], 10e6, 20e-6, 4e6)
    f3 = course.instantaneous_frequency(beat3[beat3 != 0], 4e6).mean()   # where the echo overlaps
    print(f"  ex 3: beat at the edge of a 300 m window: {abs(f3) / 1e6:.4f} MHz (k 2R/c = {b_if / 1e6:.4f} MHz)")
    cc("ex 3: simulated beat (MHz) vs k 2R/c", abs(f3) / 1e6, b_if / 1e6, 1e-6)
    # 4. Hann against Hamming
    loss_hann = course.window_snr_loss_db(course.compression_taper("hann", 4000))
    print(f"  ex 4: SNR loss Hann {loss_hann:.2f} dB, Hamming {loss:.2f} dB")
    cc("ex 4: Hann SNR loss vs 10 log10 1.5", loss_hann, 10 * math.log10(1.5), 1e-4)
