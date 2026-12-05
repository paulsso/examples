def chapter_7():
    def cc(label, got, want, tol):
        # round to 8 significant digits so the printed line is platform-independent
        check_close(label, float(f"{got:.8g}"), float(f"{want:.8g}"), tol)

    def rect_af(tau, f, dur):                       # |chi| of a rectangular pulse of length dur
        tau = np.abs(tau)[:, None]
        return np.where(tau < dur, (dur - tau) * np.abs(np.sinc(f[None, :] * (dur - tau))), 0.0)

    volumes = []

    # --- 7.1 simple pulse: triangle in delay, sinc in Doppler
    fs, dur = 128e6, 1e-6
    s = course.rect_pulse(dur, fs)
    d, f, chi = course.ambiguity_function(s, fs, 2048)
    a = np.abs(chi)
    e = course.energy(s, 1 / fs)
    i0, j0 = len(d) // 2, len(f) // 2
    band = np.abs(f) <= 3 / dur
    err = np.max(np.abs(a[:, band] - rect_af(d, f[band], dur))) / dur
    print(f"simple pulse, T = 1 us, fs = 128 MHz: |chi(0,0)| = {a[i0, j0] * 1e6:.6f} us = E; "
          f"Doppler grid {f[1] - f[0]:.4g} Hz")
    print(f"  max | |chi| - (T - |tau|)|sinc(f (T - |tau|))| | / T over |f| <= 3/T: {err:.1e}")
    cc("|chi(0,0)| = E", a[i0, j0], e, 1e-15)
    check("zero-Doppler cut is the triangle T - |tau| (max error < 1e-12 T)",
          np.max(np.abs(a[:, j0] - (dur - np.abs(d)))) < 1e-12 * dur)
    check(f"whole surface matches the closed form to {err:.1e} T (< 1e-3: sampling, (pi f dt)^2/6)", err < 1e-3)
    volumes.append(("simple pulse", course.ambiguity_volume(d, f, chi), e))

    # --- 7.2 linear FM: the sheared ridge
    bw, dur2, fs2 = 10e6, 3.2e-6, 40e6
    k = bw / dur2
    _, s2 = course.lfm_chirp(bw, dur2, fs2)
    d2, f2, chi2 = course.ambiguity_function(s2, fs2, 1024)
    a2 = np.abs(chi2)
    tau = np.abs(d2)[:, None]
    lfm = np.where(tau < dur2, (dur2 - tau) * np.abs(np.sinc((f2[None, :] + k * d2[:, None]) * (dur2 - tau))), 0.0)
    near = np.abs(f2) <= 2e6
    err2 = np.max(np.abs(a2[:, near] - lfm[:, near])) / dur2
    row = int(np.argmin(np.abs(d2 - dur2 / 4)))
    f_ridge = f2[int(np.argmax(a2[row]))]
    print(f"linear FM, B = 10 MHz, T = 3.2 us (BT = 32): max error vs (T - |tau|)|sinc((f + k tau)(T - |tau|))| "
          f"over |f| <= 2 MHz: {err2:.1e} T")
    print(f"  at tau = T/4 = {d2[row] * 1e6:.2f} us the Doppler peak is at {f_ridge / 1e6:+.4f} MHz "
          f"(ridge -k tau = {-k * d2[row] / 1e6:+.4f} MHz), height {a2[row].max() / dur2:.4f} T (1 - |tau|/T = 0.75)")
    check(f"LFM surface matches the closed form to {err2:.1e} T (< 2e-3)", err2 < 2e-3)
    cc("ridge position at tau = T/4 (MHz) within half a Doppler bin", f_ridge / 1e6, -k * d2[row] / 1e6,
       (f2[1] - f2[0]) / 2e6)
    cc("ridge height at tau = T/4 over T", a2[row].max() / dur2, 0.75, 2e-3)
    volumes.append(("linear FM, BT = 32", course.ambiguity_volume(d2, f2, chi2), course.energy(s2, 1 / fs2)))

    # --- 7.3 Barker 13: delay sidelobes and Doppler sensitivity
    spc, chip = 8, 1e-6
    fs3 = spc / chip
    s3 = course.phase_coded_pulse(course.barker_code(13), spc)
    dur3 = 13 * chip
    d3, f3, chi3 = course.ambiguity_function(s3, fs3, 2 * len(s3) * 2)
    a3 = np.abs(chi3)
    e3 = course.energy(s3, 1 / fs3)
    i3, j3 = len(d3) // 2, len(f3) // 2
    zero_cut = a3[:, j3] / e3
    psl = 20 * math.log10(np.max(np.delete(zero_cut, np.s_[i3 - spc + 1:i3 + spc])))
    print(f"Barker 13 (1 us chips, 8 samples/chip): zero-Doppler peak sidelobe {psl:.2f} dB "
          f"(20 log10(1/13) = {20 * math.log10(1 / 13):.2f} dB)")
    cc("Barker 13 peak sidelobe (dB) = 20 log10(1/13)", psl, 20 * math.log10(1 / 13), 1e-9)
    fd = 1 / (2 * dur3)
    col = int(np.argmin(np.abs(f3 - fd)))
    _, cut = course.ambiguity_delay_cut(s3, fs3, fd)
    cut = np.abs(cut) / e3
    side = np.max(np.delete(cut, np.s_[i3 - spc + 1:i3 + spc]))
    print(f"  at f_d = 1/(2T) = {fd / 1e3:.2f} kHz: |chi(0, f_d)|/E = {cut[i3]:.4f} "
          f"(sinc(1/2) = 2/pi = {2 / math.pi:.4f}, {20 * math.log10(cut[i3]):.2f} dB); "
          f"highest sidelobe {20 * math.log10(side):.2f} dB re E, {20 * math.log10(side / cut[i3]):.2f} dB re the peak")
    check("the grid column at f_d = 1/(2T) equals the Doppler-shifted correlation (max diff < 1e-12)",
          abs(f3[col] - fd) < 1e-6 and np.max(np.abs(a3[:, col] / e3 - cut)) < 1e-12)
    cc("|chi(0, 1/(2T))|/E vs 2/pi (rectangular chips, 8 samples/chip)", cut[i3], 2 / math.pi, 2e-3)
    volumes.append(("Barker 13", course.ambiguity_volume(d3, f3, chi3), e3))

    # --- 7.4 pulse train: a bed of nails
    n_p, pri, fs4 = 8, 40, 8e6                          # 1 us pulses every 5 us: PRF 200 kHz
    s4 = course.pulse_train(course.rect_pulse(1e-6, fs4), n_p, pri)
    d4, f4, chi4 = course.ambiguity_function(s4, fs4, 640)
    a4 = np.abs(chi4)
    e4 = course.energy(s4, 1 / fs4)
    i4, j4 = len(d4) // 2, len(f4) // 2
    prf = fs4 / pri
    print(f"pulse train: {n_p} pulses of 1 us, PRI 5 us (PRF {prf / 1e3:.0f} kHz)")
    print("  range ambiguities |chi(m PRI, 0)|/E: "
          + ", ".join(f"m={m}: {a4[i4 + m * pri, j4] / e4:.4f}" for m in range(4)))
    for m in range(1, 4):
        cc(f"|chi({m} PRI, 0)|/E = (N - m)/N", a4[i4 + m * pri, j4] / e4, (n_p - m) / n_p, 1e-12)
    dop = [a4[i4, j4 + n * 640 // pri] / e4 for n in range(3)]

    def dirichlet(n):                               # the 8-sample pulse's spectrum at n PRF, re its peak
        return 1.0 if n == 0 else abs(math.sin(math.pi * n * 8 / pri) / (8 * math.sin(math.pi * n / pri)))
    print("  Doppler ambiguities |chi(0, n PRF)|/E: "
          + ", ".join(f"n={n}: {dop[n]:.4f}" for n in range(3))
          + f"; continuous sinc(n/5): {np.sinc(1 / 5):.4f}, {np.sinc(2 / 5):.4f}")
    for n in (1, 2):
        cc(f"|chi(0, {n} PRF)|/E vs the sampled pulse's Dirichlet kernel", dop[n], dirichlet(n), 1e-12)
        cc(f"|chi(0, {n} PRF)|/E vs continuous sinc(n tau_p/T_r)", dop[n], np.sinc(n / 5), 5e-3)
    null = a4[i4, j4 + 640 // (pri * n_p)] / e4
    print(f"  first Doppler null at 1/(N PRI) = {prf / n_p / 1e3:.0f} kHz: |chi|/E < 1e-12: {null < 1e-12}")
    check("Doppler null of the train at 1/(N PRI)", null < 1e-12)
    volumes.append(("pulse train, 8 pulses", course.ambiguity_volume(d4, f4, chi4), e4))

    # --- 7.5 the volume theorem
    print("volume theorem: integral of |chi|^2 over delay and Doppler / E^2")
    for name, vol, en in volumes:
        print(f"  {name:<24} {vol / en ** 2:.12f}")
        cc(f"{name}: volume / E^2", vol / en ** 2, 1.0, 1e-9)

    exercise_answers()
    # 1. Barker 13 of 1 us chips: first Doppler null at 1/T
    col1 = int(np.argmin(np.abs(f3 - 1 / dur3)))
    print(f"  ex 1: first Doppler null of the 13 us Barker code at 1/T = {1 / dur3 / 1e3:.2f} kHz: "
          f"|chi(0, 1/T)|/E < 1e-12: {a3[i3, col1] / e3 < 1e-12}; simple pulse of 13 us: same cut")
    check("ex 1: |chi(0, 1/T)| = 0 for the Barker code", a3[i3, col1] / e3 < 1e-12 and abs(f3[col1] - 1 / dur3) < 1e-6)
    s_rect = course.rect_pulse(dur3, fs3)
    _, cut_r = course.ambiguity_delay_cut(s_rect, fs3, fd)
    cc("ex 1: zero-delay value at f_d = 1/(2T) is the same for rect and Barker",
       np.abs(cut_r[len(s_rect) - 1]) / course.energy(s_rect, 1 / fs3), cut[i3], 1e-12)
    # 2. LFM range-Doppler coupling: B = 1 MHz, T = 100 us, f_d = 10 kHz
    t5, s5 = course.lfm_chirp(1e6, 100e-6, 4e6)
    d5, y5 = course.ambiguity_delay_cut(s5, 4e6, 10e3)
    shift5 = d5[int(np.argmax(np.abs(y5)))]
    print(f"  ex 2: B = 1 MHz, T = 100 us, f_d = 10 kHz: ridge at tau = {shift5 * 1e6:+.2f} us "
          f"({course.C_LIGHT * abs(shift5) / 2:.1f} m); f_d/k = {10e3 / 1e10 * 1e6:.2f} us")
    cc("ex 2: delay of the peak (us) = -f_d/k", shift5 * 1e6, -1.0, 0.25)
    # 3. Barker 11
    s11 = course.barker_code(11)
    ac = np.abs(course.fft_correlate(s11, s11))
    psl11 = 20 * math.log10(np.max(np.delete(ac, 10)) / ac[10])
    print(f"  ex 3: Barker 11 peak sidelobe {psl11:.2f} dB (20 log10(1/11) = {20 * math.log10(1 / 11):.2f} dB)")
    cc("ex 3: Barker 11 peak sidelobe (dB)", psl11, 20 * math.log10(1 / 11), 1e-9)
    # 4. PRF 1 kHz, 32 pulses: Doppler null at 31.25 Hz, Doppler peaks every 1 kHz
    s6 = course.pulse_train(course.rect_pulse(8, 1.0), 32, 40)           # fs = 40 kHz, 0.2 ms pulses
    zero6 = len(s6) - 1
    e6 = course.energy(s6, 1 / 40e3)
    at = {fd6: abs(course.ambiguity_delay_cut(s6, 40e3, fd6)[1][zero6]) / e6 for fd6 in (31.25, 1000.0)}
    print(f"  ex 4: PRF 1 kHz, 32 pulses: |chi(0, 31.25 Hz)|/E < 1e-12: {at[31.25] < 1e-12}, "
          f"|chi(0, 1 kHz)|/E = {at[1000.0]:.4f} (sinc(0.2) = {np.sinc(0.2):.4f}); range ambiguity at "
          f"c/(2 PRF) = {course.C_LIGHT / 2e3 / 1e3:.1f} km")
    check("ex 4: Doppler null at 1/(N PRI) = 31.25 Hz", at[31.25] < 1e-12)
    cc("ex 4: Doppler peak at the PRF vs sinc(tau_p/T_r)", at[1000.0], np.sinc(0.2), 5e-3)
