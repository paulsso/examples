def chapter_12():
    # --- FMCW: the chirp-sequence radar --------------------------------------
    fc, bw, tc, ns, nch, tr = 77e9, 4e9, 51.2e-6, 512, 128, 60e-6
    lam = float(course.wavelength(fc))
    dr = float(course.fmcw_range_resolution(bw))
    vmax = float(course.fmcw_max_velocity(fc, tr))
    dv = float(course.fmcw_velocity_resolution(fc, tr, nch))
    fs = ns / tc
    print(f"  FMCW 77 GHz (lambda = {lam * 1e3:.3f} mm), B = 4 GHz in {tc * 1e6:.1f} us, {ns} complex samples "
          f"at {fs / 1e6:.0f} MHz, {nch} chirps every {tr * 1e6:.0f} us")
    fb5 = float(course.fmcw_beat_frequency(5.0, bw, tc))
    print(f"    range resolution c/(2B) = {dr * 100:.3f} cm; beat frequency at 5 m = {fb5 / 1e6:.4f} MHz")
    print(f"    max range rate lambda/(4 T_r) = +-{vmax:.3f} m/s, resolution lambda/(2 N T_r) = {dv:.4f} m/s")
    check_close("range bin from sampling, c fs/(2 k N_s), = c/(2B)", course.C_LIGHT * fs / (2 * (bw / tc) * ns),
                dr, 1e-15)
    check_close("c/(2B) at 4 GHz = 3.75 cm (to 0.01 cm)", dr, 0.0375, 1e-4)
    check_close("lambda = 299792458/77e9 m", lam, 299792458 / 77e9, 1e-15)
    one = course.fmcw_chirp_sequence([5.0], [0.0], fc, bw, tc, ns, 1, tr)[0]
    f_meas = np.angle(np.sum(one[1:] * np.conj(one[:-1]))) / (2 * math.pi) * fs
    check_close("beat frequency at 5 m vs phase slope of the simulated beat signal", fb5, f_meas, 1e-3)
    check_close("chirp-to-chirp phase at v_max: 4 pi v_max T_r/lambda = pi", 4 * math.pi * vmax * tr / lam,
                math.pi, 1e-12)
    check_close("Doppler bin of the slow-time FFT, 1/(N T_r), = 2 dv/lambda", 1 / (nch * tr), 2 * dv / lam, 1e-9)
    truth = ((5.0, 2.0, 1.0), (12.3, -4.5, 0.5))
    beat = course.fmcw_chirp_sequence([t[0] for t in truth], [t[1] for t in truth], fc, bw, tc, ns, nch, tr,
                                      [t[2] for t in truth])
    rdm = np.abs(course.fmcw_range_doppler_map(beat)) ** 2
    found = []
    work = rdm.copy()
    for _ in truth:
        iv, ir = np.unravel_index(np.argmax(work), work.shape)
        found.append((ir * dr, (iv - nch // 2) * dv))
        work[max(iv - 4, 0): iv + 5, max(ir - 4, 0): ir + 5] = 0
    print("    range-Doppler map peaks:  range (m)   range rate (m/s)    truth (mid-frame)")
    for (rr, vv), (r0, v0, a0) in zip(found, truth):
        r_mid = r0 + v0 * nch * tr / 2                    # range at mid-frame
        print(f"                              {rr:7.3f}      {vv:+7.3f}          {r_mid:.3f} m, {v0:+.1f} m/s")
        check(f"target at {r0} m, {v0:+} m/s found within one range and one Doppler bin",
              abs(rr - r_mid) <= dr and abs(vv - v0) <= dv)

    # --- SAR: geometry --------------------------------------------------------
    fc_s, v, prf, br, tau, fs_s = 1.25e9, 100.0, 200.0, 100e6, 2e-6, 120e6
    lam_s = float(course.wavelength(fc_s))
    m_az, n_rg, r_near = 1024, 512, 2900.0
    drg = course.C_LIGHT / (2 * fs_s)
    tg = np.array([[0.0, r_near + 80 * drg, 1.0], [25.0, r_near + 64 * drg, 1.0], [-20.0, r_near + 104 * drg, 1.0]])
    print(f"  SAR, L band (lambda = {lam_s:.4f} m), v = {v:.0f} m/s, PRF = {prf:.0f} Hz, B = 100 MHz, R0 = 3 km")
    print("     D     L = lambda R/D   B_d = 2v/D   D/2     0.886 D/2   migration")
    for dd in (2.0, 4.0):
        ll = course.sar_aperture_length(lam_s, 3000.0, dd)
        mig = float(course.sar_range_migration(lam_s, 3000.0, dd))
        print(f"   {dd:3.0f} m     {ll:7.1f} m       {course.sar_doppler_bandwidth(v, dd):5.1f} Hz   "
              f"{course.sar_azimuth_resolution(dd):.1f} m   {0.886 * dd / 2:.3f} m     {mig:.3f} m")
        check_close(f"D = {dd:.0f}: migration vs L^2/(8R)", mig, ll ** 2 / (8 * 3000.0), 0.002 * mig)
        check_close(f"D = {dd:.0f}: v/B_d = D/2", v / course.sar_doppler_bandwidth(v, dd),
                    course.sar_azimuth_resolution(dd), 1e-12)
        lit = np.any(course.sar_raw_data(tg[:1], fc_s, v, prf, m_az, dd, br, tau, fs_s, r_near, 260) != 0, axis=1)
        check_close(f"D = {dd:.0f}: L vs illuminated pulses x v/PRF in the simulation (1 m)",
                    ll, lit.sum() * v / prf, 1.0)

    # --- SAR: range-Doppler image formation ---------------------------------
    res = {}
    for dd, rcmc in ((2.0, True), (4.0, True), (2.0, False)):
        raw = course.sar_raw_data(tg, fc_s, v, prf, m_az, dd, br, tau, fs_s, r_near, n_rg)
        img = course.sar_range_doppler_image(raw, fc_s, v, prf, br, tau, fs_s, r_near, rcmc, 3000.0)
        res[(dd, rcmc)] = (raw, img)
    raw2, img2 = res[(2.0, True)]
    rep = course.sar_lfm_replica(br, tau, fs_s)
    line = int(np.argmax(np.abs(raw2[:, 80])))
    rc_ref = course.fft_correlate(raw2[line], rep)[len(rep) - 1:]
    rc_mod = np.fft.ifft(np.fft.fft(raw2[line]) * np.conj(np.fft.fft(rep, n_rg)))
    check_close("range compression of one line = fft_correlate (first 300 lags)",
                float(np.max(np.abs(rc_ref[:300] - rc_mod[:300]))), 0.0, 1e-9)
    print("  image (D = 2 m):  target         peak pixel (x, R)        azimuth IRW   range IRW")
    for x0, r0, _ in tg:
        ia, ir = int(round(x0 * prf / v + m_az / 2)), int(round((r0 - r_near) / drg))
        sub = np.abs(img2[ia - 3: ia + 4, ir - 3: ir + 4])
        pa, pr = np.unravel_index(np.argmax(sub), sub.shape)
        az_w = course.impulse_response_width(img2[:, ir]) * v / prf
        rg_w = course.impulse_response_width(img2[ia, :]) * drg
        print(f"    ({x0:+5.1f}, {r0:7.2f}) m   ({(ia + pa - 3 - m_az / 2) * v / prf:+5.1f}, "
              f"{r_near + (ir + pr - 3) * drg:7.2f}) m     {az_w:.3f} m      {rg_w:.3f} m")
        check(f"target ({x0:+.0f} m, {r0:.0f} m) imaged at its own pixel", pa == 3 and pr == 3)
        check_close(f"  azimuth IRW vs 0.886 D/2 = 0.886 m (2 %)", az_w, 0.886, 0.018)
        check_close(f"  range IRW vs 0.886 c/(2B) = {0.886 * course.C_LIGHT / (2 * br):.3f} m (2 %)", rg_w,
                    0.886 * course.C_LIGHT / (2 * br), 0.027)
    ia, ir = m_az // 2, 80
    _, img4 = res[(4.0, True)]
    az4 = course.impulse_response_width(img4[:, ir]) * v / prf
    print(f"  D = 4 m: azimuth IRW {az4:.3f} m (0.886 D/2 = {0.886 * 2:.3f} m): the larger antenna blurs")
    check_close("D = 4 m azimuth IRW vs 0.886 D/2 (2 %)", az4, 1.772, 0.035)
    _, img_nc = res[(2.0, False)]
    loss = 20 * math.log10(np.abs(img_nc).max() / np.abs(img2).max())
    az_nc = course.impulse_response_width(img_nc[:, int(np.argmax(np.abs(img_nc[ia])))]) * v / prf
    print(f"  without RCMC (D = 2 m, migration {course.sar_range_migration(lam_s, 3000.0, 2.0) / drg:.1f} range bins): peak {loss:.2f} dB, azimuth IRW {az_nc:.3f} m")
    check("skipping RCMC loses more than 3 dB of peak and widens the azimuth response", loss < -3 and az_nc > 1.0)

    exercise_answers()
    fold = (25.0 + vmax) % (2 * vmax) - vmax
    phase = (4 * math.pi * 25.0 * tr / lam + math.pi) % (2 * math.pi) - math.pi
    print(f"  1. 25 m/s with v_max = {vmax:.3f} m/s appears at {fold:+.3f} m/s")
    check_close("1. folded rate from the chirp-to-chirp phase 4 pi v T_r/lambda (mod 2 pi)", fold,
                phase * lam / (4 * math.pi * tr), 1e-9)
    lc, dc, rc_ = 0.0566, 10.0, 850e3
    lsat = course.sar_aperture_length(lc, rc_, dc)
    msat = float(course.sar_range_migration(lc, rc_, dc))
    print(f"  2. lambda = 5.66 cm, D = 10 m, R = 850 km: L = {lsat / 1e3:.2f} km, "
          f"resolution {course.sar_azimuth_resolution(dc):.0f} m, migration {msat:.2f} m")
    check_close("2. migration vs L^2/(8R)", msat, lsat ** 2 / (8 * rc_), 1e-3)
    rmax = fs * course.C_LIGHT * tc / (2 * bw)
    print(f"  3. max range with {fs / 1e6:.0f} MHz complex sampling: {rmax:.3f} m")
    check_close("3. R_max = N_s c/(2B)", rmax, ns * dr, 1e-12)
