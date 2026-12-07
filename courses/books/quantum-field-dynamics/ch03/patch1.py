src = open('ch03.py').read()
def rep(old, new, count=1):
    global src
    assert src.count(old) == count, (old[:80], src.count(old))
    src = src.replace(old, new)

rep('''def poly_str(p):''', '''def ser_str(c, var="lam"):
    """1 - 1/2 lam + 2/3 lam^2 ... (zero terms dropped)."""
    out = ""
    for k, v in enumerate(c):
        if v == 0:
            continue
        mag = abs(v)
        body = ("" if (mag == 1 and k) else str(mag)) + ("" if k == 0 else (" " if mag != 1 else "") + (var if k == 1 else "%s^%d" % (var, k)))
        if not out:
            out = ("-" if v < 0 else "") + body
        else:
            out += (" - " if v < 0 else " + ") + body
    return out or "0"


def poly_str(p):''')

rep('''z10 = math.exp(qfd.zero_dim_w(10.0))
print("  large lam: Z ~ Gamma(1/4) (6/lam)^(1/4)/sqrt(2 pi) = %.4f at lam = 10" %
      (special.gamma(0.25) * (6 / 10.0) ** 0.25 / math.sqrt(2 * math.pi)))
CHECK_CLOSE(special.gamma(0.25) * (6 / 10.0) ** 0.25 / math.sqrt(2 * math.pi), 1.2672, 1e-4, "quartic limit")
CHECK(z10 < 1.2672, "Z(10) below its pure-quartic bound")''',
'''z10 = math.exp(qfd.zero_dim_w(10.0))
zq4 = special.gamma(0.25) * (1.5 / 10.0) ** 0.25 / math.sqrt(2 * math.pi)
print("  pure quartic (mass term dropped): Gamma(1/4) (3/(2 lam))^(1/4)/sqrt(2 pi) = %.4f at lam = 10" % zq4)
xq = np.linspace(-12, 12, 200001)
zq4_num = np.sum(np.exp(-10.0 * xq**4 / 24)) * (xq[1] - xq[0]) / math.sqrt(2 * math.pi)
CHECK_CLOSE(zq4, zq4_num, 1e-9, "pure quartic integral")
CHECK(z10 < zq4, "Z(10) below its pure-quartic bound")''')

rep('''print("connected vacuum diagrams: W = %s lam + %s lam^2 + %s lam^3 + ..." % tuple(wconn[1:]))
expw = ser_exp(wconn, 3)
print("exp(W) = 1 + %s lam + %s lam^2 + %s lam^3;  all vacuum diagrams: 1 + %s lam + %s lam^2 + %s lam^3"
      % (expw[1], expw[2], expw[3], zs[1], zs[2], zs[3]))''',
'''print("connected vacuum diagrams: W = %s + ..." % ser_str(wconn))
expw = ser_exp(wconn, 3)
print("exp(W)                = %s" % ser_str(expw))
print("all vacuum diagrams Z = %s" % ser_str(zs))''')
rep('''print("disconnected at lam^2: %s = (1/8)^2/2!;  at lam^3: %s"
      % (zs[2] - wconn[2], -(zs[3] - wconn[3])))
CHECK(zs[2] - wconn[2] == F(1, 128), "disconnected pair of figure-eights")''',
'''print("disconnected at lam^2: %s = W_1^2/2!;  at lam^3: %s = W_1 W_2 + W_1^3/3!"
      % (zs[2] - wconn[2], zs[3] - wconn[3]))
CHECK(zs[2] - wconn[2] == F(1, 128) == wconn[1] ** 2 / 2, "disconnected pair of figure-eights")
CHECK(zs[3] - wconn[3] == wconn[1] * wconn[2] + wconn[1] ** 3 / 6 == F(-11, 1024), "disconnected at lam^3")''')

rep('''print("numerator <x^2 e^-V>_0 = %s + %s lam + %s lam^2 + %s lam^3" % tuple(num))
print("divided by Z           = %s + %s lam + %s lam^2 + %s lam^3" % tuple(ratio))
bubble_free = [F(1)] + [diagram_sum(n, 2, "connected") for n in (1, 2)]
print("connected two-point diagrams: %s, %s, %s" % tuple(bubble_free))''',
'''print("numerator <x^2 e^-V>_0 = %s" % ser_str(num))
print("divided by Z           = %s" % ser_str(ratio))
bubble_free = [F(1)] + [diagram_sum(n, 2, "connected") for n in (1, 2)]
print("connected two-point diagrams through lam^2: %s" % ser_str(bubble_free))''')

rep('''CHECK_CLOSE(prev, quartic, 2e-3, "lam = 1e4 approaches the pure quartic")
CHECK(prev < quartic, "approach from below")''',
'''CHECK(prev < quartic, "approach from below")
r100 = -(qfd.zero_dim_w(100.0, moment=4) - 3 * qfd.zero_dim_w(100.0, moment=2) ** 2) / qfd.zero_dim_w(100.0, moment=2) ** 2
print("  approach: (limit - ratio) sqrt(lam) = %.3f at lam = 100, %.3f at lam = 1e4" %
      ((quartic - r100) * 10, (quartic - prev) * 100))
CHECK(abs((quartic - r100) * 10 / ((quartic - prev) * 100) - 1) < 0.05, "approach like 1/sqrt(lam)")''')

rep('''print("1PI two-point diagrams: Sigma = %s lam + %s lam^2" % (sig[1], sig[2]))
g2_from_sigma = ser_inv([F(1) - sig[0], -sig[1], -sig[2]], 2)
print("G2 = 1/(1 - Sigma) = %s + %s lam + %s lam^2   (cactus = Sigma_1^2 = %s)"
      % (g2_from_sigma[0], g2_from_sigma[1], g2_from_sigma[2], sig[1] ** 2))
print("Gamma2 = 1 - Sigma = 1 + %s lam + %s lam^2;  exact series: %s, %s, %s"
      % (-sig[1], -sig[2], *s2["Gamma2"]))''',
'''print("1PI two-point diagrams: Sigma = %s" % ser_str(sig))
g2_from_sigma = ser_inv([F(1) - sig[0], -sig[1], -sig[2]], 2)
print("G2 = 1/(1 - Sigma) = %s   (cactus = Sigma_1^2 = %s)" % (ser_str(g2_from_sigma), sig[1] ** 2))
print("Gamma2 = 1 - Sigma = %s;  exact 1/G2: %s" % (ser_str([F(1), -sig[1], -sig[2]]), ser_str(s2["Gamma2"])))''')

rep('''print("connected four-point diagrams: G4 = %s lam + %s lam^2" % (vconn[1], vconn[2]))
print("1PI (amputated) four-point diagrams: %s lam + %s lam^2  ->  Gamma4 = -(1PI) = %s lam + %s lam^2"
      % (v1pi[1], v1pi[2], -v1pi[1], -v1pi[2]))''',
'''print("connected four-point diagrams: G4 = %s" % ser_str(vconn))
print("1PI (amputated) four-point diagrams: %s  ->  Gamma4 = -(1PI) = %s"
      % (ser_str(v1pi), ser_str([-c for c in v1pi])))''')
rep('''print("-G4/G2^4 from the exact series: %s lam + %s lam^2" % (amp[1], amp[2]))''',
'''print("-G4/G2^4 from the exact series: %s" % ser_str(amp))''')
rep(r"""print("lam = 0.1: Gamma''''(0) by differences of Gamma %.5f;  -G4/G2^4 from moments %.5f;  series %.5f"
      % (g4fd, g4m, 0.1 - 1.5 * 0.01))
CHECK_CLOSE(g4fd, g4m, 2e-4, "Gamma'''' differences vs moments")
CHECK(abs(g4m - (0.1 - 0.015)) < 2e-3, "series near the exact vertex at lam = 0.1")""",
r"""g4s = qfd.zero_dim_series(4)["Gamma4"]
part = [float(sum(g4s[k] * F(1, 10) ** k for k in range(1, N + 1))) for N in (2, 3, 4)]
print("lam = 0.1: Gamma''''(0) by differences of Gamma %.5f;  -G4/G2^4 from moments %.5f" % (g4fd, g4m))
print("  series %s: to lam^2 %.5f, to lam^3 %.5f, to lam^4 %.5f" % (ser_str(g4s), *part))
CHECK_CLOSE(g4fd, g4m, 2e-4, "Gamma'''' differences vs moments")
CHECK(g4s[3] == F(21, 4) and g4s[4] == F(-45, 2), "Gamma4 to lam^4")
CHECK(part[0] < g4m < part[1] and part[2] < g4m, "partial sums bracket the exact vertex")""")

rep('''print("connected six-point function (cumulant from exact moments): %s lam^2 + %s lam^3" % (k6[2], k6[3]))
print("trees: -Gamma6 G2^6 + 10 Gamma4^2 G2^7 = %s lam^2 + %s lam^3  (Gamma6 = 15 lam^3 + ...)" % (tree[2], tree[3]))''',
'''print("connected six-point function (cumulant from exact moments): %s + ..." % ser_str(k6))
print("trees: -Gamma6 G2^6 + 10 Gamma4^2 G2^7 = %s + ...  (Gamma6 = 15 lam^3 + ...)" % ser_str(tree))''')

rep('''for lo, hi in ((0.002, 0.016), (0.02, 0.16)):
    lams = np.linspace(lo, hi, 8)
    f = fit_coeffs([qfd.zero_dim_w(l) for l in lams], 0.0)
    print("  [%.3f, %.3f]  %+.7f  %+.7f  %+.5f  %+.3f" % (lo, hi, f[0], f[1], f[2], f[3]))
    if lo == 0.002:
        CHECK(abs(f[2] - float(w3)) < 2e-3, "narrow window resolves lam^3")
        CHECK(abs(f[0] + 0.125) < 1e-7, "narrow window: lam^1 to 1e-7")
    else:
        CHECK(abs(f[2] - float(w3)) < 1e-4 and abs(f[3] - float(ws4[4])) < 0.02, "wide window resolves lam^3, lam^4")
print("  exact               %+.7f  %+.7f  %+.5f  %+.3f" % (-0.125, 1 / 12, float(w3), float(ws4[4])))
CHECK(ws4[4] == F(1, 8) * 0 + ws4[4], "lam^4 coefficient available")''',
'''errs = []
for lo, hi in ((0.002, 0.016), (0.02, 0.16)):
    lams = np.linspace(lo, hi, 8)
    f = fit_coeffs([qfd.zero_dim_w(l) for l in lams], 0.0)
    print("  [%.3f, %.3f]  %+.7f  %+.7f  %+.5f  %+.3f" % (lo, hi, f[0], f[1], f[2], f[3]))
    errs.append([abs(f[k] - float(ws4[k + 1])) for k in range(4)])
print("  exact           %+.7f  %+.7f  %+.5f  %+.3f   (lam^4: %s)" % (-0.125, 1 / 12, float(w3), float(ws4[4]), ws4[4]))
CHECK(ws4[4] == F(17, 72), "W_4 = 17/72")
CHECK(errs[0][2] < 2e-4 and errs[0][0] < 1e-7, "narrow window resolves lam^1 to 1e-7 and lam^3 to 2e-4")
CHECK(all(errs[0][k] < errs[1][k] for k in range(3)), "narrow window beats the wide one for lam^1..lam^3")
CHECK(errs[1][2] > 3e-3, "wide window: lam^3 off by more than 3e-3")''')

rep('''print("  diagram          I  V  L = I - V + 1   hbar power in W")
for name, n, ext, edges, _ in named:
    form = hand(edges, n, ext)
    internal = [e for e in form if e[0] >= ext and e[1] >= ext]
    _, _, loops = classify(form, n, ext)
    print("  %-16s %2d %2d  %4d" % (name, len(internal), n, loops) + "            hbar^%d" % (loops + ext - 1 if ext else loops))''',
'''print("  diagram           E   I  V   L = I - V + 1   weight in W[J]")
for name, n, ext, edges, _ in named:
    form = hand(edges, n, ext)
    internal = [e for e in form if e[0] >= ext and e[1] >= ext]
    _, _, loops = classify(form, n, ext)
    print("  %-16s %2d  %2d %2d   %6d          hbar^%d" % (name, ext, len(internal), n, loops, loops))''')

rep('''    lamc = g * np.exp(1j * (np.pi - 1e-9))''', '''    lamc = g * np.exp(1j * (np.pi - 1e-13))''')

rep('''print("  2k   Taylor of (1/2) ln(1 + lam phi^2/2): (2k)! x coeff   rings (-1)^(k+1) (2k)!/(2^(k+1) k)   exact series")
ring_ok = True
for k in (1, 2, 3):
    taylor = math.factorial(2 * k) * F(1, 2) * F((-1) ** (k + 1), k) * F(1, 2**k)
    ring = F((-1) ** (k + 1) * math.factorial(2 * k), 2 ** (k + 1) * k)
    exact = {1: s2["Gamma2"][1], 2: s2["Gamma4"][2], 3: gam6[3]}[k]
    print("  %2d   %s lam^%d%s %s lam^%d%s %s lam^%d" % (2 * k, taylor, k, " " * (39 - len(str(taylor))),
                                                     ring, k, " " * (33 - len(str(ring))), exact, k))
    ring_ok = ring_ok and taylor == ring == exact''',
'''print("  Gamma^(2k) at one loop: Taylor of (1/2) ln(1 + lam phi^2/2) | ring count (-1)^(k+1) (2k)!/(2^(k+1) k) | known")
ring_ok = True
for k in (1, 2, 3):
    taylor = math.factorial(2 * k) * F(1, 2) * F((-1) ** (k + 1), k) * F(1, 2**k)
    ring = F((-1) ** (k + 1) * math.factorial(2 * k), 2 ** (k + 1) * k)
    exact = {1: s2["Gamma2"][1], 2: s2["Gamma4"][2], 3: gam6[3]}[k]
    print("  2k = %d:  %5s lam^%d  |  %5s lam^%d  |  %5s lam^%d" % (2 * k, taylor, k, ring, k, exact, k))
    ring_ok = ring_ok and taylor == ring == exact''')

rep('''CHECK_CLOSE(float(F(dfact(79), 24**20 * math.factorial(20))) / ((2 / 3) ** 20 * math.factorial(19) / (math.pi * math.sqrt(2))),
            float(corr), 1e-3, "first correction from c_1 of the instanton sector")''',
'''c20 = float(F(dfact(79), 24**20 * math.factorial(20)))
lead20 = (2 / 3) ** 20 * math.factorial(19) / (math.pi * math.sqrt(2))
res = sum(float(ck) * (-1.5) ** k * math.factorial(19 - k) / math.factorial(19)
          for k, ck in enumerate(qfd.zero_dim_series(4)["Z"]))
print("  with c_0..c_4 of Z itself: sum_k c_k (-3/2)^k (n-1-k)!/(n-1)! = %.6f" % res)
CHECK_CLOSE(c20 / lead20, float(corr), 1e-3, "first correction from c_1")
CHECK_CLOSE(c20 / lead20, res, 1e-5, "low orders reappear in the large-order corrections")''')

rep('''    if phi == 0.0:
        CHECK_CLOSE(gex, -math.log(z_bessel(1.0)), 1e-12, "Gamma(0) = -ln Z(1)")
        CHECK(abs(o2 - gex) > abs(o1 - gex), "at phi = 0 the two-loop term overshoots")''',
'''    if phi == 0.0:
        CHECK_CLOSE(gex, -math.log(z_bessel(1.0)), 1e-12, "Gamma(0) = -ln Z(1)")
        CHECK(abs(o2 - gex) > 0.03, "at phi = 0 the two-loop result is still off by > 0.03")''')
open('ch03.py','w').write(src)
