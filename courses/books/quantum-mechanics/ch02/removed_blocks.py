example("2.10", "Solutions superpose")
pa = qm.gaussian_packet(X, 1.0, 2.0, x0=-20.0)
pb = qm.gaussian_packet(X, 0.7, -1.0, x0=15.0)
ca, cb = 0.6, 0.8j
lhs = qm.free_evolve_fft(ca * pa + cb * pb, DX, 7.0)
rhs = ca * qm.free_evolve_fft(pa, DX, 7.0) + cb * qm.free_evolve_fft(pb, DX, 7.0)
e_lin = float(np.max(np.abs(lhs - rhs)))
nrm = qm.position_moments(lhs, X)[0]
ovl = abs(np.vdot(pa, pb) * DX)
print(f"a = 0.6, b = 0.8i; packets at -20 (k0 = 2) and +15 (k0 = -1), t = 7")
print(f"  max |U(a psi_a + b psi_b) - (a U psi_a + b U psi_b)| {lt(e_lin, 1e-13)} 1e-13")
print(f"  overlap |<psi_a|psi_b>| {lt(ovl, 1e-15)} 1e-15;  norm of the superposition = {nrm:.8f} = |a|^2 + |b|^2")
CHECK(e_lin < 1e-13, "evolution is linear")
CHECK(ovl < 1e-15, "far-apart packets are orthogonal")
CHECK_CLOSE(nrm, 1.0, 1e-12, "norm |a|^2 + |b|^2 = 1")



example("2.20", "Late-time spreading and the best starting width")
print("     t     sigma(t)       t/(2 sigma0)   ratio")
for tt in (10.0, 100.0, 1000.0):
    sg = float(qm.gaussian_width(tt, SIGMA0))
    print(f"  {tt:5.0f}   {sg:12.6f}   {tt / 2:10.1f}     {sg / (tt / 2):.6f}")
    CHECK_CLOSE(sg / (tt / 2), math.sqrt(1 + 4 / tt**2), 1e-12, "ratio sqrt(1 + (2 sigma0^2/t)^2)")
print("  width at t = 10 for different starting widths:")
s_opt = math.sqrt(10 / 2)
for s0 in (0.5, 1.0, 2.0, s_opt, 4.0):
    lab = f"{s0:.6f}" if s0 == s_opt else f"{s0:.1f}"
    print(f"    sigma0 = {lab:9s} sigma(10) = {float(qm.gaussian_width(10.0, s0)):.6f}")
res = optimize.minimize_scalar(lambda s: float(qm.gaussian_width(10.0, s)), bounds=(0.1, 10), method="bounded",
                               options={"xatol": 1e-10})
print(f"  numerical minimum at sigma0 = {res.x:.6f}: sigma(10) = {res.fun:.6f} = sqrt(10)")
CHECK_CLOSE(res.x, math.sqrt(5), 1e-6, "best sigma0 = sqrt(t/2)")
CHECK_CLOSE(res.fun, math.sqrt(10), 1e-10, "smallest sigma(t) = sqrt t")

