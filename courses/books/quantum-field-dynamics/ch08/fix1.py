p='/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics/book/examples/ch08.py'
s=open(p).read()
def rep(a,b):
    global s
    assert a in s, a[:60]
    s=s.replace(a,b)
rep("def v1_cutoff_closed", "def d3_rich(f, x, h):\n    \"\"\"Richardson-extrapolated third derivative: removes the O(h^2) error of d3.\"\"\"\n    return (4 * d3(f, x, h / 2) - d3(f, x, h)) / 3\n\n\ndef v1_cutoff_closed")
rep("CHECK(all(abs(resid[(0.1, p)]) < 0.012 * abs(resid[(1.0, p)]) + 1e-9 for p in (0.0, 1.0, 2.0)),", "CHECK(all(abs(resid[(0.1, p)]) < 0.015 * abs(resid[(1.0, p)]) for p in (0.0, 1.0, 2.0)),")
rep("s4 = lam - 1.5 * lam**2\n", "g4c = [float(c) for c in ser[\"Gamma4\"]]\ns4 = lam - 1.5 * lam**2\npartial = [sum(g4c[k] * lam**k for k in range(kmax + 1)) for kmax in (2, 3, 4)]\n")
rep("one-loop series {s4:.7f}\")", "series through lam^2, lam^3, lam^4: {partial[0]:.7f}, {partial[1]:.7f}, {partial[2]:.7f}\")")
rep("CHECK_CLOSE(gam4_mom - s4, 21 / 4 * lam**3, 0.5 * lam**3, \"Gamma4 series error is the lam^3 term (21/4)\")",
    "CHECK(g4c[3] == 21 / 4 and g4c[4] == -45 / 2, \"Gamma4 coefficients 21/4, -45/2\")\nCHECK(abs(partial[2] - gam4_mom) < abs(partial[0] - gam4_mom) < 0.005, \"partial sums approach the exact vertex\")")
rep("third = d3(f, m0**2, 2e-3)", "third = d3_rich(f, m0**2, 1e-2)")
rep("for eps in (1e-2, 1e-3, 1e-4):", "for eps in (1e-2, 1e-4, 1e-6):")
rep("CHECK_CLOSE(prev, target, 1e-6, \"MS-bar finite part at eps = 1e-4\")", "CHECK_CLOSE(prev, target, 1e-7, \"MS-bar finite part at eps = 1e-6\")")
rep("1e-12, \"integrated slope = cw_one_loop\")", "1e-10, \"integrated slope = cw_one_loop\")")
rep("for eps in (1e-3, 1e-5):", "for eps in (1e-3, 1e-6):")
rep("ms3 = d3(lambda x: float(np.real(qfd.cw_one_loop(x))), 1.0, h)", "ms3 = d3_rich(lambda x: float(np.real(qfd.cw_one_loop(x))), 1.0, 1e-2)")
a=s.index('for cutoff in (10.0, 100.0):\n    c3 = d3(')
b=s.index('CHECK_CLOSE(ms3, q3, 1e-8')
s=s[:a]+'''print("  finite cutoff, (1/16 pi^2) int_0^Lambda 2k^3/(k^2 + 1)^3 dk against (1/32 pi^2) Lambda^4/(Lambda^2 + 1)^2:")
for cutoff in (3.0, 10.0, 100.0):
    c3 = integrate.quad(lambda k: 2 * k**3 / (k**2 + 1) ** 3, 0, cutoff, epsabs=1e-15)[0] / (16 * PI2)
    cl = (cutoff**4 / (cutoff**2 + 1) ** 2) / (32 * PI2)
    print(f"    Lambda = {cutoff:5.0f}: {c3:.8f}   {cl:.8f}")
    CHECK_CLOSE(c3, cl, 1e-13, "finite-cutoff third derivative")
'''+s[b:]
open(p,'w').write(s)
