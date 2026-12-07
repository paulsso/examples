import sys
p = sys.argv[1]
s = open(p).read()
R = [
('''for n in (0, 5, 10, 20, 30):
    CHECK_CLOSE(errs[n][0], errs[n][1], 0.05 * abs(errs[n][1]), f"n = {n}: formula within 5%")''',
'''for n in (0, 5, 10, 20, 30, 40):
    CHECK_CLOSE(errs[n][0], errs[n][1], 0.01 * abs(errs[n][1]), f"n = {n}: formula within 1%")
CHECK(errs[50][0] - errs[50][1] > 0.37, "n = 50: walls lift the level by almost 0.4")''',
),
('''CHECK_CLOSE(rel, 1e-4, 0.03, "5.32 achieved")''',
'''CHECK_CLOSE(rel, 1e-4, 0.03, "5.32 achieved")
CHECK_CLOSE(math.sqrt(16e-4), 0.04, 1e-12, "5.32 E_0 needs h = 0.04")
e_h04, _ = qm.fd_oscillator_levels(499, 20.0, 1)
CHECK_CLOSE(abs(e_h04[0] - 0.5) / 0.5, 1e-4, 0.01, "5.32 E_0 at h = 0.04 has relative error 1e-4")''',
),
('''CHECK(np.sum(good) == first_fail, "5.34 no later level within 1%")''',
'''CHECK(np.sum(good) == first_fail, "5.34 no later level within 1%")
CHECK(first_fail == 54, "5.34 54 levels")
rel54 = (e_399[54] - 54.5) / 54.5
print(f"5.34 relative error at n = 54: {rel54:+.4f}; formula alone reaches 1% near n = 64")
CHECK_CLOSE(rel54, 0.0123, 0.01, "5.34 +1.2% at n = 54")
n_formula = next(n for n in range(400) if 0.05**2 * (2 * n * n + 2 * n + 1) / (32 * (n + 0.5)) > 0.01)
CHECK(n_formula == 64, "5.34 grid formula alone crosses 1% at n = 64")''',
),
('''CHECK_CLOSE(x0_e * 1e9, 8.729, 1e-3, "5.3 x0 = 8.729 nm")''',
"""CHECK_CLOSE(x0_e * 1e9, 8.729, 1e-3, "5.3 x0 = 8.729 nm")

# 5.2 third derivative of the Lennard-Jones potential at the minimum
d3 = 1e-3
v3 = (lj(r_min + 2 * d3) - 2 * lj(r_min + d3) + 2 * lj(r_min - d3) - lj(r_min - 2 * d3)) / (2 * d3**3)
print(f"5.2  third derivative at r_min = {v3:.2f} eps/sigma^3, -1512/r_min^3 = {-1512 / r_min**3:.2f}")
CHECK_CLOSE(v3, -1512 / r_min**3, 1e-4, "5.2 V3 = -1512 eps/r_m^3")""",
),
]
for a,b in R:
    assert a in s, a
    s = s.replace(a,b)
open(p,'w').write(s)
