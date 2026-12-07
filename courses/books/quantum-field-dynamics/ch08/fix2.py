p='/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics/book/examples/ch08.py'
s=open(p).read()
def rep(a,b):
    global s
    assert a in s, a[:60]
    s=s.replace(a,b)
rep("""for eps in (1e-2, 1e-4, 1e-6):
    i1 = float(qfd.loop_integral_dimreg(4 - 2 * eps, 1, m2))
    fin = 0.5 * (i1 - pole(eps))
    print(f"  {eps:7.0e}    {fin:.8f}")
    prev = fin
""", """fins = {}
for eps in (1e-2, 1e-3, 1e-4):
    i1 = float(qfd.loop_integral_dimreg(4 - 2 * eps, 1, m2))
    fins[eps] = 0.5 * (i1 - pole(eps))
    print(f"  {eps:7.0e}    {fins[eps]:.8f}")
prev = (10 * fins[1e-4] - fins[1e-3]) / 9
print(f"  linear extrapolation to eps = 0: {prev:.8f}")
CHECK_CLOSE((fins[1e-3] - target) / (fins[1e-4] - target), 10.0, 0.05, "error linear in eps")
""")
rep('CHECK_CLOSE(prev, target, 1e-7, "MS-bar finite part at eps = 1e-6")', 'CHECK_CLOSE(prev, target, 1e-9, "MS-bar finite part extrapolated")')
rep("""for eps in (1e-3, 1e-6):
    i1 = float(qfd.loop_integral_dimreg(4 - 2 * eps, 1, m2))
    fin = ((3 - 2 * eps) * 0.5 * i1 - 3 * 0.5 * pole(eps)) / 3
    print(f"  eps = {eps:.0e}: {fin:.8f}")
""", """fins = {}
for eps in (1e-3, 1e-4):
    i1 = float(qfd.loop_integral_dimreg(4 - 2 * eps, 1, m2))
    fins[eps] = ((3 - 2 * eps) * 0.5 * i1 - 3 * 0.5 * pole(eps)) / 3
    print(f"  eps = {eps:.0e}: {fins[eps]:.8f}")
fin = (10 * fins[1e-4] - fins[1e-3]) / 9
print(f"  linear extrapolation to eps = 0: {fin:.8f}")
""")
rep('CHECK_CLOSE(fin, want, 1e-7, "gauge boson finite part")', 'CHECK_CLOSE(fin, want, 1e-9, "gauge boson finite part")')
open(p,'w').write(s)
