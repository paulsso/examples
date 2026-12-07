import re, sys
p = sys.argv[1]
s = open(p).read()

def block(s, n):
    """Return (start, end) of the '# --- Example 5.n' block."""
    a = s.index(f"# --- Example 5.{n} ")
    m = re.compile(r"^(# --- Example|# =====)", re.M)
    b = m.search(s, a + 5).start()
    return a, b

# 1. old 5.7 -> silent checks
a, b = block(s, 7)
s = s[:a] + '''# zero-point ratio of H2 and D2 quoted in the text of 5.1.2
ratio_md_mp = sc.physical_constants["deuteron-proton mass ratio"][0]
CHECK_CLOSE(1 / math.sqrt(ratio_md_mp), 1 / math.sqrt(2), 5e-4, "ZPE ratio sqrt(m_p/m_d) close to 1/sqrt 2")


''' + s[b:]

# 2. delete old 5.24
a, b = block(s, 24)
s = s[:a] + s[b:]

# 3. swap old 5.22 (grid) and 5.23 (squeezed), editing the squeezed block
a22, b22 = block(s, 22)
a23, b23 = block(s, 23)
g = s[a22:b22]
q = s[a23:b23]
old_grid_lines = q[q.index("# the same packet on the h = 0.05 grid"):]
q = q.replace(old_grid_lines, '''peak = (sig_s**2 + 1 / (4 * sig_s**2)) / 2
psi_q = np.exp(-1j * (ns + 0.5) * math.pi / 4) * c_s
prod_q = qm.operator_spread(xm_s, psi_q) * qm.operator_spread(pm_s, psi_q)
db = 10 * math.log10(sig_s**2 / 0.5)
print(f"dx^2 at t = 0 is {sig_s**2 / 0.5:.3f} of the vacuum value, {db:.2f} dB; dx dp at t = pi/4 is {prod_q:.6f}")
CHECK_CLOSE(prod_q, peak, 1e-10, "dx dp(pi/4) = (sigma^2 + 1/(4 sigma^2))/2")
CHECK_CLOSE(peak, 1.0816582, 1e-7, "peak product")
CHECK_CLOSE(db, -6.1083, 1e-4, "squeezing in dB")
for t in (0.0, math.pi / 8, math.pi / 4, math.pi / 2):
    psi = np.exp(-1j * (ns + 0.5) * t) * c_s
    CHECK(qm.operator_spread(xm_s, psi) * qm.operator_spread(pm_s, psi) >= 0.5 - 1e-12, "Heisenberg respected")


''')
s = s[:a22] + q + g + s[b23:]

# 4. renumber examples
emap = {8:7, 9:8, 10:9, 11:10, 12:11, 13:12, 14:13, 15:14, 16:15, 17:16, 18:17, 19:18, 20:19, 21:20,
        23:21, 22:22, 25:23, 26:24, 27:25, 28:26, 29:27}
def ren(m):
    n = int(m.group(2))
    return f"{m.group(1)}5.{emap.get(n, n)}{m.group(3)}"
s = re.sub(r'(example\(")5\.(\d+)(")', ren, s)
s = re.sub(r'(# --- Example )5\.(\d+)( )', ren, s)

# 5. exercises
ex_start = s.index('print("\\n--- Exercise answers")')
head, ex = s[:ex_start], s[ex_start:]
# remove V''' (old 5.2) from exercises and put silently in Example 5.1
a = ex.index("# 5.2 third derivative"); b = ex.index("# 5.8 zero-point")
v3block = ex[a:b]
ex = ex[:a] + ex[b:]
v3block = "\n".join(l for l in v3block.splitlines() if not l.startswith("print(")) + "\n"
v3block = v3block.replace("# 5.2 third derivative", "# the cubic term quoted in the text")
i = head.index("# --- Example 5.2 ")
head = head[:i] + v3block + "\n" + head[i:]
# remove ion (old 5.8)
a = ex.index("# 5.8 zero-point"); b = ex.index("# 5.12 psi_1")
ex = ex[:a] + ex[b:]
xmap = {1:1, 3:2, 12:8, 15:10, 16:11, 17:12, 19:12, 20:14, 22:15, 24:17, 25:18, 27:19, 30:21, 32:22, 34:24}
def xren(m):
    n = int(m.group(2))
    return f"{m.group(1)}5.{xmap[n]}{m.group(3)}"
ex = re.sub(r'((?:print\(f?"|# |CHECK(?:_CLOSE)?\([^"]*f?"))5\.(\d+)(\s)', xren, ex)
s = head + ex
open(p, 'w').write(s)
