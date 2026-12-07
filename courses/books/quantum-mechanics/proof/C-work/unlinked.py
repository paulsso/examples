import re, sys
f = sys.argv[1]
infence = False
for i, line in enumerate(open(f), 1):
    if line.startswith('```'): infence = not infence; continue
    if infence or line.startswith('#'): continue
    s = re.sub(r'\[[^\]]*\]\([^)]*\)', 'LINK', line)
    # remove sister book mentions
    s2 = re.sub(r'(computational-physics book|C book|c-programming book|the [a-z-]+ book),? (§|Section |Chapter |Chapters )[\d.]+', 'SISTER', s)
    for m in re.finditer(r'(Sections? \d+\.\d+(\.\d+)?|§\s?\d+\.\d+(\.\d+)?|Chapters? \d+( and \d+)?|[Ss]ub ?chapter \d+\.\d+)', s2):
        ctx = s2[max(0, m.start()-40): m.end()+30].replace('\n', ' ')
        print(f'{i}: {m.group(0)!r}  ...{ctx}...')
