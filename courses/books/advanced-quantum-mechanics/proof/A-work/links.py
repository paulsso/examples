import re, sys, os, unicodedata
d = sys.argv[1]
files = sorted(f for f in os.listdir(d) if f.endswith('.md'))
def slug(h):
    s = h.strip().lower()
    s = re.sub(r'[^\w\- ]', '', s)
    return s.replace(' ', '-')
anchors = {}
heads = {}
for f in files:
    a = set(); hs = {}
    for line in open(os.path.join(d, f)):
        m = re.match(r'^(#+) (.*)', line)
        if m:
            a.add(slug(m.group(2)))
            mm = re.match(r'(\d+(?:\.\d+)*) ', m.group(2))
            if mm: hs[mm.group(1)] = slug(m.group(2))
    anchors[f] = a; heads[f] = hs
for f in files:
    txt = open(os.path.join(d, f)).read()
    in_code = False
    for ln, line in enumerate(txt.split('\n'), 1):
        if line.startswith('```'): in_code = not in_code
        if in_code: continue
        for m in re.finditer(r'\[([^\]]*)\]\(([^)]*)\)', line):
            text, tgt = m.groups()
            if tgt.startswith('http'): continue
            if '#' in tgt:
                fn, anc = tgt.split('#', 1)
            else:
                fn, anc = tgt, ''
            fn = fn or f
            if fn not in anchors:
                print(f'{f}:{ln}: missing file {tgt}'); continue
            if anc and anc not in anchors[fn]:
                print(f'{f}:{ln}: missing anchor {tgt}')
            # text vs target
            mt = re.match(r'§(\d+(?:\.\d+)*)', text)
            if mt and anc:
                num = mt.group(1)
                want = heads[fn].get(num)
                if want != anc: print(f'{f}:{ln}: text {text} -> {tgt} (expected {want})')
            mc = re.match(r'(?:Chapter|Sub chapter) (\d+(?:\.\d+)*)', text)
            if mc:
                num = mc.group(1)
                if '.' not in num:
                    if not fn.startswith(f'{int(num):02d}-'): print(f'{f}:{ln}: text {text} -> {tgt}')
                    if anc and heads[fn].get(num) and False: pass
                else:
                    want = heads[fn].get(num)
                    if want != anc: print(f'{f}:{ln}: text {text} -> {tgt} (expected {want})')
        # bare references
        stripped = re.sub(r'\[[^\]]*\]\([^)]*\)', '', line)
        stripped = re.sub(r'the quantum mechanics book, §[\d.–, and§]+', '', stripped)
        stripped = re.sub(r'computational-physics book, §[\d.–, and§]+', '', stripped)
        for m in re.finditer(r'(§\s?\d+(?:\.\d+)*|Sub chapter \d+\.\d+|Section \d+\.\d+|[Cc]hapters? \d+)', stripped):
            print(f'{f}:{ln}: BARE {m.group(0)!r}: ...{stripped[max(0,m.start()-60):m.end()+20]}...')
