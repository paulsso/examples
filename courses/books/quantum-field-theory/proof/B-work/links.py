import re, sys, os, glob
d = sys.argv[1]
files = sorted(glob.glob(os.path.join(d, '*.md')))
def slug(h):
    s = h.strip().lower()
    s = re.sub(r'[^\w\- ]', '', s)
    return s.replace(' ', '-')
anchors = {}
heads = {}
for f in files:
    a = set(); hh = {}
    infence = False
    for line in open(f):
        if line.startswith('```'): infence = not infence
        if infence: continue
        m = re.match(r'^(#+) (.*)', line)
        if m:
            sl = slug(m.group(2)); a.add(sl); hh[sl] = m.group(2).strip()
    anchors[os.path.basename(f)] = a; heads[os.path.basename(f)] = hh
for f in files:
    b = os.path.basename(f)
    for n, line in enumerate(open(f), 1):
        for m in re.finditer(r'\[([^\]]*)\]\(([^)]*)\)', line):
            text, tgt = m.group(1), m.group(2)
            if tgt.startswith('http'): continue
            if '#' in tgt:
                fn, an = tgt.split('#', 1)
            else:
                fn, an = tgt, None
            fn = fn or b
            if fn not in anchors:
                print(f'{b}:{n}: MISSING FILE {tgt}'); continue
            if an and an not in anchors[fn]:
                print(f'{b}:{n}: MISSING ANCHOR {tgt} [{text}]'); continue
            # compare text number to target
            mt = re.match(r'§(\d+(?:\.\d+)*)', text)
            if mt and an:
                num = mt.group(1).replace('.', '')
                if not an.startswith(num + '-'):
                    print(f'{b}:{n}: TEXT/TARGET MISMATCH [{text}]({tgt})')
            mc = re.match(r'Chapter (\d+)', text)
            if mc:
                if not fn.startswith('%02d' % int(mc.group(1))):
                    print(f'{b}:{n}: CHAPTER MISMATCH [{text}]({tgt})')
