import re, sys, os, glob
d = sys.argv[1]
def slug(h):
    s = h.strip().lower()
    s = re.sub(r'[^\w\- ]', '', s)   # keep word chars, hyphen, space (unicode \w)
    s = s.replace(' ', '-')
    return s
heads = {}
titles = {}
for f in sorted(glob.glob(d + '/*.md')):
    fn = os.path.basename(f)
    hs = {}
    for line in open(f):
        m = re.match(r'^(#+) (.*)', line)
        if m:
            hs[slug(m.group(2))] = m.group(2)
    heads[fn] = hs
for f in sorted(glob.glob(d + '/*.md')):
    fn = os.path.basename(f)
    infence = False
    for i, line in enumerate(open(f), 1):
        if line.startswith('```'):
            infence = not infence
        if infence: continue
        for m in re.finditer(r'\[([^\]]*)\]\(([^)]*)\)', line):
            text, tgt = m.groups()
            if tgt.startswith('http'): continue
            if '#' in tgt:
                file, anc = tgt.split('#', 1)
            else:
                file, anc = tgt, None
            file = file or fn
            if file not in heads:
                print(f'{fn}:{i}: missing file {tgt}'); continue
            if anc and anc not in heads[file]:
                print(f'{fn}:{i}: missing anchor {tgt}')
            # check label vs target
            mm = re.match(r'§(\d+)\.(\d+)(?:\.(\d+))?', text)
            if mm and anc:
                num = '.'.join(x for x in mm.groups() if x)
                h = heads[file].get(anc, '')
                if not h.startswith(num + ' '):
                    print(f'{fn}:{i}: label {text} -> heading "{h}"')
            mm = re.match(r'(?:Chapter|Chapters) (\d+)', text)
            if mm and not file.startswith('%02d' % int(mm.group(1))):
                print(f'{fn}:{i}: label {text} -> file {file}')
            mm = re.match(r'Sub ?chapter (\d+\.\d+)', text)
            if mm and anc:
                h = heads[file].get(anc, '')
                if not h.startswith(mm.group(1) + ' '):
                    print(f'{fn}:{i}: label {text} -> heading "{h}"')
        # bare section refs
        stripped = re.sub(r'\[[^\]]*\]\([^)]*\)', 'LINK', line)
        for m in re.finditer(r'(§\s?\d+\.\d+(?:\.\d+)?|Section \d+\.\d+|Chapter \d+|Sub chapter \d+\.\d+)', stripped):
            ctx = stripped[max(0, m.start()-60):m.end()+5]
            if re.search(r"(book|book's|its|book,|THEORY)[^.]{0,40}$", stripped[max(0,m.start()-60):m.start()]):
                continue
            print(f'{fn}:{i}: BARE {m.group(0)!r}: ...{ctx.strip()}')
