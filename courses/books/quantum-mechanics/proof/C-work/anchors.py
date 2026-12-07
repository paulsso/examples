import re, sys, os, glob, unicodedata
d = sys.argv[1]
files = sorted(glob.glob(os.path.join(d, '*.md')))
def slug(h):
    h = h.strip().lower()
    out = []
    for ch in h:
        if ch.isalnum() or ch in '-_ ':
            out.append(ch)
        elif unicodedata.category(ch).startswith(('L','N')):
            out.append(ch)
    return ''.join(out).replace(' ', '-')
anchors = {}
for f in files:
    s = set()
    for line in open(f):
        m = re.match(r'^(#{1,6})\s+(.*)', line)
        if m: s.add(slug(m.group(2)))
    anchors[os.path.basename(f)] = s
bad = 0
for f in files:
    b = os.path.basename(f)
    infence = False
    for i, line in enumerate(open(f), 1):
        if line.startswith('```'): infence = not infence
        if infence: continue
        for txt, tgt in re.findall(r'\[([^\]]*)\]\(([^)]*)\)', line):
            if tgt.startswith('http'): continue
            if '#' in tgt:
                fn, a = tgt.split('#', 1)
            else:
                fn, a = tgt, None
            fn = fn or b
            if fn not in anchors:
                print(f'{b}:{i}: missing file {tgt}'); bad += 1; continue
            if a and a not in anchors[fn]:
                print(f'{b}:{i}: bad anchor {tgt}  [{txt}]'); bad += 1
            # text vs target consistency
            m = re.match(r'§(\d+)\.(\d+)(?:\.(\d+))?', txt)
            if m and a:
                want = m.group(1)+m.group(2)+(m.group(3) or '')
                if not a.startswith(want + '-'):
                    print(f'{b}:{i}: text/anchor mismatch [{txt}]({tgt})'); bad += 1
                if fn != b and not fn.startswith('%02d' % int(m.group(1))):
                    print(f'{b}:{i}: chapter file mismatch [{txt}]({tgt})'); bad += 1
            m = re.match(r'Chapter (\d+)', txt)
            if m and not fn.startswith('%02d' % int(m.group(1))):
                print(f'{b}:{i}: chapter mismatch [{txt}]({tgt})'); bad += 1
print('bad', bad)
