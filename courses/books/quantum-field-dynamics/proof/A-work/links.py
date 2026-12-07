import re, sys, os, glob, unicodedata
B = os.path.expanduser('~/Projects/examples-wt/books-qfd/quantum-field-dynamics/book')
def slug(h):
    s = h.strip().lower()
    out = []
    for ch in s:
        cat = unicodedata.category(ch)
        if ch in ' -':
            out.append('-' if ch == ' ' else '-')
        elif ch == '_' or ch.isalnum():
            out.append(ch)
        elif cat.startswith('L') or cat.startswith('N') or cat.startswith('M'):
            out.append(ch)
    return ''.join(out)
anchors = {}
heads = {}
for f in sorted(glob.glob(B + '/*.md')):
    n = os.path.basename(f)
    anchors[n] = set(); heads[n] = {}
    infence = False
    for line in open(f):
        if line.startswith('```'): infence = not infence
        if infence: continue
        m = re.match(r'^(#+) (.*)', line)
        if m:
            s = slug(m.group(2)); anchors[n].add(s); heads[n][s] = m.group(2).strip()
link = re.compile(r'\[([^\]]+)\]\(([^)#]*)(?:#([^)]*))?\)')
for f in sorted(glob.glob(B + '/*.md')):
    n = os.path.basename(f)
    for i, line in enumerate(open(f), 1):
        for m in link.finditer(line):
            text, tgt, anc = m.groups()
            tf = tgt or n
            if tf not in anchors:
                print(f'{n}:{i}: BAD FILE {tgt}'); continue
            if anc and anc not in anchors[tf]:
                print(f'{n}:{i}: BAD ANCHOR {tf}#{anc} text={text}'); continue
            # number agreement
            tm = re.search(r'(\d+(?:\.\d+)*)', text)
            if anc:
                am = re.match(r'(\d+)', anc)
                hd = heads[tf][anc]
                hm = re.match(r'(?:Chapter )?(\d+(?:\.\d+)*)', hd)
                hn = hm.group(1) if hm else None
                if tm and hn and tm.group(1) != hn:
                    print(f'{n}:{i}: NUM MISMATCH text="{text}" -> "{hd}"')
            else:
                if tm and tf != n:
                    cn = str(int(tf[:2]))
                    if tm.group(1) != cn:
                        print(f'{n}:{i}: CHAPTER MISMATCH text="{text}" -> {tf}')
