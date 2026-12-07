import re, sys, pathlib
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qfd/site')
from ssg.slug import Slugger
B = pathlib.Path('/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics/book')
files = sorted(B.glob('*.md'))
heads = {}
for f in files:
    s = Slugger(); d = {}
    infence = False
    for line in f.read_text().splitlines():
        if line.startswith('```'):
            infence = not infence; continue
        if infence: continue
        m = re.match(r'^(#+)\s+(.*)$', line)
        if m:
            d[s.slug(m.group(2))] = m.group(2)
    heads[f.name] = d
link = re.compile(r'\[([^\]]+)\]\(([^)#]*)(?:#([^)]*))?\)')
only = sys.argv[1] if len(sys.argv) > 1 else None
for f in files:
    if only and not f.name.startswith(only): continue
    infence = False
    for i, line in enumerate(f.read_text().splitlines(), 1):
        if line.startswith('```'):
            infence = not infence; continue
        if infence: continue
        for m in link.finditer(line):
            text, tgt, anc = m.groups()
            tgtf = tgt or f.name
            if tgtf not in heads:
                print(f'{f.name}:{i}: BADFILE {m.group(0)}'); continue
            if anc is None:
                h = '(no anchor)'
            else:
                h = heads[tgtf].get(anc)
                if h is None:
                    print(f'{f.name}:{i}: BADANCHOR {m.group(0)}'); continue
            # compare numbers
            flag = ''
            mt = re.search(r'§\s*([\d.]+\d)', text)
            mc = re.search(r'Chapter (\d+)', text)
            if mt:
                num = mt.group(1)
                hn = re.match(r'([\d.]+\d)', h) if h else None
                if not hn or hn.group(1) != num:
                    flag = '  <<< MISMATCH'
            elif mc:
                if not tgtf.startswith('%02d' % int(mc.group(1))):
                    flag = '  <<< MISMATCH-CH'
            print(f'{f.name}:{i}: [{text}] -> {tgtf}#{anc} = "{h}"{flag}')
        # bare section refs outside links
        stripped = link.sub('', line)
        for m in re.finditer(r'(§\s*\d+(\.\d+)*|Section \d+\.\d+|Chapter \d+)', stripped):
            ctx = stripped[max(0, m.start()-60):m.end()+20]
            print(f'{f.name}:{i}: BARE "{m.group(0)}"  ...{ctx}...')
