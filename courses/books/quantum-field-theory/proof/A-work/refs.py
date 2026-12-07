import re, sys
for fn in sys.argv[1:]:
    lines = open(fn).read().split('\n')
    incode = False
    for i, l in enumerate(lines, 1):
        if l.startswith('```'): incode = not incode; continue
        if incode or l.startswith('#'): continue
        s = re.sub(r'\[[^\]]*\]\([^)]*\)', 'LINK', l)
        for m in re.finditer(r'(Chapters?|§|Sub chapter|Section) ?(\d+(?:\.\d+)*)', s):
            pre = s[max(0, m.start()-45):m.start()]
            if re.search(r'(book|book,|its|book\'s|book’s)\s*(Chapter|§)?\s*$', pre) or re.search(r'book, (§[\d.]+(–[\d.]+)?,? (and )?)*$', pre):
                continue
            if 'book' in pre and re.search(r'(and|,) ?$', pre): continue
            print(f"{fn}:{i}: ...{s[max(0,m.start()-40):m.end()+20]}")
