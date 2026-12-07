import re, sys, glob, os
for f in sorted(glob.glob('*.md')):
    infence=False
    for n,line in enumerate(open(f),1):
        if line.startswith('```'): infence = not infence; continue
        if infence or line.startswith('#'): continue
        # remove links
        l = re.sub(r'\[[^\]]*\]\([^)]*\)', 'LINK', line)
        for m in re.finditer(r'(§\s?\d+(\.\d+)*|\bSections? \d+(\.\d+)*|\b[Cc]hapters? \d+|\bsub ?chapter \d+(\.\d+)*)', l):
            pre = l[max(0,m.start()-60):m.start()]
            if re.search(r'book,?\s*(and\s*)?$', pre) or re.search(r'(Peskin|Schroeder|Schwartz|Srednicki|Weinberg|Zee|Tong|Mandl|Shaw|P&S|Jackson|Sakurai)[^.]*$', pre):
                continue
            print(f'{f}:{n}: ...{l[max(0,m.start()-50):m.end()+10].strip()}')
