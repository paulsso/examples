import re,sys,glob
for f in sorted(glob.glob('*.md')):
    intext=False
    for i,l in enumerate(open(f),1):
        if l.startswith('```'): intext=not intext; continue
        if intext or l.startswith('# '): continue
        s=re.sub(r'\[[^\]]*\]\([^)]*\)','[LINK]',l)
        s=re.sub(r'(computational-physics book|C book|python-audio[^,]*),? ?§[\d.–-]+( and §[\d.]+)?','SISTER',s)
        for m in re.finditer(r'(Chapters? \d+|§\s?\d+(\.\d+)*|Sections? \d+(\.\d+)*)',s):
            print(f"{f}:{i}: {m.group(0)} :: {s.strip()[:150]}")
