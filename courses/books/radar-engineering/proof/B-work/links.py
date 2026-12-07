import re,sys,glob,os
def slug(h):
    s=h.strip().lower()
    s=re.sub(r'[^\w\- ]','',s)
    return s.replace(' ','-')
anchors={}
for fn in sorted(glob.glob('*.md')):
    a=set()
    for line in open(fn):
        m=re.match(r'^(#+) (.*)',line)
        if m: a.add(slug(m.group(2)))
    anchors[fn]=a
for fn in sys.argv[1:]:
    for i,line in enumerate(open(fn),1):
        for m in re.finditer(r'\[([^\]]*)\]\(([^)]*)\)',line):
            text,tgt=m.groups()
            if tgt.startswith('http'): continue
            f,_,anc=tgt.partition('#')
            f=f or fn
            if f not in anchors: print(f"{fn}:{i}: MISSING FILE {tgt}"); continue
            if anc and anc not in anchors[f]: print(f"{fn}:{i}: MISSING ANCHOR {tgt}")
            mm=re.match(r'§\s?(\d+)\.(\d+)(?:\.(\d+))?',text)
            if mm:
                want=''.join(x for x in mm.groups() if x)
                ch=int(mm.group(1))
                if not anc.startswith(want+'-') : print(f"{fn}:{i}: TEXT/ANCHOR MISMATCH [{text}]({tgt})")
                if not f.startswith(f"{ch:02d}-"): print(f"{fn}:{i}: TEXT/FILE MISMATCH [{text}]({tgt})")
            mm=re.match(r'Chapters? (\d+)',text)
            if mm:
                ch=int(mm.group(1))
                if not f.startswith(f"{ch:02d}-"): print(f"{fn}:{i}: CHAPTER/FILE MISMATCH [{text}]({tgt})")
                if anc and not anc.startswith(f"chapter-{ch}-") and not anc.startswith(f"{ch}"): print(f"{fn}:{i}: CHAPTER anchor odd [{text}]({tgt})")
