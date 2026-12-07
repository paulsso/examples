import re,glob
def slug(h):
    s=h.strip().lower()
    s=re.sub(r'[^\w\- ]','',s)
    return s.replace(' ','-')
anch={}
for f in glob.glob('*.md'):
    anch[f]=set()
    intext=False
    for l in open(f):
        if l.startswith('```'): intext=not intext; continue
        if not intext and l.startswith('#'):
            anch[f].add(slug(l.lstrip('#')))
for f in sorted(glob.glob('*.md')):
    for i,l in enumerate(open(f),1):
        for m in re.finditer(r'\[([^\]]*)\]\(([^)#]*)(#[^)]*)?\)',l):
            txt,fn,a=m.groups()
            tgt=fn or f
            if tgt not in anch: print(f,i,'MISSING FILE',fn); continue
            if a and a[1:] not in anch[tgt]: print(f,i,'MISSING ANCHOR',tgt,a)
            # check § number matches anchor number
            mm=re.match(r'§(\d+(?:\.\d+)*)',txt)
            if mm and a:
                num=mm.group(1).replace('.','')
                if not a[1:].startswith(num+'-'): print(f,i,'NUM MISMATCH',txt,a)
            mc=re.match(r'Chapter (\d+)',txt)
            if mc and fn and not fn.startswith('%02d-'%int(mc.group(1))): print(f,i,'CHAPTER MISMATCH',txt,fn)
