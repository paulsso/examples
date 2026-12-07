import re,sys,glob,os
D=os.path.expanduser('~/Projects/examples-wt/books-aqm/advanced-quantum-mechanics/book')
def slug(h):
    s=h.strip().lower()
    s=re.sub(r'[^\w\- ]','',s)
    return s.replace(' ','-')
anch={}; heads={}
for f in sorted(glob.glob(D+'/*.md')):
    b=os.path.basename(f); anch[b]={}
    for l in open(f):
        m=re.match(r'(#+) (.*)',l)
        if m: anch[b][slug(m.group(2))]=m.group(2).strip()
for f in sorted(glob.glob(D+'/*.md')):
    b=os.path.basename(f)
    for i,l in enumerate(open(f),1):
        for txt,tgt in re.findall(r'\[([^\]]+)\]\(([^)]+)\)',l):
            if tgt.startswith('http'): continue
            fn,_,a=tgt.partition('#'); fn=fn or b
            if fn not in anch: print(b,i,'BADFILE',tgt); continue
            if a and a not in anch[fn]: print(b,i,'BADANCHOR',txt,tgt); continue
            # check label numbers vs target
            m=re.match(r'§(\d+(?:\.\d+)*)',txt)
            if m and a:
                h=anch[fn][a]
                if not h.startswith(m.group(1)+' '): print(b,i,'MISMATCH',txt,'->',h)
            m=re.match(r'Chapter (\d+)',txt)
            if m and not fn.startswith('%02d'%int(m.group(1))): print(b,i,'CHMISMATCH',txt,tgt)
        # bare refs
        s=re.sub(r'\[[^\]]*\]\([^)]*\)','',l)
        s=re.sub(r'the (quantum mechanics|computational-physics) book, §[\d.–\-, §]+','',s)
        for m in re.finditer(r'(§\d+(\.\d+)*|Section \d+\.\d+|Chapter \d+)',s):
            print(b,i,'BARE',m.group(0),'|',s.strip()[max(0,m.start()-60):m.end()+30])
