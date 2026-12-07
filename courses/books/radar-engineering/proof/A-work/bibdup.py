import re, sys, glob
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-radar/site')
from ssg.book import Bibliography
R='/home/oskar/Projects/examples-wt/books-radar/radar-engineering/'
def entries(path):
    t=open(path).read()
    m=re.search(r'^## Further reading\n(.*?)(?=^## |\Z)', t, re.S|re.M)
    if not m: return []
    items=re.split(r'\n- ', '\n'+m.group(1).strip())
    out=[]
    for it in items:
        it=' '.join(it.split())
        if not it: continue
        it=re.sub(r'\*(.+?)\*', r'<em>\1</em>', it)
        out.append(it)
    return out
b=Bibliography()
files=sorted(glob.glob(R+'book/[01]*.md'))
src={}
for f in files:
    for e in entries(f):
        before=len(b.entries)
        r=b.add_work(e, '')
        if len(b.entries)>before: src[r.n]=f.split('/')[-1]
for e in b.entries:
    print(e.n, src.get(e.n), e.surnames[:2], e.year, re.sub('<.*?>','',e.html)[:70])
