# List every Markdown link in a chapter with its target heading; flag unresolved anchors,
# mismatched §-numbers, and bare unlinked §N.k / Chapter N references.
import re, sys, os, unicodedata
D=os.path.expanduser('~/Projects/examples-wt/books-qfd/quantum-field-dynamics/book')
def slug(h):
    h=h.strip().lower()
    out=''
    for ch in h:
        if ch.isalnum() or ch in '-_ ': out+=ch
        elif unicodedata.category(ch).startswith('L') or unicodedata.category(ch).startswith('N'): out+=ch
    return out.replace(' ','-')
heads={}
for f in sorted(os.listdir(D)):
    if not f.endswith('.md'): continue
    hs={}
    for line in open(os.path.join(D,f)):
        m=re.match(r'^(#+) (.*)',line)
        if m: hs[slug(m.group(2))]=m.group(2).strip()
    heads[f]=hs
f=sys.argv[1]
text=open(os.path.join(D,f)).read()
lines=text.split('\n')
for i,line in enumerate(lines,1):
    if line.startswith('    ') or line.startswith('```'): pass
    for m in re.finditer(r'\[([^\]]+)\]\(([^)#]*)(#[^)]*)?\)',line):
        t,fn,anc=m.group(1),m.group(2) or f,(m.group(3) or '')[1:]
        if fn.startswith('http'): continue
        if fn not in heads: print(f'{i}: BAD FILE {fn}'); continue
        if anc:
            h=heads[fn].get(anc)
            if h is None: print(f'{i}: BAD ANCHOR [{t}]({fn}#{anc})'); continue
        else: h='(file) '+list(heads[fn].values())[0]
        num=re.search(r'§(\d+(?:\.\d+)*)',t); flag=''
        if num and not h.startswith(num.group(1)+' '): flag='  <-- MISMATCH'
        cm=re.search(r'Chapters? (\d+)',t)
        if cm and not fn.startswith('%02d'%int(cm.group(1))): flag+=' <-- CHAPTER MISMATCH'
        print(f'{i}: [{t}] -> {fn[:2]} {h}{flag}')
    stripped=re.sub(r'\[[^\]]*\]\([^)]*\)','',line)
    for m in re.finditer(r'(§\s?\d+(?:\.\d+)*|Section \d+\.\d+|[Ss]ub chapter \d+\.\d+|Chapters? \d+)',stripped):
        ctx=stripped[max(0,m.start()-60):m.end()+20]
        if re.search(r'book|Chapter \d+ —',ctx): continue
        print(f'{i}: BARE? {m.group(0)} :: ...{ctx}...')
