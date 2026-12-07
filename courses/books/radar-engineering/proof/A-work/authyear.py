import re, glob, sys
sys.path.insert(0,'.')
exec(open('bibdup.py').read().split('for e in b.entries')[0])
have={(e.surnames[0],e.year) for e in b.entries if e.surnames}
allsur={}
for e in b.entries:
    for s in e.surnames: allsur.setdefault(s,set()).add(e.year)
pat=re.compile(r"\b([A-Z][A-Za-zäöüé'\-]+)((?:,? [A-Z]\. ?)?(?: et al\.)?(?:(?:,| and| &) [A-Z][A-Za-z\-]+)*)\s*\(?(?:\d{4}[a-z]?, )?((?:17|18|19|20)\d\d)\b")
for f in sorted(glob.glob(R+'book/[01]*.md')):
    t=open(f).read()
    t=t.split('## Further reading')[0]
    t=re.sub(r'```.*?```','',t,flags=re.S)
    t=re.sub(r'`[^`]*`','',t)
    for ln,line in enumerate(t.split('\n'),1):
        for m in pat.finditer(line):
            s,y=m.group(1),m.group(3)
            if (s,y) not in have:
                print(f.split('/')[-1],ln,repr(m.group(0)), 'known years for', s, allsur.get(s))
