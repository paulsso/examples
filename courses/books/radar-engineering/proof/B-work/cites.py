import re,glob
files=sorted(glob.glob('[01][0-9]-*.md'))
bib=[]  # (surnames, year, file)
for fn in files:
    txt=open(fn).read()
    if '## Further reading' not in txt: continue
    fr=txt.split('## Further reading',1)[1]
    items=re.split(r'\n- ', '\n'+fr)[1:]
    for line in items:
        line='- '+' '.join(x.strip() for x in line.splitlines())
        yr=re.findall(r'\b(1[89]\d\d|20[0-2]\d)\b',line)
        y=yr[-1] if yr else None
        auth=re.split(r',\s*[*"“]',line[2:],1)[0]
        bib.append((auth,y,fn,line[:90]))
surn={}
for a,y,fn,l in bib:
    for nm in re.findall(r'\b([A-Z][a-zà-ÿ\'-]+(?:\s[A-Z][a-z]+)?)\b',a):
        pass
# text mentions: Name (year), Name and Name (year), Name et al. year, (Name year)
pat=re.compile(r"((?:[A-Z][\w'’-]+(?:\s(?:and|&)\s[A-Z][\w'’-]+|,\s[A-Z][\w'’-]+)*(?:\set al\.)?))\s\(?((?:1[89]|20)\d\d)\)?")
for fn in files:
    body=open(fn).read().split('## Further reading')[0]
    paras=re.split(r'\n\s*\n',body)
    for i,line in enumerate(paras,1):
        if line.startswith('    ') or line.startswith('```'): continue
        line=' '.join(line.split())
        for m in pat.finditer(line):
            names,yr=m.group(1),m.group(2)
            first=re.split(r'\s(?:and|&)\s|,\s|\set al\.',names)[0].split()[-1]
            if first in ('Chapter','Example','Exercise','In','The','Section','From','Since','At','By','For','dB','MHz','GHz','km','Hz','THEORY'): continue
            hits=[(a,y,f) for a,y,f,l in bib if re.search(r'\b'+re.escape(first)+r'\b',a)]
            ok=[h for h in hits if h[1]==yr]
            if not ok:
                print(f"{fn}:{i}: '{names} {yr}' -> entries: {[(h[1],h[2]) for h in hits] or 'NONE'}")
