import re,sys
# find bare (unlinked) Chapter N / §N.k / Section N.k / Sub chapter N.k references
for fn in sys.argv[1:]:
    for i,line in enumerate(open(fn),1):
        if line.startswith('```') : pass
        # remove links [text](target)
        s=re.sub(r'\[[^\]]*\]\([^)]*\)','[LINK]',line)
        s=re.sub(r'`[^`]*`','`C`',s)
        for m in re.finditer(r'(?<![\w-])((?:its |the python-audio course, |the computational-physics book, |the quantum mechanics book, |python-audio course, )?)(Chapters? \d+|§\s?\d+(?:\.\d+)*|Sections? \d+(?:\.\d+)*|Sub ?chapters? \d+(?:\.\d+)*)',s):
            pre=m.group(1)
            ctx=s[max(0,m.start()-50):m.end()+10].strip()
            if pre: continue
            # skip sister-book contexts nearby
            if re.search(r'(python-audio|computational-physics|quantum mechanics|THEORY)',s[max(0,m.start()-60):m.start()]): 
                print(f"{fn}:{i}: [SISTER?] {ctx}"); continue
            print(f"{fn}:{i}: {ctx}")
