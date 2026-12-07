import re,sys
for fn in sys.argv[1:]:
    for i,l in enumerate(open(fn),1):
        s=re.sub(r'\[[^\]]*\]\([^)]*\)','',l)
        for m in re.finditer(r'(Chapters? \d+[^ ,.;:)]*|§\s?\d+(\.\d+)*|Section \d+(\.\d+)*)',s):
            ctx=s[max(0,m.start()-60):m.end()+10].strip()
            print(f"{fn}:{i}: {ctx}")
