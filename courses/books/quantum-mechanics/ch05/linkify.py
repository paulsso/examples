import re, sys
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books/site')
from ssg.slug import github_slug
for p in ['p1.md','p2.md','p3.md','p4.md']:
    pass
allt = "".join(open(p).read() for p in ['p1.md','p2.md','p3.md','p4.md'])
heads = {m.group(2): github_slug(m.group(2) + " " + m.group(3)) for m in re.finditer(r"^(#{2,3}) (5\.\d+(?:\.\d+)?) (.+)$", allt, re.M)}
print(heads)
for p in ['p1.md','p2.md','p3.md','p4.md']:
    s = open(p).read()
    s = re.sub(r"\bSection (5\.\d\.\d)\b", lambda m: f"[§{m.group(1)}](#{heads[m.group(1)]})", s)
    open(p,'w').write(s)
