# usage: ed.py file  (reads replacement pairs from stdin as python list of (old,new))
import sys, ast
fn = sys.argv[1]
pairs = ast.literal_eval(sys.stdin.read())
s = open(fn).read()
for old, new in pairs:
    c = s.count(old)
    if c != 1:
        print(f"COUNT {c} for: {old[:70]!r}"); sys.exit(1)
    s = s.replace(old, new)
open(fn, 'w').write(s)
print("ok", len(pairs))
