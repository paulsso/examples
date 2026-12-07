"""Apply exact replacements from a file of blocks: <<<OLD ... === NEW ... >>>"""
import sys, re
path, spec = sys.argv[1], sys.argv[2]
s = open(path).read()
blocks = open(spec).read().split("<<<\n")[1:]
for b in blocks:
    old, new = b.split("\n===\n")
    new = new.rsplit("\n>>>", 1)[0]
    if old not in s:
        print("NOT FOUND:", old[:80]); sys.exit(1)
    if s.count(old) > 1:
        print("AMBIGUOUS:", old[:80]); sys.exit(1)
    s = s.replace(old, new)
open(path, "w").write(s)
print("applied", len(blocks))
