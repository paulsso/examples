import sys
def rep(path, old, new, count=1):
    s = open(path).read()
    n = s.count(old)
    if n != count:
        raise SystemExit(f"{path}: expected {count} occurrence(s), found {n}: {old[:70]!r}")
    s = s.replace(old, new)
    open(path, 'w').write(s)
    print("ok", path, old[:50].replace("\n"," "))
