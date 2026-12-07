import re, sys, json
def wsreplace(s, a, b):
    pat = r'\s+'.join(re.escape(w) for w in a.split())
    new, n = re.subn(pat, lambda m: b, s, count=1)
    assert n == 1, a[:70]
    return new
