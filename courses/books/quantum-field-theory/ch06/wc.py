import re, sys
t = open(sys.argv[1]).read()
W = lambda s: len(re.findall(r"\w+", s))
for s in re.split(r'(?m)^(?=### |## )', t):
    h = s.splitlines()[0][:60]
    tb = sum(W(b) for b in re.findall(r'```text\n(.*?)```', s, re.S))
    cb = sum(W(b) for b in re.findall(r'```python\n(.*?)```', s, re.S))
    m = re.search(r'#### Exercises(.*)', s, re.S)
    ex = W(m.group(1)) if m else 0
    print(f"{W(s):6d} text {tb:4d} code {cb:4d} exer {ex:4d}  {h}")
print(W(t))
