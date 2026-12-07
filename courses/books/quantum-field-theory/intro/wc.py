import re, sys
text = open(sys.argv[1]).read()
print(len(re.findall(r"\w+", re.sub(r"</?[A-Za-z][A-Za-z0-9]*(?:\s[^<>]*)?>", " ", text))))
