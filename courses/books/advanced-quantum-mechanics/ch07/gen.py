"""Fill @@N@@ markers in template.md with the program's example blocks; write the chapter."""
import re, subprocess, sys, os
root = os.path.expanduser("~/Projects/examples-wt/books-aqm/advanced-quantum-mechanics")
out = subprocess.run([sys.executable, "-B", "book/examples/ch07.py"], cwd=root, capture_output=True, text=True).stdout
blocks = {}
for chunk in ("\n" + out).split("\n\n--- Example ")[1:]:
    num = chunk.split(":")[0]
    body = chunk.split("\n\n--- Exercise answers")[0].split("\n\nChapter 7 examples")[0]
    blocks[num] = "--- Example " + body.rstrip("\n")
tpl = open(os.path.expanduser("~/scratch/qc/books/advanced-quantum-mechanics/ch07/template.md")).read()
def rep(m):
    return blocks[m.group(1)]
text = re.sub(r"@@([0-9.]+)@@", rep, tpl)
open(os.path.join(root, "book/07-wkb.md"), "w").write(text)
print("written", len(text.split()), "raw words")
