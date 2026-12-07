"""Link the roadmap entries of 00-introduction.md to chapter files that exist.
Usage: python3 linkify_roadmap.py <course>/book"""
import re, sys
from pathlib import Path
book = Path(sys.argv[1])
intro = book / "00-introduction.md"
s = intro.read_text()
for f in sorted(book.glob("[0-9][0-9]-*.md")):
    n = int(f.name[:2])
    if n == 0:
        continue
    s, k = re.subn(rf"^\*\*Chapter {n}, ", f"**[Chapter {n}]({f.name}), ", s, flags=re.M)
    if k:
        print("linked", f.name)
intro.write_text(s)
