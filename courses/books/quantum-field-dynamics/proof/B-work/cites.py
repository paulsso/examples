# Assemble the print book (no PDF) and show the citation numbers attached to chosen names.
import re, sys
from pathlib import Path
SITE = Path.home() / "Projects/examples-wt/books-qfd/site"
sys.path.insert(0, str(SITE))
from ssg.book import assemble
from ssg.build import Site
from ssg.config import load_config
site = Site(SITE.parent, load_config(SITE / "site.toml"))
site.discover()
site.prepare()
course = site.course("quantum-field-dynamics")
book = assemble(site, course)
html = book.html
print("problems:", book.problems[:5])
for name in sys.argv[1:]:
    for m in re.finditer(name + r".{0,120}", html):
        s = re.sub(r"<[^>]+>", "", m.group(0))
        print(name, "::", s[:110])
bib = re.findall(r'<li id="bib-(\d+)"><span class="bib-n">\[\d+\]</span>(.*?)</li>', html)
for n, e in bib:
    if any(k in e for k in ("Aizenman", "Kos", "Lüscher", "Madras")):
        print(n, re.sub(r"<[^>]+>", "", e)[:100])
