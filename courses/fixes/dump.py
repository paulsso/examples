"""Dump every autocite in every course's print book: course, entry number, the bib entry's first author/year, and ~60 chars of context.
Usage: python3 dump.py REPO OUT.txt [course ...]"""
import sys, re, html
from pathlib import Path
import os; repo = Path(sys.argv[1]); sys.path.insert(0, os.environ.get("SITE_CODE", str(repo / "site")))
from ssg.config import load_config  # noqa
from ssg.build import Site  # noqa
from ssg.book import assemble  # noqa
site = Site(repo, load_config(repo / "site" / "site.toml")); site.discover(); site.prepare()
want = set(sys.argv[3:])
out = []
for course in site.courses:
    if want and course.dir not in want: continue
    book = assemble(site, course)
    ents = {e.n: e for e in book.bibliography.entries}
    for d in book.divisions:
        text = re.sub(r"<(?!span class=\"cite\")[^>]+>", "", d.body)
        for m in re.finditer(r'<span class="cite">\[([0-9, ]+)\]', text):
            ctx = re.sub(r"<[^>]+>", "", text[max(0, m.start()-70):m.start()])
            ctx = html.unescape(ctx).replace("\n", " ")[-70:]
            after = html.unescape(re.sub(r"<[^>]+>", "", text[m.end():m.end()+80])).replace("\n", " ")[:30]
            for n in m.group(1).split(", "):
                e = ents[int(n)]
                out.append(f"{course.dir}\t{d.title[:20]}\t[{n}] {(e.surnames or ['?'])[0]} {e.year}\t…{ctx}\t|{after}")
Path(sys.argv[2]).write_text("\n".join(out) + "\n")
print(len(out), "cites")
