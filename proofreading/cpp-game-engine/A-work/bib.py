import sys, re, html
sys.dont_write_bytecode = True
sys.path.insert(0, '/home/user/examples/site')
from pathlib import Path
from ssg.book import assemble
import pdf as P
from ssg import *
site = P.Site(Path('/home/user/examples'), P.load_config(Path('/home/user/examples/site/site.toml')))
site.discover(); site.prepare()
book = assemble(site, site.course('cpp-game-engine'))
print('problems', book.problems)
for e in book.bibliography.entries:
    t=' '.join(html.unescape(re.sub(r'<[^>]+>','',e.html)).split())
    print(e.number if hasattr(e,'number') else '', t[:110])
