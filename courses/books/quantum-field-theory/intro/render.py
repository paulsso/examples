import re, sys, pathlib
book = pathlib.Path.home()/"Projects/examples-wt/books-qft/quantum-field-theory/book"
slugs = {1:"01-why-fields",2:"02-classical-fields",3:"03-canonical-quantization",4:"04-propagators",
 5:"05-feynman-diagrams",6:"06-scattering",7:"07-dirac-field",8:"08-photons",9:"09-qed-tree-level",
 10:"10-compton-mott-bhabha",11:"11-running-alpha",12:"12-symmetry-breaking"}
s = open(sys.argv[1]).read()
def link(n):
    f = book/(slugs[n]+".md")
    return f"[Chapter {n}]({slugs[n]}.md)" if f.exists() else f"Chapter {n}"
s = re.sub(r"\{\{C(\d+)\}\}", lambda m: link(int(m.group(1))), s)
s = re.sub(r"(?<![\[~])\bChapter (\d+)\b(?!\])", lambda m: link(int(m.group(1))), s)
s = s.replace("Chapter~", "Chapter ")
open(sys.argv[2], "w").write(s)
print("linked:", sorted(n for n in slugs if (book/(slugs[n]+".md")).exists()))
