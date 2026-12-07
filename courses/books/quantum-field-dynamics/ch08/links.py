import re, sys
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qfd/site')
from ssg.slug import github_slug
p='/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics/book/08-effective-potential.md'
s=open(p).read()
anchors={}
for m in re.finditer(r'^(##|###) (8\.[\d.]+) (.*)$', s, re.M):
    anchors[m.group(2)] = github_slug(m.group(2)+' '+m.group(3))
print(anchors)
s=re.sub(r'Sub chapter (8\.\d)\b', lambda m: f"[Sub chapter {m.group(1)}](#{anchors[m.group(1)]})", s)
s=re.sub(r'Section (8\.\d(?:\.\d)?)\b', lambda m: f"[§{m.group(1)}](#{anchors[m.group(1)]})", s)
# chapter links (each listed occurrence replaced once, in order)
def rep(a,b):
    global s
    assert s.count(a)==1, a
    s=s.replace(a,b)
rep("uses the effective action of Chapter 3, the dimensional regularization of Chapter 4, the β functions of Chapters 5 and 6,",
    "uses the effective action of [Chapter 3](03-generating-functional.md#33-the-1pi-effective-action), the dimensional regularization of [Chapter 4](04-loops-regularization.md#422-dimensional-regularization), the β functions of [Chapters 5](05-phi4-renormalization.md) and [6](06-renormalization-group.md),")
rep("Chapter 7's mean-field theory", "[Chapter 7](07-critical-phenomena.md#72-mean-field-theory-and-its-failure)'s mean-field theory")
rep("subtracted in MS-bar at scale `μ`, as in Chapter 4.", "subtracted in MS-bar at scale `μ`, as in [Chapter 4](04-loops-regularization.md).")
rep("the effective action of Chapter 3 collapses", "the effective action of [Chapter 3](03-generating-functional.md#331-the-legendre-transform) collapses")
rep("of Chapter 2 on a periodic", "of [Chapter 2](02-euclidean-lattice.md#231-the-lattice-action-and-its-propagator) on a periodic")
rep("the Grassmann Gaussian of Chapter 1 gives", "the Grassmann Gaussian of [Chapter 1](01-path-integrals.md#142-determinants-propagators-and-pfaffians) gives")
rep("Chapter 9 develops them", "[Chapter 9](09-gauge-theories.md#923-ghosts) develops them")
rep("in QCD (Chapter 10)", "in QCD ([Chapter 10](10-asymptotic-freedom.md#104-dimensional-transmutation-and-the-limits-of-perturbation-theory))")
rep("`λ(t) = λ/(1 − (3λ/16π²)t)` of Chapter 6", "`λ(t) = λ/(1 − (3λ/16π²)t)` of [Chapter 6](06-renormalization-group.md#622-rg-improvement)")
rep("Landau pole of Chapter 6", "Landau pole of [Chapter 6](06-renormalization-group.md)")
open(p,'w').write(s)
