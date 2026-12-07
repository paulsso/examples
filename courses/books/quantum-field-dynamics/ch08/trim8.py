p='/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics/book/08-effective-potential.md'
s=open(p).read()
def rep(a,b):
    global s
    assert s.count(a)==1, a[:50]
    s=s.replace(a,b)
rep(" A field is such a marble at every point and every wavelength.", "")
rep(" The loop expansion is an expansion in `ħ`.", "")
rep("The second is the question symmetry breaking asks: the cost of each candidate vacuum, with no source pushing the field there.", "The second is the question symmetry breaking asks.")
rep(" Every picture of symmetry breaking shows a double well.", "") if " Every picture of symmetry breaking shows a double well." in s else None
rep("Picture a marble in the brim of a hat: it can roll around the brim for free, and only climbing the walls costs energy.", "A marble in the brim of a hat rolls around the brim for free.")
rep(" Most generators leave `v` alone; only the `N − 1` rotations that tilt the first axis move it.", "")
rep(", a reflection of the fact that the radiative vacuum has only one scale", ": the radiative vacuum has only one scale")
rep(" Counting degrees of freedom confirms that nothing is lost.", "")
open(p,'w').write(s)
