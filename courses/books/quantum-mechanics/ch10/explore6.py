import sys
sys.path.insert(0, '.')
import numpy as np, qm, math
from scipy import constants as sc, integrate
print(sc.physical_constants['deuteron mass'], sc.physical_constants['alpha particle mass'][0])
md = sc.physical_constants['deuteron mass'][0]
print('mu D', qm.reduced_mass_factor(md), qm.hydrogen_energy_ev(1, nuclear_mass=md))
lh = qm.hydrogen_line_nm(2,3); ld = qm.hydrogen_line_nm(2,3,nuclear_mass=md)
print('Halpha H, D', lh, ld, lh-ld, lh/qm.air_refractive_index(lh), ld/qm.air_refractive_index(ld))
print('lyman a D', qm.hydrogen_line_nm(1,2,nuclear_mass=md), qm.hydrogen_line_nm(1,2)-qm.hydrogen_line_nm(1,2,nuclear_mass=md))
# series limits
for lo in (1,2,3):
    lam = qm.hydrogen_line_nm(lo, 1e9)
    print('limit', lo, lam, lam/qm.air_refractive_index(lam) if lam>200 else None)
for up in range(3,9):
    v = qm.hydrogen_line_nm(2,up); print(up, v, v/qm.air_refractive_index(v), qm.air_refractive_index(v)-1)
for up in (4,5):
    v = qm.hydrogen_line_nm(3,up); print('paschen', up, v, v/qm.air_refractive_index(v))
print('He+ 2->1', qm.hydrogen_line_nm(1,2,z=2,nuclear_mass=sc.physical_constants['alpha particle mass'][0]))
print('He+ 4->3', qm.hydrogen_line_nm(3,4,z=2,nuclear_mass=sc.physical_constants['alpha particle mass'][0]))
print('He+ 4->2', qm.hydrogen_line_nm(2,4,z=2,nuclear_mass=sc.physical_constants['alpha particle mass'][0]), 'Hbeta? no Halpha... compare H 2->1', qm.hydrogen_line_nm(1,2))
# fine structure
def dirac(n,j): return -0.5/n**2*(1+qm.ALPHA**2/n**2*(n/(j+0.5)-0.75))
comps = [(0.5,0.5,'3s1/2 or 3p1/2 -> 2p1/2/2s1/2'),(0.5,1.5,''),(1.5,0.5,''),(1.5,1.5,''),(2.5,1.5,'')]
bohr = 0.5/4-0.5/9
lam = qm.hydrogen_line_nm(2,3)
for ju,jl,_ in comps:
    s = lam*(bohr/(dirac(3,ju)-dirac(2,jl))-1)
    print(ju,jl,s)
print('2p fs splitting hartree', dirac(2,1.5)-dirac(2,0.5), qm.ALPHA**2/32, (dirac(2,1.5)-dirac(2,0.5))*qm.HARTREE_EV, (dirac(2,1.5)-dirac(2,0.5))*qm.HARTREE_EV*sc.e/sc.h/1e9,'GHz')
print('E1 dirac shift', (dirac(1,0.5)+0.5)*qm.HARTREE_EV)
print('alpha', 1/qm.ALPHA, 'v', qm.ALPHA*sc.c)
print('a0', qm.A0, 'hartree eV', qm.HARTREE_EV, 'time', sc.hbar/(qm.HARTREE_EV*sc.e))
print('hartree->nm', sc.h*sc.c/(qm.HARTREE_EV*sc.e)*1e9)
