import sys
sys.path.insert(0, '.')
import numpy as np, qm, math
from scipy import constants as sc, integrate
# shooting
for E in (-0.51,-0.5,-0.49):
    f = lambda r,y: [y[1], 2*(-1/r - E)*y[0]]
    r0=1e-6
    sol = integrate.solve_ivp(f,(r0,12),[r0-r0*r0, 1-2*r0],rtol=1e-11,atol=1e-14,dense_output=True)
    print(E, sol.y[0,-1], [float(sol.sol(x)[0]) for x in (4,8,12)])
print('exact 12e-12', 12*math.exp(-12))
# shift = 0
E,u,r,dx = qm.radial_levels_log(lambda r:-1/r,0,k=4,shift=0.0)
print('shift0', E)
E,u,r,dx = qm.radial_levels_log(lambda r:-1/r,0,k=4,shift=-0.6)
print('shift-.6', E)
# Yukawa D=3
for D in (3.0,3.5,4.0,5.0):
    for l in (0,1):
        E,u,r,dx = qm.radial_levels_log(lambda r:-np.exp(-r/D)/r,l,k=2)
        print('yuk',D,l,E)
# P(r<1)
for nn,l in ((2,0),(2,1),(3,0),(3,1),(3,2)):
    p = integrate.quad(lambda r: qm.hydrogen_radial_function(nn,l,r)**2*r*r,0,1)[0]
    print('P(r<1)',nn,l,p)
# muonic, positronium
mmu = sc.physical_constants['muon mass'][0]
f = 1/(1/mmu+1/sc.m_p)/sc.m_e
print('muonic mu/me', f, 'E1 eV', -f*qm.RYDBERG_EV, 'a fm', qm.A0/f*1e15, 'lyman alpha nm', qm.H_PLANCK*qm.C_LIGHT/(0.75*f*qm.RYDBERG_EV*qm.EV)*1e9)
print('positronium E1', -0.5*qm.RYDBERG_EV, 'lyman a nm', qm.hydrogen_line_nm(1,2,nuclear_mass=sc.m_e))
print('Li2+ E1', qm.hydrogen_energy_ev(1,z=3))
he = qm.hydrogen_line_nm(3,4,z=2,nuclear_mass=sc.physical_constants['alpha particle mass'][0]); print('HeII 468', he, he/qm.air_refractive_index(he))
pk = qm.hydrogen_line_nm(4,6,z=2,nuclear_mass=sc.physical_constants['alpha particle mass'][0]); print('pickering 6->4', pk, 'H 3->2', qm.hydrogen_line_nm(2,3), pk/qm.air_refractive_index(pk))
pk = qm.hydrogen_line_nm(4,5,z=2,nuclear_mass=sc.physical_constants['alpha particle mass'][0]); print('pickering 5->4', pk, pk/qm.air_refractive_index(pk))
