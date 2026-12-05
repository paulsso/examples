# advanced-quantum-mechanics — notes from the notebook author (aqm.py, worked around in notebooks)
N-1 bohr_sommerfeld_energies(..., maslov=0) cannot return n = 0: its root sits exactly at the lower end of the search interval (brentq sign error). Fix the bracket (e.g. start slightly below / handle the endpoint) so maslov=0 works; then the Ch 7 notebook can use it directly.
N-2 dirac_step_coefficients raises at exactly V₀ = E + m (zero transmitted momentum → NaN, linalg.solve fails). Handle the limit (return R = 1, T = 0) or document it.
N-3 double_well_splitting_wkb(a) returns NaN with RuntimeWarning when ħω/2 lies above the barrier top (a < 2). Document the domain (or raise ValueError).
N-4 Cosmetic: `from scipy import special` repeated at the top of aqm.py.
N-5 (coordinator) Makefile `run` target: set OMP_NUM_THREADS=1 like `theory` — done at combine stage, not by the fixer.
