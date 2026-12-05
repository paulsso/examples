# quantum-mechanics — notes from the notebook author (qm.py, not changed)
N-1 quartic_oscillator_levels: docstring says basis frequency Ω = λ^(1/3) when ω² = 0, code uses 2·λ^(1/3). Make docstring (and DOCUMENTATION.md, which follows the code) agree with the code.
N-2 Cosmetic: integrate and optimize imported twice at the top; hydrogen_radial_function re-imports special locally.
N-3 No g-factors in the module: ch08 notebook imports scipy.constants.physical_constants in its Larmor cell. Optional: expose G_ELECTRON/G_PROTON in the Ch 8 block and use them.
N-4 evolve re-diagonalizes per call (notebooks use unitary_propagator once). Optional docstring note.
