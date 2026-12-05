# advanced-quantum-mechanics — applied findings

A-1: applied (THEORY.md Ch 3, Worked example: "as Exercise 1 derives")
A-2: applied (THEORY.md Ch 4, Where it fails: `P_surv = e^{−Γt}`, "well past `Γt ~ 1`, where first order breaks down")
A-3: applied (THEORY.md Ch 5, Exercise 3 answer: both −π cases observable; spin 1 on the equator −2π ≡ 0 invisible)
A-4: applied differently — theory_examples.py Ch 6 Ex 7 now prints δ₀ = +1.667e-10, δ₁ = −3.333e-10, σ/(4πR²) = 3.61e-13 and p-wave share 0.923 from closed-form spherical-Bessel matching, with three new checks (δ₀ = k³/6, δ₁ = −k³/3, share 12/13); the Numerov |a| < 1e-3 R check is kept. Answer text now says σ comes mainly from the p wave (both ∝ k⁴, p carries 12/13). Text block re-pasted.
A-5: applied (THEORY.md Ch 10: `K₀ = I − (iH + ½Σ_k γ_k L_k†L_k)dt`)
A-6: applied (THEORY.md Ch 9 hierarchy table: hyperfine `α(Zα)³mc² · g_p m/M`)
A-7: applied (THEORY.md Ch 12 "g = 2": `E_n = √(m² + 2n|qB|)`, `n = n_L + ½ − σ/2`, σ the spin along qB; spin-down n_L pairs with spin-up n_L + 1; n = 0 single, spin up). Same fix as B-2.
A-8: applied (THEORY.md Ch 12 Ex 5 answer: "survives up to Z ≈ 170")
A-9: applied (THEORY.md Ch 4: Rabi's formula with `W = √(Δ² + 4|V|²)`, `sin²(Wt/2)`, `4|V|²/W²`)
A-10: applied, all five items — (1) intro "*Worked example(s)*" (headings unchanged); (2) Ch 6 "At high energy the quantum σ tends to 2πa² …; it never approaches πa²"; (3) Ch 2 Ex 7 "(the `i` is needed: `K` turns `i|0⟩` into `−i|0⟩`, and `U` turns that back into `+i|0⟩`)"; (4) all 12 test sketches now use `aqm.<name>` and `np.` (no bare exp/pi), Ch 9 defines `xi`, Ch 10 `rho0`, Ch 11 `psi`; preamble states "runs as written after `import numpy as np` and `import aqm`"; all 12 run; (5) inline math in Ch 5–8 put in code spans (≈650 spans; verified that removing the backticks restores the original text exactly).
B-1: applied (theory_examples.py Ch 4 uses scipy.integrate.trapezoid; notebooks ch04 and ch07 import scipy.integrate.trapezoid; regenerated)
B-2: applied (= A-7; notebooks/ch12 Landau-level cell reworded with the qB > 0 / electron note; regenerated)
B-3: applied (notebooks/ch04: straight line over ten decades to a floor near 10⁻¹⁰ set by the band edges; revival at 2π/δ = 251.33; verified P(100) = 3.7e-10 vs e^{−Γt} = 1.3e-10)
B-4: applied (aqm.clebsch_gordan returns 0 when j1−m1, j2−m2, J−M or j1+j2−J is not an integer, and when no column matches; (1, .5, 1, −.5, 1, 0) → 0, (1, 0, 1, 0, .5, 0) → 0; DOCUMENTATION notes it)
B-5: applied (label "h = 0.004 and 0.002" in program and THEORY Ch 7 text block)
B-6: applied (Ch 12 (b) binding now checked against the independent closed form 1 − [1 + (α/(n − j − ½ + √((j+½)² − α²)))²]^{−½}, rel tol 1e-10; text block re-pasted)
B-7: applied differently — ex6 linewidth check dropped (duplicate of "A vs closed form"); ex6 reduced-mass check replaced by an independent recomputation (rate at μ-scaled ω and a₀ = (μ/m_e)·A); ex7 "module n=2/n=1 ratio" dropped; B* now compared with α⁴m_ec²/32 over eħ/(2m_e) in SI (independent of MU_B_EV_PER_T); Ch 12 ex7 ω compared with CODATA "electron mass energy equivalent in MeV" / "reduced Planck constant in eV s" (tol 1e-9). Scorecard 385 → 386 (net of these and A-4's three new checks).
B-8: applied (σ → 2πa² tol 0.02 = 1%; scattering-length tol 5e-5 + 1e-5|a|; Gamow check "within 1.2 decades" with < 1.2; Dirac − formula check is now |diff| < α⁶mc²)
B-9: applied (notebooks/ch10 Try-this Ex 5: jump operators √(γ(n̄+1)) σ₋ and √(γn̄) σ₊)
B-10: applied (notebooks/ch05 plaquette-phase caption; aqm.chern_number_lattice docstring and DOCUMENTATION: FHS sign, minus the Berry flux/2π in THEORY's γ = −arg∏ convention — verified against berry_phase_bargmann)
B-11: applied (lsj_operators uses angular_momentum_matrices, _ch09_jmats removed; zeeman_weak_field_shift uses lande_g_factor; lande_g_factor raises ValueError at J = 0, zeeman_weak_field_shift returns 0 at J = 0; dirac_landau_levels uses cavity_annihilation; dirac_gammas() built once in dirac_step_coefficients and zitterbewegung_velocity; _ch09_const/_ch12_const merged into _codata). Printed outputs unchanged.
B-12: applied (notebooks/ch07: "looks closer for `a ≳ 2.5`"; checked: instanton closer at a = 2.05–2.25, WKB from a ≈ 2.4)
B-13: applied (DOCUMENTATION Ch 12: Dirac collapse at Zα = 1, Klein–Gordon already at Zα = ½; checked numerically)
B-14: applied (DOCUMENTATION 21 cm: "predicted wavelength is 21.105 cm (measured 21.106 cm)"; ch12 notebook "for `Z` up to the collapse")
N-1: applied (aqm.bohr_sommerfeld_energies returns V(x_min) when the target action is 0, so maslov=0 gives 0, 1, 2, … for the oscillator; ch07 notebook now calls it with maslov=0 directly; DOCUMENTATION updated)
N-2: applied (dirac_step_coefficients returns (1, 0) for q² ≤ 0, i.e. also exactly at V₀ = E ± m, the limit from both sides; docstring and DOCUMENTATION updated)
N-3: applied differently — double_well_splitting_wkb raises ValueError unless E < a²/8 (a > 2 for E = ½); at a = 2 it used to return 1/π silently. theory_examples prints "(E = top)" in the a = 2 row (re-pasted), THEORY Ch 7 prose explains it and now says the naive formula is closer "from a = 3 on"; ch07 notebook skips a = 2 for the WKB curve; DOCUMENTATION states the domain.
N-4: applied (aqm.py imports merged: one `from scipy import integrate, optimize, special`)
N-5: skipped (coordinator's, Makefile)
