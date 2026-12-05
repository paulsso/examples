# quantum-mechanics — findings applied

Scorecard 336 → 339 (A-1 adds 1 check, A-9 adds 2; B-3 swaps the Lyman air check for a "refuses below 200 nm" check).
Verified: `make theory` 339/339; `site/theory_check.py quantum-mechanics` ok (49 checked outputs); `make run` all 12 notebooks execute.
Notebook text outputs are identical to the pre-fix run except the intended ch10 Lyman line and the new ch11 "measured" rung.
Theory output is identical to the pre-fix run except the intended lines.

A-1: applied (THEORY Ch 6 worked example; new printed+checked line: exact/WKB at E = 0.1, 0.3, 0.5 = 1.3134, 1.3223, 1.3134 vs exp(πα/(4√(2V₀))) = 1.3201; ch06 notebook text fixed too, it had the same wrong "α vs k" claim)
A-2: applied (THEORY Ch 3 after block 3.2: aliasing, error ∝ h and positive)
A-3: applied (THEORY Ch 3 Commutators)
A-4: applied per coordinator decision (= B-1): Δ = ω − ω₀ kept, H = (ħ/2)(Ωσx + Δσz), n̂ = (Ω, 0, Δ)/W, basis stated; qm.rabi_hamiltonian now [[Δ, Ω], [Ω, −Δ]] with docstring; DOCUMENTATION entry and ch07 notebook updated. All printed P values unchanged (depend on Δ² only).
A-5: applied (THEORY Ch 7 Kets and bras)
A-6: applied (THEORY Ch 8 Larmor: γ = gμ/ħ, negative for the electron; |γ|/2π quoted; noted gyromagnetic_ratio returns |γ|)
A-7: applied differently — same content, worded as: neutrons scatter from the nuclei and, through their magnetic moment, from unpaired electron spins, not from the electron cloud as X-rays do (THEORY Ch 1 Ex 3 answer)
A-8: applied (via B-3)
A-9: applied (THEORY Ch 2 Ex 4: question now states σ₀ = 1; answer gives plane wave h < 0.0387 and packet (k₀²/6 + 1/(8σ₀²))h² < 10⁻³ → h < 0.0355; theory_examples checks 0.0355 against an independent root of the exact speed ratio)
A-10: applied with B-4's wording (THEORY intro, README, DOCUMENTATION intro)
A-11: applied (THEORY Ch 10: "among potentials that vanish at infinity … the isotropic oscillator of Chapter 9 is the other exception")
A-12: applied — (a) Ch 1 "a factor e − 1 = 1.72"; (b) Ch 4 worked example now introduces block 4.1 (infinite well) before the finite well, block unchanged; (c) Ch 3 "computes ⟨p²⟩ = …, which is 2m times the kinetic energy"; (d) Ch 12 "rms separation of 0.20 L"; (e) see B-17.

B-1: applied (= A-4)
B-2: applied (ch03 notebook: peak at p = 0 for the ground state, near (inside) ±nπħ/L for excited states). Note: my check puts the n = 2, 3 maxima at ±5.26, ±8.77 ħ/L (reviewer quoted 5.12, 8.66); the text quotes no numbers, so no effect.
B-3: applied (qm.air_refractive_index raises ValueError below 200 nm, docstring says so; theory_examples prints "Lyman alpha 2->1: vacuum 121.568 nm (vacuum UV: no air wavelength)", drops the Lyman Edlén check and adds a check that air_refractive_index refuses 121.568 nm; THEORY Ch 10 block re-pasted and the lead-in sentence reworded; DOCUMENTATION entry; ch10 notebook Lyman air column dropped, intro reworded)
B-4: applied (README, DOCUMENTATION intro, THEORY intro; fd_hamiltonian entry now "Chapters 2–5 and 9–12", confirmed by grep of theory_examples and notebooks)
B-5: applied (shift from w.max()·A0·F; checked against 3·a₀F with a₀ = ħ²/(k_e m_e e²) from SI constants, tol 1e-9 meV; block re-pasted)
B-6: applied (Ch 6 Ex 3 checked against exp(√(φ/(Ry a₀²))·1 Å), tol 1e-9)
B-7: applied (Ch 1 Ex 1: c/ν_max vs c/(numerical maximum of planck_radiance_nu by minimize_scalar), tol 1e-3 nm)
B-8: applied (Ch 4 Ex 3: z₀ vs 0.5 nm·√(2 mc² V₀)/(ħc) with CODATA mc² and ħc; Ch 1 Ex 3: neutron λ vs hc/√(2 m_n c² K) with CODATA m_n c²)
B-9: applied — Ch 3 box check now uses the computed errs_fd[2] + want (tol 5e-6); Ch 8 γ_e/γ_p vs CODATA listed γ_e/γ_p (block re-pasted); Ch 4 Ex 1 relabelled as the answer's formula (E₁ checked in 4.1); Ch 6 Ex 2 relabelled as barrier_transmission's E = V₀ branch (transfer-matrix check kept as the independent one)
B-10: applied (Ch 1 fringe spacing vs L·tan(asin(4λ/d))/4 = 2.531329749 mm, tol 2e-5 mm; THEORY text explains the m = −4…4 window and gives the excess as 0.13 μm; block re-pasted)
B-11: applied (l ≥ 1: |rich − exact| < 1e-11; s levels: |rich − 2r_min/n³ − exact| < 1e-11; largest residual 5.8e-12; block re-pasted)
B-12: applied (ch11 notebook: "measured" rung −(24.587387 + 54.417765)/HARTREE_EV added to the ladder, labels offset so the last two do not overlap; markdown names the measured value; DOCUMENTATION Ch 11 says "down to the measured energy")
B-13: applied (ch07 Try this: Q from QR of random_hermitian(6), H = Q diag(1,1,2,3,4,5) Q†)
B-14: applied in part (optional; outputs verified identical) — new private _fd_lowest_levels used by finite_well_fd_energies, radial_levels_uniform and quartic_ground_state_on_grid (builds the two diagonals directly; bit-identical to np.diag(fd_hamiltonian)); new private _polar_unit and _n_sigma used by spin_projector, spin_rotation and spin_observable (bit-identical). Not done: evolve/unitary_propagator merge (different floating-point order); fd_oscillator_levels to the tridiagonal solver (tried: changes a printed digit, 4.001879114 → 4.001879115, so reverted); anticommutator and HBARC_MEV_FM left (core). bob_state_after_alice_measures already uses spin_observable.
B-15: applied differently — DOCUMENTATION fringe_spacing says "0.13 μm excess" (not 0.1 μm) to match the exact value 0.1297 μm now quoted in THEORY Ch 1
B-16: applied (ch06 notebook linspace(-30, 30, 6001), "6000-step"; DOCUMENTATION Ch 6 intro "6000-step")
B-17: applied (= A-12e) — all sketches use `qm.`; THEORY preamble states the imports once (math, numpy as np, scipy constants as sc / linalg / special / stats, lambertw, qm); `exp` → `math.exp`; Ch 8 sketch defines eps, th, ph. All 12 sketches run as written after the preamble.
B-18: applied (ch01: evaluate the two radiance laws at T = 300 K on 1–100 THz; ch02: set k0 = 0 where psi0 is built, the first plotting cell)
B-19: applied (check_close gained a digits parameter; the three _near helpers removed and their calls converted with the same digits, output identical; e2_grid → e2_basis; the 1s energies at n = 3999/7999 reused from the l = 0 loop)

N-1: applied (quartic_oscillator_levels docstring: Ω = 2λ^(1/3); DOCUMENTATION already said so)
N-2: applied (imports merged into one line; local `from scipy import special` in hydrogen_radial_function removed)
N-3: applied (G_ELECTRON, G_PROTON in qm.py Ch 8 block, documented in DOCUMENTATION; ch08 notebook uses them instead of importing physical_constants)
N-4: applied (evolve docstring notes it re-diagonalizes per call and points to unitary_propagator)

NumPy 2: ch01 notebook used np.trapezoid; now scipy.integrate.trapezoid (imported in that cell). No other NumPy-2-only names in the generators, qm.py, theory_examples.py or the test sketches.
Notebooks regenerated from notebooks-work/gen_notebooks.py (gen_part1.py, gen_part2.py edited); committed notebooks have no outputs; the regeneration diff contains only the intended changes.
