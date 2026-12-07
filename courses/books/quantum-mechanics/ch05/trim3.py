R = {
'p1.md': [
("For the ion, `x₀` is 16 nm, about a hundred atomic diameters, and the quantum `ħω = h × 1 MHz` corresponds to 48 μK. Laser cooling reaches such temperatures, and trapped-ion experiments routinely prepare an ion in its lowest oscillator state. For the laboratory mass, `x₀` is smaller than a proton, and a gentle swing holds `3 × 10²⁷` quanta: the discreteness is invisible, which is why springs look classical. One Hamiltonian describes both; only the action of the motion compared with `ħ` differs.",
 "For the ion, `x₀` is 16 nm, about a hundred atomic diameters, and `ħω = h × 1 MHz` corresponds to 48 μK, a temperature laser cooling reaches: trapped-ion experiments routinely prepare an ion in its lowest oscillator state. For the laboratory mass, `x₀` is smaller than a proton and a gentle swing holds `3 × 10²⁷` quanta, so the discreteness is invisible. One Hamiltonian describes both."),
],
'p2.md': [
("Matrices, integrals and formula agree in every digit, but the matrix route costs a few products of sparse matrices while the integrals need a grid and care with the tails.",
 "Matrices, integrals and formula agree in every digit; the matrix route needs no grid at all."),
],
'p3.md': [
("One quantum on average comes with a 100% spread, a hundred quanta with 10%. A macroscopic oscillation, with `|α|²` of order `10²⁷` as in Example 5.2, has relative fluctuations of order `10⁻¹³`, far beyond measurement: one way the classical world emerges from the quantum one.",
 "One quantum on average comes with a 100% spread, a hundred quanta with 10%. A macroscopic oscillation, with `|α|²` of order `10²⁷` (Example 5.2), fluctuates by parts in `10¹³`: one way the classical world emerges from the quantum one."),
],
}
for f, lst in R.items():
    s = open(f).read()
    for a, b in lst:
        assert a in s, (f, a[:60])
        s = s.replace(a, b)
    open(f, 'w').write(s)
