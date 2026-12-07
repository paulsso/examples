R = {
'p1.md': [
("The idea is the one that makes a small piece of any smooth curve look straight under a magnifying glass, taken one order further: at a minimum the straight part is gone, so the first thing the glass shows is curvature.",
 "Under a magnifying glass a smooth curve looks straight; at a minimum the straight part is gone, so the first thing the glass shows is curvature."),
("The length `x₀` is where two pressures balance. Confining a particle to a size `L` costs kinetic energy of order `ħ²/(mL²)` by the uncertainty principle of [§3.3.2](03-uncertainty.md#332-robertsons-inequality), while the potential energy is of order `mω²L²`. The first prefers large `L`, the second small `L`, and they are equal at `L⁴ = ħ²/(mω)²`, that is, at `L = x₀`.",
 "The length `x₀` is where two pressures balance. Confining a particle to a size `L` costs kinetic energy of order `ħ²/(mL²)` by the uncertainty principle of [§3.3.2](03-uncertainty.md#332-robertsons-inequality), while the potential energy is of order `mω²L²`; the two are equal at `L = x₀`."),
],
'p2.md': [
("[§5.2.1](#521-the-eigenfunctions) builds the eigenfunctions and evaluates them for any `n` without overflow. [§5.2.2](#522-position-and-momentum-as-matrices) writes position and momentum as matrices in the basis of these eigenfunctions. [§5.2.3](#523-truncation-and-the-commutator) cuts those infinite matrices down to a finite size, as any computation must, and finds a deep fact about quantum mechanics hiding in a numerical detail.",
 "[§5.2.1](#521-the-eigenfunctions) evaluates the eigenfunctions for any `n` without overflow, [§5.2.2](#522-position-and-momentum-as-matrices) writes position and momentum as matrices, and [§5.2.3](#523-truncation-and-the-commutator) truncates those matrices and finds a deep fact hiding in a numerical detail."),
],
'p3.md': [
("A bright beam has large absolute but tiny relative fluctuations, which is why a laser looks steady. The ratio `P(n)/P(n − 1) = |α|²/n` shows the shape: rising while `n < |α|²`, falling after.",
 "A bright beam has large absolute but tiny relative fluctuations, which is why a laser looks steady."),
],
'p4.md': [
(" A guaranteed upper bound is valuable, since it tells you which side of the truth you are on. The grid gives no such guarantee, but its error has a known form, which is just as useful.",
 " The grid gives no such bound, but its error has a known form, which is just as useful."),
("more than a thousand times better than the finer grid alone, at no extra cost beyond the coarse grid.", "more than a thousand times better than the finer grid alone."),
("Its extension, the *Rayleigh–Ritz method*, restricts `H` to the span of a finite set of basis functions and diagonalizes the resulting matrix; every eigenvalue it produces is an upper bound to the corresponding exact level.",
 "The *Rayleigh–Ritz method* restricts `H` to a finite set of basis functions and diagonalizes; each eigenvalue it gives is an upper bound to the corresponding exact level."),
("At `±3` the walls still win, by `3.1 × 10⁻⁴`; somewhere between `L = 6` and `L = 8` the two errors cancel exactly, a coincidence that a careless check would take for accuracy. From `L = 8` on, the walls are nearly invisible and the error settles at `−7.81 × 10⁻⁵`, the value the grid formula predicts.",
 "At `±3` the walls still win; between `L = 6` and `L = 8` the two errors cancel exactly, a coincidence a careless check would take for accuracy. From `L = 8` on, the error settles at the grid's `−7.81 × 10⁻⁵`."),
("The combination `(4E(h/2) − E(h))/3` cancels the `h²` term exactly and leaves `h⁴`. An `h³` term would survive the combination with a coefficient `(4/8 − 1)/3 = −1/6` of its original size, so the extrapolated error would be `O(h³)` instead of `O(h⁴)`, and a repeated extrapolation with the factor 16 would be wrong. The method needs the form of the error, not just its order.",
 "The combination `(4E(h/2) − E(h))/3` cancels the `h²` term and leaves `h⁴`. An `h³` term would survive with `(4/8 − 1)/3 = −1/6` of its size, so the result would be only `O(h³)`. The method needs the form of the error, not just its order."),
],
}
for f, lst in R.items():
    s = open(f).read()
    for a, b in lst:
        assert a in s, (f, a[:60])
        s = s.replace(a, b)
    open(f, 'w').write(s)
