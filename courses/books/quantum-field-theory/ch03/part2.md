## 3.2 The Free Scalar Field as Operators

The chain of Sub chapter 3.1 had a handful of sites; the Klein–Gordon field has one at every point of space. This sub chapter does the bookkeeping on a periodic lattice, where every sum is finite and checkable, and then lets the spacing go to zero and the box grow. The result is the mode expansion of the free scalar field, the most used formula of the rest of the book.

### 3.2.1 The Mode Expansion of the Field

On a ring every site looks like every other, so the normal modes are waves `e^{ikx}`, and their quantized amplitudes are the operators `a_k`.

#### From the Ring to Fourier Modes

Start from the lattice Lagrangian of [§2.2.1](02-classical-fields.md#221-the-chain-as-a-discretized-field), in which each site carries the mass `a` of a length `a` of field:

    L = a Σ_j [ ½φ̇_j² − (φ_{j+1} − φ_j)²/(2a²) − ½m²φ_j² ].

The momentum conjugate to `φ_j` is `π_j = ∂L/∂φ̇_j = aφ̇_j`, and the Hamiltonian is

    H = Σ_j [ π_j²/(2a) + a(φ_{j+1} − φ_j)²/(2a²) + (a/2)m²φ_j² ] = Σ_j π_j²/(2a) + (a/2) φᵀKφ.

A rescaling `φ̃_j = √a φ_j`, `π̃_j = π_j/√a` keeps `[φ̃_j, π̃_l] = iδ_jl` and turns this into the unit-mass form `H = ½Σπ̃_j² + ½φ̃ᵀKφ̃` of §3.1.1, so the frequencies are those of `K` whatever the masses. The continuum quantities are the field `φ(x_j) = φ_j` and the *momentum density* `Π(x_j) = π_j/a = φ̇_j`, with

    [φ(x_j), Π(x_l)] = iδ_jl/a.

As `a → 0`, `δ_jl/a` becomes `δ(x − y)`: zero unless the points coincide, with `aΣ_l`, the lattice `∫ dy`, equal to 1. This is the equal-time commutator `[φ(x), π(y)] = iδ(x − y)` in finite form.

On a ring of `N` sites with `L = Na`, the matrix `K` commutes with a shift by one site, so its eigenvectors are the plane waves `e^{ikx_j}` with `e^{ikL} = 1`, that is `k = 2πn/L`. Substituting into `Kφ = ω²φ` gives the lattice dispersion relation of [§2.2.2](02-classical-fields.md#222-normal-modes-and-the-lattice-dispersion-relation),

    ω(k)² = m² + (2/a)² sin²(ka/2),

computed by `lattice_kg_dispersion(k, a, m)`. Distinct modes have `n = −N/2 + 1, …, N/2`, because `k` and `k + 2π/a` give the same values on the sites. At fixed `k`, as `a → 0`, `(2/a) sin(ka/2) → k` and the frequency becomes `E_k = √(k² + m²)`, the relativistic energy of a particle of momentum `k` and mass `m`.

**Example 3.6** (Normal modes of a ring are Fourier modes). The program builds a ring with `N = 16`, `a = 0.5`, `m = 1` (so `L = 8`), takes the square roots of the eigenvalues of `K`, and compares them with the dispersion relation at `k = 2πn/L` and with the continuum energy:

```text
--- Example 3.6: Normal modes of a ring are Fourier modes
ring N = 16, a = 0.5, m = 1.0, L = 8: k = 2 pi n/L, n = -7 ... 8
    n      k       omega (eigenvalues of K)   lattice dispersion   continuum sqrt(k^2 + m^2)
    0   0.0000        1.000000              1.000000            1.000000
    1   0.7854        1.268449              1.268449            1.271554
    2   1.5708        1.828427              1.828427            1.862096
    4   3.1416        3.000000              3.000000            3.296908
    8   6.2832        4.123106              4.123106            6.362265
max |sorted eigenfrequencies - sorted dispersion| < 1e-12: True
```

All sixteen eigenfrequencies are the dispersion relation at the allowed `k`. The uniform mode `n = 0` oscillates at `ω = m`, the whole field rising and falling together. Low modes agree with `√(k² + m²)` to a fraction of a percent, while the top of the band, `k = π/a`, sits at `√(m² + 4/a²) = 4.123106` instead of 6.36: the lattice is a good field theory only for wavelengths much longer than `a`. Every mode except `n = 0` and `n = 8` is doubly degenerate, a wave running left and one running right.

#### The Mode Expansion

Each mode `k` of the ring is an oscillator of frequency `ω_k` with ladders `a_k`, `a_k†`, `[a_k, a_q†] = δ_kq`. Since the modes are complex waves, the field contains `a_k e^{ikx}` and its Hermitian conjugate. Define the *mode functions*

    u_k(x) = e^{ikx} / √(2ω_k L),

and expand

    φ(x_j) = Σ_k [ u_k(x_j) a_k + u_k*(x_j) a_k† ],      Π(x_j) = Σ_k (−iω_k) [ u_k(x_j) a_k − u_k*(x_j) a_k† ].

The second line follows because each `a_k` oscillates as `e^{−iω_kt}` (§3.2.2) and `Π = φ̇`. In the normalization `1/√(2ω_kL)`, the `1/√L` makes the plane waves orthonormal under `aΣ_j`, and the `1/√(2ω_k)` is the oscillator's own `q = (a + a†)/√(2ω)` from §3.1.1. Only `[a_k, a_k†] = 1` contributes to the commutator:

    [φ(x), Π(y)] = Σ_k iω_k [ u_k(x)u_k*(y) + u_k*(x)u_k(y) ] = (i/L) Σ_k cos k(x − y).

The `ω_k` from `Π` cancels the `1/(2ω_k)` of the mode functions, the two terms supplying the 2. On the lattice `Σ_k e^{ik(x_j − x_l)} = Nδ_jl`, the completeness of the discrete Fourier transform, so

    [φ(x_j), Π(x_l)] = (i/L)·Nδ_jl = iδ_jl/a,

exactly the canonical commutator. The same algebra gives `[φ(x), φ(y)] = (i/L)Σ_k sin k(x − y)/ω_k`, which vanishes because the summand is odd in `k` while `ω_k` is even.

**Example 3.7** (The mode expansion gives the canonical commutator). On a ring with `N = 8`, `a = 0.5`, `m = 1`, the program forms the three commutator sums as `8 × 8` matrices of numbers, and repeats the first with a wrong normalization:

```text
--- Example 3.7: The mode expansion gives the canonical commutator
ring N = 8, a = 0.5, m = 1.0:  [phi(x_j), Pi(x_l)] = sum_k i omega_k (u_k(x_j) u_k*(x_l) + c.c.)
diag of [phi, Pi]/i = 2.000000 2.000000 2.000000 2.000000 2.000000 2.000000 2.000000 2.000000   (1/a = 2)
off-diagonal [phi, Pi], [phi, phi] and [Pi, Pi] all below 1e-13: True
with 1/sqrt(omega L) in place of 1/sqrt(2 omega L): [phi, Pi]/i on the diagonal = 4.000000
```

The commutator is `i/a` on the diagonal and zero elsewhere. The last line shows a common slip: forgetting the `2` in `√(2ω)` doubles the commutator.

The continuum limit is now renaming. In three dimensions, put the field in a periodic box of volume `V`; each momentum cell has volume `(2π)³/V`, so

    Σ_p f(p) → V ∫ d³p/(2π)³ f(p),

and `V δ_pq → (2π)³δ³(p − q)`, since both give the same result against a smooth function. With `a_p = √V a_k` the volume drops out, and

    φ(x) = ∫ d³p/(2π)³ (2E_p)^{−1/2} ( a_p e^{ip·x} + a_p† e^{−ip·x} ),
    π(x) = ∫ d³p/(2π)³ (−i)(E_p/2)^{1/2} ( a_p e^{ip·x} − a_p† e^{−ip·x} ),

at time `t = 0`, with `E_p = √(p² + m²)`, `p·x` the ordinary three-dimensional dot product, and

    [a_p, a_q†] = (2π)³ δ³(p − q),        [a_p, a_q] = [a_p†, a_q†] = 0.

Every `d³p` comes with `(2π)⁻³` and every momentum delta with `(2π)³`; with that rule the `2π`s take care of themselves.

#### Inverting the Expansion

The converse shows that the `a_p` are no extra assumption: defined from any field with `[φ(x), π(y)] = iδ³(x − y)`, they are ladder operators. Project onto a plane wave, using `∫ d³x e^{i(q − p)·x} = (2π)³δ³(p − q)`:

    ∫ d³x e^{−ip·x} φ(x) = (2E_p)^{−1/2} ( a_p + a_{−p}† ),
    ∫ d³x e^{−ip·x} π(x) = −i(E_p/2)^{1/2} ( a_p − a_{−p}† ).

Multiply the first line by `√(E_p/2)`, the second by `i/√(2E_p)`, and add. The coefficients of `a_p` are `½ + ½`, and those of `a_{−p}†` cancel:

    a_p = ∫ d³x e^{−ip·x} [ √(E_p/2) φ(x) + i π(x)/√(2E_p) ].

Now compute `[a_p, a_q†]` from the canonical commutator alone. The cross terms give `[√(E_p/2)φ(x), −iπ(y)/√(2E_q)] = ½√(E_p/E_q) δ³(x − y)` and `[iπ(x)/√(2E_p), √(E_q/2)φ(y)] = ½√(E_q/E_p) δ³(x − y)`. The `y` integral sets `y = x`, and the `x` integral gives `(2π)³δ³(p − q)`, at which point `E_p = E_q` and the two halves add to 1:

    [a_p, a_q†] = (2π)³δ³(p − q) · ½(√(E_p/E_q) + √(E_q/E_p)) = (2π)³δ³(p − q).

In the same way `[a_p, a_q] = 0`, because there the two halves enter with opposite signs. So the canonical commutator holds *if and only if* the ladder commutators do: the two are the same statement in two bases, one labelled by position and one by momentum.

**Example 3.8** (Inverting the expansion: a_k and a_k+ are canonical). On the ring of Example 3.7 the program writes each `a_k` as a linear combination `a Σ_j e^{−ikx_j}(ω_kφ_j + iΠ_j)/√(2ω_kL)`, the lattice form of the inversion. It then computes every commutator `[a_k, a_q†]` and `[a_k, a_q]` from `[φ_j, Π_l] = iδ_jl/a` alone, and finally rebuilds `φ_j` from the `a_k`:

```text
--- Example 3.8: Inverting the expansion: a_k and a_k+ are canonical
8 modes: max |[a_k, a_q+] - delta_kq| < 1e-14: True
         max |[a_k, a_q]| < 1e-14: True
phi_j rebuilt from a_k, a_k+ equals phi_j (no Pi part) to 1e-14: True
```

The map from the sixteen `(φ_j, Π_j)` to the sixteen `(a_k, a_k†)` preserves every commutator and is invertible: it is *canonical*, or *symplectic*. Quantizing a field mode by mode is legitimate because the weighted Fourier transform is such a map.

#### Exercises

**Exercise 3.7.** Fill in the step from the projections `∫ d³x e^{−ip·x}φ(x)` and `∫ d³x e^{−ip·x}π(x)` to the formula for `a_p`. Then write the corresponding formula for `a_p†`.

<details><summary>Answer</summary>

In the `φ` projection the `a_q` term forces `q = p` and the `a_q†` term `q = −p`, with `E_{−p} = E_p`; the `π` projection has the extra factors `∓i√(E_p/2)`. Weighting and adding gives `a_p`. Its conjugate is `a_p† = ∫ d³x e^{ip·x}[√(E_p/2)φ(x) − iπ(x)/√(2E_p)]`, since `φ` and `π` are Hermitian.

</details>

**Exercise 3.8.** Show that `[φ(x), φ(y)] = 0` at equal times relies on `E_p = E_{−p}`. Is that an accident of the Klein–Gordon field?

<details><summary>Answer</summary>

`[φ(x), φ(y)] = ∫ d³p/(2π)³ (1/2E_p)(e^{ip·(x − y)} − e^{−ip·(x − y)})`. Relabelling `p → −p` in the second term makes it equal to the first if `E_{−p} = E_p`, and they cancel. That symmetry is rotation invariance of the dispersion relation, which `√(p² + m²)` has; no accident.

</details>

**Exercise 3.9.** On the ring of Example 3.6 (`a = 0.5`, `L = 8`, `m = 1`), find the smallest `n > 0` for which the lattice frequency differs from `E_k` by more than 1%. Compare the `n = 1` error with the estimate `−k⁴a²/(24ω²)` of [§2.2.2](02-classical-fields.md#222-normal-modes-and-the-lattice-dispersion-relation).

<details><summary>Answer</summary>

The relative errors `ω/E_k − 1` for `n = 1, …, 4` are `−0.0024, −0.0181, −0.0479, −0.0901`, so `n = 2` is the first beyond 1%. For `n = 1`, `k = π/4` and `−k⁴a²/(24ω²) = −0.0024`, in agreement.

</details>

### 3.2.2 Hamiltonian, Momentum and Time Evolution

In modes, energy and momentum become sums and time dependence becomes a phase per mode: "independent oscillators" in operator form.

#### The Hamiltonian as a Sum over Modes

Substitute the mode expansions into `ℋ = ½π² + ½(∇φ)² + ½m²φ²` of [§2.1.2](02-classical-fields.md#212-the-kleingordon-field-and-its-hamiltonian), with `∇φ = ∫ d³p/(2π)³ (2E_p)^{−1/2}(ip a_p e^{ip·x} − ip a_p† e^{−ip·x})`. Each term of `H = ∫ d³x ℋ` is a double momentum integral, and the `x` integral turns the exponentials into a delta function. There are three kinds of term.

*Terms with `a_pa_q`.* The exponential is `e^{i(p + q)·x}`, so `q = −p`. The three pieces of `ℋ` contribute, per unit of `a_pa_{−p}`,

    π²: (−i)²(E_p/2) = −E_p/2,     (∇φ)²: (ip)·(−ip)/(2E_p) = p²/(2E_p),     m²φ²: m²/(2E_p),

which add to `−E_p/2 + (p² + m²)/(2E_p) = 0`, and the `a_p†a_q†` terms vanish likewise. They would change the number of quanta by two, and they cancel precisely because `E_p² = p² + m²`.

*Terms with `a_pa_q†` and `a_p†a_q`.* The exponential is `e^{i(p − q)·x}`, so `q = p`, and the three pieces contribute `E_p/2 + p²/(2E_p) + m²/(2E_p) = E_p` to each ordering. With the overall `½` of `ℋ`,

    H = ∫ d³p/(2π)³ (E_p/2) ( a_pa_p† + a_p†a_p ) = ∫ d³p/(2π)³ E_p ( a_p†a_p + ½[a_p, a_p†] ).

The first term counts quanta of energy `E_p`; the second is the constant sum of `½E_p` over modes, the subject of Sub chapter 3.4.

**Example 3.9** (Zero-point energy of a ring: mode sum and energy density). For a ring with `m = 1`, `a = 0.5`, the program computes `E₀ = ½Σ_kω_k` from the eigenvalues of `K` (`chain_zero_point_energy`) and from the dispersion relation, and compares both with `L` times the infinite lattice's vacuum energy density `ε_vac = ½∫_{−π/a}^{π/a} (dk/2π) ω(k)`, found by quadrature:

```text
--- Example 3.9: Zero-point energy of a ring: mode sum and energy density
  m = 1, a = 0.5:  E0 = (1/2) sum_k omega_k  against  L x eps_vac,  eps_vac = (1/2) int dk/(2 pi) omega(k)
  vacuum energy density eps_vac = 2.8056710511
     N     L    E0 (eigenvalues)   sum of dispersion   L x eps_vac       difference
    16     8   22.4453136793      22.4453136793     22.4453684089   -5.47e-05
    32    16   44.8907368041      44.8907368041     44.8907368178   -1.37e-08
    64    32   89.7814736356      89.7814736356     89.7814736356    < 1e-12
  m' = (2/a) asinh(ma/2) = 0.989866;  ratio of differences L = 8 -> 16: 2.511e-04,  e^(-8 m')/sqrt(2) = 2.572e-04
```

The interesting column is the last: the zero-point energy is almost exactly a density times the length, because `Σ_k` over `k = 2πn/L` is a Riemann sum for `L∫dk/2π`, and for a smooth periodic integrand such sums converge exponentially. The leftover, the part that "knows" the size of the box, is `−5.5 × 10⁻⁵` at `L = 8` and shrinks by `2.5 × 10⁻⁴` when `L` doubles, close to `e^{−8m′}/√2` with `m′ = (2/a) asinh(ma/2)`, the lattice's version of the mass. A massive field feels its box only through quanta that wrap around it, at a cost `e^{−mL}`. For `m = 0` the leftover falls only like `1/L`: it is the Casimir energy of Sub chapter 3.4.

#### Momentum and the Heisenberg Picture

The momentum of the field is the Noether charge of spatial translations, `P = −∫ d³x π∇φ` ([§2.3.2](02-classical-fields.md#232-energy-and-momentum-the-canonical-tensor)). Substituting the mode expansions, the same three kinds of term appear. The `a_pa_{−p}` terms carry a factor `p` times an expression even in `p`, and vanish when integrated over all `p`. So do the constant terms, which are `∫ d³p p` times a constant. What remains is

    P = ∫ d³p/(2π)³ p a_p†a_p.

Each quantum carries momentum `p` and energy `E_p = √(p² + m²)`: a relativistic particle of mass `m`, put in by nobody.

The time dependence follows from the Heisenberg equation `ȧ_p = i[H, a_p]`. Since `[a_q†a_q, a_p] = −(2π)³δ³(p − q)a_p`, we have `[H, a_p] = −E_pa_p`, and therefore

    a_p(t) = e^{iHt} a_p e^{−iHt} = a_p e^{−iE_pt},        a_p†(t) = a_p† e^{iE_pt}.

Putting these phases into the expansion gives the field at any time,

    φ(x, t) = ∫ d³p/(2π)³ (2E_p)^{−1/2} ( a_p e^{−i(E_pt − p·x)} + a_p† e^{i(E_pt − p·x)} ).

In four-vector notation the exponent is `∓ip·x`, with the Lorentz scalar `p·x = p⁰t − p·x` and `p⁰ = E_p`. The operator `a_p` multiplies the *positive-frequency* solution `e^{−iE_pt}`, and `a_p†` the *negative-frequency* one `e^{+iE_pt}`. The negative-energy solutions that troubled the one-particle Klein–Gordon equation (the advanced quantum mechanics book, §12.1.2) are no longer states: they are the coefficients of creation operators, and every state the field creates has positive energy.

**Example 3.10** (Heisenberg picture: a(t) = a e^{-i omega t}). For one oscillator with `ω = 2`, the program forms `e^{iHt}ae^{−iHt}` with SciPy's matrix exponential on 30 levels. It then prepares a *coherent state* `|α⟩ = e^{−|α|²/2}Σ_n αⁿ/√(n!)|n⟩` with `α = 1.5` (the quantum mechanics book, §5.3.1), evolves it, and compares the expectation value of `φ = (a + a†)/√(2ω)` with the classical oscillation `√(2/ω) α cos ωt`:

```text
--- Example 3.10: Heisenberg picture: a(t) = a e^{-i omega t}
omega = 2, t = 0.7: max |e^(iHt) a e^(-iHt) - a e^(-i omega t)| < 1e-13: True
coherent state alpha = 1.5:   t    <phi(t)>     sqrt(2/omega) alpha cos(omega t)
                             0.0   +1.50000000   +1.50000000
                             0.4   +1.04506006   +1.04506006
                             0.7   +0.25495071   +0.25495071
                             1.2   -1.10609057   -1.10609057
```

The annihilation operator turns at the mode's frequency, and the coherent state's field follows the classical solution to eight digits. A classical field, such as a radio wave, sits inside the quantum field as a coherent state of many quanta in one mode. [Chapter 8](08-photons.md) quantizes the electromagnetic field the same way, mode by mode.

#### Exercises

**Exercise 3.10.** Derive `P = ∫ d³p/(2π)³ p a_p†a_p` from `P = −∫ d³x π∇φ`, showing explicitly why the `a_pa_{−p}` terms and the constant term drop out.

<details><summary>Answer</summary>

The `a_pa_q` term has `q = −p`, and the product of `−(−i)√(E_p/2)` from `−π` with `iq(2E_q)^{−1/2}` from `∇φ` makes it `∫ d³p/(2π)³ (p/2) a_pa_{−p}`. Since `a_pa_{−p} = a_{−p}a_p`, relabelling `p → −p` shows the integral equals minus itself, hence zero; likewise for `a_p†a_{−p}†`. The mixed terms give `½∫ p (a_pa_p† + a_p†a_p) = ∫ p a_p†a_p + ½∫ p [a_p, a_p†]`, and the last term is `½(2π)³δ³(0)∫ d³p p/(2π)³ = 0` by symmetry. Unlike the energy, the vacuum momentum needs no subtraction.

</details>

**Exercise 3.11.** Show that the field `φ(x, t)` above satisfies the Klein–Gordon equation `(∂_t² − ∇² + m²)φ = 0` as an operator equation.

<details><summary>Answer</summary>

On `e^{∓i(E_pt − p·x)}`, `∂_t² − ∇² + m²` gives `−E_p² + p² + m² = 0`, and `a_p`, `a_p†` are constants. The quantum field obeys the classical equation; the quantum content is in the commutators.

</details>

**Exercise 3.12.** In Example 3.10 the identity `e^{iHt}ae^{−iHt} = ae^{−iωt}` held to `10⁻¹³` although the truncated `[a, a†]` is wrong on the top level. Why?

<details><summary>Answer</summary>

The truncated `H` is exactly `diag(ω(n + ½))` and the truncated `a` keeps its true elements, so `⟨n − 1|e^{iHt}ae^{−iHt}|n⟩ = √n e^{iω(n − ½)t}e^{−iω(n + ½)t} = √n e^{−iωt}` exactly. The truncation preserves `[H, a] = −ωa`; it spoils only `[a, a†]`.

</details>

**Exercise 3.13.** In the continuum, the finite-size part of the zero-point energy of a massive scalar on a circle of length `L` is `−(m/π)Σ_{n≥1} K₁(nmL)/n`, with `K₁` a modified Bessel function. Evaluate it for `m = 1`, `L = 4`, compare with a fine lattice (`N = 256`, `a = L/N`), and show that it tends to `−π/(6L)` as `m → 0`.

<details><summary>Answer</summary>

The formula gives `−0.00399859`; the lattice `E₀ − Lε_vac` is `−0.00400292` at `N = 64` and `−0.00399887` at `N = 256`, converging to it. For small argument `K₁(z) ≈ 1/z`, so the sum becomes `−(1/(πL))Σ1/n² = −(1/(πL))(π²/6) = −π/(6L)`, which is the periodic Casimir energy of Exercise 3.26. For large `mL` only `n = 1` matters, and `K₁(z) ≈ √(π/2z)e^{−z}` gives the `L^{−1/2}e^{−mL}` decay seen in Example 3.9.

</details>

