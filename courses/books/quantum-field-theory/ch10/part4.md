
## 10.4 Bhabha Scattering and Crossing

Electron–positron elastic scattering, `e⁻e⁺ → e⁻e⁺`, was first computed by Bhabha (1936). It is `e⁺e⁻ → μ⁺μ⁻` with the muons replaced by electrons, and that one change doubles the diagrams: since the final particles are the same species as the initial ones, the pair can exchange a photon and fly on, or annihilate into a photon that makes a new pair. The two interfere with a sign fixed by Fermi statistics. The process also shows that apparently different reactions are one function of the Mandelstam variables, a property called crossing.

### 10.4.1 Two Diagrams and a Fermi Sign

Label the reaction `e⁻(p₁) e⁺(p₂) → e⁻(p₃) e⁺(p₄)` in the CM frame, with the outgoing electron at angle `θ` to the incoming one.

#### Exchange and Annihilation

In the *t-channel* diagram the pair exchanges a virtual photon of momentum `p₁ − p₃` and keeps its identities, with propagator `1/t`, `t = (p₁ − p₃)²`. In the *s-channel* diagram the pair annihilates into a photon of momentum `p₁ + p₂` that makes the final pair, with propagator `1/s`. Reading the fermion lines backwards as in [§9.1.3](09-qed-tree-level.md#913-reading-a-diagram), the t-channel lines are `ū₃γ^μu₁` and `v̄₂γ_μv₄`, the s-channel lines `v̄₂γ_μu₁` (annihilation) and `ū₃γ^μv₄` (creation). With a relative sign `η` still to be found,

    M = e² { [ū₃γ^μu₁][v̄₂γ_μv₄]/t + η [ū₃γ^μv₄][v̄₂γ_μu₁]/s }.

With energy `√s/2` and momentum `p` for each particle in the CM frame,

    t = −2p²(1 − cos θ),   u = −2p²(1 + cos θ),   s + t + u = 4m²,

which for `m → 0` become `t = −(s/2)(1 − cos θ)` and `u = −(s/2)(1 + cos θ)`. The s-channel photon is timelike (`s > 0`), carrying energy but no momentum; the t-channel photon is spacelike (`t < 0`), carrying momentum but no energy, like the Coulomb photon of [Sub chapter 10.3](#103-mott-scattering). At small angles `t → 0`, and the t-channel will dominate everything.

**Example 10.19** (Bhabha kinematics). The program builds the momenta with `qft.qed_cm_kinematics` at `√s = 10 GeV`, `cos θ = 0.5`, with the physical electron mass, and computes the invariants with `qft.mandelstam_invariants`:

@@OUT 10.19@@

`s = 100`, `t = −25` and `u = −75 GeV²` up to the electron mass, which shifts `u` in the sixth decimal, and `s + t + u = 4m_e²` exactly.

#### Where the Minus Sign Comes From

The sign `η` is not a convention. Both diagrams come from the same second-order term of the Dyson series and differ in which field operator destroys or creates which particle. The field `ψ` contains `b` (destroy an electron) and `d†` (create a positron), and `ψ̄` contains `b†` and `d`. The t-channel uses `b₃†b₁` at one vertex and `d₂d₄†` at the other, which normal-orders to `−d₄†d₂`. The s-channel uses `b₃†d₄†` (create the final pair) and `d₂b₁` (destroy the initial one). To carry the initial state `b₁†d₂†|0⟩` to the final state `b₃†d₄†|0⟩`, the operators must be moved past one another, and each exchange of two fermion operators costs a sign. The two strings need numbers of exchanges that differ by an odd number.

This is the rule [§9.1.3](09-qed-tree-level.md#913-reading-a-diagram) stated as "diagrams that differ by exchanging two identical fermions carry a relative −1", the field-theory face of the Pauli principle. The scalar operators of Chapter 3 commuted, and every Wick contraction came with `+`. Fermion operators anticommute, and the order in which they meet is recorded in the sign.

**Example 10.20** (The Fermi sign from operator algebra). Rather than count exchanges by hand, the program represents the four modes (`b₁`, `d₂`, `b₃`, `d₄`) as 16×16 matrices with `qft.jordan_wigner_annihilators(4)` from Chapter 7, which obey the anticommutation relations exactly, and evaluates the two operator strings between the initial and final states:

@@OUT 10.20@@

The t-channel string gives `−1`, the s-channel string `+1`. With the spinor factors in the order written above, `η = −1`:

    M = e² { [ū₃γ^μu₁][v̄₂γ_μv₄]/t − [ū₃γ^μv₄][v̄₂γ_μu₁]/s }.

The overall sign of `M` is unobservable; only the relative one matters.

#### What the Sign Does

The course function `qft.bhabha_msq_spinors` sums the sixteen spin amplitudes from explicit spinors and takes `relative_sign` as an argument, so the sign can be tested directly.

**Example 10.21** (What the sign does to the cross section). At `√s = 10 GeV`, `cos θ = 0.5`, the program evaluates `bhabha_msq_spinors` with both signs and decomposes the massless result into the three terms of [§10.4.2](#1042-the-squared-amplitude-and-crossing):

@@OUT 10.21@@

The physical sign gives `50 + 1.25 − 9 = 42.25` (in units of `e⁴`); the wrong sign flips the interference and gives 60.25, a cross section 43% too large at this angle. Bhabha scattering has been measured far better than that, so the minus sign required by Fermi statistics is an experimental fact, confirmed at every electron–positron collider.

#### Exercises

**Exercise 10.18.** For Møller scattering, `e⁻(p₁)e⁻(p₂) → e⁻(p₃)e⁻(p₄)`, write the two diagrams and their relative sign. Which Mandelstam variables appear in the propagators?

<details><summary>Answer</summary>

Both exchange a photon: directly, with momentum `p₁ − p₃` (propagator `1/t`), and crossed, with `p₁ − p₄` (propagator `1/u`). `M = e²{[ū₃γ^μu₁][ū₄γ_μu₂]/t − [ū₄γ^μu₁][ū₃γ_μu₂]/u}`, the minus sign because swapping the identical final electrons is an odd permutation of fermion operators. There is no annihilation diagram, since two electrons cannot annihilate, and the total cross section needs the `½` for identical particles of [§6.4.3](06-scattering.md#643-identical-particles).

</details>

**Exercise 10.19.** Show that the interference of the two Bhabha diagrams, summed over spins, is a single trace, and evaluate it for massless electrons.

<details><summary>Answer</summary>

With `A = [ū₃γ^μu₁][v̄₂γ_μv₄]` and `B* = [v̄₄γ^νu₃][ū₁γ_νv₂]`, the spinors chain into one loop: `Σ AB* = Tr[p̸₃γ^μp̸₁γ_νp̸₂γ_μp̸₄γ^ν]`. The identity `γ^μa̸γ_νb̸γ_μ = −2b̸γ_νa̸` and then `γ_νp̸₁p̸₄γ^ν = 4p₁·p₄` give `−8(p₁·p₄)Tr[p̸₃p̸₂] = −32(p₁·p₄)(p₂·p₃) = −8u²`. In `¼Σ|M|²` the cross term is `¼e⁴ · 2 · (−η)(−8u²)/(st) = 4e⁴u²/(st)` for `η = −1`, negative because `t < 0 < s`.

</details>

### 10.4.2 The Squared Amplitude and Crossing

With the sign fixed, the spin sum proceeds as in [Chapter 9](09-qed-tree-level.md). Two of the three terms are squared amplitudes of processes we already know, with their variables relabelled.

#### The Three Terms

Squaring `M` gives the squared t-channel term and the squared s-channel term, each a product of two traces, and the single-trace interference of Exercise 10.19. For massless electrons,

    ¼Σ|M|² = 2e⁴ [ (s² + u²)/t² + 2u²/(st) + (t² + u²)/s² ].

The last term is `e⁺e⁻ → μ⁺μ⁻` from [Chapter 9](09-qed-tree-level.md): the annihilation diagram does not care which lepton pair it makes. The first is the same function with `s ↔ t`. The middle term, `4e⁴u²/(st)`, is always negative because `s` and `t` have opposite signs. The t-channel term grows as `1/(1 − cos θ)²` forward, the s-channel term is the gentle `1 + cos²θ`, and the interference sits between. The course evaluates the formula as `qft.bhabha_msq_massless(s, t, u)` and the cross section `|M|²/(64π²s)` ([§6.3.3](06-scattering.md#633-the-cm-cross-section-and-laboratory-units)) as `qft.bhabha_dcs`.

**Example 10.22** (The massless formula against spinors). At `√s = 10 GeV` the program compares `bhabha_msq_spinors` (physical electron mass, sign `−1`) with `bhabha_msq_massless` over a range of angles and prints the three terms:

@@OUT 10.22@@

Spinors and formula agree to about one part in 10⁸; the differences visible at forward angles are the electron-mass corrections the massless formula drops. The t-channel term rises from 2.5 at `cos θ = −0.8` to 159,202 at `cos θ = 0.99` while the s-channel term stays between 1 and 2. The interference is about a fifth of the total near 90° and 0.5% of it at `cos θ = 0.99`.

#### Crossing Symmetry

That the t-channel term is the muon-pair result with `s ↔ t` is an example of *crossing symmetry*. The same field operator `ψ` destroys an incoming electron and creates an outgoing positron, and the amplitude is one analytic function of the momenta. So the amplitude with an incoming particle of momentum `p` continues into the amplitude with an outgoing antiparticle of momentum `−p`, and negated momenta permute the Mandelstam variables.

Take `e⁻(p₁)e⁺(p₂) → μ⁻(p₃)μ⁺(p₄)` and move the positron to the final state as an electron of momentum `p₃′ = −p₂`, and the `μ⁻` to the initial state with momentum `p₂′ = −p₃`. The new reaction is `e⁻μ⁻ → e⁻μ⁻`; the old `s = (p₁ + p₂)²` becomes `(p₁ − p₃′)² = t′`, the old `t` becomes `s′`, and `u` is unchanged. So

    ¼Σ|M(e⁻μ⁻ → e⁻μ⁻)|² = 2e⁴(s² + u²)/t².

In the spin sums each fermion moved across contributes `−1`, because `Σuū = p̸ + m` becomes `−(p̸′ − m) = −Σvv̄` at `p = −p′`; two are moved here, and the signs cancel. A crossed process is a musical phrase played with the instruments swapped: same notes, new roles. In the variables of the annihilation, `e⁺e⁻ → μ⁺μ⁻` lives where `s > 0` and `t < 0`, and `e⁻μ⁻ → e⁻μ⁻` where `t > 0` and `s < 0`: two physical regions of one function, separated by a region no experiment can reach.

**Example 10.23** (Crossing: electron–muon scattering). A helper in the program computes `¼Σ|M|²` for `e⁻μ⁻ → e⁻μ⁻` directly from its single diagram, `M = (e²/t)[ū₃γ^μu₁][ū₄γ_μu₂]`, with explicit spinors for both masses, and compares it with `2(s² + u²)/t²` and with the crossed function `qft.ee_mumu_msq_massless(t, s, u)`:

@@OUT 10.23@@

The crossed formula is the `e⁻μ⁻` formula, and the spinor calculation agrees with both up to muon-mass corrections of order `10⁻⁴`. The Bhabha t-channel term of Example 10.21, 50, is `ee_mumu_msq_massless(−25, 100, −75)`.

#### Exercises

**Exercise 10.20.** Evaluate the Bhabha `¼Σ|M|²` at `θ = 90°` in the CM frame, and `dσ/dΩ` there at `√s = 10 GeV`.

<details><summary>Answer</summary>

`t = u = −s/2`: the terms are 5, −1 and ½, so `¼Σ|M|² = 2e⁴ · 4.5 = 9e⁴` and `dσ/dΩ = 9α²/(4s) = 0.46654 nb/sr` at 10 GeV, nine times the muon-pair value at that angle.

</details>

**Exercise 10.21.** Tree-level `e⁺e⁻ → μ⁺μ⁻` has no forward–backward asymmetry ([§9.3.2](09-qed-tree-level.md#932-why-1--cos²θ-helicity)). Does Bhabha scattering? Why?

<details><summary>Answer</summary>

Strongly. The t-channel term `∝ 1/(1 − cos θ)²` is not symmetric under `cos θ → −cos θ`: the outgoing electron prefers the incoming electron's direction, because small momentum transfers are far more likely than large ones. Example 10.22 has `¼Σ|M|²/e⁴ = 1452` at `cos θ = 0.9` against 4.1 at `cos θ = −0.8`. This is the kinematics of photon exchange, not parity violation.

</details>

### 10.4.3 Small Angles and Luminosity

The `1/t²` pole is the most useful feature of Bhabha scattering: it makes the small-angle rate enormous and its theory clean.

#### The 1/t² Pole

At small angles `t ≈ −sθ²/4` and `u ≈ −s`, so `¼Σ|M|² ≈ 2e⁴ · 2s²/t² = 64e⁴/θ⁴` and

    dσ/dΩ ≈ 16α²/(sθ⁴),

the Rutherford `1/θ⁴` of [Sub chapter 10.3](#103-mott-scattering), for the same reason: at small momentum transfer the exchanged photon is the Coulomb field between two charges. The muon-pair rate stays finite forward; Bhabha scattering grows without bound, the infinite range of the Coulomb force. No detector reaches `θ = 0`, where the beam travels, so the cross section between two angles is finite.

**Example 10.24** (Bhabha against muon pairs). The program compares `bhabha_dcs` with `ee_mumu_dcs` of [Chapter 9](09-qed-tree-level.md) at `√s = 10 GeV`, in nb/sr, and checks `bhabha_dcs` against `|M|²/(64π²s)` from `bhabha_msq_massless`:

@@OUT 10.24@@

The ratio is 9 at 90°, 450 at 30° and half a million at 5°. Even at 150° Bhabha scattering is twice the muon rate, because its s-channel term *is* the muon rate and the t-channel term adds to it.

#### Counting Bhabhas to Measure Luminosity

A collider's *luminosity* `L` turns a cross section into a rate, `σL` events per second. Beam currents and bunch sizes give it only to a few per cent, so instead one counts a process of known cross section: `N` events of cross section `σ` mean `∫L dt = N/σ`. Small-angle Bhabha scattering is ideal. Its cross section is large, so statistics are excellent; it is pure photon exchange at small `|t|`, where QED is precise and the Z boson or unknown physics is suppressed by powers of `|t|/s`; and it depends on the detector only through its angles. The LEP luminometers were small calorimeters a few metres from the collision point covering a few tens of milliradians. Integrating the small-angle formula between `θ₁` and `θ₂`,

    σ ≈ ∫ 2πθ dθ · 16α²/(sθ⁴) = (16πα²/s)(1/θ₁² − 1/θ₂²).

**Example 10.25** (A small-angle luminometer). The program integrates the full tree-level `bhabha_dcs` over `30 < θ < 50 mrad` at `√s = 91.19 GeV`, the Z mass, and compares with the small-angle formula and with the pure-QED muon-pair cross section `4πα²/(3s)`:

@@OUT 10.25@@

The small-angle formula is 0.07% above the full integral: at these angles the t-channel pole is the whole story. One side of the luminometer sees about 89 nb, over eight thousand times the QED muon-pair cross section. On the Z peak the resonance raises the muon-pair rate far above its QED value, but still well below the luminometer's. Precision luminosity measurements start from this number and add radiative corrections, the Z contribution and the detector's exact acceptance.

#### Exercises

**Exercise 10.22.** How many Bhabha events per second and per hour does the luminometer of Example 10.25 record at `L = 10³¹ cm⁻²s⁻¹`?

<details><summary>Answer</summary>

`σ = 89.06 nb = 8.906 × 10⁻³² cm²`, so `σL = 0.89` per second, about 3200 per hour. A 0.1% statistical precision (10⁶ events) takes about 13 days, which is why luminometers sit where the cross section is largest.

</details>

**Exercise 10.23.** The luminosity depends on the inner angle through `1/θ₁²`. How precisely must `θ₁ = 30 mrad` be known for a 0.1% luminosity measurement with `θ₂ = 50 mrad`?

<details><summary>Answer</summary>

`δσ/σ = 2(δθ₁/θ₁)(1/θ₁²)/(1/θ₁² − 1/θ₂²) = 3.125 δθ₁/θ₁`, so 0.1% needs `δθ₁ = 9.6 μrad`: at 2.5 m from the collision point, an inner radius known to 24 μm. Luminometers are machined and surveyed accordingly.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- F. Mandl and G. Shaw, *Quantum Field Theory*, 2nd ed., Wiley, 2010.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- F. Halzen and A. D. Martin, *Quarks and Leptons: An Introductory Course in Modern Particle Physics*, Wiley, 1984.
- A. H. Compton, *A Quantum Theory of the Scattering of X-rays by Light Elements*, Physical Review, 1923.
- O. Klein and Y. Nishina, *Über die Streuung von Strahlung durch freie Elektronen nach der neuen relativistischen Quantendynamik von Dirac*, Zeitschrift für Physik, 1929.
- N. F. Mott, *The Scattering of Fast Electrons by Atomic Nuclei*, Proceedings of the Royal Society of London A, 1929.
- H. J. Bhabha, *The Scattering of Positrons by Electrons with Exchange on Dirac's Theory of the Positron*, Proceedings of the Royal Society of London A, 1936.
