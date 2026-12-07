## 12.4 EPR, Bell and No Signaling

Each half of a singlet is maximally mixed, yet the halves are perfectly anticorrelated along every axis. Einstein, Podolsky and Rosen took this as proof that quantum mechanics is incomplete. Bell showed that their alternative, outcomes fixed in advance by local instructions, makes a prediction quantum mechanics violates, and experiment has sided with quantum mechanics. None of it, as the last section shows, can carry a message.

### 12.4.1 Perfect Anticorrelation and the EPR Argument

What does the singlet predict for analyzers along different axes, and how far can predetermined answers reproduce it?

#### The Singlet's Correlation Function

Alice measures along the unit vector `a`, Bob along `b`, each recording `±1`, the eigenvalues of `a·σ` and `b·σ`. Their **correlation** is the average product of the results,

    E(a, b) = ⟨(a·σ) ⊗ (b·σ)⟩,

`+1` if they always agree, `−1` if they always disagree, 0 if unrelated. Take `a = ẑ` and `b = cos θ ẑ + sin θ x̂`. Then `(a·σ) ⊗ (b·σ) = cos θ σ_z ⊗ σ_z + sin θ σ_z ⊗ σ_x`. On the singlet, `σ_z ⊗ σ_z` gives `−1` on both `|↑↓⟩` and `|↓↑⟩`, while `σ_z ⊗ σ_x` turns it into `(|↑↑⟩ + |↓↓⟩)/√2`, which is orthogonal to it. Hence

    E(a, b) = −cos θ = −a·b,

the last form for any axes by the rotational invariance of Section 12.3.2 (Exercise 12.20). Each marginal is ½, and the joint probabilities are `P(same) = sin²(θ/2)` and `P(opposite) = cos²(θ/2)`, whose difference is `E`. The module's version, for analyzers in the `x–z` plane, is two lines:

```python
def spin_correlation(state, theta_a, theta_b):
    op = kron(spin_observable(theta_a), spin_observable(theta_b))
    return expectation(op, state).real
```

**Example 12.19** (Singlet correlations and joint probabilities). `spin_correlation` at five angles, and the joint probabilities computed independently from the projectors `P_± = (1 ± n̂·σ)/2`:

@@OUT 12.19@@

The correlation depends only on the angle between the analyzers: the singlet's rotational invariance, read off from experiment.

#### Gloves in Boxes

Perfect anticorrelation alone is not mysterious. Ship the left glove of a pair to Alice and the right to Bob in closed boxes. When Alice finds a left glove she knows at once that Bob's is right, yet nothing travelled between the boxes: the handedness was fixed at packing. Bell made the same point with his colleague Bertlmann's odd socks.

Einstein, Podolsky and Rosen (1935) argued that the singlet must be like the gloves. Alice can choose any axis and then predict with certainty Bob's result along it, without disturbing his distant particle. A quantity predictable with certainty without disturbance was, for them, an "element of reality", so Bob's particle must carry a definite answer for every axis, fixed at the source. The quantum state assigns no such answers, so quantum mechanics would be incomplete, awaiting **hidden variables**.

The glove picture can be made quantitative. Let each pair carry a random unit vector `λ`, uniform on the sphere, with outcomes

    A = sign(a·λ),      B = −sign(b·λ).

Along a common axis the results are always opposite. For analyzers at angle `θ` the results agree when `λ` lies between the great circles perpendicular to `a` and `b`: two lunes of angle `θ`, a fraction `θ/π` of the sphere. So

    E_local(θ) = −1 + 2θ/π,      0 ≤ θ ≤ π.

**Example 12.20** (The glove picture: hidden directions on a sphere). 400,000 seeded random directions, averaged at five angles:

@@OUT 12.20@@

The sample follows the straight line within its sampling error of about 0.002. It matches quantum mechanics at 0°, 90° and 180° and falls short in between: at 45° it gives `−0.500` where the singlet gives `−0.707`. Could a cleverer model reproduce the cosine? Bell's theorem says no.

#### Exercises

**Exercise 12.20.** Show that `E(a, b) = −a·b` for the singlet, using only its rotational invariance and the value of `σ₁·σ₂` on it.

<details><summary>Answer</summary>

`E = Σ_ij a_i b_j T_ij` with `T_ij = ⟨σ_i ⊗ σ_j⟩`. Invariance under every `U ⊗ U` makes `T = RTRᵀ` for every rotation `R`, so `T_ij = c δ_ij`. Its trace is `⟨σ₁·σ₂⟩ = 4⟨S₁·S₂⟩ = 2⟨S² − S₁² − S₂²⟩ = 2(0 − ¾ − ¾) = −3`, so `c = −1` and `E = −a·b`.

</details>

**Exercise 12.21.** For the singlet with analyzers 60° apart, find `P(+, +)` and check it with the projectors.

<details><summary>Answer</summary>

`P(same) = sin²30° = ¼`, split equally between `++` and `−−`, so `P(+, +) = ⅛ = 0.125`. The program's `⟨P_+(0) ⊗ P_+(60°)⟩` on the singlet is 0.125000.

</details>

### 12.4.2 Bell's Theorem and the CHSH Inequality

Bell (1964) found a combination of correlations that every local hidden-variable model keeps bounded and quantum mechanics exceeds. Experiments, and the module, use the form of Clauser, Horne, Shimony and Holt (1969), CHSH.

#### Local Hidden Variables and the Bound |S| ≤ 2

Let each pair carry a hidden variable `λ` of any kind, with density `ρ(λ)`. **Locality**: Alice's result `A(a, λ) = ±1` depends on her own setting and `λ` only, and Bob's `B(b, λ)` likewise. **Measurement independence**: `ρ(λ)` does not depend on the settings, which are chosen freely after the pair has left. Then `E(a, b) = ∫ρ(λ) A(a, λ) B(b, λ) dλ`. Alice chooses between `a` and `a′`, Bob between `b` and `b′`, and

    S = E(a, b) − E(a, b′) + E(a′, b) + E(a′, b′).

For fixed `λ`, abbreviating `A = A(a, λ)` and so on, the integrand is

    AB − AB′ + A′B + A′B′ = A(B − B′) + A′(B + B′).

If `B = B′`, the first bracket is 0 and the second `±2`; if `B = −B′`, the reverse. So the integrand is `±2` for every `λ`, and its average obeys the **CHSH inequality**

    |S| ≤ 2.

The proof uses nothing about spins or about the nature of `λ`. Random outcomes do not help: the coin flips can be included in `λ`. So every local model is a mixture of the `2⁴ = 16` **deterministic local strategies** `(A, A′, B, B′)`, which the module lists:

```python
def chsh_local_strategies():
    from itertools import product
    return [((p, q, r, s), p * r - p * s + q * r + q * s)
            for p, q, r, s in product((1, -1), repeat=4)]
```

**Example 12.21** (Sixteen local strategies and their mixtures). The strategies, the bracket argument checked on each, and 20,000 seeded random mixtures:

@@OUT 12.21@@

Every strategy gives `±2`, eight of each, and no mixture leaves `[−2, 2]`. As a game: Alice and Bob, separated, each receive one of two questions at random and answer `±1`. They win if their answers are equal, except for the pair `(a, b′)`, which needs different answers. Each round is won with probability `(1 ± E)/2`, so the average is `½ + S/8`, and no prearranged strategy wins more than `¾` of the rounds.

#### The Quantum Violation

For the singlet with `a = 0`, `a′ = π/2`, `b = π/4`, `b′ = 3π/4` in the `x–z` plane, three pairs are 45° apart and `(a, b′)` is 135° apart:

    S = −cos 45° + cos 135° − cos 45° − cos 45° = −4 cos(π/4) = −2√2.

`|S| = 2.828` exceeds the local bound by 41%: no local model, with any hidden variables whatever, reproduces the singlet.

Why does the cosine win? Read the bound as a triangle inequality. Let `M = (1 + E)/2` be the probability of equal results, a "mismatch" against perfect anticorrelation. `S ≥ −2` is equivalent to

    M(a, b′) ≤ M(a, b) + M(a′, b) + M(a′, b′):

if the three links of the chain `a, b, a′, b′` were all anticorrelated, `A = −B = A′ = −B′`, the ends would differ, so an equal pair of ends needs a mismatch somewhere along the chain. In a local model mismatches add at most like lengths along a path. The singlet's `M = sin²(θ/2) ≈ θ²/4` grows quadratically, so three short links cost far less than one long one. The glove model's `M = θ/π` is exactly additive and just reaches the bound.

**Example 12.22** (The quantum violation). `S` at the optimal angles; along the family `a = 0`, `b = φ`, `a′ = 2φ`, `b′ = 3φ`, against `S(φ) = cos 3φ − 3 cos φ`; the chain of mismatches; and the game:

@@OUT 12.22@@

Along the family `|S|` rises from 2 (all axes equal) to `2√2` at `φ = π/4` and falls to 0 at `π/2`. The three links have mismatch 0.439340 in all, the ends 0.853553: the triangle inequality fails twofold. The singlet wins the game `cos²(π/8) = 85.4%` of the time against the local 75%, once Bob flips the sign of his answers to make `S` positive.

#### Tsirelson's Bound and the Experiments

Tsirelson (1980) proved that nothing beats `2√2`. Take observables with eigenvalues `±1`, so `A² = A′² = B² = B′² = 1`, and form the **CHSH operator** `𝓑 = A ⊗ (B − B′) + A′ ⊗ (B + B′)`. Squaring, the terms `BB′ + B′B` cancel between the two squares, and

    𝓑² = 4 · 1 + [A, A′] ⊗ [B, B′].

Each commutator has norm at most 2, so `𝓑²` has no eigenvalue above 8 and `|S| = |⟨𝓑⟩| ≤ 2√2`. The identity shows where the excess comes from: if Alice's or Bob's two observables commuted, `𝓑² = 4` and `|S| ≤ 2`. The violation needs incompatible observables ([§3.3.1](03-uncertainty.md#331-commutators)) on *both* sides, together with entanglement.

Weaker entanglement gives a weaker violation. For `cos t|00⟩ + sin t|11⟩`, `⟨σ_z ⊗ σ_z⟩ = 1`, `⟨σ_x ⊗ σ_x⟩ = sin 2t` and the mixed `x–z` terms vanish, so in the `x–z` plane `E(a, b) = â·T b̂` with `T = diag(sin 2t, 1)` in `(x, z)`. Then `S = â·T(b̂ − b̂′) + â′·T(b̂ + b̂′)`. Alice's best `â`, `â′` align with these vectors, giving `|T(b̂ − b̂′)| + |T(b̂ + b̂′)|`. With `b̂ ± b̂′` perpendicular, of lengths `2 sin β` and `2 cos β`, the maximum over `β` is `2√(|Tu|² + |Tv|²)` for orthonormal `u`, `v`, that is

    max |S| = 2√(1 + sin²2t),

above 2 for every entangled member, and `2√2` only at `sin 2t = 1`.

**Example 12.23** (Tsirelson's bound and a weaker violation). BFGS maximization of `|S|` (`scipy.optimize`) from 20 seeded starts for the singlet, the spectrum of `𝓑` and the identity for `𝓑²`, and the optimum for the family:

@@OUT 12.23@@

No start beats `2√2`; `𝓑` has eigenvalues `±2√2` and two zeros, and the singlet is the eigenvector of `−2√2`. The family follows `2√(1 + sin²2t)`: 2.141 at `t = π/16`, 2.449 at `π/8`.

Aspect, Dalibard and Roger (1982) switched the analyzer settings for entangled photon pairs while the photons were in flight (periodically, a weakness later removed), so that no light-speed signal could inform one side of the other's setting, and found a clear violation. Two loopholes remained: the *locality loophole*, closed by fast setting choices at large separation, and the *detection loophole*, in which a local model exploits undetected pairs, closed by detecting nearly every pair. Hensen et al. (2015) closed both at once, with electron spins in diamond 1.3 km apart, and two photonic experiments did so the same year. Local hidden variables of the kind EPR hoped for are ruled out.

#### Exercises

**Exercise 12.22.** Bell's own local model: `λ` uniform on a circle, `A = sign cos(a − λ)` and `B = −sign cos(b − λ)`. Compute `E(θ)` and `S` at the CHSH angles.

<details><summary>Answer</summary>

`sign cos(a − λ)` is `+1` on a half-circle centred at `a`. The half-circles for `a` and `b` differ on arcs of total length `2θ`, a fraction `θ/π`, where `A = B`. So `E(θ) = −1 + 2θ/π` for `0 ≤ θ ≤ π`, linear where quantum mechanics has `−cos θ`: `−0.5` at `π/4` against `−0.707`. At the CHSH angles `S = −½ − ½ − ½ − ½ = −2`: the model reaches the local bound exactly and cannot pass it. The program's quadrature over 7200 points of the circle gives `S = −2.0000`.

</details>

**Exercise 12.23.** For `cos(π/8)|00⟩ + sin(π/8)|11⟩`, find the largest `|S|` along the family `a = 0`, `b = φ`, `a′ = 2φ`, `b′ = 3φ`, and compare with the best over all angles.

<details><summary>Answer</summary>

A scan in `φ` refined by a bounded minimizer gives `|S| = 2.4300` at `φ = 0.2729π`, below the optimum `2√(3/2) = 2.4495`: the optimal analyzers for a less entangled state are not equally spaced.

</details>

**Exercise 12.24.** The proof of `|S| ≤ 2` used locality and measurement independence. Show by a model that `|S| = 4` becomes possible when locality is dropped. What about measurement independence?

<details><summary>Answer</summary>

Let `A = +1` always and let Bob answer `−1` if Alice measured `a` and he `b′`, else `+1`. Then three correlations are `+1`, `E(a, b′) = −1` and `S = 4`. Without measurement independence, a source that knows the coming settings can send `λ` values implementing the same table. Either way the two brackets of `A(B − B′) + A′(B + B′)` no longer constrain each other. Experiments separate the sides beyond light-speed contact and choose the settings with fast random generators.

</details>

### 12.4.3 No Signaling

Could Alice use the singlet's correlations to send Bob a message faster than light? No, and the proof is a short calculation with the partial trace.

#### What Bob Holds When Alice Has Looked

Alice measures along `n̂` and finds `+1`. The pair is projected by `P_+ ⊗ 1`, `P_+ = (1 + n̂·σ)/2`. Since the singlet is `(|+n̂, −n̂⟩ − |−n̂, +n̂⟩)/√2`, what remains is `|+n̂⟩|−n̂⟩`: Bob's spin now points along `−n̂`, or along `+n̂` if she found `−1`, each with probability ½. Her choice of axis does decide the axis of Bob's spin in each run; this state reduction is what troubled EPR. The module traces Alice out of each projected branch and normalizes:

```python
for sign in (1, -1):
    proj = kron((SIGMA_0 + sign * spin_observable(theta)) / 2, SIGMA_0)
    branch = partial_trace(proj @ rho @ proj, (2, 2), keep=[1])
    p = np.trace(branch).real
    probs.append(p)
    conds.append(branch / p)
```

**Example 12.24** (What Bob holds when Alice has looked). For four of Alice's axes at angle `θ` from `z`, the outcome probabilities and Bob's conditional Bloch vectors:

@@OUT 12.24@@

Given Alice's `+1`, Bob's Bloch vector is `(−sin θ, 0, −cos θ) = −n̂`; given `−1`, `+n̂`. Each conditional state is pure, pointing along Alice's axis.

#### Averaged Over Alice's Outcomes, Nothing Moves

But Bob does not know her result, so his state is the probability-weighted average of the two. For any state `ρ` of the pair,

    Σ_± p_± ρ_B|± = Σ_± Tr_A[(P_± ⊗ 1) ρ (P_± ⊗ 1)] = Tr_A[(Σ_± P_±) ρ] = Tr_A ρ = ρ_B.

The middle step moves the right-hand projector to the left by the cyclic property of the partial trace for operators acting on A alone, `Tr_A[(X ⊗ 1)Y] = Tr_A[Y(X ⊗ 1)]`, and uses `P_±² = P_±`; the next uses `P_+ + P_− = 1`. The result is Bob's state before Alice did anything, *whatever axis she chose*. For the singlet her measurement makes Bob's half a 50/50 mixture of `±n̂`, and by Example 12.18 all such antipodal mixtures are the same matrix `𝟙/2`.

**Example 12.25** (Averaged over Alice's outcomes, nothing moves). Bob's unconditional state for five of Alice's axes, for the singlet and for `cos(π/8)|00⟩ + sin(π/8)|11⟩`, against the partial trace of the untouched pair:

@@OUT 12.25@@

The singlet gives `𝟙/2` to `10⁻¹⁴` for every axis. The partially entangled state gives Bob `⟨σ_z⟩ = cos²(π/8) − sin²(π/8) = 0.707107`, unchanged by anything Alice does; the proof never used the form of the state.

#### Two Notebooks, Compared Afterwards

The correlations live in the *comparison* of the records. Alice and Bob each write a list of `±1` results. Bob's list alone is a sequence of fair coin flips, whatever Alice did. Only when the two notebooks are brought together, over an ordinary channel, does `E = −cos θ` appear in the products of matching entries.

**Example 12.26** (Two notebooks, compared afterwards). 20,000 singlet pairs for each of three axes of Alice, each pair's two results drawn from the Born-rule joint probabilities; Bob always measures along `z`:

@@OUT 12.26@@

Bob's fraction of `+1` stays within two standard deviations (`0.5/√20000 ≈ 0.0035`) of ½ for every choice of Alice's, while the matched records follow `−cos θ`. Nothing in Bob's notebook depends on Alice's axis, so she cannot send a bit with it.

Quantum mechanics is nonlocal in Bell's sense: its correlations cannot be explained by instructions carried from the source. It is local in the sense that matters for causality: no choice on one side changes the statistics on the other, and relativity is safe. Entanglement correlates results but cannot carry a message. Its uses as a resource, in teleportation and key distribution, belong to a second course.

#### Exercises

**Exercise 12.25.** Show that a unitary `U` applied by Alice to her half leaves `ρ_B` unchanged. What general statement covers this and the measurement of the text?

<details><summary>Answer</summary>

`Tr_A[(U ⊗ 1)ρ(U† ⊗ 1)] = Tr_A[(U†U ⊗ 1)ρ] = Tr_A ρ = ρ_B` by the same cyclic property. A measurement with an unreported outcome is `ρ → Σ_k (P_k ⊗ 1)ρ(P_k ⊗ 1)` with `Σ P_k = 1`, which the text showed leaves `ρ_B` alone. No operation confined to A changes B's reduced state: the no-signaling theorem.

</details>

**Exercise 12.26.** For `cos(π/8)|00⟩ + sin(π/8)|11⟩`, what is Bob's probability of spin up along `z`, before and after Alice measures along any axis? Can he learn anything about her choice from it?

<details><summary>Answer</summary>

`P(up) = (1 + ⟨σ_z⟩_B)/2 = cos²(π/8) = 0.853553`, before and after, for every axis. It tells Bob which state the source makes, nothing about Alice: a message needs a statistic that changes with the sender's choice, and none does.

</details>

## Further reading

- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press, 2018.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- W. Pauli, *The connection between spin and statistics*, Physical Review, 1940.
- A. Einstein, B. Podolsky and N. Rosen, *Can quantum-mechanical description of physical reality be considered complete?*, Physical Review, 1935.
- J. S. Bell, *On the Einstein Podolsky Rosen paradox*, Physics Physique Fizika, 1964.
- J. F. Clauser, M. A. Horne, A. Shimony and R. A. Holt, *Proposed experiment to test local hidden-variable theories*, Physical Review Letters, 1969.
- B. S. Tsirelson, *Quantum generalizations of Bell's inequality*, Letters in Mathematical Physics, 1980.
- A. Aspect, J. Dalibard and G. Roger, *Experimental test of Bell's inequalities using time-varying analyzers*, Physical Review Letters, 1982.
- B. Hensen et al., *Loophole-free Bell inequality violation using electron spins separated by 1.3 kilometres*, Nature, 2015.
- M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum Information*, Cambridge University Press, 2000.
