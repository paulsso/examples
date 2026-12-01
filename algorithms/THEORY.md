# Algorithms & Their Use Cases — Theory Companion

[DOCUMENTATION.md](DOCUMENTATION.md) answers four questions per algorithm:
*what problem, what insight, what cost, where it runs*. This companion
answers the fifth: **why is it correct, and why does it cost exactly
that?** Each chapter below mirrors the course chapter of the same number
and adds:

- **Theory** — invariants, proofs, recurrences, probability bounds, and how
  production systems deviate from the textbook.
- **Worked examples** — code from [`theory_examples.py`](theory_examples.py)
  with its *actual* output. The examples import the course's own
  `main.py`, so they test the code you read in the chapters, not a cleaned-up
  copy.
- **Exercises** — with hints in collapsible blocks.
- **Test sketch** — how the chapter's key functions would sit in CI.

```bash
make theory     # runs theory_examples.py; exits nonzero on any failed check
```

The tail of a passing run:

```text
  [ok] max-merge is EXACTLY the sketch of the union
  [ok] sum of 2^-r over the demo registers is exact in binary64
  course demo: estimate 974, relative error -2.60%, max register 16
  n=100: raw HLL 240  zero registers 173  linear counting 100.3
  [ok] linear counting wins at small n

ALL THEORY CHECKS PASSED
```

Where it fits naturally, the material is tied to physics and signal
processing: Grover search as a rotation (chapter 1), graph Laplacians and
heat flow (3), Fermat's principle (4), percolation (7), nilpotent operators
(8), max-plus linear systems and CUSUM detection (9), matched filtering by
FFT (10), and estimator variance (12).

## Table of Contents

- [0. How to read an algorithm — the proof toolkit](#0-how-to-read-an-algorithm--the-proof-toolkit)
- [1. Binary Search](#1-binary-search)
- [2. Quicksort](#2-quicksort)
- [3. Breadth-First Search](#3-breadth-first-search)
- [4. Dijkstra's Algorithm](#4-dijkstras-algorithm)
- [5. Edit Distance](#5-edit-distance)
- [6. Interval Scheduling](#6-interval-scheduling)
- [7. Union-Find](#7-union-find)
- [8. Topological Sort](#8-topological-sort)
- [9. Kadane's Algorithm](#9-kadanes-algorithm)
- [10. Rabin-Karp](#10-rabin-karp)
- [11. Reservoir Sampling](#11-reservoir-sampling)
- [12. HyperLogLog](#12-hyperloglog)
- [The same algorithm in four languages](#the-same-algorithm-in-four-languages)
- [Further reading](#further-reading)

---

## 0. How to read an algorithm — the proof toolkit

### Theory

Four tools carry almost every proof in this course.

| Tool | Shape | Used in |
|---|---|---|
| **Loop invariant** | a predicate true before the loop, preserved by each iteration, and which at exit (plus the exit condition) implies the postcondition | 1, 3, 4, 8, 9 |
| **Variant (ranking) function** | an integer that strictly decreases every iteration and is bounded below → termination | 1, 2, 8 |
| **Exchange / stays-ahead argument** | transform any optimum into the greedy answer without losing value | 4, 6 |
| **Linearity of expectation + indicators** | write a random cost as a sum of 0/1 variables, sum their probabilities | 2, 10, 11, 12 |

A loop invariant is a conservation law for a discrete dynamical system: the
loop body is a map `state → state`, and the invariant is a function of state
whose truth value is conserved. Termination is the discrete analogue of a
Lyapunov function — a quantity bounded below that strictly decreases. Most
real bugs in these algorithms are an invariant silently violated at an
edge (an off-by-one in `hi`, a pivot left out of the partition, a
`busy_until` initialized wrong).

Cost arguments come in three flavours, and it matters which one a bound is:

- **Worst case** — a max over inputs (binary search's probe count).
- **Expected** — over the algorithm's *own* randomness, for every input
  (randomized quicksort), or over a *distribution of inputs* (deterministic
  Lomuto on a random permutation). The second is weaker: an adversary
  chooses the input.
- **Amortized** — a worst case over *sequences* of operations, proved with a
  potential function Φ (union-find, dynamic arrays). Amortized cost =
  actual cost + ΔΦ; summed over a sequence the ΔΦ telescope.

### Worked example

The invariant can be *executed*. `lower_bound_checked` asserts
`all(a[:lo] < x) and all(a[hi:] >= x)` on every pass and asserts that the
variant `hi - lo` drops:

```python
def lower_bound_checked(a, x):
    lo, hi, it = 0, len(a), 0
    while lo < hi:
        assert all(v < x for v in a[:lo]) and all(v >= x for v in a[hi:])
        mid = lo + (hi - lo) // 2
        before = hi - lo
        if a[mid] < x: lo = mid + 1
        else:          hi = mid
        assert hi - lo < before          # variant decreases -> termination
        it += 1
    return lo, it
```

```text
  [ok] lower_bound invariant holds on 200 random arrays
```

At exit `lo == hi`, so the invariant reads "everything left of `lo` is `< x`,
everything from `lo` on is `>= x`": exactly the postcondition of
`lower_bound`. No case analysis required.

### Exercises

1. State an invariant for the course's three-way `binary_search_idx` that
   also covers the early `return mid`.
2. Why is "expected O(n log n) for every input" (randomized pivot) a
   stronger statement than "O(n log n) on a random input" (fixed pivot)?

<details><summary>Hints</summary>

1. "If `target` occurs in `a`, it occurs in `a[lo:hi]`." Early return is
   trivially correct; at exit the interval is empty, so it does not occur.
2. In the second, the adversary picks the input after seeing the pivot
   rule (sorted input defeats last-element pivoting). In the first, the
   randomness is drawn *after* the input is fixed; no single input is bad.

</details>

### Test sketch

```text
property "lower_bound postcondition":
  for random sorted a, random x:
    i = lower_bound(a, x)
    assert (i == len(a) or a[i] >= x) and (i == 0 or a[i-1] < x)
```

---

## 1. Binary Search

### Theory

**Correctness.** For the course's three-way loop the invariant is *"if
`target` is in `a`, it is in `a[lo:hi]`"*. Sortedness makes both branch
updates preserve it: `a[mid] < target` means every index `≤ mid` holds a
value `< target`.

**Probe count, exactly.** Let `s = hi - lo`. After a probe that misses,
the new size is either `mid - lo = ⌊s/2⌋` or `hi - mid - 1 = ⌈s/2⌉ - 1 ≤
⌊s/2⌋`. So after k misses `s_k ≤ ⌊n/2^k⌋`, and the loop needs `s ≥ 1` to
run, giving at most `⌊log₂ n⌋ + 1 = bit_length(n)` probes. The example below
verifies that this bound is *attained* for every n from 1 to 2048; for
n = 1,000,000 it is 20, matching DOCUMENTATION.md.

**Lower bound.** A comparison-based search must distinguish n+1 outcomes
(n positions or "absent"). Each probe is one bit if comparisons are
two-way, so `⌈log₂(n+1)⌉` probes are necessary in the worst case. Binary
search is optimal up to the one extra probe that the three-way early exit
costs.

**Overflow.** `lo + (hi - lo) / 2` is safe because `hi - lo` is
non-negative and at most `hi`. `(lo + hi) / 2` overflows a 32-bit `int`
once `lo + hi > 2³¹ - 1` — at array sizes above about 1.07 billion. Rust's
`usize` and Python's unbounded ints remove the bug class; C and C++ only
remove it by discipline.

**Cache behaviour.** Binary search on a sorted array touches `log₂ n`
cache lines, all but the last few of them misses. B-trees and the
Eytzinger (BFS-order) layout put the first few levels of the implicit
search tree in a few cache lines, which is why databases do not use a
plain sorted array.

**Tie-in: Grover's algorithm.** Binary search needs *structure* (order).
With *no* structure — an oracle `f(x) = [x = w]` over N items — classical
search needs N/2 queries on average. Grover's quantum search needs
`≈ (π/4)√N`. The whole algorithm is a rotation in a 2-D subspace. Let `|s⟩`
be the uniform superposition and `θ = arcsin(1/√N)` the angle between `|s⟩`
and the subspace orthogonal to the marked state `|w⟩`. The oracle
`O = I − 2|w⟩⟨w|` and the diffusion `D = 2|s⟩⟨s| − I` are both reflections,
and the product of two reflections is a rotation by twice the angle between
their mirrors:

```text
G = D·O   restricted to span{|w>, |w_perp>}   =   R(2θ)
amplitude on |w> after r steps:  sin((2r+1)θ)
optimal r = floor(π / (4θ)) ≈ (π/4)·√N
```

Two lessons for an algorithmist. (1) Grover is optimal: Bennett,
Bernstein, Brassard and Vazirani proved Ω(√N) queries are necessary for
unstructured search. (2) For *ordered* search the quantum advantage
collapses to a constant factor. Høyer, Neerbek and Shi proved a lower
bound of `(1/π) ln N ≈ 0.22 log₂ N` queries, so `log₂ N` is beaten only
by a constant. Structure helps far more than quantum parallelism does.
The continuous-time version (Farhi & Gutmann) uses the Hamiltonian
`H = |w⟩⟨w| + |s⟩⟨s|`. Its two lowest eigenstates are split by a gap of
`≈ 2/√N`, and the search time is set by that gap. This is the same
physics as a two-level system driven at resonance.

### Worked example

```python
def grover(n_qubits, marked, iterations):
    N = 1 << n_qubits
    psi = np.full(N, 1.0 / math.sqrt(N))
    for _ in range(iterations):
        psi[marked] = -psi[marked]          # oracle: phase flip
        psi = 2.0 * psi.mean() - psi        # diffusion: 2|s><s| - I
    return float(psi[marked] ** 2)
```

```text
== 1. binary search: invariant, probe count, Grover ==
  [ok] lower_bound invariant holds on 200 random arrays
  [ok] course binary search: worst probes = bit_length(n), n=1..2048
  probes for n=1,000,000: 20
  N=1024  theta=0.031255  optimal iterations r=25
  P(success) after r: simulated 0.999461  formula 0.999461
  P(success) after 2r (over-rotated): 0.000230
  [ok] Grover matches sin^2((2r+1)theta)
  [ok] Grover over-rotation destroys the answer
  eigenphases of G: -0.062510, +0.062510  (2*theta = 0.062510)
  [ok] Grover iterate eigenphase = 2*theta
  queries: classical unsorted ~N/2=512, Grover 25, binary search (sorted) 11
```

Note the over-rotation: running 2r iterations rotates *past* `|w⟩` and
success probability falls to 0.00023. Unlike a classical search, Grover
is not monotone. You must know (or estimate, by quantum counting) how
many items are marked.

### Exercises

1. Prove `hi - mid - 1 ≤ ⌊s/2⌋` for `mid = lo + ⌊s/2⌋`.
2. Write `upper_bound` (first index with `a[i] > x`) and state its
   invariant. How do `lower_bound` and `upper_bound` together give the
   count of `x` in O(log n)?
3. With M marked items among N, what is θ and the optimal Grover r?
4. "Binary search the answer": given a monotone predicate `P(c)` on
   integers, prove the half-open loop finds the least c with `P(c)` true.

<details><summary>Hints</summary>

1. `hi - mid - 1 = s - ⌊s/2⌋ - 1 = ⌈s/2⌉ - 1 ≤ ⌊s/2⌋`.
2. Invariant: `a[:lo] ≤ x < a[hi:]`. Count = `upper_bound − lower_bound`.
3. `sin θ = √(M/N)`, `r ≈ (π/4)√(N/M)`.
4. Same as `lower_bound` with `a[i] >= x` replaced by `P(i)`; monotonicity
   is exactly "sortedness" of the boolean array `P`.

</details>

### Test sketch

```text
test "probe bound is tight":
  for n in 1..2048:
    a = [0, 2, 4, ..., 2n-2]
    assert max(probes(a, t) for t in -1..2n) == bit_length(n)

test "absent and present":
  assert binary_search([2,5,8,...,91], 23) == 5
  assert binary_search(same, 4) == -1
  assert binary_search([], 7) == -1
```

---

## 2. Quicksort

### Theory

**The master theorem.** Divide-and-conquer costs satisfy
`T(n) = a·T(n/b) + f(n)`. The recursion tree has `a^k` nodes at depth k,
each costing `f(n/b^k)`. Let `c* = log_b a` (the exponent of the number of
leaves, `n^{c*}`):

| Case | Condition | T(n) | Who dominates |
|---|---|---|---|
| 1 | `f(n) = O(n^{c*−ε})` | Θ(n^{c*}) | the leaves |
| 2 | `f(n) = Θ(n^{c*} log^k n)` | Θ(n^{c*} log^{k+1} n) | every level equally |
| 3 | `f(n) = Ω(n^{c*+ε})`, regularity | Θ(f(n)) | the root |

The per-level cost forms a geometric series, and the case is just which
end of the series dominates. Balanced quicksort and merge sort are case 2:
`a = b = 2`, `f = n`, so `n log n`. Karatsuba's `3T(n/2) + n` is case 1,
`n^{log₂3} = n^{1.585}`. The example solves both recurrences exactly at
`n = 2²⁰`: `2T(n/2)+n = n log₂ n + n` exactly, and `U/n^{1.585} → 3`.

**Expected comparisons: the 2n ln n result.** Lomuto compares each of the
`hi − lo` non-pivot elements to the pivot once, so on a random permutation
the pivot rank is uniform and

```text
C_n = (n − 1) + (2/n) Σ_{k=0}^{n−1} C_k
n C_n − (n−1) C_{n−1} = 2(n−1) + 2 C_{n−1}
C_n/(n+1) = C_{n−1}/n + 4/(n+1) − 2/n          (telescopes)
C_n = 2(n+1) H_n − 4n  =  2n ln n − (4 − 2γ) n + O(log n)
    ≈ 1.386 n log₂ n − 2.846 n
```

The **indicator proof** gives the same answer and generalizes. Let
`z₁ < … < z_n` be the sorted keys. `z_i` and `z_j` are compared iff one of
them is the *first* pivot chosen from `{z_i, …, z_j}`. Any pivot strictly
between them separates them for ever. By symmetry that probability is
`2/(j − i + 1)`. Then `E[C] = Σ_{i<j} 2/(j−i+1)`, and summing gives the
closed form. The linear correction term is large at practical n: at
n = 1000, `2n ln n` overshoots the exact value by 26%. In the table below
the ratio creeps toward 1 only logarithmically.

**Recursion depth.** The pivots of a random-input quicksort form a random
binary search tree. Its height concentrates at `4.311 ln n − 1.953 ln ln n
+ O(1)` (Devroye, Reed), but those corrections are large at n = 1000: the
measured mean depth is 21.2, against a leading term of 29.8. The worst case
is the stack depth on sorted input, 999 for n = 1000, so the course's
two-sided recursion has O(n) worst-case stack. Recursing into the smaller
side and looping on the larger caps it at `log₂ n`.

**Introsort** (Musser, 1997) keeps quicksort's average case and caps its
worst case. Give each call a depth budget of `2⌊log₂ n⌋`. When the budget
runs out, heapsort the subarray: O(m log m) worst case, no extra memory.
Subarrays of 16 or fewer elements go to insertion sort, which beats any
recursion at that size. The worst case is then at most
`budget × n + heapsort`, which is O(n log n). libstdc++'s `std::sort` is
exactly this, with a median-of-three pivot. Rust's `sort_unstable` uses
the same structure (a partition sort with a heapsort fallback) and adds
pattern detection. The C standard does not require `qsort` to be
quicksort; glibc historically used a merge sort when memory allowed.

### Worked example

```text
== 2. quicksort: master theorem, 2n ln n, introsort ==
  T(n)=2T(n/2)+n at n=2^20: T/(n log2 n) = 1.0500
  U(n)=3U(n/2)+n at n=2^20: U/n^1.585 = 2.9994
  [ok] 2T(n/2)+n solves exactly to n log2 n + n
  [ok] 3T(n/2)+n -> 3 n^log2(3) - 2n
  n=   10: exact E[C]=     24.44  2n ln n=     46.05  ratio=0.531
  n=  100: exact E[C]=    647.85  2n ln n=    921.03  ratio=0.703
  n= 1000: exact E[C]=  10985.91  2n ln n=  13815.51  ratio=0.795
  simulated mean comparisons over 200 shuffles: 11033.9 (exact 10985.9)
  mean recursion depth: 21.2  (4.311 ln n = 29.8)
  [ok] simulation within 2% of 2(n+1)H_n - 4n
  sorted input, Lomuto: 499500 comparisons, depth 999
  [ok] sorted input costs exactly n(n-1)/2
  introsort on sorted input: 35055 comparisons, depth 19 (budget 18)
  [ok] introsort sorts sorted input
  [ok] introsort sorted: below budget*n + 2 n log2 n = 37932
  introsort on random input: 10877 comparisons, depth 16 (budget 18)
  [ok] introsort sorts random input
  [ok] introsort random: below budget*n + 2 n log2 n = 37932
```

The adversarial input that costs plain Lomuto 499,500 comparisons costs
introsort 35,055 — 14× fewer. It spends its 18 levels peeling one element
each (about 18,000 comparisons), then heapsorts the remainder. On random
input introsort never reaches the fallback; it beats plain quicksort
slightly (10,877 vs ≈ 11,000) because insertion sort handles the leaves.
The reported depth 19 is 18 partition levels plus the heapsort call.

### Exercises

1. Lomuto does `n − 1` comparisons per partition but up to `n − 1` swaps.
   Hoare's partition does about `n/2` swaps. Compute the expected swap
   count of Lomuto on a random permutation.
2. Show that median-of-three pivoting reduces the constant to
   `(12/7) n ln n ≈ 1.714 n ln n` comparisons (setup only: the pivot rank
   density becomes `6k(n−k)/n³`).
3. Construct an input of size 8 on which the course's Lomuto quicksort
   recurses 7 deep. Is it the only one?
4. Quickselect: derive `E[C] ≤ 4n` for finding the k-th smallest.

<details><summary>Hints</summary>

1. Each element `< pivot` causes one swap, plus the final pivot swap:
   expected `(n−1)/2 + 1` per partition. The recurrence is the comparison
   recurrence at half weight plus one per partition, so swaps are about
   half the comparisons, roughly `n ln n`.
2. Plug the density into the continuous recurrence
   `C(n) = n + 2∫ C(x) p(x) dx` and solve with the ansatz `C = a n ln n`.
3. Sorted, reverse-sorted, and any input where each pivot is an extreme of
   its subarray. There are `2^{n−1}` such inputs.
4. Expected size after one partition is at most `3n/4` for the worst k, so
   `C ≤ n + C(3n/4)`, a geometric series.

</details>

### Test sketch

```text
property "sorts":          for random lists L: quicksort(L) == sorted(L)
property "permutation":    multiset(quicksort(L)) == multiset(L)
test "adversarial bound":  comparisons(introsort(range(n))) <= 2*floor(log2 n)*n + 2*n*log2 n
test "average":            mean comparisons over 200 shuffles within 2% of 2(n+1)H_n - 4n
test "no deep stack":      introsort(range(10**6)) completes with default stack limit
```

---

## 3. Breadth-First Search

### Theory

**Correctness: the two-value queue invariant.** At every moment the queue
holds vertices whose `dist` values are nondecreasing from head to tail and
span at most one: `d, …, d, d+1, …, d+1`. Popping a `d` and pushing its
undiscovered neighbours at `d+1` preserves this. Hence vertices are
dequeued in nondecreasing distance. By induction on d, the first time a
vertex is discovered it is discovered from a vertex at true distance
`δ − 1`, so `dist = δ`. Breaking the invariant is how BFS bugs look in
practice, for example with a deque used LIFO on one end.

**Algebraic view.** With adjacency matrix A,
`((I + A)^k)_{sv} > 0` iff v is within k hops of s. BFS computes the first
k at which each entry turns positive without forming any matrix product:
O(V + E) instead of O(k·V³). The same idea at scale is
`GraphBLAS`-style BFS as sparse matrix-vector products over a Boolean
semiring.

**Spectral graph theory.** The Laplacian `L = D − A` satisfies

```text
xᵀ L x = Σ_{edges (u,v)} (x_u − x_v)²   ≥ 0
```

so L is positive semidefinite. `Lx = 0` iff x is constant on every
connected component. The **multiplicity of eigenvalue 0 is the number of
components**, which is BFS's connectivity question answered by linear
algebra. The second-smallest eigenvalue λ₂, the *algebraic connectivity*
(Fiedler), measures how well-connected the graph is. Two classic bounds
connect it to hop distances:

- Mohar: `diameter ≥ 4 / (n λ₂)`.
- If A has d distinct eigenvalues, `diameter ≤ d − 1`. The polynomial
  `(I+A)^k` for `k ≥ d` lies in the span of lower powers, so new
  reachability cannot appear later.

**Heat flow and quantum walks.** `du/dt = −L u` is the heat equation on the
graph. Because `1ᵀL = 0`, total heat `Σ u_i` is **conserved**, and the
state relaxes to the uniform distribution at rate λ₂ (the spectral gap).
Random walks mix the same way. Replace `e^{−Lt}` by `e^{−iLt}` and you have
a continuous-time quantum walk: L is the tight-binding Hamiltonian of the
graph. BFS is the "speed of light" of these processes: in discrete time,
nothing can reach v before step `dist(s, v)`.

### Worked example

```text
== 3. BFS: queue invariant, matrix powers, Laplacian spectrum ==
  [ok] traced BFS == course bfs_hops
  [ok] queue holds <= 2 consecutive distance values, nondecreasing
  hops via (I+A)^k: [0, 1, 1, 2, 3, 4, 2]
  [ok] matrix-power reachability reproduces BFS layers
  Laplacian eigenvalues: [-0.0000, 0.3820, 0.8851, 2.0000, 2.6180, 3.2541, 4.8608]
  [ok] one zero eigenvalue <=> connected
  algebraic connectivity lambda2 = 0.3820; diameter = 4; Mohar bound 4/(n*lambda2) = 1.496
  [ok] diameter >= 4/(n lambda2)
  distinct adjacency eigenvalues: 7 -> diameter <= 6
  [ok] diameter <= (#distinct eigenvalues of A) - 1
  [ok] two components -> two zero eigenvalues
  t= 0.5: total heat 1.000000000000, max deviation from 1/n 0.530712
  t= 2.0: total heat 1.000000000000, max deviation from 1/n 0.232951
  t=10.0: total heat 1.000000000000, max deviation from 1/n 0.010395
  [ok] heat flow on a graph conserves the total
```

The course graph is close to a path (5–4–3–2–6 with a 0–1–3 detour), and
its small λ₂ = 0.382 says so. A unit of heat dropped on leaf 5 is still
1% away from uniform at t = 10, which is consistent with `e^{−λ₂ t}` decay
(`e^{−3.82} ≈ 0.022` times the initial mode amplitude). Total heat is
conserved to 12 digits.

### Exercises

1. Prove the two-value queue invariant formally, including the base case.
2. 0-1 BFS: if edge weights are 0 or 1, push 0-edges to the *front* of a
   deque. Which invariant replaces the two-value one?
3. Show that a graph is bipartite iff its Laplacian spectrum equals its
   signless-Laplacian (`D + A`) spectrum, and give the BFS test.
4. Bidirectional BFS: for branching factor b and distance d, estimate the
   saving.

<details><summary>Hints</summary>

1. Base: queue = `[s]`. Step: the popped vertex has the minimum value d;
   pushes have `d + 1 ≤ (tail value) + 1` and `≥` tail because tail ≤ d+1.
2. The deque is still sorted with span ≤ 1. It is Dijkstra with a bucket
   queue of two buckets.
3. Flip the sign of x on one side of the bipartition. BFS: 2-colour by
   layer parity; an edge inside a layer is an odd cycle.
4. `2 b^{d/2}` vs `b^d` visited vertices.

</details>

### Test sketch

```text
test "course graph":   bfs_hops(adj, 0) == [0, 1, 1, 2, 3, 4, 2]
property "edges are 1-Lipschitz":  for every edge (u,v): |dist[u] - dist[v]| <= 1
property "tree edges": every v != s with dist[v] > 0 has a neighbour at dist[v]-1
property "spectral":   #components(BFS) == #(|eig(L)| < 1e-9)
```

---

## 4. Dijkstra's Algorithm

### Theory

**Correctness.** Invariant: for every *settled* vertex u, `dist[u] = δ(u)`.
For every unsettled v, `dist[v]` is the length of the shortest path to v
whose interior lies entirely in the settled set S. Suppose u is the next
vertex settled (minimal `dist`) but some path P to u is shorter than
`dist[u]`. P starts in S and ends outside it, so it has a first edge
`x → y` with x ∈ S, y ∉ S. Then

```text
dist[y] ≤ δ(x) + w(x,y) ≤ len(P) < dist[u]
```

which contradicts the choice of u. The middle inequality, "a prefix of P
is no longer than P", is exactly where **non-negative weights** are used.
With one negative edge the proof breaks, and so does the algorithm, as
shown below.

**Priority-queue cost models.** Dijkstra performs V `extract-min`s and up
to E `decrease-key`s, so its cost is `V·T_extract + E·T_decrease`:

| Queue | extract-min | decrease-key | Dijkstra |
|---|---|---|---|
| Unsorted array (course) | O(V) | O(1) | **O(V²)** |
| Binary heap | O(log V) | O(log V) | O((V + E) log V) |
| Binary heap, lazy deletion | O(log E) | push O(log E) | O(E log V) |
| Fibonacci heap (Fredman–Tarjan) | O(log V) amortized | **O(1) amortized** | **O(E + V log V)** |

The Fibonacci heap gets O(1) amortized decrease-key by *cutting* a node
from its parent and deferring consolidation to extract-min. The potential
function `Φ = trees + 2·marked` pays for the cascading cuts, and the
"Fibonacci" name comes from the bound `size(degree k) ≥ F_{k+2} ≥ φ^k`,
which caps degrees at `log_φ n`. In practice its constants and pointer
chasing lose to a binary or 4-ary heap with lazy deletion on almost every
real graph. Its value is the asymptotic bound for dense graphs.
**The array scan is optimal for dense graphs**: when `E ≈ V²/2` the binary
heap does more work than the scan (see the cost table below). Production
road-routing engines precompute: contraction hierarchies and hub labels
answer queries in microseconds, and Dijkstra runs only at preprocessing
time.

**Physics.** Dijkstra is the discrete form of **Fermat's principle**: the
settled frontier is a wavefront of constant travel time, and each vertex
is "lit" in arrival order. The fast marching method (Sethian) solves the
eikonal equation `|∇T| = 1/c(x)` on a grid with *exactly* this
settle-the-minimum loop, plus an upwind finite-difference update in place
of edge relaxation.

### Worked example

The algorithm is written once against an abstract `PriorityQueue`. The two
concrete queues count their own work units:

```python
class PriorityQueue(abc.ABC):
    @abc.abstractmethod
    def push_or_decrease(self, item, key): ...
    @abc.abstractmethod
    def pop_min(self): ...

class ArrayScanPQ(PriorityQueue):   ...  # O(1) decrease, O(V) extract
class BinaryHeapPQ(PriorityQueue):  ...  # heapq + lazy deletion

def dijkstra_generic(adj, src, pq): ...  # identical for both
```

```text
== 4. dijkstra: PQ interface, heap vs array scan, negative edges ==
  [ok] ArrayScanPQ reproduces course result [0, 7, 9, 20, 20, 11]
  [ok] BinaryHeapPQ reproduces course result [0, 7, 9, 20, 20, 11]
  [ok] both PQs agree with Bellman-Ford on V=2000, E~10000
  ArrayScanPQ   work units:  1,213,939
  BinaryHeapPQ  work units:     52,122
  [ok] heap does >10x less work on a sparse graph
  cost model (comparisons, constants dropped):
       V         E    array V^2 binary (V+E)lgV Fibonacci E+VlgV
   10000     50000        1e+08       7.97e+05       1.83e+05
   10000  49995000        1e+08       6.64e+08       5.01e+07
  negative edge: dijkstra [0, 2, 5]  bellman-ford [0, 1, 5]
  [ok] dijkstra is wrong with a negative edge
```

On the sparse random graph the heap does 23× less work. On the complete
graph (second cost row) the binary heap's `(V+E) log V` is 6.6× *worse*
than the array scan's V². In the negative-edge example vertex 1 is settled
at cost 2 before the path `0 → 2 → 1` (5 − 4 = 1) is ever examined.

### Exercises

1. Johnson's algorithm makes all-pairs shortest paths with negative edges
   (but no negative cycles) Dijkstra-compatible via reweighting
   `w'(u,v) = w(u,v) + h(u) − h(v)`. Prove `w' ≥ 0` when h comes from one
   Bellman-Ford run, and that shortest paths are preserved.
2. A* with a consistent heuristic h is Dijkstra on reduced costs
   `w(u,v) − h(u) + h(v)`. Show consistency is exactly non-negativity of
   reduced costs.
3. With integer weights in `[0, C]`, a bucket queue (Dial) gives
   O(E + V·C). When does it beat the binary heap?

<details><summary>Hints</summary>

1. h(v) = shortest distance from a virtual source, so
   `h(v) ≤ h(u) + w(u,v)` (the triangle inequality). Path costs shift by
   `h(s) − h(t)`, a constant.
2. Consistency is `h(u) ≤ w(u,v) + h(v)`.
3. When C is small relative to `log V` times the average degree, e.g.
   unit-ish weights on large graphs.

</details>

### Test sketch

```text
test "course graph":  dijkstra(W, 0) == [0, 7, 9, 20, 20, 11]
property "agrees with Bellman-Ford" on random non-negative graphs, for both PQ implementations
property "triangle":  for every edge (u,v,w): dist[v] <= dist[u] + w
property "tight":     every reachable v != s has some edge with dist[v] == dist[u] + w
test "negative edge is out of contract": document it, or assert(w >= 0) at input
```

---

## 5. Edit Distance

### Theory

**Optimal substructure.** Let `D(i, j)` be the distance between prefixes
`a[:i]` and `b[:j]`. In an optimal edit script the *last* column of the
alignment is one of: `a[i−1]` deleted, `b[j−1]` inserted, or the two
aligned (cost 0 if equal, else 1). Removing that column leaves an
alignment of smaller prefixes. If that alignment were not optimal, we
could replace it with a cheaper one and improve the whole (the
cut-and-paste argument). Hence

```text
D(i, j) = min( D(i−1, j) + 1,  D(i, j−1) + 1,  D(i−1, j−1) + [a_{i−1} ≠ b_{j−1}] )
```

Overlapping subproblems (each `D(i,j)` is needed by three parents) are why
memoization collapses an exponential recursion to `(m+1)(n+1)` cells.

**DP = shortest path in a DAG.** Make each cell `(i, j)` a vertex, with
edges right (insert, 1), down (delete, 1) and diagonal (match 0 /
substitute 1). Edit distance is the shortest path from `(0,0)` to `(m,n)`.
The grid is a DAG, and row-major order is a topological order (chapter 8),
so a single relaxation sweep in that order is exactly the DP table fill.
Dijkstra also works, but pays a heap for an order we already know. *Every*
DP is a shortest/longest path in its subproblem DAG. That is the unifying
view across chapters 4, 5, 8 and 9.

**Engineering the table.**

- **Two rows**: `D(i, ·)` depends only on `D(i−1, ·)`, so O(min(m,n))
  memory for the distance alone.
- **Hirschberg** (1975): linear space *with* the alignment, by divide and
  conquer on the middle row. Time doubles; memory drops from O(mn) to O(m+n).
- **Ukkonen's band**: `D(i,j) ≥ |i − j|`, so if the answer is at most k only
  cells with `|i − j| ≤ k` matter. Doubling k until it succeeds gives
  O(n·d) time for distance d. This is why `diff` of near-identical files is
  fast.
- **Myers' bit-parallel** algorithm: a column of the DP as machine words,
  O(n⌈m/w⌉).
- **Lower bound**: Backurs and Indyk (2015) showed that a strongly
  subquadratic algorithm, O(n^{2−ε}), would refute the Strong Exponential
  Time Hypothesis. The quadratic table is probably essential.

Edit distance is a **metric** (non-negative, symmetric, zero iff equal,
triangle inequality). That is what makes BK-trees and other metric-space
indexes valid for spell-check candidate filtering.

### Worked example

```text
== 5. edit distance: grid-DAG shortest path, alignment, band ==
  kitten -> sitting: DP 3  Dijkstra-on-grid 3  script S===S=I
  [ok] DP == shortest path == two-row for kitten/sitting
  sunday -> saturday: DP 3  Dijkstra-on-grid 3  script =II=S===
  [ok] DP == shortest path == two-row for sunday/saturday
  [ok] triangle inequality on 15^3 random DNA triples (it is a metric)
  [ok] Ukkonen band agrees with full DP on 1600 pairs x 13 bands
```

Scripts read left to right: `=` keep, `S` substitute, `I` insert,
`D` delete. `kitten → sitting` is `k→s`, keep `itt`, `e→i`, keep `n`,
insert `g`. The Dijkstra run reuses chapter 4's `BinaryHeapPQ` unchanged,
which is the payoff of the abstract interface.

### Exercises

1. Longest common subsequence is edit distance with substitution cost 2
   (or ∞). Derive `LCS(a,b) = (m + n − D_{indel}(a,b)) / 2`.
2. Damerau's transposition (`ab ↔ ba`, cost 1): add the fourth case, and
   show the restricted version is *not* a metric.
3. Implement Hirschberg and verify it against the full-table traceback on
   random strings.

<details><summary>Hints</summary>

1. With only insert and delete, every unmatched character costs exactly 1.
2. `CA → AC → ABC` costs 2, but restricted (optimal string alignment)
   distance `CA → ABC` is 3, so the triangle inequality fails.
3. Forward DP on `a[:m/2]` and reverse DP on `a[m/2:]` give the optimal
   split column of b; recurse on both halves.

</details>

### Test sketch

```text
test vectors:  ("kitten","sitting") -> 3; ("sunday","saturday") -> 3; ("","abc") -> 3; ("abc","abc") -> 0
property "metric": symmetry, identity, triangle inequality on random triples
property "bounds": |len(a)-len(b)| <= D(a,b) <= max(len(a), len(b))
property "band":   banded(a,b,k) == D(a,b) if D <= k else None
```

---

## 6. Interval Scheduling

### Theory

**Greedy stays ahead.** Let the greedy choices sorted by end be
`g₁, …, g_k` and an optimum `o₁, …, o_m`. Claim: `end(g_r) ≤ end(o_r)` for
every `r ≤ k`. Base: g₁ has the earliest end of all intervals. Step:
`o_{r+1}` starts after `end(o_r) ≥ end(g_r)`, so it was still available
when greedy chose `g_{r+1}`, and greedy picks the earliest available end.
If `m > k`, then `o_{k+1}` starts after `end(g_k)` and greedy would have
taken something. Contradiction, so `k = m`.

**The exchange form.** Take any optimum and replace its first interval
with `g₁`. This cannot create a conflict, since `g₁` ends no later. Recurse
on the intervals that start after `end(g₁)`. Both arguments are short.
Neither survives a change of ordering key, which is the point of the
chapter.

**Why some greedy algorithms work and others don't.** When the feasible
sets form a **matroid** (hereditary, plus the exchange axiom), the greedy
algorithm is optimal for *every* weight function (Rado–Edmonds). Kruskal's
MST is the canonical example, and that is why chapter 7's union-find shows
up there. Interval schedules are hereditary but violate the exchange
axiom. Greedy works for the unweighted count only because of the specific
stays-ahead structure. With weights it fails, and the dynamic programme

```text
OPT(j) = max( OPT(j−1),  w_j + OPT(p(j)) ),   p(j) = last interval ending ≤ start_j
```

solves it in O(n log n). This is chapter 5's tool rescuing chapter 6.

**Related problems.** *Interval partitioning* (minimum rooms to host all
meetings) is solved greedily by start time, and the answer equals the
maximum overlap depth. Here the lower bound is the certificate. On radio
links the same structures appear as TDMA slot allocation; with weights
(priorities) it is the weighted DP.

### Worked example

Every policy shares one selection loop through the `IntervalPolicy` base
class; subclasses only provide `order()`:

```text
== 6. interval scheduling: exchange argument, policies, weights ==
  course instance, earliest end: [(1, 4), (4, 7), (8, 11)]
  [ok] course instance: greedy 3 == brute-force optimum 3
  earliest end      optimal in 300/300 random instances
  earliest start    optimal in 178/300 random instances
  shortest first    optimal in 290/300 random instances
  fewest conflicts  optimal in 300/300 random instances
  [ok] earliest-end greedy is optimal every time
  [ok] start-time and shortest-first greedy both fail somewhere
  constructed trap: fewest-conflicts 3 vs optimum 4
  [ok] fewest-conflicts fails on the trap
  weighted: earliest-end value 9, DP optimum 10
  [ok] weights break the greedy; DP recovers the optimum
```

The most instructive line is *fewest conflicts: 300/300*. Random testing
says the heuristic is correct, yet a constructed instance with 11
intervals (the shape of Kleinberg & Tardos's fewest-conflicts
counterexample) defeats it. A random
test suite is evidence, not proof, and that is the chapter's thesis in
one line.

### Exercises

1. Prove that "earliest start" is optimal for *interval partitioning*
   (minimum rooms), with the maximum overlap depth as the lower bound.
2. Show the trap instance's structure in a sketch: which interval has the
   fewest conflicts, and why is choosing it fatal?
3. Weighted interval scheduling with all weights equal: show that the DP
   reduces to the greedy.

<details><summary>Hints</summary>

1. When room r+1 is opened, r rooms are busy at that start time, so the
   overlap depth is at least r+1.
2. `(6,9)` conflicts with only two intervals, but those two are the middle
   members of the optimal chain `(0,3),(4,7),(8,11),(12,15)`.
3. Induction on j: the DP's choice is always "include j" exactly when
   greedy-by-end would.

</details>

### Test sketch

```text
property "optimal":  for random instances with n <= 10: len(greedy_by_end(iv)) == brute_force_max(iv)
property "feasible": picked intervals pairwise disjoint (touching allowed)
test "course":       picked == [(1,4), (4,7), (8,11)]
test "regression":   the trap instance stays in the suite for any new heuristic
```

---

## 7. Union-Find

### Theory

**Two heuristics, two different jobs.**

- *Union by rank* (or size) links the shallower tree under the deeper one.
  A root of rank r has at least `2^r` nodes, so ranks, and therefore depths
  without compression, are at most `log₂ n`. That alone gives O(log n) per
  operation.
- *Path compression / halving / splitting* shortens paths during `find`.
  Without rank, Tarjan and van Leeuwen (1984) showed this gives
  `Θ(log_{1+m/n} n)` amortized per operation. That is O(log n) when
  `m ≈ n`, not near-constant.

**Together** they give Tarjan's bound (1975) of `O(m·α(m, n))` for m
operations, and Fredman and Saks (1989) proved it optimal in the
cell-probe model. α is the inverse of Ackermann's function, defined in
CLRS's form by

```text
A_0(j) = j + 1,      A_k(j) = A_{k−1}^{(j+1)}(j)   (iterate j+1 times)
α(n)   = min{ k : A_k(1) ≥ n }
```

The values are `A_0(1)=2, A_1(1)=3, A_2(1)=7, A_3(1)=2047`, and `A_4(1)`
exceeds a tower of 2s of height 2048. So `α(n) ≤ 4` for any n that could
exist in this universe. The proof partitions nodes by rank into blocks
whose sizes grow like the Ackermann levels, and charges each pointer jump
during a find either to the find (at most α per find) or to the node
(bounded by a potential that only falls).

**Correction to the course.** The demo links `root(a) → root(b)` with path
halving and **no rank**, so the documented "inverse Ackermann" bound does
not apply to it as written. Its guarantee is the Tarjan–van Leeuwen
O(log n). DOCUMENTATION.md now says so. The example below shows that in
practice halving alone recovers fast: amortization pays for the first
expensive find.

**Physics: percolation.** Open sites of an L×L lattice independently with
probability p. A cluster spans top to bottom with high probability once
`p > p_c ≈ 0.5927` (site percolation, square lattice). At p_c the cluster
size distribution becomes scale-free, the hallmark of a continuous phase
transition. The **Newman–Ziff algorithm** (2000) is union-find. It opens
sites one at a time in random order, unions each with its open
neighbours, and records the moment `find(TOP) == find(BOTTOM)`. One sweep
measures the whole p-axis, and α(n) makes it O(n) per sample. The spread
of the spanning fraction shrinks as `L^{−1/ν}` with `ν = 4/3`. That is
finite-size scaling, visible in the shrinking ± column below.

### Worked example

`DisjointSet` is an abstract base with one hook, `find`. `NaiveLink`,
`CourseHalving` (exactly `main.py`'s logic) and `RankHalving` override it
or the `link` rule, and each counts pointer traversals:

```text
== 7. union-find: rank, halving, inverse Ackermann, percolation ==
  [ok] NaiveLink reproduces the course demo answers
  [ok] CourseHalving reproduces the course demo answers
  [ok] RankHalving reproduces the course demo answers
  A_k(1): A_0(1)=2, A_1(1)=3, A_2(1)=7, A_3(1)=2047
  A_4(1) = A_3^(2)(1) = A_3(2047) > 2^(2^2048) — alpha(n) <= 4 for any real n
  [ok] A_k(1) table
  NaiveLink     chain build         0 steps; 20000 finds 40,898,304 steps (2044.92/find)
  CourseHalving chain build         0 steps; 20000 finds     25,913 steps (1.30/find)
  RankHalving   chain build     4,093 steps; 20000 finds     19,994 steps (1.00/find)
  percolation L=16: p_span = 0.5917 +- 0.0458 (40 runs; p_c = 0.5927 as L->inf)
  percolation L=32: p_span = 0.5875 +- 0.0290 (40 runs; p_c = 0.5927 as L->inf)
  percolation L=64: p_span = 0.5936 +- 0.0198 (40 runs; p_c = 0.5927 as L->inf)
  [ok] Newman-Ziff estimate near the square-lattice p_c
```

The course's linking rule builds a 4096-long chain at zero cost, since
every `unite(i, i+1)` finds two roots immediately. Naive finds then cost
about n/2 each, 2045 on average. Halving pays about 4096 once, flattens
the chain, and averages 1.30 steps per find over 20,000 queries. Rank
never builds the chain at all.

### Exercises

1. Prove that a root of rank r has at least `2^r` descendants under union
   by rank.
2. Kruskal: sort edges, add edge (u,v) iff `find(u) ≠ find(v)`. Prove it
   yields an MST using the cut property, and state its cost.
3. Union-find supports only merges. Sketch how to answer "connected?"
   under edge *deletions* offline: process the timeline in reverse, so
   deletions become insertions.
4. Measure the percolation spread at L = 128 and fit `σ ∝ L^{−1/ν}`.

<details><summary>Hints</summary>

1. Rank increases only when linking two equal-rank roots: `2^r + 2^r`.
2. The lightest edge crossing any cut is in some MST; the components are
   the cut. Cost: O(E log E) for the sort plus O(E α(V)).
3. Reverse the timeline; for interleaved queries use the
   divide-and-conquer-over-time technique with a rollback union-find
   (rank, *no* compression).
4. Expect `σ(128) ≈ 0.012` if `σ(64) ≈ 0.020` and `ν = 4/3`.

</details>

### Test sketch

```text
test "course":   unite(0,1); unite(1,2); unite(3,4) -> connected(0,2), !connected(0,3); unite(2,3) -> connected(0,4)
property "equivalence relation": for random op sequences, connected() agrees with BFS on the union graph
property "rank bound": max rank <= floor(log2 n)   (RankHalving)
perf test "amortized": 10^5 random ops on 10^5 nodes take < C * 10^5 pointer steps
```

---

## 8. Topological Sort

### Theory

**Every finite DAG has a source.** Walk backwards along incoming edges
from any vertex. If every vertex had an incoming edge the walk would never
stop, and among finitely many vertices it would repeat one, giving a
cycle. Kahn's loop invariant: *the emitted prefix is closed under
predecessors, and the in-degree counters of the remaining vertices count
edges from the remaining vertices only*. Removing a source preserves
acyclicity, so a source always exists until the graph is empty. If the
queue empties early, every leftover vertex has in-degree ≥ 1 *within the
leftovers*. By the same backward walk the leftovers contain a cycle, so
Kahn's algorithm is also a cycle detector. Cost: each vertex is enqueued
once and each edge decremented once, O(V + E).

**Algebraic characterisation.** `(A^k)_{uv}` counts walks of length k
from u to v. The following are equivalent for a directed graph with
adjacency matrix A:

1. The graph is acyclic.
2. Some permutation P makes `PAPᵀ` strictly upper triangular. The
   topological order *is* that permutation.
3. A is **nilpotent**: `A^n = 0`.
4. Every eigenvalue is 0. Equivalently `tr(A^k) = 0` for all k, since the
   trace counts closed walks.

The index of nilpotency, the least k with `A^k = 0`, is one more than the
longest path. A nilpotent A also makes `(I − A)^{−1} = I + A + … + A^{n−1}`
a finite sum, which counts all paths. That is the "transfer matrix" of a
feedforward system: in signal-processing terms a DAG is an FIR structure,
and a cycle is what makes the response IIR.

**Levels and parallelism.** Assign `level(v) = 1 + max level(predecessors)`.
Vertices on the same level are mutually independent, so `make -j` can
build them simultaneously. The number of levels is the **critical path**
length, and no schedule with unlimited workers beats it (Brent's bound
relates the two: `T_p ≤ W/p + D`).

**Counting orders.** The number of topological orders (linear extensions)
of a DAG is #P-complete to compute (Brightwell & Winkler, 1991). That is
why tools report *a* topological order, never "the".

### Worked example

```text
== 8. topological sort: nilpotency, cycle detection, levels ==
  [ok] course order [4, 5, 2, 0, 3, 1] respects every edge
  [ok] permuted by the order, A is strictly upper triangular
  number of k-step walks, k=1..6: [6, 2, 1, 0, 0, 0]
  [ok] A^n = 0: a DAG's adjacency matrix is nilpotent
  [ok] all eigenvalues zero
  valid topological orders of the course DAG: 13 (of 720 permutations)
  [ok] 13 linear extensions
  parallel build waves (longest-path levels): [[4, 5], [0, 2], [3], [1]]
  [ok] critical path has 4 nodes (5->2->3->1)
  add edge 1->2: Kahn emits [4, 5, 0], leftover [1, 2, 3]; tr(A^k) = [0, 0, 3, 0, 0, 3]
  [ok] leftover nodes = the cycle; tr(A^3) > 0
```

The walk counts `[6, 2, 1, 0, …]` show the longest path has three edges
(`A^4 = 0`), matching the four build waves. Adding `1 → 2` creates the
cycle `2 → 3 → 1 → 2`. Kahn stalls with exactly those three nodes left,
and `tr(A^3) = 3` counts the cycle once from each of its three starting
points.

### Exercises

1. Modify Kahn to produce the lexicographically smallest order. What data
   structure replaces the FIFO, and what does it cost?
2. DFS-based topological sort: prove that reverse post-order is a valid
   order, using the white-path theorem.
3. Prove that the index of nilpotency of A equals (longest path length + 1).
4. For a build graph, give an algorithm that recomputes only the
   descendants of a changed file, in an order that is safe to parallelize.

<details><summary>Hints</summary>

1. A min-heap of ready vertices: O((V + E) log V).
2. For an edge u→v, v finishes before u in every case (tree, forward, or
   cross edge); a back edge would be a cycle.
3. `(A^k)_{uv} > 0` iff a k-edge walk exists, and in a DAG walks are paths.
4. BFS/DFS from the changed node gives the affected set; run Kahn on the
   induced subgraph and use its levels.

</details>

### Test sketch

```text
property "respects edges": for random DAGs G: for (u,v) in E(G): pos[u] < pos[v]
property "complete":       len(topo(G)) == |V| iff G acyclic (cross-check with DFS colouring)
test "cycle report":       add 1->2 to the course DAG -> leftover == {1,2,3}
test "course":             topo_sort(TOPO_ADJ) == [4, 5, 2, 0, 3, 1]
```

---

## 9. Kadane's Algorithm

### Theory

**Kadane is a dynamic programme.** Define the state
`h_i = max sum of a subarray ending exactly at i`. A subarray ending at i
is either `[i]` alone or a subarray ending at `i−1` extended by `a_i`, so

```text
h_i = max(a_i, h_{i−1} + a_i),       best = max_i h_i
```

The optimal-substructure step: if the best subarray ending at i extends
past `[i]`, its part ending at i−1 must itself be the best ending at i−1.
Otherwise swap it in and improve. The table has one column, so it
compresses to a scalar. That is the "DP distilled to two variables" of the
course text.

**Prefix-sum form.** With `P_j = a_0 + … + a_{j−1}`, the best subarray sum
is `max_j (P_j − min_{i<j} P_i)`: the largest rise of a random-walk-like
path above its running minimum. In finance this is the maximum gain, the
mirror image of maximum drawdown. Kadane's `h` is exactly
`P_{i+1} − min_{k≤i} P_k`.

**A linear system in the max-plus semiring.** Replace `(+, ×)` by
`(max, +)`. Then the update is *linear*: with state `x = (h, best, 0)ᵀ`,

```text
          ⎡ a   −∞   a ⎤
x_i  =    ⎢ a    0   a ⎥  ⊗ x_{i−1}         (⊗: max-plus matrix product)
          ⎣ −∞  −∞   0 ⎦
```

Kadane is a first-order IIR filter in tropical algebra. Matrix
multiplication is associative, so the product of n such matrices can be
evaluated as a balanced tree in O(log n) depth. This is the parallel prefix
scan (Blelloch) that GPU implementations of max-subarray use. The example
multiplies the nine course matrices in tree order and gets 6.

**Signal detection: CUSUM.** Subtract a reference level τ and Kadane's
running state `max(0, h + x − τ)` is Page's CUSUM statistic (1954), the
sequential likelihood-ratio test for a mean shift. Kadane's `best` segment
is the maximum-likelihood location of a single rectangular pulse in
Gaussian noise when the drift is set midway between the two means. The
course's "loudest segment in an audio signal" use case is this detector.

### Worked example

```text
== 9. kadane: DP proof, prefix sums, max-plus scan ==
  course array: best 6 on [3..6] = [4, -1, 2, 1]
  [ok] indices of the best run
  [ok] Kadane == O(n^2) brute force == prefix-sum form, 300 arrays
  max-plus product of 9 matrices (tree order): best = 6
  [ok] associative max-plus scan reproduces Kadane
  pulse at [1200..1299] in N(-0.2,1) noise: Kadane picks [1198..1332], overlap 100
  [ok] Kadane localizes the pulse (overlap >= 80 samples)
```

The pulse experiment adds +1.0 to samples 1200–1299 of N(−0.2, 1) noise.
Kadane recovers all 100 pulse samples and overshoots by 2 and 33 samples,
because noise excursions next to the pulse are indistinguishable from it.
This run uses the raw samples, i.e. a threshold τ = 0. The
likelihood-optimal τ sits midway between the noise and pulse means (0.3),
which penalizes noise samples more and trades overshoot for the risk of
trimming the pulse: the usual detection-threshold trade-off.

### Exercises

1. Divide and conquer gives `T(n) = 2T(n/2) + O(n) = O(n log n)` (best
   crossing subarray in O(n)). Show that returning (total, best prefix, best
   suffix, best) per half makes the combine O(1), so `T = O(n)`, and relate
   the 4-tuple to the max-plus matrix.
2. Circular arrays: the best wrap-around run is `total − (min subarray)`.
   Handle the all-negative case.
3. 2-D maximum submatrix in O(n³) via Kadane on column-pair sums.

<details><summary>Hints</summary>

1. `best = max(bestL, bestR, sufL + preR)`. The 4-tuple is the monoid
   element whose product the matrix encodes.
2. If all elements are negative, `total − min = 0` is the empty run;
   return `max(a)` instead.
3. Fix the top and bottom rows (O(n²) pairs), collapse the columns to an
   array, and run Kadane (O(n)).

</details>

### Test sketch

```text
test "course":       kadane([-2,1,-3,4,-1,2,1,-5,4]) == 6, indices (3, 6)
test "all negative": kadane([-5,-2,-9]) == -2       # documented convention
property "brute":    kadane(a) == max(sum(a[i:j+1]) for i<=j)
property "scan":     tree_reduce(matrices(a)) gives the same best for any bracketing
```

---

## 10. Rabin-Karp

### Theory

**Fixed modulus: expected spurious hits.** With `q = 101` and text that
"looks random" to the hash, each of the `n − m + 1` windows collides with
the pattern hash with probability about `1/q`. That gives about
`(n−m+1)/q` false alarms, each costing an O(m) verification. For
`n = 200,000` that predicts 1980 spurious hits; the run below measures
1994. Total cost is `O(n + (n/q)·m)`, so q must be large relative to m.
With a fixed q an adversary who knows q can force `Θ(nm)`.

**Random base: a guarantee for every input.** Fix a prime p and pick the
base b uniformly in `Z_p`. For two *distinct* strings x ≠ y of length m,

```text
H_b(x) − H_b(y) = Σ_{j} (x_j − y_j) b^{m−1−j}   (mod p)
```

is a nonzero polynomial in b of degree at most m−1. Over a field it has at
most m−1 roots, so

```text
Pr_b[ H_b(x) = H_b(y) ]  ≤  (m − 1) / p
```

for *every* fixed pair, adversarial or not. A union bound over the n
windows gives a false-alarm probability of at most `n(m−1)/p`. With the
Mersenne prime `p = 2⁶¹ − 1` (fast reduction with shifts and adds) that is
negligible. Karp and Rabin's original analysis randomizes the prime
instead, which gives a similar bound via the number of prime factors of
the difference. The example checks the root bound *exhaustively* over all
1009 bases. For `aaaaaaaa` vs `baaaaaab` the difference is `−(b⁷ − 1)`,
and since 7 divides 1008, `Z₁₀₀₉` has exactly seven 7th roots of unity:
the bound is attained.

**FFT string matching: the matched filter.** Encode characters as numbers
and use 0 for a wildcard. For each alignment i compute

```text
S_i = Σ_j p_j t_{i+j} (p_j − t_{i+j})²
    = Σ p_j³ t_{i+j} − 2 Σ p_j² t_{i+j}² + Σ p_j t_{i+j}³
```

Each term is a cross-correlation, and `S_i = 0` iff every non-wildcard
position matches, since each term is a non-negative square. Three FFT
correlations cost O(n log n) regardless of the pattern or alphabet. This
is Fischer–Paterson (1974) in the modern form of Clifford & Clifford
(2007). It is literally a **matched filter**: correlate the received
signal with the template, threshold the output. In double precision the
values reach about `m·122⁴ ≈ 2·10⁸·m`, so round-off is far below the 0.5
threshold for any realistic m. For very long patterns, use a
number-theoretic transform for exact integer arithmetic.

### Worked example

```text
== 10. rabin-karp: collision probability; FFT matching ==
  q=                 101: true matches 1, spurious hash hits  1994  (expected (n-m+1)/q = 1980.09)
  q=             1000003: true matches 1, spurious hash hits     0  (expected (n-m+1)/q = 0.20)
  q= 2305843009213693951: true matches 1, spurious hash hits     0  (expected (n-m+1)/q = 0.00)
  [ok] q=101 spurious hits within 5 sigma of Poisson mean
  [ok] Mersenne q: no spurious hits
  [ok] instrumented RK == course rabin_karp
  p=1009 'abracadabra' vs 'abracadabrx': colliding bases 0 <= m-1 = 10
  [ok] root-count bound for abracadabra/abracadabrx
  p=1009 'algorithm' vs 'logarithm': colliding bases 4 <= m-1 = 8
  [ok] root-count bound for algorithm/logarithm
  p=1009 'aaaaaaaa' vs 'baaaaaab': colliding bases 7 <= m-1 = 7
  [ok] root-count bound for aaaaaaaa/baaaaaab
  FFT exact match 'abra' in 'abracadabra': [0, 7]
  [ok] FFT matcher == course rabin_karp on the demo
  [ok] FFT matcher == course rabin_karp on 5000 random chars
  FFT wildcard 'a?a' in 'abracadabra': [3, 5]
  [ok] wildcard match positions
```

`abracadabra` vs `abracadabrx` has 0 colliding bases because the strings
differ only in the last character: the difference polynomial is a nonzero
constant.

### Exercises

1. Show that with `q = 101`, the text `"\x00" * n` and a suitably chosen
   pattern, every window is a spurious hit. Which input does an attacker
   need?
2. Double hashing with two independent random bases: what is the
   collision bound?
3. Multi-pattern Rabin-Karp with k patterns of equal length m: give the
   expected cost and the data structure.
4. Rewrite the FFT matcher as one complex correlation by encoding letters
   as roots of unity (`ω^{c}`) and taking the real part. Which score means a
   match?

<details><summary>Hints</summary>

1. Any non-zero pattern whose hash is ≡ 0 mod 101 collides with every
   all-zero window. Brute-force a few characters to find one.
2. `((m−1)/p)²` per pair, by independence.
3. A hash set of pattern hashes: O(n + k·m) expected, plus verification of
   real matches.
4. `Re Σ ω^{t−p}` reaches its maximum m exactly at a match. It is the
   phase-coherent sum, like a discrete Fourier mode at zero frequency.

</details>

### Test sketch

```text
test "course":    rabin_karp("abracadabra", "abra") == [0, 7]
property "oracle":  rabin_karp(T, P) == [i for i in range(n-m+1) if T[i:i+m] == P]
property "fft":     fft_match(T, P) == rabin_karp(T, P)
stat test "collision rate": spurious hits on 2e5 random chars within 5 sigma of (n-m+1)/q
edge cases: m > n (Rust's `0..=(n - m)` underflows: guard it), m == 0, m == n
```

---

## 11. Reservoir Sampling

### Theory

**Uniformity by induction.** Claim: after processing items `0..i`, each of
them is in the reservoir with probability `k/(i+1)`. Base `i = k−1`:
certainty. Step: item i enters with probability `k/(i+1)`. A current
resident is evicted only if item i enters *and* picks its slot,
probability `(k/(i+1))·(1/k) = 1/(i+1)`. So it survives with probability
`i/(i+1)`, and

```text
Pr[resident after step i] = k/i · i/(i+1) = k/(i+1).
```

The stronger statement, that every k-subset is equally likely, also holds.
Compute the probability of a specific final subset as a product of
accept/reject factors; it telescopes to `1 / C(n, k)`.

**The proof assumes a perfect `uniform(0, i]`.** The course uses
`lcg() % (i+1)`. A 64-bit LCG with a power-of-two modulus has terrible
*low* bits: bit t has period `2^{t+1}`, and bit 0 simply alternates. Using
`state % (i+1)` feeds those bits straight into the accept/reject
decisions, and consecutive decisions become correlated. The example
measures inclusion frequencies across 20,000 seeds for n = 20, k = 5. The
course generator fails a chi-square uniformity test at
χ² = 8009 (critical value 43.8 at 0.1%), and item 7 appears 1237 times
where 5000 are expected. The same generator using its high bits
(`state >> 33`) passes with χ² = 9.6, as does numpy's PCG64. The course
keeps the low-bit form so that its cross-language output stays as
published. **The algorithm is uniform; this RNG usage is not.**
Production generators (PCG, xoshiro) either output high bits or permute
them, and fast unbiased range reduction uses Lemire's multiply-shift
method rather than `%`.

Modulo bias is a separate, much smaller effect: `2⁶⁴ mod (i+1)` values are
over-represented by one part in `2⁶⁴/(i+1)`. It is negligible here.

**Algorithm L: skip, don't draw.** Item i is accepted with probability
`k/(i+1)`, so the expected number of replacements over a stream of n is
`k(H_n − H_k) ≈ k ln(n/k)`. Li's Algorithm L (1994) draws the gap to the
next acceptance directly from its (geometric-like) distribution, so it
does `O(k(1 + log(n/k)))` work instead of n random draws. That matters
when items are skippable, for example records in a file you can `seek`
past.

### Worked example

`Rng` is an abstract base with one method, `below(n)`. The reservoir
algorithm is written once:

```text
== 11. reservoir sampling: uniformity, RNG quality, Algorithm L ==
  [ok] Rng-interface reservoir == course reservoir_sample
  LcgLowBits   chi2 =   8009.29 (19 dof, 0.1% critical 43.82)  counts[5..9] = [3442, 6173, 1237, 5553, 3757]
  LcgHighBits  chi2 =      9.56 (19 dof, 0.1% critical 43.82)  counts[5..9] = [4988, 4947, 5007, 4961, 5174]
  Pcg64        chi2 =     18.99 (19 dof, 0.1% critical 43.82)  counts[5..9] = [5001, 5000, 5078, 4942, 5073]
  [ok] course RNG (low bits) is detectably NON-uniform
  [ok] high bits / PCG64 pass the uniformity test
  Algorithm L, n=10^6, k=100: 948 replacements, 2847 random draws
  expected replacements k(H_n - H_k) = 920.5; k ln(n/k) = 921.0
  [ok] Algorithm L: O(k log(n/k)) work, not O(n)
  Algorithm L inclusion chi2 over 20000 runs: 19.13
  [ok] Algorithm L is uniform
```

Algorithm L processes a million-item stream with 2847 random draws,
against a million for the course's version. The replacement count (948)
is within one standard deviation (`√920 ≈ 30`) of the expectation.

### Exercises

1. Prove the k-subset uniformity claim by computing `Pr[final = S]`.
2. Weighted reservoir (Efraimidis–Spirakis A-Res): keep the k items with
   the largest `u^{1/w}`, u uniform. Show that the inclusion probability of
   the first-selected item is `w_i / Σw`.
3. Distributed reservoir: merge two reservoirs drawn from streams of
   lengths n₁ and n₂ into a uniform sample of the union.
4. Change the course's four implementations to `(state >> 33) % (i+1)`.
   What breaks, and what must be updated?

<details><summary>Hints</summary>

1. Each item `i ≥ k` contributes `k/(i+1)` (accepted) or `(i+1−k)/(i+1)`
   (rejected), with the slot choices making up `1/k`'s. The product
   telescopes to `k!(n−k)!/n!`.
2. `Pr[u_i^{1/w_i} > u_j^{1/w_j}] = w_i/(w_i + w_j)`, a race of exponential
   clocks with rates w.
3. For each of the k output slots, draw from reservoir 1 with probability
   proportional to the remaining stream counts, without replacement
   (hypergeometric split).
4. Nothing algorithmic. The demo sample changes, so DOCUMENTATION.md's
   quoted output and every test vector must be regenerated together —
   which is exactly what `make verify` would catch.

</details>

### Test sketch

```text
test "reproducible": reservoir_sample(1000, 5, Lcg(42)) == [0, 510, 26, 567, 186]
stat test "uniform": chi2(inclusion counts over 20000 seeds, n=20, k=5) < 43.82   # for the RNG under test
property "size":     len(sample) == min(k, n); all elements distinct and < n
property "prefix":   for n <= k, sample == list(range(n))
```

---

## 12. HyperLogLog

### Theory

**Why leading zeros count.** Hash each item to a uniform 64-bit word. Use
the low `p` bits to choose one of `m = 2^p` registers, and let ρ be
1 + the number of leading zeros of the remaining bits.
`Pr[ρ ≥ k] = 2^{−(k−1)}`, so after ν distinct items in a register,
`max ρ ≈ log₂ ν`. Duplicates hash identically, so the register state
depends only on the *set* of items. That is why HLL counts distinct items.

**The estimator.** A single register's `2^{M}` has infinite variance. One
lucky hash dominates. HLL combines the registers with a harmonic mean:

```text
E = α_m · m² / Σ_j 2^{−M_j}
α_m = 0.7213 / (1 + 1.079/m)   (m ≥ 128);   α_16 = 0.673, α_32 = 0.697, α_64 = 0.709
```

The harmonic mean is dominated by the *small* `2^{M_j}` values, which are
the well-behaved ones. Flajolet, Fusy, Gandouet and Meunier (2007)
analysed it via Poissonization and Mellin transforms. The asymptotic
relative standard error is

```text
σ/n  →  β_∞/√m,   β_∞ = √(3 ln 2 − 1) = 1.03896…
```

which is the "1.04/√m" of the course text. It is the familiar `1/√m` of
averaging m independent measurements, with a constant set by the
geometric distribution's shape. Sizing follows directly: for a target
error ε, `m = (1.04/ε)²`. 1% needs 10,816 registers. Each register holds a
value ≤ 64 (6 bits), so about 8 KB. Redis uses m = 16,384 six-bit registers
(12 KB, 0.81% standard error).

**Range corrections.** When many registers are still 0 (`n ≲ 2.5m`) the
estimator is biased upward. Then use **linear counting** instead:
`E = m ln(m/V)` with V the number of zero registers. This is the
coupon-collector / balls-in-bins estimator, since `E[V] = m(1 − 1/m)^n ≈
m e^{−n/m}`. HLL++ (Heule, Nunkesser and Hall, 2013) adds an empirical
bias-correction table and a sparse representation for small n. The
course's demo has `n = 1000 > 2.5·256 = 640`, so the raw estimator is
already in its valid range.

**Mergeability is exact.** `M_j(A ∪ B) = max(M_j(A), M_j(B))`, because the
max over a union is the max of the maxes. So sharded sketches merge
losslessly. The example checks register equality, not just estimate
equality. Intersections are *not* closed-form; inclusion–exclusion
amplifies the error, which is the usual failure mode in analytics
dashboards.

**Floating-point exactness.** The course claims its `Σ 2^{−r}` is exact in
IEEE-754 binary64. That holds whenever the exponents span fewer than 53
binary places and no carry exceeds the format. With registers ≤ 16 in the
demo it holds trivially, and the example checks it against exact rational
arithmetic. With pathological registers near 57 the claim would need
re-checking.

### Worked example

An idealized-hash simulation, numpy-vectorized, with 300 trials per m and
n = 20,000 distinct:

```text
== 12. hyperloglog: 1.04/sqrt(m), merge, linear counting ==
  ideal-hash simulation, n=20000 distinct, 300 trials per m:
       m     mean/n     rel. std 1.04/sqrtm
      16     0.9800       0.2589     0.2600
  [ok] m=16: measured error within 20% of 1.04/sqrt(m)
      64     1.0032       0.1312     0.1300
  [ok] m=64: measured error within 20% of 1.04/sqrt(m)
     256     0.9944       0.0636     0.0650
  [ok] m=256: measured error within 20% of 1.04/sqrt(m)
    1024     0.9992       0.0305     0.0325
  [ok] m=1024: measured error within 20% of 1.04/sqrt(m)
  merge: A~1496 B~1674 merged~2790 union-sketch~2790 (true union 2500)
  [ok] max-merge is EXACTLY the sketch of the union
  [ok] sum of 2^-r over the demo registers is exact in binary64
  course demo: estimate 974, relative error -2.60%, max register 16
  n=100: raw HLL 240  zero registers 173  linear counting 100.3
  [ok] linear counting wins at small n
```

The `1/√m` law holds across a 64× range of m. The course's 974 is 0.4σ
from the truth, a typical draw. The merge line shows that an *exact* merge
inherits the sketch's error: the union estimate is 2790 for a true 2500,
11.6% high, about 1.8σ at m = 256. The small-n line shows why production
HLLs switch estimators: raw HLL says 240 for 100 items, and linear
counting says 100.3. The course's own development note that raw FNV-1a
gave 775 was re-run here: without `fmix64` the same stream yields 775,
confirming that hash quality, not the estimator, caused that error.

### Exercises

1. Derive `Pr[M ≤ k]` for one register receiving ν items, and show
   `E[2^{−M}]` is finite while `E[2^{M}]` is not.
2. How many registers does a 0.5% standard error need, and how many bytes
   at 6 bits per register?
3. Estimate `|A ∩ B|` by inclusion–exclusion from three sketches and
   propagate the error. When is it useless?
4. Replace the course's FNV-1a + fmix64 with raw FNV-1a and plot the
   register histogram. Which statistical property fails?

<details><summary>Hints</summary>

1. `Pr[M ≤ k] = (1 − 2^{−k})^ν`. `E[2^M]` diverges like a geometric series
   with ratio 1.
2. `(1.04/0.005)² = 43,264` registers, about 32 KB.
3. The absolute error is about `1.04/√m · |A ∪ B|`. It swamps `|A ∩ B|`
   when the intersection is a small fraction of the union.
4. The high bits of FNV-1a for `user-1, user-2, …` are strongly correlated,
   so ρ is not geometric. Many registers sit at similar values.

</details>

### Test sketch

```text
test "course":  hll(10000 items, 1000 distinct).estimate() == 974          # golden value, cross-language
stat test:      over 300 ideal-hash trials, rel. std within 20% of 1.04/sqrt(m)
property "idempotent": adding an item twice leaves the registers unchanged
property "merge":      registers(A ∪ B) == elementwise max(registers(A), registers(B))
property "small n":    linear counting within 3 sigma for n << m
```

---

## The same algorithm in four languages

### Theory

`make verify` turns a *semantic* claim (same algorithm) into a *syntactic*
test (same bytes). It works because every source of non-determinism has
been designed out:

| Source | How the course pins it |
|---|---|
| Iteration order | fixed adjacency lists and arrays, no hash maps |
| Unstable sorts | interval ends are unique, so `qsort`/`std::sort` cannot reorder ties |
| Integer overflow | explicit 64-bit wrap (`wrapping_mul`, `& MASK64`) where intended |
| Float evaluation order | identical left-to-right sums; values are dyadic, so sums are exact |
| Randomness | one seeded LCG, identical arithmetic in all four languages |

Two things lie outside the test. The C comparator `a.end − b.end` overflows
for extreme ends, which is undefined behaviour in C and fine in Python.
Rust's `0..=(n − m)` panics if `m > n` where C simply skips the loop. A
cross-language diff only checks the inputs it is given. Edge cases need
their own tests.

### Worked example

The whole of `theory_examples.py` is a fifth implementation of the
*properties* of the twelve algorithms. It calls the Python versions
directly, and `make verify` transfers its conclusions to the other three
languages.

### Exercises

1. Make the interval demo depend on sort stability by adding a tie. Which
   of the four implementations changes output?

<details><summary>Hints</summary>

1. `qsort` and `std::sort` are unstable and Rust's `sort_by_key` is
   stable, as is Python's `list.sort`. The C/C++ outputs may diverge from
   Rust/Python, and *which* one wins is an implementation detail.

</details>

### Test sketch

```text
ci job "verify": make verify   # byte-identical stdout, four languages
ci job "theory": make theory   # property and statistical checks behind THEORY.md
```

---

## Further reading

- T. H. Cormen, C. E. Leiserson, R. L. Rivest, C. Stein, *Introduction to
  Algorithms*, 4th ed., 2022 — invariants, master theorem, union-find
  analysis, Fibonacci heaps.
- J. Kleinberg, É. Tardos, *Algorithm Design*, 2005 — greedy
  stays-ahead/exchange arguments, interval scheduling, weighted DP.
- D. E. Knuth, *The Art of Computer Programming*, Vol. 2 (Seminumerical
  Algorithms, 3rd ed., 1997) and Vol. 3 (Sorting and Searching, 2nd ed.,
  1998) — LCG bit periods, quicksort analysis, binary search.
- R. Sedgewick, P. Flajolet, *An Introduction to the Analysis of
  Algorithms*, 2nd ed., 2013 — the quicksort recurrence, generating
  functions.
- C. A. R. Hoare, "Quicksort", *The Computer Journal*, 1962.
- D. R. Musser, "Introspective Sorting and Selection Algorithms",
  *Software: Practice and Experience*, 1997.
- E. W. Dijkstra, "A Note on Two Problems in Connexion with Graphs",
  *Numerische Mathematik*, 1959.
- M. L. Fredman, R. E. Tarjan, "Fibonacci Heaps and Their Uses in Improved
  Network Optimization Algorithms", *JACM*, 1987.
- R. E. Tarjan, "Efficiency of a Good but Not Linear Set Union Algorithm",
  *JACM*, 1975; R. E. Tarjan, J. van Leeuwen, "Worst-Case Analysis of Set
  Union Algorithms", *JACM*, 1984.
- M. E. J. Newman, R. M. Ziff, "Efficient Monte Carlo Algorithm and
  High-Precision Results for Percolation", *Physical Review Letters*, 2000.
- A. B. Kahn, "Topological Sorting of Large Networks", *CACM*, 1962.
- J. Bentley, "Programming Pearls: Algorithm Design Techniques", *CACM*,
  1984 — Kadane's algorithm.
- E. S. Page, "Continuous Inspection Schemes", *Biometrika*, 1954 — CUSUM.
- R. M. Karp, M. O. Rabin, "Efficient Randomized Pattern-Matching
  Algorithms", *IBM J. Research and Development*, 1987.
- M. J. Fischer, M. S. Paterson, "String-Matching and Other Products",
  1974; P. Clifford, R. Clifford, "Simple Deterministic Wildcard
  Matching", *Information Processing Letters*, 2007.
- A. Backurs, P. Indyk, "Edit Distance Cannot Be Computed in Strongly
  Subquadratic Time (unless SETH is false)", STOC 2015.
- J. S. Vitter, "Random Sampling with a Reservoir", *ACM TOMS*, 1985;
  K.-H. Li, "Reservoir-Sampling Algorithms of Time Complexity
  O(n(1 + log(N/n)))", *ACM TOMS*, 1994.
- P. Flajolet, É. Fusy, O. Gandouet, F. Meunier, "HyperLogLog: the
  analysis of a near-optimal cardinality estimation algorithm", AofA 2007;
  S. Heule, M. Nunkesser, A. Hall, "HyperLogLog in Practice", EDBT 2013.
- L. K. Grover, "A Fast Quantum Mechanical Algorithm for Database Search",
  STOC 1996; C. H. Bennett, E. Bernstein, G. Brassard, U. Vazirani,
  "Strengths and Weaknesses of Quantum Computing", *SIAM J. Computing*,
  1997; P. Høyer, J. Neerbek, Y. Shi, "Quantum Complexities of Ordered
  Searching, Sorting, and Element Distinctness", *Algorithmica*, 2002.
- F. R. K. Chung, *Spectral Graph Theory*, 1997; B. Mohar, "Eigenvalues,
  Diameter, and Mean Distance in Graphs", *Graphs and Combinatorics*, 1991.
- M. E. O'Neill, "PCG: A Family of Simple Fast Space-Efficient
  Statistically Good Algorithms for Random Number Generation", 2014.
