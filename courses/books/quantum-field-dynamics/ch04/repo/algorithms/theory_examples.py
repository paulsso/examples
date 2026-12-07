#!/usr/bin/env python3
# ============================================================================
#  theory_examples.py — worked examples for THEORY.md (algorithms course)
# ============================================================================
#
#  Every number quoted in THEORY.md is printed by this file. Each example
#  asserts its own results through check(); the program exits nonzero if any
#  check fails, so `make theory` is a CI gate, not a demo.
#
#  The course's own implementations are imported from main.py and tested
#  directly — the theory is about THAT code, not a cleaned-up copy.
#
#  Reusable abstractions (abstract base classes) appear where several
#  concrete strategies genuinely share one interface:
#    PriorityQueue   — ArrayScanPQ, BinaryHeapPQ        (ch. 4, 5)
#    IntervalPolicy  — EarliestEnd, EarliestStart, ...  (ch. 6)
#    DisjointSet     — NaiveLink, CourseHalving, ...    (ch. 7)
#    Rng             — LcgLowBits, LcgHighBits, Pcg64   (ch. 11)
#
#  Dependencies: python3 + numpy (FFT, eigenvalues, vectorized HLL).
# ============================================================================

import abc
import heapq
import itertools
import math
import random
import sys
from fractions import Fraction

import numpy as np

import main as course  # the course's implementations (guarded by __main__)

FAILURES = []


def check(cond, label):
    """Record and print one assertion. Never raises: we want the full report."""
    if not cond:
        FAILURES.append(label)
    print("  [{}] {}".format("ok" if cond else "FAIL", label))


def section(title):
    print("\n== {} ==".format(title))


# ============================================================================
# 0 / 1. Loop invariants, binary search, Grover
# ============================================================================

def lower_bound_checked(a, x):
    """First index i with a[i] >= x. Asserts the loop invariant every pass:
         I(lo, hi):  all(a[:lo] < x)  and  all(a[hi:] >= x)
       Variant: hi - lo strictly decreases. Returns (index, iterations)."""
    lo, hi, it = 0, len(a), 0
    while lo < hi:
        assert all(v < x for v in a[:lo]) and all(v >= x for v in a[hi:])
        mid = lo + (hi - lo) // 2
        before = hi - lo
        if a[mid] < x:
            lo = mid + 1
        else:
            hi = mid
        assert hi - lo < before  # variant decreases -> termination
        it += 1
    return lo, it


def course_bs_iterations(a, target):
    """Same loop as course.binary_search_idx, counting probes."""
    lo, hi, it = 0, len(a), 0
    while lo < hi:
        it += 1
        mid = lo + (hi - lo) // 2
        if a[mid] == target:
            return it
        if a[mid] < target:
            lo = mid + 1
        else:
            hi = mid
    return it


def grover(n_qubits, marked, iterations):
    """State-vector simulation of Grover search over N = 2^n items.
       Oracle: phase flip on |marked>. Diffusion: 2|s><s| - I,
       which acts as psi -> 2*mean(psi) - psi."""
    N = 1 << n_qubits
    psi = np.full(N, 1.0 / math.sqrt(N))
    for _ in range(iterations):
        psi[marked] = -psi[marked]
        psi = 2.0 * psi.mean() - psi
    return float(psi[marked] ** 2)


def chapter_1():
    section("1. binary search: invariant, probe count, Grover")
    rnd = random.Random(1)
    for _ in range(200):
        a = sorted(rnd.randrange(50) for _ in range(rnd.randrange(0, 30)))
        x = rnd.randrange(-2, 52)
        i, _ = lower_bound_checked(a, x)
        check_ok = (i == len(a) or a[i] >= x) and (i == 0 or a[i - 1] < x)
        if not check_ok:
            break
    check(check_ok, "lower_bound invariant holds on 200 random arrays")

    worst_ok = True
    for n in range(1, 2049):
        a = list(range(0, 2 * n, 2))
        worst = max(course_bs_iterations(a, t) for t in range(-1, 2 * n + 1))
        worst_ok &= worst == n.bit_length()
    check(worst_ok, "course binary search: worst probes = bit_length(n), n=1..2048")
    print("  probes for n=1,000,000: {}".format((1000000).bit_length()))

    n = 10
    N = 1 << n
    theta = math.asin(1 / math.sqrt(N))
    r = int(math.floor(math.pi / (4 * theta)))
    p = grover(n, marked=123, iterations=r)
    p_formula = math.sin((2 * r + 1) * theta) ** 2
    p_over = grover(n, marked=123, iterations=2 * r)
    print("  N={}  theta={:.6f}  optimal iterations r={}".format(N, theta, r))
    print("  P(success) after r: simulated {:.6f}  formula {:.6f}".format(p, p_formula))
    print("  P(success) after 2r (over-rotated): {:.6f}".format(p_over))
    check(abs(p - p_formula) < 1e-9 and p > 0.99, "Grover matches sin^2((2r+1)theta)")
    check(p_over < 0.01, "Grover over-rotation destroys the answer")

    # The Grover iterate restricted to span{|w>, |w_perp>} is a rotation by
    # 2*theta: eigenvalues exp(+-2i*theta). Build it and diagonalize.
    s = np.array([math.sin(theta), math.cos(theta)])         # |s> in that basis
    oracle = np.diag([-1.0, 1.0])
    diffusion = 2.0 * np.outer(s, s) - np.eye(2)
    G = diffusion @ oracle
    phases = sorted(np.angle(np.linalg.eigvals(G)))
    print("  eigenphases of G: {:+.6f}, {:+.6f}  (2*theta = {:.6f})".format(
        phases[0], phases[1], 2 * theta))
    check(abs(phases[1] - 2 * theta) < 1e-12, "Grover iterate eigenphase = 2*theta")
    print("  queries: classical unsorted ~N/2={}, Grover {}, binary search (sorted) {}".format(
        N // 2, r, N.bit_length()))


# ============================================================================
# 2. Quicksort: master theorem, 2n ln n, introsort
# ============================================================================

class Counter:
    def __init__(self):
        self.cmp = 0
        self.max_depth = 0


def lomuto_quicksort_counted(a, ctr):
    """The course's Lomuto quicksort, made iterative (Python's recursion
       limit) and instrumented. Comparisons: exactly (hi - lo) per call."""
    stack = [(0, len(a) - 1, 1)]
    while stack:
        lo, hi, depth = stack.pop()
        if lo >= hi:
            continue
        ctr.max_depth = max(ctr.max_depth, depth)
        pivot = a[hi]
        i = lo
        for j in range(lo, hi):
            ctr.cmp += 1
            if a[j] < pivot:
                a[i], a[j] = a[j], a[i]
                i += 1
        a[i], a[hi] = a[hi], a[i]
        stack.append((lo, i - 1, depth + 1))
        stack.append((i + 1, hi, depth + 1))


def heapsort_range(a, lo, hi, ctr):
    """In-place heapsort of a[lo..hi] (inclusive) — introsort's fallback."""
    n = hi - lo + 1

    def sift(start, end):
        root = start
        while 2 * root + 1 <= end:
            child = 2 * root + 1
            if child + 1 <= end:
                ctr.cmp += 1
                if a[lo + child] < a[lo + child + 1]:
                    child += 1
            ctr.cmp += 1
            if a[lo + root] < a[lo + child]:
                a[lo + root], a[lo + child] = a[lo + child], a[lo + root]
                root = child
            else:
                return

    for start in range((n - 2) // 2, -1, -1):
        sift(start, n - 1)
    for end in range(n - 1, 0, -1):
        a[lo], a[lo + end] = a[lo + end], a[lo]
        sift(0, end - 1)


def insertion_range(a, lo, hi, ctr):
    for i in range(lo + 1, hi + 1):
        x = a[i]
        j = i - 1
        while j >= lo:
            ctr.cmp += 1
            if a[j] > x:
                a[j + 1] = a[j]
                j -= 1
            else:
                break
        a[j + 1] = x


def introsort_counted(a, ctr, small=16):
    """Musser's introsort over the SAME Lomuto partition: quicksort until the
       depth budget 2*floor(log2 n) is spent, then heapsort the subrange;
       insertion sort below `small` elements."""
    if len(a) < 2:
        return
    limit = 2 * int(math.log2(len(a)))
    stack = [(0, len(a) - 1, limit, 1)]
    while stack:
        lo, hi, budget, depth = stack.pop()
        if hi - lo + 1 <= small:
            insertion_range(a, lo, hi, ctr)
            continue
        ctr.max_depth = max(ctr.max_depth, depth)
        if budget == 0:
            heapsort_range(a, lo, hi, ctr)
            continue
        pivot = a[hi]
        i = lo
        for j in range(lo, hi):
            ctr.cmp += 1
            if a[j] < pivot:
                a[i], a[j] = a[j], a[i]
                i += 1
        a[i], a[hi] = a[hi], a[i]
        stack.append((lo, i - 1, budget - 1, depth + 1))
        stack.append((i + 1, hi, budget - 1, depth + 1))


def expected_quicksort_cmp(n):
    """Exact E[C_n] for Lomuto on a uniform random permutation:
       C_n = (n-1) + (2/n) sum_{k<n} C_k  =>  C_n = 2(n+1)H_n - 4n."""
    H = sum(Fraction(1, k) for k in range(1, n + 1))
    return 2 * (n + 1) * H - 4 * n


def chapter_2():
    section("2. quicksort: master theorem, 2n ln n, introsort")
    # Master theorem, checked on exact recurrences at n = 2^k.
    T = {1: 1}
    U = {1: 1}
    for k in range(1, 21):
        n = 1 << k
        T[n] = 2 * T[n // 2] + n          # case 2: Theta(n log n)
        U[n] = 3 * U[n // 2] + n          # case 1: Theta(n^log2 3)
    n = 1 << 20
    print("  T(n)=2T(n/2)+n at n=2^20: T/(n log2 n) = {:.4f}".format(T[n] / (n * 20)))
    print("  U(n)=3U(n/2)+n at n=2^20: U/n^1.585 = {:.4f}".format(U[n] / n ** math.log2(3)))
    check(T[n] == n * 20 + n, "2T(n/2)+n solves exactly to n log2 n + n")
    check(abs(U[n] / n ** math.log2(3) - 3.0) < 1e-3, "3T(n/2)+n -> 3 n^log2(3) - 2n")

    # Course quicksort still sorts (sanity) — and its comparison count.
    for n in (10, 100, 1000):
        ex = expected_quicksort_cmp(n)
        print("  n={:5d}: exact E[C]={:10.2f}  2n ln n={:10.2f}  ratio={:.3f}".format(
            n, float(ex), 2 * n * math.log(n), float(ex) / (2 * n * math.log(n))))

    rnd = random.Random(2)
    n, trials = 1000, 200
    total, depths = 0, []
    for _ in range(trials):
        a = list(range(n))
        rnd.shuffle(a)
        b = a[:]
        course.quicksort(b, 0, n - 1)  # the course's own function
        assert b == sorted(a)
        ctr = Counter()
        lomuto_quicksort_counted(a, ctr)
        total += ctr.cmp
        depths.append(ctr.max_depth)
    mean = total / trials
    ex = float(expected_quicksort_cmp(n))
    print("  simulated mean comparisons over {} shuffles: {:.1f} (exact {:.1f})".format(
        trials, mean, ex))
    print("  mean recursion depth: {:.1f}  (4.311 ln n = {:.1f})".format(
        sum(depths) / trials, 4.311 * math.log(n)))
    check(abs(mean - ex) / ex < 0.02, "simulation within 2% of 2(n+1)H_n - 4n")

    worst = Counter()
    a = list(range(n))
    lomuto_quicksort_counted(a, worst)
    print("  sorted input, Lomuto: {} comparisons, depth {}".format(worst.cmp, worst.max_depth))
    check(worst.cmp == n * (n - 1) // 2, "sorted input costs exactly n(n-1)/2")

    for label, data in (("sorted", list(range(n))), ("random", None)):
        if data is None:
            data = list(range(n))
            random.Random(3).shuffle(data)
        ctr = Counter()
        introsort_counted(data, ctr)
        print("  introsort on {:6s} input: {} comparisons, depth {} (budget {})".format(
            label, ctr.cmp, ctr.max_depth, 2 * int(math.log2(n))))
        check(data == list(range(n)), "introsort sorts {} input".format(label))
        bound = 2 * int(math.log2(n)) * n + 2 * n * math.log2(n)
        check(ctr.cmp < bound, "introsort {}: below budget*n + 2 n log2 n = {:.0f}".format(label, bound))


# ============================================================================
# 3. BFS and spectral graph theory
# ============================================================================

BFS_ADJ = [[1, 2], [0, 3], [0, 3, 6], [1, 2, 4], [3, 5], [4], [2]]


def laplacian(adj):
    n = len(adj)
    A = np.zeros((n, n))
    for u, nbrs in enumerate(adj):
        for v in nbrs:
            A[u, v] = 1.0
    return A, np.diag(A.sum(axis=1)) - A


def bfs_with_queue_trace(adj, s):
    """BFS that records dist[] of the queue contents at each pop to verify
       the invariant: queue distances are nondecreasing and span <= 1."""
    dist = [-1] * len(adj)
    dist[s] = 0
    q = [s]
    head = 0
    ok = True
    while head < len(q):
        live = [dist[x] for x in q[head:]]
        ok &= all(x <= y for x, y in zip(live, live[1:])) and live[-1] - live[0] <= 1
        u = q[head]
        head += 1
        for v in adj[u]:
            if dist[v] == -1:
                dist[v] = dist[u] + 1
                q.append(v)
    return dist, ok


def chapter_3():
    section("3. BFS: queue invariant, matrix powers, Laplacian spectrum")
    dist, ok = bfs_with_queue_trace(BFS_ADJ, 0)
    check(dist == course.bfs_hops(BFS_ADJ, 0), "traced BFS == course bfs_hops")
    check(ok, "queue holds <= 2 consecutive distance values, nondecreasing")

    A, L = laplacian(BFS_ADJ)
    n = len(BFS_ADJ)
    # dist(0, v) = min k with ((I + A)^k)[0, v] > 0
    M = np.eye(n)
    hops = [-1] * n
    for k in range(n):
        for v in range(n):
            if hops[v] == -1 and M[0, v] > 0:
                hops[v] = k
        M = M @ (np.eye(n) + A)
    print("  hops via (I+A)^k: {}".format(hops))
    check(hops == dist, "matrix-power reachability reproduces BFS layers")

    lam = np.linalg.eigvalsh(L)
    print("  Laplacian eigenvalues: [{}]".format(", ".join("{:.4f}".format(x) for x in lam)))
    zeros = int(np.sum(np.abs(lam) < 1e-9))
    check(zeros == 1, "one zero eigenvalue <=> connected")
    lam2 = lam[1]
    diam = max(max(course.bfs_hops(BFS_ADJ, s)) for s in range(n))
    print("  algebraic connectivity lambda2 = {:.4f}; diameter = {}; Mohar bound 4/(n*lambda2) = {:.3f}".format(
        lam2, diam, 4 / (n * lam2)))
    check(diam >= 4 / (n * lam2), "diameter >= 4/(n lambda2)")
    distinct_A = len(np.unique(np.round(np.linalg.eigvalsh(A), 9)))
    print("  distinct adjacency eigenvalues: {} -> diameter <= {}".format(distinct_A, distinct_A - 1))
    check(diam <= distinct_A - 1, "diameter <= (#distinct eigenvalues of A) - 1")

    split = BFS_ADJ + [[8], [7]]       # add a disconnected edge 7-8
    _, L2 = laplacian(split)
    zeros2 = int(np.sum(np.abs(np.linalg.eigvalsh(L2)) < 1e-9))
    check(zeros2 == 2, "two components -> two zero eigenvalues")

    # Heat equation du/dt = -L u: total heat is conserved (1^T L = 0) and
    # flows to the uniform state at rate lambda2.
    w, V = np.linalg.eigh(L)
    u0 = np.zeros(n)
    u0[5] = 1.0                                   # all heat on the leaf
    for t in (0.5, 2.0, 10.0):
        ut = V @ (np.exp(-w * t) * (V.T @ u0))
        print("  t={:4.1f}: total heat {:.12f}, max deviation from 1/n {:.6f}".format(
            t, ut.sum(), np.max(np.abs(ut - 1 / n))))
    check(abs(ut.sum() - 1.0) < 1e-12, "heat flow on a graph conserves the total")


# ============================================================================
# 4. Dijkstra over an abstract priority queue
# ============================================================================

class PriorityQueue(abc.ABC):
    """The interface Dijkstra needs. Implementations count 'work units'
       (elements inspected or sift steps) so the cost models can be compared."""

    def __init__(self):
        self.work = 0

    @abc.abstractmethod
    def push_or_decrease(self, item, key): ...

    @abc.abstractmethod
    def pop_min(self):
        """Return (item, key) with the smallest key, or None when empty."""


class ArrayScanPQ(PriorityQueue):
    """The course's O(V^2) structure: decrease-key O(1), extract-min O(V)."""

    def __init__(self):
        super().__init__()
        self.key = {}

    def push_or_decrease(self, item, key):
        self.work += 1
        self.key[item] = key

    def pop_min(self):
        if not self.key:
            return None
        self.work += len(self.key)
        item = min(self.key, key=lambda x: (self.key[x], x))
        return item, self.key.pop(item)


class BinaryHeapPQ(PriorityQueue):
    """Binary heap with lazy deletion (what heapq-based production code
       does): push O(log n), stale entries skipped at pop."""

    def __init__(self):
        super().__init__()
        self.heap = []
        self.best = {}

    def push_or_decrease(self, item, key):
        self.best[item] = key
        heapq.heappush(self.heap, (key, item))
        self.work += max(1, int(math.log2(len(self.heap))))

    def pop_min(self):
        while self.heap:
            self.work += max(1, int(math.log2(len(self.heap))))
            key, item = heapq.heappop(self.heap)
            if self.best.get(item) == key:
                del self.best[item]
                return item, key
        return None


def dijkstra_generic(adj, src, pq):
    """adj[u] = list of (v, w), w >= 0. Returns dist list (inf = math.inf)."""
    dist = [math.inf] * len(adj)
    done = [False] * len(adj)
    dist[src] = 0
    pq.push_or_decrease(src, 0)
    while True:
        top = pq.pop_min()
        if top is None:
            break
        u, d = top
        if done[u]:
            continue
        done[u] = True
        for v, w in adj[u]:
            if not done[v] and d + w < dist[v]:
                dist[v] = d + w
                pq.push_or_decrease(v, dist[v])
    return dist


def bellman_ford(n, edges, src):
    dist = [math.inf] * n
    dist[src] = 0
    for _ in range(n - 1):
        for u, v, w in edges:
            if dist[u] + w < dist[v]:
                dist[v] = dist[u] + w
    return dist


def random_graph(n, m, rnd, wmax=100):
    adj = [[] for _ in range(n)]
    edges = []
    for _ in range(m):
        u, v = rnd.randrange(n), rnd.randrange(n)
        if u != v:
            w = rnd.randrange(1, wmax)
            adj[u].append((v, w))
            edges.append((u, v, w))
    return adj, edges


DIJ_W = [
    [0, 7, 9, 0, 0, 14],
    [7, 0, 10, 15, 0, 0],
    [9, 10, 0, 11, 0, 2],
    [0, 15, 11, 0, 6, 0],
    [0, 0, 0, 6, 0, 9],
    [14, 0, 2, 0, 9, 0],
]


def chapter_4():
    section("4. dijkstra: PQ interface, heap vs array scan, negative edges")
    adj = [[(v, w) for v, w in enumerate(row) if w > 0] for row in DIJ_W]
    ref = course.dijkstra(DIJ_W, 0)
    for cls in (ArrayScanPQ, BinaryHeapPQ):
        got = dijkstra_generic(adj, 0, cls())
        check(got == ref, "{} reproduces course result {}".format(cls.__name__, ref))

    rnd = random.Random(4)
    n, m = 2000, 10000
    gadj, edges = random_graph(n, m, rnd)
    bf = bellman_ford(n, edges, 0)
    results = {}
    for cls in (ArrayScanPQ, BinaryHeapPQ):
        pq = cls()
        results[cls.__name__] = (dijkstra_generic(gadj, 0, pq), pq.work)
    same = all(r[0] == bf for r in results.values())
    check(same, "both PQs agree with Bellman-Ford on V=2000, E~10000")
    for name, (_, work) in results.items():
        print("  {:13s} work units: {:>10,d}".format(name, work))
    check(results["BinaryHeapPQ"][1] * 10 < results["ArrayScanPQ"][1],
          "heap does >10x less work on a sparse graph")

    print("  cost model (comparisons, constants dropped):")
    print("  {:>6s} {:>9s} {:>12s} {:>14s} {:>14s}".format(
        "V", "E", "array V^2", "binary (V+E)lgV", "Fibonacci E+VlgV"))
    for V, E in ((10000, 50000), (10000, 10000 * 9999 // 2)):
        lg = math.log2(V)
        print("  {:>6d} {:>9d} {:>12.3g} {:>14.3g} {:>14.3g}".format(
            V, E, V * V, (V + E) * lg, E + V * lg))

    # Failure mode: one negative edge breaks the 'settled is final' proof.
    nadj = [[(1, 2), (2, 5)], [], [(1, -4)]]
    nedges = [(0, 1, 2), (0, 2, 5), (2, 1, -4)]
    d_dij = dijkstra_generic(nadj, 0, BinaryHeapPQ())
    d_bf = bellman_ford(3, nedges, 0)
    print("  negative edge: dijkstra {}  bellman-ford {}".format(d_dij, d_bf))
    check(d_dij != d_bf and d_bf[1] == 1, "dijkstra is wrong with a negative edge")


# ============================================================================
# 5. Edit distance: DP = shortest path in a grid DAG
# ============================================================================

def edit_graph(a, b):
    """Node (i, j) -> index i*(n+1)+j. Edges: delete, insert (cost 1),
       match/substitute (cost 0/1). Edit distance = shortest path (0,0)->(m,n)."""
    m, n = len(a), len(b)
    idx = lambda i, j: i * (n + 1) + j
    adj = [[] for _ in range((m + 1) * (n + 1))]
    for i in range(m + 1):
        for j in range(n + 1):
            if i < m:
                adj[idx(i, j)].append((idx(i + 1, j), 1))
            if j < n:
                adj[idx(i, j)].append((idx(i, j + 1), 1))
            if i < m and j < n:
                adj[idx(i, j)].append((idx(i + 1, j + 1), 0 if a[i] == b[j] else 1))
    return adj, idx(m, n)


def edit_alignment(a, b):
    m, n = len(a), len(b)
    dp = [[0] * (n + 1) for _ in range(m + 1)]
    for i in range(m + 1):
        dp[i][0] = i
    for j in range(n + 1):
        dp[0][j] = j
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            c = 0 if a[i - 1] == b[j - 1] else 1
            dp[i][j] = min(dp[i - 1][j] + 1, dp[i][j - 1] + 1, dp[i - 1][j - 1] + c)
    ops, i, j = [], m, n
    while i or j:
        if i and j and dp[i][j] == dp[i - 1][j - 1] + (a[i - 1] != b[j - 1]):
            ops.append("=" if a[i - 1] == b[j - 1] else "S")
            i, j = i - 1, j - 1
        elif i and dp[i][j] == dp[i - 1][j] + 1:
            ops.append("D")
            i -= 1
        else:
            ops.append("I")
            j -= 1
    return dp[m][n], "".join(reversed(ops))


def edit_two_row(a, b):
    prev = list(range(len(b) + 1))
    for i in range(1, len(a) + 1):
        cur = [i] + [0] * len(b)
        for j in range(1, len(b) + 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1,
                         prev[j - 1] + (a[i - 1] != b[j - 1]))
        prev = cur
    return prev[-1]


def edit_banded(a, b, k):
    """Ukkonen: only cells with |i-j| <= k can hold values <= k.
       Returns the distance if <= k, else None. O(k * min(m, n))."""
    m, n = len(a), len(b)
    if abs(m - n) > k:
        return None
    INF = k + 1
    prev = {j: j for j in range(0, min(n, k) + 1)}
    for i in range(1, m + 1):
        cur = {}
        for j in range(max(0, i - k), min(n, i + k) + 1):
            if j == 0:
                cur[j] = i
                continue
            cur[j] = min(prev.get(j, INF) + 1, cur.get(j - 1, INF) + 1,
                         prev.get(j - 1, INF) + (a[i - 1] != b[j - 1]))
        prev = cur
    d = prev.get(n, INF)
    return d if d <= k else None


def chapter_5():
    section("5. edit distance: grid-DAG shortest path, alignment, band")
    for a, b in (("kitten", "sitting"), ("sunday", "saturday")):
        adj, target = edit_graph(a, b)
        via_dijkstra = dijkstra_generic(adj, 0, BinaryHeapPQ())[target]
        d, ops = edit_alignment(a, b)
        print("  {} -> {}: DP {}  Dijkstra-on-grid {}  script {}".format(
            a, b, course.edit_distance(a, b), via_dijkstra, ops))
        check(d == via_dijkstra == course.edit_distance(a, b) == edit_two_row(a, b),
              "DP == shortest path == two-row for {}/{}".format(a, b))

    rnd = random.Random(5)
    words = ["".join(rnd.choice("acgt") for _ in range(rnd.randrange(0, 12)))
             for _ in range(40)]
    tri = all(course.edit_distance(x, z) <= course.edit_distance(x, y) + course.edit_distance(y, z)
              for x, y, z in itertools.product(words[:15], repeat=3))
    check(tri, "triangle inequality on 15^3 random DNA triples (it is a metric)")
    band_ok = True
    for x, y in itertools.product(words, repeat=2):
        d = course.edit_distance(x, y)
        for k in range(0, 13):
            got = edit_banded(x, y, k)
            band_ok &= (got == d) if d <= k else (got is None)
    check(band_ok, "Ukkonen band agrees with full DP on 1600 pairs x 13 bands")


# ============================================================================
# 6. Interval scheduling: greedy policies behind one interface
# ============================================================================

class IntervalPolicy(abc.ABC):
    """A greedy policy = an order in which to consider intervals.
       The selection loop is shared; only the key differs."""
    name = "?"

    @abc.abstractmethod
    def order(self, intervals): ...

    def select(self, intervals):
        picked, busy = [], -math.inf
        for s, e in self.order(intervals):
            if s >= busy and all(s >= pe or e <= ps for ps, pe in picked):
                picked.append((s, e))
                busy = max(busy, e)
        return picked


class EarliestEnd(IntervalPolicy):
    name = "earliest end"

    def order(self, iv):
        return sorted(iv, key=lambda x: x[1])


class EarliestStart(IntervalPolicy):
    name = "earliest start"

    def order(self, iv):
        return sorted(iv, key=lambda x: x[0])


class Shortest(IntervalPolicy):
    name = "shortest first"

    def order(self, iv):
        return sorted(iv, key=lambda x: (x[1] - x[0], x[1]))

    def select(self, intervals):  # busy-pointer trick invalid: check overlap only
        picked = []
        for s, e in self.order(intervals):
            if all(s >= pe or e <= ps for ps, pe in picked):
                picked.append((s, e))
        return picked


class FewestConflicts(Shortest):
    name = "fewest conflicts"

    def order(self, iv):
        def conflicts(x):
            return sum(1 for y in iv if y is not x and x[0] < y[1] and y[0] < x[1])
        return sorted(iv, key=lambda x: (conflicts(x), x[1]))


def brute_force_max(iv):
    for r in range(len(iv), 0, -1):
        for combo in itertools.combinations(iv, r):
            srt = sorted(combo)
            if all(srt[i][1] <= srt[i + 1][0] for i in range(len(srt) - 1)):
                return r
    return 0


def weighted_interval_dp(iv):
    """iv = [(s, e, w)]. OPT(j) = max(OPT(j-1), w_j + OPT(p(j)))."""
    iv = sorted(iv, key=lambda x: x[1])
    ends = [e for _, e, _ in iv]
    import bisect
    opt = [0] * (len(iv) + 1)
    for j, (s, e, w) in enumerate(iv, 1):
        p = bisect.bisect_right(ends, s, 0, j - 1)
        opt[j] = max(opt[j - 1], w + opt[p])
    return opt[-1]


def chapter_6():
    section("6. interval scheduling: exchange argument, policies, weights")
    meetings = [(0, 6), (1, 4), (3, 5), (3, 8), (4, 7), (5, 9), (6, 10), (8, 11)]
    picked = EarliestEnd().select(meetings)
    print("  course instance, earliest end: {}".format(picked))
    check(picked == [(1, 4), (4, 7), (8, 11)] and brute_force_max(meetings) == 3,
          "course instance: greedy 3 == brute-force optimum 3")

    policies = [EarliestEnd(), EarliestStart(), Shortest(), FewestConflicts()]
    rnd = random.Random(6)
    wins = {p.name: 0 for p in policies}
    trials = 300
    first_bad = {}
    for _ in range(trials):
        iv = []
        for _ in range(9):
            s = rnd.randrange(0, 20)
            iv.append((s, s + rnd.randrange(1, 8)))
        best = brute_force_max(iv)
        for p in policies:
            if len(p.select(iv)) == best:
                wins[p.name] += 1
            elif p.name not in first_bad:
                first_bad[p.name] = (iv, len(p.select(iv)), best)
    for p in policies:
        print("  {:17s} optimal in {:3d}/{} random instances".format(
            p.name, wins[p.name], trials))
    check(wins["earliest end"] == trials, "earliest-end greedy is optimal every time")
    check(wins["earliest start"] < trials and wins["shortest first"] < trials,
          "start-time and shortest-first greedy both fail somewhere")

    # Random tests are weak: fewest-conflicts passed all 300 above, yet a
    # constructed instance (Kleinberg & Tardos's counterexample shape) breaks it.
    trap = [(0, 3), (4, 7), (8, 11), (12, 15), (2, 5), (1, 5), (2, 6),
            (10, 13), (9, 13), (10, 14), (6, 9)]
    fc = len(FewestConflicts().select(trap))
    print("  constructed trap: fewest-conflicts {} vs optimum {}".format(fc, brute_force_max(trap)))
    check(fc == 3 and brute_force_max(trap) == 4, "fewest-conflicts fails on the trap")

    weighted = [(0, 10, 10), (0, 3, 3), (3, 6, 3), (6, 9, 3)]
    by_end = EarliestEnd().select([(s, e) for s, e, _ in weighted])
    greedy_value = sum(w for s, e, w in weighted if (s, e) in by_end)
    print("  weighted: earliest-end value {}, DP optimum {}".format(
        greedy_value, weighted_interval_dp(weighted)))
    check(weighted_interval_dp(weighted) == 10 and greedy_value == 9,
          "weights break the greedy; DP recovers the optimum")


# ============================================================================
# 7. Union-find behind one interface; Ackermann; percolation
# ============================================================================

class DisjointSet(abc.ABC):
    """Counts pointer traversals (`steps`) so strategies can be compared."""

    def __init__(self, n):
        self.parent = list(range(n))
        self.steps = 0

    @abc.abstractmethod
    def find(self, x): ...

    def link(self, ra, rb):
        self.parent[ra] = rb          # course rule: first root under second

    def unite(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.link(ra, rb)

    def connected(self, a, b):
        return self.find(a) == self.find(b)


class NaiveLink(DisjointSet):
    def find(self, x):
        while self.parent[x] != x:
            self.steps += 1
            x = self.parent[x]
        return x


class CourseHalving(DisjointSet):
    """Exactly main.py's UnionFind: path halving, no rank."""

    def find(self, x):
        p = self.parent
        while p[x] != x:
            self.steps += 1
            p[x] = p[p[x]]
            x = p[x]
        return x


class RankHalving(CourseHalving):
    def __init__(self, n):
        super().__init__(n)
        self.rank = [0] * n

    def link(self, ra, rb):
        if self.rank[ra] > self.rank[rb]:
            ra, rb = rb, ra
        self.parent[ra] = rb
        if self.rank[ra] == self.rank[rb]:
            self.rank[rb] += 1


def ackermann_A(k, j):
    """CLRS's A_k(j): A_0(j)=j+1, A_k(j) = A_{k-1} iterated j+1 times on j."""
    if k == 0:
        return j + 1
    x = j
    for _ in range(j + 1):
        x = ackermann_A(k - 1, x)
    return x


def percolation_threshold(Lside, rnd, cls=RankHalving):
    """Newman-Ziff: open sites in random order; return the fraction open
       when a top-bottom spanning cluster first appears."""
    n = Lside * Lside
    TOP, BOT = n, n + 1
    ds = cls(n + 2)
    open_ = [False] * n
    order = list(range(n))
    rnd.shuffle(order)
    for count, site in enumerate(order, 1):
        open_[site] = True
        r, c = divmod(site, Lside)
        if r == 0:
            ds.unite(site, TOP)
        if r == Lside - 1:
            ds.unite(site, BOT)
        for dr, dc in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            rr, cc = r + dr, c + dc
            if 0 <= rr < Lside and 0 <= cc < Lside and open_[rr * Lside + cc]:
                ds.unite(site, rr * Lside + cc)
        if ds.connected(TOP, BOT):
            return count / n, ds.steps
    return 1.0, ds.steps


def chapter_7():
    section("7. union-find: rank, halving, inverse Ackermann, percolation")
    for cls in (NaiveLink, CourseHalving, RankHalving):
        uf = cls(8)
        uf.unite(0, 1); uf.unite(1, 2); uf.unite(3, 4)
        a, b = uf.connected(0, 2), uf.connected(0, 3)
        uf.unite(2, 3)
        check((a, b, uf.connected(0, 4)) == (True, False, True),
              "{} reproduces the course demo answers".format(cls.__name__))

    print("  A_k(1): " + ", ".join("A_{}(1)={}".format(k, ackermann_A(k, 1)) for k in range(4)))
    print("  A_4(1) = A_3^(2)(1) = A_3(2047) > 2^(2^2048) — alpha(n) <= 4 for any real n")
    check([ackermann_A(k, 1) for k in range(4)] == [2, 3, 7, 2047], "A_k(1) table")

    # Adversary: course linking rule on a chain, then m finds on random nodes.
    n, m = 4096, 20000
    rnd = random.Random(7)
    queries = [rnd.randrange(n) for _ in range(m)]
    for cls in (NaiveLink, CourseHalving, RankHalving):
        uf = cls(n)
        for i in range(n - 1):
            uf.unite(i, i + 1)
        build = uf.steps
        for q in queries:
            uf.find(q)
        print("  {:13s} chain build {:>9,d} steps; {} finds {:>10,d} steps ({:.2f}/find)".format(
            cls.__name__, build, m, uf.steps - build, (uf.steps - build) / m))

    rnd = random.Random(8)
    for Lside in (16, 32, 64):
        ps = [percolation_threshold(Lside, rnd)[0] for _ in range(40)]
        mean = sum(ps) / len(ps)
        sd = (sum((p - mean) ** 2 for p in ps) / (len(ps) - 1)) ** 0.5
        print("  percolation L={:2d}: p_span = {:.4f} +- {:.4f} (40 runs; p_c = 0.5927 as L->inf)".format(
            Lside, mean, sd))
    check(abs(mean - 0.5927) < 0.03, "Newman-Ziff estimate near the square-lattice p_c")


# ============================================================================
# 8. Kahn and DAG algebra
# ============================================================================

TOPO_ADJ = [[], [], [3], [1], [0, 1], [2, 0]]


def adjacency_matrix(adj):
    n = len(adj)
    A = np.zeros((n, n), dtype=np.int64)
    for u, nbrs in enumerate(adj):
        for v in nbrs:
            A[u, v] = 1
    return A


def kahn_with_leftover(adj):
    order = course.topo_sort(adj)
    return order, sorted(set(range(len(adj))) - set(order))


def longest_path_levels(adj, order):
    level = [0] * len(adj)
    for u in order:
        for v in adj[u]:
            level[v] = max(level[v], level[u] + 1)
    return level


def chapter_8():
    section("8. topological sort: nilpotency, cycle detection, levels")
    order = course.topo_sort(TOPO_ADJ)
    pos = {u: i for i, u in enumerate(order)}
    check(all(pos[u] < pos[v] for u in range(6) for v in TOPO_ADJ[u]),
          "course order {} respects every edge".format(order))
    A = adjacency_matrix(TOPO_ADJ)
    P = np.array(order)
    Aperm = A[np.ix_(P, P)]
    check(np.all(np.tril(Aperm) == 0), "permuted by the order, A is strictly upper triangular")
    powers = [int(np.linalg.matrix_power(A, k).sum()) for k in range(1, 7)]
    print("  number of k-step walks, k=1..6: {}".format(powers))
    check(powers[-1] == 0, "A^n = 0: a DAG's adjacency matrix is nilpotent")
    lam = np.linalg.eigvals(A.astype(float))
    check(np.allclose(lam, 0), "all eigenvalues zero")

    count = sum(1 for perm in itertools.permutations(range(6))
                if all({u: i for i, u in enumerate(perm)}[u] < {u: i for i, u in enumerate(perm)}[v]
                       for u in range(6) for v in TOPO_ADJ[u]))
    print("  valid topological orders of the course DAG: {} (of 720 permutations)".format(count))
    check(count == 13, "13 linear extensions")

    level = longest_path_levels(TOPO_ADJ, order)
    waves = {}
    for u, l in enumerate(level):
        waves.setdefault(l, []).append(u)
    print("  parallel build waves (longest-path levels): {}".format(
        [waves[k] for k in sorted(waves)]))
    check(max(level) + 1 == 4, "critical path has 4 nodes (5->2->3->1)")

    cyc = [list(x) for x in TOPO_ADJ]
    cyc[1].append(2)                                  # 2->3->1->2
    order_c, left = kahn_with_leftover(cyc)
    Ac = adjacency_matrix(cyc)
    traces = [int(np.trace(np.linalg.matrix_power(Ac, k))) for k in range(1, 7)]
    print("  add edge 1->2: Kahn emits {}, leftover {}; tr(A^k) = {}".format(order_c, left, traces))
    check(left == [1, 2, 3] and traces[2] > 0, "leftover nodes = the cycle; tr(A^3) > 0")


# ============================================================================
# 9. Kadane as DP; max-plus algebra; parallel scan
# ============================================================================

NEG = -math.inf


def kadane_indices(a):
    best_here, start = a[0], 0
    best, bs, be = a[0], 0, 0
    for i in range(1, len(a)):
        if a[i] > best_here + a[i]:
            best_here, start = a[i], i
        else:
            best_here += a[i]
        if best_here > best:
            best, bs, be = best_here, start, i
    return best, bs, be


def maxplus_mul(X, Y):
    n = len(X)
    return [[max(X[i][k] + Y[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def kadane_matrix(x):
    """State column [h, b, 0]; h' = max(h+x, x), b' = max(b, h+x, x)."""
    return [[x, NEG, x], [x, 0, x], [NEG, NEG, 0]]


def tree_reduce(mats):
    while len(mats) > 1:
        nxt = [maxplus_mul(mats[i + 1], mats[i]) for i in range(0, len(mats) - 1, 2)]
        if len(mats) % 2:
            nxt.append(mats[-1])
        mats = nxt
    return mats[0]


def chapter_9():
    section("9. kadane: DP proof, prefix sums, max-plus scan")
    gains = [-2, 1, -3, 4, -1, 2, 1, -5, 4]
    best, s, e = kadane_indices(gains)
    print("  course array: best {} on [{}..{}] = {}".format(best, s, e, gains[s:e + 1]))
    check(best == course.kadane(gains) == 6 and (s, e) == (3, 6), "indices of the best run")

    rnd = random.Random(9)
    ok = True
    for _ in range(300):
        a = [rnd.randrange(-10, 11) for _ in range(rnd.randrange(1, 25))]
        brute = max(sum(a[i:j + 1]) for i in range(len(a)) for j in range(i, len(a)))
        P = [0]
        for x in a:
            P.append(P[-1] + x)
        prefix = max(P[j] - min(P[:j]) for j in range(1, len(P)))
        ok &= brute == course.kadane(a) == prefix
    check(ok, "Kadane == O(n^2) brute force == prefix-sum form, 300 arrays")

    M = tree_reduce([kadane_matrix(x) for x in gains])
    # initial state: h = -inf, b = -inf, 0
    b = max(M[1][0] + NEG, M[1][1] + NEG, M[1][2] + 0)
    print("  max-plus product of 9 matrices (tree order): best = {}".format(b))
    check(b == 6, "associative max-plus scan reproduces Kadane")

    rng = np.random.default_rng(9)
    x = rng.normal(0.0, 1.0, 2000) - 0.2          # noise with negative drift
    x[1200:1300] += 1.0                           # hidden pulse
    best, s, e = kadane_indices(list(x))
    overlap = max(0, min(e, 1299) - max(s, 1200) + 1)
    print("  pulse at [1200..1299] in N(-0.2,1) noise: Kadane picks [{}..{}], overlap {}".format(
        s, e, overlap))
    check(overlap >= 80, "Kadane localizes the pulse (overlap >= 80 samples)")


# ============================================================================
# 10. Rabin-Karp collisions; FFT string matching
# ============================================================================

def rk_instrumented(text, pat, d=256, q=101):
    n, m = len(text), len(pat)
    high = pow(d, m - 1, q)
    ph = th = 0
    for i in range(m):
        ph = (ph * d + ord(pat[i])) % q
        th = (th * d + ord(text[i])) % q
    hits, matches = 0, []
    for i in range(n - m + 1):
        if ph == th:
            hits += 1
            if text[i:i + m] == pat:
                matches.append(i)
        if i + m < n:
            th = ((th - ord(text[i]) * high) * d + ord(text[i + m])) % q
    return matches, hits - len(matches)


def poly_hash(s, base, p):
    h = 0
    for c in s:
        h = (h * base + ord(c)) % p
    return h


def fft_correlate(t, p):
    """Valid-mode cross-correlation c[i] = sum_j t[i+j] p[j] via FFT."""
    n, m = len(t), len(p)
    size = 1 << (n + m - 1).bit_length()
    T = np.fft.rfft(t, size)
    Pr = np.fft.rfft(p[::-1], size)
    full = np.fft.irfft(T * Pr, size)
    return full[m - 1:n]


def fft_match(text, pat, wildcard=None):
    """Exact (or wildcard) matching in O(n log n).
       Score_i = sum_j p_j t_{i+j} (p_j - t_{i+j})^2, with wildcards encoded
       as 0 so their terms vanish. Score 0 <=> match (Clifford & Clifford)."""
    t = np.array([0 if c == wildcard else ord(c) for c in text], dtype=float)
    p = np.array([0 if c == wildcard else ord(c) for c in pat], dtype=float)
    score = (fft_correlate(t ** 3, p) - 2 * fft_correlate(t ** 2, p ** 2)
             + fft_correlate(t, p ** 3))
    return [int(i) for i in np.nonzero(np.abs(score) < 0.5)[0]]


def chapter_10():
    section("10. rabin-karp: collision probability; FFT matching")
    rnd = random.Random(10)
    text = "".join(rnd.choice("abcdefghijklmnopqrstuvwxyz") for _ in range(200000))
    pat = text[123456:123456 + 12]
    for q in (101, 1000003, (1 << 61) - 1):
        matches, spurious = rk_instrumented(text, pat, q=q)
        print("  q={:>20d}: true matches {}, spurious hash hits {:>5d}  (expected (n-m+1)/q = {:.2f})".format(
            q, len(matches), spurious, (len(text) - 11) / q))
    m101, s101 = rk_instrumented(text, pat, q=101)
    check(abs(s101 - (len(text) - 11) / 101) < 5 * math.sqrt((len(text) - 11) / 101),
          "q=101 spurious hits within 5 sigma of Poisson mean")
    check(rk_instrumented(text, pat, q=(1 << 61) - 1)[1] == 0, "Mersenne q: no spurious hits")
    check(m101 == course.rabin_karp(text, pat), "instrumented RK == course rabin_karp")

    # Random-base guarantee: for fixed distinct x != y of length m, at most
    # m-1 bases b in Z_p make the hash polynomials agree (root counting).
    p = 1009
    x, y = "abracadabra", "abracadabrx"
    worst = 0
    pairs = [(x, y), ("algorithm", "logarithm"), ("aaaaaaaa", "baaaaaab")]
    for u, v in pairs:
        bad = sum(1 for base in range(p) if poly_hash(u, base, p) == poly_hash(v, base, p))
        worst = max(worst, bad / p)
        print("  p={} {!r} vs {!r}: colliding bases {} <= m-1 = {}".format(p, u, v, bad, len(u) - 1))
        check(bad <= len(u) - 1, "root-count bound for {}/{}".format(u, v))

    print("  FFT exact match 'abra' in 'abracadabra': {}".format(fft_match("abracadabra", "abra")))
    check(fft_match("abracadabra", "abra") == course.rabin_karp("abracadabra", "abra"),
          "FFT matcher == course rabin_karp on the demo")
    short = text[:5000]
    check(fft_match(short, short[777:785]) == course.rabin_karp(short, short[777:785]),
          "FFT matcher == course rabin_karp on 5000 random chars")
    wc = fft_match("abracadabra", "a?a", wildcard="?")
    print("  FFT wildcard 'a?a' in 'abracadabra': {}".format(wc))
    check(wc == [3, 5], "wildcard match positions")


# ============================================================================
# 11. Reservoir sampling: proof, and an RNG interface
# ============================================================================

class Rng(abc.ABC):
    @abc.abstractmethod
    def below(self, n):
        """Uniform-ish integer in [0, n)."""


class LcgLowBits(Rng):
    """Exactly the course: state % n — uses the LCG's LOW bits."""

    def __init__(self, seed):
        self.g = course.Lcg(seed)

    def below(self, n):
        return self.g.next() % n


class LcgHighBits(Rng):
    """Same generator, top 31 bits — the standard fix."""

    def __init__(self, seed):
        self.g = course.Lcg(seed)

    def below(self, n):
        return (self.g.next() >> 33) % n


class Pcg64(Rng):
    def __init__(self, seed):
        self.g = np.random.Generator(np.random.PCG64(seed))

    def below(self, n):
        return int(self.g.integers(n))


def reservoir(stream_len, k, rng):
    out = list(range(k))
    for i in range(k, stream_len):
        j = rng.below(i + 1)
        if j < k:
            out[j] = i
    return out


def algorithm_l(stream_len, k, rnd):
    """Li (1994): jump over runs of rejected items with a geometric skip.
       Returns (sample, number of random draws, number of replacements)."""
    out = list(range(k))
    draws, repl = 1, 0
    w = math.exp(math.log(rnd.random()) / k)
    i = k - 1
    while True:
        draws += 2
        i += int(math.floor(math.log(rnd.random()) / math.log(1 - w))) + 1
        if i >= stream_len:
            return out, draws, repl
        out[rnd.randrange(k)] = i
        repl += 1
        draws += 1
        w *= math.exp(math.log(rnd.random()) / k)


def chi_square_inclusion(make_rng, N=20, k=5, T=20000):
    counts = [0] * N
    for seed in range(T):
        for x in reservoir(N, k, make_rng(seed)):
            counts[x] += 1
    exp = T * k / N
    return sum((c - exp) ** 2 / exp for c in counts), counts


def chapter_11():
    section("11. reservoir sampling: uniformity, RNG quality, Algorithm L")
    g = LcgLowBits(42)
    check(reservoir(1000, 5, g) == course.reservoir_sample(1000, 5, course.Lcg(42)),
          "Rng-interface reservoir == course reservoir_sample")
    CRIT = 43.82  # chi-square, 19 dof, p = 0.001
    results = {}
    for cls in (LcgLowBits, LcgHighBits, Pcg64):
        chi, counts = chi_square_inclusion(cls)
        results[cls.__name__] = chi
        print("  {:12s} chi2 = {:9.2f} (19 dof, 0.1% critical {})  counts[5..9] = {}".format(
            cls.__name__, chi, CRIT, counts[5:10]))
    check(results["LcgLowBits"] > CRIT, "course RNG (low bits) is detectably NON-uniform")
    check(results["LcgHighBits"] < CRIT and results["Pcg64"] < CRIT,
          "high bits / PCG64 pass the uniformity test")

    n, k = 10 ** 6, 100
    rnd = random.Random(11)
    sample, draws, repl = algorithm_l(n, k, rnd)
    expected_replacements = k * (sum(1 / i for i in range(k + 1, n + 1)))
    print("  Algorithm L, n=10^6, k=100: {} replacements, {} random draws".format(repl, draws))
    print("  expected replacements k(H_n - H_k) = {:.1f}; k ln(n/k) = {:.1f}".format(
        expected_replacements, k * math.log(n / k)))
    check(abs(repl - expected_replacements) < 5 * math.sqrt(expected_replacements)
          and len(set(sample)) == k, "Algorithm L: O(k log(n/k)) work, not O(n)")
    inc = [0] * 20
    for seed in range(20000):
        for x in algorithm_l(20, 5, random.Random(seed))[0]:
            inc[x] += 1
    chi = sum((c - 5000) ** 2 / 5000 for c in inc)
    print("  Algorithm L inclusion chi2 over 20000 runs: {:.2f}".format(chi))
    check(chi < CRIT, "Algorithm L is uniform")


# ============================================================================
# 12. HyperLogLog: variance 1.04/sqrt(m), merge, small-range correction
# ============================================================================

def alpha(m):
    return {16: 0.673, 32: 0.697, 64: 0.709}.get(m, 0.7213 / (1 + 1.079 / m))


def bit_length_u64(w):
    """Vectorized bit_length for uint64 arrays (no float rounding)."""
    bl = np.zeros(w.shape, dtype=np.int64)
    w = w.copy()
    for s in (32, 16, 8, 4, 2, 1):
        big = w >= (np.uint64(1) << np.uint64(s))
        bl += np.where(big, s, 0)
        w = np.where(big, w >> np.uint64(s), w)
    return bl + (w > 0)


def hll_registers(hashes, p):
    m = 1 << p
    idx = (hashes & np.uint64(m - 1)).astype(np.int64)
    w = hashes >> np.uint64(p)
    rho = (64 - p) - bit_length_u64(w) + 1
    reg = np.zeros(m, dtype=np.int64)
    np.maximum.at(reg, idx, rho)
    return reg


def hll_raw(reg):
    m = len(reg)
    return alpha(m) * m * m / np.sum(2.0 ** -reg)


def chapter_12():
    section("12. hyperloglog: 1.04/sqrt(m), merge, linear counting")
    rng = np.random.default_rng(12)
    n, T = 20000, 300
    print("  ideal-hash simulation, n={} distinct, {} trials per m:".format(n, T))
    print("  {:>6s} {:>10s} {:>12s} {:>10s}".format("m", "mean/n", "rel. std", "1.04/sqrtm"))
    for p in (4, 6, 8, 10):
        m = 1 << p
        est = np.array([hll_raw(hll_registers(
            rng.integers(0, np.iinfo(np.uint64).max, n, dtype=np.uint64, endpoint=True), p))
            for _ in range(T)])
        rel = est.std(ddof=1) / n
        print("  {:>6d} {:>10.4f} {:>12.4f} {:>10.4f}".format(m, est.mean() / n, rel, 1.04 / math.sqrt(m)))
        check(abs(rel / (1.04 / math.sqrt(m)) - 1) < 0.2,
              "m={}: measured error within 20% of 1.04/sqrt(m)".format(m))

    # Merge: register-wise max of two sketches == sketch of the union.
    a, b, u = course.HyperLogLog(), course.HyperLogLog(), course.HyperLogLog()
    for i in range(0, 1500):
        a.add("user-{}".format(i))
        u.add("user-{}".format(i))
    for i in range(1000, 2500):
        b.add("user-{}".format(i))
        u.add("user-{}".format(i))
    merged = course.HyperLogLog()
    merged.reg = [max(x, y) for x, y in zip(a.reg, b.reg)]
    print("  merge: A~{} B~{} merged~{} union-sketch~{} (true union 2500)".format(
        a.estimate(), b.estimate(), merged.estimate(), u.estimate()))
    check(merged.reg == u.reg, "max-merge is EXACTLY the sketch of the union")

    # The course demo registers: is the float sum really exact?
    demo = course.HyperLogLog()
    for i in range(10000):
        demo.add("user-{}".format(i % 1000))
    exact = sum(Fraction(1, 1 << r) for r in demo.reg)
    flt = sum(1.0 / (1 << r) for r in demo.reg)
    check(Fraction(flt) == exact, "sum of 2^-r over the demo registers is exact in binary64")
    print("  course demo: estimate {}, relative error {:+.2%}, max register {}".format(
        demo.estimate(), demo.estimate() / 1000 - 1, max(demo.reg)))

    # Small range: n=100 into m=256 registers -> most registers zero; the
    # raw estimator is biased, linear counting m ln(m/V) is not.
    small = course.HyperLogLog()
    for i in range(100):
        small.add("user-{}".format(i))
    V = small.reg.count(0)
    lc = 256 * math.log(256 / V)
    print("  n=100: raw HLL {}  zero registers {}  linear counting {:.1f}".format(
        small.estimate(), V, lc))
    check(abs(lc - 100) < abs(small.estimate() - 100), "linear counting wins at small n")


# ============================================================================

def main():
    print("theory examples: algorithms course")
    for ch in (chapter_1, chapter_2, chapter_3, chapter_4, chapter_5, chapter_6,
               chapter_7, chapter_8, chapter_9, chapter_10, chapter_11, chapter_12):
        ch()
    print()
    if FAILURES:
        print("FAILED: {} check(s)".format(len(FAILURES)))
        for f in FAILURES:
            print("  - " + f)
        return 1
    print("ALL THEORY CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
