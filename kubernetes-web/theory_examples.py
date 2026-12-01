#!/usr/bin/env python3
# ============================================================================
#  theory_examples.py — the worked examples of THEORY.md, self-checking
# ============================================================================
#
#  One function per worked example, grouped by chapter. Every example
#  prints the numbers THEORY.md quotes and asserts them, so the text and
#  the code cannot drift apart: any failed assertion makes the program
#  exit 1 (`make theory` fails).
#
#  There is no cluster here, so the "experiments" are simulations of the
#  mechanisms (controllers, queues, CFS, the HPA algorithm, the disruption
#  controller) plus static analysis of manifests/ with tools/manifest_lint.py.
#  All randomness is seeded: the output is reproducible run to run.
#
#  Usage:  python3 theory_examples.py            # every chapter
#          python3 theory_examples.py 4 9        # only chapters 4 and 9
#
#  Dependencies: python3 + numpy. PyYAML is optional (tools/miniyaml.py is
#  the stdlib fallback).
# ============================================================================

import abc
import base64
import bisect
import collections
import copy
import hashlib
import heapq
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "tools"))
import manifest_lint as ml  # noqa: E402
import miniyaml  # noqa: E402

EXAMPLES = []


def example(chapter, title):
    def register(fn):
        EXAMPLES.append((chapter, title, fn))
        return fn
    return register


def check(cond, message):
    if not cond:
        raise AssertionError(message)


def close(a, b, rel=0.05, abs_=0.0):
    return abs(a - b) <= max(rel * abs(b), abs_)


def bundle():
    return ml.Bundle.from_paths([os.path.join(HERE, "manifests")])


# ============================================================ Chapter 1
# Reconciliation as a control loop: level- vs edge-triggered.

class Reconciler(abc.ABC):
    """A replica controller. Each step it may receive (lossy) events and
    returns how many pods to create (+) or delete (-)."""
    name = "?"

    @abc.abstractmethod
    def act(self, t, events, observed, desired):
        ...


class EdgeTriggered(Reconciler):
    """Acts on the *change* each event describes: +1 per 'pod died',
    +delta per 'desired changed'. Never looks at the state itself."""
    name = "edge-triggered"

    def act(self, t, events, observed, desired):
        return sum(events)


class LevelTriggered(Reconciler):
    """Acts on the *difference* desired - observed, on any event and on a
    periodic resync. Lost events only delay it until the next resync."""
    name = "level-triggered"

    def __init__(self, resync=30):
        self.resync = resync

    def act(self, t, events, observed, desired):
        if events or t % self.resync == 0:
            return desired - observed
        return 0


class LevelWithExpectations(LevelTriggered):
    """Level-triggered plus a ledger of creates it issued but cannot see
    yet in its (stale) cache: the ReplicaSet controller's 'expectations',
    i.e. a model of the actuator's delay (a Smith predictor)."""
    name = "level + expectations"

    def __init__(self, resync=1, visible_after=1):
        super().__init__(resync)
        self.visible_after = visible_after
        self.ledger = []          # (step when it becomes visible, count)

    def act(self, t, events, observed, desired):
        self.ledger = [(v, n) for v, n in self.ledger if v > t]
        inflight = sum(n for _, n in self.ledger)
        if not (events or t % self.resync == 0):
            return 0
        delta = desired - (observed + inflight)
        if delta > 0:
            self.ledger.append((t + self.visible_after, delta))
        return delta


def run_world(ctrl, steps, rng, desired_at, p_die=0.0, p_drop=0.0,
              cache_lag=0, quiet_after=None):
    """Pods start one step after creation; the controller's cache shows
    the world `cache_lag` steps late. Returns the actual-pod trajectory."""
    actual = [desired_at(0)]
    pending = collections.Counter()          # step -> pods that start then
    desired_prev = desired_at(0)
    for t in range(1, steps):
        n = actual[-1] + pending.pop(t, 0)
        die = p_die if (quiet_after is None or t < quiet_after) else 0.0
        deaths = rng.binomial(n, die) if n > 0 else 0
        n -= deaths
        desired = desired_at(t)
        raw = [1] * deaths + ([desired - desired_prev]
                              if desired != desired_prev else [])
        desired_prev = desired
        events = [e for e in raw if rng.random() >= p_drop]
        observed = actual[max(0, t - cache_lag)] if cache_lag else n
        delta = ctrl.act(t, events, observed, desired)
        if delta > 0:
            pending[t + 1] += delta
        elif delta < 0:
            n = max(0, n + delta)
        actual.append(n)
    return np.array(actual)


@example(1, "Lost events: edge-triggered drifts, level-triggered heals")
def ch1_lossy_events():
    def desired_at(t):
        return 5 if t < 2000 else (8 if t < 4000 else 4)
    steps = 6000
    target = np.array([desired_at(t) for t in range(steps)])
    print(f"  {'controller':<22}{'mean|err|':>10}{'max|err|':>10}"
          f"{'final err':>10}")
    res = {}
    for ctrl in (EdgeTriggered(), LevelTriggered(resync=30)):
        rng = np.random.default_rng(1)
        traj = run_world(ctrl, steps, rng, desired_at, p_die=0.002,
                         p_drop=0.10, quiet_after=steps - 100)
        err = traj - target
        res[ctrl.name] = err
        print(f"  {ctrl.name:<22}{np.mean(np.abs(err)):>10.3f}"
              f"{np.max(np.abs(err)):>10d}{err[-1]:>10d}")
    check(res["edge-triggered"][-1] != 0,
          "edge-triggered should have drifted permanently")
    check(res["level-triggered"][-1] == 0, "level-triggered must converge")
    # Invariant: any error is repaired within one resync period.
    nz = np.concatenate(([0], (res["level-triggered"] != 0).view(np.int8),
                         [0]))
    edges = np.flatnonzero(np.diff(nz))
    longest = int((edges[1::2] - edges[::2]).max())
    print(f"  longest stretch with level-triggered error != 0: {longest} "
          f"steps (resync period 30)")
    check(longest <= 31, "level-triggered repairs within one resync")


@example(1, "Stale cache: acting on old observations overshoots")
def ch1_stale_cache():
    def desired_at(t):
        return 3 if t < 3 else 10
    rows = {}
    for ctrl in (LevelTriggered(resync=1),
                 LevelWithExpectations(resync=1, visible_after=5)):
        traj = run_world(ctrl, 30, np.random.default_rng(0), desired_at,
                         cache_lag=4)
        rows[ctrl.name] = traj
        print(f"  {ctrl.name:<22} " + " ".join(f"{x:2d}" for x in traj))
    naive, smith = rows["level-triggered"], rows["level + expectations"]
    print(f"  overshoot: naive peak {naive.max()} pods, with expectations "
          f"{smith.max()}")
    check(naive.max() >= 30, "naive level-triggered should overshoot")
    check(np.sum(naive == 0) >= 5, "...and swing into a full outage")
    check(smith.max() == 10 and smith[-1] == 10,
          "expectations remove the overshoot")
    # Idempotence: reconciling twice with no new information is a no-op
    # (the reconcile map is a projection, P o P = P).
    c = LevelWithExpectations(resync=1, visible_after=3)
    first = c.act(100, [], 4, 7)
    second = c.act(100, [], 4, 7)
    check((first, second) == (3, 0), "reconcile must be idempotent")
    print(f"  idempotence: act()={first}, repeated act()={second}")


# ============================================================ Chapter 2
# The drain window and the inspection paradox.

def lognormal_params(mean, sigma):
    return math.log(mean) - sigma ** 2 / 2, sigma


def phi(x):
    return 0.5 * math.erfc(-x / math.sqrt(2))


def lognormal_excess(mean, sigma, d):
    """E[(S - d)^+] for lognormal S: the expected 'overhang' past d."""
    mu, s = lognormal_params(mean, sigma)
    if d <= 0:
        return mean
    d1 = (mu + s * s - math.log(d)) / s
    return mean * phi(d1) - d * phi(d1 - s)


@example(2, "In-flight requests at SIGTERM: Little + the inspection paradox")
def ch2_inspection_paradox():
    rng = np.random.default_rng(2)
    lam, mean_s, sigma, horizon = 200.0, 0.050, 1.2, 5000.0
    mu, s = lognormal_params(mean_s, sigma)
    n = rng.poisson(lam * horizon)
    start = np.sort(rng.uniform(0, horizon, n))
    dur = rng.lognormal(mu, s, n)
    end = start + dur
    end_sorted = np.sort(end)
    probes = rng.uniform(100, horizon - 100, 4000)
    in_flight = (np.searchsorted(start, probes, "right")
                 - np.searchsorted(end_sorted, probes, "right"))
    residuals = []
    window = 50.0
    for t in probes:
        lo = np.searchsorted(start, t - window)
        hi = np.searchsorted(start, t, "right")
        e = end[lo:hi]
        residuals.extend((e[e > t] - t).tolist())
    residuals = np.array(residuals)
    little = lam * mean_s
    res_theory = mean_s * math.exp(sigma ** 2) / 2     # E[S^2] / (2 E[S])
    print(f"  mean in flight: sim {in_flight.mean():.2f}  "
          f"Little lam*E[S] = {little:.2f}")
    print(f"  mean residual of an in-flight request: sim "
          f"{1000 * residuals.mean():.1f} ms, theory E[S^2]/2E[S] = "
          f"{1000 * res_theory:.1f} ms (mean request {1000 * mean_s:.0f} ms)")
    check(close(in_flight.mean(), little, 0.03), "Little's law")
    check(close(residuals.mean(), res_theory, 0.08), "residual mean")
    print("  P(some request still running D after SIGTERM) = "
          "1 - exp(-lam E[(S-D)+])")
    print(f"  {'D':>8}{'theory':>12}{'simulated':>12}")
    for d in (0.1, 0.25, 0.5, 1.0, 3.0):
        p_theory = 1 - math.exp(-lam * lognormal_excess(mean_s, sigma, d))
        sim = None
        if d <= 0.5:
            hit = 0
            for t in probes[:2000]:
                lo = np.searchsorted(start, t - window)
                hi = np.searchsorted(start, t, "right")
                hit += bool(np.any(end[lo:hi] > t + d))
            sim = hit / 2000
            check(close(sim, p_theory, 0.10, 0.02), f"drain risk at D={d}")
        print(f"  {d:>7.2f}s{p_theory:>12.3e}"
              f"{(f'{sim:.3f}' if sim is not None else '-'):>12}")
    lo, hi = 0.1, 60.0
    for _ in range(60):
        mid = (lo + hi) / 2
        risk = 1 - math.exp(-lam * lognormal_excess(mean_s, sigma, mid))
        lo, hi = (mid, hi) if risk > 1e-3 else (lo, mid)
    print(f"  drain needed for risk <= 1e-3 per SIGTERM: {hi:.2f} s "
          f"(the mean request is {1000 * mean_s:.0f} ms!)")
    check(4 < hi < 6, "drain sizing is set by the tail, not the mean")


# ============================================================ Chapter 3
# Scheduling as packing; the quota as a resource polytope.

@example(3, "Fragmentation: small pods use scattered free capacity")
def ch3_fragmentation():
    rng = np.random.default_rng(3)
    free = rng.uniform(0, 1000, 20000)          # millicores free per node
    print(f"  {'pod size':>9}{'usable (sim)':>14}{'1 - s/F':>10}")
    for size in (50, 100, 250, 500, 1000):
        usable = (np.floor(free / size) * size).sum() / free.sum()
        print(f"  {size:>7}m{usable:>14.3f}{1 - size / 1000:>10.3f}")
        check(close(usable, 1 - size / 1000, 0.02, 0.01),
              "usable fraction ~ 1 - s/F")


@example(3, "Quota headroom: which dimension binds first")
def ch3_quota():
    b = bundle()
    quota = b.of_kind("ResourceQuota")[0]
    hard = {k: ml.quantity(v) for k, v in quota["spec"]["hard"].items()}
    web = b.find("Deployment", "web")
    c = b.containers(web)[0]["resources"]
    per_pod = {"requests.cpu": c["requests"]["cpu"],
               "requests.memory": c["requests"]["memory"],
               "limits.cpu": c["limits"]["cpu"],
               "limits.memory": c["limits"]["memory"], "pods": 1}
    print(f"  {'dimension':<17}{'hard':>10}{'per web pod':>13}{'max pods':>10}")
    caps = {}
    for dim, val in per_pod.items():
        caps[dim] = math.floor(hard[dim] / ml.quantity(val) + 1e-9)
        print(f"  {dim:<17}{quota['spec']['hard'][dim]:>10}{str(val):>13}"
              f"{caps[dim]:>10}")
    binding = min(caps, key=caps.get)
    usage = ml.quota_usage(b, "web-course")
    print(f"  binding constraint: {binding} -> {caps[binding]} web pods")
    print(f"  worst case in the bundle (HPA max 10 + surge 1 + loadgen 4): "
          f"limits.cpu {usage['limits.cpu']:g} of {hard['limits.cpu']:g}, "
          f"pods {usage['pods']:g} of {hard['pods']:g}")
    check(binding == "limits.cpu" and caps[binding] == 16, "binding dim")
    check(usage["limits.cpu"] == 6.3, "worst-case limits.cpu")


# ============================================================ Chapter 4
# Queueing for capacity; load balancing and hashing.

def erlang_c(c, a):
    """P(wait > 0) in M/M/c with offered load a = lam/mu (Erlang C),
    via the numerically stable Erlang-B recursion."""
    b = 1.0
    for k in range(1, c + 1):
        b = a * b / (k + a * b)
    rho = a / c
    return b / (1 - rho * (1 - b)) if rho < 1 else 1.0


def mmc_wait(c, lam, mu):
    """(P(wait>0), mean wait, p99 wait) for M/M/c FIFO."""
    if lam >= c * mu:
        return 1.0, math.inf, math.inf
    pw = erlang_c(c, lam / mu)
    rate = c * mu - lam
    p99 = math.log(pw / 0.01) / rate if pw > 0.01 else 0.0
    return pw, pw / rate, p99


def mmc_simulate(c, lam, mu, n, rng):
    arr = np.cumsum(rng.exponential(1 / lam, n))
    svc = rng.exponential(1 / mu, n)
    free = [0.0] * c
    wait = np.empty(n)
    for i in range(n):
        f = heapq.heappop(free)
        start = arr[i] if arr[i] > f else f
        wait[i] = start - arr[i]
        heapq.heappush(free, start + svc[i])
    return arr, wait, svc


@example(4, "Erlang C sizing and the readiness cliff")
def ch4_erlang():
    mu, lam = 10.0, 55.0          # 10 rps per ready pod, 55 rps offered
    print(f"  lam = {lam:g} rps, mu = {mu:g} rps/pod")
    print(f"  {'ready pods':>10}{'rho':>7}{'P(wait)':>9}{'E[Wq] ms':>10}"
          f"{'p99 Wq ms':>11}")
    table = {}
    for c in range(6, 11):
        pw, ew, p99 = mmc_wait(c, lam, mu)
        table[c] = (pw, ew, p99)
        print(f"  {c:>10}{lam / (c * mu):>7.3f}{pw:>9.3f}{1000 * ew:>10.1f}"
              f"{1000 * p99:>11.1f}")
    ratio = table[6][1] / table[7][1]
    print(f"  losing one of 7 ready pods multiplies mean wait by {ratio:.1f}x")
    check(ratio > 4, "the readiness cliff")
    rng = np.random.default_rng(4)
    arr, wait, svc = mmc_simulate(7, lam, mu, 200000, rng)
    dep = arr + wait + svc
    sample_t = rng.uniform(arr[1000], arr[-1000], 20000)
    n_sys = (np.searchsorted(arr, sample_t, "right")
             - np.searchsorted(np.sort(dep), sample_t, "right"))
    w_total = (wait + svc).mean()
    print(f"  M/M/7 simulation: P(wait) {np.mean(wait > 0):.3f} (Erlang C "
          f"{table[7][0]:.3f}), E[Wq] {1000 * wait.mean():.1f} ms "
          f"(theory {1000 * table[7][1]:.1f})")
    print(f"  Little: time-avg L = {n_sys.mean():.3f}, lam*W = "
          f"{lam * w_total:.3f}")
    check(close(np.mean(wait > 0), table[7][0], 0.05), "Erlang C")
    check(close(wait.mean(), table[7][1], 0.08), "mean wait")
    check(close(n_sys.mean(), lam * w_total, 0.03), "Little's law")


class Balancer(abc.ABC):
    """Picks a backend for each arrival; may look at queue lengths."""
    name = "?"

    @abc.abstractmethod
    def pick(self, i, queues, rng_pair):
        ...


class RandomLB(Balancer):
    name = "random (iptables)"

    def pick(self, i, queues, rng_pair):
        return rng_pair[0]


class RoundRobinLB(Balancer):
    name = "round robin (IPVS rr)"

    def pick(self, i, queues, rng_pair):
        return i % len(queues)


class PowerOfTwoLB(Balancer):
    name = "power of two choices"

    def pick(self, i, queues, rng_pair):
        a, b = rng_pair
        return a if len(queues[a]) <= len(queues[b]) else b


class JSQLB(Balancer):
    name = "join shortest queue"

    def pick(self, i, queues, rng_pair):
        lengths = [len(q) for q in queues]
        return lengths.index(min(lengths))


def lb_simulate(balancer, n_servers, rho, n_jobs, seed, sample_lengths=False):
    rng = np.random.default_rng(seed)
    lam = rho * n_servers
    arr = np.cumsum(rng.exponential(1 / lam, n_jobs))
    svc = rng.exponential(1.0, n_jobs)
    pairs = rng.integers(0, n_servers, size=(n_jobs, 2)).tolist()
    probe = rng.integers(0, n_servers, size=n_jobs).tolist()
    queues = [collections.deque() for _ in range(n_servers)]
    resp = np.empty(n_jobs)
    seen = []
    full_scan = isinstance(balancer, JSQLB)
    for i in range(n_jobs):
        t = arr[i]
        if full_scan:
            for q in queues:
                while q and q[0] <= t:
                    q.popleft()
        else:
            for s in pairs[i]:
                q = queues[s]
                while q and q[0] <= t:
                    q.popleft()
        if sample_lengths:
            q = queues[probe[i]]
            while q and q[0] <= t:
                q.popleft()
            seen.append(len(q))
        s = balancer.pick(i, queues, pairs[i])
        q = queues[s]
        while q and q[0] <= t:
            q.popleft()
        start = q[-1] if q and q[-1] > t else t
        q.append(start + svc[i])
        resp[i] = start + svc[i] - t
    return resp[n_jobs // 10:], np.array(seen[n_jobs // 10:])


@example(4, "Load balancing: random vs round robin vs P2C vs JSQ")
def ch4_load_balancing():
    rho, n = 0.9, 10
    print(f"  {n} backends, rho = {rho}, exponential service (mean 1)")
    print(f"  {'policy':<24}{'mean T':>8}{'p99 T':>8}")
    res = {}
    for lb in (RandomLB(), RoundRobinLB(), PowerOfTwoLB(), JSQLB()):
        r, _ = lb_simulate(lb, n, rho, 120000, seed=5)
        res[lb.name] = (r.mean(), np.percentile(r, 99))
        print(f"  {lb.name:<24}{r.mean():>8.2f}{res[lb.name][1]:>8.2f}")
    mm1 = 1 / (1 - rho)
    print(f"  M/M/1 theory for random splitting: mean {mm1:.2f}, p99 "
          f"{mm1 * math.log(100):.2f}")
    rnd, p2c, jsq = (res["random (iptables)"], res["power of two choices"],
                     res["join shortest queue"])
    check(close(rnd[0], mm1, 0.10), "random = independent M/M/1 queues")
    check(p2c[1] < rnd[1] / 2.5, "P2C cuts the tail")
    check(jsq[0] <= p2c[0] <= rnd[0], "JSQ <= P2C <= random")


@example(4, "The supermarket model: doubly exponential tails")
def ch4_supermarket():
    rho = 0.9
    _, seen = lb_simulate(PowerOfTwoLB(), 100, rho, 400000, seed=6,
                          sample_lengths=True)
    print(f"  {'i':>3}{'P(Q>=i) sim':>14}{'rho^(2^i-1)':>14}{'random rho^i':>14}")
    for i in range(1, 6):
        sim = np.mean(seen >= i)
        theory = rho ** (2 ** i - 1)
        print(f"  {i:>3}{sim:>14.4f}{theory:>14.4f}{rho ** i:>14.4f}")
        check(abs(sim - theory) < 0.04, f"supermarket fixed point i={i}")


@example(4, "Balls into bins: max load ln n/ln ln n vs ln ln n/ln 2")
def ch4_balls_bins():
    rng = np.random.default_rng(7)
    n = 100000
    one = np.bincount(rng.integers(0, n, n), minlength=n).max()
    load = [0] * n
    choices = rng.integers(0, n, size=(n, 2)).tolist()
    for a, b in choices:
        load[a if load[a] <= load[b] else b] += 1
    two = max(load)
    print(f"  n = {n}: max load one choice = {one} "
          f"(ln n/ln ln n = {math.log(n) / math.log(math.log(n)):.2f}), "
          f"two choices = {two} (ln ln n/ln 2 = "
          f"{math.log(math.log(n)) / math.log(2):.2f})")
    check(two < one and two <= 4, "two choices flatten the max")


def h64(data):
    return int.from_bytes(hashlib.blake2b(data.encode(), digest_size=8)
                          .digest(), "big")


def splitmix64(x):
    x = (x + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return x ^ (x >> 31)


class HashBalancer(abc.ABC):
    """Maps a 64-bit key hash to one of n backends."""

    def __init__(self, n):
        self.n = n

    @abc.abstractmethod
    def lookup(self, key):
        ...


class ModuloHash(HashBalancer):
    name = "hash mod n"

    def lookup(self, key):
        return key % self.n


class RingHash(HashBalancer):
    def __init__(self, n, vnodes):
        super().__init__(n)
        self.name = f"ring, {vnodes} vnodes"
        pts = sorted((h64(f"node-{b}#{v}"), b) for b in range(n)
                     for v in range(vnodes))
        self.points = [p for p, _ in pts]
        self.owner = [b for _, b in pts]

    def lookup(self, key):
        i = bisect.bisect_right(self.points, key) % len(self.points)
        return self.owner[i]


class RendezvousHash(HashBalancer):
    name = "rendezvous (HRW)"

    def __init__(self, n):
        super().__init__(n)
        self.seeds = [h64(f"node-{b}") for b in range(n)]

    def lookup(self, key):
        best = max(range(self.n), key=lambda b: splitmix64(self.seeds[b] ^ key))
        return best


class JumpHash(HashBalancer):
    name = "jump consistent hash"

    def lookup(self, key):
        b, j = -1, 0
        while j < self.n:
            b = j
            key = (key * 2862933555777941757 + 1) & 0xFFFFFFFFFFFFFFFF
            j = int((b + 1) * ((1 << 31) / ((key >> 33) + 1)))
        return b


@example(4, "Consistent hashing: balance vs movement on scale-out")
def ch4_hashing():
    keys = [h64(f"session-{i}") for i in range(40000)]
    n = 10
    print(f"  {len(keys)} keys, {n} -> {n + 1} backends")
    print(f"  {'scheme':<24}{'max/mean load':>14}{'moved on +1':>13}")
    out = {}
    for make in (lambda m: ModuloHash(m), lambda m: RingHash(m, 1),
                 lambda m: RingHash(m, 100), lambda m: RendezvousHash(m),
                 lambda m: JumpHash(m)):
        before, after = make(n), make(n + 1)
        a = [before.lookup(k) for k in keys]
        b = [after.lookup(k) for k in keys]
        counts = np.bincount(a, minlength=n)
        imbalance = counts.max() / counts.mean()
        moved = np.mean(np.array(a) != np.array(b))
        out[before.name] = (imbalance, moved)
        print(f"  {before.name:<24}{imbalance:>14.3f}{moved:>13.3f}")
    check(out["hash mod n"][1] > 0.85, "modulo moves ~n/(n+1)")
    for name in ("rendezvous (HRW)", "jump consistent hash"):
        check(close(out[name][1], 1 / (n + 1), 0.1), f"{name} moves 1/(n+1)")
        check(out[name][0] < 1.06, f"{name} balances")
    check(out["ring, 1 vnodes"][0] > out["ring, 100 vnodes"][0] > 1.0,
          "vnodes improve balance")


# ============================================================ Chapter 5
# Probes: detection latency and false restarts.

def expected_probes_to_k_failures(p, k):
    """Mean probes until k consecutive failures (i.i.d. failure prob p)."""
    return (1 - p ** k) / ((1 - p) * p ** k)


def markov_probes_to_k_failures(p, k):
    q = np.zeros((k, k))
    for i in range(k):
        q[i, 0] += 1 - p
        if i + 1 < k:
            q[i, i + 1] += p
    t = np.linalg.solve(np.eye(k) - q, np.ones(k))
    return t[0]


@example(5, "Probe arithmetic: detection latency and false-restart rate")
def ch5_probes():
    rng = np.random.default_rng(8)
    for name, period, thresh in (("readiness", 3, 2), ("liveness", 10, 3)):
        onset = rng.uniform(0, period, 100000)
        # probes fire at multiples of period; detection after `thresh`
        # failed probes counted from the first probe after onset.
        first = np.ceil(onset / period) * period
        latency = first + (thresh - 1) * period - onset
        print(f"  {name:<10} period {period:>2}s x {thresh}: detection in "
              f"[{(thresh - 1) * period}, {thresh * period}] s, mean "
              f"{latency.mean():.2f} s (theory {(thresh - 0.5) * period:g})")
        check(close(latency.mean(), (thresh - 0.5) * period, 0.01), "latency")
    p, k = 0.05, 3
    closed = expected_probes_to_k_failures(p, k)
    markov = markov_probes_to_k_failures(p, k)
    fails = rng.random(20_000_000) < p
    # run-length encode the failure streak and count non-overlapping k-runs
    edges = np.flatnonzero(np.diff(np.concatenate(([0], fails.view(np.int8),
                                                   [0]))))
    runs = edges[1::2] - edges[::2]
    detections = int(np.sum(runs // k))
    mc = len(fails) / detections
    print(f"  p = {p}, k = {k}: E[probes to restart] closed form {closed:.1f},"
          f" Markov chain {markov:.1f}, Monte Carlo {mc:.1f}")
    check(close(markov, closed, 1e-9) and close(mc, closed, 0.05),
          "three methods agree")
    print("  fleet of 200 pods, liveness every 10 s, p = 1% per probe:")
    for kk in (1, 2, 3):
        per_pod = expected_probes_to_k_failures(0.01, kk) * 10
        fleet = per_pod / 200
        print(f"    failureThreshold {kk}: one false restart every "
              f"{fleet / 3600:.3g} h across the fleet")
    check(expected_probes_to_k_failures(0.01, 3) * 10 / 200 / 3600 > 10,
          "k=3 makes false restarts rare")


# ============================================================ Chapter 6
# Requests, limits, CFS bandwidth control.

def cfs_wall_ms(work_ms, threads, limit, period=100.0, phase=0.0):
    """Wall time for `threads` equal threads doing work_ms of CPU in total
    under CFS bandwidth control: quota = limit*period per period. The
    cgroup starts idle (full quota) `phase` ms into a period."""
    quota = limit * period
    t, left, pos, q = 0.0, float(work_ms), phase, quota
    while left > 1e-9:
        run = min(left / threads, q / threads, period - pos)
        left -= run * threads
        q -= run * threads
        t += run
        pos += run
        if left <= 1e-9:
            break
        t += period - pos       # throttled (or period over): wait for refill
        pos, q = 0.0, quota
    return t


def millicpu_to_shares(m):
    return max(2, (m * 1024) // 1000)


def shares_to_weight(shares):
    return 1 + ((shares - 2) * 9999) // 262142


def qos_class(containers):
    """Kubernetes QoS class from a pod's containers."""
    any_set, guaranteed = False, True
    for c in containers:
        req = (c.get("resources", {}) or {}).get("requests", {}) or {}
        lim = (c.get("resources", {}) or {}).get("limits", {}) or {}
        any_set |= bool(req or lim)
        for r in ("cpu", "memory"):
            if r not in lim or ml.quantity(req.get(r, lim[r])) != \
                    ml.quantity(lim[r]):
                guaranteed = False
    if not any_set:
        return "BestEffort"
    return "Guaranteed" if guaranteed else "Burstable"


@example(6, "CFS quota: throttling turns parallelism into latency")
def ch6_cfs():
    print("  200 ms of CPU work, period 100 ms; wall time in ms:")
    print(f"  {'threads':>8}" + "".join(f"{f'limit {lim}':>12}"
                                       for lim in (0.5, 1.0, 2.0, 4.0)))
    for th in (1, 2, 4, 8):
        row = [cfs_wall_ms(200, th, lim) for lim in (0.5, 1.0, 2.0, 4.0)]
        print(f"  {th:>8}" + "".join(f"{x:>12.1f}" for x in row))
    check(cfs_wall_ms(200, 1, 0.5) == 350.0, "1 thread @ 500m")
    check(cfs_wall_ms(200, 4, 0.5) == 312.5, "4 threads @ 500m")
    check(cfs_wall_ms(200, 4, 4.0) == 50.0, "no throttling with headroom")
    phases = np.linspace(0, 100, 1000, endpoint=False)
    walls = np.array([cfs_wall_ms(120, 4, 1.0, phase=ph) for ph in phases])
    print(f"  120 ms on 4 threads @ limit 1 (unthrottled 30 ms), over arrival "
          f"phase: p50 {np.percentile(walls, 50):.1f} ms, p99 "
          f"{np.percentile(walls, 99):.1f} ms")
    check(np.percentile(walls, 50) > 55 and
          np.percentile(walls, 99) > 100, "throttling dominates latency")


@example(6, "requests -> cpu.shares -> cgroup v2 weight (with rounding)")
def ch6_weights():
    print(f"  {'request':>8}{'shares':>8}{'weight':>8}")
    weights = {}
    for m in (10, 20, 50, 100, 150, 250, 1000):
        sh = millicpu_to_shares(m)
        weights[m] = shares_to_weight(sh)
        print(f"  {m:>7}m{sh:>8}{weights[m]:>8}")
    check(weights[100] == 4 and weights[1000] == 39, "weight conversion")
    check(weights[10] == weights[20] == 1, "small requests quantize to 1")
    b = bundle()
    web = b.find("Deployment", "web")
    qos = qos_class(b.containers(web))
    mem_req = ml.quantity("64Mi")
    node = ml.quantity("16Gi")
    oom = min(max(2, int(1000 - (1000 * mem_req) // node)), 999)
    print(f"  web pod QoS: {qos}; oom_score_adj on a 16Gi node: {oom}")
    check(qos == "Burstable" and oom == 997, "QoS + OOM score")


@example(6, "The /work demo: a wall-clock spin under a CPU limit")
def ch6_work_endpoint():
    # 4 closed-loop workers each keep one request in flight; kube-proxy
    # sprays requests uniformly; a busy pod burns min(1 core (GIL),
    # limit 0.5) = 0.5 core. Utilization (of the 100m request) is then
    # 5 * P(pod busy), P(busy) = 1 - (1 - 1/n)^4.
    def util(n):
        return 5.0 * (1 - (1 - 1 / n) ** 4)
    for n in (2, 3, 6, 10):
        print(f"  n = {n:>2}: utilization {100 * util(n):5.1f}% -> "
              f"HPA wants ceil({n} x {util(n):.2f}/0.7) = "
              f"{math.ceil(n * util(n) / 0.7)}")
    lo, hi = 2.0, 200.0
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if util(mid) > 0.7 else (lo, mid)
    print(f"  equilibrium util(n*) = 70% at n* = {hi:.1f} > maxReplicas 10:"
          f" the demo pins the HPA at its ceiling")
    check(26 < hi < 28, "equilibrium replica count")


# ============================================================ Chapter 7
# Configuration as content.

def config_checksum(data):
    canon = json.dumps(data, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(canon.encode()).hexdigest()[:16]


@example(7, "Config checksums, env precedence, and base64")
def ch7_config():
    b = bundle()
    cm = b.find("ConfigMap", "web-config")
    h0 = config_checksum(cm["data"])
    reordered = dict(reversed(list(cm["data"].items())))
    changed = dict(cm["data"], VERSION="1.1")
    print(f"  checksum/config = {h0} (reordered keys: "
          f"{config_checksum(reordered)}, VERSION=1.1: "
          f"{config_checksum(changed)})")
    check(config_checksum(reordered) == h0, "canonical form")
    check(config_checksum(changed) != h0, "content change -> new checksum")
    web = b.find("Deployment", "web")
    c = copy.deepcopy(b.containers(web)[0])
    env = ml.resolve_env(b, c, "web-course")
    c["env"].append({"name": "VERSION", "value": "2.0"})   # make rollout-demo
    env2 = ml.resolve_env(b, c, "web-course")
    print(f"  VERSION from envFrom: {env['VERSION']}; after `set env "
          f"VERSION=2.0`: {env2['VERSION']} (env beats envFrom)")
    check(env["VERSION"] == "1.0" and env2["VERSION"] == "2.0", "precedence")
    secret = b.find("Secret", "web-secret")["stringData"]["API_TOKEN"]
    enc = base64.b64encode(secret.encode()).decode()
    print(f"  Secret .data value: {enc} -> decodes to "
          f"{base64.b64decode(enc).decode()!r} with no key at all")
    check(len(enc) == 4 * math.ceil(len(secret) / 3), "base64 length 4/3")


# ============================================================ Chapter 8
# Rolling updates.

def rollout(replicas, max_surge, max_unavailable, ready_ticks=2):
    """Discrete-time model of the Deployment controller. Returns the
    history [(old, new, new_ready, total, available)] and asserts the
    fencepost invariants at every tick."""
    surge, unav = ml.resolve_fenceposts(max_surge, max_unavailable, replicas)
    old, new, hist, t = replicas, [], [], 0
    while True:
        new_ready = sum(1 for c in new if t - c >= ready_ticks)
        total = old + len(new)
        if len(new) < replicas:
            up = min(replicas + surge - total, replicas - len(new))
            new += [t] * max(0, up)
        available = old + new_ready
        down = min(old, max(0, available - (replicas - unav)))
        old -= down
        total, available = old + len(new), old + new_ready
        hist.append((old, len(new), new_ready, total, available))
        check(total <= replicas + surge, "surge bound violated")
        check(available >= replicas - unav, "availability bound violated")
        if old == 0 and new_ready == replicas:
            return surge, unav, hist
        t += 1
        check(t < 1000, "rollout did not converge")


@example(8, "Fenceposts: rounding, bounds, and rollout duration")
def ch8_rolling():
    print(f"  {'replicas':>8}{'maxSurge':>9}{'maxUnav':>8}{'->surge':>8}"
          f"{'->unav':>7}{'peak pods':>10}{'min avail':>10}{'ticks':>6}")
    results = {}
    for r, ms, mu in ((3, 1, 0), (3, 0, 1), (3, 1, 1), (10, "25%", "25%"),
                      (10, "0%", "10%"), (10, "100%", 0), (4, "10%", "10%")):
        s, u, hist = rollout(r, ms, mu)
        peak = max(h[3] for h in hist)
        low = min(h[4] for h in hist)
        results[(r, ms, mu)] = (s, u, peak, low, len(hist) - 1)
        print(f"  {r:>8}{str(ms):>9}{str(mu):>8}{s:>8}{u:>7}{peak:>10}"
              f"{low:>10}{len(hist) - 1:>6}")
    check(results[(3, 1, 0)] == (1, 0, 4, 3, 8), "the course's strategy")
    check(results[(10, "25%", "25%")][:2] == (3, 2), "25% rounds up/down")
    check(results[(4, "10%", "10%")][:2] == (1, 0), "10% of 4: surge ceil")
    check(results[(10, "100%", 0)][4] == 2, "blue/green-like: one wave")


# ============================================================ Chapter 9
# The HPA as a sampled-data controller.

def spectral_radius(gain, delay):
    """Roots of z^(d+1) - z^d + K = 0: e[k+1] = e[k] - K e[k-d]."""
    coeffs = np.zeros(delay + 2)
    coeffs[0], coeffs[1], coeffs[-1] = 1.0, -1.0, gain
    if delay == 0:
        coeffs = np.array([1.0, gain - 1.0])
    return max(abs(np.roots(coeffs)))


@example(9, "Linearized loop: the ratio rule is deadbeat; delay destabilizes")
def ch9_stability():
    print(f"  {'delay d':>8}{'rho(K=1)':>10}{'critical K*':>13}"
          f"{'2sin(pi/(2(2d+1)))':>20}")
    for d in range(0, 4):
        lo, hi = 0.0, 2.5
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if spectral_radius(mid, d) < 1 else (lo, mid)
        formula = 2 * math.sin(math.pi / (2 * (2 * d + 1)))
        print(f"  {d:>8}{spectral_radius(1.0, d):>10.4f}{lo:>13.4f}"
              f"{formula:>20.4f}")
        check(close(lo, formula, 1e-4), "Jury bound")
    roots = np.roots([1, -1, 1])
    period = 2 * math.pi / abs(np.angle(roots[0]))
    print(f"  d = 1, K = 1: roots {roots[0]:.3f}, {roots[1]:.3f}: |z| = 1, "
          f"oscillation period {period:.1f} syncs")
    check(close(period, 6.0, 1e-9), "period-6 oscillation")


class Autoscaler(abc.ABC):
    """Turns (current replicas, ready replicas, summed CPU usage) into a
    new replica count once per sync period."""
    name = "?"

    def __init__(self, target=0.7, request=100.0, lo=2, hi=10):
        self.target, self.request, self.lo, self.hi = target, request, lo, hi

    @abc.abstractmethod
    def decide(self, t, current, ready, usage_sum):
        ...


class NaiveRatio(Autoscaler):
    """desired = ceil(current * util_ready / target): no tolerance, no
    stabilization, and utilization averaged over READY pods only."""
    name = "naive ratio"

    def decide(self, t, current, ready, usage_sum):
        util = usage_sum / (max(ready, 1) * self.request)
        return min(self.hi, max(self.lo, math.ceil(current * util /
                                                   self.target - 1e-9)))


class KubeHPA(Autoscaler):
    """The kube-controller-manager algorithm (simplified to one metric):
    tolerance band, unready pods counted as 0 on scale-up, stabilization
    windows over recorded recommendations, and rate-limit policies."""

    def __init__(self, name, tolerance=0.1, unready_zero=True, up_window=0,
                 down_window=0, up_policies=(), down_policies=(), **kw):
        super().__init__(**kw)
        self.name = name
        self.tolerance, self.unready_zero = tolerance, unready_zero
        self.up_window, self.down_window = up_window, down_window
        self.up_policies, self.down_policies = up_policies, down_policies
        self.recs, self.events = [], []      # (t, rec), (t, delta)

    def raw(self, current, ready, usage_sum):
        ratio = usage_sum / (max(ready, 1) * self.request * self.target)
        if self.unready_zero and ratio > 1 and ready < current:
            ratio = usage_sum / (current * self.request * self.target)
        if abs(ratio - 1) <= self.tolerance:
            return current
        return math.ceil(ratio * current - 1e-9)

    def decide(self, t, current, ready, usage_sum):
        desired = self.raw(current, ready, usage_sum)
        self.recs = [(ts, r) for ts, r in self.recs
                     if ts > t - max(self.up_window, self.down_window, 1)]
        self.recs.append((t, desired))
        up = min(r for ts, r in self.recs if ts > t - self.up_window or ts == t)
        down = max(r for ts, r in self.recs
                   if ts > t - self.down_window or ts == t)
        rec = min(max(current, up), down)
        if rec > current and self.up_policies:
            limits = []
            for kind, value, period in self.up_policies:
                start = current - sum(dl for ts, dl in self.events
                                      if ts > t - period and dl > 0)
                limits.append(math.ceil(start * (1 + value / 100))
                              if kind == "Percent" else start + value)
            rec = min(rec, max(limits))
        if rec < current and self.down_policies:
            limits = []
            for kind, value, period in self.down_policies:
                start = current - sum(dl for ts, dl in self.events
                                      if ts > t - period and dl < 0)
                limits.append(int(start * (1 - value / 100))
                              if kind == "Percent" else start - value)
            rec = max(rec, min(limits))
        rec = min(self.hi, max(self.lo, rec))
        if rec != current:
            self.events.append((t, rec - current))
        return rec


def hpa_run(scaler, demand, sync=15, startup=45, lag=1, limit=500.0, n0=2):
    """Plant: per-pod usage = min(demand/ready, limit) on ready pods.
    New pods become ready `startup` s after creation; scale-down removes
    unready pods first, then the newest. The metric seen at sync k is
    the usage at sync k-lag."""
    pods = [-10 ** 6] * n0               # creation times
    hist, usage_hist = [], []
    for k, d in enumerate(demand):
        t = k * sync
        ready = sum(1 for c in pods if t - c >= startup)
        usage = min(d, ready * limit)
        usage_hist.append((usage, ready))
        seen_usage, seen_ready = usage_hist[max(0, k - lag)]
        want = scaler.decide(t, len(pods), seen_ready, seen_usage)
        if want > len(pods):
            pods += [t] * (want - len(pods))
        elif want < len(pods):
            pods.sort(key=lambda c: (t - c < startup, c))
            pods = pods[:want]
        hist.append((len(pods), ready, d / max(ready, 1) / 100.0))
    return hist


def hpa_metrics(hist, sync=15):
    reps = [h[0] for h in hist]
    changes = sum(1 for a, b in zip(reps, reps[1:]) if a != b)
    steps = [b - a for a, b in zip(reps, reps[1:]) if a != b]
    reversals = sum(1 for a, b in zip(steps, steps[1:]) if a * b < 0)
    hot = sum(1 for h in hist if h[2] > 1.0)
    return dict(changes=changes, reversals=reversals, peak=max(reps),
                pod_min=sum(reps) * sync / 60, hot=hot)


def manifest_hpa(name="manifest behavior"):
    b = bundle()
    h = b.find("HorizontalPodAutoscaler", "web")["spec"]

    def pols(side):
        return tuple((p["type"], p["value"], p["periodSeconds"])
                     for p in h["behavior"][side]["policies"])
    return KubeHPA(name, tolerance=0.1, unready_zero=True,
                   up_window=h["behavior"]["scaleUp"]
                   ["stabilizationWindowSeconds"],
                   down_window=h["behavior"]["scaleDown"]
                   ["stabilizationWindowSeconds"],
                   up_policies=pols("scaleUp"), down_policies=pols("scaleDown"),
                   target=h["metrics"][0]["resource"]["target"]
                   ["averageUtilization"] / 100,
                   lo=h["minReplicas"], hi=h["maxReplicas"])


def sparkline(reps):
    return "".join("0123456789X"[min(r, 10)] for r in reps)


@example(9, "Nonlinear HPA simulation: oscillation vs damping")
def ch9_hpa_sim():
    rng = np.random.default_rng(9)
    syncs = 160
    base = np.array([150.0] * 8 + [600.0] * 72 + [150.0] * 80)
    demand = base * (1 + 0.08 * rng.standard_normal(syncs))
    scalers = [NaiveRatio(),
               KubeHPA("+ unready-as-zero", tolerance=0.0),
               KubeHPA("+ 10% tolerance", tolerance=0.1),
               manifest_hpa()]
    print("  demand 150m -> 600m (t=2 min) -> 150m (t=20 min), 8% noise; "
          "pods ready 45 s after creation; metric lag 15 s")
    print(f"  {'controller':<20}{'changes':>8}{'reversals':>10}{'peak':>6}"
          f"{'pod-min':>9}{'hot syncs':>10}")
    res = {}
    for s in scalers:
        hist = hpa_run(s, demand)
        m = hpa_metrics(hist)
        res[s.name] = (m, hist)
        print(f"  {s.name:<20}{m['changes']:>8}{m['reversals']:>10}"
              f"{m['peak']:>6}{m['pod_min']:>9.0f}{m['hot']:>10}")
    for name in ("naive ratio", "manifest behavior"):
        print(f"  {name:<18} {sparkline([h[0] for h in res[name][1]][:96])}")
    naive, full = res["naive ratio"][0], res["manifest behavior"][0]
    tol = res["+ 10% tolerance"][0]
    smith = res["+ unready-as-zero"][0]
    check(naive["reversals"] >= 15, "naive controller oscillates")
    check(smith["reversals"] < naive["reversals"], "Smith predictor helps")
    check(tol["changes"] < smith["changes"], "dead band removes chatter")
    check(full["changes"] < naive["changes"] / 5 and full["reversals"] <= 4,
          "manifest behavior is damped")


@example(9, "Noise-free step: the delay oscillation, and its cure")
def ch9_delay_oscillation():
    demand = [600.0] * 40
    out = {}
    for s in (NaiveRatio(hi=50), KubeHPA("unready-as-zero", tolerance=0.0,
                                         hi=50)):
        reps = [h[0] for h in hpa_run(s, demand, startup=15, lag=1)]
        out[s.name] = reps
        print(f"  {s.name:<16} " + " ".join(f"{r:2d}" for r in reps[:24]))
    naive = out["naive ratio"]
    tail = naive[-18:]
    period = next(p for p in range(1, 10) if tail[p:] == tail[:-p])
    print(f"  naive limit cycle period: {period} syncs (linear theory, d = 1,"
          f" K = 1: 6)")
    check(len(set(tail)) > 1 and period == 6, "period-6 limit cycle")
    check(out["unready-as-zero"][-12:] == [9] * 12,
          "the Smith-predictor variant settles at ceil(600/70) = 9")


@example(9, "Sampling: a 16 s load cycle aliases to a 240 s phantom")
def ch9_aliasing():
    sync, period, horizon = 15.0, 16.0, 3600.0
    ts = np.arange(0, horizon, sync)

    def demand(t):
        return 600 + 300 * np.sin(2 * np.pi * t / period)
    point = demand(ts)
    fine = np.arange(0, horizon, 0.05)
    box = np.array([demand(fine[(fine > t - sync) & (fine <= t)]).mean()
                    for t in ts])
    out = {}
    for name, meas in (("point sample", point), ("15 s box-car mean", box)):
        reps = np.clip(np.ceil(meas / 70.0), 2, 30)
        spec = np.abs(np.fft.rfft(reps - reps.mean()))
        freqs = np.fft.rfftfreq(len(reps), d=sync)
        f = freqs[np.argmax(spec[1:]) + 1]
        out[name] = (reps.std(), 1 / f)
        tail = (f"dominant period {1 / f:.0f} s" if reps.std() > 0
                else f"constant at {reps[0]:.0f}")
        print(f"  {name:<18}: replica std {reps.std():.2f}, {tail}")
    alias = 1 / abs(1 / sync - 1 / period)
    gain = abs(math.sin(math.pi * sync / period) / (math.pi * sync / period))
    print(f"  alias |1/15 - 1/16|^-1 = {alias:.0f} s; box-car gain at 1/16 Hz"
          f" = |sinc| = {gain:.3f}")
    check(close(out["point sample"][1], alias, 0.05), "alias period")
    check(out["15 s box-car mean"][0] < out["point sample"][0] / 3,
          "averaging is the anti-aliasing filter")


# ============================================================ Chapter 10
# Availability, disruption budgets, and the preStop race.

def k_of_n(k, n, a):
    return sum(math.comb(n, i) * a ** i * (1 - a) ** (n - i)
               for i in range(k, n + 1))


def nines(avail):
    return -math.log10(1 - avail) if avail < 1 else math.inf


@example(10, "k-of-n availability, nines, and correlated placement")
def ch10_availability():
    a = 0.995
    print(f"  per-replica availability {a}")
    print(f"  {'n':>3}{'need k':>8}{'availability':>15}{'nines':>7}")
    for n, k in ((1, 1), (2, 1), (3, 1), (3, 2), (5, 3)):
        av = k_of_n(k, n, a)
        print(f"  {n:>3}{k:>8}{av:>15.9f}{nines(av):>7.2f}")
    check(close(nines(k_of_n(2, 3, a)), 4.13, 0.01), "2-of-3 nines")
    node, pod = 0.999, 0.999
    same_node = node * (1 - (1 - pod) ** 3)
    spread = 1 - (1 - node * pod) ** 3
    print(f"  3 replicas, node {node}, pod {pod}: all on one node "
          f"{nines(same_node):.2f} nines; spread over 3 nodes "
          f"{nines(spread):.2f} nines")
    check(nines(same_node) < 3.01 and nines(spread) > 8, "spread wins")


def drain(layout, pdb_spec, ready_s=20, node="A", horizon=600):
    """Drain one node through the eviction API. Evicted pods are replaced
    on the least-loaded uncordoned node and are ready after ready_s."""
    pods = [{"node": n, "ready": -1} for n, c in layout.items()
            for _ in range(c)]
    replicas = len(pods)
    low = replicas
    for t in range(horizon):
        healthy = sum(p["ready"] <= t for p in pods)
        for p in [p for p in pods if p["node"] == node]:
            allowed = math.inf if pdb_spec is None else \
                ml.pdb_disruptions_allowed(pdb_spec, replicas, healthy)
            if allowed <= 0:
                break
            pods.remove(p)
            healthy -= p["ready"] <= t
            others = [n for n in layout if n != node]
            dest = min(others, key=lambda n: sum(q["node"] == n
                                                 for q in pods))
            pods.append({"node": dest, "ready": t + ready_s})
        low = min(low, healthy)
        if not any(p["node"] == node for p in pods):
            return t, low
    return None, low


@example(10, "Draining a node under different PodDisruptionBudgets")
def ch10_drain():
    cases = [("4 pods, no PDB", {"A": 2, "B": 1, "C": 1}, None),
             ("4 pods, maxUnavailable 1", {"A": 2, "B": 1, "C": 1},
              {"maxUnavailable": 1}),
             ("2 pods, minAvailable 2", {"A": 1, "B": 1, "C": 0},
              {"minAvailable": 2}),
             ("2 pods, maxUnavailable 1", {"A": 1, "B": 1, "C": 0},
              {"maxUnavailable": 1}),
             ("4 pods, minAvailable 50%", {"A": 2, "B": 1, "C": 1},
              {"minAvailable": "50%"})]
    print(f"  {'case':<28}{'drain done at':>14}{'min healthy':>13}")
    out = {}
    for name, layout, spec in cases:
        t, low = drain(layout, spec)
        out[name] = (t, low)
        print(f"  {name:<28}{('BLOCKED' if t is None else f'{t} s'):>14}"
              f"{low:>13}")
    check(out["4 pods, no PDB"] == (0, 2), "no PDB: both evicted at once")
    check(out["4 pods, maxUnavailable 1"] == (20, 3), "one at a time")
    check(out["2 pods, minAvailable 2"][0] is None, "undrainable")
    check(out["2 pods, maxUnavailable 1"] == (0, 1), "drainable at floor")


@example(10, "preStop sizing as extreme-value statistics")
def ch10_prestop():
    d0, tau, eps = 0.2, 0.4, 1e-3       # per-node delay = d0 + Exp(tau)

    def risk(s, n):
        return 1 - (1 - math.exp(-(s - d0) / tau)) ** n if s > d0 else 1.0

    def needed(n):
        return d0 - tau * math.log(1 - (1 - eps) ** (1 / n))
    print(f"  endpoint propagation per node ~ {d0} s + Exp(mean {tau} s); "
          f"target risk {eps}")
    print(f"  {'nodes':>6}{'risk @3s':>11}{'risk @6s':>11}{'s needed':>10}"
          f"{'d0+tau ln(N/eps)':>18}")
    for n in (3, 30, 300, 3000):
        approx = d0 + tau * math.log(n / eps)
        print(f"  {n:>6}{risk(3, n):>11.2e}{risk(6, n):>11.2e}"
              f"{needed(n):>10.2f}{approx:>18.2f}")
        check(close(needed(n), approx, 0.01), "Gumbel approximation")
    rng = np.random.default_rng(10)
    delays = d0 + rng.exponential(tau, size=(20000, 300))
    mc = np.mean(delays.max(axis=1) > 2.5)
    print(f"  Monte Carlo, 300 nodes, s = 2.5 s: {mc:.4f} vs theory "
          f"{risk(2.5, 300):.4f}")
    check(close(mc, risk(2.5, 300), 0.08), "MC vs extreme-value formula")


# ============================================================ Chapter 11
# Ingress: path matching and canary statistics.

def ingress_match(paths, request):
    """Kubernetes Ingress path semantics: Exact matches the whole path;
    Prefix matches element-wise on '/' boundaries; the longest match wins
    and Exact beats Prefix at equal length."""
    best, best_key = None, None
    req = request.rstrip("/") or "/"
    for path, kind, backend in paths:
        if kind == "Exact":
            ok = request == path
        else:
            p = path.rstrip("/") or "/"
            ok = p == "/" or req == p or req.startswith(p + "/")
        if ok:
            key = (len(path.rstrip("/")), kind == "Exact")
            if best_key is None or key > best_key:
                best, best_key = backend, key
    return best


def binom_sf(c, n, p):
    """P(X >= c) for X ~ Binomial(n, p), exact."""
    return 1.0 - sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i)
                     for i in range(c))


def norm_ppf(q):
    lo, hi = -10.0, 10.0
    for _ in range(100):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if phi(mid) < q else (lo, mid)
    return (lo + hi) / 2


@example(11, "Ingress path matching semantics")
def ch11_paths():
    paths = [("/", "Prefix", "web"), ("/foo", "Prefix", "foo"),
             ("/foo/bar", "Exact", "bar-exact"), ("/foo/bar", "Prefix", "bar")]
    cases = {"/": "web", "/foo": "foo", "/foo/": "foo", "/foobar": "web",
             "/foo/bar": "bar-exact", "/foo/bar/": "bar",
             "/foo/bar/baz": "bar", "/foo/barn": "foo"}
    for req, want in cases.items():
        got = ingress_match(paths, req)
        print(f"  {req:<14} -> {got}")
        check(got == want, f"path {req}")


@example(11, "Canary analysis: requests needed, and why weight buys time")
def ch11_canary():
    p0, p1, alpha, power, lam = 0.001, 0.005, 0.05, 0.8, 100.0
    za, zb = norm_ppf(1 - alpha), norm_ppf(power)
    n_norm = math.ceil(((za * math.sqrt(p0 * (1 - p0)) +
                         zb * math.sqrt(p1 * (1 - p1))) / (p1 - p0)) ** 2)
    n = 50
    while True:
        c = 0
        while binom_sf(c, n, p0) > alpha:
            c += 1
        if binom_sf(c, n, p1) >= power:
            break
        n += 10
    print(f"  baseline error {p0:.1%}, regression to {p1:.1%}, alpha "
          f"{alpha}, power {power}")
    print(f"  normal approximation: n = {n_norm}; exact binomial: n = {n} "
          f"(reject if >= {c} errors; real alpha "
          f"{binom_sf(c, n, p0):.3f}, power {binom_sf(c, n, p1):.3f})")
    for w in (0.01, 0.05, 0.20):
        print(f"  weight {w:>4.0%}: {n / (w * lam):7.0f} s at {lam:g} rps, "
              f"expected canary errors {n * p1:.1f} (independent of weight)")
    check(n_norm < n, "normal approximation is optimistic at small p")
    check(binom_sf(c, n, p0) <= alpha and binom_sf(c, n, p1) >= power,
          "exact test meets its spec")


# ============================================================ Chapter 12
# Static analysis of the manifests.

MUTATIONS = [
    ("K01", "drop ConfigMap name",
     lambda b: b.find("ConfigMap", "web-config")["metadata"].pop("name")),
    ("K02", "Service in another namespace",
     lambda b: b.find("Service", "web")["metadata"].update(namespace="other")),
    ("K03", "typo in template label",
     lambda b: b.find("Deployment", "web")["spec"]["template"]["metadata"]
     ["labels"].update({"app.kubernetes.io/name": "wbe"})),
    ("K04", "Service targetPort typo",
     lambda b: b.find("Service", "web")["spec"]["ports"][0]
     .update(targetPort="htp")),
    ("K05", "Ingress points at port 'https'",
     lambda b: b.find("Ingress", "web")["spec"]["rules"][0]["http"]["paths"]
     [0]["backend"]["service"].update(port={"name": "https"})),
    ("K06", "no CPU request",
     lambda b: b.containers(b.find("Deployment", "web"))[0]["resources"]
     ["requests"].pop("cpu")),
    ("K07", "the original PDB: minAvailable 2",
     lambda b: b.find("PodDisruptionBudget", "web").update(
         spec={"minAvailable": 2, "selector": {"matchLabels": {
             "app.kubernetes.io/name": "web"}}})),
    ("K08", "maxSurge 0 and maxUnavailable 0",
     lambda b: b.find("Deployment", "web")["spec"]["strategy"]
     ["rollingUpdate"].update(maxSurge=0, maxUnavailable=0)),
    ("K09", "no liveness probe",
     lambda b: b.containers(b.find("Deployment", "web"))[0]
     .pop("livenessProbe")),
    ("K10", "memory request above limit",
     lambda b: b.containers(b.find("Deployment", "web"))[0]["resources"]
     ["requests"].update(memory="256Mi")),
    ("K11", "DRAIN_SECONDS 40 > grace 30",
     lambda b: b.find("ConfigMap", "web-config")["data"]
     .update(DRAIN_SECONDS="40")),
    ("K12", "HPA maxReplicas 40",
     lambda b: b.find("HorizontalPodAutoscaler", "web")["spec"]
     .update(maxReplicas=40)),
    ("K13", "secretKeyRef to a missing key",
     lambda b: b.containers(b.find("Deployment", "web"))[0]["env"][0]
     ["valueFrom"]["secretKeyRef"].update(key="TOKEN")),
    ("K14", "allowPrivilegeEscalation: true",
     lambda b: b.containers(b.find("Deployment", "web"))[0]
     ["securityContext"].update(allowPrivilegeEscalation=True)),
    ("K15", "image :latest",
     lambda b: b.containers(b.find("Deployment", "web"))[0]
     .update(image="web-demo:latest")),
    ("K16", "Job without a deadline",
     lambda b: b.find("Job", "loadgen")["spec"].pop("activeDeadlineSeconds")),
]


@example(12, "Lint the manifests, then mutation-test every rule")
def ch12_lint():
    b = bundle()
    findings = ml.lint(b)
    errors = [f for f in findings if f.severity == ml.ERROR]
    print(f"  manifests/: {len(b.docs)} objects, {len(errors)} errors, "
          f"{len(findings) - len(errors)} warnings ({b.backend} loader)")
    for f in findings:
        print(f"    {f}")
    check(not errors, "the shipped manifests must lint clean")
    baseline = {(f.rule, f.obj, f.message) for f in findings}
    covered = set()
    for rule, label, mutate in MUTATIONS:
        mb = ml.Bundle(copy.deepcopy(b.docs))
        mutate(mb)
        new = [f for f in ml.lint(mb)
               if (f.rule, f.obj, f.message) not in baseline]
        fired = sorted({f.rule for f in new})
        print(f"  mutation {label:<36} -> {', '.join(fired)}")
        check(rule in fired, f"{rule} must fire on '{label}'")
        covered.add(rule)
    print(f"  rule coverage: {len(covered)}/{len(ml.DEFAULT_RULES)}")
    check(len(covered) == len(ml.DEFAULT_RULES), "every rule is tested")


@example(12, "The stdlib YAML fallback agrees with PyYAML")
def ch12_yaml():
    files = sorted(os.listdir(os.path.join(HERE, "manifests")))
    docs = 0
    try:
        import yaml
    except ImportError:
        yaml = None
    for name in files:
        with open(os.path.join(HERE, "manifests", name)) as f:
            text = f.read()
        mine = [d for d in miniyaml.safe_load_all(text) if d]
        docs += len(mine)
        if yaml is not None:
            check(mine == [d for d in yaml.safe_load_all(text) if d],
                  f"miniyaml differs from PyYAML on {name}")
    print(f"  {len(files)} files, {docs} documents parsed; "
          f"{'identical to PyYAML' if yaml else 'PyYAML absent, parse only'}")
    check(docs == 10, "document count")


# ================================================================ driver

def main(argv):
    wanted = {int(a) for a in argv} if argv else None
    failures, ran, t0 = 0, 0, time.time()
    current = None
    for chapter, title, fn in EXAMPLES:
        if wanted and chapter not in wanted:
            continue
        if chapter != current:
            print(f"\n=== Chapter {chapter} " + "=" * 50)
            current = chapter
        print(f"\n[{chapter}] {title}")
        ran += 1
        try:
            fn()
        except AssertionError as e:
            failures += 1
            print(f"  FAILED: {e}")
    print(f"\ntheory examples: {ran - failures}/{ran} passed "
          f"in {time.time() - t0:.1f} s")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
