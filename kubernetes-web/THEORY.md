# Scalable Kubernetes for Web Services — Theory Companion

[DOCUMENTATION.md](DOCUMENTATION.md) teaches *what* each mechanism does and
how the manifests use it. This companion explains *why it works*, and where
it fails: the control theory of reconciliation and autoscaling, the
queueing theory behind capacity and readiness, the arithmetic of CFS
throttling, rolling updates and disruption budgets, and the probability
behind availability and canaries. It follows the same twelve chapters.

Each chapter has four parts: **Theory** (derivations, invariants, failure
modes), **Worked examples** (code from
[`theory_examples.py`](theory_examples.py) and its *actual* output),
**Exercises** (answers folded), and a **Test sketch** (how the chapter's key
functions would be pinned down in CI).

```bash
make theory              # all worked examples, self-checking (~3 s)
python3 theory_examples.py 9    # one chapter
make lint                # the static checker of Chapter 12
```

There is no cluster in this setting, so the experiments are simulations of
the *mechanisms*: the ReplicaSet and Deployment controllers, M/M/c queues,
CFS bandwidth control, the HPA algorithm and the disruption controller. All
of them are seeded, so every number below is reproducible. Every example
asserts its own results, and the program exits nonzero if any assertion
fails.

One idea recurs throughout. **Most production mechanisms in Kubernetes are
feedback loops with delay, and their pathologies are the pathologies of
delayed feedback.** The fixes are the classical ones: model the delay
(Smith predictor), lower the gain, add a dead band, or low-pass filter the
measurement. Chapters 1 and 9 develop this; 4, 5 and 10 use it.

## Table of Contents

1. [Why Kubernetes: reconciliation as a control loop](#chapter-1--reconciliation-as-a-control-loop)
2. [The workload contract: draining and the inspection paradox](#chapter-2--the-workload-contract-draining-and-the-inspection-paradox)
3. [Pods, ReplicaSets, Deployments: packing and the quota polytope](#chapter-3--packing-labels-and-the-quota-polytope)
4. [Services: queueing, load balancing, hashing](#chapter-4--services-queueing-load-balancing-hashing)
5. [Health probes: detection latency and false restarts](#chapter-5--health-probes-detection-latency-and-false-restarts)
6. [Resources: CFS bandwidth control and QoS](#chapter-6--resources-cfs-bandwidth-control-and-qos)
7. [Configuration and secrets: config as content](#chapter-7--configuration-and-secrets-config-as-content)
8. [Rolling updates: fencepost arithmetic](#chapter-8--rolling-updates-fencepost-arithmetic)
9. [Autoscaling: the HPA as a sampled-data controller](#chapter-9--autoscaling-the-hpa-as-a-sampled-data-controller)
10. [Surviving disruption: availability, budgets, extreme values](#chapter-10--surviving-disruption-availability-budgets-extreme-values)
11. [Ingress: path algebra and canary statistics](#chapter-11--ingress-path-algebra-and-canary-statistics)
12. [The production playbook: static analysis of manifests](#chapter-12--the-production-playbook-static-analysis-of-manifests)

[Further reading](#further-reading)

---

## Chapter 1 — Reconciliation as a Control Loop

### Theory

A Kubernetes controller is a discrete-time feedback loop. Let `x_k` be the
actual number of pods, `D` the desired number, `y_k` the controller's
*observation* of `x` (its informer cache), and `u_k` its action (pods
created, or deleted if negative):

```
x_{k+1} = x_k + u_{k-a} - (failures)        a = actuation delay (pod start)
y_k     = x_{k-c}                           c = cache (watch) delay
```

**Edge- vs level-triggered.** An *edge-triggered* controller acts on events
("pod p died: create one"). It is an integrator of the event stream:
`x̂ = x_0 + Σ events`. If each event is lost independently with probability
`q` (a watch reconnects, a webhook times out), the error `e = D − x` is a
sum of independent ±1 losses. It is a random walk: it has zero drift when
gains and losses are balanced, its variance grows linearly in time, and
nothing ever pulls it back to zero. A *level-triggered* controller computes
`u = D − y` from the *state*, on any event and on a periodic resync. Events
become hints: losing one only delays the correction until the next resync.
Kubernetes is level-triggered by design. client-go's work queue even
*deduplicates* events per object key, because the key, not the event, is
what drives the reconcile.

**Deadbeat when observation is exact.** With `c = 0` and `a = 0`,
`u_k = D − x_k` gives `x_{k+1} = D` in one step. This is a *deadbeat*
controller. The reconcile map `R(x) = D` is a projection, `R∘R = R`, which
is why reconciling twice with no new information must be a no-op
(idempotence). `V = |D − x|` is a Lyapunov function: absent new
disturbances, it never increases.

**Delay breaks it.** With a stale cache (`c > 0`), acting every step on
`y_k = x_{k−c}` gives `x_{k+1} = x_k + D − x_{k−c}`, a linear difference
equation with characteristic polynomial `z^{c+1} − z^c + 1`. For `c ≥ 2`
it has roots outside the unit circle (Chapter 9 derives the exact bound),
so the controller *overshoots and oscillates*. The clamp `x ≥ 0` turns the
growing oscillation into a limit cycle. In production that looks like
"the ReplicaSet created 40 pods and then deleted all of them".

**The fix is to model the delay.** The ReplicaSet controller keeps
*expectations*: a ledger of creates and deletes it has issued but not yet
seen in its cache. It acts on `D − (y_k + in-flight)`. If the ledger is
exact, `y_k + in-flight = x_k`, and deadbeat behaviour is restored. This is
precisely O. J. M. Smith's 1957 *Smith predictor*: subtract the model's
prediction of the delayed output, so the loop sees an undelayed plant.
Chapter 9 meets the same trick inside the HPA.

**Physics view.** A level-triggered controller is a strongly damped
relaxation to a fixed point. Delay converts a first-order relaxation into
a delay-differential equation `ẋ(t) = −k x(t − τ)`, which is stable only
for `kτ < π/2` (Hayes, 1950). Every reconciliation loop in the system
(kubelet, endpoints, HPA, cluster autoscaler) lives in this
stability-versus-speed trade-off.

### Worked examples

`EdgeTriggered`, `LevelTriggered` and `LevelWithExpectations` implement one
abstract `Reconciler.act(t, events, observed, desired)`. `run_world`
simulates pods that die at random and a lossy event channel (10% of events
dropped), with desired replicas changing 5 → 8 → 4:

```
[1] Lost events: edge-triggered drifts, level-triggered heals
  controller             mean|err|  max|err| final err
  edge-triggered             1.233         4        -3
  level-triggered            0.017         3         0
  longest stretch with level-triggered error != 0: 17 steps (resync period 30)
```

The edge-triggered controller ends three pods short *permanently*. The
level-triggered one is never wrong for longer than one resync period.

With a 4-step stale cache, a 1-step pod start, and desired going 3 → 10:

```
[1] Stale cache: acting on old observations overshoots
  level-triggered         3  3  3  3 10 17 24 31 38 31 17  0  0  0  0  0 10 20 30 40 50 40 20  0  0  0  0  0 10 20
  level + expectations    3  3  3  3 10 10 10 10 10 10 10 10 10 10 10 10 10 10 10 10 10 10 10 10 10 10 10 10 10 10
  overshoot: naive peak 50 pods, with expectations 10
  idempotence: act()=3, repeated act()=0
```

The naive loop is a textbook delay-induced limit cycle that swings between
a 5× overshoot and a *total outage*. Expectations remove it entirely.

### Exercises

1. Show that for the edge-triggered controller with event-loss probability
   `q` and death rate `λ` per pod, `Var[e(t)] ≈ q λ D t` for `t` small
   enough that `D` stays roughly constant.
2. A controller resyncs every `R` steps and also reacts to events. Bound
   the time a single lost event can leave the error nonzero.
3. Why does client-go's work queue deduplicate by key rather than queue
   every event? What would go wrong in a level-triggered design if it
   queued events instead?
4. In the stale-cache example, what is the smallest cache lag `c` for which
   a naive every-step level-triggered loop overshoots at all?

<details><summary>Answers</summary>

1. Losses arrive as a Poisson process of rate `q λ D`. Each one is a −1
   step, so `e(t)` is (minus) a Poisson count with variance equal to its
   mean, `q λ D t`. Lost desired-change events add further jumps.
2. At most `R` steps, plus actuation delay. The next resync recomputes from
   the state. The run above (`R = 30`) never exceeded 17.
3. Reconcile is a function of current state, so ten events for one key need
   one reconcile, not ten. Queuing raw events would also process stale
   intermediate states and multiply API load. Deduplication is what makes
   events *hints*.
4. `c = 1` already overshoots for one step. At `t` the loop creates `D − y`,
   and at `t+1` the cache still shows the old count, so it creates again.
   Linear theory says the oscillation is *sustained* for total delay
   `d ≥ 1` at unit gain, and growing for `d ≥ 2` (Chapter 9).
</details>

### Test sketch

```python
def test_reconcile_is_idempotent():
    c = LevelWithExpectations(resync=1, visible_after=3)
    assert c.act(t=100, events=[], observed=4, desired=7) == 3
    assert c.act(t=100, events=[], observed=4, desired=7) == 0   # P∘P = P

def test_level_triggered_heals_lost_events():
    traj = run_world(LevelTriggered(resync=30), lossy_channel(p_drop=0.1))
    assert traj[-1] == desired_at_end
    assert longest_nonzero_error_run(traj) <= 31

def test_expectations_prevent_overshoot():
    traj = run_world(LevelWithExpectations(visible_after=5), cache_lag=4)
    assert max(traj) == 10
```

---

## Chapter 2 — The Workload Contract: Draining and the Inspection Paradox

### Theory

Statelessness makes replicas interchangeable, and interchangeable replicas
make draining a *statistical* problem. At the instant SIGTERM arrives,
which requests are in flight, and how long do they still need?

**How many.** Requests arrive as a Poisson process of rate `λ` and have
i.i.d. durations `S`. The number in flight is the occupancy of an M/G/∞
system: Poisson with mean `λ E[S]`. That is Little's law, `L = λW`
(Chapter 4).

**How long they still need: the inspection paradox.** A random instant is
more likely to fall inside a *long* request. The request covering a
random instant has a length-biased density `s f(s)/E[S]`, and its residual
is uniform on `[0, s]`. Hence

```
E[R] = E[S²] / (2 E[S]) = (E[S]/2) (1 + CV²)
```

For exponential `S` (`CV = 1`), `E[R] = E[S]`, the memoryless property. For
lognormal `S` with shape `σ`, `CV² = e^{σ²} − 1`, so
`E[R] = E[S] e^{σ²}/2`. That is 2.1× the mean request for `σ = 1.2`. This
is the same length-biased sampling behind the bus-waiting paradox and the
sampled-photon-interval paradox in counting statistics.

**The drain risk.** A request still running `D` after SIGTERM is one that
started at `t − u` with `S > u + D`. The expected number of these is
`λ ∫₀^∞ P(S > u + D) du = λ E[(S − D)⁺]`, and by Poisson thinning their
count is Poisson. Therefore

```
P(drain of length D cuts a request) = 1 − exp(−λ E[(S − D)⁺])
```

For lognormal `S`, `E[(S−D)⁺] = E[S] Φ(d₁) − D Φ(d₁ − σ)` with
`d₁ = (μ + σ² − ln D)/σ`, the Black–Scholes call-price formula. The drain
window is set by the **tail** of `S`, not its mean.

The contract therefore has three numbers that must nest. Chapter 12's
checker enforces the last one.

```
p99.9 request duration  <  DRAIN_SECONDS  <  terminationGracePeriod − preStop
```

### Worked example

`λ = 200` rps, lognormal requests with mean 50 ms and `σ = 1.2`, about
10⁶ simulated requests, 4000 random SIGTERM instants:

```
[2] In-flight requests at SIGTERM: Little + the inspection paradox
  mean in flight: sim 9.97  Little lam*E[S] = 10.00
  mean residual of an in-flight request: sim 101.1 ms, theory E[S^2]/2E[S] = 105.5 ms (mean request 50 ms)
  P(some request still running D after SIGTERM) = 1 - exp(-lam E[(S-D)+])
         D      theory   simulated
     0.10s   9.328e-01       0.930
     0.25s   6.273e-01       0.627
     0.50s   2.935e-01       0.271
     1.00s   8.940e-02           -
     3.00s   6.534e-03           -
  drain needed for risk <= 1e-3 per SIGTERM: 5.67 s (the mean request is 50 ms!)
```

The course's `DRAIN_SECONDS: 3` would cut a request on 0.65% of
terminations for *this* latency distribution. It is fine for `/` and
`/work`, which are bounded, but not for a heavy-tailed API. A
mean-of-50-ms service needs a 5.7 s drain for a 10⁻³ risk.

### Exercises

1. Derive `E[R] = E[S²]/(2E[S])` from the renewal-reward theorem.
2. What is `E[R]` for a service whose durations are 99% at 10 ms and 1% at
   5 s? Compare with the mean.
3. During the drain new requests still arrive until endpoint removal
   propagates (Chapter 10). How does that change the risk formula?

<details><summary>Answers</summary>

1. Over a long horizon `T`, the integral of the residual is
   `Σ S_i²/2 ≈ λT E[S²]/2`, and the time-integral of the in-flight count is
   `λT E[S]`. Their ratio is `E[S²]/(2E[S])`.
2. `E[S] = 0.0599` s and `E[S²] = 0.2501` s², so `E[R] ≈ 2.09` s, about 35×
   the mean. Almost every in-flight request you inspect is a slow one.
3. Requests arriving in `[0, δ]` (δ = propagation delay) must also finish
   by `D`. The expected number at risk becomes
   `λ E[(S−D)⁺] + λ ∫₀^δ P(S > D − u) du`. Make `δ` small with preStop,
   which runs *before* SIGTERM.
</details>

### Test sketch

```python
def test_littles_law_in_flight():
    sim = simulate_requests(lam=200, lognormal(mean=.05, sigma=1.2))
    assert mean_in_flight(sim) == approx(200 * .05, rel=.03)

def test_residual_is_length_biased():
    assert mean_residual(sim) == approx(.05 * exp(1.44) / 2, rel=.08)

def test_drain_risk_formula():
    for D in (.1, .25, .5):
        assert empirical_cut_prob(sim, D) == approx(1 - exp(-200 * excess(D)), rel=.1)
```

---

## Chapter 3 — Packing, Labels and the Quota Polytope

### Theory

**Scheduling is online vector bin packing.** Every pod is a vector of
requests (cpu, memory, …) and every node a vector of capacities. The
scheduler's filter-then-score pipeline is a heuristic for an NP-hard
problem. Offline first-fit-decreasing achieves `FFD ≤ 11/9·OPT + 6/9`
(Dósa's tight bound) in one dimension, and online, multi-dimensional
packing is harder still. The practical consequence is **fragmentation**.
Free capacity scattered across nodes is usable only in pieces no larger
than the pod size.

If free capacity per node is uniform on `[0, F]` and pods have size `s`
(with `s | F`), the expected waste per node is `E[f mod s] = s/2` against
a mean free `F/2`. So the usable fraction is

```
usable(s) = 1 − s/F
```

This is the quantitative reason behind DOCUMENTATION's "many small
replicas beat few huge ones". Small pods fit the gaps.

**Labels are sets; selectors are cylinder sets.** A `matchLabels` selector
is a conjunction of equalities, so it selects the set of all pods whose
label map is a superset of it. Two consequences follow. A Deployment's
selector must select its own template (`sel ⊆ labels`), and the API server
enforces this. Two controllers whose selectors *intersect* will fight,
because each one's fixed point deletes the other's pods. The Service and
the PDB in this course reuse the Deployment's selector *exactly*, which is
the safe pattern.

**The quota is a polytope.** With per-pod resource vector `a` and quota
`b`, the feasible replica counts are `{n : n·a ≤ b}`. The binding
constraint is `argmin_i b_i/a_i`. With several workloads `n_j` it is an
integer polytope `A n ≤ b`, and the question "can the HPA reach its max
during a rollout while the load test runs?" is a membership test of the
worst-case vector.

### Worked examples

```
[3] Fragmentation: small pods use scattered free capacity
   pod size  usable (sim)   1 - s/F
       50m         0.950     0.950
      100m         0.900     0.900
      250m         0.748     0.750
      500m         0.499     0.500
     1000m         0.000     0.000
```

Quota analysis of the actual manifests, reading `00-namespace.yaml` and
`02-deployment.yaml` through the checker's `Bundle`:

```
[3] Quota headroom: which dimension binds first
  dimension              hard  per web pod  max pods
  requests.cpu              4         100m        40
  requests.memory         2Gi         64Mi        32
  limits.cpu                8         500m        16
  limits.memory           4Gi        128Mi        32
  pods                     30            1        30
  binding constraint: limits.cpu -> 16 web pods
  worst case in the bundle (HPA max 10 + surge 1 + loadgen 4): limits.cpu 6.3 of 8, pods 15 of 30
```

The quota binds on **limits**, not requests. With the load generator
running, at most `⌊(8 − 0.8)/0.5⌋ = 14` web pods fit. Raising `maxReplicas`
above 13 (one more pod for the rolling surge) would make the ReplicaSet's
creates fail with `exceeded quota`. The HPA would then ask for pods that can never
exist. Chapter 12's rule K12 checks this statically.

### Exercises

1. Free capacity per node is exponential with mean `m` rather than
   uniform. What is `usable(s)`?
2. Two Deployments `a` (selector `app=web`) and `b` (selector
   `app=web, tier=canary`) exist. Which pods does each one's ReplicaSet
   consider its own? Why does Kubernetes add `pod-template-hash` to
   ReplicaSet selectors?
3. Formulate "the namespace can host the HPA at max plus one surge pod plus
   the Job" as linear inequalities and find the largest `maxReplicas`.

<details><summary>Answers</summary>

1. `E[f mod s]` for `f ~ Exp(m)` is `m − s/(e^{s/m} − 1)`, so
   `usable = s/(m(e^{s/m} − 1))`. That is `≈ 1 − s/(2m)` for small `s`.
2. `a` selects both its own pods and `b`'s. Ownership is settled by
   `ownerReferences`, but overlapping selectors still confuse Services,
   PDBs and humans. `pod-template-hash` makes each ReplicaSet's selector
   unique so that old and new ReplicaSets of one Deployment never overlap.
3. `(N+1)·0.5 + 4·0.2 ≤ 8` gives `N ≤ 13.4`, so `N = 13`. Requests allow
   far more, and `pods` allows 25.
</details>

### Test sketch

```python
def test_fragmentation_formula():
    free = uniform(0, 1000, size=20000)
    for s in (50, 100, 250, 500):
        assert usable(free, s) == approx(1 - s/1000, abs=.01)

def test_quota_binding_dimension():
    caps = max_pods_per_dimension(bundle("manifests"), "web")
    assert min(caps, key=caps.get) == "limits.cpu" and caps["limits.cpu"] == 16
```

---

## Chapter 4 — Services: Queueing, Load Balancing, Hashing

### Theory

**Little's law.** For any stable system, `L = λW`, with no distributional
assumptions. The proof is a sample-path argument. The area under the
number-in-system curve `N(t)` equals the sum of the sojourn times, so
dividing by `T` and by the number of arrivals gives the result.

**M/M/c and Erlang C.** A Service with `c` ready pods, each serving at rate
`μ`, under Poisson load `λ` is (idealized) an M/M/c queue with offered
load `a = λ/μ` and utilization `ρ = a/c`. The birth–death chain has
stationary distribution `π_n ∝ aⁿ/n!` for `n ≤ c` and
`∝ a^c/c! · ρ^{n−c}` beyond. Summing the tail gives the probability of
waiting:

```
C(c, a) = [a^c/c! · 1/(1−ρ)] / [Σ_{k<c} a^k/k! + a^c/c! · 1/(1−ρ)]
E[W_q]  = C(c, a) / (cμ − λ),       P(W_q > t) = C e^{−(cμ−λ) t}
```

Compute it stably through the Erlang-B recursion
`B_k = aB_{k−1}/(k + aB_{k−1})` and `C = B/(1 − ρ(1−B))`.

**The readiness cliff.** Readiness controls `c`. `E[W_q]` diverges like
`(1−ρ)^{-1}` and so is *convex* in `c`. Near saturation, losing one ready
pod (to a probe flap, a rollout with `maxUnavailable: 1`, or a node drain)
costs far more than adding one gains. That is the quantitative case for
`maxUnavailable: 0` and for readiness thresholds that do not flap.

**Load balancing is a queueing policy.** kube-proxy in iptables mode picks
a backend uniformly at random per *connection*, through a chain of
`statistic --mode random` rules with probabilities `1/n, 1/(n−1), …`. By
Poisson thinning each backend then sees Poisson(`λ/n`): `n` independent
M/M/1 queues, the worst sensible policy. Mean response time is
`1/(μ − λ/n)` and p99 is `ln(100)×` that. Round robin (IPVS `rr`)
regularizes arrivals into an Erlang-`n` stream (E_n/M/1). Join-the-shortest-
queue approaches the pooled M/M/c but needs global state. **Power of two
choices** (P2C) samples two backends and picks the shorter queue. In the
mean-field limit (Mitzenmacher's *supermarket model*) the fraction of
queues with at least `i` jobs obeys

```
ds_i/dt = λ (s_{i−1}² − s_i²) − (s_i − s_{i+1}),   fixed point  s_i = λ^{2^i − 1}
```

That is *doubly* exponential decay against `λ^i` for random assignment.
The static analogue is balls into bins: the maximum load falls from
`Θ(ln n/ln ln n)` to `ln ln n/ln 2 + Θ(1)`. Envoy's `LEAST_REQUEST` and
NGINX's `random two least_conn` are P2C.

**Consistent hashing** maps keys (sessions, cache shards) to backends so
that adding a backend moves only `1/(n+1)` of keys, against
`n/(n+1)` for `hash mod n` (keys stay only when `h mod n = h mod (n+1)`).
On a ring with one point per node, a node's share is a uniform spacing
(≈ Exp with CV 1), so imbalance is severe. With `V` virtual nodes the
share is a sum of `V` spacings (≈ Gamma(V)), so `CV ≈ 1/√V`. Rendezvous
(highest-random-weight) hashing is exactly balanced in expectation at
`O(n)` per lookup. Jump consistent hash needs `O(ln n)` time and no memory
but only supports appending buckets. Maglev trades a little movement for
O(1) table lookups. In Kubernetes these show up as ingress-nginx
`upstream-hash-by`, Envoy `RING_HASH` / `MAGLEV`, and IPVS `sh` / `mh`.

### Worked examples

Sizing a Service at 55 rps with 10 rps per ready pod:

```
[4] Erlang C sizing and the readiness cliff
  lam = 55 rps, mu = 10 rps/pod
  ready pods    rho  P(wait)  E[Wq] ms  p99 Wq ms
           6  0.917    0.781     156.2      871.6
           7  0.786    0.456      30.4      254.7
           8  0.688    0.251      10.0      128.9
           9  0.611    0.130       3.7       73.2
          10  0.550    0.063       1.4       40.8
  losing one of 7 ready pods multiplies mean wait by 5.1x
  M/M/7 simulation: P(wait) 0.462 (Erlang C 0.456), E[Wq] 31.8 ms (theory 30.4)
  Little: time-avg L = 7.214, lam*W = 7.256
```

Four `Balancer` implementations behind one `pick()` interface, 10 backends
at `ρ = 0.9`:

```
[4] Load balancing: random vs round robin vs P2C vs JSQ
  10 backends, rho = 0.9, exponential service (mean 1)
  policy                    mean T   p99 T
  random (iptables)          10.25   47.73
  round robin (IPVS rr)       5.47   23.09
  power of two choices        3.10   10.59
  join shortest queue         1.86    7.44
  M/M/1 theory for random splitting: mean 10.00, p99 46.05
```

```
[4] The supermarket model: doubly exponential tails
    i   P(Q>=i) sim   rho^(2^i-1)  random rho^i
    1        0.9005        0.9000        0.9000
    2        0.7325        0.7290        0.8100
    3        0.4862        0.4783        0.7290
    4        0.2216        0.2059        0.6561
    5        0.0514        0.0382        0.5905

[4] Balls into bins: max load ln n/ln ln n vs ln ln n/ln 2
  n = 100000: max load one choice = 9 (ln n/ln ln n = 4.71), two choices = 3 (ln ln n/ln 2 = 3.53)
```

The supermarket fixed point is a mean-field (`N → ∞`) result. With 100
servers the deep tail (`i = 5`) is visibly fatter. The one-choice formula is
only the leading order, and the true maximum carries a large constant.

Four `HashBalancer` implementations (`ModuloHash`, `RingHash`,
`RendezvousHash`, `JumpHash`), 40 000 keys, scaling 10 → 11 backends:

```
[4] Consistent hashing: balance vs movement on scale-out
  40000 keys, 10 -> 11 backends
  scheme                   max/mean load  moved on +1
  hash mod n                       1.047        0.908
  ring, 1 vnodes                   3.684        0.003
  ring, 100 vnodes                 1.159        0.091
  rendezvous (HRW)                 1.034        0.093
  jump consistent hash             1.016        0.092
```

The single-vnode ring moved only 0.3% of keys because the new node happened
to land on a tiny arc. With one vnode both balance and movement are lottery
tickets.

### Exercises

1. Compare random per-connection balancing (n independent M/M/1 queues)
   with the pooled M/M/c bound at `n = 10`, `ρ = 0.9`, `μ = 1`. How far
   apart are they, and which policy in the table gets close to the bound?
2. Why is per-*connection* balancing (kube-proxy) a problem for HTTP/2 and
   gRPC clients, and what is the usual fix?
3. Derive the supermarket fixed point from the ODE.
4. A ring with `V` vnodes per node and `n` nodes: what `V` gives a
   max/mean load below 1.1 with 99% probability for `n = 10`?

<details><summary>Answers</summary>

1. Random gives `1/(μ(1−ρ)) = 10`. M/M/10 at `ρ = 0.9` gives
   `E[W_q] = C/(cμ−λ) ≈ 0.67/1` plus service 1, about 1.67, a factor of
   ~6, not 10. The JSQ row (1.86) is close to this pooled bound.
2. One long-lived HTTP/2 connection carries all of a client's requests, so
   the "balancer" picks one backend per client forever. Use L7 balancing:
   a proxy or service mesh, or client-side balancing with gRPC's
   `round_robin` / xDS. Those balance per request.
3. Set `ds_i/dt = 0`. Telescoping from `s_0 = 1`, the arrival flux into
   level `i` equals the departure flux, `λ s_{i−1}² = s_i`. Induction then
   gives `s_i = λ^{2^i−1}`.
4. The share CV is `≈ 1/√V`. The max of 10 roughly-Gaussian shares
   sits about `+2.5σ` out at 99%, so `2.5/√V < 0.1` gives `V ≳ 625`. The
   100-vnode row (1.159) is consistent with `1 + 2/√100`.
</details>

### Test sketch

```python
def test_erlang_c_matches_simulation():
    _, wait, _ = mmc_simulate(c=7, lam=55, mu=10, n=200_000, rng=rng(4))
    assert mean(wait > 0) == approx(erlang_c(7, 5.5), rel=.05)

def test_p2c_supermarket_tail():
    _, q = lb_simulate(PowerOfTwoLB(), 100, .9, 400_000, seed=6, sample_lengths=True)
    for i in range(1, 6):
        assert abs(mean(q >= i) - .9 ** (2**i - 1)) < .04

def test_consistent_hash_moves_one_over_n_plus_one():
    for H in (RendezvousHash, JumpHash):
        assert moved_fraction(H, 10, 11) == approx(1/11, rel=.1)
```

---

## Chapter 5 — Health Probes: Detection Latency and False Restarts

### Theory

**Detection latency.** A probe runs every `P` seconds and acts after `k`
consecutive failures. A failure that starts at a uniformly random phase is
detected after

```
T_detect = (k − 1) P + U(0, P)   (+ timeoutSeconds if the process hangs)
E[T_detect] = (k − ½) P
```

For this course's readiness probe (`3 s × 2`) that is 3–6 s. For liveness
(`10 s × 3`) it is 20–30 s. Readiness must be the *faster* of the two, so
that a sick pod leaves rotation before it is restarted. Chapter 12's K09
warns when liveness would win the race.

**False restarts as a run-length problem.** Suppose each probe fails
independently with probability `p` (a GC pause, a CPU-throttled period
from Chapter 6). A restart needs `k` consecutive failures. Let `E_j` be
the expected number of probes to reach a run of `j`. From a run of `j−1`,
one more probe either extends it (prob. `p`) or resets to zero, so
`E_j = (E_{j−1} + 1)/p`. Hence

```
E_k = Σ_{j=1}^{k} p^{−j} = (1 − p^k) / ((1 − p) p^k)
```

Equivalently, `E_k` is the first entry of `(I − Q)^{−1} 1` for the
transient block `Q` of the absorbing Markov chain. Each extra unit of
`failureThreshold` buys a factor of `1/p`. That is why `k = 3` makes false
restarts rare while `k = 1` makes them routine.

**Correlated failure is the real enemy.** The formula assumes independence
across time and pods. A liveness probe that checks a database makes all
pods fail *together*, so the fleet restart probability is the dependency's
outage probability, not `p^k`. Readiness failures are tolerable precisely
because the only consequence is removal from endpoints. That removal is
still a capacity loss, though, and Chapter 4's convexity makes it
expensive near saturation.

### Worked example

```
[5] Probe arithmetic: detection latency and false-restart rate
  readiness  period  3s x 2: detection in [3, 6] s, mean 4.50 s (theory 4.5)
  liveness   period 10s x 3: detection in [20, 30] s, mean 24.98 s (theory 25)
  p = 0.05, k = 3: E[probes to restart] closed form 8420.0, Markov chain 8420.0, Monte Carlo 8316.0
  fleet of 200 pods, liveness every 10 s, p = 1% per probe:
    failureThreshold 1: one false restart every 0.00139 h across the fleet
    failureThreshold 2: one false restart every 0.14 h across the fleet
    failureThreshold 3: one false restart every 14 h across the fleet
```

The closed form, the linear-algebra (`numpy.linalg.solve`) answer and a
2×10⁷-probe Monte Carlo agree. With `k = 1` the fleet restarts a pod every
5 seconds. With `k = 3`, every 14 hours.

### Exercises

1. Probes have `timeoutSeconds: 1` and the process hangs. What is the
   detection-latency distribution now?
2. Generalize `E_k` to probe failures that are Markov-correlated (a
   failure is followed by another with probability `r > p`). Evaluate it
   for `p = 0.01`, `r = 0.5`, `k = 3`.
3. A startupProbe with `periodSeconds: 5, failureThreshold: 30` guards a
   JVM. What is the longest start it tolerates, and why is that better
   than a large `initialDelaySeconds` on liveness?

<details><summary>Answers</summary>

1. Each failed probe now takes the full timeout, but probes are still
   scheduled every `P`. So it is still `(k−1)P + U(0,P)` plus at most one
   timeout, 1 s here.
2. The first failure takes `1/p` probes on average. From there an
   excursion either completes `k−1` more failures (probability
   `r^{k−1}`, taking `Σ_{i<k−1} r^i` probes on average) or resets. Solving
   the renewal equation gives
   `E_k = [1/p + (1 − r^{k−1})/(1 − r)] / r^{k−1}`, which reduces to the
   i.i.d. formula at `r = p`. For `p = 0.01`, `r = 0.5`, `k = 3` it is 406
   probes, against 1.01 × 10⁶ for independent failures (checked against
   the Markov-chain solve). Correlation, not the per-probe rate, sets the
   restart frequency.
3. 150 s. Startup ends at the *first* success, so fast starts are not
   penalized, and liveness keeps its short reaction time afterwards.
</details>

### Test sketch

```python
def test_three_methods_agree():
    assert markov_probes_to_k_failures(.05, 3) == approx(expected_probes_to_k_failures(.05, 3))
    assert monte_carlo_runs(p=.05, k=3, n=2e7) == approx(8420, rel=.05)

def test_readiness_detects_before_liveness():      # lint rule K09
    assert det(readiness) < det(liveness)
```

---

## Chapter 6 — Resources: CFS Bandwidth Control and QoS

### Theory

**Requests become weights.** The kubelet converts a CPU request into
`cpu.shares = max(2, millicores·1024/1000)`. On cgroup v2 the runtime maps
shares to `cpu.weight = 1 + ((shares − 2)·9999)/262142` in integer
arithmetic. Under contention CFS divides CPU in proportion to weight, so
requests are a *proportional-share* contract, a guarantee only when the
node is contended. The integer map quantizes. 10m and 20m both get weight
1, so the 2:1 ratio is lost below about 30m.

**Limits become a quota.** `limits.cpu = L` sets `cpu.max = (L·P, P)` with
period `P = 100 ms`. Within each period the cgroup may consume `Q = L·P`
CPU-ms across *all* its threads, and is throttled for the rest of the
period once it has. Take a burst of `W` CPU-ms on `r` runnable threads
(`r` ≤ cores). If `Q < rP`, it finishes after

```
m = ⌈W/Q⌉ − 1 full throttled periods:
T_wall = m·P + (W − m·Q)/r          (starting at a period boundary)
```

Unthrottled it would take `W/r`. **Parallelism converts into latency.**
Four threads at a 500m limit burn the quota in 12.5 ms and then sit idle
for 87.5 ms. The pod's *average* usage can be far below its limit while
its p99 latency is dominated by throttling. Hence the advice for Go and
Java services: set GOMAXPROCS and the JVM's active processor count from
the limit, not from the node's core count. Some operators drop CPU limits
entirely and rely on requests for fairness. (A kernel bug fixed in 5.4,
expiring per-CPU slices, made this much worse on older nodes.)

**Memory is not compressible.** A CPU overrun costs latency; a memory
overrun is an OOM kill. Hence the QoS classes. *Guaranteed* means every
container has requests equal to limits for cpu and memory. *BestEffort*
means nothing is set. Anything else is *Burstable*. They map to OOM score
adjustments: −997 for Guaranteed, 1000 for BestEffort, and
`min(max(2, 1000 − 1000·memRequest/nodeMemory), 999)` for Burstable, so
the kernel's OOM killer evicts in reverse order of "how much you asked
for".

**The demo's `/work` endpoint is a timer, not a workload.** It spins until
50 ms of *wall-clock* time has passed. So each request takes about 50 ms
however much CPU it gets, and a busy pod burns `min(1 core (GIL), 0.5
limit) = 0.5` core regardless of how many requests it holds. Four
closed-loop workers sprayed at random over `n` pods leave a pod busy with
probability `1 − (1 − 1/n)^4`, so

```
utilization(n) = 0.5 core / 0.1 request · (1 − (1 − 1/n)⁴) = 5 (1 − (1 − 1/n)⁴)
```

This *falls only slowly with `n`*: adding pods spreads the same 4 spinning
threads thinner but never removes them. The HPA's equilibrium
`utilization(n*) = 70%` is at `n* ≈ 27`, beyond `maxReplicas: 10`, so the
live demo always pins the HPA at its ceiling. That makes a good demo of
scale-out, but a CPU-bound handler would let utilization fall as `1/n`.

### Worked examples

`cfs_wall_ms(work, threads, limit, phase)` is an idealized CFS bandwidth
model (no per-CPU slices):

```
[6] CFS quota: throttling turns parallelism into latency
  200 ms of CPU work, period 100 ms; wall time in ms:
   threads   limit 0.5   limit 1.0   limit 2.0   limit 4.0
         1       350.0       200.0       200.0       200.0
         2       325.0       150.0       100.0       100.0
         4       312.5       125.0        50.0        50.0
         8       306.2       112.5        25.0        25.0
  120 ms on 4 threads @ limit 1 (unthrottled 30 ms), over arrival phase: p50 60.0 ms, p99 105.0 ms
```

At a 500m limit, 8 threads finish *barely faster* than 1 (306 vs 350 ms),
against an unthrottled 25 ms. The quota, not the cores, is the bottleneck.

```
[6] requests -> cpu.shares -> cgroup v2 weight (with rounding)
   request  shares  weight
       10m      10       1
       20m      20       1
       50m      51       2
      100m     102       4
      150m     153       6
      250m     256      10
     1000m    1024      39
  web pod QoS: Burstable; oom_score_adj on a 16Gi node: 997
```

```
[6] The /work demo: a wall-clock spin under a CPU limit
  n =  2: utilization 468.8% -> HPA wants ceil(2 x 4.69/0.7) = 14
  n =  3: utilization 401.2% -> HPA wants ceil(3 x 4.01/0.7) = 18
  n =  6: utilization 258.9% -> HPA wants ceil(6 x 2.59/0.7) = 23
  n = 10: utilization 171.9% -> HPA wants ceil(10 x 1.72/0.7) = 25
  equilibrium util(n*) = 70% at n* = 27.0 > maxReplicas 10: the demo pins the HPA at its ceiling
```

### Exercises

1. A pod with limit 1 core averages under 50% utilization, yet reports
   `nr_throttled/nr_periods = 40%`. Construct a workload that does this.
2. Rewrite `/work` so that utilization *does* fall as `1/n` under the load
   generator. What changes in the HPA's equilibrium?
3. Why does Kubernetes not simply set `cpu.max` from the request?

<details><summary>Answers</summary>

1. 8 threads wake every 250 ms and burn 14 ms each (112 ms CPU per
   burst). With `Q = 100 ms`, a burst exhausts the quota after 12.5 ms of
   wall time and stalls until the next period, so the burst takes
   101.5 ms instead of 14 (`cfs_wall_ms(112, 8, 1.0)`). There is one
   throttled period per 2.5 periods, 40%, while the average is
   112/250 = 45% of a core.
2. Burn a fixed amount of CPU (`time.process_time()`) instead of wall
   time. Each request then costs 50 ms of CPU, demand is
   `rate × 50 ms`, and per-pod utilization is `demand/(n·100m)`. With
   closed-loop workers the rate itself depends on latency, but the HPA
   now has an interior equilibrium.
3. Requests are a scheduling and fair-share floor. Capping at the request
   would forbid using idle capacity, which is the whole point of
   Burstable.
</details>

### Test sketch

```python
def test_cfs_single_thread():   assert cfs_wall_ms(200, 1, .5) == 350
def test_cfs_parallel_burst():  assert cfs_wall_ms(200, 4, .5) == 312.5
def test_no_throttle_with_headroom(): assert cfs_wall_ms(200, 4, 4.0) == 50

def test_weight_quantization():
    assert shares_to_weight(millicpu_to_shares(10)) == shares_to_weight(millicpu_to_shares(20)) == 1

def test_qos_of_course_pod():
    assert qos_class(containers_of("web")) == "Burstable"
```

---

## Chapter 7 — Configuration and Secrets: Config as Content

### Theory

**Configuration should be content-addressed.** A Deployment rolls out when
its *pod template* changes. The Deployment controller hashes the template
into the ReplicaSet's `pod-template-hash` label. Editing a ConfigMap
consumed through `envFrom` changes nothing in the template, so nothing
rolls. The standard fix (Helm's `checksum/config` annotation, Kustomize's
`configMapGenerator` name suffixes) places a hash of the config's
*canonical form* into the template. Then template change ⟺ config change.
Canonicalization (sorted keys, fixed separators) matters: the hash must
be a function of the *content*, not of how a tool serialized it, or every
apply looks like a change.

**Precedence is an ordered union.** The effective environment is the
`envFrom` sources applied in order, then `env` entries applied on top.
`kubectl set env VERSION=2.0` (the course's `rollout-demo`) adds an `env`
entry, which from then on *shadows* the ConfigMap's `VERSION`. Editing
the ConfigMap afterwards silently does nothing for that key, a classic
"why didn't my config change apply?".

**base64 has zero secrecy.** Shannon's perfect-secrecy theorem requires
key entropy at least the message entropy. base64 has no key, so the
mutual information between the encoding and the plaintext is the full
plaintext entropy. It exists to carry bytes through YAML and costs exactly
`4⌈n/3⌉` characters. Confidentiality has to come from elsewhere: RBAC on
`get secret`, encryption at rest (envelope encryption with a KMS key; the
DevSecOps course derives it), and short-lived credentials.

### Worked example

```
[7] Config checksums, env precedence, and base64
  checksum/config = 120bbcc5d2be435d (reordered keys: 120bbcc5d2be435d, VERSION=1.1: 6ac9367e835eda64)
  VERSION from envFrom: 1.0; after `set env VERSION=2.0`: 2.0 (env beats envFrom)
  Secret .data value: ZGVtby10b2tlbi1ub3QtYS1yZWFsLXNlY3JldA== -> decodes to 'demo-token-not-a-real-secret' with no key at all
```

`resolve_env()` lives in `tools/manifest_lint.py`, where rule K11 uses it
to find `DRAIN_SECONDS` for the grace-period check.

### Exercises

1. Two ConfigMaps in `envFrom` both define `GREETING`. Which wins?
2. Why does a ConfigMap mounted as a *volume* update in place, but one
   mounted with `subPath` does not?
3. Design a rollout that changes config and image atomically, and say
   which hash makes that atomic.

<details><summary>Answers</summary>

1. The later entry in the `envFrom` list. An explicit `env` entry beats
   both.
2. Volume mounts are a symlinked directory the kubelet swaps atomically
   (`..data` → new timestamped dir). A `subPath` bind-mounts one file
   inode, which the swap never touches.
3. Put both in the pod template, the image tag plus a `checksum/config`
   annotation (or a hashed ConfigMap name). The `pod-template-hash` then
   covers both, and one ReplicaSet transition carries both changes.
</details>

### Test sketch

```python
def test_checksum_is_canonical():
    assert config_checksum({"a": 1, "b": 2}) == config_checksum({"b": 2, "a": 1})

def test_env_shadows_envfrom():
    c = container(envFrom=[cm(VERSION="1.0")], env=[{"name": "VERSION", "value": "2.0"}])
    assert resolve_env(bundle, c, ns)["VERSION"] == "2.0"
```

---

## Chapter 8 — Rolling Updates: Fencepost Arithmetic

### Theory

The Deployment controller works within two fenceposts, resolved against
`replicas = R`:

```
surge = ⌈maxSurge·R⌉   (percent rounds UP — favours progress)
unav  = ⌊maxUnavailable·R⌋  (percent rounds DOWN — favours availability)
if surge == unav == 0: unav = 1      (only reachable by rounding)
```

Each sync scales the new ReplicaSet up to `min(R + surge − total, R − new)`
and the old one down by `available − (R − unav)`. Two invariants hold at
every instant, and the simulator asserts them on every tick:

```
total pods ≤ R + surge          available pods ≥ R − unav
```

Progress needs `surge + unav ≥ 1` (validation rejects explicit 0/0). Each
"wave" replaces up to `surge + unav` pods and costs one pod start-and-ready
time, so the duration is `≈ ⌈R/(surge + unav)⌉ × (start + ready)`. The
trade-off is a triangle of speed, capacity and peak cost. `maxUnavailable:
0` buys constant capacity (Chapter 4's cliff) at the cost of speed and of
`surge` extra pods of quota (Chapter 3). `maxSurge: 100%` is blue/green in
one wave at double the cost.

### Worked example

`rollout(R, maxSurge, maxUnavailable, ready_ticks=2)` models the
controller and asserts both invariants on every tick:

```
[8] Fenceposts: rounding, bounds, and rollout duration
  replicas maxSurge maxUnav ->surge ->unav peak pods min avail ticks
         3        1       0       1      0         4         3     8
         3        0       1       0      1         3         2     9
         3        1       1       1      1         4         2     5
        10      25%     25%       3      2        13         8     6
        10       0%     10%       0      1        10         9    30
        10     100%       0      10      0        20        10     2
         4      10%     10%       1      0         5         4    11
```

The course's `1/0` strategy (first row) never drops below 3 available. In
the last row, 10% of 4 rounds to surge 1 (up) and unavailable 0 (down):
rounding silently turns a symmetric spec into the zero-downtime strategy.

### Exercises

1. Prove the availability invariant: the old ReplicaSet is never scaled
   below what keeps `available ≥ R − unav`.
2. With the HPA changing `R` mid-rollout, which ReplicaSet absorbs the
   change? (Look up "proportional scaling".)
3. Estimate the wall-clock duration of the course's rollout with
   `READY_DELAY_SECONDS=2`, readiness period 3 s, and image already
   present.

<details><summary>Answers</summary>

1. The scale-down amount is `max(0, available − (R − unav))`, computed
   from *ready* pods only. Unready new pods contribute nothing, so the
   post-condition holds by construction. Old pods that die on their own
   are the only exception, and they are a disruption the controller did
   not cause.
2. Both, in proportion to their sizes, bounded by `R + surge`. The
   controller distributes the delta so that no single version absorbs the
   whole change.
3. Each wave is about `2 s + ≤3 s` (first passing probe) plus endpoint
   propagation, roughly 5–6 s per wave. That is 3 waves, about 15–20 s,
   plus 6 s of preStop + drain on each old pod, which overlaps with the
   next wave.
</details>

### Test sketch

```python
@pytest.mark.parametrize("R,ms,mu", [(3,1,0), (10,"25%","25%"), (4,"10%","10%")])
def test_rollout_invariants(R, ms, mu):
    surge, unav, hist = rollout(R, ms, mu)          # asserts per tick inside
    assert max(h.total for h in hist) <= R + surge
    assert min(h.available for h in hist) >= R - unav

def test_rounding():
    assert resolve_fenceposts("25%", "25%", 10) == (3, 2)
    assert resolve_fenceposts("0%", "0%", 10) == (0, 1)
```

---

## Chapter 9 — Autoscaling: the HPA as a Sampled-Data Controller

### Theory

**The algorithm.** Every 15 s (`--horizontal-pod-autoscaler-sync-period`)
the HPA computes, per metric,

```
ratio   = current_utilization / target          (utilization of the REQUEST)
desired = current          if |ratio − 1| ≤ tolerance (default 0.1)
          ⌈ratio · current⌉ otherwise
```

Then it applies, in order: **stabilization**, the *max* of the
recommendations recorded in the scale-down window and the *min* of those
in the scale-up window; **rate policies** such as "at most +100% per 30 s"
or "at most −1 pod per 60 s", measured from the replica count at the
start of each policy's period; and the `[minReplicas, maxReplicas]` clamp.
For CPU it also treats **not-yet-ready pods as using 0%** when the ratio
says scale up.

**The ratio rule is deadbeat.** Unsaturated pods share a total CPU demand
`𝒟` (millicores), so per-pod utilization is `u = 𝒟/(n·r)`. That is
conservation: summed usage equals demand whatever `n` is. In log
coordinates `x = ln n`,

```
x_{k+1} = x_k + ln(u_k/u*) = x_k + (x* − x_k) = x*
```

The ratio rule inverts the plant exactly. It converges in one step, and
with `ceil` it lands on `⌈𝒟/(r u*)⌉`. The HPA is really an *estimator* of
`𝒟`.

**Delay makes it oscillate.** If the measurement reflects the pod count
`d` syncs ago (pods not ready yet, metrics lag), then
`x_{k+1} = x_k + x* − x_{k−d}`. With a gain `K` (a fractional step),
`e_{k+1} = e_k − K e_{k−d}`, with characteristic polynomial
`z^{d+1} − z^d + K`. The Jury/Schur–Cohn criterion gives stability iff

```
0 < K < 2 sin(π / (2(2d + 1)))      d=0: 2,  d=1: 1,  d=2: 0.618,  d=3: 0.445
```

At `d = 1, K = 1` the roots are `e^{±iπ/3}`, exactly on the unit circle: a
sustained oscillation with period `2π/(π/3) = 6` syncs. The HPA's
"unready pods count as 0" rule removes the delay. It divides the
(conserved) usage by *all* pods, including the ones it just created, so
the measurement is `𝒟/n_current` with no dependence on `n_{k−d}`. That is
a Smith predictor, the same trick as the ReplicaSet's expectations in
Chapter 1.

**Nonlinear elements, each with a signal-processing name.**

| HPA feature | Control / DSP element | Effect |
|---|---|---|
| tolerance 0.1 | dead zone | removes chatter from noise; creates a steady-state error band of ±10% |
| scale-down stabilization window | running **max** filter (rank-order filter) | peak-hold envelope follower: instant attack, slow release, exactly an audio compressor's detector |
| rate policies | slew-rate limiter | bounds `|Δn|/Δt`; turns steps into ramps |
| `ceil` | quantizer | integer actuator; limit cycles of ±1 without a dead zone |
| sync period 15 s | sampler | Nyquist frequency 1/30 Hz; anything faster *aliases* |
| metrics-server window | box-car pre-filter | `|H(f)| = |sinc(π f W)|`, the anti-aliasing filter |

**Sampling.** A load cycle at frequency `f` sampled every `T_s` appears
at `|f − k/T_s|`. A 16 s cycle sampled every 15 s shows up as a phantom
240 s cycle, and the HPA dutifully chases it. Averaging over the window
`W = T_s` multiplies by `sinc(π f W)`, which has its first zero exactly
at the sampling frequency. Near it, at 1/16 Hz, the gain is 0.066. In
practice metrics-server's averaging window is what keeps the HPA from
chasing request-rate harmonics. KEDA or RPS-based triggers sample a
different signal but obey the same theorem.

### Worked examples

Linear stability, critical gain found by bisection on the spectral radius
of `numpy.roots`:

```
[9] Linearized loop: the ratio rule is deadbeat; delay destabilizes
   delay d  rho(K=1)  critical K*  2sin(pi/(2(2d+1)))
         0    0.0000       2.0000              2.0000
         1    1.0000       1.0000              1.0000
         2    1.1510       0.6180              0.6180
         3    1.1838       0.4450              0.4450
  d = 1, K = 1: roots 0.500+0.866j, 0.500-0.866j: |z| = 1, oscillation period 6.0 syncs
```

The nonlinear simulator `hpa_run` puts an `Autoscaler` (abstract
`decide()`) against a plant with pod start-up, a metrics lag and CPU
limits. `KubeHPA` implements tolerance, unready-as-zero, both
stabilization windows and the rate policies. `manifest_hpa()` reads its
parameters straight out of `manifests/04-hpa.yaml`. First the clean
experiment: no noise, a step to 600m, pods ready after 1 sync, metrics 1
sync late (`d = 1`, `K = 1`):

```
[9] Noise-free step: the delay oscillation, and its cure
  naive ratio       9 39 38  9  3  3  9 26 25  9  4  4  9 20 20  9  4  4  9 20 20  9  4  4
  unready-as-zero   9  9  9  9  9  9  9  9  9  9  9  9  9  9  9  9  9  9  9  9  9  9  9  9
  naive limit cycle period: 6 syncs (linear theory, d = 1, K = 1: 6)
```

The predicted period-6 limit cycle appears in the full nonlinear system.
The Smith-predictor variant sits at `⌈600/70⌉ = 9` from the first sync.
Next, a realistic profile with 8% noise, 45 s start-up, adding one feature
at a time:

```
[9] Nonlinear HPA simulation: oscillation vs damping
  demand 150m -> 600m (t=2 min) -> 150m (t=20 min), 8% noise; pods ready 45 s after creation; metric lag 15 s
  controller           changes reversals  peak  pod-min hot syncs
  naive ratio               95        38    10      242         4
  + unready-as-zero         46        32    10      225         4
  + 10% tolerance           38        30    10      221         4
  manifest behavior         13         3    10      260         5
  naive ratio        345543223XXXX9XXXXX99998XXXX888999X9999999XX9889XXXXX9889XXXX9879XXXX99998889XXXX322345543223456
  manifest behavior  222233333668XXXXXXXXXXXXXXXXXXXXXXXXX999999999999999999999999999XXXXXXXXXX9999999999999988887777
```

(The sparklines show replicas per sync, `X` = 10.) The manifest's
behavior cuts replica changes 95 → 13 and direction reversals 38 → 3. The
price is visible too: 260 pod-minutes against 221, because the max-filter
holds capacity after peaks. That is the "brief overprovisioning"
DOCUMENTATION accepts as cheaper than flapping. The remaining reversals
occur where 2σ noise (16%) pokes outside the 10% dead band.

Aliasing, with a deadbeat controller and two measurement filters:

```
[9] Sampling: a 16 s load cycle aliases to a 240 s phantom
  point sample      : replica std 3.04, dominant period 240 s
  15 s box-car mean : replica std 0.00, constant at 9
  alias |1/15 - 1/16|^-1 = 240 s; box-car gain at 1/16 Hz = |sinc| = 0.066
```

### Exercises

1. Derive the critical gain `2 sin(π/(2(2d+1)))` by putting `z = e^{iω}`
   into `z^{d+1} − z^d + K = 0`.
2. Why does the scale-*up* window default to 0 but the scale-*down* window
   to 300 s? Relate it to the cost asymmetry and to the envelope-follower
   picture.
3. The HPA targets 70% CPU and the service's latency SLO breaks at 85%.
   Using the tolerance band, what is the worst steady-state utilization
   the HPA will tolerate without acting? Is 70% a safe target?
4. You switch the metric to RPS sampled from an ingress every 15 s, and
   the traffic has a strong 10 s periodicity from a batch client. What
   happens, and what is the fix?

<details><summary>Answers</summary>

1. On the boundary `|z| = 1`: `K = z^d(1 − z)`. Taking moduli,
   `K = |1 − e^{iω}| = 2 sin(ω/2)`. The phase condition
   `dω + (π − ω)/2 ≡ 0 (mod 2π)` gives the smallest root
   `ω = π/(2d+1)`, so `K* = 2 sin(π/(2(2d+1)))`.
2. Under-provisioning costs users immediately, while over-provisioning
   costs money slowly. A max-filter on the way down is a peak-hold:
   follow rises instantly, decay only after the envelope has stayed low
   for the whole window. Flapping, by contrast, pays pod start-up costs
   repeatedly.
3. `70% × 1.1 = 77%` with the dead band, plus the measurement lag during a
   ramp. At a 77% steady state, a 10% traffic step during the 45 s
   start-up lands at ~85%. The target is marginal, and 60–65% would be
   safer.
4. 10 s is faster than the 30 s Nyquist period. It aliases to
   `|1/10 − 1/15|^{-1} = 30 s` and the HPA oscillates at a phantom 30 s.
   Pre-filter before sampling. A 15 s box-car only attenuates 0.1 Hz to
   `|sinc(1.5π)| = 0.21`, but a 30 s box-car has zeros at every multiple
   of 1/30 Hz, 0.1 Hz included, and removes it.
</details>

### Test sketch

```python
@pytest.mark.parametrize("d", range(4))
def test_jury_bound(d):
    assert critical_gain(d) == approx(2 * sin(pi / (2 * (2*d + 1))), abs=1e-4)

def test_period_six_limit_cycle():
    reps = replicas(hpa_run(NaiveRatio(hi=50), [600.]*40, startup=15, lag=1))
    assert period(reps[-18:]) == 6

def test_smith_predictor_settles():
    reps = replicas(hpa_run(KubeHPA("uz", tolerance=0, hi=50), [600.]*40, startup=15, lag=1))
    assert reps[-12:] == [9] * 12

def test_manifest_behavior_damps():
    m = hpa_metrics(hpa_run(manifest_hpa(), noisy_step_profile(seed=9)))
    assert m["reversals"] <= 4
```

---

## Chapter 10 — Surviving Disruption: Availability, Budgets, Extreme Values

### Theory

**k-of-n availability.** With independent replicas each up with
probability `a`, a service that needs `k` of `n` up is available with
probability

```
A(k, n, a) = Σ_{i≥k} C(n,i) a^i (1−a)^{n−i},      nines = −log₁₀(1 − A)
```

Redundancy multiplies nines when `k = 1`: `1 − (1−a)^n`. It helps far
less when capacity needs most replicas. 2-of-3 at `a = 0.995` gives 4.13
nines, not 6.9.

**Correlation dominates.** If all replicas share a node with availability
`a_node`, then `A ≤ a_node`, whatever `n` is. Topology spread exists to
make the independence assumption *true*. The same reasoning condemns
dependency checks in liveness probes (Chapter 5), which re-correlate
failures that spread had decorrelated.

**PodDisruptionBudget arithmetic.** The disruption controller publishes
`disruptionsAllowed = currentHealthy − desiredHealthy`, where
`desiredHealthy` is `minAvailable` or `expected − maxUnavailable`, with
percentages rounded **up**. The eviction API refuses evictions when it is
0. A budget is **unsatisfiable at a scale** when
`desiredHealthy ≥ expected`. For a `minAvailable: m` PDB that happens
whenever replicas drop to `m`, and an HPA's `minReplicas` is precisely
where replicas drop to. `maxUnavailable: 1` is scale-invariant. This is
the bug Chapter 12's checker found in this course's original manifests.

**The preStop race is an extreme-value problem.** When a pod is deleted,
each of `N` nodes removes it from its proxy rules after an independent
delay `X_i`. The pod must keep serving until *all* have done so, so the
relevant quantity is `max_i X_i`. For `X = d₀ + Exp(τ)`,

```
P(max X > s) = 1 − (1 − e^{−(s−d₀)/τ})^N   ⇒   s(ε) ≈ d₀ + τ ln(N/ε)
```

That is the Gumbel location `τ ln N` plus a safety term `τ ln(1/ε)`.
**The required preStop grows logarithmically with cluster size.** A sleep
tuned on a 3-node kind cluster is too short on 3000 nodes. The app's own
drain (it keeps serving after SIGTERM) adds to the preStop, which is why
the course has both.

### Worked examples

```
[10] k-of-n availability, nines, and correlated placement
  per-replica availability 0.995
    n  need k   availability  nines
    1       1    0.995000000   2.30
    2       1    0.999975000   4.60
    3       1    0.999999875   6.90
    3       2    0.999925250   4.13
    5       3    0.999998759   5.91
  3 replicas, node 0.999, pod 0.999: all on one node 3.00 nines; spread over 3 nodes 8.10 nines
```

`drain()` simulates `kubectl drain` through the eviction API, using the same
`pdb_disruptions_allowed()` function as lint rule K07:

```
[10] Draining a node under different PodDisruptionBudgets
  case                         drain done at  min healthy
  4 pods, no PDB                         0 s            2
  4 pods, maxUnavailable 1              20 s            3
  2 pods, minAvailable 2             BLOCKED            2
  2 pods, maxUnavailable 1               0 s            1
  4 pods, minAvailable 50%               0 s            2
```

The third row is the course's original PDB at the HPA floor.

```
[10] preStop sizing as extreme-value statistics
  endpoint propagation per node ~ 0.2 s + Exp(mean 0.4 s); target risk 0.001
   nodes   risk @3s   risk @6s  s needed  d0+tau ln(N/eps)
       3   2.73e-03   1.51e-06      3.40              3.40
      30   2.70e-02   1.51e-05      4.32              4.32
     300   2.39e-01   1.51e-04      5.24              5.24
    3000   9.35e-01   1.51e-03      6.17              6.17
  Monte Carlo, 300 nodes, s = 2.5 s: 0.6161 vs theory 0.6157
```

(The delay distribution is illustrative. The *scaling law* is the point.)
The 6 s column is the course's preStop 3 s + `DRAIN_SECONDS` 3 s.

### Exercises

1. A service needs 3 of 5 replicas. Which buys more nines from
   `a = 0.99`: a 6th replica or raising `a` to 0.995?
2. A PDB has `minAvailable: 50%` and the Deployment has 3 replicas. How
   many evictions are allowed at once?
3. Use the Gumbel distribution to give the *median* of `max X_i` for
   `N = 300` in the model above.
4. Why can a PDB not protect against node *failures*?

<details><summary>Answers</summary>

1. `A(3,5,.99)` is 5.01 nines. A sixth replica gives `A(3,6,.99)`, 6.83
   nines (+1.8). Better replicas give `A(3,5,.995)`, 5.91 nines (+0.9).
   Here redundancy beats quality.
2. `desiredHealthy = ⌈1.5⌉ = 2`, so 1 eviction is allowed.
3. Median of Gumbel(`μ = d₀ + τ ln N`, `β = τ`) is `μ − β ln ln 2`, which
   is `0.2 + 0.4(5.70 + 0.37) = 2.63` s. The exact median, solving
   `(1 − e^{−(s−d₀)/τ})^N = ½`, is also 2.63 s.
4. PDBs gate the *eviction API*, which is voluntary. A crashed node
   evicts nothing; its pods simply stop. Only replicas and spread help
   there.
</details>

### Test sketch

```python
def test_k_of_n(): assert nines(k_of_n(2, 3, .995)) == approx(4.13, abs=.01)

def test_pdb_blocks_at_floor():
    assert drain({"A": 1, "B": 1}, {"minAvailable": 2})[0] is None
    assert drain({"A": 1, "B": 1}, {"maxUnavailable": 1})[0] == 0

def test_prestop_scaling_law():
    for n in (3, 30, 300, 3000):
        assert needed(n) == approx(d0 + tau * log(n / eps), rel=.01)
```

---

## Chapter 11 — Ingress: Path Algebra and Canary Statistics

### Theory

**Path matching is a small algebra.** `Exact` matches the whole path.
`Prefix` matches element-wise on `/` boundaries, so `/foo` matches
`/foo`, `/foo/` and `/foo/bar` but **not** `/foobar`. Among the matches
the longest path wins, and `Exact` beats `Prefix` at equal length. The
`ImplementationSpecific` type escapes the algebra (nginx regexes), which
is why portable manifests avoid it. The Gateway API's `HTTPRoute` makes
the precedence rules explicit and adds header and query matches.

**A canary is a hypothesis test.** Send weight `w` of `λ` requests to the
new version. Is its error rate `p₁` worse than the baseline `p₀`? The
baseline is measured on the other `(1−w)λ` traffic, so treat it as known.
A one-sided test at level `α` with power `1−β` needs

```
n ≈ [ (z_α √(p₀(1−p₀)) + z_β √(p₁(1−p₁))) / (p₁ − p₀) ]²   canary requests
```

and takes `n/(wλ)` seconds. Two consequences follow. First, the **number
of users exposed to the bad version, `n·p₁`, is independent of `w`**:
weight buys *time*, not safety. Second, at small `p` the counts are in the
Poisson regime, where the normal approximation is optimistic. Use the
exact binomial test, or a sequential test (Wald's SPRT) that stops early
when the evidence is strong.

### Worked examples

```
[11] Ingress path matching semantics
  /              -> web
  /foo           -> foo
  /foo/          -> foo
  /foobar        -> web
  /foo/bar       -> bar-exact
  /foo/bar/      -> bar
  /foo/bar/baz   -> bar
  /foo/barn      -> foo
```

```
[11] Canary analysis: requests needed, and why weight buys time
  baseline error 0.1%, regression to 0.5%, alpha 0.05, power 0.8
  normal approximation: n = 775; exact binomial: n = 1110 (reject if >= 4 errors; real alpha 0.026, power 0.805)
  weight   1%:    1110 s at 100 rps, expected canary errors 5.5 (independent of weight)
  weight   5%:     222 s at 100 rps, expected canary errors 5.5 (independent of weight)
  weight  20%:      56 s at 100 rps, expected canary errors 5.5 (independent of weight)
```

The normal approximation under-sizes the test by 30%. A canary run for
775 requests would have only about 60% power, not 80%.

### Exercises

1. Why does `/foo/` (trailing slash) as a `Prefix` path match `/foo`?
2. With `w = 5%` and `λ = 100` rps, how long until a latency regression
   from p99 = 200 ms to p99 = 300 ms is detectable? (Hint: the event
   "slower than 200 ms" is Bernoulli with `p₀ = 1%`.)
3. Sketch an SPRT for the canary and its expected sample size under `H₁`.

<details><summary>Answers</summary>

1. Prefix matching compares path *elements* after splitting on `/`, so the
   trailing slash is ignored (`/foo/` ≡ `/foo` as a prefix).
2. Under the new version, `P(>200 ms)` rises to something like 5–10%. With
   `p₀ = 0.01` and `p₁ = 0.05`, the normal formula gives `n ≈ 76`, about
   15 s at 5 rps. Tail-latency regressions are detected far faster than
   rare-error ones because the effect size is larger.
3. Accumulate `Λ = Σ log(p₁^{x}(1−p₁)^{1−x} / p₀^{x}(1−p₀)^{1−x})`. Stop
   when it rises above `ln((1−β)/α)` (reject) or falls below
   `ln(β/(1−α))` (accept). Wald's approximation gives
   `E₁[N] = [(1−β) ln((1−β)/α) + β ln(β/(1−α))] / KL(p₁‖p₀)`. With
   `KL = 0.00406` nats per request that is about 470 requests, against
   1110 for the fixed-n exact test.
</details>

### Test sketch

```python
@pytest.mark.parametrize("req,backend", [("/foobar", "web"), ("/foo/bar", "bar-exact"), ("/foo/barn", "foo")])
def test_path_semantics(req, backend):
    assert ingress_match(PATHS, req) == backend

def test_exact_canary_test_meets_spec():
    n, c = exact_canary_size(p0=.001, p1=.005, alpha=.05, power=.8)
    assert binom_sf(c, n, .001) <= .05 and binom_sf(c, n, .005) >= .8
```

---

## Chapter 12 — The Production Playbook: Static Analysis of Manifests

### Theory

**Shape vs meaning.** kubeconform checks each object against its OpenAPI
schema, a *local*, per-object property. Most production incidents in this
course are *relational*. Does the Service select the Deployment? Does the
PDB admit an eviction at the HPA floor? Does the grace period cover preStop
plus drain? Do HPA max plus surge plus Jobs fit the quota? Answering these
means joining objects (a graph whose edges are selectors and name
references) and doing arithmetic over the join.

**Design.** [`tools/manifest_lint.py`](tools/manifest_lint.py) has one
abstract `Rule.check(bundle) → findings` interface and 16 concrete rules
(K01–K16). A `Bundle` indexes all objects for the joins. Rules are pure
functions of the bundle, so they compose, can be run in any order, and
are cheap. Cost is `O(R·N)` for per-object rules and `O(R·N²)` for naive
joins; at manifest scale that is negligible, and indexing by kind keeps
it near-linear. Several rules reuse the *same functions as the simulators*:
`resolve_fenceposts` (Chapter 8), `pdb_disruptions_allowed` (Chapter 10),
`resolve_env` (Chapter 7), `quota_usage` (Chapter 3). The arithmetic is
written once and tested twice.

**Soundness and completeness.** A rule can have false positives (flags a
safe config) or false negatives (misses an unsafe one). ERROR rules should
be sound for the property they claim, since a false ERROR teaches people to
ignore the gate. Heuristics are WARN. K09's "liveness reacts before
readiness" is a WARN because a deliberately slow readiness can be valid.

**Testing the tester: mutation testing.** A rule that never fires is
indistinguishable from no rule. For each rule we write a *mutation*, a
minimal edit to a copy of the real manifests that must trigger it, and
assert that it does. Rule coverage is then measurable (16/16 here).
Mutations also expose *coupled* rules: dropping the CPU request fires
K06, K10 and K12, because one fact feeds three properties.

**What the checker found.** On the original manifests, K07 failed:

```
ERROR K07  PodDisruptionBudget/web: allows 0 disruptions when Deployment/web is at its floor of 2 replicas: node drains block forever
```

`minAvailable: 2` with `minReplicas: 2` is exactly the "PDB equal to
replica count" wound DOCUMENTATION warns about. It is hidden because
`replicas: 3` in the Deployment *looks* safe until the HPA takes over.
The fix (now in `05-pdb.yaml`) is `maxUnavailable: 1`, which is valid at
every scale.

### Worked examples

```
[12] Lint the manifests, then mutation-test every rule
  manifests/: 10 objects, 0 errors, 1 warnings (pyyaml loader)
    WARN  K14  Job/loadgen: [loadgen] missing runAsNonRoot, allowPrivilegeEscalation, readOnlyRootFilesystem, capabilities.drop ALL
  mutation drop ConfigMap name                  -> K01, K13
  mutation Service in another namespace         -> K02, K05
  mutation typo in template label               -> K03, K04, K07
  mutation Service targetPort typo              -> K04
  mutation Ingress points at port 'https'       -> K05
  mutation no CPU request                       -> K06, K10, K12
  mutation the original PDB: minAvailable 2     -> K07
  mutation maxSurge 0 and maxUnavailable 0      -> K08
  mutation no liveness probe                    -> K09
  mutation memory request above limit           -> K10, K12
  mutation DRAIN_SECONDS 40 > grace 30          -> K11
  mutation HPA maxReplicas 40                   -> K12
  mutation secretKeyRef to a missing key        -> K13
  mutation allowPrivilegeEscalation: true       -> K14
  mutation image :latest                        -> K15
  mutation Job without a deadline               -> K16
  rule coverage: 16/16

[12] The stdlib YAML fallback agrees with PyYAML
  8 files, 10 documents parsed; identical to PyYAML
```

The remaining warning is honest. The busybox load generator runs as root
with a writable filesystem. It is a test tool, but the DevSecOps course
would block it.

`tools/miniyaml.py` parses the YAML subset the manifests use (block and
flow collections, quoted scalars, folded and literal block scalars with
chomping). `miniyaml.load_all()` prefers PyYAML when it is importable, and
the example above proves both parsers agree on every manifest.

### Exercises

1. Add a rule K17: "every Deployment with an HPA must not set `replicas`
   in Git", since GitOps re-applying `replicas` fights the HPA. Write its
   mutation.
2. K12 assumes all workloads peak simultaneously. Is it sound? Is it
   complete?
3. Which of K01–K16 could be expressed as a single-object CEL
   `ValidatingAdmissionPolicy`, and which need cross-object context?

<details><summary>Answers</summary>

1. `for d in Deployments: if hpa_for(d) and "replicas" in d["spec"]:
   yield WARN`. The mutation is a no-op on these manifests, since
   `replicas: 3` is present, so the rule fires on the clean bundle. Either
   remove `replicas` from `02-deployment.yaml` or make the rule a WARN
   with a documented exemption.
2. It is sound for "can the worst case be admitted", because simultaneous
   peaks are an upper bound. It is not complete for "will it ever fail":
   it may flag combinations that never co-occur. That is the right bias
   for a capacity gate.
3. Single-object: K01, K03, K08, K09, K10, K14, K15, K16. Cross-object: K02, K04,
   K05, K06, K07, K11, K12, K13. Admission sees one object at a time,
   which is why CI-side static analysis complements admission rather than
   duplicating it.
</details>

### Test sketch

```python
def test_clean_manifests_have_no_errors():
    assert not [f for f in lint(Bundle.from_paths(["manifests"])) if f.severity == ERROR]

@pytest.mark.parametrize("rule,mutate", MUTATIONS)
def test_every_rule_fires_on_its_mutation(rule, mutate):
    b = clean_bundle(); mutate(b)
    assert rule in {f.rule for f in lint(b)}

def test_miniyaml_matches_pyyaml():
    for f in glob("manifests/*.yaml"):
        assert miniyaml.safe_load_all(read(f)) == list(yaml.safe_load_all(read(f)))
```

CI wiring: `make lint` and `make theory` join `make validate` in the
pipeline. All three run without a cluster.

---

## Further reading

- K. J. Åström and R. M. Murray, *Feedback Systems: An Introduction for
  Scientists and Engineers* (2008). Loops, delay, stability margins.
- J. L. Hellerstein, Y. Diao, S. Parekh, D. M. Tilbury, *Feedback Control
  of Computing Systems* (2004). Control theory applied to servers.
- O. J. M. Smith, "Closer control of loops with dead time", *Chemical
  Engineering Progress* (1957). The Smith predictor.
- E. I. Jury, *Theory and Application of the z-Transform Method* (1964).
- G. F. Franklin, J. D. Powell, M. L. Workman, *Digital Control of Dynamic
  Systems* (3rd ed., 1998). Sampled-data control, quantization.
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*
  (3rd ed., 2010). Sampling, aliasing, rank-order filters.
- L. Kleinrock, *Queueing Systems, Volume 1: Theory* (1975).
- M. Harchol-Balter, *Performance Modeling and Design of Computer
  Systems: Queueing Theory in Action* (2013).
- J. D. C. Little, "A proof for the queuing formula L = λW", *Operations
  Research* (1961).
- W. Feller, *An Introduction to Probability Theory and Its Applications,
  Vol. II* (2nd ed., 1971). Renewal theory, the inspection paradox.
- M. Mitzenmacher, "The power of two choices in randomized load
  balancing", *IEEE Trans. Parallel and Distributed Systems* (2001).
- Y. Azar, A. Z. Broder, A. R. Karlin, E. Upfal, "Balanced allocations",
  *SIAM Journal on Computing* (1999).
- D. Karger et al., "Consistent hashing and random trees", *STOC* (1997).
- D. G. Thaler and C. V. Ravishankar, "Using name-based mappings to
  increase hit rates", *IEEE/ACM Trans. Networking* (1998). Rendezvous
  hashing.
- J. Lamping and E. Veach, "A fast, minimal memory, consistent hash
  algorithm" (2014).
- D. E. Eisenbud et al., "Maglev: A fast and reliable software network
  load balancer", *NSDI* (2016).
- J. Dean and L. A. Barroso, "The tail at scale", *Communications of the
  ACM* (2013).
- P. Turner, B. B. Rao, N. Rao, "CPU bandwidth control for CFS",
  *Linux Symposium* (2010).
- E. G. Coffman, M. R. Garey, D. S. Johnson, "Approximation algorithms
  for bin packing: a survey" (1996).
- E. J. Gumbel, *Statistics of Extremes* (1958).
- A. Wald, *Sequential Analysis* (1947).
- R. Kohavi, D. Tang, Y. Xu, *Trustworthy Online Controlled Experiments*
  (2020).
- A. Verma et al., "Large-scale cluster management at Google with Borg",
  *EuroSys* (2015).
- B. Burns, B. Grant, D. Oppenheimer, E. Brewer, J. Wilkes, "Borg, Omega,
  and Kubernetes", *ACM Queue* (2016).
- B. Beyer, C. Jones, J. Petoff, N. R. Murphy (eds.), *Site Reliability
  Engineering* (2016).
