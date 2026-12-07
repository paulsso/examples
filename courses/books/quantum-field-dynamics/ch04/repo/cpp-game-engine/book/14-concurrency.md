# Chapter 14 — Concurrency: A Job System

Every machine that runs a modern game has several cores; the book's
machine has four. A 60 Hz frame has a budget of `1000/60 ≈ 16.7` ms, and
an engine that runs physics, animation, particles and asset streaming on
one core leaves three quarters of the processor idle while it overruns
that budget. The standard answer is a *job system*: a fixed set of
*worker threads* that take short tasks (*jobs*) from a queue and run them.
The physics step becomes a few dozen jobs, one per batch of bodies; a
texture decode becomes one job that finishes whenever it finishes. The
course's `ThreadPool` in `main.cpp` is such a system in under ninety lines,
and `demo_job_system` uses it for a parallel sum and a shared counter.

Concurrency is also the part of C++ where "it ran fine" proves least. Two
threads that touch the same memory without synchronization produce a
*data race*, which is undefined behaviour, and a racy program can pass
every test for months. The chapter therefore puts the rules before the
code: threads, data races (C++20 [intro.races]), atomics and the
`memory_order` arguments, mutexes and condition variables. Then it takes
`ThreadPool` apart line by line, and finally it measures what parallelism
buys: Amdahl's law, the memory-bandwidth ceiling that
[Chapter 7](07-memory-performance.md#713-bandwidth-littles-law-and-the-roofline) foreshadowed,
and *false sharing*, in which threads that share no data still fight over
a cache line.

After this chapter you can start and join threads safely, decide between a
mutex and an atomic, choose the weakest memory order that is still correct
and say why, write a predicate wait that is immune to spurious and lost
wakeups, explain every line of a thread pool including its shutdown, split
work into jobs of a sensible size, predict and measure speedups, and pad
data so that threads do not share cache lines. The chapter builds on RAII
([Chapter 2](02-classes-raii.md#24-raii-in-the-engine)), on
`std::function` and moves ([Chapter 4](04-templates-stl.md#433-lambdas-and-function-objects),
[Chapter 6](06-move-semantics.md)) and on the caches of
[Chapter 7](07-memory-performance.md#71-the-memory-hierarchy). The ECS of
[Chapter 8](08-ecs.md) and the loop of [Chapter 9](09-game-loop.md) are a
job system's natural clients, and
[Chapter 15](15-mini-game.md#1523-iteration-order-and-other-hidden-inputs)
asks whether a multithreaded engine can stay deterministic.

All examples come from `book/examples/ch14.cpp`, which includes the
course's `main.cpp` and checks every number quoted here. It runs under
AddressSanitizer and UndefinedBehaviorSanitizer, which cannot detect data
races, so the program is race-free by construction and racy code appears
only in fragments that are never run. Threaded examples print only
results that do not depend on scheduling. Timings are never printed;
those quoted in the text come from single runs on the book's platform:
x86-64 Linux, GCC 13.3, libstdc++, a 4-core Xeon at 2.1 GHz under KVM.

## 14.1 Threads and the C++ Memory Model

A thread is easy to start and hard to reason about. This sub chapter gives
the vocabulary: thread lifetime, data races, atomics, and the ordering
guarantees that let one thread publish data to another.

### 14.1.1 Threads and Shared Memory

All threads of a process share one address space: the same globals, the
same heap, and each other's stacks if given pointers to them.

#### Why an Engine Needs More Than One Thread

The standard defines a *thread of execution* as "a single flow of control
within a program" (C++20 [intro.multithread]). A program starts with the
thread that runs `main`; `std::thread` (C++20 [thread.thread.class])
starts another, copying a callable and its arguments into the new thread
and running it there. The operating system decides when and where each
thread runs; on four cores, up to four run truly at once.

A single-threaded engine is a kitchen with one cook. Hiring three more
speeds it up only if the work can be divided (four people cannot fry one
egg faster) and only if the cooks do not keep reaching for the same
knife. Those two conditions are the whole of this chapter: *divisible
work* (Amdahl's law, [§14.3.1](14-concurrency.md#1431-speedup-and-its-limits))
and *shared resources* (locks, atomics and cache lines).

The simplest safe division gives every thread its own output slot. Two
threads that write two different `long long` objects never interfere,
because the standard guarantees that distinct *memory locations* can be
updated independently (C++20 [intro.memory], paragraph 4). A memory
location is a scalar object or a run of adjacent bit-fields; two elements
of a `std::vector<long long>` are two locations.

**Example 14.1** (Four threads, four private slots). Four threads each sum
the squares of 100 consecutive integers, thread `t` covering
`100t + 1 … 100t + 100`, and store the result in `partial[t]`. The main
thread joins all four and adds the partials.

```cpp
std::vector<long long> partial(4, 0);
std::vector<std::thread> threads;
for (int t = 0; t < 4; ++t) {
    threads.emplace_back([t, &partial] {
        long long s = 0;
        for (long long k = 100LL * t + 1; k <= 100LL * (t + 1); ++k) s += k * k;
        partial[t] = s;
    });
}
for (std::thread& th : threads) th.join();
```

```text
--- Example 14.1: Four threads, four private slots
partials: 338350 2348350 6358350 12368350
total = 21413400, formula 400*401*801/6 = 21413400
```

The total agrees with `Σk² = n(n+1)(2n+1)/6` for `n = 400`, and each
partial with the difference of that formula at its ends. Three things
make this race-free: each thread writes only its own
element, the lambda captures `t` *by value*, and the main thread reads
`partial` only after `join`. The output is the same however the threads
were scheduled.

#### Joining, Lifetime and `std::jthread`

`join()` blocks until the thread has finished, and it does more than wait:
the completion of the thread *synchronizes with* the return from `join`
(C++20 [thread.thread.member]), so everything the thread wrote is visible
to the caller afterwards. A `std::thread` that represents an unjoined
thread is *joinable*, and destroying it calls `std::terminate`
(C++20 [thread.thread.destr]). Silently joining could hang, and silently
detaching could leave a thread using a destroyed stack frame, so the
standard makes the bug loud.

That rule is a trap in code with early returns or exceptions:

```cpp
void load_level()
{
    std::thread decoder(decode_textures);
    parse_scripts();          // throws: decoder is still joinable
    decoder.join();           // never reached; ~thread calls std::terminate
}
```

The fix is the idea of [§2.2.1](02-classes-raii.md#221-scope-and-destructors):
tie the release of the resource to a destructor. C++20's `std::jthread`
(C++20 [thread.jthread.class]) is a thread whose destructor requests a stop and then joins: the hotel key card
that deactivates when you check out, rather than a key you must remember to
hand back. C's `pthread_t` leaves joining entirely to you; `std::thread`
at least crashes loudly; `std::jthread` does the right thing.

**Example 14.2** (`joinable()` and `std::jthread`). The program reads
`joinable()` on a default-constructed thread, on a running one and after
`join`, reads a value, `answer`, written by the thread, then lets a `std::jthread`
go out of scope.

```cpp
int frames = 0;
{
    std::jthread loader([&frames] { for (int i = 0; i < 3; ++i) ++frames; });
}   // the jthread joins here, in its destructor
```

```text
--- Example 14.2: joinable() and std::jthread
default-constructed: joinable=0; running: joinable=1; after join: joinable=0
value written by the thread, read after join: 42
std::jthread joined in its destructor: frames = 3
```

Reading `answer` and `frames` after the join is not a data race, because
the join makes every write of the thread happen before the read. Reading
them *before* the join would be one.

#### Exercises

**Exercise 14.1.** Find the bug and fix it in two different ways.

```cpp
void spawn_and_return() { std::thread t([] { stream_audio(); }); }
```

<details><summary>Answer</summary>

`t` is joinable when it is destroyed, so `~thread` calls `std::terminate`.
Either call `t.join()` before returning, or declare `t` as `std::jthread`,
whose destructor joins. `t.detach()` also removes the crash but leaves a
thread nobody can wait for, which then races with shutdown.

</details>

**Exercise 14.2.** Example 14.1's lambda captures `[t, &partial]`. What
can go wrong if it is written `[&]` instead?

<details><summary>Answer</summary>

The lambda then holds a reference to the loop variable `t`, which the main
thread keeps incrementing while the workers read it: a data race. In
practice two threads may see the same `t`, leaving a slot at 0, and after
the loop `t` no longer exists, so a late read dangles. Capture loop
variables by value.

</details>

### 14.1.2 Data Races and Atomics

Private slots are the ideal, but engines also need shared state: a count of
spawned particles, a "level loaded" flag, the head of a free list. This
section defines precisely when sharing is undefined and introduces the
type that makes it defined.

#### What a Data Race Is

Two expression evaluations *conflict* if one of them modifies a memory
location and the other reads or modifies the same location
(C++20 [intro.races], paragraph 2). A program has a *data race* if it
contains two conflicting actions in different threads, at least one of
which is not atomic, and neither *happens before* the other; any data race
is undefined behaviour (C++20 [intro.races], paragraph 21). "Happens
before" is defined in [§14.1.3](14-concurrency.md#1413-memory-ordering);
for now, think of it as "is ordered by a join, a lock, or an atomic used
as a signal".

Why undefined, rather than "you may read a stale value"? `++count` on a
plain `int` is a load, an add and a store, so two threads can both load 7
and both store 8. Worse, the compiler may assume no other thread changes
`count`, keep it in a register for a whole loop, or read a flag once and
spin forever. `volatile` does not help (the C book, §1.1.2): it forces
each access to happen but neither makes it atomic nor orders other memory
around it.

C++ offers two remedies. A *mutex* makes the conflicting actions take turns
([§14.2.1](14-concurrency.md#1421-mutexes-and-condition-variables)). An
*atomic object*, `std::atomic<T>` (C++20 [atomics.types.generic]), makes
each access indivisible, and concurrent atomic accesses are by definition
not a race.

**Example 14.3** (A shared counter: atomic and mutex). Eight threads each
increment two counters 10,000 times: a `std::atomic<int>` with
`fetch_add`, and a plain `int` protected by a `std::mutex`. This is the
same experiment as the atomic counter in `demo_job_system`.

```cpp
counter.fetch_add(1, std::memory_order_relaxed);
std::lock_guard<std::mutex> lock(m);
++locked_counter;
```

```text
--- Example 14.3: A shared counter: atomic and mutex
8 threads x 10000 increments: atomic 80000, mutex-protected int 80000
```

Both are exactly 80,000 on every run. A bare `int` version is not in the
program, because it is undefined behaviour; in practice it prints a
number below 80,000 that changes from run to run.

How would you find such a bug? Not with AddressSanitizer, which checks
addresses, not orderings. The tool is *ThreadSanitizer* (TSan),
`-fsanitize=thread` in GCC and Clang. It instruments every memory access
and synchronization operation, keeps a *vector clock* per thread that
records what it has synchronized with, and reports, with both stack
traces, any two conflicting accesses that neither clock orders. TSan is
dynamic: it finds races in the executions it observes, so threaded tests
should run many times. It slows a program roughly 5–15× and cannot be
combined with AddressSanitizer, which is why the course's test plan has a
separate `tsan` CI step that runs the `ThreadPool` tests a hundred times.

#### Atomic Read-Modify-Write and Lock-Freedom

`fetch_add` is a *read-modify-write* (RMW) operation: it reads the old
value, adds, and writes the new value as one indivisible step. The standard
guarantees that an atomic RMW always reads the latest value in the
variable's *modification order* (C++20 [atomics.order], paragraph 10), so
no increment is ever lost, whatever memory order is passed. On x86-64, GCC
13 compiles `x.fetch_add(1)` to `lock add` when the result is unused and to
`lock xadd` when it is used; the `lock` prefix makes the core take the
cache line in exclusive state and hold it for the duration of the
instruction.

The most general RMW is *compare-and-swap* (CAS):
`x.compare_exchange_weak(expected, desired)` stores `desired` only if `x`
still equals `expected`; otherwise it loads the current value into
`expected` and returns `false`. Any atomic update can be written as a CAS
loop: read, compute, try to install, retry. The *weak* form may fail
spuriously (on machines with load-linked/store-conditional), so it belongs
in a loop; on x86-64 both forms are `lock cmpxchg`.

An atomic is *lock-free* if it uses no hidden lock;
`std::atomic<T>::is_always_lock_free` (C++20 [atomics.types.operations])
says so at compile time. For large types GCC falls back to a lock table in
`libatomic`, which works but loses the performance that motivated atomics.

**Example 14.4** (Lock-free atomics and a CAS loop). The program prints the
layout and lock-freedom of a few atomic types, then has four threads feed
1,000 scores each into an atomic maximum updated by a CAS loop:

```cpp
int cur = best.load(std::memory_order_relaxed);
while (v > cur && !best.compare_exchange_weak(cur, v, std::memory_order_relaxed)) {
}
```

```text
--- Example 14.4: Lock-free atomics and a CAS loop
sizeof(std::atomic<long>) = 8, alignof = 8
always lock-free: int 1, long 1, void* 1, Triple(12 B) 0, Quad(16 B) 0
atomic maximum of 4000 scores via compare_exchange_weak: 999
```

`std::atomic<long>` has the size and alignment of `long`: the atomicity
comes from the instructions, not from extra storage. A 12-byte struct is
not lock-free, because x86-64 has no 12-byte atomic instruction. The
16-byte `Quad` could use `cmpxchg16b`, but GCC reports `false` because an
atomic *load* built from it would write to the line, which fails on
read-only memory. In the CAS loop, a failed exchange refreshes `cur`, and
the loop stops as soon as `v` is no longer larger; 999 is the largest
score offered.

#### Exercises

**Exercise 14.3.** A particle system keeps `std::vector<bool> alive` and
lets four jobs clear the flags of four disjoint index ranges in parallel.
Is this a data race? What about `std::vector<char>`?

<details><summary>Answer</summary>

`std::vector<bool>` is a race: it packs flags into words, so clearing
flags 3 and 4 are read-modify-writes of one memory location. The standard
exempts `vector<bool>` from the rule that different elements may be
modified concurrently (C++20 [container.requirements.dataraces]). With
`std::vector<char>` each flag is its own location, so disjoint ranges are
race-free (though neighbours may share a cache line,
[§14.3.2](14-concurrency.md#1432-cache-coherence-and-false-sharing)).

</details>

**Exercise 14.4.** Write `atomic_min(std::atomic<int>& a, int v)` with a CAS
loop. Why must the loop re-check `v < cur` after a failed exchange?

<details><summary>Answer</summary>

```cpp
void atomic_min(std::atomic<int>& a, int v)
{
    int cur = a.load(std::memory_order_relaxed);
    while (v < cur && !a.compare_exchange_weak(cur, v, std::memory_order_relaxed)) {
    }
}
```

A failed exchange means another thread changed `a`, possibly to a value
below `v`; storing `v` then would raise the minimum. The failed CAS has
loaded that value into `cur`, so the condition re-tests it.

</details>

### 14.1.3 Memory Ordering

An atomic makes one variable safe. Usually, though, the atomic is a signal
about *other* data: "the level is loaded", "the job's results are ready".
The `memory_order` argument says what the signal guarantees about that
other data.

#### Happens-Before, Release and Acquire

Within one thread, evaluations are ordered by *sequenced before*. Between
threads, the standard builds *happens before* (C++20 [intro.races]) from
sequenced-before and *synchronizes with* edges. The most important edge:
if a thread performs a *release*
store to an atomic `M`, and another thread performs an *acquire* load of
`M` that reads the value written by that store, then the store
synchronizes with the load (C++20 [atomics.order], paragraph 2).
Everything sequenced before the store then happens before everything
sequenced after the load.

The picture is a sealed envelope. The producer writes the letter (ordinary
memory) and seals the envelope (release store). When the consumer sees the
envelope (acquire load reads the stored value), the whole letter is
inside. Without the pair, letter and envelope travel separately.

**Example 14.5** (Message passing with release and acquire). A producer
fills a plain, non-atomic struct and then sets an atomic flag with a
release store; a consumer spins on an acquire load and then reads the
struct. The program repeats this with fresh threads 200 times.

```cpp
// producer                                  // consumer
payload.value = 42;                          while (!ready.load(std::memory_order_acquire)) {
payload.checksum = 42 * 3;                   }
ready.store(true, std::memory_order_release); seen_value = payload.value;
```

```text
--- Example 14.5: Message passing with release and acquire
consumer saw the complete payload in 200 of 200 rounds
```

The count is 200 by guarantee, not by luck: the producer's writes happen
before the consumer's reads, so there is no data race on `payload` even
though it is not atomic. This is every "publish" in an engine: a
streaming thread fills a mesh and flips a flag, and the render thread uses
the mesh only after seeing the flag. On x86-64, release stores and acquire
loads are ordinary `mov`s, because the hardware already keeps loads with
loads and stores with stores in order; the orderings still forbid the
*compiler* from moving the payload writes past the flag.

#### Sequential Consistency and the Store Buffer

The default memory order, `memory_order_seq_cst`, adds one more promise:
all `seq_cst` operations appear in a single total order consistent with
each thread's program order (C++20 [atomics.order], paragraph 4). This is
*sequential consistency*, the model most people assume without thinking:
the threads' operations interleave like shuffled cards, and every thread
sees the same shuffle.

Hardware does not work that way. An x86-64 core puts each store into a
*store buffer*, a small queue in front of its L1 cache, and continues; the
store becomes visible to other cores a little later, and a later load to a
*different* address can complete first. This *store→load reordering* is
the only reordering x86-TSO (Sewell et al. 2010) allows, and it is enough
to break intuition. The classic *store-buffering* litmus test:

    thread A:  x = 1;  r1 = y;
    thread B:  y = 1;  r2 = x;

Can both `r1` and `r2` be 0? Under sequential consistency, no: whichever
store comes first in the total order precedes the other thread's load, so
at least one load sees 1. With release/acquire (or relaxed), yes: both
stores may still sit in their store buffers while both loads read 0 from
the cache. To forbid it, GCC compiles a `seq_cst` store on x86-64 to
`xchg`, an implicitly locked instruction that drains the store buffer.

**Example 14.6** (The store-buffering test under `seq_cst`). Two threads run
the litmus test 20,000 times with the default `seq_cst` operations, using a
C++20 `std::barrier` (C++20 [thread.barrier]) to start each trial together
and to separate it from the reset of `x` and `y`.

```cpp
sync.arrive_and_wait();
x.store(1);                    // seq_cst by default
r1[i] = y.load();
sync.arrive_and_wait();
x.store(0, std::memory_order_relaxed);
```

```text
--- Example 14.6: The store-buffering test under seq_cst
trials 20000, outcome r1 == 0 && r2 == 0 observed 0 times
```

Zero is the only count the standard allows, so it is safe to print. With
`memory_order_release` stores and `memory_order_acquire` loads instead, the
forbidden outcome becomes allowed, and the book's platform produced it
between 4 and 6 times in 20,000 trials over three runs at `-O2` (and
between 2 and 13 times with `memory_order_relaxed`). That
count depends on scheduling, so the program does not print it. The
lesson: release/acquire suits "publish then consume", but an algorithm in
which two threads each write their own flag and then read the other's
(Dekker's mutual exclusion, some lock-free queues) needs `seq_cst`.

#### What Relaxed Still Guarantees

`memory_order_relaxed` gives up ordering with *other* variables but keeps
everything about the atomic itself. Each atomic has one *modification
order* of its writes that all threads agree on, and *coherence* ties reads
to it: a later read by a thread cannot return an earlier value than one it
already saw (C++20 [intro.races], read-read coherence). RMWs never lose
updates. That is all a counter needs, which is why `demo_job_system`
increments `particles_spawned` relaxed: the main thread reads it after
`wait_idle`, whose mutex provides the ordering.

**Example 14.7** (Relaxed loads respect one variable's order). A writer
stores 1, 2, …, 200,000 into an atomic with relaxed stores; a reader polls
it with relaxed loads until it sees 200,000 and checks that the values it
saw never decreased.

```text
--- Example 14.7: Relaxed loads respect one variable's order
reader's values never decreased: yes; final value 200000
```

Which values the reader sees depends on scheduling; that they never go
backwards does not. The orders an engine programmer actually uses:

| Order | Guarantees | Typical use | x86-64 cost |
|---|---|---|---|
| `relaxed` | atomicity, per-variable order | counters, statistics | plain `mov`; RMW `lock` |
| `release` / `acquire` | publish data before a flag | ready flags, queues | plain `mov` |
| `acq_rel` | both, on an RMW | reference counts' last decrement, locks | `lock` RMW |
| `seq_cst` | one global order of all `seq_cst` ops | Dekker-style flags, default | store is `xchg` |

#### Exercises

**Exercise 14.5.** In Example 14.5, the producer's store is changed to
`memory_order_relaxed`. Is the program still correct?

<details><summary>Answer</summary>

No. The flag store no longer synchronizes with the load, so the payload
writes do not happen before the reads: a data race on `payload`. The
compiler may now sink the payload writes below the flag store, and ARM or
POWER hardware may reorder them itself. "Works on x86" is not "correct".

</details>

**Exercise 14.6.** Prove, from the single total order of `seq_cst`
operations, that the outcome `r1 == 0 && r2 == 0` is impossible in the
store-buffering test.

<details><summary>Answer</summary>

Suppose both loads read 0. In the total order `S`, each thread's store
precedes its own load (program order). `r1 = y.load()` reading 0 means it
precedes `y.store(1)` in `S`, so `x.store(1) < y.load() < y.store(1) <
x.load()`. A `seq_cst` load of `x` reads the last `seq_cst` store to `x`
before it in `S`, so `x.load()` must read 1, a contradiction.

</details>

**Exercise 14.7.** A job system keeps `std::atomic<int> jobs_done` and the
main thread does `while (jobs_done.load(std::memory_order_relaxed) < n) {}`
and then reads the jobs' results. Which memory orders must the workers'
`fetch_add` and the main thread's load use?

<details><summary>Answer</summary>

Here the counter *is* a publication signal. The workers need at least
`memory_order_release` on their `fetch_add` and the main thread
`memory_order_acquire` on its load. Because the later increments are RMWs,
each worker's release heads a *release sequence* that the final value
belongs to, so the acquire load that reads `n` synchronizes with every
worker. Relaxed suffices only for a statistic.

</details>

## 14.2 The Course's Job System

The workhorses of a job system are the *mutex* and the *condition
variable*; the course's `ThreadPool` is built from one mutex and two
condition variables. This sub chapter teaches the two primitives, reads
`ThreadPool` line by line, and runs parallel algorithms on it.

### 14.2.1 Mutexes and Condition Variables

A mutex says "one at a time". A condition variable says "wake me when
something changes". Almost every blocking data structure combines them.

#### Mutual Exclusion with RAII Locks

`std::mutex` (C++20 [thread.mutex.class]) has `lock()` and `unlock()`; at
most one thread holds it. It also orders memory: every `unlock()`
synchronizes with the next `lock()` of the same mutex
(C++20 [thread.mutex.requirements.mutex]), so a mutex is a release
(unlock) and an acquire (lock) wrapped around a region of code.

Calling `lock()` and `unlock()` by hand repeats the mistake RAII fixes
([§2.2.1](02-classes-raii.md#221-scope-and-destructors)): an early
`return` or exception skips the unlock and every other thread waits
forever. `std::lock_guard` (C++20 [thread.lock.guard])
locks in its constructor and unlocks in its destructor; `std::unique_lock`
(C++20 [thread.lock.unique]) can also unlock early and be handed to a
condition variable. Against C's `pthread_mutex_lock`/`unlock`, the
compiler, not the programmer, places the release. The guard's scope *is*
the critical section, hence the extra braces in the course's code:

```cpp
{
    std::lock_guard<std::mutex> lock(mutex_);
    jobs_.push(std::move(job));
}                                   // unlocked here
work_available_.notify_one();       // outside the lock
```

**Example 14.8** (A vector shared under `std::lock_guard`). Four threads push
five ids each into one `std::vector<int>`, each `push_back` under a
`lock_guard`. The main thread sorts the vector after joining.

```text
--- Example 14.8: A vector shared under std::lock_guard
20 ids after sorting: 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19
```

The order before sorting depends on scheduling; the sorted list does not.
Without the lock this would be worse than a lost update: `push_back` may
reallocate, and another thread writing into the freed buffer is a
use-after-free as well as a race.

#### Waiting for a Condition

A worker with no work should sleep, not spin. `std::condition_variable`
(C++20 [thread.condition.condvar]) provides the sleep: `cv.wait(lock)`
atomically releases the mutex and blocks, `notify_one()` and
`notify_all()` wake waiters, and a woken thread reacquires the mutex
before `wait` returns. Two hazards make the bare form unsafe:

- *Spurious wakeups.* `wait` may return without any notification; the
  standard says it unblocks when notified "or spuriously".
- *Lost wakeups.* If the notify happens *before* the waiter starts waiting,
  nobody is woken, and an unconditional waiter sleeps forever.

The cure for both is to wait for a *predicate* on shared state:
`cv.wait(lock, pred)` is specified as `while (!pred()) wait(lock);`. The
predicate is checked under the lock before sleeping (so a notification
that already happened is noticed) and after every wakeup (so a spurious
one goes back to sleep). The condition variable is a doorbell; the
predicate is checking the doorstep for the parcel. A bell rung while you
were in the shower, or by a prankster, misleads only someone who trusts
the bell. The rule that makes it work: the state the predicate reads must
be modified *under the same mutex*, even a simple flag.

**Example 14.9** (A producer and a consumer on a condition variable). The
main thread pushes the numbers 1 to 100 into a `std::queue`, notifying
after each push, then sets `done` under the lock and notifies once more. A
consumer thread waits with the predicate `done || !q.empty()`, pops,
unlocks, and adds.

```cpp
std::unique_lock<std::mutex> lock(m);
cv.wait(lock, [&] { return done || !q.empty(); });
if (q.empty()) return;          // done, and nothing left
const int item = q.front();
q.pop();
lock.unlock();                  // do the work without the lock
```

```text
--- Example 14.9: A producer and a consumer on a condition variable
consumer received 100 items, sum 5050 (100*101/2 = 5050)
```

How often the consumer slept depends on scheduling; the sum and count do
not. This is `ThreadPool::worker_loop` with one worker.

#### Exercises

**Exercise 14.8.** Find the bug:

```cpp
void wait_for_level() { std::unique_lock<std::mutex> l(m); cv.wait(l); }
void on_loaded()      { loaded = true; cv.notify_all(); }
```

<details><summary>Answer</summary>

Two bugs. `wait` has no predicate, so a spurious wakeup returns early, and
a notification sent before the wait begins is lost. And `loaded` is
written without the mutex: even with a predicate, the write could fall
between the waiter's check and its sleep (and it is a data race unless
`loaded` is atomic). Write `loaded = true` under
`std::lock_guard<std::mutex> g(m);` and wait with
`cv.wait(l, [] { return loaded; });`.

</details>

**Exercise 14.9.** Why does the consumer of Example 14.9 call
`lock.unlock()` before adding the item to `sum`? What would change if it
held the lock?

<details><summary>Answer</summary>

The lock protects the queue, not the work. Holding it would block the
producer's `push` meanwhile. With one addition of work this is
unmeasurable, but in `ThreadPool` the work is a whole job, and holding the
lock would let only one worker run at a time.

</details>

### 14.2.2 Inside `ThreadPool`

The course's `ThreadPool` has five members besides the worker threads: a
queue of `std::function<void()>` jobs, one mutex, two condition variables
(`work_available_` for workers and `all_done_` for waiters), a count of
running jobs, and a stop flag. DOCUMENTATION.md calls it "the heart of
every production job system", and every line of it has a reason.

#### Submitting Jobs and the Worker Loop

The constructor starts `thread_count` workers with
`workers_.emplace_back([this] { worker_loop(); })`, in a `try` block whose
handler is the subject of Exercise 14.10. The lambda captures
`this`, so the pool must never move. It cannot anyway: its user-declared destructor
and deleted copy operations mean that no move operations are declared
([§6.2.2](06-move-semantics.md#622-what-the-compiler-declares-for-you)),
and even the implicit copies would be deleted because `std::mutex` is
neither copyable nor movable; the explicit `= delete` lines document the
intent.

`submit` pushes under the lock and notifies *after* releasing it, so the
woken worker does not immediately block on a mutex the submitter still
holds. The job type `std::function<void()>` (C++20 [func.wrap.func]) is
the type-erased callable of
[§4.3.3](04-templates-stl.md#433-lambdas-and-function-objects): any
lambda fits, at the cost of a possible heap allocation per job and a copyability requirement (a lambda
capturing a `std::unique_ptr` cannot be submitted; C++23 adds
`std::move_only_function`).

The worker loop is Example 14.9's consumer with two additions:

```cpp
std::unique_lock<std::mutex> lock(mutex_);
work_available_.wait(lock, [this] { return stopping_ || !jobs_.empty(); });
if (stopping_ && jobs_.empty()) {
    return;
}
job = std::move(jobs_.front());
jobs_.pop();
++active_jobs_;
// ... lock released at the end of the block ...
job();                              /* run OUTSIDE the lock */
```

The comment marks the most important line: if `job()` ran while holding
`mutex_`, the workers would take turns and the pool would be a slow single
thread. The job is moved out of the queue
([Chapter 6](06-move-semantics.md#61-copies-moves-and-value-categories)), not copied.

**Example 14.10** (Submitting jobs to the course's `ThreadPool`). A pool of
four workers runs 100 jobs; job `i` adds `i` to an atomic sum and 1 to an
atomic count. The main thread calls `wait_idle()` and reads both.

```text
--- Example 14.10: Submitting jobs to the course's ThreadPool
100 jobs ran: 100; sum of job indices 4950 (99*100/2 = 4950)
```

Which worker ran which job varies from run to run; the totals cannot.

#### `wait_idle()` as the Frame Barrier

`wait_idle` blocks until the queue is empty *and* no job is running:

```cpp
void wait_idle()
{
    std::unique_lock<std::mutex> lock(mutex_);
    all_done_.wait(lock, [this] { return jobs_.empty() && active_jobs_ == 0; });
}
```

Why both conditions? An empty queue only means every job has been
*taken*; the last may still be running. And `++active_jobs_` sits in the
same critical section as `jobs_.pop()` because otherwise there would be a
moment with an empty queue, a zero count and a job in flight, and
`wait_idle` could return in exactly that moment. The predicate wait makes
`wait_idle` immune to spurious and lost wakeups: if everything finished
before the call, the predicate is true at once.

`wait_idle` is the engine's *frame barrier*: physics jobs run, the barrier
waits, and only then does the renderer read positions. It is also a memory
barrier in the sense of [§14.1.3](14-concurrency.md#1413-memory-ordering):
each worker's last `unlock` synchronizes with the `lock` in `wait_idle`,
so every job's writes happen before the code after the barrier. In the
game loop of [§9.2.1](09-game-loop.md#921-the-accumulator-loop),
"submit, `wait_idle`, read" is what makes the jobs' plain, non-atomic writes safe to read.

**Example 14.11** (`wait_idle()` as the frame barrier). Eight bodies have
velocity `i` (in units per frame). Each frame submits one job per body
that adds its velocity to its position, waits at the barrier, and prints
the positions.

```cpp
for (std::size_t i = 0; i < pos.size(); ++i)
    pool.submit([i, &pos] { pos[i] += static_cast<int>(i); });
pool.wait_idle();     // every write above happens before the reads below
```

```text
--- Example 14.11: wait_idle() as the frame barrier
frame 1 positions: 0 1 2 3 4 5 6 7
frame 2 positions: 0 2 4 6 8 10 12 14
frame 3 positions: 0 3 6 9 12 15 18 21
```

After frame `f` body `i` is at `f·i`, exactly: within a frame no two jobs
touch the same element, and between frames the barrier orders everything.
This is the shape of the ECS systems of
[§8.1.1](08-ecs.md#811-entities-components-and-systems) run in parallel:
one job per chunk of components, a barrier between dependent systems.

#### Shutdown, Exceptions and the Destructor

The destructor calls the private `stop_and_join()`, which sets `stopping_`
under the lock, wakes all workers and joins them. The lock is not pedantry. Without it, a worker could evaluate its
predicate (false), the destructor could then set the flag and notify, and
the worker could go to sleep having missed the only notification it will
ever get; the join would wait forever. The worker exits only when
`stopping_ && jobs_.empty()`, so queued jobs run first.

Two failure modes are worth knowing. If a job throws, the exception leaves
the thread's initial function and the standard calls `std::terminate`
(C++20 [thread.thread.constr]); a production pool catches it around
`job()` and hands it to the waiter, as `std::packaged_task` and
`std::future` do. And a job must never call `wait_idle` on its own pool:
it counts itself as active, so the predicate can never become true.

**Example 14.12** (The destructor drains the queue). Fifty jobs are
submitted to a pool of two workers, and the pool goes out of scope without
a call to `wait_idle`.

```cpp
{
    ThreadPool pool(2);
    for (int i = 0; i < 50; ++i) pool.submit([&ran] { ran.fetch_add(1, std::memory_order_relaxed); });
}   // no wait_idle(): ~ThreadPool runs what is queued, then joins
```

```text
--- Example 14.12: The destructor drains the queue
jobs submitted 50, jobs run before the pool was gone 50
```

All fifty ran. Draining is a design choice: right for "save the game",
wasteful for "decode the next level's music" when the player has quit.

#### Exercises

**Exercise 14.10.** In the course's first version the constructor was the
bare loop of `emplace_back` calls, with no `try`. Its third `emplace_back`
throws `std::system_error` because the operating system refuses to create
another thread. What happens, and how would you fix it?

<details><summary>Answer</summary>

The constructor did not complete, so `~ThreadPool` does not run, but the
constructed members are destroyed, including two joinable `std::thread`s:
`std::terminate`. Fix: wrap the loop in `try`; in the handler set
`stopping_` under the lock, `notify_all`, join the started threads, and
rethrow. The course's `main.cpp` now does exactly this, with the handler
calling the same `stop_and_join()` as the destructor. Switching to
`std::jthread` alone would hang instead: the workers sleep on
`work_available_` and never look at a stop token.

</details>

**Exercise 14.11.** Count the lock acquisitions of `mutex_` per job (excluding
`wait_idle`). How many are there for 100,000 jobs?

<details><summary>Answer</summary>

Three: one in `submit`, one in `worker_loop` to pop the job, and one after
the job to decrement `active_jobs_`. For 100,000 jobs that is 300,000
acquisitions of one shared mutex, which is the contention point
[§14.3.3](14-concurrency.md#1433-beyond-one-queue) addresses.

</details>

### 14.2.3 Parallel Algorithms on the Pool

`demo_job_system`'s parallel sum is the course's first parallel
algorithm. It raises the two questions every parallel loop raises: how to
split the work, and how small the pieces may be.

#### The Parallel Sum

The demo fills a vector of one million `int`s with `i % 100`, splits it
into four chunks, and submits one job per chunk:

```cpp
pool.submit([c, chunk_size, &data, &partial] {
    std::size_t begin = c * chunk_size;
    std::size_t end = begin + chunk_size;
    long long sum = 0;
    for (std::size_t i = begin; i < end; i++) {
        sum += data[i];
    }
    partial[c] = sum;
});
```

Three properties make it race-free: the jobs only *read* `data`, each job
writes its own element of `partial`, and the main thread reads `partial`
only after `wait_idle`. The demo calls this "parallelism without locks";
more precisely, it has exactly one synchronization point, the barrier. The
local accumulator `sum` matters too: accumulating into `partial[c]` inside
the loop would be correct but would write a line shared with the
neighbouring slots 250,000 times, the false sharing of
[§14.3.2](14-concurrency.md#1432-cache-coherence-and-false-sharing).

**Example 14.13** (The course's parallel sum). The program reruns the demo's
algorithm and prints the partials and the comparison with
`std::accumulate`.

```text
--- Example 14.13: The course's parallel sum
partials: 12375000 12375000 12375000 12375000
parallel sum = 49500000, serial sum = 49500000 -> match
```

Each chunk holds 250,000 elements, which is 2,500 complete cycles of
`0, 1, …, 99`, so each partial is `2500 × 4950 = 12,375,000` and the total
is `10000 × 4950 = 49,500,000`. Integer addition is associative, so the
sums agree exactly. With `float` data they generally would not, since the
parallel version rounds in a different order
([§15.3.1](15-mini-game.md#1531-summation-order)).

#### Splitting Work Evenly

The demo computes `chunk_size = N / CHUNKS`, which is exact for
`N = 1,000,000`. For any `N` that is not a multiple of four, integer
division drops the remainder and the last `N % CHUNKS` elements are never
summed. The robust split uses the bounds

    begin(c) = N·c / CHUNKS,   end(c) = N·(c + 1) / CHUNKS

which cover `[0, N)` exactly, with chunk sizes that differ by at most one
(the product `N·c` must not overflow).

**Example 14.14** (When `N` is not a multiple of the chunk count). The
program runs both splits on `N = 1,000,003`.

```text
--- Example 14.14: When N is not a multiple of the chunk count
N = 1000003: chunk_size = 250000 covers 1000000 elements
serial 49500003, N/CHUNKS chunks 49500000 (short by 3), N*c/CHUNKS bounds 49500003
```

The lost elements are indices 1,000,000 to 1,000,002, whose values are 0,
1 and 2, so the naive sum is short by exactly 3: a bug that survives every
test written with round numbers.

#### Granularity: How Small Is Too Small

Every job costs something beyond its work: a `std::function` (possibly
a heap allocation), three lock acquisitions, a notification that may wake
a thread through the kernel, and cache misses as data moves between cores.
The demo ends with the rule "parallelize BIG work; tiny jobs cost more to
schedule than they save". *Granularity*, the work per job, is a tuning
parameter.

**Example 14.15** (Job granularity: tiny jobs against big ones). The program
sums 100,000 `int`s twice on a 4-worker pool: once as 100,000 jobs that
each add one element to an atomic, and once as four chunk jobs. It times
both (best of two runs) and asserts only that the tiny-job version is more
than twice as slow.

```text
--- Example 14.15: Job granularity: tiny jobs against big ones
100000 one-element jobs: sum 4950000; 4 chunk jobs: sum 4950000
the one-element version is more than twice as slow: yes
```

The factor two is deliberately loose; the real gap is orders of
magnitude. In one run at `-O2` on the book's platform, the 100,000 tiny
jobs took 1.27 s, about 13 µs of wall time per job, and the four chunk
jobs 0.08 ms. Each tiny job does one addition and pays for a
heap-allocated `std::function`, three trips through a mutex that five
threads are fighting over, and kernel wakeups. Both versions are correct,
though: correctness and performance are separate questions.

#### Exercises

**Exercise 14.12.** Write a helper
`parallel_for(ThreadPool& pool, std::size_t n, std::size_t chunks, F f)`
that calls `f(begin, end)` on `chunks` jobs covering `[0, n)` and waits.

<details><summary>Answer</summary>

```cpp
template <typename F>
void parallel_for(ThreadPool& pool, std::size_t n, std::size_t chunks, F f)
{
    for (std::size_t c = 0; c < chunks; ++c) {
        const std::size_t begin = n * c / chunks, end = n * (c + 1) / chunks;
        pool.submit([=] { f(begin, end); });
    }
    pool.wait_idle();
}
```

`f` is captured by value, so it must be copyable; it may hold references
to the caller's data, which outlives the jobs because of the final
`wait_idle`.

</details>

**Exercise 14.13.** The demo submits exactly four jobs to a pool of four
threads. Give two reasons why a production engine would rather submit
16–64 jobs for the same work.

<details><summary>Answer</summary>

Load balance: with one job per worker, the frame waits for the slowest,
and one worker delayed by the operating system (or a costlier chunk, such
as a crowded region of the physics world) delays everything; with smaller
jobs, idle workers take the rest. Portability: the job count no longer
has to match one machine's core count. The jobs must still be large
enough that overhead stays small (Example 14.15).

</details>

## 14.3 Performance: Amdahl, Bandwidth and False Sharing

A correct parallel program is not automatically a fast one. This sub
chapter gives the quantitative models: Amdahl's law, the memory system as
a shared resource, false sharing, and the schedulers production engines
use instead of one locked queue.

### 14.3.1 Speedup and Its Limits

The *speedup* on `p` threads is `S(p) = T(1)/T(p)`. A perfect program has
`S(p) = p`; real ones fall short for two kinds of reason, and it matters
which.

#### Amdahl's Law

Suppose a fraction `f` of the single-thread time can be spread perfectly
over `p` threads and the rest, `1 − f`, cannot. Normalize `T(1) = 1`. Then
`T(p) = (1 − f) + f/p`, and

    S(p) = 1 / ((1 − f) + f/p)          (Amdahl 1967)

As `p → ∞` the parallel term vanishes and `S → 1/(1 − f)`. The serial
fraction sets a ceiling that no number of cores can lift: 5% serial code
caps the speedup at 20. Think of a trip that is 90% motorway and 10% town
driving at a fixed speed limit: a faster car shortens only the motorway,
and the trip never takes less than the town part.

**Example 14.16** (Amdahl's law). The program tabulates `S(p)` for four
serial fractions and checks entries against hand computation, for
instance `S(4) = 1/(0.05 + 0.2375) = 3.478` at `f = 0.95`.

```text
--- Example 14.16: Amdahl's law
   f      p=2     p=4     p=8    p=16   limit 1/(1-f)
 0.50   1.333   1.600   1.778   1.882       2.0
 0.90   1.818   3.077   4.706   6.400      10.0
 0.95   1.905   3.478   5.926   9.143      20.0
 0.99   1.980   3.883   7.477  13.913     100.0
```

On four cores even a 99% parallel program reaches only 3.88, and with half
the code serial, 1.6. In an engine the serial fraction is whatever runs
between the barriers: submitting jobs, merging results, and the render
submission that many graphics APIs require from one thread.

#### Fitting the Serial Fraction

Amdahl's formula can be inverted. Given a measured speedup `S` on `p`
threads,

    f = (1 − 1/S) / (1 − 1/p)

THEORY.md reports one run of a parallel sum of 128 MiB on the book's
platform: 31.97 ms on one thread, 26.98 ms on two (1.19×) and 18.14 ms on
four (1.76×); another run gave 1.95× on four.

**Example 14.17** (Fitting `f` to measured speedups). The program fits `f`
to each point separately and uses the two-thread fit to predict four
threads.

```text
--- Example 14.17: Fitting f to measured speedups
p = 2, S = 1.19  ->  f = 0.319
p = 4, S = 1.76  ->  f = 0.576
p = 4, S = 1.95  ->  f = 0.650
f from p=2 predicts S(4) = 1.31, measured 1.76
```

If Amdahl's model described this program, all three fits would agree.
They range from 0.32 to 0.65, and the two-thread fit badly underpredicts
four threads. The model is wrong for this loop, which has essentially no
serial code, so a "serial fraction" of 30–65% means nothing. One
parameter always fits one point; the test of a model is whether it fits
the next.

#### The Bandwidth Ceiling

What limits the sum is a *shared resource*, not serial code.
[§7.1.3](07-memory-performance.md#713-bandwidth-littles-law-and-the-roofline)
measured one core streaming at 9.1 GB/s with a memory latency of about
130 ns. *Little's law*, `concurrency = throughput × latency`, says how
much data a core must keep in flight to sustain that rate.

**Example 14.18** (Little's law for one core). The program evaluates
Little's law for those numbers and the bandwidths of the 128 MiB sums
of Example 14.17.

```text
--- Example 14.18: Little's law for one core
9.1 GB/s x 130 ns = 1183 bytes in flight = 18.5 cache lines
128 MiB summed in 31.97 ms = 4.2 GB/s; in 18.14 ms = 7.4 GB/s
```

About 18 line fills must be in flight, roughly a core's line-fill
buffers plus its L2 prefetch streams: one core cannot issue more misses,
so it cannot use the whole memory system. More cores add more fills in
flight, and bandwidth grows until the *shared* parts (memory controllers,
L3, the on-chip network) saturate; after that, more threads add nothing,
whatever the serial fraction. In *roofline* terms, a loop with
one addition per four bytes loaded sits on the bandwidth roof.

The second line needs an honest reading. One thread moved only 4.2 GB/s,
less than half of the streaming figure, so it was *not*
bandwidth-bound: at `-O2`, GCC 13 does not vectorize this widening
`int`-to-`long long` reduction (its `-fopt-info-vec` report says so).
Four threads reached 7.4 GB/s, still below one core's streaming rate. The
numbers show sublinear scaling caused by resources the threads share
(bandwidth, the L3 mesh, and on a virtual machine the host underneath),
but they do not isolate a bandwidth ceiling. THEORY.md reads them the same
way: that the shape is not a serial fraction is certain from
Example 14.17, while a shared-bandwidth ceiling is the likeliest
explanation, not a measured fact. A cleaner experiment would vectorize the loop and use data larger
than the 260 MiB L3.

**Example 14.19** (Parallel sum on 1, 2 and 4 threads). The program sums
`2²² = 4,194,304` `int`s on 1, 2 and 4 threads, with the partial sums
stored eight `long long`s (64 bytes) apart. It checks that the sums agree
and asserts only that four threads beat one (best of three timings, up to
ten attempts).

```text
--- Example 14.19: Parallel sum on 1, 2 and 4 threads
sum of 4194304 ints = 207617856 on 1, 2 and 4 threads: all equal
4 threads faster than 1: yes
```

The sum is `41943 × 4950 + (0 + 1 + 2 + 3) = 207,617,856`, since `2²²`
is 41,943 full cycles of 100 plus four elements. Under the sanitizers,
which add a shadow-memory check per load, one run gave about 1.8× on four
threads; at `-O2` a 64 MiB version gave 2.10× in one run and 3.44× in the
next. Shared resources make such numbers noisy, which is why only the
ordering is asserted.

#### Exercises

**Exercise 14.14.** For `f = 0.9`, compute `S(4)`. How many threads are needed
to reach 80% of the limiting speedup?

<details><summary>Answer</summary>

`S(4) = 1/(0.1 + 0.9/4) = 1/0.325 = 3.077`. The limit is `1/(1 − 0.9) = 10`,
so 80% of it is 8: `1/(0.1 + 0.9/p) = 8` gives `0.9/p = 0.025` and
`p = 36`. Diminishing returns are steep: from 4 to 36 threads for a factor
2.6.

</details>

**Exercise 14.15.** Is the fitted `f = 0.576` of Example 14.17 meaningful?
What measurement would distinguish a serial fraction from a bandwidth
limit?

<details><summary>Answer</summary>

No. The fits at `p = 2` and `p = 4` differ by about 0.26, so no single `f`
describes the data. Measure each hypothesis directly. Time the serial
code (thread creation, adding the partials): microseconds, nowhere near
30–65% of the run. Then compare the 4-thread bytes per second with a
streaming benchmark run on all four cores: if they match, the loop sits on
the bandwidth roof; if they do not, look for another shared resource.

</details>

### 14.3.2 Cache Coherence and False Sharing

Threads that share nothing at the language level can still share a cache
line. This section explains how cores keep their caches consistent, and
what that costs when unrelated data lives in the same line.

#### Lines, Ownership and MESI

Caches move memory in 64-byte *lines*
([§7.1.1](07-memory-performance.md#711-caches-and-cache-lines)), and a *coherence
protocol* keeps the copies in different cores consistent. In the textbook
protocol, MESI, each cached line is *Modified* (only this core has it,
dirty), *Exclusive* (only this core, clean), *Shared* (several cores may
have clean copies) or *Invalid*. A core may write a line only in M or E
state, so to write a Shared line it must first invalidate every other
copy. Many cores can read a line at once; only one can write it.

The protocol works on whole lines, not variables. If core 0 writes `c[0]`
and core 1 writes `c[1]` in the same line, each write needs exclusive
ownership, and the line *ping-pongs* between the caches. This is *false
sharing*: the program shares no data, but the hardware shares a line, like
two people writing on different pages of one notebook that only one of
them can hold at a time.

The cure is layout. `alignas(64)` makes a type start on a line boundary
and, since size is a multiple of alignment, fill whole lines (the C book,
§6.2.1, covers alignment). C++17 added
`std::hardware_destructive_interference_size` (C++20
[hardware.interference]), the recommended minimum offset between objects
written by different threads. GCC 13 defines it as 64 on x86-64 and warns
(`-Winterference-size`) about uses in headers, because its value follows
the tuning flags and could change a class layout between translation
units.

**Example 14.20** (Layouts: one line or four). The two layouts of the
experiment that follows:

```cpp
struct alignas(64) Packed { std::atomic<long> c[4]; };   // four counters, one line
struct alignas(64) Padded { std::atomic<long> c; };      // one counter per line
```

```text
--- Example 14.20: Layouts: one line or four
sizeof(Packed) = 64, alignof(Packed) = 64; counter offsets: 0 8 16 24
sizeof(Padded) = 64, stride of Padded[4] = 64 bytes
std::hardware_destructive_interference_size = 64
```

`Packed`'s counters lie at offsets 0 to 24, and the program checks that
all four addresses fall in one 64-byte block; each `Padded` counter has a
line of its own. Without the `alignas`, as in an earlier version of
THEORY.md's `Packed`, its alignment would be 8 and the 32-byte object
could straddle two lines, splitting the four counters between them.
Aligning it makes "one line" a guarantee.

#### Measuring False Sharing

Four threads each increment *their own* counter with `fetch_add`, in each
layout. Nothing is shared at the language level, yet the packed version is
several times slower: each `lock add` needs the line exclusively, and the
line spends most of its time travelling between cores.

**Example 14.21** (False sharing, measured). The program runs three rounds
of 300,000 increments per thread in each layout, checks the counts, and
asserts only that the packed layout is at least 1.2× slower (best of three
rounds, up to ten attempts).

```cpp
for (long i = 0; i < iters; ++i) packed.c[t].fetch_add(1, std::memory_order_relaxed);
for (long i = 0; i < iters; ++i) padded[t].c.fetch_add(1, std::memory_order_relaxed);
```

```text
--- Example 14.21: False sharing, measured
4 threads x 3 rounds x 300000 fetch_add: every counter = 900000 in both layouts: yes
same-line layout at least 1.2x slower than padded: yes
```

In THEORY.md's run on the book's platform (5,000,000 increments per thread
at `-O2`), the same-line layout took 238.3 ms and the padded one 72.6 ms,
3.3×; another run measured 6.6×, and two runs with 1,000,000 increments
for this chapter measured 4.6× and 6.0×. The ratio moves with the host's
load. Even the direction needs the four threads to run at the same time,
which a busy machine may not allow, so the test asserts only 1.2 and
retries.

False sharing hides in ordinary engine code: per-thread statistics in an
`int` array, per-worker counters inside the pool object, partial sums
updated inside the loop. The fix is always to keep per-thread data in a
local variable and write it once, or to pad it to its own line, as
Example 14.19 does.

#### Plain Stores and the Store Buffer

THEORY.md adds a surprising measurement: with a relaxed *load* followed by
a relaxed *store* instead of `fetch_add`, the same-line layout is fast
(6.9 ms against 238.3 ms in its run). With exactly one writer per counter
this is still correct, and it compiles to plain `mov`, `add`, `mov`,
without a `lock` prefix.

Why is it so much cheaper? A store does not wait for the line: it enters
the store buffer of [§14.1.3](14-concurrency.md#1413-memory-ordering) and
the core moves on, and the next iteration's load of the same address is
*forwarded* from the buffer without touching the cache. Whenever the core
owns the line, the buffered stores commit in quick succession, so one
ownership transfer serves many increments. A `lock`ed instruction must
drain the store buffer and own the line when it executes, so every
`fetch_add` pays a full transfer. The line ping-pongs in both versions;
the store buffer hides most of the cost of the plain one.

**Example 14.22** (Plain load and store on a shared line). Four threads
each perform 300,000 relaxed load-plus-store increments on their own
counter in the packed layout.

```cpp
packed.c[t].store(packed.c[t].load(std::memory_order_relaxed) + 1, std::memory_order_relaxed);
```

```text
--- Example 14.22: Plain load and store on a shared line
4 threads x 300000 load+store on their own counter in one line: 300000 300000 300000 300000
```

Every count is exact because each counter has a single writer; no timing
is asserted, because under AddressSanitizer the ratio is not robust. Do
not generalize the trick: with two writers to the *same* counter the
load-plus-store loses updates (each is atomic, the pair is not).

#### Exercises

**Exercise 14.16.** The course's parallel sum writes `partial[c]` once per
job into a `std::vector<long long>` of four elements. Is it exposed to
false sharing? When would it be?

<details><summary>Answer</summary>

Barely. The four partials occupy 32 bytes in one or two lines, so some
share a line, but each
job writes its slot once, at the end: one ownership transfer against
250,000 additions. It would matter if the job accumulated into
`partial[c]` inside the loop, the case of Example 14.21.

</details>

**Exercise 14.17.** Example 14.19 allocates `threads × 8` partial sums and
uses every eighth. Why eight? Is the padding guaranteed to work?

<details><summary>Answer</summary>

Eight `long long`s are 64 bytes. The buffer is only 16-byte aligned, so
the used slots need not start lines, but two addresses exactly 64 bytes
apart always lie in different lines. An array of an `alignas(64)` struct
states the intent more clearly.

</details>

### 14.3.3 Beyond One Queue

The course's pool has one queue and one mutex: correct, simple, and a
contention point once jobs are small. This section sizes that overhead and
sketches what production schedulers do instead.

#### Contention and Job Granularity

Every job of the course's pool passes through `mutex_` three times
(Exercise 14.11). With four workers and many short jobs, the workers spend
their time queuing for the mutex and pulling its cache line from each
other: the same line ping-pong as in
[§14.3.2](14-concurrency.md#1432-cache-coherence-and-false-sharing),
but now on a word they truly share, the mutex. A simple model captures the trade-off. If a job has
`w` microseconds of work and costs `o` microseconds of scheduling, the
fraction of a worker's time spent on useful work is the *efficiency*
`w/(w + o)`.

**Example 14.23** (Overhead against work per job). Assuming an overhead of
`o = 1` µs per job (a model value for a reasonably tuned scheduler; the
course's pool under the extreme contention of Example 14.15 was more than
ten times worse), the program tabulates the efficiency and the frame cost
of 2,000 jobs.

```text
--- Example 14.23: Overhead against work per job
overhead 1 us per job; efficiency w/(w+o):  w=0.1 us: 9.1%  w=1 us: 50.0%  w=10 us: 90.9%  w=100 us: 99.0%
2000 jobs per frame x 1 us = 2.0 ms of a 16.7 ms frame (12%)
```

Jobs of 100 ns are 91% overhead; jobs of 100 µs are 99% work. Overhead per
job must be small compared with work per job, so granularity is a
parameter to tune. Batching (one job per 1,024 particles, not per
particle) is the first tool; reducing `o` is the second.

#### Work-Stealing Deques

Production schedulers (Intel TBB, Cilk, the .NET thread pool, most large
engines) reduce `o` with *work stealing* (Blumofe and Leiserson 1999).
Each worker owns a *deque* (double-ended queue) of jobs and pushes and
pops at the *bottom*, LIFO: the newest job's data is still in its cache.
A worker that runs dry becomes a *thief* and steals from the *top* of
another's deque, FIFO: the oldest job, which in a recursive split is the
biggest remaining chunk. Workers mostly touch only their own deques, so
contention appears only when someone runs dry.

**Example 14.24** (A work-stealing deque, step by step). A sequential model
of one deque (a `std::deque<int>` with `push`, `pop` at the back and
`steal` at the front) runs a short script: the owner pushes six jobs and
pops two, a thief steals two. Then a fresh deque holding one job, 7, is
popped by the owner and stolen from by a thief.

```text
--- Example 14.24: A work-stealing deque, step by step
owner pushes 1..6
owner pops: 6 5   (LIFO: the freshest job, still in cache)
thief steals: 1 2   (FIFO: the oldest job)
left in the deque: 3 4
one job left: owner pop -> 7, thief steal -> empty
```

The last line is the hard case. In the Chase–Lev deque (Chase and Lev
2005) the owner's push and pop touch only the `bottom` index and thieves
advance `top` with a CAS, so the common operations take no lock. The ends
meet only when one job is left and the owner's pop and a thief's steal
both want it; a CAS on `top` decides, and exactly one side wins. The
owner's pop writes `bottom` and then reads `top`, a store followed by a
load of another variable, which is the reordering of Example 14.6; correct
C++ implementations put a `seq_cst` fence between the two.

#### Exercises

**Exercise 14.18.** Sketch a work-stealing deque's two ends, say which
operations use which index, and identify the one race that needs a CAS.

<details><summary>Answer</summary>

Jobs sit in a circular array between `top` (oldest) and `bottom`
(newest). The owner pushes by writing at `bottom` and incrementing it, and
pops by decrementing `bottom` and taking the job there. Thieves read
`top`, read the job, and try to advance `top` with a CAS; a failed CAS
means another thief or the owner took it. The race is owner-pop against
thief-steal on the last element: both want the same slot, and the owner
also resolves it with a CAS on `top`, so exactly one wins.

</details>

**Exercise 14.19.** With the overhead model of Example 14.23 (`o = 1` µs),
how much work must a job contain for 90% efficiency? If a particle update
costs 10 ns, how many particles should one job process?

<details><summary>Answer</summary>

`w/(w + 1) = 0.9` gives `w = 9` µs. At 10 ns per particle that is 900
particles per job; a power of two such as 1,024 is a natural batch size.

</details>

## Further reading

- ISO/IEC 14882:2020, *Programming languages — C++*, International
  Organization for Standardization, 2020.
- A. Williams, *C++ Concurrency in Action*, 2nd ed., Manning, 2019.
- M. Herlihy and N. Shavit, *The Art of Multiprocessor Programming*,
  Morgan Kaufmann, 2008.
- H.-J. Boehm and S. V. Adve, *Foundations of the C++ Concurrency Memory
  Model*, ACM SIGPLAN Conference on Programming Language Design and
  Implementation (PLDI), 2008.
- P. Sewell, S. Sarkar, S. Owens, F. Zappa Nardelli and M. O. Myreen,
  *x86-TSO: A Rigorous and Usable Programmer's Model for x86
  Multiprocessors*, Communications of the ACM, 2010.
- G. M. Amdahl, *Validity of the Single Processor Approach to Achieving
  Large Scale Computing Capabilities*, AFIPS Spring Joint Computer
  Conference, 1967.
- R. D. Blumofe and C. E. Leiserson, *Scheduling Multithreaded
  Computations by Work Stealing*, Journal of the ACM, 1999.
- D. Chase and Y. Lev, *Dynamic Circular Work-Stealing Deque*, ACM
  Symposium on Parallelism in Algorithms and Architectures (SPAA), 2005.
- U. Drepper, *What Every Programmer Should Know About Memory*, Red Hat,
  2007.
- J. Gregory, *Game Engine Architecture*, 3rd ed., CRC Press, 2018.
