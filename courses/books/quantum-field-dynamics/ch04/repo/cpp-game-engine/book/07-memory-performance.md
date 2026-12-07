# Chapter 7 — Memory and Performance

A game engine has about 16.7 milliseconds to produce each frame at 60 Hz,
and input, physics, animation, audio and drawing all share that budget.
Most of the time is not spent computing. It is spent waiting for data. A
modern core retires several arithmetic instructions per nanosecond, but a
load that misses every cache waits around a hundred nanoseconds, a few
hundred cycles. Whether a loop runs at the speed of its arithmetic or at
the speed of memory depends on where its data was allocated and how it is
laid out. That is the subject of this chapter.

[§7.1](07-memory-performance.md#71-the-memory-hierarchy) measures the
memory hierarchy instead of asserting it: a *pointer chase* reveals the
latency of each cache level, streaming reveals bandwidth, and Little's law
and the roofline model connect the two.
[§7.2](07-memory-performance.md#72-custom-allocators) builds the course's
`ArenaAllocator` and `ObjectPool`, explains what they replace in `new` and
`delete`, and finds the preconditions their first versions left
unchecked, which `main.cpp` now checks. [§7.3](07-memory-performance.md#73-data-layout-aos-and-soa)
compares *array of structs* (AoS) with *struct of arrays* (SoA), first with
a byte-counting traffic model and then with a measurement.
[§7.4](07-memory-performance.md#74-performance-in-the-engine) turns this
into practice: frame budgets, honest benchmarks, the standard library's own
arena, and a frame loop that never touches the heap.

After this chapter you can explain why the same arithmetic runs three times
faster in one layout than in another, write an arena and a pool that are
correct for every alignment, place objects with non-trivial destructors in
raw storage without leaking, and design a benchmark that measures what you
think it measures. The chapter builds on the C book's treatment of `malloc`
(the C book, §7.3) and of structure padding (the C book, §6.2), and on the
RAII handles and move semantics of [Chapter 2](02-classes-raii.md#24-raii-in-the-engine)
and [Chapter 6](06-move-semantics.md#64-smart-pointers-and-ownership).
[Chapter 8](08-ecs.md#82-archetypes-tables-of-columns) turns the SoA idea
into an architecture, the entity component system, and
[Chapter 14](14-concurrency.md#143-performance-amdahl-bandwidth-and-false-sharing)
meets the bandwidth ceiling again when many cores share one memory.

All examples come from `book/examples/ch07.cpp`, which includes the
course's `main.cpp` and checks every number quoted here under
AddressSanitizer and UndefinedBehaviorSanitizer. Timings are never printed:
the measured examples check only orderings and loose ratios, and measured
values in the prose come from one run on the book's platform (x86-64 Linux,
GCC 13.3, libstdc++, a 2.1 GHz Xeon with 48 KiB of L1 data cache and 2 MiB
of L2 per core and a 260 MiB shared L3).

## 7.1 The Memory Hierarchy

A processor does not read memory directly. It reads from a hierarchy of
caches, each larger and slower than the one before, with memory at the
bottom. This sub chapter describes the hierarchy, measures its latency, and
then measures bandwidth, which follows different rules.

### 7.1.1 Caches and Cache Lines

This section introduces the levels of the hierarchy and the unit in which
data moves between them.

#### The Latency Staircase

The *latency* of a memory access is the time from issuing a load to having
its value. It depends on which level holds the data:

| Level | Typical size | Typical latency |
|---|---|---|
| registers | a few hundred bytes | 0 cycles |
| L1 data cache | tens of KiB per core | 4–5 cycles |
| L2 cache | about 1–2 MiB per core | about 15 cycles |
| L3 cache | shared, tens to hundreds of MiB | 40–70+ cycles on large server meshes |
| DRAM | gigabytes | about 100 ns, hundreds of cycles |

Each step is roughly an order of magnitude larger than the one above and
several times slower. Picture an office. Registers are the papers in your
hands, L1 is the desk, L2 the shelf behind you, L3 the filing room down the
corridor, and DRAM an archive in another building, where a clerk must fetch
the box. Nobody works out of the archive; you bring what you need to the
desk and hope that what you need next is already there.

The hardware makes that hope come true by exploiting *locality*. *Temporal
locality* means that data used now is likely to be used again soon, so the
cache keeps recently used data. *Spatial locality* means that data near what
is used now is likely to be used soon, so the cache fetches neighbours
along with the requested bytes. Every technique in this chapter improves one
or the other. What matters for a program is its *working set*, the bytes it
touches repeatedly in one phase: a working set that fits in L1 makes almost
every load an L1 hit.

**Example 7.1** (Working sets in lines and pages). The program expresses
four working sets in 64-byte cache lines and 4 KiB pages, and places each
against the cache sizes of the book's platform:

```text
--- Example 7.1: Working sets in lines and pages
16 KiB        256 lines      4 pages  fits in L1d
256 KiB      4096 lines     64 pages  fits in L2
4 MiB       65536 lines   1024 pages  fits in L3
64 MiB    1048576 lines  16384 pages  fits in L3
```

These are the four sizes that
[§7.1.2](07-memory-performance.md#712-measuring-latency-with-a-pointer-chase)
measures. The 64 MiB set fits only nominally: the 260 MiB L3 is spread over
a large on-chip mesh, much of it far from any one core. On a desktop
processor with a 32 MiB L3 the same set would be served from DRAM.

#### Lines and Spatial Locality

Caches never move single bytes. They move *cache lines*, aligned 64-byte
blocks on every current x86-64 processor. A `float` load that misses L1
brings in its whole line, and the other 60 bytes ride along. If the
program uses them, one miss serves 16 floats; if not, 60 of every 64 bytes
fetched were wasted bandwidth and cache capacity.

This gives the chapter's first quantitative rule: a memory-bound loop costs
in proportion to the lines it touches, not the bytes it uses. The ratio of
used to fetched bytes is the loop's *line utilization*. In C you met this as
the reason to walk a matrix along its rows rather than down its columns (the
C book, §4.4.1).

**Example 7.2** (Useful bytes per line fetched). The program counts the
distinct lines touched when a loop reads a 16 KiB, line-aligned `float`
array with strides of 1, 2 and 16 elements:

```text
--- Example 7.2: Useful bytes per line fetched
stride  1: 4096 floats used, 256 lines fetched, 100.00% of fetched bytes used
stride  2: 2048 floats used, 256 lines fetched,  50.00% of fetched bytes used
stride 16:  256 floats used, 256 lines fetched,   6.25% of fetched bytes used
```

All three loops touch all 256 lines, so in a memory-bound regime they cost
about the same, although the third does a sixteenth of the work. The
program checks that the utilization is exactly `1/stride`. A loop that
needs only some fields of a struct reads the array with a stride, which is
the problem [§7.3](07-memory-performance.md#73-data-layout-aos-and-soa)
solves.

#### Exercises

**Exercise 7.1.** A line-aligned array holds 1000 `ParticleAoS` objects of
32 bytes each. How many cache lines does it occupy?

<details><summary>Answer</summary>

`1000 × 32 = 32 000` bytes, and `32 000 / 64 = 500` lines. Because 32
divides 64 and the array starts on a line boundary, no particle straddles
two lines. The program confirms 500.

</details>

**Exercise 7.2.** Repeat Example 7.2 with a stride of 32 floats. How many
lines are touched, and what fraction of the fetched bytes is used?

<details><summary>Answer</summary>

A stride of 32 floats is 128 bytes, so the loop touches every other line:
128 lines, each contributing one float, a utilization of `4/64 = 6.25%`.
Many processors also have an *adjacent-line prefetcher* that fetches the
other line of each 128-byte pair, so the bus may carry all 256 lines anyway.

</details>

**Exercise 7.3.** Why are cache lines neither 8 bytes nor 4096 bytes?

<details><summary>Answer</summary>

Small lines multiply the bookkeeping (each line needs a tag and state bits)
and discard spatial locality, since each miss brings in little. Huge lines
waste bandwidth and capacity on bytes never used and make *false sharing*
between cores far more likely
([§14.3.2](14-concurrency.md#1432-cache-coherence-and-false-sharing)). 64 bytes is the compromise that
measurements of real programs favoured.

</details>

### 7.1.2 Measuring Latency with a Pointer Chase

A latency table from a datasheet is an assertion. This section replaces it
with a measurement, and the difficulty is that a modern processor works hard
to hide latency.

#### Dependent Loads and Sattolo's Algorithm

Time a loop that sums a large array and the time per element is far below
the DRAM latency, because the loads are *independent*: the out-of-order
engine issues dozens before the first returns, and the hardware
*prefetcher* recognizes the sequential pattern and fetches lines early.
That loop measures bandwidth, not latency.

To measure latency, each load must depend on the previous one. A linked
list guarantees this: `p = p->next` cannot start until the previous load
has delivered `p`. To defeat the prefetcher the list must visit memory in
random order, and to touch one line per step each node fills a line:

```cpp
struct alignas(64) Node {
    Node* next;
};
```

The order is a random permutation `perm`, with `nodes[i].next =
&nodes[perm[i]]`. A random permutation, however, is a set of disjoint
cycles. If node 0 lies on a cycle of length 12, the chase loops over 12
nodes forever and measures L1 however large the array is. The permutation
must be a *single cycle* through all `n` nodes.

*Sattolo's algorithm* (1986) generates exactly that, uniformly among the
`(n−1)!` cyclic permutations. It is the Fisher–Yates shuffle with one
character changed: the swap partner of position `i` comes from `[0, i−1]`
instead of `[0, i]`.

```cpp
for (std::size_t i = n - 1; i > 0; --i) {
    std::size_t j = static_cast<std::size_t>(rng() % i);         /* j in [0, i-1] */
    std::swap(perm[i], perm[j]);
}
```

The program uses `std::mt19937_64` directly. The engine's output is fixed
by the standard (C++20 [rand.eng.mers]), but the algorithm by which
`std::uniform_int_distribution` maps it to a range is left to the
implementation (C++20 [rand.dist]), so the same seed can give different
permutations under different libraries. The modulo's bias, of order
`n/2⁶⁴`, is negligible.

**Example 7.3** (Sattolo's algorithm makes one cycle). The program follows
an 8-element Sattolo permutation from node 0, then counts the cycles of
65 536-element permutations made by both shuffles from the same seed:

```text
--- Example 7.3: Sattolo's algorithm makes one cycle
next[i] for i = 0..7: 1 3 5 4 7 0 2 6
tour from 0: 0 -> 1 -> 3 -> 4 -> 7 -> 6 -> 2 -> 5 -> 0  (8 steps)
n = 65536: Sattolo 1 cycle, Fisher-Yates 9 cycles
```

The tour visits every node before returning to 0. A uniform random
permutation of `n` elements has on average `H_n = 1 + 1/2 + … + 1/n ≈
ln n + 0.577` cycles, about 11.7 here; the Fisher–Yates permutation has 9,
and the program checks both the harmonic sum and that the count is near it.

#### The Staircase Measured

The measurement is a loop of `p = p->next` divided by the step count. The
THEORY companion's run on the book's platform measured:

| Working set | ns per load | cycles at 2.1 GHz | level |
|---|---|---|---|
| 16 KiB | 1.8 | 3.8 | L1 |
| 256 KiB | 5.7 | 12 | L2 |
| 4 MiB | 35.0 | 74 | L3 |
| 64 MiB | 129.8 | 273 | far L3 and page walks |

The first row is the L1 latency of about 4 cycles. The 64 MiB load costs 72
times as much: 273 cycles in which an out-of-order core could have retired
hundreds of instructions, had it anything independent to do. The course's
source calls a cache hit "tens of times faster" than a trip to main
memory, about 70× in this run.

**Example 7.4** (The latency staircase on this machine). The program chases
over 16 KiB, 4 MiB and 64 MiB, two million steps each, best of three runs,
and prints only facts that do not depend on the machine's exact speed:

```text
--- Example 7.4: The latency staircase on this machine
tour lengths: 256, 65536, 1048576 nodes (one per 64-byte line)
time per load: 16 KiB < 4 MiB < 64 MiB: yes
64 MiB chase more than 8x slower per load than 16 KiB: yes
```

The tour lengths confirm single cycles with one node per line. The chase
works even under AddressSanitizer, whose shadow check of a few
nanoseconds per load is small beside 130 ns.

#### Pages and the TLB

Every virtual address is translated to a physical one through the page
tables. Translations are cached in a *translation lookaside buffer* (TLB);
a miss costs a *page walk*, up to one dependent load per page-table level (four
on x86-64, five with 5-level paging), and those loads may miss the caches
too. A TLB's *reach* is its entry count times the page size. Skylake-class
Intel cores, for example, have a 64-entry first-level data TLB and a
1536-entry second-level TLB (STLB) for 4 KiB pages.

**Example 7.5** (TLB reach).

```text
--- Example 7.5: TLB reach
64-entry L1 dTLB x 4 KiB = 256 KiB; 1536-entry STLB x 4 KiB = 6 MiB
64 MiB working set: 16384 pages of 4 KiB, 32 pages of 2 MiB
```

A chase over 4 MiB stays within the STLB's reach. A chase over 64 MiB
touches 16 384 pages, so almost every load also pays a page walk, which is
why the 64 MiB point measures more than L3 latency even though the data
nominally fits in L3. With 2 MiB *huge pages* the same set needs 32
translations; programs that chase pointers over large heaps often request
them (on Linux through transparent huge pages or `madvise`).

#### Exercises

**Exercise 7.4.** A student builds the chase with an ordinary Fisher–Yates
shuffle, and the "64 MiB" point comes out as fast as L1. Explain.

<details><summary>Answer</summary>

Fisher–Yates yields several cycles, and short ones are likely. The chase
starts at node 0 and stays on node 0's cycle; if that cycle is short, its
few nodes sit in L1 whatever the array size. Sattolo's algorithm guarantees
one cycle through all nodes.

</details>

**Exercise 7.5.** For `n = 4`, enumerate every sequence of swap choices of
Sattolo's algorithm and of Fisher–Yates. How many distinct permutations
does each produce, and are all of Sattolo's single cycles?

<details><summary>Answer</summary>

Sattolo chooses `j < i` for `i = 3, 2, 1`: `3 × 2 × 1 = 6` sequences giving
6 distinct permutations, all 4-cycles, which are all `(4−1)! = 6` cyclic
permutations. Fisher–Yates chooses `j ≤ i`: 24 sequences giving all
`4! = 24` permutations. The program enumerates both.

</details>

**Exercise 7.6.** A second-level TLB has 32 entries for 2 MiB pages. What
is its reach?

<details><summary>Answer</summary>

`32 × 2 MiB = 64 MiB`, exactly the largest working set of Example 7.4.

</details>

### 7.1.3 Bandwidth, Little's Law and the Roofline

Latency is the time for one access; *bandwidth* is the bytes per second the
memory system delivers when the program asks for many at once. This
section relates the two.

#### Little's Law

Little's law (1961) holds in any stable queueing system: the average number
of items inside equals their arrival rate times the time each spends inside,

    concurrency = throughput × latency.

If 2 customers per minute reach a supermarket checkout and each spends 5
minutes there, 10 are inside on average. For memory the items are
cache-line requests.

**Example 7.6** (Little's law for one core). The program multiplies the
measured streaming bandwidth by the measured latency:

```text
--- Example 7.6: Little's law for one core
9.1 GB/s x 130 ns = 1183 bytes in flight = 18.5 lines
```

About 18 lines must be in flight at every moment. That matches the
hardware: a core has about a dozen *line-fill buffers*, which track
outstanding L1 misses, plus the L2 prefetcher's streams. It also explains
why one core cannot saturate the memory system: to go faster it would need
more requests in flight than it has buffers. Several cores together can,
which is the ceiling of
[§14.3.1](14-concurrency.md#1431-speedup-and-its-limits). Turned around, the law says what a pointer
chase is: a program with concurrency 1, whose throughput is
`64 B / 130 ns ≈ 0.5 GB/s`, eighteen times below streaming.

#### Streaming Against Chasing

Streaming reads an array from start to end. Its loads are independent and
its addresses predictable, so the out-of-order engine and the prefetcher
keep many lines in flight. THEORY's run measured 9.1 GB/s for a 256 MB
read on one core, about 7 ns per line, against 130 ns per line for the
chase.

**Example 7.7** (Streaming against chasing the same 64 MiB). The program
times a chase over 64 MiB and a sum over a 64 MiB `float` array, per line:

```text
--- Example 7.7: Streaming against chasing the same 64 MiB
streaming sum = 16777216 (one per float)
streaming more than 4x faster per line than chasing: yes
```

The sum of 2²⁴ ones proves that every element was read. Four accumulators
break the dependency chain of a single running sum, and the summing
function is compiled without sanitizer instrumentation
(`__attribute__((no_sanitize("address", "undefined")))`), which would
otherwise measure the shadow checks. Same bytes, same machine, a factor of
about 18 per line: what changed is only whether the next address was known
in advance. This is why linked lists, trees of individually allocated nodes
and arrays of pointers are slow on modern hardware, and why engines prefer
contiguous arrays.

#### The Roofline Model

The *roofline model* (Williams, Waterman and Patterson, 2009) decides
whether a loop is limited by arithmetic or by memory. Its key quantity is
*arithmetic intensity*, flops per byte of memory traffic:

    attainable FLOP/s = min(peak FLOP/s, intensity × bandwidth).

On log axes the attainable rate is a sloping line (bandwidth bound) that
meets a flat roof (compute bound) at the *ridge point*, `peak / bandwidth`.
Left of the ridge, faster arithmetic does not help; only less traffic does.
The particle update `position += velocity × dt` does 4 flops per particle
and, as [§7.3.3](07-memory-performance.md#733-the-traffic-model-meets-the-machine)
shows, moves 24 bytes in SoA layout and 64 in AoS.

**Example 7.8** (The roofline for the particle update). For a core that
retires 32 single-precision flops per cycle (two 8-wide fused multiply-add
units, as on AVX2 cores) at 2.1 GHz, and the measured 9.1 GB/s:

```text
--- Example 7.8: The roofline for the particle update
peak 67.2 GFLOP/s, bandwidth 9.1 GB/s, ridge point 7.38 flop/B
SoA: 0.167 flop/B -> 1.52 GFLOP/s (2.3% of peak)
AoS: 0.0625 flop/B -> 0.57 GFLOP/s (0.8% of peak)
```

Both layouts sit far left of the ridge, by factors of 44 and 118. The
update is memory bound in any layout: halving the arithmetic would change
nothing, halving the traffic would double the speed.

#### Exercises

**Exercise 7.7.** A core keeps 10 lines in flight against a memory latency
of 100 ns. What bandwidth can it sustain?

<details><summary>Answer</summary>

By Little's law, throughput = concurrency / latency =
`10 × 64 B / 100 ns = 6.4 GB/s`.

</details>

**Exercise 7.8.** A *hot/cold split* keeps position and velocity in a
16-byte struct and the other fields elsewhere; the update then moves 32
bytes per particle. What is its arithmetic intensity, and is it memory
bound on the machine of Example 7.8?

<details><summary>Answer</summary>

`4 / 32 = 0.125 flop/B`, 59 times left of the 7.38 ridge point: memory
bound.

</details>

## 7.2 Custom Allocators

Engines take control of allocation for speed and for predictability. This
sub chapter looks at what `new` and `delete` cost, then builds the course's
two allocators and repairs what they leave unchecked.

### 7.2.1 The Cost of the General-Purpose Heap

The general-purpose heap is a fine piece of engineering, and still the
wrong tool for the inner loop of a frame. This section explains why.

#### What a new-Expression Does

A *new-expression* such as `new Bullet{}` does two things (C++20
[expr.new]): it calls an *allocation function*, `operator new`, for raw
storage, and then initializes an object there by running the constructor.
A *delete-expression* runs the destructor and then calls `operator delete`.
In C the halves were separate: `malloc`, then initialization by hand. C++
fuses them so that an object's lifetime and its storage begin and end
together, which is what makes RAII
([§2.2.1](02-classes-raii.md#221-scope-and-destructors)) possible.

libstdc++'s default `operator new` calls `malloc`, which the C book took
apart (the C book, §7.3): chunk headers, size-class bins, per-thread caches.
Its common case takes a few tens of nanoseconds. The trouble is the rest:

- **Variance.** Now and then a call consolidates free chunks, takes a lock
  shared with another thread, or asks the kernel for memory, and then it
  takes microseconds. A frame budget cares about the worst case.
- **Scattering.** Objects allocated one at a time land wherever there is
  room, and iterating over them becomes a pointer chase.
- **Fragmentation**, the next topic.

Standard containers allocate through an *allocator* object (C++20
[allocator.requirements]), so supplying a counting allocator reveals what
a container does. `std::vector` grows geometrically so that `push_back` is
amortized constant time (the C book, §7.4.2); libstdc++ doubles, though the
factor is the implementation's choice.

**Example 7.9** (Counting a growing vector's allocations). The program
pushes 1000 `Vec2` into a vector with a counting allocator, then repeats
after `reserve`:

```text
--- Example 7.9: Counting a growing vector's allocations
push_back x 1000: 11 allocations, 16376 bytes requested in total, capacity 1024
reserve(1000) first: 1 allocation, 8000 bytes
at 60 frames/s, rebuilding the first vector every frame costs 660 allocations/s
```

The capacities are 1, 2, 4, …, 1024: eleven allocations of
`8 × (1 + 2 + … + 1024) = 8 × 2047 = 16 376` bytes. With `reserve(1000)`
there is one allocation of 8000 bytes. A temporary vector rebuilt every
frame costs 660 heap round trips per second, each a chance to hit the slow
path, for data that lives one frame.

#### Fragmentation

*External fragmentation* is free memory that cannot be used because it is
split into pieces smaller than the request: a car park with twenty free
spaces, no two adjacent, where a bus cannot park. A C++ heap cannot
defragment itself, because moving a live block would leave every pointer
to it dangling, and the language cannot find those pointers. An engine
instead avoids making holes: it allocates objects of a kind together and
frees them together.

**Example 7.10** (Free memory that cannot be used). The program models a
1024-byte heap of 16 blocks of 64 bytes, fills it, and frees every other
block:

```text
--- Example 7.10: Free memory that cannot be used
heap of 1024 bytes: 512 bytes free, largest free run 64 bytes
a 128-byte request fits: no
```

Half the heap is free and a 128-byte request still fails. A real heap would
grow instead, so fragmentation shows up as memory use that climbs while the
live data stays flat, which matters most in games that run for days.

#### Exercises

**Exercise 7.9.** How many allocations does a libstdc++ `std::vector<int>`
make while `push_back` adds one million elements, starting empty?

<details><summary>Answer</summary>

The capacities are `2⁰, 2¹, …, 2²⁰ = 1 048 576`, the first power of two
at least `10⁶`: 21 allocations, as the program's counting allocator
confirms.

</details>

**Exercise 7.10.** Why can't `malloc` move a block to close a hole, as a
compacting garbage collector does? What could an engine hand out instead
of raw pointers to make relocation possible?

<details><summary>Answer</summary>

The allocator does not know where pointers to the block are: in registers,
on the stack, inside other objects. Moving the block would leave them all
dangling. An engine can hand out *handles*, such as an index into a table
plus a generation count, resolved through the table on each use; the table
can move objects and update one entry. The pool's slot indices in
[§7.2.3](07-memory-performance.md#723-the-object-pool) and the entity
handles of [§8.3.3](08-ecs.md#833-handles-and-the-design-space) are such
handles.

</details>

### 7.2.2 The Arena Allocator

The simplest possible allocator is also the fastest: take one large block
and hand out consecutive pieces. This section builds it, gets its alignment
right, and places real objects in it.

#### Bump Allocation

The course's `ArenaAllocator` owns one buffer and an offset. Its first
version, which this section starts from, rounds the offset up to the
alignment, checks the fit, and *bumps* the offset (`main.cpp` now has the
corrected `allocate` developed later in this section):

```cpp
void* allocate(std::size_t size, std::size_t alignment)
{
    std::size_t aligned = (offset_ + alignment - 1) & ~(alignment - 1);
    if (aligned + size > capacity_) {
        return nullptr;                     /* arena exhausted */
    }
    offset_ = aligned + size;
    return buffer_ + aligned;
}

void reset() { offset_ = 0; }               /* free EVERYTHING, O(1) */
```

There is no `free` for one allocation; `reset` releases everything at once.
That is the point, not a limitation. Think of a whiteboard in a meeting:
you keep writing below the last line, never erase single words, and wipe
the board at the end. Per-frame scratch data (visible-object lists,
temporary transforms, render commands) has exactly that lifetime.
Allocation is a few integer instructions with no search, lock or header;
data allocated together is adjacent, so it is iterated with perfect spatial
locality; and nothing is freed out of order, so nothing fragments. The
class also follows the ownership rules of
[§2.4.1](02-classes-raii.md#241-ownership-and-copying): the destructor frees the
buffer, and copying is deleted, since two arenas sharing a buffer would
free it twice.

**Example 7.11** (The course's frame arena). The course's demo allocates
64 floats and 32 ints from a 1024-byte arena; the program then asks for 700
more bytes and resets:

```text
--- Example 7.11: The course's frame arena
64 floats + 32 ints: used 384 / 1024 bytes
a further 700 bytes: nullptr, used still 384
after reset: used 0 bytes
```

`64 × 4 + 32 × 4 = 384` bytes, without padding because both types have
alignment 4. The failed request leaves the arena unchanged, so the caller
can fall back: running out of frame memory is a budget error to report,
not a crash.

#### The Alignment Trick

Every type has an *alignment* (C++20 [basic.align]): its objects must start
at a multiple of `alignof(T)`, and every alignment is a power of two. The
first version rounds up with

    aligned = (offset + a − 1) & ~(a − 1).

Adding `a − 1` carries any offset that is not a multiple of `a` past the
next multiple; `~(a − 1)` is a mask with the low `log₂ a` bits clear, so
the `&` truncates down to a multiple. Together: round up, as
`(offset + a − 1) / a × a` does, but without a division (the C book, §11.3,
collects such identities).

**Example 7.12** (Rounding an offset up to an alignment). The program
checks several roundings against the division formula, packs
`char, double, char, double` into an arena, and tries an alignment that is
not a power of two:

```text
--- Example 7.12: Rounding an offset up to an alignment
offset  1, align  8 ->  8
offset  8, align  8 ->  8
offset  9, align  8 -> 16
offset  3, align  4 ->  4
offset 13, align 16 -> 16
char, double, char, double: used 32 bytes for 18 bytes of data
non-power-of-two align 6: offset 1 -> 2 (a multiple of 6? no)
```

Each `double` after a `char` costs 7 bytes of padding, the same waste as a
badly ordered struct ([§7.3.1](07-memory-performance.md#731-the-shape-of-a-particle)).
With `a = 6` the mask `~5` is not a low-bits mask, and the result is wrong.
The first version did not check its precondition; the course's arena now
returns `nullptr` for such an alignment (the program checks this), and a
debug build could assert `std::has_single_bit(alignment)` (C++20 `<bit>`).

#### Offsets Are Not Addresses

The first version aligns the *offset*, but an object needs its *address*
aligned, and the address is `buffer_ + offset`. The two agree only if the
buffer is itself aligned at least as strictly as the request.

The buffer comes from `new unsigned char[capacity]`. `operator new[]`
returns storage aligned for any object whose alignment does not exceed
`__STDCPP_DEFAULT_NEW_ALIGNMENT__` (C++20 [basic.stc.dynamic.allocation]),
and a new-expression for an `unsigned char` array keeps a fundamental
alignment (C++20 [expr.new]): 16 bytes on x86-64 Linux. A type declared `alignas(64)`, such as a counter
given its own cache line to avoid false sharing, has an *extended
alignment*. The arena rounds its offset to 64, but if the buffer starts 16
bytes past a multiple of 64, so does the object: a misaligned object,
undefined behaviour, and with aligned SIMD instructions a crash. Whether it
happens depends on where `new[]` put the buffer, so it can pass every test
and fail in production.

The fix, which the course's `main.cpp` now uses, rounds the address:

```cpp
void* allocate(std::size_t size, std::size_t alignment)
{
    if (alignment == 0 || (alignment & (alignment - 1)) != 0) {
        return nullptr;                     /* not a power of two */
    }
    const auto next = reinterpret_cast<std::uintptr_t>(buffer_ + offset_);
    const std::size_t padding = static_cast<std::size_t>(-next & (alignment - 1));
    if (padding > capacity_ - offset_ || size > capacity_ - offset_ - padding) {
        return nullptr;                     /* arena exhausted */
    }
    const std::size_t aligned = offset_ + padding;
    offset_ = aligned + size;
    return buffer_ + aligned;               /* derived from buffer_ */
}
```

Unsigned negation computes `2⁶⁴ − next`, so `-next & (a − 1)` is the
distance from `next` up to the next multiple of `a`: the same rounding,
applied to the address. The result is computed as `buffer_ + aligned`,
not by converting the integer back, which keeps the pointer's
*provenance* (the C book, §5.3). The fit tests are subtractions that
cannot overflow, since `offset_ ≤ capacity_` always holds, unlike the
first version's `aligned + size > capacity_`, which wraps for a huge
`size`.

**Example 7.13** (Offsets are not addresses). The program prints the
platform's default alignments and allocates a 64-byte-aligned
`CacheLineCounter` from the first version and from the course's current
arena:

```text
--- Example 7.13: Offsets are not addresses
alignof(std::max_align_t) = 16, __STDCPP_DEFAULT_NEW_ALIGNMENT__ = 16
alignof(CacheLineCounter) = 64
first version: second block at offset 64 (a multiple of 64)
course's arena now: address % 64 == 0: yes, used <= 1 + 63 + 64: yes
```

The first version's offset 64 is a correct offset, but only the buffer's
16-byte alignment is guaranteed (the program checks that much). The fixed
arena's address is always a multiple of 64, at the price of up to 63 bytes
of padding. For alignments up to 16 the two versions give identical
results.

#### Object Lifetime in Raw Storage

The arena returns bytes, not objects, yet the course's demo casts them to
`float*` and writes `positions[0] = 1.5f`. Is there a `float` there?

For simple types C++20 says yes. *Implicit-lifetime types* (C++20
[basic.types]) include scalars, arrays, aggregates such as `Vec2`, and
classes with a trivial destructor and at least one trivial eligible
constructor (C++20 [class.prop]; for `Vec2` its copy constructor, since its
default constructor is not trivial, [§3.1.1](03-game-math.md#311-the-vec2-struct)). Creating an array of
`unsigned char`, as `new unsigned char[capacity]` does, *implicitly
creates* objects of such types in it as needed to give the program defined
behaviour (C++20 [intro.object]). That rule, adopted for C++20 from
proposal P0593, blessed what C programmers always did with `malloc`.

A type with a non-trivial destructor, such as one holding a
`std::string`, gets no implicit creation. Its lifetime must be started with
placement new or C++20's `std::construct_at` (C++20
[specialized.construct]) and ended with `std::destroy_at` or
`std::destroy_n` (C++20 [specialized.destroy]). `reset` runs no destructors,
so objects that own memory leak if wiped. Arenas hold trivially
destructible types; anything else is destroyed by hand before `reset`.

**Example 7.14** (Constructing and destroying objects in an arena). Three
`Tracked` objects, each holding a 23-character `std::string` (longer than
libstdc++'s 15-character internal buffer, so each owns a heap block), are
constructed in arena storage and destroyed before reset:

```cpp
auto* t = static_cast<Tracked*>(arena.allocate(3 * sizeof(Tracked), alignof(Tracked)));
for (int i = 0; i < 3; ++i) std::construct_at(t + i, i);
std::destroy_n(t, 3);
arena.reset();
```

```text
--- Example 7.14: Constructing and destroying objects in an arena
trivially destructible: float yes, Vec2 yes, std::string no
t[2].name = "tracked object number 2"
constructed 3, destroyed 3 before reset
```

Without the `destroy_n` line the output would look the same, and
LeakSanitizer would report three leaked allocations, the strings' blocks,
at exit. A `static_assert(std::is_trivially_destructible_v<T>)` in
`alloc_array` would turn the rule of thumb into a compile-time check.

#### Exercises

**Exercise 7.11.** THEORY's exercise: a fresh arena serves alternating
1-byte allocations (alignment 1) and 8-byte allocations (alignment 8), ten
pairs. How many bytes are used and how many wasted?

<details><summary>Answer</summary>

Each 1-byte allocation leaves the offset at 1 modulo 8, so the next
8-aligned one skips `align − 1 = 7` bytes: each pair uses `1 + 7 + 8 = 16`
bytes for 9 of data. Ten pairs use 160 bytes, 70 of them padding. Sorting
allocations by decreasing alignment removes the waste.

</details>

**Exercise 7.12.** Find the bug. Does AddressSanitizer catch it?

```cpp
Vec2* visible = arena.alloc_array<Vec2>(n);
fill_visible(visible, n);
arena.reset();                    // end of frame
render(visible, n);               // next frame's work
```

<details><summary>Answer</summary>

`render` reads storage the arena has handed back. Once the next allocation
reuses those bytes the old objects' lifetime has ended (C++20 [basic.life])
and `render` sees another frame's data. ASan reports nothing, because the
buffer is still allocated. Debug builds can fill the buffer with a pattern
such as `0xCD` on reset to make such reads visible.

</details>

**Exercise 7.13.** The first version of the course's `alloc_array<T>(n)`
computes `n * sizeof(T)`. What happens for `T = double` and `n = SIZE_MAX / 8 + 1`?

<details><summary>Answer</summary>

`std::size_t` arithmetic is modulo `2⁶⁴` (C++20 [basic.fundamental]), so
the product wraps to 0: defined, but wrong. The arena returns a valid
pointer to zero bytes and the caller writes `n` doubles through it. Check
first: `if (n > SIZE_MAX / sizeof(T)) return nullptr;`, as `main.cpp` now
does. The program prints the wrapped product, 0.

</details>

### 7.2.3 The Object Pool

Bullets, particles and sound voices are created and destroyed one at a time
and constantly. They need an allocator that recycles single objects in
constant time: the object pool.

#### A Free List of Slot Indices

The course's `ObjectPool<T, Capacity>` pre-allocates `Capacity` objects in
a `std::array` and keeps the indices of free slots on a stack, the *free
list*. Its first version:

```cpp
T* acquire()
{
    if (free_.empty()) return nullptr;
    std::size_t index = free_.back();
    free_.pop_back();
    return &slots_[index];
}

void release(T* object)
{
    std::size_t index = static_cast<std::size_t>(object - slots_.data());
    free_.push_back(index);
}
```

Both operations are O(1) and never touch the heap; the constructor reserves
the free list once. (`main.cpp` now adds the checks developed below.) The pool is a coat-check counter: a fixed rack of
hooks, numbered tickets handed out on arrival and returned on departure.
Running out of hooks is normal, and `acquire` returns `nullptr`. Because the
free list is a stack, the most recently released slot, probably still in
L1, is the next one handed out.

**Example 7.15** (The course's bullet pool). The course's demo fires two
bullets from an 8-slot pool and releases one; the program acquires again:

```text
--- Example 7.15: The course's bullet pool
fired 2 bullets: 6 / 8 slots left
released one: 7 slots available
next acquire reuses the released slot: yes
b1 is slot 0, b2 is slot 1
```

The constructor pushes indices 7 down to 0, so slot 0 is handed out first.
`release(b1)` recovers index 0 by pointer subtraction, and the next
`acquire` returns that slot again.

#### The Preconditions of release

The subtraction `object - slots_.data()` is defined only if both pointers
point into the same array (C++20 [expr.add]). Releasing a bullet from the
stack or from another pool is undefined behaviour at once. Releasing the
same bullet twice is defined but disastrous: its index enters the free list
twice, and two later `acquire` calls return the same slot. The first
version detects neither.

A checked pool, as the course's `ObjectPool` now is, detects both. The range test has a trap of its own:
comparing unrelated pointers with `<` gives an unspecified result (C++20
[expr.rel]), while `std::less<const T*>` is guaranteed to yield a
consistent total order over all pointers (C++20 [comparisons.general]). A
flag per slot, `live_[index]`, set by `acquire`, catches double release:

```cpp
bool release(const T* object)
{
    std::less<const T*> before;
    if (before(object, slots_.data()) || !before(object, slots_.data() + Capacity)) {
        return false;                       /* not one of ours */
    }
    std::size_t index = static_cast<std::size_t>(object - slots_.data());
    if (!live_[index]) {
        return false;                       /* already released */
    }
    live_[index] = false;
    free_.push_back(index);
    return true;
}
```

The subtraction now runs only after the range test, so it is always
defined.

**Example 7.16** (A pool that checks release). The program releases one
bullet of the course's pool twice and then a bullet on the stack:

```text
--- Example 7.16: A pool that checks release
first release: accepted, second release of the same bullet: rejected, foreign bullet: rejected
available: 4 / 4
```

The pool stays intact, four free slots once each. Engines keep such
checks at least in debug builds; they cost a branch and a byte per slot.

#### Stale State

The first version constructs its `std::array<T, Capacity>` once, and its
`acquire` hands out each slot as its last user left it. For a type with
invariants, the "new" object begins in the old one's final state.

**Example 7.17** (A recycled bullet remembers). The program moves a bullet
to (5, 5), releases it and acquires again, from the first version and from
the course's current pool, whose `acquire` assigns `T{}` to the slot:

```text
--- Example 7.17: A recycled bullet remembers
first-version pool, reacquired slot: pos = (5, 5)
course's pool now, reacquired slot: pos = (0, 0)
```

A more general pool stores raw aligned storage and calls `std::construct_at`
in `acquire` and `std::destroy_at` in `release`, as Example 7.14 did; then
`T` need not even be default-constructible.

#### Exercises

**Exercise 7.14.** For `ObjectPool<Bullet, 1024>`, how many bytes do the
slots take and how many does the free list reserve? How could the free list
cost nothing?

<details><summary>Answer</summary>

`sizeof(Bullet) = 16`, so the slots take 16 384 bytes and the
`std::vector<std::size_t>` free list `1024 × 8 = 8192` bytes, 50% overhead
(the current pool's `live_` flags add 1024 more).
An *intrusive* free list stores the next free index inside each free slot
(a slot is either a live object or a link, never both) plus one head index,
provided `sizeof(T)` is at least the size of an index.

</details>

**Exercise 7.15.** Predict: acquire `a`, `b`, `c` from a fresh course pool,
release `b`, then `a`, then acquire `d` and `e`. Which slots are `d` and
`e`?

<details><summary>Answer</summary>

The free list is a stack with `a`'s index on top and `b`'s below it, so
`d == a` and `e == b`. The program confirms both.

</details>

**Exercise 7.16.** What goes wrong if the game keeps a `T*` to a released
bullet, and how would a *generational handle* (an index plus a generation
counter) prevent it?

<details><summary>Answer</summary>

The stale pointer still points at a valid slot, which may since belong to
another bullet; writes through it corrupt that bullet, and no sanitizer can
tell. A handle stores the slot's generation at acquisition, and the pool
increments the generation on every release, so resolving a stale handle
fails. [§8.3.3](08-ecs.md#833-handles-and-the-design-space) uses the same
idea for entities.

</details>

## 7.3 Data Layout: AoS and SoA

The allocators decide where objects live; layout decides how their bytes
are arranged. This sub chapter reads the course's particle, compares the
two layouts of a particle system, and predicts and measures the difference.

### 7.3.1 The Shape of a Particle

This section reads the particle's layout with `offsetof`, `sizeof` and
`alignof`.

#### Fields, Padding and Size

The course's particle is

```cpp
struct ParticleAoS {
    Vec2 position;
    Vec2 velocity;
    float lifetime = 0.0f;
    float size = 1.0f;
    std::uint32_t color = 0xFFFFFFFF;
    bool active = true;
};
```

The layout rules are C's (the C book, §6.2): members in declaration order,
each at a multiple of its alignment, the size rounded up to a multiple of
the largest member alignment. C++ requires members of the same access
control to be at increasing addresses (C++20 [class.mem]), and the Itanium
ABI fixes the rest. `offsetof` is defined for *standard-layout* classes
(C++20 [support.types.layout]); `ParticleAoS` is one, and the program
`static_assert`s it.

**Example 7.18** (The layout of ParticleAoS).

```text
--- Example 7.18: The layout of ParticleAoS
position 0, velocity 8, lifetime 16, size 20, color 24, active 28
fields 29 bytes, sizeof 32, alignof 4, tail padding 3, particles per line 2
```

Twenty-nine bytes round up to 32 so that the next array element is aligned
too, and two particles fill a line. The update `position += velocity * dt`
uses the first 16 bytes of each: half of every line it fetches, which is
Example 7.2's stride problem in struct form.

#### Member Order

Padding depends on order. A `char` before a `double` needs 7 bytes of
padding, and a trailing `char` forces 7 more of tail padding. Put the widest
member first and the padding gathers at the end, where it can merge.

**Example 7.19** (Member order and padding).

```text
--- Example 7.19: Member order and padding
{char, double, char}: sizeof 24;  {double, char, char}: sizeof 16
```

The same 10 bytes of data cost 24 or 16. Across a million objects that is
8 MB of memory and of line traffic in every loop over them. Order members
by decreasing alignment unless a file format or hardware interface fixes
the layout; `ParticleAoS` already does.

#### Exercises

**Exercise 7.17.** What are the sizes of
`struct { bool active; double x; bool visible; float t; }` and of the same
members reordered as `double, float, bool, bool`?

<details><summary>Answer</summary>

First: `active` at 0, `x` at 8, `visible` at 16, `t` at 20, size 24.
Reordered: `x` at 0, `t` at 8, the bools at 12 and 13, size 16. The
program checks 24 and 16.

</details>

**Exercise 7.18.** Why doesn't the compiler reorder members itself to
minimize padding?

<details><summary>Answer</summary>

The language forbids it: members with the same access control keep
declaration order (C++20 [class.mem]), and C requires it for all members.
Binary file formats, network packets, structures shared with C or hardware,
and separately compiled translation units all depend on one predictable
layout.

</details>

### 7.3.2 Two Layouts of the Same Data

There are two natural ways to store many particles. This section describes
both, runs the course's comparison, and examines one suspicious column.

#### Rows and Columns

*Array of structs* (AoS) stores whole particles one after another,
`std::vector<ParticleAoS>`. *Struct of arrays* (SoA) gives each field its
own array:

```cpp
struct ParticlesSoA {
    std::vector<Vec2> position;
    std::vector<Vec2> velocity;
    std::vector<float> lifetime;
    std::vector<float> size;
    std::vector<std::uint32_t> color;
    std::vector<bool> active;
};
```

Think of a spreadsheet. AoS stores it row by row: to read one column you
scroll through every row and skip the cells you don't want. SoA stores it
column by column: a loop that needs two columns reads exactly those two.
Object-oriented design produces AoS, because a class bundles everything
about one entity; *data-oriented design* (Acton, 2014), which
[§5.4.2](05-polymorphism.md#542-static-polymorphism-and-data-oriented-layout)
met as an alternative to virtual dispatch, asks which fields each loop
reads and groups data by access. AoS still wins when a loop needs
most fields of one object, such as an editor inspecting one particle; SoA
wins when a loop reads a few fields of many objects, which is what every
per-frame system does. The course groups `x` and `y` into `Vec2` columns, a
middle ground. The cost of SoA is bookkeeping: adding a particle pushes to
every column, and all columns must keep the same length.

**Example 7.20** (The course's AoS and SoA agree). The program runs the
course's comparison without its timers: 200 000 particles, 20 steps of
`position += velocity * dt` with `dt = 1/60`, in both layouts:

```text
--- Example 7.20: The course's AoS and SoA agree
200000 particles x 20 steps: checksums 0.33 / 0.33
all 200000 positions bit-identical: yes
```

The last particle, index 199 999, has velocity `(0.99, 0.5)`, so its `x` is
`0.99 × 20/60 = 0.33`. The course prints the checksums so that the compiler
cannot delete the loops. Both layouts do the same floating-point operations
in the same order, so every result agrees to the last bit, a test the
program can check exactly.

#### The Trouble with vector<bool>

The course's `active` column is a `std::vector<bool>`, which the standard
specializes (C++20 [vector.bool]) to pack one flag per bit. There is then
no `bool` object to refer to, so `v[i]` returns a *proxy* of type
`std::vector<bool>::reference` that remembers a word and a bit.

**Example 7.21** (vector<bool> is not a container of bool).

```text
--- Example 7.21: vector<bool> is not a container of bool
vector<bool>::reference is bool&: no
200000 flags: vector<bool> stores 25000 bytes, vector<char> 200000 bytes
```

libstdc++ packs the flags into 3125 64-bit words, 25 000 bytes. As a hot
SoA column that has three costs. Every write is a read-modify-write of a
whole word. Generic code taking `bool&` or `bool*` does not compile. And
threads writing neighbouring flags write the same word, a data race,
whereas distinct elements of any other vector may be written concurrently
(C++20 [container.requirements.dataraces]). The usual replacement is
`std::vector<std::uint8_t>`.

#### Exercises

**Exercise 7.19.** THEORY's exercise: why does `std::vector<bool>` make a
poor SoA column for a hot flag?

<details><summary>Answer</summary>

It is a bit-packed proxy container: no `bool*`, read-modify-write of shared
words on every store, and races between threads that write neighbouring
flags. A byte per flag costs eight times the memory and avoids all three.

</details>

**Exercise 7.20.** Write `void add_particle(ParticlesSoA& s, Vec2 p, Vec2 v)`
and state the invariant it must keep.

<details><summary>Answer</summary>

Push one value onto every column: `s.position.push_back(p);
s.velocity.push_back(v); s.lifetime.push_back(0.0f); s.size.push_back(1.0f);
s.color.push_back(0xFFFFFFFF); s.active.push_back(true);`. All six columns
must have the same size, so that index `i` names the same particle in each.
Making the columns private, with only `add` and `remove` members, turns
this into a class invariant
([§2.1.2](02-classes-raii.md#212-encapsulation-and-invariants)) that
outside code cannot break.

</details>

### 7.3.3 The Traffic Model Meets the Machine

This section predicts the speed difference by counting bytes, measures it,
and explains why the measurement beats the prediction.

#### Counting Bytes per Particle-Step

The update is memory bound
([§7.1.3](07-memory-performance.md#713-bandwidth-littles-law-and-the-roofline)),
so its time follows the bytes it moves. Per particle and step:

- **AoS.** The loop reads the first 16 bytes of each 32-byte particle, but
  since two particles share a line and both are read, every line is
  fetched: 32 bytes in. Every line is also dirtied by the writes to the
  position, and a dirty line is written back whole: 32 bytes out. Total 64.
- **SoA.** The loop reads four `float` columns, 16 bytes, and writes back
  two, 8 bytes. Total 24.

For a bandwidth-bound loop the model predicts `64 / 24 = 2.67`.

**Example 7.22** (Line traffic per particle-step). The program checks the
model by brute force: for 1024 particles it lists the byte offsets each
layout touches, counts distinct lines and converts back to bytes per
particle, including the hot/cold split of Exercise 7.8:

```text
--- Example 7.22: Line traffic per particle-step
AoS (32 B):      read 32 B, write back 32 B, total 64 B
hot/cold (16 B): read 16 B, write back 16 B, total 32 B
SoA (4 floats):  read 16 B, write back  8 B, total 24 B
predicted AoS/SoA speedup for a bandwidth-bound loop: 2.67x
```

The hot/cold split fetches no unused bytes, but writes back the velocity
it never changed, because velocity shares lines with position.

#### The Measurement

The THEORY companion measured 4 000 000 particles, 10 steps, on the book's
platform at `-O2`, with a flattened 32-byte particle and four `float`
columns:

| Layout | time | line traffic | rate |
|---|---|---|---|
| AoS | 74.5 ms | 64 B × 4·10⁷ | 34.4 GB/s |
| SoA | 24.1 ms | 24 B × 4·10⁷ | 39.8 GB/s |

The speedup is `74.5 / 24.1 = 3.09`, against the model's 2.67. Both rates
exceed the 9.1 GB/s streaming figure because the arrays, 128 MB and 64 MB,
live mostly in the 260 MiB L3. An earlier run on the same host measured
4.22×: the ratio moves with vectorization and clock frequency, the
direction does not.

**Example 7.23** (AoS against SoA at four million particles). The program
repeats the experiment. Its kernels are compiled without sanitizer
instrumentation, and at the book build's `-O1` GCC does not vectorize them:

```text
--- Example 7.23: AoS against SoA at four million particles
AoS array 128 MB, SoA columns 4 x 16 MB
results bit-identical: yes
SoA faster than AoS by more than 1.5x: yes
```

SoA wins by well above the loose threshold the program checks, about 3× on
the book's platform. A working set that fits in L1 would show almost no
difference, because the loop would no longer be bandwidth bound.

#### Why SoA Beats the Model

The model counts bytes, not instructions. A *SIMD* (single instruction,
multiple data) instruction applies one operation to several values in a
wide register. Baseline x86-64 includes SSE2, whose 128-bit registers hold
4 floats (`-mavx2` adds 256-bit registers holding 8). SoA columns are what
SIMD loads want: 4 consecutive `px` are 16 consecutive bytes, one `movups`.

The assembly GCC 13 produced for THEORY's `-O2` build shows it. The SoA
loop handles 4 particles per iteration with four 16-byte loads, two
`mulps`, two `addps` and two 16-byte stores. The AoS loop handles one
particle per iteration, pairing `px` with `py` and `vx` with `vy` as
2-lane vectors: two 8-byte loads (`movq`), one `mulps`, one `addps` and an
8-byte store (`movlps`), the "strided, partial loads" of the THEORY
companion.

**Example 7.24** (Memory instructions per four particles).

```text
--- Example 7.24: Memory instructions per four particles
floats per 128-bit SSE register: 4
SoA, 4 lanes: 6 loads/stores; AoS, 2 lanes: 12; ratio 2
```

Fewer instructions per particle let the core run further ahead and keep
more loads in flight, which by Little's law means more bandwidth: SoA
reached 39.8 GB/s of traffic, AoS 34.4. SoA moves fewer bytes *and* moves
them faster, and the product `2.67 × 39.8/34.4 ≈ 3.09` is the measured
speedup.

Vectorization is not automatic. GCC vectorized THEORY's SoA loop at `-O2`
because it had been inlined where the four arrays were visibly distinct and
the trip count, 4 000 000, was a known multiple of 4. The same loop as a
separate function taking four `std::vector<float>&` stays scalar at `-O2`:
the vectors might share storage, and GCC's `-O2` cost model adds neither
run-time overlap checks nor a remainder loop. At `-O3` it is vectorized.
When a hot loop matters, read its assembly (`-S`, or Compiler Explorer)
rather than assume. Contiguous columns of one type are what SIMD hardware
wants, and that is the second half of the case for the entity component
system's tables of columns ([§8.2.2](08-ecs.md#822-tables-rows-and-iteration)).

#### Exercises

**Exercise 7.21.** THEORY's exercise: predict the hot/cold layout's traffic
and its speed relative to AoS and SoA.

<details><summary>Answer</summary>

16 bytes in and 16 dirty bytes out: 32 bytes, between the two. A
bandwidth-bound loop runs `64/32 = 2.0` times faster than AoS and
`32/24 ≈ 1.33` times slower than SoA. Going further, an *AoSoA* layout
stores blocks of, say, 8 particles as small SoA tiles.

</details>

**Exercise 7.22.** A designer adds 32 bytes of rarely used data, making
`sizeof(ParticleAoS)` 64. Predict the AoS traffic per particle-step and the
model's AoS/SoA ratio.

<details><summary>Answer</summary>

Each particle fills a line, read and dirtied: 128 bytes, while SoA stays at
24, a ratio of `128/24 ≈ 5.33`. This is the course demo's remark "SoA wins
as unused fields grow" made quantitative.

</details>

**Exercise 7.23.** Why does Example 7.20 demand bit-identical results
rather than a tolerance, and when would that be wrong?

<details><summary>Answer</summary>

Both loops apply the same operations to the same `float` values in the
same order, and IEEE 754 arithmetic is deterministic for a given sequence,
so the results must be identical; a tolerance would hide a bug such as
updating the wrong column. It would be wrong if one version reassociated
the arithmetic (a vectorized reduction, `-ffast-math`), because
floating-point addition is not associative.

</details>

## 7.4 Performance in the Engine

The last sub chapter turns the measurements into practice: what a frame can
afford, how to measure without fooling yourself, and how the standard
library supports the allocation patterns of
[§7.2](07-memory-performance.md#72-custom-allocators).

### 7.4.1 Budgets and Honest Measurement

Performance work starts with a budget and a trustworthy measurement. This
section supplies both.

#### The Frame Budget

At 60 frames per second a frame has `1000/60 ≈ 16.667` ms for everything.
Expressing costs in that budget makes the numbers of
[§7.1](07-memory-performance.md#71-the-memory-hierarchy) concrete.

**Example 7.25** (The frame budget in cache misses).

```text
--- Example 7.25: The frame budget in cache misses
frame at 60 Hz: 16.667 ms
dependent misses that fill it: 166667 at 100 ns, 128205 at 130 ns
```

About 130 000 dependent misses fill a frame. A scene graph of individually
allocated nodes, visited by following pointers, can pay one miss per node:
10 000 nodes cost 8% of the frame before any work is done. The same 10 000
transforms in a contiguous array stream in microseconds. This is the
quantitative reason behind the course's principles "no heap allocation on
the hot path" and "data laid out for the CPU cache".

#### Clocks, Repetition and Dead Code

`std::chrono` offers three clocks. `system_clock` is wall-clock time and
can jump when the system time is adjusted, so an interval can come out
negative. `steady_clock` is *monotonic*, never decreasing (C++20
[time.clock.steady]), and is the clock for intervals.
`high_resolution_clock` is the one with the shortest tick and may be an
alias of either (C++20 [time.clock.hires]).

**Example 7.26** (Which clock to time with).

```text
--- Example 7.26: Which clock to time with
steady_clock::is_steady = yes
system_clock::is_steady = no
high_resolution_clock is system_clock here: yes
steady_clock tick: 1/1000000000 s
```

On libstdc++ the clock whose name sounds right for benchmarks is the
non-steady `system_clock`. The course uses `steady_clock`, as does the
game loop of [§9.1.2](09-game-loop.md#912-stdchrono-durations-time-points-and-clocks). A clock is not yet a benchmark; three more rules
make one honest:

1. **Repeat and take the minimum.** Interference only adds time, so the
   minimum of several runs estimates the undisturbed cost. The book's
   program takes the best of three.
2. **Warm up.** The first pass pays for page faults and cold caches;
   Example 7.4 walks the whole cycle once before timing.
3. **Use the result.** The compiler deletes computations whose results are
   unused. The course prints checksums for this reason.

The build must also match the question: a sanitizer or `-O0` build measures
the instrumentation, not the algorithm, which is why the book's checked
program asserts only loose ratios.

#### Exercises

**Exercise 7.24.** What is the frame budget of a 144 Hz display?

<details><summary>Answer</summary>

`1000/144 ≈ 6.944` ms, enough for only about 53 000 dependent misses at
130 ns.

</details>

**Exercise 7.25.** A student's benchmark reports that summing 64 MiB takes
0 ns at `-O2`. Explain and fix.

```cpp
auto t0 = std::chrono::steady_clock::now();
float s = 0;
for (float x : data) s += x;
auto t1 = std::chrono::steady_clock::now();
std::printf("%f ns\n", std::chrono::duration<double, std::nano>(t1 - t0).count());
```

<details><summary>Answer</summary>

`s` is never used, so the compiler removes the loop: the as-if rule (C++20
[intro.abstract]) permits any transformation that leaves observable
behaviour unchanged. Print `s` after the second reading, or pass it to an
opaque sink such as a `volatile` store, and take the minimum of several
runs.

</details>

### 7.4.2 Allocators in the Standard Library and the Frame

Since C++17 the standard library has an arena of its own that plugs into
the standard containers. This section introduces it and ends the chapter
with a frame loop that allocates without the heap.

#### Polymorphic Memory Resources

`<memory_resource>` (C++20 [mem.res]) defines an abstract class
`std::pmr::memory_resource`, with virtual `do_allocate`, `do_deallocate`
and `do_is_equal`, and containers such as `std::pmr::vector<T>` that
allocate through a pointer to one. The container's type does not depend on
the resource: the choice is made at run time, through the virtual dispatch
of [§5.3.1](05-polymorphism.md#531-load-load-indirect-branch). `std::pmr::monotonic_buffer_resource` (C++20
[mem.res.monotonic.buffer]) is the standard arena. It bumps through an
initial buffer, ignores individual deallocations, releases everything when
destroyed, and asks an *upstream* resource, by default the heap, when the
buffer runs out.

**Example 7.27** (A monotonic buffer in front of the heap). The program
gives a `std::pmr::vector<int>` a monotonic resource over a stack buffer,
whose upstream counts allocations, and pushes 100 `int`s:

```cpp
alignas(16) std::byte buf[4096];
std::pmr::monotonic_buffer_resource arena(buf, sizeof buf, &heap);
std::pmr::vector<int> v(&arena);
for (int i = 0; i < 100; ++i) v.push_back(i);
```

```text
--- Example 7.27: A monotonic buffer in front of the heap
4096-byte buffer, 100 push_backs: upstream allocations 0
64-byte buffer, 100 push_backs: went upstream: yes
```

With 4096 bytes the vector's eight requests (capacities 1, 2, …, 128,
`4 × 255 = 1020` bytes in all) never reach the heap. With 64 bytes the
arena fetches more from upstream: still correct, no longer heap-free. The
abandoned blocks of each growth step stay in the buffer until the resource
dies; a monotonic resource, like the course's arena, trades memory for
speed.

#### A Frame Loop on an Arena

The pattern that ties the chapter together is the per-frame arena: one
arena created at startup, scratch data allocated from it during the frame,
one `reset` at the end.

**Example 7.28** (A frame loop on the course's arena). Three frames each
allocate a `Vec2` and an `int` of scratch per particle, for 4, 8 and 12
particles, from one 1024-byte arena:

```text
--- Example 7.28: A frame loop on the course's arena
frame with  4 particles: used  48 bytes, after reset 0
frame with  8 particles: used  96 bytes, after reset 0
frame with 12 particles: used 144 bytes, after reset 0
largest frame that fits in 1024 bytes: 85 particles
```

Each particle costs `8 + 4 = 12` bytes, so the largest frame has
`⌊1024/12⌋ = 85` particles; the program checks that 85 fit and 86 do not.
A real engine sizes the arena from its worst measured frame plus a margin,
and reports exhaustion loudly in development builds. Every frame starts
from empty, so memory use stays flat for as long as the game runs: no
fragmentation, no growth, no allocator call that can stall. Data that must
outlive its frame, such as a render thread's command list, goes into two
arenas used alternately, *double buffering*.

#### Exercises

**Exercise 7.26.** Give a `std::pmr::vector<int>` a counting resource
directly, without a monotonic buffer, and push 1000 elements. How many
allocations, and how many bytes in total?

<details><summary>Answer</summary>

Capacities 1, 2, 4, …, 1024 as in Example 7.9: 11 allocations of
`4 × 2047 = 8188` bytes in total. The program counts both.

</details>

**Exercise 7.27.** The renderer draws frame `k` on its own thread while the
game builds frame `k + 1`. Design the arenas for the render command lists
and say when each is reset.

<details><summary>Answer</summary>

Two arenas, A and B. The game writes frame `k + 1` into A while the
renderer reads frame `k` from B. At the frame boundary the renderer
signals that it has finished B, the roles swap, and B is reset just before
the game writes into it. Resetting B while the renderer still reads it
would be Exercise 7.12's bug across threads, plus a data race; the
hand-over needs the synchronization of
[§14.2.1](14-concurrency.md#1421-mutexes-and-condition-variables).

</details>

## Further reading

- ISO/IEC 14882:2020, *Programming languages — C++*, International
  Organization for Standardization, 2020.
- U. Drepper, *What Every Programmer Should Know About Memory*, Red Hat,
  2007.
- J. L. Hennessy and D. A. Patterson, *Computer Architecture: A
  Quantitative Approach*, 6th ed., Morgan Kaufmann, 2019.
- S. Williams, A. Waterman and D. Patterson, *Roofline: An Insightful
  Visual Performance Model for Multicore Architectures*, Communications of
  the ACM, 2009.
- J. D. C. Little, *A Proof for the Queuing Formula: L = λW*, Operations
  Research, 1961.
- S. Sattolo, *An Algorithm to Generate a Random Cyclic Permutation*,
  Information Processing Letters, 1986.
- J. Gregory, *Game Engine Architecture*, 3rd ed., CRC Press, 2018.
- R. Nystrom, *Game Programming Patterns*, Genever Benning, 2014.
- M. Acton, *Data-Oriented Design and C++*, CppCon, 2014.
- B. Stroustrup, *The C++ Programming Language*, 4th ed., Addison-Wesley,
  2013.
