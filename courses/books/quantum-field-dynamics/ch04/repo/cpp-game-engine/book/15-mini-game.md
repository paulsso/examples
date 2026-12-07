# Chapter 15 — The Mini Game

Fourteen chapters built an engine one subsystem at a time: resource handles,
a math library, generic containers, polymorphic interfaces, allocators, an
entity component system, a game loop, an event bus, collision, a renderer,
pathfinding and a job system. This chapter puts them in one loop and asks
what changes when they run together. The course's answer is *Asteroid
Dodge*, about sixty lines in `run_mini_game`: asteroids fall down a 24 × 7
character field, and the player, an `@` on the bottom row, steps left and
right to avoid them. It is small enough to trace by hand and complete
enough to show the canonical frame of every real-time game:
**input → update → collision → render**.

A game that works is only the first requirement. The second is that it is
*deterministic*: the same seed and the same inputs produce the same game,
bit for bit, every time and on every machine. Determinism is what makes a
replay file a few dozen bytes instead of megabytes, what lets two players
on different continents run the same battle by sending only their key
presses (*lockstep* networking), and what turns a bug report into a test
case. It is a property of the whole stack. The random number generator,
the order in which a hash map yields its elements, the order in which
threads finish, and the order in which the compiler adds floating-point
numbers can each break it silently, and a one-bit difference grows until
the two games no longer resemble each other.

After this chapter you can read a game loop as a pipeline; rewrite a game
as a pure step function of state, input and random stream; choose
random-number code whose output the standard fixes; find hidden inputs
such as iteration and thread completion order; explain why floating-point
sums depend on their order; detect a desync at the frame where it happens;
and build replays, lockstep peers and whole-engine tests. All examples come
from `book/examples/ch15.cpp`, which includes the course's `main.cpp` and
checks every number quoted here under AddressSanitizer and
UndefinedBehaviorSanitizer, on x86-64 Linux with GCC 13.3 and libstdc++.

## 15.1 Asteroid Dodge: The Engine in One Loop

This sub chapter reads the course's game as it stands: what one frame
does, which earlier chapter supplies each piece, and which details of the
loop are really rules of the game.

### 15.1.1 One Frame: Input, Update, Collision, Render

The section runs `run_mini_game`, captures its output, and rebuilds it as
a replica that can be inspected frame by frame.

#### The Game and Its Rules

`run_mini_game` sets up a 24 × 7 `ConsoleRenderer`, seeds a Mersenne
Twister with 42, places the player at column 12 of the bottom row, and
plays twelve frames from the scripted keystrokes `"..add.dda.aa"`: `'a'`
steps two columns left, `'d'` two columns right, `'.'` stays. The loop body
is four numbered blocks, of which the first two are:

```cpp
/* 1. INPUT — translate the key into movement, clamped to the field. */
char key = script[frame];
if (key == 'a') player_x = std::max(0, player_x - 2);
if (key == 'd') player_x = std::min(W - 1, player_x + 2);

/* 2. UPDATE — spawn on even frames, everything falls one row. */
if (frame % 2 == 0) {
    asteroids.push_back({ spawn_column(rng), 0 });
}
for (Asteroid& a : asteroids) {
    a.y += 1;
}
```

Collision then sorts every asteroid into one of three bins: on the
player's tile (a hit), below the bottom row (dodged), or still falling (a
survivor). Rendering clears the frame buffer, draws each asteroid as `*`,
the player as `@` and a score line over row 0, and calls `present()`.

Picture an assembly line with four stations. The game state passes every
station once per frame, and each station does only its own job: the input
station never draws, the renderer never moves anything. That discipline is
what lets later sections swap a station (scripted input for a keyboard,
the console for a GPU) without touching the others.

**Example 15.1** (The course's game, captured). The program runs
`run_mini_game` twice with `std::cout` redirected into a string, prints
the last frame of the first run and compares the two runs. Redirection is
a small RAII class: the constructor swaps the stream's buffer for a string
buffer and the destructor swaps it back, so the redirection ends at the
closing brace even if the game throws.

```cpp
class CoutCapture {
public:
    CoutCapture() : old_(std::cout.rdbuf(buf_.rdbuf())) {}
    ~CoutCapture() { std::cout.rdbuf(old_); }
    std::string str() const { return buf_.str(); }
private:
    std::ostringstream buf_;   // declared first, so constructed first
    std::streambuf* old_;
};
```

```text
--- Example 15.1: The course's game, captured
frame 12 (input 'a'):
+--------------------------+
| dodged:3 hits:0          |
|                          |
|                   *      |
|                          |
|                  *       |
|                          |
|     *       @            |
+--------------------------+
final score — dodged: 3, hits: 0. Same seed + same inputs = same result: deterministic!
frames printed: 12, bytes of output: 3477, second run identical: yes
```

Two runs produce the same 3477 bytes. The class relies on a rule worth
knowing: members are initialised in the order of their *declaration*, not
the order of the initialiser list (C++20 [class.base.init]; see
[§2.3.1](02-classes-raii.md#231-members-in-declaration-order)). `buf_` must
exist before `old_`'s initialiser calls `buf_.rdbuf()`, so it is declared
first; swap the declarations and the initialiser would use an object whose
lifetime has not begun. This is [Chapter 2](02-classes-raii.md)'s RAII
applied to a borrowed resource: like a hotel key card, the redirection is
valid exactly as long as the guard object lives.

#### Reading the Loop as a Pipeline

To study the game, the program moves the loop body into a function
`step(GameState&, char key, std::size_t frame, std::mt19937&, Column&)`.
`GameState` holds `player_x`, the vector of asteroids and the two
counters; `Column` is the rule that turns a random number into a column.
The body is the course's four blocks with the locals moved into the
struct. A replica is only
useful if it is faithful, so the program renders each state through the
same `ConsoleRenderer` and compares the text with the course's output.

**Example 15.2** (The replica, frame by frame). With the course's
`std::uniform_int_distribution` as the column rule, the replica prints the
player's column, the spawn column (on the odd frame numbers, counting from
1), the asteroids alive, and the score.

```text
--- Example 15.2: The replica, frame by frame
frame key player spawn alive dodged hits
    1   .      12     8     1      0    0
    2   .      12     -     1      0    0
    3   a      10    19     2      0    0
    4   d      12     -     2      0    0
    5   d      14    22     3      0    0
    6   .      14     -     3      0    0
    7   d      16     4     3      1    0
    8   d      18     -     3      1    0
    9   a      16    17     3      2    0
   10   .      16     -     3      2    0
   11   a      14    18     3      3    0
   12   a      12     -     3      3    0
replica's 12 rendered frames equal run_mini_game's byte for byte: yes
```

An asteroid spawned in frame `k` is at row 1 at the end of that frame
(it spawns at row 0 and falls at once), reaches the bottom row 6 in frame
`k + 5`, and leaves in frame `k + 6`: the first one, column 8, is dodged
in frame 7. The program also asserts a conservation law in every frame:
spawned = alive + dodged + hits, the same bookkeeping as the
time-conserving accumulator of
[§9.2.1](09-game-loop.md#921-the-accumulator-loop). Such checks
cost nothing and catch an asteroid that is both counted and kept.

#### Exercises

**Exercise 15.1.** Can an asteroid ever be drawn on row 0 of the course's
game? Give two independent reasons from the code.

<details><summary>Answer</summary>

No. An asteroid spawns at `y = 0` and falls one row before anything is
drawn, so the smallest `y` rendered is 1. And in columns 0 to 14
of row 0, where the 15-character score line lies, it would be overwritten,
because the line is drawn after the asteroids. Row 0 is in
effect the game's heads-up display.

</details>

**Exercise 15.2.** Using Example 15.2's table, state the conservation law
for frame 12 with numbers, and say which frame first has an asteroid on
the bottom row.

<details><summary>Answer</summary>

Six asteroids were spawned (frames 1, 3, 5, 7, 9, 11), and at frame 12
there are 3 alive, 3 dodged and 0 hits: `6 = 3 + 3 + 0`. The asteroid
spawned in frame 1 reaches row 6 in frame 6 (`k + 5`), at column 8 while
the player is at 14, and is counted as dodged in frame 7.

</details>

**Exercise 15.3.** Can a change of exactly one key in the 12-frame script
make the player get hit?

<details><summary>Answer</summary>

No. The random columns do not depend on the keys, so the asteroids reach
row 6 as before: column 8 at frame 6, 19 at frame 8, 22 at frame 10 and 4
at frame 12 (`k + 5`). The player starts on an even column and moves in
steps of 2, so column 19 is out of reach. One changed key shifts the
player's later path by 2 (`'.'` ↔ a move) or 4 (`'a'` ↔ `'d'`), which cannot
bridge the gaps 14 → 8, 16 → 22 or 12 → 4. The program tries all 24
single-key changes and finds no hit.

</details>

### 15.1.2 Which Chapter Built Each Piece

The mini game is short because the hard parts live elsewhere. This section
traces three of them: the containers and moves, the renderer interface,
and the order of the stations.

#### Containers and Moves

The asteroids live in a `std::vector<Asteroid>`, the workhorse container of
[Chapter 4](04-templates-stl.md), and `Asteroid` is an aggregate of two
`int`s, a value type with no invariant to protect. Removal uses the
*collect-then-swap* pattern:

```cpp
std::vector<Asteroid> survivors;
for (const Asteroid& a : asteroids) { /* hit, dodged, or survivors.push_back(a) */ }
asteroids = std::move(survivors);
```

Two lessons of [Chapter 6](06-move-semantics.md) meet here. `std::move`
moves nothing ([§6.1.2](06-move-semantics.md#612-value-categories)); it is
a cast to an rvalue reference that selects the move assignment operator,
which, with the default allocator, frees the old buffer and adopts
`survivors`' buffer without copying an element (the operation is
`noexcept` for `std::allocator`, C++20 [vector.overview]). And `survivors`
is left *valid but unspecified*
([§6.1.3](06-move-semantics.md#613-moved-from-objects)): libstdc++ leaves
it empty, but the code may not rely on that: it may call only operations
without preconditions on it (`size()`, `clear()`, assignment, destruction),
and here it is simply destroyed at the closing brace. In C the same pattern is a hand-written `free` and pointer
assignment, and forgetting either is a leak or a double free.

The pattern exists because erasing from a vector while a range-`for`
walks it invalidates the loop's iterators, which is undefined behaviour
(C++20 [vector.modifiers];
[§8.1.3](08-ecs.md#813-deferred-destruction) shows the same trap, and the
deferred-destruction cure, for the ECS's hash maps). It is correct, but it
allocates every frame, and
[Chapter 7](07-memory-performance.md) taught that the hot path should not
touch the heap.

**Example 15.3** (Collect-then-swap versus erase in place). The program
plays the 26-frame script `"..add.dda.aa..dd.aaa.d..ad"` three ways with a
counting allocator: the course's pattern; one scratch vector that is
`clear()`ed (which keeps its capacity) and `swap`ped; and C++20's
`std::erase_if` (C++20 [vector.erasure]), which compacts in place.

```text
--- Example 15.3: Collect-then-swap versus erase in place
26 frames, heap allocations: collect-then-swap 75, reused scratch 6, std::erase_if 3
frames where the move adopted the survivors' buffer: 26
```

In every frame the move adopted the survivors' buffer, so no element was
copied twice; the cost is about three allocations per frame, as
`survivors` grows through capacities 1, 2 and 4 under libstdc++'s doubling
policy. Reusing a buffer leaves only the growth steps of two vectors,
`std::erase_if` those of one. The exact counts belong to libstdc++; the
ordering does not.

#### The Renderer Behind an Interface

The game draws through `IRenderer& renderer = console;`. As
[Chapter 12](12-renderer.md) explained, code that holds only the
interface compiles unchanged against any backend. The interface is also a
seam for tools. A *decorator*
([§12.2.1](12-renderer.md#1221-the-decorator-pattern)) implements an
interface by forwarding to another object of the same interface, adding
behaviour on the way, like a postal clerk who stamps every letter before
passing it on.

**Example 15.4** (Counting draw calls through a decorator). A
`CountingRenderer` holds an `IRenderer&` to the console and counts each
call before forwarding it. The replica plays the 12 frames through it.

```cpp
class CountingRenderer final : public IRenderer {
public:
    explicit CountingRenderer(IRenderer& inner) : inner_(inner) {}
    void draw_glyph(int x, int y, char g) override { ++glyphs; inner_.draw_glyph(x, y, g); }
    /* clear, draw_text, present, width, height: the same pattern */
    int clears = 0, glyphs = 0, texts = 0, presents = 0;
private:
    IRenderer& inner_;
};
```

```text
--- Example 15.4: Counting draw calls through a decorator
clear 12, draw_glyph 42, draw_text 12, present 12
```

The program checks 42 independently: summing, frame by frame, the
asteroids alive after collision plus one for the player gives 30 + 12. The
15 characters of each score line are not counted: the decorator sees only
the calls made to it, and `ConsoleRenderer::draw_text` writes its glyphs
straight into its framebuffer. (The course's first version called its
*own* `draw_glyph` through `this`, which bypasses the decorator just the
same.) Both classes are `final`, so where the compiler sees the dynamic
type it may devirtualize
([§5.3.2](05-polymorphism.md#532-devirtualization)).

#### The Order of Operations Is a Rule

The four stations run in a fixed order, and that order is part of the
game. If input were read *after* the collision test, the player could not
step away from an asteroid arriving this frame; the reaction would come a
frame late.

**Example 15.5** (The order of operations is a rule). `step_input_last` is
`step` with the input block moved to the end. Both play the 26-frame
script with seed 42 and the library's column rule.

```text
--- Example 15.5: The order of operations is a rule
26-frame script, input first: dodged 9 hits 1; input last: dodged 10 hits 0
```

Thirteen asteroids are spawned either way, and the program checks that
alive + dodged + hits is 13 in both, but the two rule sets disagree about
one of them. Neither is a bug; they are two different games. For
determinism, the order must be fixed, documented and identical on every
machine. [§11.2.1](11-collision-physics.md#1121-eulers-method-in-two-orders)
makes the same point about integrators: updating velocity before position
is what makes semi-implicit Euler a different method from explicit Euler.

#### Exercises

**Exercise 15.4.** Find the bug and fix it in two ways:

```cpp
for (auto it = asteroids.begin(); it != asteroids.end(); ++it)
    if (it->y >= kH) asteroids.erase(it);
```

<details><summary>Answer</summary>

`erase(it)` invalidates `it` and every iterator after it (C++20
[vector.modifiers]), and the loop then increments the invalid iterator:
undefined behaviour. Fix one: `it = asteroids.erase(it);` in the true
branch and `++it` only otherwise. Fix two, simpler and linear instead of
quadratic: `std::erase_if(asteroids, [](const Asteroid& a) { return a.y >= kH; });`.

</details>

**Exercise 15.5.** After `asteroids = std::move(survivors);`, may the
program call `survivors.size()`? May it assume the result is 0?

<details><summary>Answer</summary>

It may call it: a moved-from library object is valid but unspecified
(C++20 [lib.types.movedfrom]), so member functions without preconditions
are allowed. It may not assume the value; libstdc++ happens to leave it
empty. Code that reuses the object calls `survivors.clear()` first.

</details>

## 15.2 Determinism by Construction

A deterministic program computes its output from its inputs and nothing
else. For a game that means making every input explicit: the keys, the
seed, and some inputs that do not look like inputs at all.

### 15.2.1 The Game as a Pure Step Function

This section treats the frame as a mathematical function and gives the
state a fingerprint.

#### State, Input and the Random Stream

A *pure* function depends only on its arguments and has no effect other
than its result. `step` is close: it reads the key, the frame number, the
state and the engine, writes only the state and the engine, and reads no
clock, global or file. That makes the whole game a recurrence, like a
numerical integrator:

    state_{k+1} = step(state_k, key_k, k, rng_k)

A recurrence can be paused and resumed at any `k`, provided everything
that feeds it is saved, and the random engine is part of that. An engine
is a deterministic machine with internal state; `std::mt19937` keeps 624
words of it and a position index.

**Example 15.6** (Snapshots: state plus generator). The program plays the
26-frame script, copying the state and the engine before frame 11. It then
resumes twice: with both copies, and with the copied state but the *live*
engine, which has already run to the end of the game.

```text
--- Example 15.6: Snapshots: state plus generator
sizeof(std::mt19937) = 5000 bytes, sizeof(GameState) = 40 bytes
resume at frame 11 with copied state and engine: frames 11-26 identical: yes
resume with copied state but the live engine: first mismatch at frame 11
```

Frame 11 spawns an asteroid, so the forgotten engine shows at once. The
engine outweighs the game: 624 words of `std::uint_fast32_t`, which
libstdc++ on x86-64 makes a 64-bit `unsigned long`, plus an 8-byte index,
is 624 × 8 + 8 = 5000 bytes, as the program checks. `GameState` is 40
bytes: `player_x` and 4 bytes of padding, the vector's three pointers
(24), and the two counters (8). The asteroids' heap buffer is not part of
`sizeof`, the distinction [Chapter 6](06-move-semantics.md) drew for every
owning type.

#### Hashing the State

To compare two games frame by frame it is enough to compare a
*fingerprint* of each state, a 64-bit hash, as
[§9.4.3](09-game-loop.md#943-a-testable-deterministic-loop) did for one
ball. FNV-1a (Fowler, Noll and Vo) is the simplest good choice: start from
an *offset basis* and, for each byte, XOR the byte in and multiply by a
*prime*, modulo 2⁶⁴. Unsigned
arithmetic wraps modulo 2ⁿ by definition (C++20 [basic.fundamental]), so
the multiplication cannot overflow into undefined behaviour.

```cpp
void mix(std::int64_t v)                /* 8 bytes, little-endian, always */
{
    for (int i = 0; i < 8; ++i) {
        h_ ^= static_cast<std::uint64_t>(v >> (8 * i)) & 0xffu;
        h_ *= kFnvPrime;                /* 0x100000001b3 */
    }
}
```

`hash_state` mixes `player_x`, `dodged`, `hits` and each asteroid's `x`
and `y`. It feeds *values*, extracted with shifts, rather than the bytes
of the objects. That makes it independent of byte order, since
`v >> 8*i` means the same on every machine, and it never reads padding:
padding bytes belong to an object's representation but not to its value
(C++20 [basic.types]), so two equal states can differ there. Since C++20,
right-shifting a negative value is a defined arithmetic shift (C++20
[expr.shift]), so negative coordinates are handled portably too.

**Example 15.7** (FNV-1a, checked against its published vectors). A hash
written from memory is a hash with a typo, so the program first checks the
byte-string version against published values, then replays the 26-frame
script twice and compares all per-frame hashes.

```text
--- Example 15.7: FNV-1a, checked against its published vectors
fnv1a("") = cbf29ce484222325, fnv1a("a") = af63dc4c8601ec8c, fnv1a("foobar") = 85944171f73967e8
26-frame replay, seed 42: frame 1 76407cde23d00e2e, frame 26 1128703b89de245d
second replay: all 26 per-frame hashes identical: yes
```

The empty string hashes to the offset basis itself, `0xcbf29ce484222325`,
or 14695981039346656037. The first version of the course's theory
companion wrote the basis as `1469598103934665603`, the same digits with
the last one missing. Its hash still detected desyncs, because both peers
computed the same function, but it was not FNV-1a and failed these test
vectors; the companion now uses the real basis.

#### Exercises

**Exercise 15.6.** Why must `step` not call `Clock::restart()` from
[Chapter 9](09-game-loop.md), even to compute a frame delta?

<details><summary>Answer</summary>

The clock is an unrecorded input: two runs read different times, so a
state that depends on the reading differs. A deterministic loop advances
the simulation by the fixed `dt` of
[Chapter 9](09-game-loop.md#921-the-accumulator-loop)'s accumulator and uses real
time only to decide *how many* fixed steps to run and how to interpolate
the picture, neither of which changes the simulated state.

</details>

**Exercise 15.7.** Someone hashes `struct S { char c; int i; };` by passing
`&s` and `sizeof s` to a byte-wise FNV-1a. What is `sizeof(S)`, and why
can two objects with equal members hash differently?

<details><summary>Answer</summary>

`sizeof(S)` is 8: one byte for `c`, three bytes of padding to align `i`,
four for `i`. Nothing makes the padding equal in two objects (one may have
been zero-initialized, the other not), so the hashes can differ although
`c` and `i` agree. Hash the members, as `hash_state` does, or serialize
into a buffer without gaps.

</details>

**Exercise 15.8.** The theory companion's first version started its hash
from `1469598103934665603`. Does that matter for desync detection? For what
does it matter?

<details><summary>Answer</summary>

Not for detection: any fixed function of the state works if every peer
uses the same one. It is a different function (the program checks that it
hashes `"a"` to a different value), which matters for interoperability: a
tool, server or test written against published FNV-1a values disagrees
with every hash.

</details>

### 15.2.2 Random Numbers You Can Replay

The random stream is the most obvious input after the keys. This section
separates the part of `<random>` that the standard pins down from the part
it does not.

#### The Engine Is Specified

`<random>` splits generation in two. An *engine* produces a stream of
uniformly distributed integers from a seed; a *distribution* turns them
into numbers of the desired range and shape. The Mersenne Twister
`std::mt19937` (Matsumoto and Nishimura 1998) is specified completely: its
recurrence, parameters and seeding procedure are in the standard, which
even states a test value.

**Example 15.8** (The engine's sequence is fixed by the standard). The
program default-constructs each Mersenne Twister, discards 9999 outputs
and prints the 10 000th, then the first output for the course's seed 42.

```text
--- Example 15.8: The engine's sequence is fixed by the standard
default-seeded mt19937, 10000th output: 4123659995
default-seeded mt19937_64, 10000th output: 9981545732273789042
mt19937(42), first output: 1608637542
```

C++20 [rand.predef] requires exactly these 10 000th values for the default
seed, 5489, so every conforming library produces the same stream. An
engine is a music box with a punched drum: the seed picks where the drum
starts, and from there the tune is the same on every box, so seed 42's
first output, 1608637542, is the same everywhere.

#### The Distribution Is Not

C++20 [rand.dist.uni.int] requires `std::uniform_int_distribution<int>(0, 23)`
to produce each column with probability 1/24, but not *how* it maps an
engine's output to a column. libstdc++, libc++ and Microsoft's library use
different algorithms, and a library may change its algorithm between
versions. The course's game calls the distribution, so its asteroid
pattern is a property of the standard library it was built with: the
music box plays the same tune everywhere, but each library transcribes it
into a different key.

**Example 15.9** (Three mappings from one stream). Engines seeded with 42
produce the same raw stream, mapped to columns three ways: the library's
distribution, a hand-written *multiply-shift* (`(raw × 24) >> 32`, the
high half of a 64-bit product), and the modulo `raw % 24`.

```text
--- Example 15.9: Three mappings from one stream
draw   raw output   library  multiply-shift  modulo
   1   1608637542         8               8       6
   2   3421126067        19              19      11
   3   4083286876        22              22       4
   4    787846414         4               4      22
   5   3143890026        17              17      18
   6   3348747335        18              18      23
   7   2571218620        14              14       4
   8   2563451924        14              14      20
libstdc++ agrees with multiply-shift on 100000 of 100000 draws, with modulo on 0 of 8
```

The library column is Example 15.2's spawn column. GCC 13's libstdc++
uses Lemire's method (Lemire 2019) for a 32-bit engine: take the high 32
bits of `raw × range`, and redraw in the rare case that the low 32 bits
fall below `2³² mod range`. The program's `LemireColumn` implements that
rule and agrees on 100 000 draws, which describes one version of one
library, not a guarantee. The portable lesson is that a replay system
writes its own mapping, a few lines whose output it controls. Modulo
agrees with the library on none of the first eight draws, so a game built
with modulo on one machine and the library on another diverges in its
first frame.

#### Modulo Bias and Rejection

The modulo mapping is the simplest portable rule, and slightly unfair: the
2³² raw values do not divide evenly into 24 columns.

**Example 15.10** (Modulo bias, measured exactly). The program does the
division in 64-bit arithmetic and repeats it for an 8-bit engine small
enough to count by brute force.

```text
--- Example 15.10: Modulo bias, measured exactly
2^32 = 24 * 178956970 + 16: columns 0-15 have 178956971 preimages, columns 16-23 have 178956970
relative bias of the favoured columns: 5.59e-09; rejection rate: 3.73e-09
8-bit analogue: 256 = 24 * 10 + 16, counts 11 (column 0) vs 10 (column 23)
```

Columns 0 to 15 are favoured by one part in 178 956 970, invisible to a
player; the 8-bit analogue shows it at a visible scale, 11 against 10.
*Rejection sampling* removes the bias: discard the top 16 raw values and
draw again, which happens with probability 16/2³² ≈ 3.7 × 10⁻⁹.
The threshold is `(0u - 24u) % 24u`, which is `2³² mod 24` because
`0u - 24u` wraps to `2³² − 24` (C++20 [basic.fundamental]); the program
checks that it is 16. Lemire's method applies the same threshold to the
low half of the product, so it is unbiased and almost never divides.
Either rule, written into the game, is portable; the library's
distribution, called from the game, is not.

#### Exercises

**Exercise 15.9.** Compute by hand the column of the 4th draw of Example
15.9 under modulo and under multiply-shift.

<details><summary>Answer</summary>

The raw value is 787846414 = 24 × 32826933 + 22, so modulo gives 22.
Multiply-shift: 787846414 × 24 = 18908313936, and 18908313936 / 2³² =
4.40…, so the high half is 4. Both match the table.

</details>

**Exercise 15.10.** A replay recorded with `std::normal_distribution` on
Linux plays back wrongly on Windows. Explain, and propose a portable
Gaussian.

<details><summary>Answer</summary>

Its algorithm is unspecified, and implementations differ (some cache
the second value of each pair). Write the transform yourself from raw
engine output, for example Box–Muller; but it calls `std::log` and
`std::sin`, which may also differ between libraries
([§15.3.2](15-mini-game.md#1532-the-compiler-is-part-of-the-game)), so
lockstep games prefer integer or table-based methods.

</details>

**Exercise 15.11.** For modulo-with-rejection on 24 columns, give the
smallest rejected raw value and the expected number of engine calls per
column.

<details><summary>Answer</summary>

Values below 24 × 178956970 = 4294967280 are accepted, so 4294967280 is
the smallest rejected value (the top 16, up to 4294967295). Each call is
accepted with probability `p = 1 − 16/2³²`, so the expected number of
calls is `1/p ≈ 1 + 3.7 × 10⁻⁹`.

</details>

### 15.2.3 Iteration Order and Other Hidden Inputs

Some inputs appear in no function signature. Two are common in engines:
the order in which an unordered container yields its elements, and the
order in which threads finish.

#### Unordered Containers

[Chapter 8](08-ecs.md)'s `World` stores components in
`std::unordered_map<Entity, …>`, and its systems iterate those maps. The
iteration order is unspecified (C++20 [unord.req]): it depends on the hash
function, the bucket count and the history of insertions and rehashes.
With integer keys, libstdc++'s hash is the identity and the order is
reproducible for one library and one sequence of operations, but not
portable, and a `reserve` call elsewhere changes it. With pointer keys it
need not be reproducible between runs: the order depends on which
addresses collide in the bucket array, and address-space layout
randomization moves the heap and each mapping independently, as
[§10.2.3](10-events-input.md#1023-ordering-and-determinism) showed.

Order matters only if the result depends on it. `movement_system` updates
each entity from its own components, so any order gives the same
positions. A float sum over the map is another matter.

**Example 15.11** (Same contents, different iteration order). Two maps hold
the same six entity–value pairs. Map A is filled in order 1 to 6; map B
reserves 64 buckets and is filled from 6 to 1.

```text
--- Example 15.11: Same contents, different iteration order
order A: 6 5 4 3 2 1
order B: 1 2 3 4 5 6
float sum in iteration order: A 8.0, B 7.0; equal maps: yes
sum over sorted keys: A 7.0, B 7.0
```

The maps compare equal, yet their sums differ. The values are 10⁸, 3,
−10⁸, 3, 2 and 2, and near 10⁸ a `float` holds only multiples of 8. In
order B the first 3 is absorbed (10⁸ + 3 rounds back to 10⁸) and the total
is 7; in order A the small values come first, the running sum lands on
−99 999 992 after the large negative value, and the total is 8. The fix is
to choose the order explicitly: iterate sorted keys, use `std::map`, or
iterate the dense array of living entities a production ECS keeps anyway.
Think of a spreadsheet whose rows are re-sorted every time it is opened:
integer column totals do not care, anything that reads "the first row"
does.

#### Threads Finish in Any Order

[Chapter 14](14-concurrency.md)'s `ThreadPool` runs jobs on worker
threads, and the order in which they finish depends on the scheduler, the
other programs on the machine and the caches: an input the program cannot
control. A result that combines jobs in *completion* order inherits that
nondeterminism; one that combines them in *index* order does not. The
course's parallel sum
([§14.2.3](14-concurrency.md#1423-parallel-algorithms-on-the-pool)) already
does the right thing: job `c` owns slot `partial[c]`, and the slots are
folded in order after `wait_idle()`.

**Example 15.12** (Jobs finish in any order; combine by index). Eight jobs
on four workers each sum one eighth of a 2²⁰-element float array into
their own slot. The program folds the slots in index order, in two
plausible completion orders, and in all 8! = 40 320 orders.

```text
--- Example 15.12: Jobs finish in any order; combine by index
8 jobs on 4 workers; fold in slot order 01234567: 52364160.0
fold in completion order 01235647: 52364164.0; 01237456: 52364156.0
of all 40320 completion orders, 27808 give the slot-order bits
```

Each completion-order result differs from the slot-order one by one
`float` spacing, 4 at this magnitude;
all are good approximations, but lockstep needs identical bits. The last
line is the dangerous one: 69 % of orders give the slot-order bits, so a
test that runs the parallel code a few times may pass, and the desync
appears in a player's game a week later. Folding by index removes the
dependence by construction. (The data race that per-job slots also avoid
is undefined behaviour, C++20 [intro.races], which ThreadSanitizer
detects.)

#### Exercises

**Exercise 15.12.** Do the results of `movement_system`, `poison_system`
or `reap_system` depend on the `unordered_map`'s iteration order? Name an
operation whose result would.

<details><summary>Answer</summary>

None. Movement and poison update each entity from its own data, and
destroying a set of dead entities gives the same world in any order. Order
matters for non-commutative work: a float reduction across entities,
spawning during iteration (ids would follow the order), or "the first
enemy within range".

</details>

**Exercise 15.13.** The theory companion's 4-chunk sum has partials
13083220, 13085288, 13087364 and 13089440. Predict how many of the 24 fold
orders give 52345312.0, and explain.

<details><summary>Answer</summary>

All 24. Every partial is a multiple of 4, and every intermediate sum is
below 2²⁶, where `float`'s spacing is at most 4, so every addition is
exact, and exact addition is associative. The program checks all 24. It is
a warning: a test with these four chunks could never reveal the order
dependence that eight chunks show.

</details>

## 15.3 Floating Point and Divergence

An integer game can diverge only through its inputs. Floating point adds
a subtler source: every operation rounds, and the rounding depends on an
order of operations that the programmer and the compiler can both change.

### 15.3.1 Summation Order

IEEE 754 arithmetic is deterministic per operation: `a + b` with the same
two `float`s gives the same bits on every conforming machine. What it does
not give is the associative law.

#### Addition Is Not Associative

Every floating-point addition returns the exact sum rounded to the
nearest representable value, so two groupings that round at different
places can give different results. C++ fixes the grouping of a written
expression: `a + b + c` means `(a + b) + c` (C++20 [expr.add]). Under the
as-if rule (C++20 [intro.abstract]) the compiler may regroup only where
the result cannot change, which for floating point is almost never.

**Example 15.13** (Addition is not associative). The constants are read
through `volatile` variables so the compiler cannot fold them.

```text
--- Example 15.13: Addition is not associative
(0.1 + 0.2) + 0.3 = 0.60000000000000009
0.1 + (0.2 + 0.3) = 0.59999999999999998
```

The two `double` results differ in the last bit. None of 0.1, 0.2 and 0.3
is representable in binary; each is rounded on input, and the sums round
again at different places. One bit seems harmless; the rest of this sub
chapter shows how it grows.

#### A Million Floats in Four Orders

The theory companion sums 2²⁰ values `0.1f × (i mod 1000)` in `float`,
data with no special structure, like a sum of particle energies.

**Example 15.14** (A million floats, four orders). The program sums the
array serially, in four contiguous chunks combined as
`(c₀ + c₁) + (c₂ + c₃)`, by recursive pairwise splitting, and with Kahan's
compensated summation (Kahan 1965). It also computes the exact sum of the
`float` inputs: accumulating in `double` is exact here, because every
input is a multiple of 2⁻²⁷ and every partial sum stays below 2²⁶, where
`double`'s spacing is exactly 2⁻²⁷.

```text
--- Example 15.14: A million floats, four orders
serial    52321624.0
4-chunk   52345312.0
pairwise  52364160.0
Kahan     52364160.0
exact sum of the float inputs 52364160.9171; of the decimals 0.1*(i%1000): 52364160.0
```

Four orders, three answers. The serial sum is off by about 42 537 and the
four-chunk sum by about 18 849. The cause is the size of the running sum.
Each addition rounds to the spacing of its result, the *ulp* (unit in the
last place). The serial running sum climbs through ulps of 1, 2 and 4,
and for the last third of the loop it is above 2²⁵, where every addition
of a value below 100 is rounded to a multiple of 4. Each chunk's running sum stays four times
smaller, with an ulp of at most 1. Pairwise summation adds numbers of
similar size at every level and is correctly rounded here; Kahan's method
carries each addition's rounding error in a second variable and adds it
back.

The first version of the theory companion gave the exact value as
52 376 371.2, from `0.1 × 499.5 × 2²⁰`. That assumes every value of `i mod 1000` occurs
equally often, but 2²⁰ = 1048 × 1000 + 576, so the last period stops at
575. The exact decimal sum is `0.1 × (1048 × 499 500 + 575 × 576/2) =
52 364 160.0`, and the `float` inputs, rounded from those decimals, sum to
52 364 160.9171. The program checks both by independent routes. The
companion now prints this last value, as 52364160.9, by summing the inputs
in `double`.

#### How Large the Error Can Be

Numerical analysis bounds these errors (Higham 2002). With unit roundoff
`u = 2⁻²⁴` for `float` and `γ_k = k·u / (1 − k·u)`:

    serial:    |error| ≤ γ_{n−1} · Σ|xᵢ|
    pairwise:  |error| ≤ γ_{⌈log₂ n⌉} · Σ|xᵢ|

The serial bound grows linearly with `n`, the pairwise bound only with
`log₂ n`, here 20.

**Example 15.15** (Observed errors against the textbook bounds). With
`n = 2²⁰` and the exact sum of Example 15.14:

```text
--- Example 15.15: Observed errors against the textbook bounds
serial:   |error|    42536.9  bound  3490940.5
pairwise: |error|        0.9  bound       62.4
```

Both errors lie well inside the worst-case bounds; the serial error is
about 1/80 of its bound because roundings partly cancel. Pairwise
summation is more accurate, but it does not solve determinism: a pairwise
sum split over 4 threads and one split over 6 are different trees.

#### Exercises

**Exercise 15.14.** What is the ulp of a `float` in `[2²⁵, 2²⁶)`? What is
the largest error a single serial addition can make there?

<details><summary>Answer</summary>

A `float` has 24 significant bits, so the spacing in `[2²⁵, 2²⁶)` is
`2^{25−23} = 4`. Rounding to nearest errs by at most half of it, 2. The
serial sum's 42 537 is about 2²⁰ such roundings, partly cancelling.

</details>

**Exercise 15.15.** Verify `Σ (i mod 1000) = 1048 × 499 500 + 575 × 576/2`
over `i < 2²⁰`, and give the difference from the theory companion's first
value, 52 376 371.2.

<details><summary>Answer</summary>

`2²⁰ = 1 048 576 = 1048 × 1000 + 576`. Each full period contributes
`0 + 1 + … + 999 = 499 500` and the partial period `0 + … + 575 = 165 600`,
for `523 641 600` tenths, 52 364 160.0. That value is too large
by 12 211.2: the 576 values of the partial period average 287.5, not
499.5, and `576 × (499.5 − 287.5) = 122 112` tenths.

</details>

**Exercise 15.16.** Kahan summation computes `c = (t − s) − y` with
`t = s + y`. Why can `-ffast-math` silently turn it into a serial sum?

<details><summary>Answer</summary>

Algebraically `(t − s) − y` is zero. `-ffast-math` lets the compiler apply
algebraic identities that do not hold in floating point, so it may
simplify `c` to 0 and the compensation vanishes. Compensated algorithms
need strict IEEE semantics.

</details>

### 15.3.2 The Compiler Is Part of the Game

The compiler and the libraries can change the order or the rounding of
operations with no change to the source, so they are part of the game's
definition.

#### Contraction into Fused Multiply-Add

A *fused multiply-add* (FMA) computes `a·b + c` with a single rounding at
the end instead of two. Modern x86-64, ARM and GPU hardware has the
instruction, and `std::fma` requests it explicitly. C++20 [expr.pre]
allows floating-point expressions to be evaluated with more precision than
their type requires, and compilers read that as permission to *contract*
`a * b + c` into an FMA. On the book's platform, GCC 13 contracts in C++
whenever the target has the instruction, even with `-std=c++20`; only its
ISO C modes default to `-ffp-contract=off`.

**Example 15.16** (Fused multiply-add changes the bits). With
`a = b = 1 + 2⁻²⁷` and `c = −(1 + 2⁻²⁶)`, the exact product is
`1 + 2⁻²⁶ + 2⁻⁵⁴`; rounded to `double`, the `2⁻⁵⁴`, a quarter of the
spacing at 1, is lost.

```text
--- Example 15.16: Fused multiply-add changes the bits
a*b + c         = 0
std::fma(a,b,c) = 5.5511151231257827e-17 (2^-54 = 5.5511151231257827e-17)
```

The separate operations give exactly 0, the fused one exactly 2⁻⁵⁴. The
book's build targets baseline x86-64, which has no FMA instruction, so the
first line is reliable; built with `-march=haswell`, the same source
compiles `a * b + c` to `vfmadd`, and the game's bits change with a
compiler flag. Lockstep games fix the flags (`-ffp-contract=off`) for
simulation code, or keep the simulation in integers.

#### Reassociation, Vectorization and Libraries

`-ffast-math` goes further and lets the compiler reassociate. Its most
common use is vectorizing a reduction: to sum an array with 4-wide SIMD
registers, the compiler keeps four running sums, one per lane, each adding
every fourth element, and combines the lanes at the end. That is a
different summation order, allowed only because the flag declared that
order does not matter.

**Example 15.17** (What a vectorizer's reassociation does). The program
writes the four-lane loop by hand, with no special flags, so the
transformation is visible. It also prints how the platform evaluates
`float` expressions.

```text
--- Example 15.17: What a vectorizer's reassociation does
serial 52321624.0 (bits 4c479756), 4 interleaved lanes 52364232.0 (bits 4c47c0f2), 4 chunks 52345312.0
FLT_EVAL_METHOD = 0, float is IEC 559: yes
```

The lanes give a fourth answer. Inline one function into two callers,
let the vectorizer fire in one and not the other, and one source line
computes two sums in one binary: that is how `-ffast-math` can break a
replay on a single machine. `FLT_EVAL_METHOD = 0` means each operation is
evaluated in its own type, the SSE behaviour of x86-64; 32-bit x87 code
has 2, keeping intermediates in 80-bit registers and rounding them when
spilled, so results depended on register allocation. Finally, `std::sin`, `std::exp`
and friends come from the C library, and different libraries need not
round them identically; lockstep games ship their own or avoid them in
simulation code.

| Source of divergence | Same binary, same machine | Different compiler flags | Different library or OS |
|---|---|---|---|
| Written grouping, strict IEEE | identical | identical | identical |
| FMA contraction | identical | can differ | can differ |
| `-ffast-math` reassociation | can differ per call site | can differ | can differ |
| `std::sin`, `std::exp` | identical | identical | can differ |
| Threads combined by completion | can differ per run | can differ | can differ |

#### Exercises

**Exercise 15.17.** By analogy with Example 15.16, find `float` values for
which `a * b + c` and `std::fmaf(a, b, c)` differ.

<details><summary>Answer</summary>

`float` has 24 significant bits, so take `a = b = 1 + 2⁻¹²` and
`c = −(1 + 2⁻¹¹)`. The exact product is `1 + 2⁻¹¹ + 2⁻²⁴`, and `2⁻²⁴` is
exactly half the spacing at 1, a tie that rounds to even and is lost. So
`a * b + c` gives 0 and `std::fmaf` gives `2⁻²⁴ ≈ 5.96 × 10⁻⁸`. The program
checks both.

</details>

**Exercise 15.18.** Explain how one function can produce different bits
in two builds, or even in one build, under `-ffast-math`.

<details><summary>Answer</summary>

Inlining copies the body into each caller, where it is optimized again:
in one caller the reduction is vectorized into lanes, in another it stays
serial, in another build the unroll factor differs. Each is a different
summation order with different rounding.

</details>

### 15.3.3 Divergence Grows

A one-bit difference would be harmless if it stayed one bit. In a game it
does not, because a game is a *dynamical system*: a state updated again
and again by a nonlinear rule.

#### One Ulp, Amplified

Chaotic systems amplify small differences exponentially: a separation
`δ₀` grows like `δ₀ · e^{λk}` after `k` steps, where `λ` is the *Lyapunov
exponent*, until it is as large as the state itself. The *logistic map*
`x ↦ 4x(1 − x)` on `[0, 1]` is the standard example, with `λ = ln 2`
exactly: on average each step doubles the separation, losing one bit of
agreement.

**Example 15.18** (One ulp, amplified). Two trajectories start from 0.3
and from the next `double` above it.

```text
--- Example 15.18: One ulp, amplified
step  separation
   0  5.551e-17
  10  3.866e-14
  20  4.545e-11
  30  4.323e-08
  40  8.747e-05
  50  2.887e-02
  60  8.593e-02
separation first exceeds 0.1 at step 51; mean growth per step over 40 steps: 0.702 (ln 2 = 0.693)
```

The separation grows by about `2¹⁰ ≈ 1000` every 10 steps, and the
measured rate, 0.702 per step, is within 2 % of `ln 2`. After about 51
steps the trajectories are unrelated, and the separation only wanders,
because both stay inside `[0, 1]`. One ulp of 0.3 is `2⁻⁵⁴`, so 54
doublings bring it to order 1: that is the whole story in one line. Games
are full of the same mechanism: a bounce angle depends on where a ball
hits, a pathfinder breaks a tie between equal routes, and the guard of
[§13.4.1](13-pathfinding-ai.md#1341-the-guard) switches state on a distance
threshold.

#### A Collision Splits Histories

The mini game has no floats, but it shows the other mechanism: a discrete
event that happens in one history and not in the other. After it, the two
games are not slightly different; they are different games.

**Example 15.19** (One flipped key splits the history). The 26-frame
script is replayed with seed 42, and again with frame 6's `'.'` changed to
`'a'`. As in the theory companion, the column rule is the portable modulo.

```text
--- Example 15.19: One flipped key splits the history
first mismatch at frame 6; frames that differ: 21 of 26
final: original dodged 10 hits 0 player 12; flipped dodged 10 hits 1 player 10
```

The hashes differ from frame 6 to the end, 21 frames, and the flipped game
ends with a hit the original never had: the player stays two columns
further left, which is where a later asteroid lands.

#### Hash Every Frame

The engineering answer is to *detect* divergence as early as possible:
every peer hashes its state every frame and compares, so a desync is
caught at the frame where it happens, while its cause is still in memory.
Comparing only the final state is not just late; it can miss the desync
entirely.

**Example 15.20** (A desync that heals itself). On one machine the `'a'`
of frame 9 arrives a frame late, so frames 9 and 10 read `".a"` instead
of `"a."`.

```text
--- Example 15.20: A desync that heals itself
inputs of frames 9-10: "a." versus ".a"
final hashes equal: yes; per-frame check: first mismatch at frame 9, frames that differ: 1
at frame 9 the player stands at x = 16 on one machine and x = 18 on the other
```

For one frame the machines disagree about the player's position; then
both have pressed the same keys and agree again, so an end-of-game
comparison reports success. Had an asteroid been on row 6 at column 16 or
18 in frame 9, one machine would have scored a hit and the games would
have split for good. Like a ship's log compared hour by hour instead of
only at the destination, the per-frame hash says *where* the voyages
separated.

#### Exercises

**Exercise 15.19.** Using `λ = ln 2` and a starting separation of `2⁻⁵⁴`,
estimate the step at which the logistic separation reaches 0.1.

<details><summary>Answer</summary>

Solve `2⁻⁵⁴ · 2^k = 0.1`: `k = 54 + log₂ 0.1 = 54 − 3.32 = 50.7`, so step
51, as measured in Example 15.18.

</details>

**Exercise 15.20.** To save bandwidth, two peers compare hashes only on
frames 10, 20, …. Would they detect the desync of Example 15.20?

<details><summary>Answer</summary>

No. The states differ only at frame 9, and the hashes at frames 10 and 20
are equal, as the program checks. Sparse checks catch permanent desyncs a
little late but miss transient ones; a common compromise is a short hash,
say 16 bits, every frame.

</details>

## 15.4 Replays, Lockstep and the Whole Engine

With a deterministic step function and a per-frame fingerprint, three
features follow almost for free: replays, lockstep networking and
whole-engine tests. This sub chapter builds each and ends by rebuilding
Asteroid Dodge on the engine's own subsystems.

### 15.4.1 Recording and Playing Back

A replay is a recording of the inputs, not of the pictures; playing it
back means running the same step function on the same inputs.

#### The Replay File

Everything the game depends on must be in the file. The program's format
is a 4-byte magic number `"ADR1"`, which doubles as a version tag, then the
seed and the frame count as little-endian 32-bit integers, then one byte
per frame.

```cpp
std::vector<std::uint8_t> save_replay(const Replay& r)
{
    std::vector<std::uint8_t> out = { 'A', 'D', 'R', '1' };
    put_u32(out, r.seed);
    put_u32(out, static_cast<std::uint32_t>(r.inputs.size()));
    for (char c : r.inputs) out.push_back(static_cast<std::uint8_t>(c));
    return out;
}
```

`put_u32` writes the bytes with shifts, so the file is the same on a
big-endian machine, the counterpart of `hash_state`'s value-based mixing.

**Example 15.21** (A replay file is a seed and the keys). The program
saves the 26-frame game, loads it back, replays it, and compares the size
with full state snapshots of 16 bytes of fields plus 8 per live asteroid
per frame.

```text
--- Example 15.21: A replay file is a seed and the keys
replay file: 38 bytes (4 magic + 4 seed + 4 count + 26 keys); loads: yes
played back: per-frame hashes equal the recording: yes
the same 26 frames as full state snapshots: 992 bytes
```

38 bytes against 992, and the gap widens with the world: inputs grow with
the number of *players*, state with the number of *objects*. The price is
that a replay means something only to the exact rules that recorded it; a
patch that changes `step` breaks every old replay.

#### Finding the First Differing Field

A hash says *when* two states differ, not *what* differs. For diagnosis,
a peer that detects a mismatch requests a canonical dump, named fields in
a fixed order, and compares field by field.

**Example 15.22** (Finding the first differing field). `dump` turns a
`GameState` into `(name, value)` pairs: `player_x`, `dodged`, `hits`, the
number of asteroids, then each asteroid's coordinates. The program dumps
both games of Example 15.19 at frame 6.

```text
--- Example 15.22: Finding the first differing field
frame 6, machine A: player_x 14 dodged 0 hits 0 asteroids 3
first differing field: player_x = 14 on A, 12 on B
```

The tool points at the cause: the player moved on one machine only, so
frame 6's inputs differ. An asteroid's `x` differing first would point at
the random stream instead.

#### Exercises

**Exercise 15.21.** Write the tool the theory companion asks for: given
two replays, print the first differing field at the first mismatching
frame.

<details><summary>Answer</summary>

Replay both for their per-frame hash lists and let
`k = first_mismatch(a, b)`; if `k` is the length, report no desync.
Otherwise replay both to frame `k` (or keep snapshots), `dump` both
states, and walk the lists to the first differing pair. Containers without
a canonical order, such as an `unordered_map`, are dumped sorted by key.

</details>

**Exercise 15.22.** How large is a one-hour replay at 60 Hz in the
program's format? What field would you add first for a game that receives
patches?

<details><summary>Answer</summary>

3600 × 60 = 216 000 frames, so 12 + 216 000 = 216 012 bytes, about
211 KiB before compression (runs of `'.'` compress very well). Add a
rules or build version after the magic number, so the player is told the
replay is from an older version instead of watching a different game.

</details>

### 15.4.2 Lockstep Multiplayer

Lockstep networking is the replay idea in real time: every peer sends only
its inputs, and every peer runs the same deterministic simulation.

#### Send Inputs, Not State

Every peer must apply each input in the same frame. Inputs take time to
cross the network, so a peer schedules its own key press `D` frames ahead,
the *input delay*, and sends it at once; if the latency is below `D`
frames, every peer has every input in time. Bettner and Terrano (2001)
describe how *Age of Empires* ran battles of 1500 archers over 28.8 kbit/s
modems this way: the units were never sent, only the commands.

**Example 15.23** (Two peers in lockstep). Peer A reads the 26-frame
script as its keyboard with input delay 3; a simulated wire delivers each
key to peer B 2 frames after sending. Both peers map random numbers with
the program's own multiply-shift and step from their inboxes; a frame for
which a peer has no input counts as a stall. Then peer B is built with the
modulo mapping and A with the library's, as if compiled against two
different standard libraries.

```text
--- Example 15.23: Two peers in lockstep
input delay 3 frames, latency 2 frames: 29 frames each, stalls 0, hashes agree: yes
peer B built with a modulo mapping: desync detected at frame 1
bandwidth: 1 byte of input per frame = 60 B/s at 60 Hz, an 8-byte hash per frame adds 480 B/s
```

The game takes 29 frames, the 26 inputs plus 3 frames of delay, and with
latency below the delay nobody waits. The second run is Example 15.9 in
practice: two builds that differ only in the column rule disagree in the
first frame. The bandwidth does not depend on how many asteroids, or
archers, there are. The cost is the input delay, 50 ms at 60 Hz for
`D = 3`, which the player feels as sluggish controls.

#### Fixed Point: Order Stops Mattering

The surest cure for floating-point divergence is no floating point in the
simulation. In *fixed point* a quantity is an integer count of a fixed
unit, such as tenths, or 1/65536 of a tile. Integer addition is exact,
hence associative and commutative, so any order, chunking and thread
count give the same bits, provided nothing overflows.

**Example 15.24** (Fixed point: order stops mattering). The values of
Example 15.14 are stored as integer tenths, `i mod 1000`, and summed
serially and by 8 jobs on a 3-worker `ThreadPool`, folded in two orders.

```text
--- Example 15.24: Fixed point: order stops mattering
tenths: serial 523641600, 8 jobs folded 01234567 523641600, folded 01237456 523641600
as a decimal: 52364160.0 in every order
```

Every route gives 523 641 600 tenths, the exact value of Exercise 15.15,
where the same eight partials in `float` gave three answers (Example
15.12). The price is range and convenience: the programmer chooses the
unit, checks that products do not overflow (a product of two 16.16 values
needs 64 bits), and writes square roots and trigonometry by hand or from
tables. Other games keep floats but fix the flags, the libraries and the
reduction trees, which works while every peer runs the same binary.

#### Exercises

**Exercise 15.23.** The theory companion asks how to make the float sum
order-independent: integer fixed point or a fixed reduction tree. Which
also survives a change of thread count?

<details><summary>Answer</summary>

Fixed point: integer addition is associative, so any partition works. A
fixed tree survives only if its shape does not depend on the thread count,
for example a tree over a fixed 64 chunks that threads take in any order
but that is always folded the same way. One leaf per thread changes shape
with the thread count.

</details>

**Exercise 15.24.** The latency between two players is 80 ms. What is the
smallest input delay, in 60 Hz frames, that avoids stalls?

<details><summary>Answer</summary>

A frame lasts 16.67 ms and 80/16.67 = 4.8, so `D = 5` frames, 83 ms. Real
games add a margin for jitter and adapt `D` to measured latency.

</details>

**Exercise 15.25.** If the tenths of Example 15.24 were accumulated in a
32-bit `int`, how many values of at most 99.9 could be added before
overflow became possible?

<details><summary>Answer</summary>

Each value is at most 999 tenths and `INT_MAX` is 2 147 483 647, so
`⌊2 147 483 647 / 999⌋ = 2 149 633` values are always safe. Signed
overflow is undefined behaviour (C++20 [expr.pre]), so a longer
accumulation uses `std::int64_t`, as the program does.

</details>

### 15.4.3 The Engine as a Whole

This section rebuilds Asteroid Dodge from the engine's subsystems and
tests the result as a whole.

#### Asteroid Dodge on the Engine's Subsystems

`EngineGame` keeps the rules of `step` and replaces each hand-written part
with an engine piece. Asteroids are entities of [Chapter 8](08-ecs.md)'s
`World` with a `TransformComp` and a `VelocityComp`, moved by
`movement_system`; keys pass through the action bindings of
[§10.4.1](10-events-input.md#1041-from-keys-to-actions); hits and dodges
are published on an `EventBus` and counted by subscribers (a second
subscriber to hits counts camera shakes); and the list of entities to
destroy lives in a per-frame `ArenaAllocator` from
[§7.2.2](07-memory-performance.md#722-the-arena-allocator).

```cpp
Entity* dead = frame_arena.alloc_array<Entity>(world.transforms.size());
std::size_t n_dead = 0;
for (const auto& [e, t] : world.transforms) {
    const int x = static_cast<int>(t.position.x), y = static_cast<int>(t.position.y);
    if (y == kH - 1 && x == player_x) {
        bus.publish({ EventType::EntityDamaged, static_cast<int>(e), 1 });
        dead[n_dead++] = e;
    } else if (y >= kH) {
        bus.publish({ EventType::ItemPickedUp, static_cast<int>(e), 0 });
        dead[n_dead++] = e;
    }
}
for (std::size_t i = 0; i < n_dead; ++i) world.destroy_entity(dead[i]);
frame_arena.reset();
bus.dispatch();
```

The course's `EventType` has no "dodged" event, so the example borrows
`ItemPickedUp`; a real game adds an enumerator. Three decisions keep this
version deterministic although it iterates an `unordered_map`: positions
are whole tiles in `float`, which are exact; the loop only publishes
events and records ids, and the handlers only increment integers, which
commute; and the snapshot sorts entities by id before hashing. A fourth
is a lifetime rule from
[§10.3.1](10-events-input.md#1031-handlers-that-outlive-their-owners): the
handlers capture `this`, so `EngineGame` deletes its copy operations,
since a copy would carry handlers that still update the original.

**Example 15.25** (Asteroid Dodge on the engine's subsystems). The engine
version plays the 26-frame script with seed 42 and the library's column
rule, and its per-frame hashes are compared with `step`'s.

```text
--- Example 15.25: Asteroid Dodge on the engine's subsystems
ECS + EventBus + arena version, 26 frames: dodged 9, hits 1, shake events 1
live entities 3, peak arena use 16 bytes, per-frame hashes equal step(): yes
```

Two very different programs, a vector and a loop on one side, entities,
systems, deferred events and an arena on the other, compute the same 26
states, and the score is Example 15.5's "input first" result. The arena
never holds more than four 4-byte ids. Each subsystem keeps its own
invariant, and the game is their composition.

| Piece of the game | Engine subsystem | Its guarantee | Chapter |
|---|---|---|---|
| Asteroid storage | `World`, components | composition over inheritance | [8](08-ecs.md) |
| Falling | `movement_system` | order-independent per-entity update | [8](08-ecs.md) |
| Keys to moves | action bindings | one table to rebind | [10](10-events-input.md) |
| Score | `EventBus` | deferred, decoupled handlers | [10](10-events-input.md) |
| Scratch list | `ArenaAllocator` | O(1) reset, no heap | [7](07-memory-performance.md) |
| Drawing | `IRenderer` | backend-independent game code | [12](12-renderer.md) |
| Random columns | engine + own mapping | portable stream | this chapter |

#### Testing the Whole Engine

Determinism turns the whole engine into something a unit test can check:
play a scripted game, compare hashes, and on failure print the first
mismatching frame. The theory companion's sketch names three such tests;
the program adds two.

**Example 15.26** (The whole engine under test). The harness is a vector
of `TestCase { const char* name; std::function<bool()> body; }`, using the
type-erased callable of
[§10.1.2](10-events-input.md#1012-type-erasure-with-stdfunction), run in
order.

```text
--- Example 15.26: The whole engine under test
PASS Replay.BitIdentical
PASS Replay.DesyncDetectedAtFrame
PASS Rng.StandardSequence
PASS ReplayFile.RoundTrip
PASS Engine.MatchesStepFunction
5/5 tests passed
```

Each test is a property established earlier: Examples 15.7, 15.19, 15.8
(so a broken library is caught before any game test), 15.21, and 15.25
with a different seed, 7. A refactoring that changes any frame of any game
fails and names the frame; one that changes none passes, whatever it did
to the code. Production engines run hundreds of recorded replays on every
build, under the sanitizers, and the job system also under
ThreadSanitizer.

#### Exercises

**Exercise 15.26.** Which of the engine's subsystems would break the mini
game's determinism if used naively? Name the guard for each.

<details><summary>Answer</summary>

`Clock` (real time: use it only to count fixed steps); `ThreadPool`
(completion order: per-job slots folded by index); `World`'s
`unordered_map` (iteration order: commutative loop bodies, or sort);
`std::uniform_int_distribution` (library-specific: write your own
mapping); float physics from [Chapter 11](11-collision-physics.md)
(rounding order and contraction: fixed flags and trees, or fixed point).
The renderer, the arena and an event bus with integer handlers do not feed
back into the simulated state.

</details>

**Exercise 15.27.** Extend `EngineGame` with a second player on a second
script, and write a test that two lockstep peers stay in sync for 1000
frames.

<details><summary>Answer</summary>

Hint: add a second `player_x` and binding table (say `'j'` and `'l'`).
A frame's input becomes a pair of keys; Example 15.23's runner sends each
peer's key to the other and steps when both are present. Expect
`first_mismatch` to return the length.

</details>

## Further reading

- ISO/IEC 14882:2020, *Programming languages — C++*, International
  Organization for Standardization, 2020.
- M. Matsumoto and T. Nishimura, *Mersenne Twister: A 623-Dimensionally
  Equidistributed Uniform Pseudo-Random Number Generator*, ACM Transactions
  on Modeling and Computer Simulation, 1998.
- D. Lemire, *Fast Random Integer Generation in an Interval*, ACM
  Transactions on Modeling and Computer Simulation, 2019.
- D. Goldberg, *What Every Computer Scientist Should Know About
  Floating-Point Arithmetic*, ACM Computing Surveys, 1991.
- N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed.,
  SIAM, 2002.
- W. Kahan, *Further Remarks on Reducing Truncation Errors*, Communications
  of the ACM, 1965.
- P. Bettner and M. Terrano, *1500 Archers on a 28.8: Network Programming
  in Age of Empires and Beyond*, Game Developers Conference, 2001.
- J. Gregory, *Game Engine Architecture*, 3rd ed., CRC Press, 2018.
- R. Nystrom, *Game Programming Patterns*, Genever Benning, 2014.
