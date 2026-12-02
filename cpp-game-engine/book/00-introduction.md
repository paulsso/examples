# Introduction

A game engine is a program with a deadline. At 60 frames a second it has
16.7 ms to read the player's input, advance the simulation, resolve
collisions, decide what every enemy does and draw the result, and then it
must do it all again. Missing the deadline is visible: the picture stutters,
the controls feel late. That makes an engine one of the best places to learn
a systems language, because each design decision is paid for in a budget you
can measure.

This book teaches modern C++ by building a small 2D engine, one subsystem
per chapter: resource handles, a math library, generic containers,
polymorphic interfaces, allocators, an entity component system, a game loop,
an event bus, collision and physics, a renderer, pathfinding, a job system,
and finally a complete game. Each chapter teaches the language features its
subsystem needs, and why the subsystem is shaped the way it is.

Like its sister books, it follows a course whose code checks itself: every
number in the chapters, from the size of an object to the nodes a search
expands, is printed by a program that also asserts it.

## Why C++ for a game engine

Unreal Engine and Godot are written in C++, and so is the runtime core of
Unity, whose games are scripted in C#. C++ offers what makes C the language
of operating systems, plus three things C lacks.

**Zero-overhead abstraction.** Abstractions such as a `Vec2` with
arithmetic operators or a `Grid<T>` for any tile type compile to the code you
would have written by hand.
Stroustrup states the principle in two halves: what you do not use, you do
not pay for, and what you do use, you could not code better yourself. A
template is instantiated afresh for each type and inlined like hand-written
code; a virtual call costs two loads and an indirect jump, and the optimizer
removes even that when it can prove the target.

**Deterministic destruction.** An object's destructor runs at a known point,
the closing brace of its scope. No garbage collector pauses the game at an
unpredictable moment, the worst possible behaviour for a program with a
frame deadline. The same mechanism, RAII, makes every resource (a texture, a
file, a lock, a thread) release itself on every exit path, exceptions
included.

**Control of layout.** You decide where every byte lives. An engine that
stores its particles as one array per field instead of an array of structs
can run several times faster with the same arithmetic, because it moves less
memory.

For a reader who knows C, the change is easiest to see side by side.

| Task | C (the C book) | C++ (this book) |
|---|---|---|
| Release a resource | one `free` per path, by you (the C book, §7.2) | a destructor runs at scope exit (RAII) |
| Generic container | `void *` plus a size (the C book, §12.4) | templates: `std::vector<T>`, `Grid<T>` |
| Runtime polymorphism | a struct of function pointers (the C book, §12.5) | `virtual` functions; the compiler builds the vtable |
| Several functions, one name | impossible: `describe_int`, `describe_float` | overloading, chosen by argument type |
| Report an error | a status code (the C book, §12.3.2) | exceptions, or a status code where they are banned |
| State who owns memory | a comment | the type: `std::unique_ptr`, `std::shared_ptr` |
| Check a fact | at run time, with `assert` | also at compile time, with `static_assert` and concepts |

C++ keeps C's machine model, and most C still compiles. What it adds is a way
to make the compiler enforce the rules a C programmer keeps in their head.

## What this book teaches

Three subjects run side by side in every chapter.

**The language.** The rules that decide what a C++ program means: overload
resolution, object lifetime, the value categories that decide between a copy
and a move, templates and their constraints, and the rules of zero, three
and five, each cited from the standard.

**The machine underneath.** C++ is defined by an abstract machine, as C is,
but every rule has a cost on a real one. The book shows how objects and
vtables are laid out, which virtual calls the optimizer turns into direct
calls, how caches and memory bandwidth decide the speed of a loop, and what
threads and the memory model guarantee.

**The engine.** Each subsystem is built from scratch, and each chapter asks
what invariant it keeps, what it trades away, and what goes wrong without
it. The book also derives the mathematics and physics the code needs:
homogeneous coordinates and quaternions, the stability of integrators, the
convex geometry of collision, the fixed-timestep loop as a sampling problem,
and the reweighting that turns Dijkstra's algorithm into A\*.

Each idea is put more than one way: as a rule, as a picture (RAII as a
hotel key card that stops working at check-out, a vtable as a switchboard),
and as a comparison with C, with another design, or with an earlier chapter.

## Who this book is for

The book is written for second- and third-year university students in
computer science or engineering who know C and want to learn modern C++ and
how real-time systems are built. It suits a second programming course, a
course on game or simulation engines, or self-study before engine, graphics,
robotics or embedded work.

The prerequisites are these.

- **C.** Pointers, structs, `malloc` and `free`, and the idea of undefined
  behaviour: the sister C book is the prerequisite. Its last sub chapter
  (the C book, §12.5), on interfaces built from function pointers, prepares
  for [Chapter 5](05-polymorphism.md).
- **Linear algebra.** Vectors, dot products and small matrices; complex
  numbers help with rotations in [Chapter 3](03-game-math.md).
- **Calculus and a little mechanics.** Derivatives, Newton's second law and
  the harmonic oscillator, which tests the integrators of
  [Chapter 11](11-collision-physics.md).
- **Algorithms.** Big-O notation, heaps and graphs, as in a first
  data-structures course; [Chapter 13](13-pathfinding-ai.md) builds on
  Dijkstra's algorithm.

No course in computer architecture, compilers or concurrency is assumed;
every term, from *vptr* to *cache line* to *data race*, is defined where it
first appears. To run the code you need `g++`, `make` and `python3` on Linux.

## How the book is organised

Each chapter has four levels, numbered so that any passage can be referred
to exactly.

- A **chapter** opens with a few paragraphs: the problem, why it matters,
  what you will be able to do, and where it sits in the book.
- It has three or four **sub chapters**, numbered `N.k`, each one major
  idea, such as value categories or vtable layout.
- Each sub chapter has two or three **sections**, numbered `N.k.m`, and each
  section ends with its own **exercises**.
- Each section is made of a few unnumbered **topics**, one idea each, and
  every topic contains at least one **worked example**.

A reference such as `§5.2` means sub chapter 2 of
[Chapter 5](05-polymorphism.md), and `§5.2.1` a section within it.

**Worked examples** are numbered through the chapter as `Example N.j`. An
example poses a concrete question, works it in prose and code, and shows the
chapter program's output, compared with a fresh run whenever the book is
built.

**Exercises** are numbered `Exercise N.j.`, two to four at the end of every
section: programs to write, bugs to find, outputs to predict, and conceptual
questions. Every exercise has an answer or, for open-ended ones, a hint:
folded away on the web, printed in full in the book. Try each before opening
its answer. Answers that state a number are checked like the examples.

Each chapter ends with **Further reading**. Works are cited in the text by
author and year, such as Fiedler (2004) or Nystrom (2014), and the chapter
lists are merged with the course's reading list into one numbered
**Bibliography** at the end of the book. Two appendices precede it.

- **Appendix A, Running the course**: building and running the course
  program and its companions, and what each file holds.
- **Appendix B, Code reference**: a function-by-function account of the
  course program `main.cpp`, from `apply_damage` to `run_mini_game`. The
  chapters quote this code; the appendix is where to look up a contract.

## A roadmap

One paragraph per chapter follows. Every number quoted is printed and
checked by the course's programs, and the chapter named derives it. Timings
are single measurements on the book's machine and are marked as such.

**[Chapter 1](01-from-c-to-cpp.md), From C to C++.** References, overloading,
namespaces, `auto` and `constexpr`, each set against the C it replaces.
Overload resolution ranks conversion sequences
(C++20 [over.ics.rank]): with `describe(int)` and `describe(float)`
available, `describe(2.5)` is ambiguous, because `double` to `int` and
`double` to `float` are conversions of equal rank. References are aliases in
the language and pointers in the ABI: a struct holding an `int&` has
`sizeof` 8, that of an `int*`. An 8-byte `Vec2`, by contrast, is cheapest
passed by value, in one SSE register.

**[Chapter 2](02-classes-raii.md), Classes and RAII.** Constructors,
destructors, `const` member functions and deleted copies, through the
course's `TextureHandle` and a `Player` whose invariant survives 130 damage.
Members are constructed in declaration order and destroyed in reverse
(C++20 [class.base.init]). If the third member's constructor throws, the
first two are destroyed and the object's own destructor never runs, because
its lifetime never began: the log reads `+tex +snd -snd -tex`.

**[Chapter 3](03-game-math.md), Game Math.** A `Vec2` with overloaded
operators, dot and cross products, `lerp`, and a `Mat3` in homogeneous
coordinates, where translation becomes a matrix. Points carry `w = 1` and
directions `w = 0`, so one transform maps the point `(1, 0, 1)` to
`(100, 51)` but the direction `(1, 0, 0)` only to `(0, 1)`. Quaternions
double-cover the 3D rotations: a turn by 2π gives `q = −1`, by 4π `q = +1`.
For 2.5 rad in 10 steps, `slerp` advances 0.25 rad per step while `nlerp`
varies from 0.2030 to 0.2866 rad.

**[Chapter 4](04-templates-stl.md), Templates and the Standard Library.**
Function and class templates such as `Grid<T>`, instantiation, and the
standard algorithms with lambdas. C++20 concepts state a template's
requirements: `VectorSpace` and `InnerProductSpace` constrain math code by
its algebra, and subsumption (C++20 [temp.constr.order]) picks the more
capable overload. A `std::string` has `+` but no scalar multiplication, so it
is not a vector space, and `lerp(0.0, 10.0, 0.25) == 2.5` is checked by the
compiler.

**[Chapter 5](05-polymorphism.md), Polymorphism and Virtual Dispatch.**
Abstract bases, `override` and `final`, through `Enemy`, `Goblin` and
`Dragon`. Under the Itanium C++ ABI a polymorphic `Circle` is 16 bytes, a
vptr and then its fields, and because a virtual destructor takes two vtable
slots, `area()` sits at byte offset 16. The compiler's assembly shows when
the indirect jump disappears. In one run, calls over two shuffled types took
7.32 ns each against 2.91 ns sorted, about 18 cycles per mispredicted branch.

**[Chapter 6](06-move-semantics.md), Move Semantics and Smart Pointers.**
Value categories, the rule of five, and ownership as a type: `unique_ptr`
makes it a tree, `shared_ptr` a counted graph (three owners in the course's
asset demo), `weak_ptr` the edge that does not own. Returning a prvalue makes
0 copies and 0 moves, because a prvalue initializes its final object
directly (C++20 [dcl.init]); `std::move` of a `const` object silently makes
1 copy. In one run, copying a 64 MB vector took 34.06 ms and moving it
0.04 µs.

**[Chapter 7](07-memory-performance.md), Memory and Performance.** An arena
allocator, an object pool with a free list, and the cache. A pointer chase
measures the latency staircase, in one run from 1.8 ns per load at 16 KiB to
129.8 ns at 64 MiB; streaming reached 9.1 GB/s, and Little's law relates the
two as about 18 cache lines in flight. A 32-byte particle (29 bytes of
fields) moves 64 bytes per update as an array of structs and 24 as a struct
of arrays, predicting 2.67×; one run measured 3.09×.

**[Chapter 8](08-ecs.md), The Entity Component System.** Entities as IDs,
components as data, systems as functions. The course's `World` keeps a hash
map per component; production engines group entities by *archetype*, their
set of components, into tables of dense columns. With 200,000 entities in 4
archetypes, archetypes ran 8.0× faster in one run, with bit-identical
positions. The price is structural change: giving every 4th entity a velocity
performs 50,000 migrations, each a swap-remove that must keep the location
index consistent.

**[Chapter 9](09-game-loop.md), The Game Loop and Timing.** The fixed
timestep with an accumulator, over frame times of 16, 34, 8, 25 and 41 ms:
the 34 ms frame runs 3 physics steps, the 8 ms frame none. The accumulator is
a sampler: a 60 Hz simulation on a 50 Hz display steps `1 1 1 1 2`, a judder
with spectral lines at 10 and 20 Hz that interpolation removes at the cost of
one step of latency. A `float` clock drifts: after one hour of `t += 1/60` it
is 2.793 s behind, where `double` is off by 1.82·10⁻⁸ s.

**[Chapter 10](10-events-input.md), Events and Input.** An event bus on
`std::function`, deferred dispatch and key-to-action mapping. An RAII
`Subscription` ties a handler's lifetime to its subscriber's scope: audio
hears 2 hits while the UI, unsubscribed after the first, sees 12 damage. A
double-buffered queue, which the course's `dispatch()` now uses, turns a
`Ping`/`Pong` cycle that would hang a first version into 1 event per frame.

**[Chapter 11](11-collision-physics.md), Collision and Physics.** Boxes,
circles, push-out, and the semi-implicit Euler step of `integrate`. On the
oscillator at `h = 0.1`, explicit Euler's energy error reaches 2.10·10⁴ after
10³ steps, while semi-implicit Euler stays within `h/(2 − h) = 5.26·10⁻²`,
since it conserves a shadow energy to 2·10⁻¹⁴ over 10⁵ steps. At 60 Hz the
stiffest stable spring has `ω = 120 rad/s`. The separating axis theorem, the
Minkowski difference and GJK agree on 3000 random polygon pairs, GJK in at
most 5 iterations.

**[Chapter 12](12-renderer.md), The Renderer Abstraction.** An `IRenderer`
interface with a console backend, clipping and double buffering. The seam
makes decorators free: a counting renderer sees 43 draw calls, 11 of which
the framebuffer clips. Rasterization is sampling: on 625 lines, Bresenham's
algorithm gives every line the right pixel count, no gaps and no pixel more
than ½ from the ideal, yet 224 lines differ when drawn backwards.

**[Chapter 13](13-pathfinding-ai.md), Pathfinding and AI.** A\* and a guard
run by a finite state machine. A\* is Dijkstra's algorithm on reweighted
edges, optimal when the heuristic is consistent. On a 96×96 grid with 25%
walls, Dijkstra expands 6924 nodes, A\* with Manhattan distance 2505 for the
same cost 190, and weighted A\* (`w = 2`) 343 for cost 220. Hysteresis
cuts a noisy guard's transitions from 47 to 3.

**[Chapter 14](14-concurrency.md), Concurrency: A Job System.** Threads,
mutexes, condition variables and atomics, through a `ThreadPool` of about 60
lines. Eight jobs each increment a `std::atomic<int>`
10,000 times, and the count is exactly 80,000; with a
plain `int` it would be a data race (C++20 [intro.races]). Shared
resources, most likely memory bandwidth, limit the speedup: a parallel sum
reached only 1.76× on 4 threads in one run, which no serial fraction explains,
and four counters sharing a cache line ran 3.3× slower than padded ones.

**[Chapter 15](15-mini-game.md), The Mini Game.** *Asteroid Dodge* joins
input, update, collision and rendering in one loop seeded with 42.
Determinism belongs to the whole stack. The standard fixes `std::mt19937`'s
sequence, down to its 10,000th output, 4123659995 (C++20 [rand.predef]), but
not the distributions; and float addition is not associative, so a serial
sum of 2²⁰ floats gives 52321624.0 and a 4-chunk sum 52345312.0. Per-frame
state hashes catch a desync where it begins: flip the input at frame 6 and
they diverge from frame 6.

## Dependencies between chapters

The chapters are written to be read in order, but they do not all depend on
one another equally. The table, checked against the course's theory text,
lists what each chapter uses; parentheses mark a light dependence, one
section or comparison that can be taken on trust.

| Chapter | Uses | Used by |
|---|---|---|
| 1 From C to C++ | (the C book) | 2, 3, 4, (5), (9) |
| 2 Classes and RAII | 1 | 5, 6, 7, 10, 14, (3), (12) |
| 3 Game math | 1, (2) | 4, 8, 9, 11, 13, (7) |
| 4 Templates and the STL | 1, 3 | 7, 8, 10, 12, 13, (6), (9), (14), (15) |
| 5 Polymorphism | 2, (1) | 12, (8), (10), (11) |
| 6 Move semantics | 2, (4) | 10, 14, 15, (7), (12) |
| 7 Memory and performance | 2, 4, (3), (6) | 8, 14, (15) |
| 8 Entity component system | 3, 4, 7, (5) | 15, (10), (13), (14) |
| 9 Game loop and timing | 3, (1), (4) | 10, 11, 15, (12), (13) |
| 10 Events and input | 2, 4, 6, 9, (5), (8) | 15, (12) |
| 11 Collision and physics | 3, 9, (5) | (15) |
| 12 Renderer abstraction | 4, 5, (2), (6), (9), (10) | 15 |
| 13 Pathfinding and AI | 3, 4, (8), (9) | (none) |
| 14 Concurrency | 2, 6, 7, (4), (8) | (15) |
| 15 Mini game | 6, 8, 9, 10, 12, (4), (7), (11), (14) | (none) |

In a looser sense [Chapter 1](01-from-c-to-cpp.md) and
[Chapter 2](02-classes-raii.md) underlie every page: references, overloading
and RAII appear in all the code that follows. Some reading paths:

- **The language core**: Chapters [1](01-from-c-to-cpp.md), [2](02-classes-raii.md), [4](04-templates-stl.md), [5](05-polymorphism.md) and [6](06-move-semantics.md).
- **Mathematics and physics**: Chapters [3](03-game-math.md), [9](09-game-loop.md) and [11](11-collision-physics.md).
- **Performance**: Chapters [5](05-polymorphism.md), [7](07-memory-performance.md), [8](08-ecs.md) and [14](14-concurrency.md).
- **Engine architecture**: Chapters [8](08-ecs.md), [9](09-game-loop.md), [10](10-events-input.md), [12](12-renderer.md) and [15](15-mini-game.md).

The course suggests four stages: beginner (Chapters [1](01-from-c-to-cpp.md)–[4](04-templates-stl.md)),
intermediate ([5](05-polymorphism.md)–[9](09-game-loop.md)), advanced
([10](10-events-input.md)–[13](13-pathfinding-ai.md)) and expert
([14](14-concurrency.md)–[15](15-mini-game.md)). A semester can take one chapter a
week and end with a project, such as an SDL backend for `IRenderer` or a
parallel movement system over the ECS.

## How to use the code

Three kinds of program accompany the book. All are deterministic: random
numbers come from seeded generators, and no quoted output contains a timing,
an address or a thread ID.

**The course program.** `main.cpp` holds the course's fifteen chapters as
commented C++17, each a set of small functions and classes and a `demo_`
driver. From the course directory:

```bash
make run      # build with -std=c++17 -Wall -Wextra -pedantic -O2 -pthread and run
make debug    # rebuild with -g -O0 for stepping through in gdb
make clean    # remove the binaries
```

**The theory examples.** `theory_examples.cpp` holds the deeper experiments,
from quaternions to GJK; it also reads the assembly of `theory_devirt.cpp`
and asserts which virtual calls the optimizer removed. `make theory` builds
and runs everything at `-O2`, then again with the sanitizers at reduced
sizes; a passing run ends:

```text
70/70 checks passed
ALL THEORY EXAMPLES PASSED
sanitized theory run (ASan+UBSan): CLEAN
```

**The chapter example programs.** Each chapter has its own program,
`book/examples/chNN.cpp`, which includes the course code rather than copying
it:

```cpp
#define main course_main
#include "../../main.cpp"
#undef main
```

The rename matters more in C++ than in C: a program may not call `main` at
all (C++20 [basic.start.main]), but `course_main` is an ordinary function,
and the chapter's program can use every `static` function and class of the
course. Every check therefore tests the real code. Each worked example
begins with a call such as `example("5.3", "title")`, which prints the
`--- Example` header line; the program then prints the quoted output and
asserts each fact with the macros of `book/examples/book_check.h`:

```cpp
#define CHECK(cond, ...) book_check_((cond) ? 1 : 0, __FILE__, __LINE__, __VA_ARGS__)
```

`CHECK(cond, message, …)` tests a condition; `CHECK_CLOSE(got, want, tol,
message)` compares two numbers, relatively for values above one. A failure
is reported on standard error, leaving the quoted output intact, and makes
the program exit nonzero. Facts the compiler can decide are checked earlier
still: the theory code states
`static_assert(std::is_trivially_copyable_v<Vec2> && sizeof(Vec2) == 8)`,
and a build in which that is false does not compile. To check the book:

```bash
make book-check          # every chapter
make book-check CH=7     # one chapter
```

This builds each program as C++20 with the sanitizers, runs it, confirms
that every output block in the chapter appears verbatim in its output, and
checks the chapter's structure. A chapter passes only with zero failures.

**The sanitizers.** The theory and book programs add
`-fsanitize=address,undefined -fno-sanitize-recover=undefined`, which switch
on three run-time checkers built into GCC.

- **AddressSanitizer** (ASan) stops the program at an out-of-bounds
  access, a use after free (such as a reference into a vector that has since
  reallocated) or a double delete, with a report naming the line.
- **UndefinedBehaviorSanitizer** (UBSan) aborts at signed overflow, bad
  shifts, null or misaligned accesses, calls through an object of the wrong
  dynamic type, and more.
- **LeakSanitizer**, part of ASan on Linux, fails the run if any allocation
  has leaked, that is, is no longer reachable at exit, such as a
  `shared_ptr` cycle.

A fourth, **ThreadSanitizer** (`-fsanitize=thread`), finds data races but
cannot share a build with ASan; [Chapter 14](14-concurrency.md) describes it.

The book's programs therefore *never execute* undefined behaviour. When a
chapter shows some, the code is an excerpt that is not run, set beside the
defined alternative that is.

**The principle.** *Every number and every output in this book comes from a
program that asserts it.* If a chapter states that a particle occupies 32
bytes, one line computes the number and another compares it with an
independent value: a hand calculation, a second method, `sizeof` or
`alignof`. If the code changes and the
number moves, the build fails before the text can go out of date. Timings
are the exception, since they vary between machines and runs. A chapter
that discusses one, such as the 2.5× cost of mispredicted virtual calls,
says it is one measurement and explains the mechanism; the program asserts
only what does not vary, such as an ordering or a count.

## Conventions

**The platform.** C++ leaves many properties to the implementation: the
sizes of the fundamental types, the layout of polymorphic objects, the
algorithm behind each random distribution. Every number in this book was
produced on one platform:

- **x86-64 Linux**, little-endian, in the LP64 data model, with 8-byte
  pointers;
- **GCC 13.3** with its standard library, **libstdc++**;
- the **Itanium C++ ABI**, which GCC and Clang use on Linux and macOS for
  object and vtable layout, name mangling and exceptions, with the System V
  calling convention, which passes small structs such as `Vec2` in
  registers.

Timings come from a 4-core Xeon at 2.1 GHz with 48 KiB of L1 data cache and
2 MiB of L2 per core and a 260 MiB shared L3. Where a value depends on these
choices, the text says so; the rules of the language do not change.

**The standard.** The book teaches C++20, ISO/IEC 14882:2020, and cites it
by *stable name*, the bracketed tag each clause carries: C++20
[class.copy.ctor] is the clause on copy and move constructors. Section
numbers shift between editions while stable names rarely change, and a
citation can be looked up in the free final draft, N4861. Where a rule
changed, the text names the edition: guaranteed copy elision arrived in
C++17, concepts in C++20. The course program is C++17; the theory and
book programs are C++20.

Three kinds of behaviour recur, named with the standard's terms:

- **Implementation-defined** (C++20 [defns.impl.defined]): the
  implementation chooses and documents, as for `sizeof(long)`.
- **Unspecified** (C++20 [defns.unspecified]): one of several outcomes, with
  no duty to say which. Whether a reference occupies storage is unspecified
  (C++20 [dcl.ref]); here a reference member takes 8 bytes.
- **Undefined** (C++20 [defns.undefined]): no requirements at all, as for a
  data race.

A moved-from standard-library object is *valid but unspecified* (C++20
[lib.types.movedfrom]). That is not undefined: you may destroy it, assign to
it or ask its size, but not assume what the size is.

**References.** References to this book are links, which become page numbers
in print: [Chapter 5](05-polymorphism.md), or a section within it.
References to the standard are plain text, "C++20" and a bracketed stable
name. So a bracketed name means the standard, and a linked § means this
book. The C book is cited in plain text, as "the C book, §7.2", and examples
and exercises by name, as "Example 5.3".

**Code.** Code appears in shaded blocks marked as C++. Excerpts are short,
real extracts of `main.cpp` or of a chapter's program, never pseudocode. The
course's style shows in its physics step, the semi-implicit Euler method
that [Chapter 11](11-collision-physics.md) analyses:

```cpp
static void integrate(Body& body, Vec2 gravity, float dt)
{
    body.velocity += gravity * dt;
    body.position += body.velocity * dt;
}
```

`Body&` is a reference, so the caller's body is updated without pointer
syntax; `Vec2` is taken by value, in a register; and the overloaded `+=` and
`*` make the code read like the physics. The order of the two lines is the
method: velocity first, then position with the new velocity.

**Output.** Program output has its own blocks, set apart from code. Each
starts with the line `--- Example N.j: title` and is a verbatim copy of a
run, with no edits or elisions.

**Mathematics.** Formulas in the text are set in a mathematical face, such as
`O(n log n)`, `ω₀ = √(k/m)` or `q = (cos θ/2, n̂ sin θ/2)`, with a matrix
written row by row, `[R t; 0 1]`. Displayed equations stand on their own
line, indented:

    concurrency = throughput × latency.

Sizes are in bytes, with 1 KiB = 1024 bytes and 1 MiB = 1024 KiB;
hexadecimal is written as in C++, with a `0x` prefix.

## Further reading

- B. Stroustrup, *The C++ Programming Language*, 4th ed., Addison-Wesley,
  2013.
- ISO/IEC 14882:2020, *Programming languages — C++*, International
  Organization for Standardization, 2020.
- S. Meyers, *Effective Modern C++*, O'Reilly Media, 2014.
- J. Gregory, *Game Engine Architecture*, 3rd ed., CRC Press, 2018.
- R. Nystrom, *Game Programming Patterns*, Genever Benning, 2014.
- A. Williams, *C++ Concurrency in Action*, 2nd ed., Manning, 2019.
