# Chapter 13 — Pathfinding and AI

An enemy that walks into walls looks broken. An enemy that knows the shortest
way round a wall but cannot decide whether to chase you or give up looks
broken in a different way: it twitches. Game *artificial intelligence* (AI),
in the modest sense game programmers use the term, is the code that makes
non-player characters look purposeful, and it splits into two questions.
*Where should I go?* is answered by a pathfinding search over a map. *What
should I do?* is answered by a decision structure, most often a finite state
machine. The course's code has one of each: `find_path_astar`, an A\* search
over a tile grid, and `class Guard`, a three-state machine that patrols,
chases and attacks.

This chapter builds the search from the ground up. A tile map is a graph;
breadth-first search finds shortest paths when every step costs the same;
Dijkstra's algorithm handles different costs; and A\* is Dijkstra's
algorithm on edge weights tilted towards the goal by a *heuristic*, an
estimate of the remaining distance. That central result explains why a
*consistent* heuristic gives optimal paths, why a better one expands fewer
nodes, and what *weighted* A\*, the speed dial most games turn, gives up.
The second half turns to decisions: the `Guard`, three ways to write a
state machine in C++, and *hysteresis*, the two-threshold trick that stops
a machine from chattering on noisy input.

After this chapter you can implement BFS, Dijkstra and A\* with the
standard library's `std::queue` and `std::priority_queue`, prove when they
return shortest paths, measure heuristics by the nodes they expand, and
write state machines that are explicit, debuggable and robust to noise.
The C++ along the way is the C++ of containers and value types:
container adaptors and their comparators, `std::tuple`'s lexicographic
order, structured bindings and the lifetime trap hidden in `top()`,
`enum class`, and `std::variant` with `std::visit`. The chapter uses
`Vec2` from [Chapter 3](03-game-math.md) and `Grid<T>` from
[Chapter 4](04-templates-stl.md); the fixed time step of
[Chapter 9](09-game-loop.md) sets the rhythm in which AI runs.

All examples come from `book/examples/ch13.cpp`, which includes the
course's `main.cpp` and checks every number quoted here, under
AddressSanitizer and UndefinedBehaviorSanitizer. Random maps and noise come
from seeded `std::mt19937` generators. The generator's sequence is fixed by
the standard, but the algorithms of `std::bernoulli_distribution` and
`std::normal_distribution` are not (C++20 [rand.dist]), so the exact maps
are those of libstdc++ with GCC 13.3 on x86-64 Linux.

## 13.1 Graphs and Breadth-First Search

Every pathfinding algorithm in this chapter works on a *graph*, and a tile
map is a graph in disguise. This sub chapter makes the graph explicit,
counts its parts, and runs the simplest shortest-path algorithm on it.

### 13.1.1 The Tile Grid as a Graph

This section defines vertices and edges for a grid and shows how the course
represents positions and tiles in memory.

#### Vertices, Edges and GridPos

A *graph* is a set of *vertices* (also called *nodes*) and a set of *edges*,
each edge joining two vertices. On a tile map the vertices are the walkable
tiles and an edge joins two tiles that a character can step between in one
move. The course uses *4-connectivity*: a tile's neighbours are the tiles
directly east, west, south and north, never the diagonals. A *path* is a
sequence of vertices in which consecutive ones are joined by edges; its
*length*, for now, is its number of edges, or *steps*.

The course gives tile positions their own type:

```cpp
struct GridPos {
    int x = 0;
    int y = 0;
};
```

It looks like a needless twin of `Vec2`, but the separation is the point.
A `Vec2` is a position in continuous world space, measured in metres or
tiles as a `float`; a `GridPos` is a discrete cell index. Code that passes
one where the other is meant is a classic bug: the physics hands the
pathfinder `(3.7, 1.2)`, the pathfinder silently truncates it, and the
enemy walks to the wrong tile. Two distinct types with no conversion
between them turn that bug into a compile error. It is the same reasoning
as the `units` namespace of [§1.4.1](01-from-c-to-cpp.md#141-namespaces): the type
system is a free checker, so put the distinctions you care about into
types.

`GridPos` is an *aggregate* (C++20 [dcl.init.aggr]): a class with no
user-declared or inherited constructors, no private or protected direct
non-static data members, no virtual functions and no virtual, private or
protected base classes. Since C++14 an aggregate may have default member
initializers, so `GridPos{}` is `(0, 0)` and `GridPos{ 8, 1 }` initializes
the members in order. In C a local `struct GridPos p;` holds garbage; here
`GridPos p;` is `(0, 0)`.

**Example 13.1** (GridPos, Vec2 and the tile index). The program prints
the layout of the two coordinate types and the round trip from a tile to
its index in the grid's flat storage and back.

```text
--- Example 13.1: GridPos, Vec2 and the tile index
sizeof(GridPos) 8, alignof 4; sizeof(Vec2) 8, alignof 4
GridPos is an aggregate: yes; GridPos{} = (0, 0)
10x6 map: tile (8, 1) -> index 18 -> (8, 1)
```

The two types have identical layouts, so only the distinct *name* keeps
them apart; the program checks that neither converts to the other. The
last line is `Grid<T>`'s row-major layout from
[§4.2.1](04-templates-stl.md#421-grid-one-flat-vector): tile `(x, y)` lives at `i = y·w + x`,
and the inverse is `x = i mod w`, `y = i / w`. `find_path_astar` uses both
directions.

#### Implicit Graphs and Counting Edges

A textbook graph is stored explicitly, as adjacency lists: for each vertex,
a vector of its neighbours. A tile map never is. Its graph is *implicit*:
the neighbours of `(x, y)` are computed on demand by adding the four
offsets and checking two conditions, which the course writes as

```cpp
const int dx[4] = { 1, -1, 0, 0 };
const int dy[4] = { 0, 0, 1, -1 };
...
if (!map.in_bounds(nx, ny) || map.at(nx, ny) != 0) continue;
```

The implicit graph costs no memory beyond the map itself and changes
automatically when a door opens. An adjacency list would cost a vector per
tile for information that four additions recompute.

A useful identity for checking any graph code is the *handshake lemma*:
the sum of the degrees of all vertices (the *degree* is the number of
neighbours) is twice the number of edges, because each edge is counted
once from each end. An undirected edge is two *directed* edges, one each
way, and search algorithms consider the directed ones.

**Example 13.2** (The demo map as a graph). The course demo builds a 10×6
map with a wall in column 5, rows 0 to 3:

```cpp
Grid<int> map(10, 6, 0);
for (int y = 0; y < 4; y++) {
    map.at(5, y) = 1;
}
```

The program counts its vertices and edges two ways.

```text
--- Example 13.2: The demo map as a graph
tiles 60, walls 4, open (vertices) 56
edges: horizontal 46 + vertical 46 = 92; sum of degrees 184 = 2 x 92
```

The hand count agrees. Rows 0 to 3 each have 9 horizontal pairs, of which
2 touch the wall, leaving 7; rows 4 and 5 have all 9: `4·7 + 2·9 = 46`.
Columns other than 5 have 5 vertical pairs each, and column 5 has one pair
(rows 4 and 5) with no wall in it: `9·5 + 1 = 46`. The degrees sum to 184,
which is the number of directed edges any search on this map can examine.

#### Exercises

**Exercise 13.1.** How many undirected edges does an open `W×H` grid with
4-connectivity have? Evaluate it for 96×96.

<details><summary>Answer</summary>

Each of the `H` rows has `W − 1` horizontal edges and each of the `W`
columns has `H − 1` vertical ones, so `E = H(W − 1) + W(H − 1)`. For 96×96
that is `2·96·95 = 18240`; the program confirms it with the handshake
lemma.

</details>

**Exercise 13.2.** In a 96-wide grid, what is the index of tile
`(95, 95)`, and which tile has index 4321?

<details><summary>Answer</summary>

`95·96 + 95 = 9215`, the last of the 9216 cells. For 4321:
`4321 mod 96 = 1` and `4321 / 96 = 45`, so tile `(1, 45)`.

</details>

**Exercise 13.3.** A colleague proposes replacing `GridPos` with `Vec2`
"to save a type". Give two bugs the change would admit, and write the one
function that should convert between the spaces.

<details><summary>Answer</summary>

Passing a world position to `Grid::at` would silently truncate
`(3.7, 1.2)` to `(3, 1)` (only `-Wconversion` warns), and comparing a path
tile with an entity position by `==` would almost never be true. Convert in
one named place, for example
`GridPos tile_of(Vec2 p) { return { int(std::floor(p.x)), int(std::floor(p.y)) }; }`;
`std::floor` matters for negative coordinates, where truncation rounds
towards zero.

</details>

### 13.1.2 Breadth-First Search

*Breadth-first search* (BFS) visits a graph in rings of increasing distance
from a source. On a graph whose edges all cost the same, those rings are
the shortest-path distances, so BFS is already a complete pathfinder for
the course's grid.

#### The Frontier as a FIFO Queue

BFS keeps a *frontier*: tiles discovered but not yet examined. It removes
the oldest, and appends each unseen neighbour with a distance one greater.
"Oldest first" is a *first-in, first-out* (FIFO) queue, the container
adaptor `std::queue` (C++20 [queue]). An *adaptor* wraps a sequence
container behind a narrower interface; `std::queue<T>` wraps
`std::deque<T>` by default. The heart of the chapter program's `bfs` is

```cpp
std::queue<std::pair<int, int>> frontier;          /* (tile index, distance) */
...
while (!frontier.empty()) {
    auto [cur, d] = frontier.front();
    frontier.pop();
    const int x = cur % w, y = cur / w;
    for (int k = 0; k < 4; k++) {
        const int nx = x + DX[k], ny = y + DY[k];
        if (!map.in_bounds(nx, ny) || map.at(nx, ny) != 0) continue;
        const std::size_t ni = index(nx, ny);
        if (r.dist[ni] != -1) continue;            /* already discovered */
        r.dist[ni] = d + 1;
        r.came_from[ni] = cur;
        frontier.emplace(static_cast<int>(ni), d + 1);
    }
}
```

Think of a stone dropped into a pond: the ripple reaches every point at
distance 1 before any at distance 2, and never passes a point twice. The
queue is the ripple's edge; the `dist` array, initialized to −1, records
where the water has been. Unlike a hand-written C queue, `std::queue` owns
its storage (RAII, [§2.2.1](02-classes-raii.md#221-scope-and-destructors)) and frees it when
`frontier` goes out of scope.

**Example 13.3** (BFS distances from S). BFS from the demo's start tile
`S = (1, 1)`; the table prints each tile's distance, with `#` for walls.

```text
--- Example 13.3: BFS distances from S
   2  1  2  3  4  # 12 13 14 15
   1  0  1  2  3  # 11 12 13 14
   2  1  2  3  4  # 10 11 12 13
   3  2  3  4  5  #  9 10 11 12
   4  3  4  5  6  7  8  9 10 11
   5  4  5  6  7  8  9 10 11 12
reached 56 tiles; distance to G (8, 1) = 13; farthest tile 15 steps
```

Left of the wall the numbers are Manhattan distances from S. Right of it
every route passes the gap below the wall, so tile `(6, 3)`, next to the
wall, is 9 steps from S. The goal `G = (8, 1)` is 13 steps away: down 3, across
7, up 3. The farthest tile is the top-right corner, `(9, 0)`, at 15. The
program checks every distance against the Bellman–Ford algorithm (relax
every edge until nothing changes) and that each open tile entered the
queue once.

#### Shortest Paths in Layers

Why are BFS distances shortest distances? Call the set of tiles at
distance `k` from the source *layer* `k`. The queue always holds the tail
of layer `k` followed by the head of layer `k + 1`, never anything else,
because every tile appended while processing layer `k` gets distance
`k + 1`. So BFS finishes a layer before starting the next. Every label is
the length of a real path, so none is too small; and a tile whose true
distance is `k` has a neighbour at `k − 1`, which, when processed, labels
it `k` unless an earlier layer already did. This *invariant* (a property
that holds at every iteration) is the whole proof.

To recover the path, not just its length, BFS records for each tile the
tile it was discovered from, in `came_from`. Following those links back
from the goal walks a shortest path in reverse; `std::reverse` puts it in
order. This is the *predecessor tree*: every reached tile has exactly one
parent, the source has none, and the tree's branches are shortest paths.

**Example 13.4** (BFS layers and the reconstructed path).

```text
--- Example 13.4: BFS layers and the reconstructed path
layer sizes: 1 4 6 6 6 4 2 2 2 3 4 5 5 3 2 1  (sum 56)
path: 14 tiles, 13 steps
  .....#....
  .S***#..G.
  ....*#..*.
  ....*#..*.
  ....*****.
  ..........
```

Layer 0 is S alone; layer 1 is its four open neighbours. The layers stay
small in the middle (2, 2, 2 at distances 6 to 8) because the only way
forward is the two-tile gap below the wall, a *bottleneck*, and then widen
again on the far side. The path has 14 tiles and 13 steps, as long as the
course's A\* path (Example 13.11) though by a different route: a grid has
many shortest paths, and the order of examining neighbours picks one.
Tiles against steps is a recurring off-by-one: `path.size()` counts both
endpoints.

#### One Search for Many Agents: Distance Fields

BFS from the *goal* instead of the start answers a different question:
the distance from every tile to the goal at once. On an undirected graph
this *distance field* (also called a *flow field*) is the same set of
distances read the other way. Any agent, anywhere, finds a shortest path by
stepping each tick to a neighbour whose distance is one less: walking
downhill on the field. One search serves every agent heading for the same
target, which is why strategy games with hundreds of units moving to one
rally point use fields, while a lone guard uses A\*.

**Example 13.5** (A distance field from G guides every agent).

```text
--- Example 13.5: A distance field from G guides every agent
  15 14 13 12 11  #  3  2  1  2
  14 13 12 11 10  #  2  1  0  1
  13 12 11 10  9  #  3  2  1  2
  12 11 10  9  8  #  4  3  2  3
  11 10  9  8  7  6  5  4  3  4
  12 11 10  9  8  7  6  5  4  5
agent at (1, 1): 13 steps downhill, A* says 13
agent at (0, 5): 12 steps downhill, A* says 12
agent at (3, 0): 12 steps downhill, A* says 12
agent at (9, 4): 4 steps downhill, A* says 4
```

The field's value at S is 13, the same as S's distance to G in
Example 13.3, as symmetry requires. Each agent's downhill walk has exactly
as many steps as its field value and as the course's A\* path, and a
downhill neighbour always exists: if a tile at distance `k > 0` had no
neighbour at `k − 1`, nothing could have discovered it at `k`. The trade-off
is memory and freshness: the field is one `int` per tile and must be
recomputed when the target moves.

#### Exercises

**Exercise 13.4.** Predict the BFS distances from the centre of an open
5×5 grid. What is the farthest distance, and how many tiles are at
distance 2?

<details><summary>Answer</summary>

On an open grid BFS distance is Manhattan distance. From `(2, 2)` the
corners are farthest, at 4. Distance 2 is reached by `(±2, 0)`, `(0, ±2)`
and the four `(±1, ±1)`: 8 tiles. The program confirms both.

</details>

**Exercise 13.5.** A student marks a tile as visited when it is *popped*
from the queue instead of when it is *pushed*. Are the distances still
correct? What does it cost? Predict the direction of the change for BFS
from the corner of an open 10×10 grid.

<details><summary>Answer</summary>

The distances stay correct, because the first time a tile is popped is
still from the earliest layer. But a tile can now be pushed once by each
neighbour that reaches it before it is popped, so the queue holds
duplicates. From the corner of a 10×10 grid the program counts 100 pushes
when marking on push and 181 when marking on pop. On larger maps the
duplicates waste memory and time in proportion.

</details>

**Exercise 13.6.** Twenty enemies must each reach the player. When is one
BFS distance field from the player cheaper than twenty A\* searches, and
when is it not?

<details><summary>Hint</summary>

The field costs one full search per player move; each A\* costs only its
expansions, far fewer when enemies are close. Fields win when many agents
share a target that moves rarely; per-agent A\* wins for few agents with
different targets.

</details>

## 13.2 Dijkstra's Algorithm

Real maps are not uniform. Mud is slower than road, climbing is slower
than walking, and a corridor watched by a turret is "expensive" even if it
is short. This sub chapter gives edges different costs, replaces BFS's
queue with a priority queue, and looks closely at how the C++ standard
library builds one.

### 13.2.1 Weighted Graphs and Relaxation

This section introduces edge costs, Dijkstra's algorithm, and the
invariant that makes it correct.

#### Terrain Costs

A *weighted graph* attaches a *cost* `c(u, v) ≥ 0` to each directed edge
`u → v`; the cost of a path is the sum of its edge costs, and a *shortest
path* is one of least cost. On a tile map the simplest model charges the
cost of the tile being entered, so `c(u, v) = cost(v)`. BFS ignores costs:
it minimizes the number of steps, which is the right answer only when every
step costs the same.

*Dijkstra's algorithm* (Dijkstra, 1959) generalizes BFS. It keeps a
tentative distance `dist[v]` for every vertex, initially infinite except
`dist[s] = 0`, and repeatedly takes the unfinished vertex with the
*smallest* tentative distance, declares it finished (*settled*), and
*relaxes* each of its outgoing edges:

    if dist[u] + c(u, v) < dist[v]:  dist[v] ← dist[u] + c(u, v),  came_from[v] ← u.

"Relax" is a historical word for "tighten": the estimate `dist[v]` can only
come down. BFS is the special case in which all costs are 1, where "the
smallest tentative distance" is simply "the oldest in the queue".

**Example 13.6** (Steps versus cost through a swamp). An open 10×6 map
with a swamp (`~`, cost 5 to enter) in columns 4 and 5, rows 0 to 3; every
other tile costs 1. BFS and Dijkstra go from S to G.

```text
--- Example 13.6: Steps versus cost through a swamp
BFS (fewest steps): 7 steps, cost 15
  ....~~....
  .S******G.
  ....~~....
  ....~~....
  ..........
  ..........
Dijkstra (least cost): 13 steps, cost 13
  ....~~....
  .S**~~**G.
  ...*~~*...
  ...*~~*...
  ...****...
  ..........
```

BFS walks straight through: 5 dry steps and 2 swamp steps,
`5·1 + 2·5 = 15`. Dijkstra walks round the swamp: right 2, down 3, right 3,
up 3, right 2, 13 steps of cost 1, total 13. Neither is wrong; they answer different
questions. The program checks Dijkstra's cost against Bellman–Ford on the
same map.

#### The Greedy Invariant

Dijkstra's algorithm is *greedy*: once a vertex is settled, its distance is
never revised. Why is that safe? Suppose `u` is the unsettled vertex with
the smallest `dist[u]`, and suppose some cheaper path to `u` existed. That
path starts at the (settled) source and must leave the settled set at some
first unsettled vertex `y`. Everything before `y` is settled with its
correct distance, so `dist[y]` is at most the cost of the path's prefix up
to `y`, and the rest of the path from `y` to `u` costs at least 0. So
`dist[y] ≤ cost(path) < dist[u]`, contradicting the choice of `u`. The step
"the rest costs at least 0" is the only place the proof uses `c ≥ 0`, and
it is essential: with a negative edge, a vertex settled early could later
be reached more cheaply (Exercise 13.7).

The analogy is a flood from the source over hilly ground, where an edge's
cost is the time water takes to cross it. The water reaches each point for
the first time along the fastest route, and once a point is wet it stays
wet: no later arrival can make it "wetter". Negative costs would be water
arriving before it left.

**Example 13.7** (Dijkstra by hand on five nodes). An undirected graph:
A–B 4, A–C 1, C–B 2, B–D 1, C–D 5, D–E 3. The program prints each pop and
each successful relaxation.

```text
--- Example 13.7: Dijkstra by hand on five nodes
pop A@0  relax: B=4 C=1
pop C@1  relax: B=3 D=6
pop B@3  relax: D=4
pop B@4  stale (dist[B] = 3), skip
pop D@4  relax: E=7
pop D@6  stale (dist[D] = 4), skip
pop E@7  relax:
final: A 0, B 3, C 1, D 4, E 7; 7 pushes, 2 stale pops
```

Vertices settle in increasing distance: A, C, B, D, E. B receives 4 and
then 3; D receives 6 and then 4. Each improvement pushes a new entry, and
the old ones, `B@4` and `D@6`, surface later and are skipped as *stale*;
the next section explains why. The distances agree with Bellman–Ford.

#### Exercises

**Exercise 13.7.** A directed graph has A→B 2, A→C 3 and C→B −2. Run
Dijkstra from A. What distance does it report for B, and what is the
truth?

<details><summary>Answer</summary>

A sets B to 2 and C to 3. B is settled at 2. Then C offers B
`3 − 2 = 1`, but B is already final: with a closed set Dijkstra reports
2; the truth is 1. (Without a closed set B would be re-expanded, which
repairs this case but can take exponential time on bad graphs.) Negative
edges need Bellman–Ford, or Johnson's reweighting, which returns in
[§13.3](#133-a-search-and-heuristics).

</details>

**Exercise 13.8.** With tile-entry costs, `c(u, v) = cost(v)`, is the
cost from S to G the same as from G to S?

<details><summary>Answer</summary>

Not in general. The path S→G pays for every tile except S; the reversed
path pays for every tile except G. So the two costs of the same route
differ by `cost(G) − cost(S)`, and the optimal routes can differ when the
endpoints sit on different terrain. In Example 13.6 both cost 1, so the
costs agree. A distance field from G must therefore relax edges backwards
to give costs *to* G.

</details>

**Exercise 13.9.** In Example 13.7 change the C–B weight from 2 to 3.
Predict the final distances, the number of pushes and the number of stale
pops.

<details><summary>Answer</summary>

B now ties at 4 by both routes; the strict `<` keeps the first, so B is
pushed once. D gets 6 through C, then 5 through B. So B 4, D 5, E 8, with
6 pushes (A, B, C, D@6, D@5, E) and 1 stale pop (`D@6`). The program
confirms all five numbers.

</details>

### 13.2.2 The Open Set in C++

The set of discovered but unsettled vertices is called the *open set*.
Dijkstra and A\* need to take its smallest element repeatedly, which is
the job of a *priority queue*. This section shows how the course builds
one from the standard library, and the C++ details that make it correct.

#### std::priority_queue and std::greater

`std::priority_queue<T, Container, Compare>` (C++20 [priority.queue]) is a
container adaptor that keeps its elements in a *binary heap*: an array
arranged as a complete binary tree in which every parent is "not less"
than its children under `Compare`. Pushing and popping cost `O(log n)`;
looking at the top costs `O(1)`. The default `Compare` is `std::less<T>`,
which puts the *largest* element on top: a *max-heap*. Dijkstra needs the
smallest, so the course flips the comparison:

```cpp
using OpenEntry = std::tuple<int, int, int>;
std::priority_queue<OpenEntry, std::vector<OpenEntry>, std::greater<OpenEntry>> open;
```

`std::greater<T>` (C++20 [comparisons.greater]) is a function object
returning `a > b`, which turns the heap into a *min-heap*. The container
argument must be spelled out because template arguments are positional.
Unlike a C heap driven by a comparison function pointer, as with `qsort`,
the comparator here is a type, so the compiler inlines it into the heap's
sift loops.

The entries are tuples ordered *lexicographically* (C++20 [tuple.rel]):
compare the first elements, and only if they are equal compare the second,
and so on, like words in a dictionary. Putting the priority `f` first makes
the heap order by `f`; the coordinates that follow only break ties. That
tie-break is not neutral, as [§13.3.2](#1332-heuristic-quality-and-weighted-a)
will show.

**Example 13.8** (std::priority_queue: max-heap by default, min-heap with
std::greater). Four tuples are pushed into each kind of queue and popped.

```text
--- Example 13.8: std::priority_queue: max-heap by default, min-heap with std::greater
default (std::less):   (5,2,1) (5,1,7) (3,9,9) (3,0,4)
with std::greater<T3>: (3,0,4) (3,9,9) (5,1,7) (5,2,1)
```

The min-heap pops in exactly the order `std::sort` produces, and the
max-heap in the reverse; the program checks both. Within equal first
elements the second decides: `(3,0,4)` before `(3,9,9)`.

#### Lazy Deletion

When Dijkstra lowers `dist[v]`, the entry for `v` already in the heap is
now wrong. The textbook remedy is a *decrease-key* operation that finds the
entry and moves it up the heap. `std::priority_queue` has no such
operation: it exposes no way to find an element. The course instead uses
*lazy deletion*: push a second entry with the new, smaller key and leave
the old one where it is. When the old entry eventually reaches the top,
the program notices that it is out of date and skips it. In
`find_path_astar`:

```cpp
/* Lazy deletion: skip if this entry is stale. */
if (f - heuristic(x, y) > g_cost[index(x, y)]) continue;
```

The entry stores `f = g + h`, so `f − h` recovers the `g` it was pushed
with, and if that is larger than the best `g` now known, the entry is
stale. The book's program uses the other common test, a `closed` flag set
when a node is first expanded.

Lazy deletion is a deli counter where a customer who is promoted takes a
second ticket without returning the first; when nobody answers to the old
number, the clerk moves on. The heap may hold one entry per relaxation (at
most one per directed edge) instead of one per vertex, but no map from
vertex to heap position is needed, and in practice it is as fast as
decrease-key.

**Example 13.9** (Lazy deletion, counted). Searches from corner to corner
of the 96×96 test map of [§13.3.2](#1332-heuristic-quality-and-weighted-a),
which has 25% walls. Every pop is either an expansion or a stale skip, and
every push is either popped or left in the heap when the goal is found.

```text
--- Example 13.9: Lazy deletion, counted
96x96, 25% walls: 6974 open tiles
Dijkstra, unit costs  pushes  6924 = expanded  6924 + stale    0 + left    0
A* Manhattan, unit    pushes  2799 = expanded  2505 + stale    0 + left  294
Dijkstra, enter cost  pushes  6924 = expanded  6923 + stale    0 + left    1
Dijkstra, climb cost  pushes  7414 = expanded  6921 + stale  492 + left    1
```

Three searches produce no stale entries. With unit costs Dijkstra pops in
BFS order, and A\* happens to need no correction on this map. With *tile-entry* costs (random, 1 to 9),
every edge into `v` costs `cost(v)` and tails are settled in increasing
`dist[u]`, so the first relaxation `dist[u] + cost(v)` is never beaten.
Only when the cost depends on *both* ends, here climbing,
`1 + |height(v) − height(u)|`, do later relaxations win: 492 stale entries,
about 7% of the pushes. Dijkstra reaches 6924 of the 6974 open tiles; the
other 50 sit in walled-off pockets.

#### Structured Bindings and the Copy from top()

The course unpacks each heap entry with a *structured binding* (C++20
[dcl.struct.bind]):

```cpp
auto [f, x, y] = open.top();
open.pop();
```

The declaration creates one hidden variable, here a *copy* of the tuple
because the declaration says `auto`, and makes `f`, `x` and `y` names for
its elements. The copy matters. `top()` returns a `const` reference to the
first element of the underlying vector. Had the course written
`const auto& [f, x, y] = open.top();`, the names would refer into the
heap's storage, and `pop()` changes that storage: it moves the last
element to the front, sifts it down, and destroys the vacated last slot
with `pop_back`. What happens next depends on the heap's size:

```cpp
const auto& [f, x, y] = open.top();   /* WRONG: a reference into the heap */
open.pop();
/* size was >= 2: f, x, y now name whatever element moved to the front    */
/* size was 1:    the referenced element was destroyed; reading is UB     */
open.emplace(...);                    /* a reallocation leaves it dangling */
```

With two or more elements the reference stays valid but silently names a
*different* entry, which is a logic bug with no sanitizer to catch it; with
one element, or after an `emplace` that reallocates the vector, it
dangles, and reading through it is undefined behaviour. AddressSanitizer
reports the reallocation case as a heap-use-after-free. The one-element
case it misses: `pop_back` ends the tuple's lifetime, but the vector's
buffer stays allocated, so plain `-fsanitize=address` sees a valid address;
it is reported only when libstdc++'s vector annotations are enabled
(`-D_GLIBCXX_SANITIZE_VECTOR`), as a container-overflow. The by-value
binding has none of these problems and costs one 12-byte copy.

**Example 13.10** (Structured bindings copy out of top()).

```text
--- Example 13.10: Structured bindings copy out of top()
after pop: f 7, x 1, y 1; heap now holds 1
sizeof tuple<int,int,int> 12, tuple<double,int,int> 16, tuple<double,int,int,int> 24
```

The copied values survive the pop. The sizes show the open set's cost per
entry: three `int`s pack into 12 bytes, a `double` and two `int`s into 16,
and a fourth `int` makes 20 bytes of data, rounded up to 24 for the
`double`'s 8-byte alignment. The program also checks that
`decltype(open.top())` is `const OpenEntry&`.

#### Exercises

**Exercise 13.10.** Remove `std::greater<OpenEntry>` from the course's
search, leaving a max-heap, and run it on the demo map. Does it still
find a path? Is it shortest?

<details><summary>Answer</summary>

It still finds a path, since the loop stops when G is popped. But it
expands the *worst* `f` first, and G's `g` is whatever the wandering search
recorded: 17 steps instead of 13 on the demo map. A flipped comparator
produces wrong results, not a crash, which is why the book's programs
compare against an independent method.

</details>

**Exercise 13.11.** Explain why `const auto& [f, x, y] = open.top();`
followed by `open.pop();` would usually *appear* to work in
`find_path_astar`, and why it is still wrong.

<details><summary>Answer</summary>

While the heap holds two or more entries, the reference still names a
live `std::tuple` (the vector's first element), so no sanitizer fires; it
simply holds the *next* entry's values, so the search expands the wrong
tile and corrupts its own bookkeeping. When the heap has one entry, `pop()`
destroys it, and the following `emplace` calls may reallocate the vector;
either way the reference dangles and reading it is undefined
(C++20 [basic.life]). Bind by value.

</details>

**Exercise 13.12.** Bound the number of heap pushes for Dijkstra on the
demo map with lazy deletion, and compare with the program's count.

<details><summary>Answer</summary>

One push for the start plus at most one per successful relaxation, and
each directed edge is relaxed at most once from its settled tail:
`1 + 184 = 185`. The program counts 54, because the search stops at G and
most relaxations fail.

</details>

## 13.3 A\* Search and Heuristics

Dijkstra's algorithm explores in every direction at once, like the ripple
of [§13.1.2](#1312-breadth-first-search). If we know roughly where the goal
is, that is wasteful. A\* (Hart, Nilsson and Raphael, 1968) adds that
knowledge, and the clearest way to understand it is as Dijkstra on a
cleverly modified graph.

### 13.3.1 A\* as Reweighted Dijkstra

This section derives A\* from Dijkstra, states the conditions under which
it is optimal, and checks them on real heuristics.

#### f = g + h in find_path_astar

A *heuristic* `h(v)` estimates the cost still to go from `v` to the goal.
A\* orders its open set by

    f(v) = g(v) + h(v),

where `g(v)` is the cost of the best path found so far from the start to
`v`, Dijkstra's `dist[v]`. So `f` estimates the cost of the cheapest
complete path through `v`. On a 4-connected grid with unit steps the
natural heuristic is the *Manhattan distance*
`h(x, y) = |x − x_G| + |y − y_G|`, the number of steps on an open grid.
In the course code the heuristic is a lambda that captures the goal by
reference:

```cpp
auto heuristic = [&goal](int x, int y) {
    return std::abs(x - goal.x) + std::abs(y - goal.y);
};
...
int new_g = g_cost[index(x, y)] + 1;
if (new_g < g_cost[index(nx, ny)]) {
    g_cost[index(nx, ny)] = new_g;
    came_from[index(nx, ny)] = static_cast<int>(index(x, y));
    open.emplace(new_g + heuristic(nx, ny), nx, ny);
}
```

Everything else is Dijkstra. The unreached marker `INF = 1 << 29` is chosen so that `INF + 1` cannot
overflow an `int`; with `INT_MAX` the expression `g + 1` on an unreached
tile would be signed overflow, undefined behaviour (C++20 [expr.pre]).
The function returns an empty vector for an unreachable goal and a
one-tile path when start and goal coincide.

**Example 13.11** (The course's find_path_astar on the demo map).

```text
--- Example 13.11: The course's find_path_astar on the demo map
A* found a path of 14 tiles:
  .....#....
  .S***#**G.
  ....*#*...
  ....*#*...
  ....***...
  ..........
goal inside the wall: 0 tiles; start == goal: 1 tile
```

The output is the course demo's, as short as BFS's path (Example 13.4),
and the edge cases behave as documented.

#### Reduced Costs: a Tilted Graph

Define the *reduced cost* of each edge as

    c′(u, v) = c(u, v) − h(u) + h(v).

Along any path `s = v₀, v₁, …, v_k = t` the `h` terms *telescope*: each
interior `h(v_i)` is added once and subtracted once, leaving

    Σ c′ = Σ c − h(s) + h(t).

Every path between the same endpoints is shifted by the same constant, so
the shortest paths under `c′` are exactly the shortest paths under `c`.
Now run Dijkstra on `c′`. Its distance to `v` is `g(v) − h(s) + h(v)`, so
it pops vertices in order of `g + h`, the constant `h(s)` changing
nothing. That *is* A\*. The trick is Johnson's reweighting (Johnson, 1977),
devised to remove negative edges before running Dijkstra. Physicists will
recognize a gauge transformation by a potential `h`: the physics, the
path lengths, is unchanged, but the landscape the search sees is tilted
downhill towards the goal, so the "water" of
[§13.2.1](#1321-weighted-graphs-and-relaxation) flows there first.

Dijkstra needs non-negative costs, so the reweighted search is valid when
`c′(u, v) ≥ 0` for every edge, that is,

    h(u) ≤ c(u, v) + h(v).

This is the *consistency* (or *monotonicity*) condition: the estimate from
`u` is never more than one step's cost plus the estimate from the next
tile. It is a triangle inequality, and it is all A\* needs.

**Example 13.12** (Reduced costs under Manhattan distance). On the demo
map the program computes `c′` for every directed edge and sums it along
the course's path.

```text
--- Example 13.12: Reduced costs under Manhattan distance
directed edges: 92 with c' = 0, 92 with c' = 2, 0 other
path: true cost 13, h(S) 7, h(G) 0, reduced cost 6 = 13 - 7 + 0
```

A unit step changes Manhattan distance by exactly 1, so a step towards the
goal has `c′ = 1 − 1 = 0` and a step away has `c′ = 1 + 1 = 2`. In the
tilted graph, moving towards G is free and moving away costs double. The
path's three steps down from S increase `h`, cost 2 each, and the other
ten are free: 6, matching `13 − 7 + 0`. Every detour forced by a wall
costs 2 per step away. On an open grid every tile of the start–goal
rectangle is reached by free edges, so all tie at `f = C*`, and the
tie-break decides how many are expanded
([§13.3.2](#1332-heuristic-quality-and-weighted-a)).

#### Consistency and Admissibility

A heuristic is *admissible* if it never overestimates:
`h(v) ≤ h*(v)`, the true remaining cost. Consistency implies admissibility
when `h(goal) = 0`: sum the consistency inequality along an optimal path
from `v` to the goal, and the left side telescopes to `h(v) − h(goal)`
while the right side is `h*(v)` (Exercise 13.13). The consequences, which
follow from Dijkstra's correctness on `c′`:

- with a consistent `h`, the first time the goal is popped its `g` is
  optimal, and each node is expanded at most once, so a closed set is
  valid;
- `h = 0` is consistent and gives Dijkstra; the closer `h` is to the true
  distance, the fewer nodes are expanded;
- an admissible but inconsistent `h` still yields an optimal path if
  nodes may be re-expanded, as the course's lazy deletion without a
  closed set allows.

The course comment says Manhattan distance "never overestimates", which
guarantees optimal paths; it is in fact consistent, the stronger property
a closed set needs.

**Example 13.13** (Which heuristics are consistent and admissible?). The
program checks every directed edge of the 96×96 test map for consistency,
and every reachable tile for admissibility against the true BFS distance to
the goal corner.

```text
--- Example 13.13: Which heuristics are consistent and admissible?
zero           inconsistent edges     0   inadmissible tiles     0
Euclidean      inconsistent edges     0   inadmissible tiles     0
octile         inconsistent edges     0   inadmissible tiles     0
Manhattan      inconsistent edges     0   inadmissible tiles     0
2 x Manhattan  inconsistent edges 10473   inadmissible tiles  6923
(20946 directed edges checked)
```

Euclidean and octile distances are below Manhattan everywhere and change
by at most 1 per unit step, so they are consistent but less informed.
Doubling Manhattan breaks both properties completely: every edge towards
the goal (exactly half, 10473 of 20946) has `c′ = 1 − 2 = −1`, and every
reachable tile except the goal itself is overestimated. That heuristic is
weighted A\* with `w = 2`, the subject of the next section.

#### Exercises

**Exercise 13.13.** Prove that a consistent heuristic with
`h(goal) = 0` is admissible.

<details><summary>Answer</summary>

Let `v = v₀, …, v_k = goal` be an optimal path. Consistency on each edge
gives `h(v_i) − h(v_{i+1}) ≤ c(v_i, v_{i+1})`. Summing over `i`, the left
side telescopes to `h(v) − h(goal) = h(v)` and the right side is the
path's cost `h*(v)`. So `h(v) ≤ h*(v)`.

</details>

**Exercise 13.14.** Predict how many nodes A\* with Euclidean distance
expands on the 96×96 map, relative to Dijkstra's 6924 and Manhattan's
2505.

<details><summary>Answer</summary>

Between the two, and close to Dijkstra: along the diagonal from corner to
corner Euclidean distance is about `1/√2` of the true remaining cost, so
the tilt is weak. The program measures 6155 expansions for the same cost
190.

</details>

**Exercise 13.15.** On an 8-connected grid where diagonal steps cost `√2`,
the *octile distance* is
`h = max(dx, dy) + (√2 − 1)·min(dx, dy)`. Prove it is consistent.

<details><summary>Answer</summary>

Check the eight moves. A straight move changes `dx` or `dy` by 1, which
changes `max + (√2 − 1)·min` by at most 1 (the coefficients are 1 and
`√2 − 1 < 1`), within the cost 1. A diagonal move changes both by at most
1, so `h` changes by at most `1 + (√2 − 1) = √2`, within the cost `√2`.
The program checks all moves on a 40×40 grid and finds no violation.

</details>

### 13.3.2 Heuristic Quality and Weighted A\*

This section measures what a heuristic buys, shows that the order of
equal-`f` entries matters as much as the heuristic, and turns the dial
from optimal to fast.

#### Fewer Expansions with a Better h

The test map is 96×96 with each tile a wall with probability 0.25
(`std::bernoulli_distribution` driven by `std::mt19937` seeded with 3),
and the two corners forced open. THEORY.md's `astar` template takes the
heuristic as a type parameter, so each heuristic is a lambda inlined into
its own instantiation of the search
([§4.3.3](04-templates-stl.md#433-lambdas-and-function-objects)):

```cpp
auto zero      = [](int, int, int, int) { return 0.0; };
auto manhattan = [](int x, int y, int gx, int gy) { return double(std::abs(x - gx) + std::abs(y - gy)); };
auto weighted  = [&](int x, int y, int gx, int gy) { return 2.0 * manhattan(x, y, gx, gy); };
```

**Example 13.14** (Expansions on the 96x96 map).

```text
--- Example 13.14: Expansions on the 96x96 map
Dijkstra (h=0)       cost 190, expanded 6924
A* Manhattan         cost 190, expanded 2505
weighted A* (2x)     cost 220, expanded 343
weighted: cost +15.8%, 7.3x fewer expansions than A*, 20.2x fewer than Dijkstra
```

Dijkstra and A\* agree on the optimal cost 190, as consistency promises,
and A\* expands 36% as many nodes. The weighted search pays 15.8% in path
length (220 against 190, far inside its bound of `2·190`) for 7.3 times
fewer expansions than A\* and 20.2 times fewer than Dijkstra. Expansions
are the hardware-independent measure: each is a heap pop and four
neighbour checks. THEORY.md adds that the map is 75% open, above the
*site-percolation threshold* (about 59.3% open on the square lattice), "so
corner-to-corner paths exist with overwhelming probability". That is too
strong. A giant connected cluster exists, but a corner has only two
neighbours, both walls with probability `1/16`, and corners also fall into
small pockets: almost a third of such maps have no path (Exercise 13.18).
Seed 3 happens to have one.

#### Breaking Ties

Many nodes share the same `f`. On an open grid every tile in the rectangle
between start and goal has `f = C*`, because each lies on some shortest
path. Which of those the heap pops first decides how many are expanded.
Tuples compare lexicographically, so the second field of the entry is the
tie-breaker: THEORY.md's `(f, x, y)` breaks ties by coordinates; pushing
`(f, g, x, y)` prefers low `g`, and `(f, −g, x, y)` prefers high `g`, the
node that has travelled furthest along its path.

**Example 13.15** (Breaking ties on f). A\* with Manhattan distance on an
empty 96×96 grid and on the random map, with three tie-breaks.

```text
--- Example 13.15: Breaking ties on f
prefer low g   empty grid: expanded  9216   random grid: expanded  2505
by (x, y)      empty grid: expanded  9216   random grid: expanded  2505
prefer high g  empty grid: expanded   191   random grid: expanded   323
```

Preferring low `g` explores the equal-`f` set breadth-first, all 9216
tiles; ordering by `(x, y)` does the same because the goal, at the largest
`x`, is the last of the ties. Preferring high `g` walks one optimal path:
191 expansions, one per tile. On the random map it cuts 2505 to 323,
better than doubling the heuristic and *with no loss of optimality*. A
one-field change to a tuple is the cheapest optimization in this chapter.

#### Weighted A\*

*Weighted A\** (Pohl, 1970) orders by `f = g + w·h` with `w > 1`. The
inflated heuristic is no longer admissible, but the result is still
bounded: its cost is at most `w·C*`, where `C*` is the optimal cost. The
proof for a search that may re-expand nodes: until the goal is expanded,
some node `n` on an optimal path is open with `g(n) = g*(n)`. When the
goal is popped, with `h(goal) = 0`,

    g(goal) = f(goal) ≤ f(n) = g*(n) + w·h(n) ≤ w·(g*(n) + h*(n)) = w·C*,

using `w ≥ 1` and admissibility of `h`. THEORY.md's search uses a closed
set and never re-expands; the bound still holds there when `h` is
consistent, a result of Likhachev, Gordon and Thrun (2003) that the
program checks numerically for each `w`.

**Example 13.16** (Weighted A\*: the speed/quality dial).

```text
--- Example 13.16: Weighted A*: the speed/quality dial
w = 1.00  cost 190 (1.000 C*, bound 1.00 C*)  expanded  2505
w = 1.25  cost 192 (1.011 C*, bound 1.25 C*)  expanded   346
w = 1.50  cost 202 (1.063 C*, bound 1.50 C*)  expanded   292
w = 2.00  cost 220 (1.158 C*, bound 2.00 C*)  expanded   343
w = 3.00  cost 224 (1.179 C*, bound 3.00 C*)  expanded   321
w = 5.00  cost 236 (1.242 C*, bound 5.00 C*)  expanded   312
```

Most of the saving comes from the first step: `w = 1.25` costs 1% extra
path for a seven-fold cut in expansions. Beyond that the cost keeps rising
while the expansions no longer fall monotonically (`w = 2` expands more
than `w = 1.5`): a steeply tilted search can run greedily into dead ends
and must back out. Games pick `w` between 1 and 2
and often combine it with the high-`g` tie-break.

#### Exercises

**Exercise 13.16.** In the proof of the `w·C*` bound, where exactly is
`w ≥ 1` used, and what goes wrong for `w < 1`?

<details><summary>Answer</summary>

In `g*(n) + w·h(n) ≤ w·(g*(n) + h*(n))`, which needs `g*(n) ≤ w·g*(n)`.
For `w < 1` the search is A\* with a *weaker* admissible heuristic `w·h`,
so it is still optimal, cost `C*`, and expands more nodes; `w = 0` is
Dijkstra.

</details>

**Exercise 13.17.** Predict the number of expansions of A\* with Manhattan
distance and the high-`g` tie-break from corner to corner of an empty
20×10 grid.

<details><summary>Answer</summary>

It walks one shortest path, expanding each of its tiles once:
`19 + 9 + 1 = 29` tiles, or `W + H − 1`. The program confirms 29.

</details>

**Exercise 13.18.** For random 96×96 maps with 25% walls and forced-open
corners, compute the probability that at least one corner is isolated by
two walls, and compare with the fraction of maps that have no path.

<details><summary>Answer</summary>

Each corner is isolated with probability `1/16`, independently, so
`1 − (15/16)² ≈ 0.121`. Over 400 seeds the program finds 35 maps with an
isolated corner (8.8%), but only 277 maps with a path: 123 failures. Most
failures are corners in small pockets of open tiles, not single isolated
tiles. "Overwhelming probability" does not survive the measurement.

</details>

## 13.4 Finite State Machines

A path says where to go; something must decide whether to go at all. A
*finite state machine* (FSM) is a set of *states*, exactly one of them
current, and *transitions* between them triggered by conditions on the
input. Most game AI up to mid-sized titles is FSMs, because they are
explicit: at any moment you can print the state, and every change is an
event you can log.

### 13.4.1 The Guard

This section reads the course's `Guard` and compares three ways of
writing the same machine in C++.

#### States, Transitions and enum class

The guard's states are a *scoped enumeration* (C++20 [dcl.enum]):

```cpp
enum class GuardState { Patrol, Chase, Attack };
```

Unlike a C `enum`, the enumerators do not leak into the surrounding scope
(you write `GuardState::Chase`) and do not convert implicitly to `int`, so
`if (state == 2)` does not compile. Each tick, `Guard::update` computes the
distance to the player, picks the *desired* state by thresholds, logs a
change, and runs the current state's behaviour:

```cpp
GuardState desired;
if (distance > 6.0f) {
    desired = GuardState::Patrol;
} else if (distance > 1.5f) {
    desired = GuardState::Chase;
} else {
    desired = GuardState::Attack;
}
```

In the `Chase` state the guard steps 1 unit towards the player, using
`Vec2::normalized()` from [§3.1.1](03-game-math.md#311-the-vec2-struct), whose zero-vector
guard prevents a division by zero when the two coincide.

**Example 13.17** (The course's Guard). The demo's scripted approach,
with the player's position printed before each tick.

```text
--- Example 13.17: The course's Guard
player at x = 10.0
player at x = 5.0
  guard: Patrol -> Chase (player distance 5.0)
player at x = 3.0
player at x = 1.0
  guard: Chase -> Attack (player distance 1.0)
  guard: swings sword!
player at x = 0.5
  guard: swings sword!
player at x = 9.0
  guard: Attack -> Patrol (player distance 7.0)
states after each tick: PCCAAP
```

The guard moves while chasing: after the first chase step it stands at
`x = 1`, so the player at 3 is 2 away. At `x = 0.5` the guard, at 2, is
exactly 1.5 away; `1.5 > 1.5` is false, so it keeps attacking. Behaviour at
a threshold is decided by `>` against `≥`, a detail worth a test. The jump
`Attack -> Patrol` skips `Chase` because the machine recomputes the
desired state from scratch each tick.

#### Three Ways to Write a State Machine

The course's `switch` over an `enum class` is the first way. It keeps all
logic in one function and lets `-Wswitch` warn when a new enumerator is not
handled. The second is the *State pattern*: an abstract `State` class with
a virtual `update`, one derived class per state, and the guard holding a
`std::unique_ptr<State>` ([Chapter 5](05-polymorphism.md),
[§6.4.1](06-move-semantics.md#641-unique_ptr-ownership-as-a-tree)). It
scales to many states but costs a heap allocation per transition and a
virtual call per tick. The third is a `std::variant` (C++20 [variant]) of state *types*,
each carrying its own data, advanced by `std::visit` (C++20
[variant.visit]), as in [§5.4.1](05-polymorphism.md#541-closed-sets-with-stdvariant):

```cpp
struct Patrol { int waypoint = 0; };
struct Chase { int ticks = 0; };
struct Attack { int swings = 0; };
using State = std::variant<Patrol, Chase, Attack>;

struct Tick {
    float d;
    State operator()(Attack a) const
    {
        if (d > 6.0f) return Patrol{};
        if (d > 1.5f) return Chase{};
        return Attack{ a.swings + 1 };
    }
    /* ... one overload per state ... */
};
s = std::visit(Tick{ d }, s);
```

A variant is a type-safe tagged union: storage for the largest
alternative plus an index saying which one is alive. It is the tagged union
of the C book, §6.4.1, with the tag checked on every access and the destructors
run correctly. Each state's data exists only while that state is current,
so a `Chase` counter cannot be read by mistake in `Patrol`. If an overload
is missing, `std::visit` does not compile.

**Example 13.18** (The same machine as a std::variant). The variant
machine is fed the distances the course guard saw.

```text
--- Example 13.18: The same machine as a std::variant
  Patrol -> Chase at d = 5.0
  Chase -> Attack at d = 1.0
  Attack -> Patrol at d = 7.0
states: PCCAAP; most swings counted in one Attack visit: 1
sizeof: GuardState 4, variant<Patrol, Chase, Attack> 8, variant_npos == size_t(-1)
```

It makes the same transitions. A scoped enumeration's underlying type is
`int` unless stated, hence 4 bytes. The variant holds a 4-byte payload
plus a 1-byte index in libstdc++, padded to 8: smaller than the State
pattern's pointer plus a heap object with a vptr, allocation-free and
visible to the inliner. The pattern's advantage is that new states need no
edit to a central type list.

#### Exercises

**Exercise 13.19.** What does `guard_state_name(static_cast<GuardState>(3))`
return, and why does the function need its final `return "unknown";`?

<details><summary>Answer</summary>

`"unknown"`. A scoped enumeration has a fixed underlying type, so every
`int` value is a valid value of `GuardState` (C++20 [dcl.enum]), not only
the three enumerators; the cast is well defined. The `switch` matches no
case, and without the final `return` control would flow off the end of a
value-returning function, which is undefined behaviour (C++20
[stmt.return]). The program prints `unknown`.

</details>

**Exercise 13.20.** A maintainer reorders the tests in `Guard::update` so
that `distance > 1.5f` is checked first. Predict the behaviour.

<details><summary>Answer</summary>

Every distance above 1.5 now selects `Chase`, so `Patrol` is unreachable:
the guard chases a player 100 m away. Overlapping conditions in an
`if`/`else if` chain are evaluated in order; write them from the most
restrictive or make them disjoint.

</details>

### 13.4.2 Hysteresis

Thresholds on a noisy signal make state machines flicker. This section
measures the flicker and removes it with two thresholds instead of one.

#### Chatter at a Single Threshold

Sensor values in games are noisy: the player jitters, and sensing may be
deliberately randomized. If the player hovers near the guard's 6 m
threshold, every sample on the other side flips the state, and the guard
spins between chasing and patrolling several times a second: *chatter*.

**Example 13.19** (Chatter at a single threshold). THEORY.md's signal is
`d(t) = 6 + 0.8·sin(0.02 t)` plus Gaussian noise with standard deviation
`σ = 0.15` m, for 600 ticks. The guard chases when `d` is below the
threshold.

```text
--- Example 13.19: Chatter at a single threshold
player hovering near 6 m (noisy): Patrol<->Chase transitions 47 with one threshold, 3 with enter<5.5 / leave>6.5
noise-free signal crosses 6 m 3 times in 600 ticks
```

The noise-free signal crosses 6 m three times, just after ticks 157, 314
and 471 (where `0.02 t = π, 2π, 3π`), so three transitions are correct. One threshold yields 47; the band
`[5.5, 6.5]` yields exactly 3.

#### The Schmitt Trigger

The fix is a pair of thresholds, as in the electronic *Schmitt trigger*:
enter `Chase` when `d < 5.5`, leave it only when `d > 6.5`. Between the
two, the state stays as it is. A thermostat works the same way: heat on
below 19 °C, off above 21 °C, never toggling at 20. The machine now has
memory: its output depends on the input *and* the current state.

    chasing ← chasing ? (d < leave) : (d < enter)

Two successive transitions require the signal to cross the whole band,
from below `enter` to above `leave`. If the noise-free signal sits inside
the band and the noise never exceeds half the band width, no transition
happens at all. Gaussian noise is unbounded, so in practice "never" means
"rarely": a half-width of 3σ makes a spurious crossing a tail event.

**Example 13.20** (Transitions against band width). The same signal, with
bands of growing width around 6 m.

```text
--- Example 13.20: Transitions against band width
band 6 -/+ 0.00 (width 0.0 sigma): 47 transitions
band 6 -/+ 0.05 (width 0.7 sigma): 25 transitions
band 6 -/+ 0.10 (width 1.3 sigma): 21 transitions
band 6 -/+ 0.20 (width 2.7 sigma):  7 transitions
band 6 -/+ 0.30 (width 4.0 sigma):  3 transitions
band 6 -/+ 0.50 (width 6.7 sigma):  3 transitions
band 6 -/+ 0.70 (width 9.3 sigma):  3 transitions
```

From a width of about 4σ the count settles at the true 3. The price is
lag: the guard notices the player later (at 5.5 m instead of 6) and gives
up later. Width trades noise immunity against responsiveness, and `σ` says
where to set it.

#### A Guard with Two Bands

The course's `Guard` has two thresholds, so it needs two bands, as
THEORY.md's exercise proposes: chase when `d < 6`, back to patrol when
`d > 7`; attack when `d < 1.5`, back to chase when `d > 2`. The chapter
program's `HysteresisGuard` writes the transitions per state:

```cpp
case GuardState::Chase:
    if (d < 1.5f) state_ = GuardState::Attack;
    else if (d > 7.0f) state_ = GuardState::Patrol;
    break;
```

**Example 13.21** (A guard with two hysteresis bands). A scripted noisy
approach from 10 m to 0.5 m, a pause, and a retreat, fed to the course's
single thresholds and to the two-band guard.

```text
--- Example 13.21: A guard with two hysteresis bands
802 ticks: approach 10 m -> 0.5 m at 0.025 m/tick, hold, retreat; noise sigma 0.15 m
single thresholds (6, 1.5):      24 transitions
bands (6/7 and 1.5/2):            4 transitions: Chase Attack Chase Patrol
```

Four transitions is the minimum for this script, and the bands achieve it.

#### Exercises

**Exercise 13.21.** The player stands still at exactly 6 m, with the same
noise (`σ = 0.15`, no sine). Predict the transitions over 600 ticks with
one threshold and with the band `[5.5, 6.5]`.

<details><summary>Answer</summary>

With one threshold each sample is on either side with probability ½,
independently, so the state flips on about half of the ticks: about 300.
The program counts 311. With the band, a flip needs a sample beyond
`±0.5 m = ±3.3σ` and then one beyond the other side; the program counts 0.

</details>

**Exercise 13.22.** Why not smooth the distance with a low-pass filter
instead of using hysteresis?

<details><summary>Hint</summary>

A filter reduces noise but does not eliminate threshold crossings, and it
delays *every* reaction, including a real charge. Hysteresis adds no delay
far from the band. Engines often use both: a light filter, then a band.

</details>

### 13.4.3 AI in the Frame

Search and decisions run inside the game loop, under its time budget.
This section turns a tile path into motion and splits a long search across
frames.

#### Following a Path in World Space

A path is a list of `GridPos`; motion happens in `Vec2`. The agent aims at
the *centre* of each tile, `(x + 0.5, y + 0.5)`, and moves `speed·dt` per
fixed step, carrying any leftover distance to the next waypoint.

**Example 13.22** (Following a path in world space). The demo path at 2
tiles per second with `dt = 1/60` s, the fixed step of
[§9.2.1](09-game-loop.md#921-the-accumulator-loop).

```text
--- Example 13.22: Following a path in world space
13 tiles at 2 tiles/s, dt = 1/60 s: exact arithmetic needs 13 / (2/60) = 390 ticks
arrive when len <= step:          391 ticks, last tick moved 5.7e-06 tiles
arrive when len <= step + 0.001:  390 ticks
both end at (8.50, 1.50), the centre of G (8, 1)
```

In `float` arithmetic each `pos += dir * budget` rounds, the errors
accumulate, and after 390 ticks a residue of a few millionths of a tile
remains: an extra tick to move nothing visible. Waypoint arrival must use a
tolerance, the same lesson as the float clocks of
[§9.4.2](09-game-loop.md#942-float-clocks). Snapping to the waypoint on arrival keeps the
error from growing across waypoints.

#### Time-Slicing a Search

A search that expands thousands of nodes can blow a 16.7 ms frame. Engines
*time-slice* it: the search's state (open set, `g`, closed flags) lives in
an object, and `step(budget)` expands at most `budget` nodes and returns.
This needs nothing new in C++; it needs the state to outlive a function
call, which a class provides.

**Example 13.23** (Time-slicing a search across frames). The 96×96 search
with Manhattan distance, at several budgets.

```text
--- Example 13.23: Time-slicing a search across frames
budget  250 expansions/frame: done in frame 11, cost 190, expanded 2505
budget  500 expansions/frame: done in frame  6, cost 190, expanded 2505
budget 1000 expansions/frame: done in frame  3, cost 190, expanded 2505
budget 5000 expansions/frame: done in frame  1, cost 190, expanded 2505
```

The result is identical to the one-shot search; only its delivery is
spread, over `⌈2505 / budget⌉` frames. A guard that stands still for a
few frames looks like it is thinking. One that freezes the whole game does
not.

#### Exercises

**Exercise 13.23.** How many ticks does the 13-tile path take at 3 tiles
per second, in exact arithmetic?

<details><summary>Answer</summary>

Each tick moves `3/60 = 0.05` tiles, so `13 / 0.05 = 260` ticks. In
`float`, without an arrival tolerance, expect a possible extra tick.

</details>

**Exercise 13.24.** With a budget of 1000 expansions per frame, in which
frame does the 96×96 search finish? What must the search object do if the
map changes between slices?

<details><summary>Answer</summary>

`⌈2505 / 1000⌉ = 3`. If walls change, the partial `g` values may be wrong.
The simplest correct policy is to record a map version number when the
search starts and restart when it changes, the same idea as the
generation counters on entity handles in [§8.3.3](08-ecs.md#833-handles-and-the-design-space).

</details>

## Further reading

- E. W. Dijkstra, *A Note on Two Problems in Connexion with Graphs*,
  Numerische Mathematik, 1959.
- P. E. Hart, N. J. Nilsson and B. Raphael, *A Formal Basis for the
  Heuristic Determination of Minimum Cost Paths*, IEEE Transactions on
  Systems Science and Cybernetics, 1968.
- I. Pohl, *Heuristic Search Viewed as Path Finding in a Graph*,
  Artificial Intelligence, 1970.
- D. B. Johnson, *Efficient Algorithms for Shortest Paths in Sparse
  Networks*, Journal of the ACM, 1977.
- M. Likhachev, G. Gordon and S. Thrun, *ARA\*: Anytime A\* with Provable
  Bounds on Sub-Optimality*, Advances in Neural Information Processing
  Systems 16, 2003.
- T. H. Cormen, C. E. Leiserson, R. L. Rivest and C. Stein, *Introduction
  to Algorithms*, 3rd ed., MIT Press, 2009.
- S. J. Russell and P. Norvig, *Artificial Intelligence: A Modern
  Approach*, 3rd ed., Prentice Hall, 2010.
- R. Nystrom, *Game Programming Patterns*, Genever Benning, 2014.
- J. Gregory, *Game Engine Architecture*, 3rd ed., CRC Press, 2018.
- ISO/IEC 14882:2020, *Programming languages — C++*, International
  Organization for Standardization, 2020.
